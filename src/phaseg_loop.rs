//! The shared Phase-G per-bucket pipeline. Both the in-process streaming genotyper
//! (`src/main.rs`) and the region-shard genotyper (`src/sharding.rs::run_shard_genotyping`)
//! drive their buckets through `run_phaseg_pipeline`, so the obs-load prefetch and the
//! record_views reclaimer — and any future per-bucket optimization — reach both paths from
//! one place instead of drifting between two copies.

use std::path::PathBuf;
use std::sync::mpsc::{channel, sync_channel, Receiver, Sender, SyncSender};
use std::sync::Arc;
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

use anyhow::{anyhow, Context, Result};
use arrow::record_batch::RecordBatch;
use parquet::arrow::arrow_writer::{
    compute_leaves, ArrowColumnChunk, ArrowColumnWriter, ArrowLeafColumn,
};
use parquet::arrow::ArrowWriter;
use parquet::file::writer::SerializedFileWriter;
use rayon::prelude::*;
use tracing::info;

use glnexus_core::trace::GenotypeTrace;
use glnexus_core::types::UnifiedSite;
use glnexus_genotyper::ColumnarGenotyper;
use glnexus_storage::{load_observations_into_sites_from_files, DEFAULT_SAMPLES_PER_BLOCK};

/// A contiguous coordinate bucket: the global sites `[lo, hi)` whose observations live in
/// `paths`. Buckets MUST be contiguous and ascending — `buckets[i + 1].lo == buckets[i].hi` —
/// because the prefetch loads the next bucket as the prefix of the current bucket's tail slice.
/// Both callers produce contiguous, full-coverage buckets, so the precondition holds.
pub struct BucketRange<'a> {
    pub lo: usize,
    pub hi: usize,
    pub paths: &'a [PathBuf],
}

/// One owned `record_views` value per site in a bucket, freed off the critical path by the
/// reclaimer thread. Dropping the batch frees the nested `Vec<(u32, Vec<RecordView>)>` tree.
type ReclaimBatch = Vec<Vec<(u32, Vec<glnexus_core::translate::RecordView>)>>;

/// One bucket's genotype output: the primary batch, the optional AD sidecar batch (`Some` iff
/// liftover is enabled — see `genotype_sites_to_batch_with_sidecar`), and the prefetch loader's
/// `(an, sample_count)` for the *next* bucket (`None` on the last bucket).
type BucketGenotypeOutput = (RecordBatch, Option<RecordBatch>, Option<(Vec<u32>, Vec<u32>)>);

/// Encode one bucket's `RecordBatch` into the open row group's column writers, encoding every
/// leaf column concurrently.
///
/// `ArrowWriter::write` drives the same per-column encoders, but strictly one column after
/// another on the calling thread — and Parquet/ZSTD encoding is the slowest serial stage left in
/// Phase G, so the producer ends up blocked on it (measured: with the Arrow build parallelized,
/// write-stall grew to 37% of Phase G at 25k). The columns of a row group are independent until
/// they are appended, so they are encoded across the rayon pool here and appended in order
/// when the row group closes. Column count IS the parallelism: the genotype schema is
/// `2 + 3×sample_blocks` columns (245 at 80k).
fn write_batch_into(column_writers: &mut [ArrowColumnWriter], batch: &RecordBatch) -> Result<()> {
    let schema = batch.schema();
    let mut leaves: Vec<ArrowLeafColumn> = Vec::with_capacity(column_writers.len());
    for (field, array) in schema.fields().iter().zip(batch.columns()) {
        leaves.extend(compute_leaves(field, array)?);
    }
    // The writers are created per leaf of the schema and `compute_leaves` walks the same fields
    // in the same order, so the two line up 1:1. Checked rather than assumed because `zip` would
    // silently drop columns — producing a valid-looking file missing data.
    if leaves.len() != column_writers.len() {
        return Err(anyhow!(
            "parquet leaf/column-writer mismatch: {} leaves vs {} writers",
            leaves.len(),
            column_writers.len(),
        ));
    }
    column_writers
        .par_iter_mut()
        .zip(leaves)
        .try_for_each(|(column_writer, leaf)| column_writer.write(&leaf))?;
    Ok(())
}

fn close_row_group(
    writer: &mut SerializedFileWriter<std::fs::File>,
    column_writers: Vec<ArrowColumnWriter>,
) -> Result<()> {
    let chunks: Vec<ArrowColumnChunk> = column_writers
        .into_par_iter()
        .map(|column_writer| column_writer.close())
        .collect::<parquet::errors::Result<Vec<_>>>()?;
    let mut row_group = writer.next_row_group()?;
    for chunk in chunks {
        chunk.append_to_row_group(&mut row_group)?;
    }
    row_group.close()?;
    Ok(())
}

/// Where a Phase G writer closes its row groups.
enum RowGroupBoundaries {
    /// Close once the row group's encoded size reaches `target_bytes` (0 = after every bucket),
    /// and tell the follower each decision.
    Lead { target_bytes: u64, follower: Option<Sender<bool>> },
    /// Close exactly where the lead writer did. The sidecar follows the genotype writer, so the
    /// two files' row groups stay aligned 1:1 (export zips them) although their sizes differ.
    Follow(Receiver<bool>),
}

/// Drain one bucket batch per item into `writer`, several buckets per row group. Keeps the
/// `ArrowWriter`-built schema descriptor and the encoded ARROW:schema footer metadata, so the
/// file is what the ArrowWriter path would produce.
fn write_row_groups(
    writer: ArrowWriter<std::fs::File>,
    batches: Receiver<RecordBatch>,
    mut boundaries: RowGroupBoundaries,
) -> Result<()> {
    let (mut writer, factory) = writer
        .into_serialized_writer()
        .context("Failed to enter parallel-column writer mode")?;
    let mut open: Option<Vec<ArrowColumnWriter>> = None;
    let mut row_group_index = 0;
    for batch in batches {
        let column_writers = match open.as_mut() {
            Some(column_writers) => column_writers,
            None => open.insert(factory.create_column_writers(row_group_index)?),
        };
        write_batch_into(column_writers, &batch).context("Failed to write batch")?;
        let close = match &mut boundaries {
            RowGroupBoundaries::Lead { target_bytes, follower } => {
                let encoded_bytes: u64 = column_writers
                    .iter()
                    .map(|column_writer| column_writer.get_estimated_total_bytes() as u64)
                    .sum();
                let close = encoded_bytes >= *target_bytes;
                if let Some(sender) = follower
                    && sender.send(close).is_err()
                {
                    // The follower has exited; its own error surfaces when it is joined.
                    *follower = None;
                }
                close
            }
            RowGroupBoundaries::Follow(receiver) => receiver
                .recv()
                .context("the genotype writer stopped before closing this row group")?,
        };
        if close && let Some(column_writers) = open.take() {
            close_row_group(&mut writer, column_writers).context("Failed to close row group")?;
            row_group_index += 1;
        }
    }
    if let Some(column_writers) = open.take() {
        close_row_group(&mut writer, column_writers).context("Failed to close row group")?;
    }
    writer.close().context("Failed to close writer")?;
    Ok(())
}

/// A background worker draining items from a bounded channel through a `Result`-returning body.
/// If the body errors (e.g. the Parquet writer hits ENOSPC) or panics, the worker exits and
/// drops the receiver; the next [`send`](Self::send) observes the disconnect and returns the
/// worker's *real* error rather than the channel's opaque `SendError`. Without this the producer
/// reported a generic "writer terminated early" and returned before the join that held the true
/// cause, losing it. `label` names the worker in the fallback/panic messages.
struct BackgroundWorker<T: Send + 'static> {
    label: &'static str,
    tx: Option<SyncSender<T>>,
    handle: Option<JoinHandle<Result<()>>>,
}

impl<T: Send + 'static> BackgroundWorker<T> {
    fn spawn<F>(label: &'static str, capacity: usize, body: F) -> Self
    where
        F: FnOnce(Receiver<T>) -> Result<()> + Send + 'static,
    {
        let (tx, rx) = sync_channel::<T>(capacity);
        let handle = std::thread::spawn(move || body(rx));
        Self { label, tx: Some(tx), handle: Some(handle) }
    }

    /// Hand `item` to the worker. On a disconnected channel the worker has already exited, so
    /// join it and return its real error instead of a generic send failure.
    fn send(&mut self, item: T) -> Result<()> {
        let disconnected = match &self.tx {
            Some(tx) => tx.send(item).is_err(),
            None => true,
        };
        if disconnected {
            // The receiver is gone => the worker already returned. join() yields its real error
            // (e.g. "Failed to write batch: No space left on device"); only if it somehow exited
            // Ok do we fall back to the generic message.
            self.join()?;
            return Err(anyhow!("{} terminated early", self.label));
        }
        Ok(())
    }

    /// Close the channel and join the worker, propagating its result. Idempotent (a second call
    /// returns `Ok`).
    fn join(&mut self) -> Result<()> {
        self.tx = None; // drop the sender so the worker's `for item in rx` loop can finish
        match self.handle.take() {
            Some(handle) => match handle.join() {
                Ok(result) => result,
                Err(_) => Err(anyhow!("{} thread panicked", self.label)),
            },
            None => Ok(()),
        }
    }
}

/// Genotype every bucket of `sites` into `writer` with the obs-load prefetch and the
/// record_views reclaimer both active. Returns `(an, sample_count)` for each processed site in
/// bucket order. Owns the background writer and reclaimer threads and joins both before
/// returning. When `trace_sink` is `Some`, each bucket's traces are appended to the sink; the
/// production shard path passes `None`, paying no trace cost beyond the always-allocation-free
/// empty `Vec` (see `genotype_sites_to_batch_with_sidecar`). When `sidecar_writer` is `Some`, each
/// bucket's optional AD sidecar batch (`Some` iff the genotyper's `liftover` config is enabled) is
/// fed to a second background writer, producing a `format_fields.parquet` whose row groups are
/// identical in row-count to the primary genotype output; `None` (the liftover-off paths) writes
/// no sidecar and costs nothing beyond the dropped `Option`. A row group closes after the bucket
/// that brings its encoded genotype data to `row_group_bytes`.
#[allow(clippy::too_many_arguments)]
pub fn run_phaseg_pipeline(
    sites: &mut [UnifiedSite],
    buckets: &[BucketRange<'_>],
    sample_ids: &[Arc<str>],
    genotyper: &ColumnarGenotyper,
    writer: ArrowWriter<std::fs::File>,
    sidecar_writer: Option<ArrowWriter<std::fs::File>>,
    row_group_bytes: u64,
    mut trace_sink: Option<&mut Vec<GenotypeTrace>>,
) -> Result<(Vec<u32>, Vec<u32>)> {
    let num_buckets = buckets.len();
    let total_sites = sites.len();

    // Background writer thread: the single-threaded Parquet/ZSTD encode (the largest serial
    // slice of Phase G) overlaps the next bucket's obs-load + genotype. capacity 1
    // backpressures the main loop to <=2 batches in flight (memory bound preserved); the channel
    // FIFO keeps bucket order so the output is byte-identical to a synchronous write.
    let (boundary_sender, boundary_receiver) = match sidecar_writer {
        Some(_) => {
            let (sender, receiver) = channel::<bool>();
            (Some(sender), Some(receiver))
        }
        None => (None, None),
    };
    let mut writer_worker = BackgroundWorker::<RecordBatch>::spawn("genotype writer", 1, move |rx| {
        write_row_groups(
            writer,
            rx,
            RowGroupBoundaries::Lead { target_bytes: row_group_bytes, follower: boundary_sender },
        )
    });

    // Second background writer for the optional AD sidecar (`format_fields.parquet`), mirroring
    // the primary genotype writer_worker above so the sidecar's serial ZSTD encode also overlaps
    // the next bucket's obs-load + genotype instead of adding to the critical path. `None` when
    // liftover is disabled — no thread spawned, no cost.
    let mut sidecar_worker: Option<BackgroundWorker<RecordBatch>> =
        sidecar_writer.zip(boundary_receiver).map(|(writer, boundaries)| {
            BackgroundWorker::<RecordBatch>::spawn("format_fields sidecar writer", 1, move |rx| {
                write_row_groups(writer, rx, RowGroupBoundaries::Follow(boundaries))
                    .context("Failed to write the format_fields sidecar")
            })
        });

    // Background reclaimer thread: drops each bucket's transient record_views off the critical
    // path. capacity 1 bounds in-flight frees to ~2 buckets, preserving the memory bound.
    let mut reclaim_worker =
        BackgroundWorker::<ReclaimBatch>::spawn("record-view reclaimer", 1, |rx| {
            for batch in rx {
                drop(batch);
            }
            Ok(())
        });

    // Capacity is the full `sites` length. The shard caller passes the whole (global)
    // `all_sites` but its descriptors cover only this shard's buckets, so this over-reserves
    // by design — the returned vectors hold exactly one entry per processed (extended) site,
    // i.e. the shard's `entry.site_count`, NOT `total_sites`. The unwritten tail never faults
    // to RSS. (The streaming caller fills all sites, so there it is an exact reserve.)
    let mut an_per_site: Vec<u32> = Vec::with_capacity(total_sites);
    let mut sc_per_site: Vec<u32> = Vec::with_capacity(total_sites);

    let phaseg_loop_start = Instant::now();
    let mut obs_load_total = Duration::ZERO;
    let mut genotype_total = Duration::ZERO;
    let mut write_total = Duration::ZERO;
    let mut teardown_total = Duration::ZERO;

    // Prefetch pipeline: each iteration genotypes bucket b (already loaded) on the main thread
    // while a scoped thread loads bucket b+1 into its disjoint, contiguous tail slice. Bucket 0
    // has no prior genotype to overlap with, so it is loaded serially up front (the only
    // fully-unhidden obs-load, counted into obs_load_total).
    let mut pending_an_sc: (Vec<u32>, Vec<u32>) = (Vec::new(), Vec::new());
    if num_buckets > 0 {
        let first = &buckets[0];
        let prime_start = Instant::now();
        let (_, an0, sc0) = load_observations_into_sites_from_files(
            first.paths,
            &mut sites[first.lo..first.hi],
            sample_ids,
            None,
            false,
        )?;
        obs_load_total += prime_start.elapsed();
        pending_an_sc = (an0, sc0);
    }

    for b in 0..num_buckets {
        let lo = buckets[b].lo;
        let hi = buckets[b].hi;
        let mut genotype_elapsed = Duration::ZERO;
        let scope_start = Instant::now();
        let (batch, sidecar_batch, next_an_sc): BucketGenotypeOutput = {
            // split_at_mut proves the genotyped slice [lo, hi) and the prefetch's load slice
            // (the prefix of `tail`) never alias; the loader writes only its own slice and
            // shares no other mutable state, so the concurrent load + genotype is data-race free.
            let (_done, rest) = sites.split_at_mut(lo);
            let (geno_slice, tail) = rest.split_at_mut(hi - lo);
            std::thread::scope(|scope| -> Result<BucketGenotypeOutput> {
                    let loader = if b + 1 < num_buckets {
                        let next = &buckets[b + 1];
                        let load_slice = &mut tail[..(next.hi - next.lo)];
                        let next_paths = next.paths;
                        Some(scope.spawn(move || {
                            load_observations_into_sites_from_files(
                                next_paths, load_slice, sample_ids, None, false,
                            )
                        }))
                    } else {
                        None
                    };
                    let geno_start = Instant::now();
                    let (batch, sidecar_batch, mut bucket_traces) = genotyper
                        .genotype_sites_to_batch_with_sidecar(&*geno_slice, DEFAULT_SAMPLES_PER_BLOCK)
                        .context("Failed to create columnar genotype batch")?;
                    if let Some(sink) = trace_sink.as_deref_mut() {
                        sink.append(&mut bucket_traces);
                    }
                    genotype_elapsed = geno_start.elapsed();
                    // The scope joins all spawned threads on exit, so an early `?` above still
                    // waits for the loader (no detached thread). Propagate a loader panic and its
                    // inner load error.
                    let next_an_sc = match loader {
                        Some(handle) => {
                            let (_, an, sc) = handle
                                .join()
                                .map_err(|_| {
                                    anyhow!("observation prefetch loader thread panicked")
                                })??;
                            Some((an, sc))
                        }
                        None => None,
                    };
                    Ok((batch, sidecar_batch, next_an_sc))
                },
            )?
        };
        let scope_wall = scope_start.elapsed();
        genotype_total += genotype_elapsed;
        // Residual obs-load the pipeline could not hide: the wait for the loader beyond bucket
        // b's genotype window (zero when genotype >= load).
        obs_load_total += scope_wall.saturating_sub(genotype_elapsed);

        let write_start = Instant::now();
        writer_worker.send(batch)?;
        if let Some(worker) = sidecar_worker.as_mut() {
            let sidecar_batch = sidecar_batch
                .context("liftover is on but the genotyper returned no sidecar batch")?;
            if let Err(sidecar_error) = worker.send(sidecar_batch) {
                // The sidecar waits on the genotype writer's row-group decisions, so a failed
                // genotype writer stops it too; that failure is the one to report.
                writer_worker.join()?;
                return Err(sidecar_error);
            }
        }
        write_total += write_start.elapsed();

        let teardown_start = Instant::now();
        // pending_an_sc holds bucket b's AN/sample-count (loaded last iteration / by the prime);
        // extend by slice so the value survives for the next iteration's reassignment. Order is
        // preserved: buckets are genotyped sequentially.
        an_per_site.extend_from_slice(&pending_an_sc.0);
        sc_per_site.extend_from_slice(&pending_an_sc.1);
        let reclaim_batch: ReclaimBatch = sites[lo..hi]
            .iter_mut()
            .map(|site| std::mem::take(&mut site.record_views))
            .collect();
        reclaim_worker.send(reclaim_batch)?;
        teardown_total += teardown_start.elapsed();
        if let Some(next) = next_an_sc {
            pending_an_sc = next;
        }

        let done = b + 1;
        let elapsed = phaseg_loop_start.elapsed();
        let eta = Duration::from_secs_f64(
            elapsed.as_secs_f64() / done as f64 * (num_buckets - done) as f64,
        );
        info!(
            "Phase G: {}/{} buckets | elapsed {} | ETA {}",
            done,
            num_buckets,
            glnexus_storage::ProgressTracker::format_duration(elapsed),
            glnexus_storage::ProgressTracker::format_duration(eta),
        );
    }

    // Close the channels so the writer drains + closes the Parquet file and the reclaimer frees
    // the last 1-2 in-flight batches, then join and propagate any error.
    let drain_start = Instant::now();
    writer_worker.join()?;
    if let Some(mut worker) = sidecar_worker {
        worker.join()?;
    }
    reclaim_worker.join()?;
    let drain_s = drain_start.elapsed().as_secs_f64();

    let phaseg_wall = phaseg_loop_start.elapsed().as_secs_f64();
    let obs_s = obs_load_total.as_secs_f64();
    let geno_s = genotype_total.as_secs_f64();
    let write_s = write_total.as_secs_f64();
    let teardown_s = teardown_total.as_secs_f64();
    let residual_s = phaseg_wall - obs_s - geno_s - write_s - teardown_s - drain_s;
    info!(
        "Phase G step breakdown over {} buckets ({:.0} cores): \
         obs-load(prefetch-stall) {:.1}s ({:.0}%) | genotype {:.1}s ({:.0}%) | \
         write-stall(overlapped) {:.1}s ({:.0}%) | teardown(serial) {:.1}s ({:.0}%) | \
         drain(serial) {:.1}s ({:.0}%) | residual {:.1}s ({:.0}%) | total {:.1}s",
        num_buckets,
        std::thread::available_parallelism().map(|n| n.get()).unwrap_or(0),
        obs_s, obs_s / phaseg_wall * 100.0,
        geno_s, geno_s / phaseg_wall * 100.0,
        write_s, write_s / phaseg_wall * 100.0,
        teardown_s, teardown_s / phaseg_wall * 100.0,
        drain_s, drain_s / phaseg_wall * 100.0,
        residual_s, residual_s / phaseg_wall * 100.0,
        phaseg_wall,
    );

    Ok((an_per_site, sc_per_site))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Mutex;

    use arrow::array::{ArrayRef, UInt64Array};
    use arrow::compute::concat_batches;
    use arrow::datatypes::{DataType, Field, Schema};
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    fn schema(name: &str) -> Arc<Schema> {
        Arc::new(Schema::new(vec![Field::new(name, DataType::UInt64, false)]))
    }

    fn bucket(name: &str, first: u64, rows: u64) -> RecordBatch {
        // Incompressible values, so the encoded size tracks the row count.
        let values = (first..first + rows).map(|v| v.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let column: ArrayRef = Arc::new(UInt64Array::from_iter_values(values));
        RecordBatch::try_new(schema(name), vec![column]).expect("batch")
    }

    /// Runs one lead writer and one follower over the same bucket sizes, as Phase G does for the
    /// genotype store and its sidecar. Returns each file's row-group row counts and data.
    fn write_pair(
        dir: &std::path::Path,
        bucket_rows: &[u64],
        target_bytes: u64,
    ) -> [(Vec<i64>, Vec<i64>, RecordBatch); 2] {
        let lead_path = dir.join("lead.parquet");
        let follow_path = dir.join("follow.parquet");
        let lead = ArrowWriter::try_new(std::fs::File::create(&lead_path).expect("create"), schema("a"), None)
            .expect("writer");
        let follow = ArrowWriter::try_new(std::fs::File::create(&follow_path).expect("create"), schema("b"), None)
            .expect("writer");
        let (boundary_sender, boundary_receiver) = channel::<bool>();
        let (lead_sender, lead_batches) = sync_channel::<RecordBatch>(1);
        let (follow_sender, follow_batches) = sync_channel::<RecordBatch>(1);
        let lead_thread = std::thread::spawn(move || {
            write_row_groups(
                lead,
                lead_batches,
                RowGroupBoundaries::Lead { target_bytes, follower: Some(boundary_sender) },
            )
        });
        let follow_thread = std::thread::spawn(move || {
            write_row_groups(follow, follow_batches, RowGroupBoundaries::Follow(boundary_receiver))
        });
        let mut first = 0;
        for &rows in bucket_rows {
            lead_sender.send(bucket("a", first, rows)).expect("send");
            // The follower's rows differ in content (different seed), never in count.
            follow_sender.send(bucket("b", first + 1, rows)).expect("send");
            first += rows;
        }
        drop((lead_sender, follow_sender));
        lead_thread.join().expect("lead thread").expect("lead writer");
        follow_thread.join().expect("follow thread").expect("follow writer");

        [lead_path, follow_path].map(|path| {
            let builder = ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&path).expect("open"))
                .expect("reader");
            let row_groups = builder.metadata().row_groups();
            let rows: Vec<i64> = row_groups.iter().map(|group| group.num_rows()).collect();
            let sizes: Vec<i64> = row_groups.iter().map(|group| group.compressed_size()).collect();
            let file_schema = Arc::clone(builder.schema());
            let batches: Vec<RecordBatch> =
                builder.build().expect("build").collect::<std::result::Result<_, _>>().expect("read");
            (rows, sizes, concat_batches(&file_schema, &batches).expect("concat"))
        })
    }

    #[test]
    fn zero_target_writes_one_row_group_per_bucket() {
        let dir = tempfile::tempdir().expect("tempdir");
        let [(lead_rows, _, _), (follow_rows, _, _)] = write_pair(dir.path(), &[3, 5, 2], 0);
        assert_eq!(lead_rows, vec![3, 5, 2]);
        assert_eq!(follow_rows, vec![3, 5, 2]);
    }

    #[test]
    fn buckets_merge_up_to_the_target_and_the_sidecar_follows() {
        let dir = tempfile::tempdir().expect("tempdir");
        let bucket_rows = [4000, 4000, 4000, 4000, 4000, 4000, 4000, 1000];
        // ~8 bytes per incompressible u64: about 2.5 buckets per row group.
        let target_bytes = 80_000;
        let [(lead_rows, lead_sizes, lead_data), (follow_rows, _, follow_data)] =
            write_pair(dir.path(), &bucket_rows, target_bytes);

        assert!(lead_rows.len() < bucket_rows.len(), "buckets must merge: {lead_rows:?}");
        assert_eq!(follow_rows, lead_rows, "sidecar row groups must align with the genotype file's");
        assert_eq!(lead_rows.iter().sum::<i64>(), 29_000);
        let expected: Vec<RecordBatch> = bucket_rows
            .iter()
            .scan(0, |first, &rows| {
                let batch = bucket("a", *first, rows);
                *first += rows;
                Some(batch)
            })
            .collect();
        assert_eq!(lead_data, concat_batches(&schema("a"), &expected).expect("concat"));
        assert_eq!(follow_data.num_rows(), 29_000);

        // Every closed row group (all but the last) is big enough that the COLLECT splice copies it.
        let close_at = crate::sharding::splice_close_at(target_bytes);
        let sizes: Vec<u64> = lead_sizes.iter().map(|&size| size as u64).collect();
        let (closed, _last) = sizes.split_at(sizes.len() - 1);
        let plan = crate::sharding::plan_row_group_runs(closed, close_at);
        assert!(plan.iter().all(|run| run.len() == 1), "Phase G row groups would be merged again: {sizes:?}");
    }

    #[test]
    fn send_surfaces_worker_real_error_on_disconnect() {
        // The worker fails on item 3 (the writer's ENOSPC analog) and exits. A producer send that
        // races the exit must surface the worker's real error, not a generic "terminated early".
        let mut worker = BackgroundWorker::<u32>::spawn("test sink", 1, |rx| {
            for item in rx {
                if item == 3 {
                    anyhow::bail!("boom on item 3");
                }
            }
            Ok(())
        });
        let mut observed = None;
        for item in 0..100u32 {
            if let Err(error) = worker.send(item) {
                observed = Some(error);
                break;
            }
        }
        let error = observed.expect("a send should eventually observe the worker's failure");
        assert!(
            error.to_string().contains("boom on item 3"),
            "expected the worker's real error, got: {error}"
        );
    }

    #[test]
    fn worker_processes_all_items_in_order_then_joins_ok() {
        let seen = Arc::new(Mutex::new(Vec::new()));
        let sink = Arc::clone(&seen);
        let mut worker = BackgroundWorker::<u32>::spawn("test sink", 1, move |rx| {
            for item in rx {
                sink.lock().expect("lock").push(item);
            }
            Ok(())
        });
        for item in 0..5u32 {
            worker.send(item).expect("send should succeed");
        }
        worker.join().expect("clean join");
        assert_eq!(*seen.lock().expect("lock"), vec![0, 1, 2, 3, 4]);
    }

    #[test]
    fn join_surfaces_worker_error_when_no_send_raced_it() {
        // A worker that errors after draining everything: no send observes the disconnect, so the
        // error must come out of join() at drain time (the end-of-pipeline path).
        let mut worker = BackgroundWorker::<u32>::spawn("test sink", 1, |rx| {
            for _ in rx {}
            anyhow::bail!("boom at close");
        });
        worker.send(1).expect("send should succeed");
        let error = worker.join().expect_err("join should surface the worker error");
        assert!(
            error.to_string().contains("boom at close"),
            "expected the worker's real error, got: {error}"
        );
    }
}
