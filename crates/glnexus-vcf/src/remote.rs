//! Remote gVCF reads from S3-compatible object stores.
//!
//! `s3://bucket/key` entries are read with index-aware BGZF range requests:
//! the `.tbi`/`.csi` index is fetched whole and parsed, then only the queried
//! region's compressed byte ranges are fetched and handed to the same noodles
//! indexed reader the local path uses.

use std::io::{self, Read, Seek, SeekFrom};
use std::sync::{Mutex, OnceLock};

use anyhow::{bail, Context, Result};
use glnexus_core::region::Region;
use noodles::core::Region as NoodlesRegion;
use noodles::vcf::{self as vcf, Header};

#[allow(clippy::len_without_is_empty)]
/// The one network primitive: fetch a byte range of a fixed-size object.
/// Implementors handle the actual transport (S3, or in-tests an in-memory/local source).
pub(crate) trait RangeFetcher: Send + Sync {
    /// Total object size in bytes.
    fn len(&self) -> u64;
    /// Fetch `length` bytes starting at `start`. May return fewer only at EOF.
    fn fetch_range(&self, start: u64, length: u64) -> io::Result<Vec<u8>>;
}

/// `Read + Seek` view over a remote object with single-window read-ahead.
/// A read inside the current buffer is served locally; a miss issues one
/// `fetch_range` of up to `window` bytes from the current position.
pub(crate) struct S3Object<F: RangeFetcher> {
    fetcher: F,
    length: u64,
    position: u64,
    buffer: Vec<u8>,
    buffer_start: u64,
    window: u64,
}

impl<F: RangeFetcher> S3Object<F> {
    pub(crate) fn new(fetcher: F) -> Self {
        Self::with_window(fetcher, 4 * 1024 * 1024)
    }

    pub(crate) fn with_window(fetcher: F, window: u64) -> Self {
        let length = fetcher.len();
        Self {
            fetcher,
            length,
            position: 0,
            buffer: Vec::new(),
            buffer_start: 0,
            window: window.max(1),
        }
    }
}

impl<F: RangeFetcher> Read for S3Object<F> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if self.position >= self.length || out.is_empty() {
            return Ok(0);
        }
        let buffer_end = self.buffer_start + self.buffer.len() as u64;
        if self.position < self.buffer_start || self.position >= buffer_end {
            let want = self.window.min(self.length - self.position);
            self.buffer = self.fetcher.fetch_range(self.position, want)?;
            self.buffer_start = self.position;
            if self.buffer.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "range fetch returned no bytes before end of object",
                ));
            }
        }
        let offset = (self.position - self.buffer_start) as usize;
        let available = &self.buffer[offset..];
        let n = available.len().min(out.len());
        out[..n].copy_from_slice(&available[..n]);
        self.position += n as u64;
        Ok(n)
    }
}

impl<F: RangeFetcher> Seek for S3Object<F> {
    fn seek(&mut self, from: SeekFrom) -> io::Result<u64> {
        let target: i64 = match from {
            SeekFrom::Start(offset) => i64::try_from(offset)
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "seek offset out of range"))?,
            SeekFrom::End(offset) => {
                let length = i64::try_from(self.length)
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "object length out of range"))?;
                length
                    .checked_add(offset)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "seek offset out of range"))?
            }
            SeekFrom::Current(offset) => {
                let position = i64::try_from(self.position)
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "position out of range"))?;
                position
                    .checked_add(offset)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "seek offset out of range"))?
            }
        };
        if target < 0 {
            return Err(io::Error::new(io::ErrorKind::InvalidInput, "seek before start"));
        }
        self.position = target as u64;
        Ok(self.position)
    }
}

/// Parse an `s3://bucket/key` URL into `(bucket, key)`.
/// Returns `None` for any non-`s3://` string or a URL missing a bucket or key.
pub(crate) fn parse_s3_url(url: &str) -> Option<(String, String)> {
    let rest = url.strip_prefix("s3://")?;
    let (bucket, key) = rest.split_once('/')?;
    if bucket.is_empty() || key.is_empty() {
        return None;
    }
    Some((bucket.to_string(), key.to_string()))
}

/// Process-wide tokio runtime + S3 client, built once on first remote access.
struct RemoteCtx {
    runtime: tokio::runtime::Runtime,
    client: aws_sdk_s3::Client,
}

static REMOTE_CTX: OnceLock<RemoteCtx> = OnceLock::new();
static INIT_LOCK: Mutex<()> = Mutex::new(());

fn remote_ctx() -> Result<&'static RemoteCtx> {
    if let Some(ctx) = REMOTE_CTX.get() {
        return Ok(ctx);
    }
    let _guard = INIT_LOCK
        .lock()
        .map_err(|_| anyhow::anyhow!("remote context init lock poisoned"))?;
    if let Some(ctx) = REMOTE_CTX.get() {
        return Ok(ctx);
    }
    let runtime = tokio::runtime::Builder::new_multi_thread()
        .enable_all()
        .build()
        .context("build tokio runtime for S3")?;
    // Build the AWS config on the private runtime via spawn+block (see
    // `block_on_remote`): `remote_ctx` may first be reached from the tokio
    // worker thread (rayon work-stealing), where `runtime.block_on` would panic.
    let config = block_on_remote(
        "load AWS config",
        &runtime,
        aws_config::load_defaults(aws_config::BehaviorVersion::latest()),
    )
    .map_err(|e| anyhow::anyhow!(e))?;
    // Override the SDK's connect-timeout-only default (see SDK_READ_TIMEOUT) so a
    // request that connects and then stalls fails its attempt instead of hanging.
    let timeouts = aws_sdk_s3::config::timeout::TimeoutConfig::builder()
        .read_timeout(SDK_READ_TIMEOUT)
        .operation_attempt_timeout(SDK_ATTEMPT_TIMEOUT)
        .build();
    let client = aws_sdk_s3::Client::from_conf(
        aws_sdk_s3::config::Builder::from(&config).timeout_config(timeouts).build(),
    );
    // First writer wins; a losing race would only drop a redundant client.
    let _ = REMOTE_CTX.set(RemoteCtx { runtime, client });
    REMOTE_CTX
        .get()
        .ok_or_else(|| anyhow::anyhow!("remote context unexpectedly unset after init"))
}

/// Drive an S3 future to completion on the dedicated remote runtime, from any
/// caller thread. We `spawn` onto the private runtime and block the caller on a
/// std channel rather than calling `block_on`/`enter` on the current thread.
///
/// Rationale: the discovery pipeline runs synchronously inside `#[tokio::main]`
/// (`src/main.rs:293`) and fans out with rayon. rayon work-stealing can run a
/// per-sample closure — and thus an S3 `fetch_range` — on the tokio worker
/// thread itself; calling `Runtime::block_on` on a thread that is already inside
/// a runtime panics ("cannot start a runtime from within a runtime"). Spawning
/// onto the private runtime and parking on a channel avoids that entirely, and
/// keeps every request on a single runtime so the SDK's connection pool stays
/// valid. The future owns its inputs (clone the client + keys), never borrows.
///
/// The wait is BOUNDED by [`REMOTE_TASK_TIMEOUT`]. An unbounded `recv()` here
/// deadlocked a whole 80k AWS run: four rayon workers per job sat in this
/// `recv()` forever inside `query_region`/`open_remote` while every tokio worker
/// was parked and no S3 socket was open — the spawned future had stopped being
/// driven, so it neither completed nor failed. The caller's retry never engaged
/// (the operation never *returned*), the main thread waited on the rayon latch
/// behind those four samples, and the job wedged with 0% CPU until it was killed.
/// Returning a timeout instead turns that state into an ordinary retryable
/// error, which [`with_remote_retry`] re-issues from scratch.
///
/// On timeout the receiver is dropped while the spawned task may still be alive;
/// its `send` then fails harmlessly (already ignored) and the task is detached,
/// so a stuck attempt costs one abandoned future, not a stuck thread.
fn block_on_remote<F, T>(
    what: &str,
    runtime: &tokio::runtime::Runtime,
    future: F,
) -> io::Result<T>
where
    F: std::future::Future<Output = T> + Send + 'static,
    T: Send + 'static,
{
    block_on_remote_bounded(what, runtime, future, REMOTE_TASK_TIMEOUT)
}

/// [`block_on_remote`] with the timeout injected, so the give-up path is unit-testable
/// without a 120s wait (same split as `retry_remote` vs `with_remote_retry`).
fn block_on_remote_bounded<F, T>(
    what: &str,
    runtime: &tokio::runtime::Runtime,
    future: F,
    timeout: std::time::Duration,
) -> io::Result<T>
where
    F: std::future::Future<Output = T> + Send + 'static,
    T: Send + 'static,
{
    let (sender, receiver) = std::sync::mpsc::sync_channel(1);
    runtime.spawn(async move {
        let _ = sender.send(future.await);
    });
    receiver.recv_timeout(timeout).map_err(|error| match error {
        std::sync::mpsc::RecvTimeoutError::Timeout => io::Error::new(
            io::ErrorKind::TimedOut,
            format!("{what}: no response after {}s", timeout.as_secs()),
        ),
        std::sync::mpsc::RecvTimeoutError::Disconnected => {
            io::Error::other(format!("{what}: remote S3 task aborted before completion"))
        }
    })
}

/// Ceiling on how long one spawned S3 future may take before the calling thread
/// gives up on it and lets [`with_remote_retry`] re-issue the request. Deliberately
/// far above any healthy latency — measured per-sample S3 latency at 512-way
/// concurrency is ~2.4s, and a ranged BGZF fetch is a few MB — so it never fires on
/// a merely slow read; it exists solely to convert an indefinitely-stalled future
/// into a retryable error. With `MAX_REMOTE_ATTEMPTS` a truly dead endpoint now
/// fails the region loudly in bounded time instead of hanging the run forever.
const REMOTE_TASK_TIMEOUT: std::time::Duration = std::time::Duration::from_secs(120);

/// Per-attempt ceilings handed to the AWS SDK itself, so a stall inside `send()`
/// surfaces as an SDK error before the coarser [`REMOTE_TASK_TIMEOUT`] backstop
/// fires. The SDK's own default `TimeoutConfig` sets ONLY a connect timeout
/// (3.1s) — no read or attempt timeout — so without these a request that connects
/// and then goes quiet has nothing to break it. Response-body streaming happens
/// after `send()` returns and is covered by the SDK's stalled-stream protection
/// plus `REMOTE_TASK_TIMEOUT`, not by these.
const SDK_READ_TIMEOUT: std::time::Duration = std::time::Duration::from_secs(30);
const SDK_ATTEMPT_TIMEOUT: std::time::Duration = std::time::Duration::from_secs(60);

/// Max attempts (1 initial + retries) for a single remote request. A transient
/// failure must not permanently drop a sample's data: on the chr22 4021-sample
/// run a single mid-stream "read range body: streaming error" zeroed one whole
/// sample (100% no-call), because the AWS SDK's request-level retry does NOT
/// cover failures while the response body is being streamed (`body.collect()`) —
/// the stream is already partly consumed and cannot be transparently replayed.
/// Each attempt here re-issues the entire request; ranged GETs and HEAD/whole-GET
/// are idempotent, so replay is safe.
const MAX_REMOTE_ATTEMPTS: u32 = 5;

/// Exponential backoff before the `attempt`-th retry (1-based): 100, 200, 400,
/// 800ms, … capped at 5s.
fn remote_backoff(attempt: u32) -> std::time::Duration {
    let shift = (attempt.saturating_sub(1)).min(20);
    let millis = 100u64.saturating_mul(1u64 << shift).min(5_000);
    std::time::Duration::from_millis(millis)
}

/// A failed remote operation, tagged with whether re-issuing the identical
/// request could ever change the answer.
///
/// `terminal` means the store gave a definitive "no". Retrying one of those only
/// delays the report and floods the log: on the 2026-09-10 production run every
/// archived sample burned all `MAX_REMOTE_ATTEMPTS` against `InvalidObjectState`
/// — an answer fixed until someone issues `restore-object` — producing 2,865 log
/// lines in 7 seconds that still never named the cause.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct RemoteFailure {
    message: String,
    terminal: bool,
}

impl RemoteFailure {
    fn retryable(message: impl Into<String>) -> Self {
        Self { message: message.into(), terminal: false }
    }

    fn terminal(message: impl Into<String>) -> Self {
        Self { message: message.into(), terminal: true }
    }
}

impl std::fmt::Display for RemoteFailure {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(&self.message)
    }
}

/// S3 error codes for which re-issuing the same request cannot succeed. Anything
/// not listed stays retryable — throttling (`SlowDown`), 5xx and transport
/// failures are exactly what the ladder exists for, and defaulting to "retry"
/// means a code AWS adds later can never become silently fatal here.
fn s3_code_is_terminal(code: &str) -> bool {
    matches!(
        code,
        // GetObject against a GLACIER/DEEP_ARCHIVE object that has not been
        // restored. Deterministic until `restore-object` completes.
        "InvalidObjectState"
            | "AccessDenied"
            | "AllAccessDisabled"
            | "NoSuchBucket"
            | "InvalidBucketName"
    )
}

/// Render an SDK error with the detail an operator needs, and classify it.
///
/// `SdkError`'s own `Display` is only the bare category — a service response
/// renders as the single word "service error" — while the S3 error code lives in
/// the service error's metadata. Discarding it is what left the 2026-09-10
/// archived-object outage showing 527 identical `GetObject: service error` lines
/// and no way to tell throttling from an unrestored object; the bucket had no
/// CloudTrail data events, so the code existed nowhere else either.
fn describe_sdk_error<E>(
    operation: &str,
    error: &aws_sdk_s3::error::SdkError<E, aws_sdk_s3::config::http::HttpResponse>,
) -> RemoteFailure
where
    E: aws_sdk_s3::error::ProvideErrorMetadata + std::error::Error + 'static,
{
    match error.as_service_error() {
        Some(service_error) => {
            let http_status = error
                .raw_response()
                .map(|response| response.status().as_u16())
                .unwrap_or(0);
            classify_service_error(operation, service_error.code(), service_error.message(), http_status)
        }
        // Not a modelled service response (dispatch/timeout/construction): the
        // cause is down the source chain, which `DisplayErrorContext` walks.
        None => RemoteFailure::retryable(format!(
            "{operation}: {}",
            aws_sdk_s3::error::DisplayErrorContext(error)
        )),
    }
}

/// A service response carries its S3 error code in the body, and a HEAD
/// response has no body: every HEAD failure other than the modelled 404 arrives
/// with no code, leaving the HTTP status as the only evidence. On 2026-09-23 a
/// job role missing a bucket grant got 403 on every sample in that bucket and
/// logged "UnknownServiceError: no message", five times each.
fn classify_service_error(
    operation: &str,
    code: Option<&str>,
    message: Option<&str>,
    http_status: u16,
) -> RemoteFailure {
    match code {
        Some(code) => {
            let detail = message.unwrap_or("no message");
            let rendered = format!("{operation}: {code}: {detail}");
            if s3_code_is_terminal(code) {
                RemoteFailure::terminal(rendered)
            } else {
                RemoteFailure::retryable(rendered)
            }
        }
        None if http_status == 403 => RemoteFailure::terminal(format!(
            "{operation}: HTTP 403 Forbidden (access denied; the response carried no S3 error code)"
        )),
        None => RemoteFailure::retryable(format!(
            "{operation}: HTTP {http_status} (the response carried no S3 error code)"
        )),
    }
}

/// Retry a fallible remote operation with backoff. `attempt_op` is re-invoked
/// from scratch each try (it must re-issue the request, not resume a stream);
/// `sleep` is injected (real backoff in production, no-op in tests) so the
/// retry/counting logic is unit-testable without real time. A terminal failure
/// returns immediately, unannotated — it was never retried, so an attempt count
/// would misreport what happened. On exhaustion of a retryable failure the last
/// error is returned annotated with the attempt count.
fn retry_remote<T>(
    what: &str,
    max_attempts: u32,
    mut attempt_op: impl FnMut() -> std::result::Result<T, RemoteFailure>,
    mut sleep: impl FnMut(u32),
) -> std::result::Result<T, RemoteFailure> {
    let mut attempt = 1u32;
    loop {
        match attempt_op() {
            Ok(value) => return Ok(value),
            Err(error) => {
                if error.terminal {
                    return Err(error);
                }
                if attempt >= max_attempts {
                    let annotated = format!("{error} (after {attempt} attempts)");
                    return Err(RemoteFailure { message: annotated, terminal: false });
                }
                tracing::warn!(
                    "{what}: attempt {attempt}/{max_attempts} failed: {error}; retrying"
                );
                sleep(attempt);
                attempt += 1;
            }
        }
    }
}

/// Production retry: `MAX_REMOTE_ATTEMPTS` with real exponential backoff.
fn with_remote_retry<T>(
    what: &str,
    attempt_op: impl FnMut() -> std::result::Result<T, RemoteFailure>,
) -> std::result::Result<T, RemoteFailure> {
    retry_remote(what, MAX_REMOTE_ATTEMPTS, attempt_op, |attempt| {
        std::thread::sleep(remote_backoff(attempt))
    })
}

/// Collapse the `block_on_remote` transport error into the operation's error
/// channel so both compose through `retry_remote` as one result. A transport
/// failure (timeout, aborted task) is always retryable.
fn flatten_remote<T>(
    outcome: io::Result<std::result::Result<T, RemoteFailure>>,
) -> std::result::Result<T, RemoteFailure> {
    match outcome {
        Ok(inner) => inner,
        Err(transport) => Err(RemoteFailure::retryable(transport.to_string())),
    }
}

/// A parsed binning index for a remote object (either `.tbi` or `.csi`).
pub(crate) enum RemoteIndex {
    Tabix(noodles::tabix::Index),
    Csi(noodles::csi::Index),
}

pub(crate) fn parse_tabix_index(bytes: Vec<u8>) -> Result<RemoteIndex> {
    let mut reader = noodles::tabix::io::Reader::new(io::Cursor::new(bytes));
    let index = reader.read_index().context("parse tabix (.tbi) index")?;
    Ok(RemoteIndex::Tabix(index))
}

pub(crate) fn parse_csi_index(bytes: Vec<u8>) -> Result<RemoteIndex> {
    let mut reader = noodles::csi::io::Reader::new(io::Cursor::new(bytes));
    let index = reader.read_index().context("parse CSI (.csi) index")?;
    Ok(RemoteIndex::Csi(index))
}

/// Fetch a whole object; `Ok(None)` if it does not exist, `Err` on other failures.
/// SDK error types stay inside the spawned future (reduced to `String`) so they
/// never need to satisfy `anyhow::Error::new`'s `Send + Sync` bounds.
fn get_object_bytes_opt(bucket: &str, key: &str) -> Result<Option<Vec<u8>>> {
    let ctx = remote_ctx()?;
    let what = format!("GetObject s3://{bucket}/{key}");
    // `Ok(None)` (NoSuchKey) is a definitive answer and is NOT retried; only a
    // transient `Err` (network / body-streaming failure) triggers a re-issue.
    let outcome: std::result::Result<Option<Vec<u8>>, RemoteFailure> = with_remote_retry(&what, || {
        let client = ctx.client.clone();
        let bucket_owned = bucket.to_string();
        let key_owned = key.to_string();
        flatten_remote(block_on_remote(&what, &ctx.runtime, async move {
            match client
                .get_object()
                .bucket(&bucket_owned)
                .key(&key_owned)
                .send()
                .await
            {
                Ok(response) => {
                    let aggregated = response
                        .body
                        .collect()
                        .await
                        .map_err(|e| RemoteFailure::retryable(format!("read body: {e}")))?;
                    Ok(Some(aggregated.to_vec()))
                }
                // AWS and S3-compatible stores (incl. Garage) return NoSuchKey for
                // a missing object. A 403 from a store lacking ListBucket would
                // surface as an error instead — acceptable for the AWS-with-creds
                // primary target; revisit if a restricted Garage bucket needs it.
                Err(error) => {
                    let absent = error
                        .as_service_error()
                        .map(|service_error| service_error.is_no_such_key())
                        .unwrap_or(false);
                    if absent {
                        Ok(None)
                    } else {
                        Err(describe_sdk_error("GetObject", &error))
                    }
                }
            }
        }))
    });
    outcome.map_err(|failure| anyhow::anyhow!("s3://{bucket}/{key}: {failure}"))
}

/// Drain an indexed reader's records for a region. Shared by every fetcher
/// type; monomorphized for local files and for S3-backed `S3Object`.
pub(crate) fn collect_region_records<X>(
    mut reader: vcf::io::IndexedReader<noodles::bgzf::io::Reader<X>>,
    header: &Header,
    region: &Region,
    source_label: &str,
) -> Result<Vec<vcf::Record>>
where
    X: Read + Seek,
{
    // Advance past the header; the parsed header is supplied by the caller.
    let _ = reader.read_header()?;

    let region_string = region.to_region_string();
    let noodles_region: NoodlesRegion = region_string
        .parse()
        .with_context(|| format!("invalid region string: {region_string}"))?;

    let mut query = reader
        .query(header, &noodles_region)
        .with_context(|| format!("query region {region_string} in {source_label}"))?;

    let mut records = Vec::new();
    let mut record = vcf::Record::default();
    loop {
        match query.read_record(&mut record) {
            Ok(0) => break,
            Ok(_) => records.push(std::mem::take(&mut record)),
            Err(e) => {
                bail!("parse record in region {region_string} from {source_label}: {e}")
            }
        }
    }
    Ok(records)
}

fn build_indexed_reader<F: RangeFetcher>(
    fetcher: F,
    index: &RemoteIndex,
) -> Result<vcf::io::IndexedReader<noodles::bgzf::io::Reader<S3Object<F>>>> {
    let object = S3Object::new(fetcher);
    let builder = vcf::io::indexed_reader::Builder::default();
    let reader = match index {
        RemoteIndex::Tabix(idx) => builder.set_index(idx.clone()).build_from_reader(object)?,
        RemoteIndex::Csi(idx) => builder.set_index(idx.clone()).build_from_reader(object)?,
    };
    Ok(reader)
}

/// Read and parse the VCF header from a remote object.
pub(crate) fn read_remote_header<F: RangeFetcher>(
    fetcher: F,
    index: &RemoteIndex,
) -> Result<Header> {
    let mut reader = build_indexed_reader(fetcher, index)?;
    let header = reader.read_header().context("read remote VCF header")?;
    Ok(header)
}

/// Query a region of a remote object, returning its records.
pub(crate) fn query_remote_region<F: RangeFetcher>(
    fetcher: F,
    index: &RemoteIndex,
    header: &Header,
    region: &Region,
    source_label: &str,
) -> Result<Vec<vcf::Record>> {
    let reader = build_indexed_reader(fetcher, index)?;
    collect_region_records(reader, header, region, source_label)
}

/// Fetch and parse the index for `key`. Probe order matches htslib (`.csi`
/// first, then `.tbi`) for faithfulness with the C++ GLnexus reference path.
pub(crate) fn fetch_remote_index(bucket: &str, key: &str) -> Result<RemoteIndex> {
    let csi_key = format!("{key}.csi");
    if let Some(bytes) = get_object_bytes_opt(bucket, &csi_key)? {
        return parse_csi_index(bytes);
    }
    let tbi_key = format!("{key}.tbi");
    if let Some(bytes) = get_object_bytes_opt(bucket, &tbi_key)? {
        return parse_tabix_index(bytes);
    }
    bail!("no .csi or .tbi index found for s3://{bucket}/{key}");
}

/// Whether `GetObject` can actually read an object that `HeadObject` reports as
/// present.
///
/// These are not the same question, and the gap is the whole reason this type
/// exists: HEAD SUCCEEDS on an archived object — it returns the storage class
/// and restore state rather than failing — so a presence-only pre-flight logged
/// `All 1093 VCF indexes verified` and the run then aborted 8 seconds later,
/// one `InvalidObjectState` at a time.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum ObjectReadiness {
    Readable,
    /// In an asynchronous archive tier with no restore requested.
    NeedsRestore { storage_class: String },
    /// `restore-object` has been issued but the object has not finished thawing.
    RestoreInProgress { storage_class: String },
}

/// Classify a `HeadObject` storage class + `Restore` header.
///
/// Only `GLACIER` and `DEEP_ARCHIVE` need an asynchronous restore. `GLACIER_IR`
/// (Instant Retrieval) serves `GetObject` directly and must not be flagged.
///
/// Known gap: an `INTELLIGENT_TIERING` object sitting in the Archive Access or
/// Deep Archive Access tier also fails `GetObject` with `InvalidObjectState`,
/// but HEAD reports its class as plain `INTELLIGENT_TIERING`, so it is
/// indistinguishable here. That case now surfaces on the read path as a named,
/// non-retried `InvalidObjectState` rather than as "service error".
fn archive_readiness(storage_class: Option<&str>, restore: Option<&str>) -> ObjectReadiness {
    let class = match storage_class {
        Some(class @ ("GLACIER" | "DEEP_ARCHIVE")) => class,
        _ => return ObjectReadiness::Readable,
    };
    match restore {
        None => ObjectReadiness::NeedsRestore { storage_class: class.to_string() },
        Some(header) if header.contains(r#"ongoing-request="true""#) => {
            ObjectReadiness::RestoreInProgress { storage_class: class.to_string() }
        }
        // `ongoing-request="false"` plus an expiry date: thawed and readable
        // until that date passes.
        Some(_) => ObjectReadiness::Readable,
    }
}

/// Why a sample cannot be read, as determined before any region work starts.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum SampleBlocker {
    MissingData { object: String },
    MissingIndex { object: String },
    Archived { object: String, storage_class: String, restoring: bool },
    /// S3 gave a definitive "no" to the probe itself, e.g. a 403.
    Refused { object: String, detail: String },
}

impl SampleBlocker {
    /// True for the blockers a restore would clear, so the caller can decide
    /// whether the `restore-object` hint is worth printing.
    pub(crate) fn is_archived(&self) -> bool {
        matches!(self, SampleBlocker::Archived { .. })
    }

    /// True for the blockers a permission grant would clear.
    pub(crate) fn is_refused(&self) -> bool {
        matches!(self, SampleBlocker::Refused { .. })
    }
}

impl std::fmt::Display for SampleBlocker {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SampleBlocker::MissingData { object } => write!(formatter, "gVCF not found: {object}"),
            SampleBlocker::MissingIndex { object } => {
                write!(formatter, "no .csi or .tbi index found for: {object}")
            }
            SampleBlocker::Archived { object, storage_class, restoring: false } => write!(
                formatter,
                "needs S3 restore ({storage_class}, none requested): {object}"
            ),
            SampleBlocker::Archived { object, storage_class, restoring: true } => write!(
                formatter,
                "S3 restore in progress, not yet readable ({storage_class}): {object}"
            ),
            SampleBlocker::Refused { object, detail } => {
                write!(formatter, "S3 refused access to {object}: {detail}")
            }
        }
    }
}

/// What one `HeadObject` says about a key.
enum ObjectState {
    Absent,
    Present(ObjectReadiness),
    Refused { detail: String },
}

/// A terminal failure is S3's final answer about the key, so it settles the
/// probe; only a transient failure that outlived the retries is indeterminate.
fn settle_head_outcome(
    bucket: &str,
    key: &str,
    outcome: std::result::Result<ObjectState, RemoteFailure>,
) -> Result<ObjectState> {
    match outcome {
        Ok(state) => Ok(state),
        Err(failure) if failure.terminal => Ok(ObjectState::Refused { detail: failure.message }),
        Err(failure) => Err(anyhow::anyhow!("s3://{bucket}/{key}: {failure}")),
    }
}

/// `HeadObject` probe for one key, reporting both presence AND whether the
/// object is directly readable. `Absent` for a definitive 404/`NotFound` and
/// `Refused` for any other definitive answer (neither retried); `Err` only when
/// a transient failure survives all `MAX_REMOTE_ATTEMPTS`. HEAD downloads no
/// object bytes, so this stays cheap enough to run across every sample as a
/// pre-flight.
fn remote_object_state(bucket: &str, key: &str) -> Result<ObjectState> {
    let ctx = remote_ctx()?;
    let what = format!("HeadObject s3://{bucket}/{key}");
    let outcome: std::result::Result<ObjectState, RemoteFailure> = with_remote_retry(&what, || {
        let client = ctx.client.clone();
        let bucket_owned = bucket.to_string();
        let key_owned = key.to_string();
        flatten_remote(block_on_remote(&what, &ctx.runtime, async move {
            match client
                .head_object()
                .bucket(&bucket_owned)
                .key(&key_owned)
                .send()
                .await
            {
                Ok(head) => Ok(ObjectState::Present(archive_readiness(
                    head.storage_class().map(|class| class.as_str()),
                    head.restore(),
                ))),
                Err(error) => {
                    let absent = error
                        .as_service_error()
                        .map(|service_error| service_error.is_not_found())
                        .unwrap_or(false);
                    if absent {
                        Ok(ObjectState::Absent)
                    } else {
                        Err(describe_sdk_error("HeadObject", &error))
                    }
                }
            }
        }))
    });
    settle_head_outcome(bucket, key, outcome)
}

/// Pre-flight one remote sample: the gVCF AND an index must both exist and be
/// directly readable. `Ok(None)` means the sample is good to go; `Ok(Some(_))`
/// names what blocks it; `Err` means the probe itself was indeterminate and the
/// caller should defer to the read path rather than fail the run.
///
/// Indexes are probed `.csi` then `.tbi`, matching htslib order and
/// `fetch_remote_index`. The data object is checked too, not just the index: an
/// archived `.g.vcf.gz` behind a restored `.tbi` is exactly as fatal, and it
/// fails later and less legibly (mid-region, as a range read).
pub(crate) fn remote_sample_readiness(bucket: &str, key: &str) -> Result<Option<SampleBlocker>> {
    let url = |object_key: &str| format!("s3://{bucket}/{object_key}");

    let blocker_for = |object_key: &str, readiness: ObjectReadiness| match readiness {
        ObjectReadiness::Readable => None,
        ObjectReadiness::NeedsRestore { storage_class } => Some(SampleBlocker::Archived {
            object: url(object_key),
            storage_class,
            restoring: false,
        }),
        ObjectReadiness::RestoreInProgress { storage_class } => Some(SampleBlocker::Archived {
            object: url(object_key),
            storage_class,
            restoring: true,
        }),
    };

    match remote_object_state(bucket, key)? {
        ObjectState::Absent => return Ok(Some(SampleBlocker::MissingData { object: url(key) })),
        ObjectState::Present(readiness) => {
            if let Some(blocker) = blocker_for(key, readiness) {
                return Ok(Some(blocker));
            }
        }
        ObjectState::Refused { detail } => {
            return Ok(Some(SampleBlocker::Refused { object: url(key), detail }));
        }
    }

    // A refused `.csi` blocks even when a `.tbi` exists: `fetch_remote_index`
    // tries `.csi` first and aborts on the same refusal.
    for suffix in ["csi", "tbi"] {
        let index_key = format!("{key}.{suffix}");
        match remote_object_state(bucket, &index_key)? {
            ObjectState::Absent => continue,
            ObjectState::Present(readiness) => return Ok(blocker_for(&index_key, readiness)),
            ObjectState::Refused { detail } => {
                return Ok(Some(SampleBlocker::Refused { object: url(&index_key), detail }));
            }
        }
    }
    Ok(Some(SampleBlocker::MissingIndex { object: url(key) }))
}

/// `RangeFetcher` over an S3 object via `GetObject` + `Range`.
pub(crate) struct S3RangeFetcher {
    bucket: String,
    key: String,
    length: u64,
}

impl S3RangeFetcher {
    /// Resolve the object's size via `HeadObject` (also a presence/auth check).
    /// Errors on a missing/zero `Content-Length` rather than silently treating
    /// the object as empty (which would yield zero records with no error).
    pub(crate) fn open(bucket: String, key: String) -> Result<Self> {
        let ctx = remote_ctx()?;
        let what = format!("HeadObject s3://{bucket}/{key}");
        let content_length: Option<i64> = with_remote_retry(&what, || {
            let client = ctx.client.clone();
            let bucket_for_head = bucket.clone();
            let key_for_head = key.clone();
            flatten_remote(block_on_remote(&what, &ctx.runtime, async move {
                client
                    .head_object()
                    .bucket(&bucket_for_head)
                    .key(&key_for_head)
                    .send()
                    .await
                    .map(|head| head.content_length())
                    .map_err(|e| describe_sdk_error("HeadObject", &e))
            }))
        })
        .map_err(|failure| anyhow::anyhow!("s3://{bucket}/{key}: {failure}"))?;
        let length = match content_length {
            Some(value) if value > 0 => value as u64,
            _ => bail!(
                "s3://{bucket}/{key}: object reports missing or zero Content-Length; cannot range-read"
            ),
        };
        Ok(Self { bucket, key, length })
    }

    /// Cheap reconstruction for a query when the length is already known (no network).
    pub(crate) fn for_query(bucket: String, key: String, length: u64) -> Self {
        Self { bucket, key, length }
    }

    pub(crate) fn length(&self) -> u64 {
        self.length
    }
}

impl RangeFetcher for S3RangeFetcher {
    fn len(&self) -> u64 {
        self.length
    }

    fn fetch_range(&self, start: u64, length: u64) -> io::Result<Vec<u8>> {
        if length == 0 {
            return Ok(Vec::new());
        }
        let ctx = remote_ctx().map_err(|e| io::Error::other(e.to_string()))?;
        let end = start + length - 1;
        let range = format!("bytes={start}-{end}");
        let what = format!("read range {range} from s3://{}/{}", self.bucket, self.key);
        let bytes: std::result::Result<Vec<u8>, RemoteFailure> = with_remote_retry(&what, || {
            let client = ctx.client.clone();
            let bucket = self.bucket.clone();
            let key = self.key.clone();
            let range = range.clone();
            flatten_remote(block_on_remote(&what, &ctx.runtime, async move {
                let response = client
                    .get_object()
                    .bucket(&bucket)
                    .key(&key)
                    .range(range)
                    .send()
                    .await
                    .map_err(|e| describe_sdk_error("GetObject range", &e))?;
                let aggregated = response
                    .body
                    .collect()
                    .await
                    .map_err(|e| RemoteFailure::retryable(format!("read range body: {e}")))?;
                Ok::<Vec<u8>, RemoteFailure>(aggregated.to_vec())
            }))
        });
        bytes.map_err(|failure| io::Error::other(failure.to_string()))
    }
}

#[cfg(test)]
mod retry_tests {
    use super::*;
    use std::cell::Cell;
    use std::time::Duration;

    #[test]
    fn retry_remote_recovers_after_transient_failures() {
        // A mid-stream body failure (the "read range body: streaming error" that
        // silently dropped a whole sample on the chr22 4021-run) must be retried.
        let calls = Cell::new(0u32);
        let result: std::result::Result<u32, RemoteFailure> = retry_remote(
            "fetch range",
            5,
            || {
                let n = calls.get() + 1;
                calls.set(n);
                if n < 3 {
                    Err(RemoteFailure::retryable(format!(
                        "read range body: streaming error (try {n})"
                    )))
                } else {
                    Ok(n)
                }
            },
            |_attempt| {}, // no real backoff sleep in tests
        );
        assert_eq!(result, Ok(3));
        assert_eq!(calls.get(), 3, "op re-issued until it succeeded");
    }

    /// A spawned future that never resolves must surface as a TimedOut error rather than
    /// parking the caller forever. This is the 80k-run deadlock in miniature: four rayon
    /// workers sat in an unbounded `recv()` on futures that had stopped being driven, so
    /// the retry above never got a chance to run and the whole job wedged at 0% CPU.
    #[test]
    fn block_on_remote_times_out_instead_of_hanging_forever() {
        let runtime = tokio::runtime::Builder::new_multi_thread()
            .worker_threads(1)
            .enable_all()
            .build()
            .expect("build test runtime");
        let started = std::time::Instant::now();
        let outcome: io::Result<()> = block_on_remote_bounded(
            "stalled test op",
            &runtime,
            std::future::pending::<()>(),
            std::time::Duration::from_millis(200),
        );
        let error = outcome.expect_err("a future that never resolves must not return Ok");
        assert_eq!(error.kind(), io::ErrorKind::TimedOut);
        assert!(
            error.to_string().contains("stalled test op"),
            "the timeout must name the operation, got: {error}"
        );
        assert!(started.elapsed() < std::time::Duration::from_secs(30), "returned promptly");
    }

    /// The timeout must compose with the existing retry ladder: a permanently stalled
    /// endpoint has to fail the region loudly in bounded time, not hang. This is the
    /// property that turns the deadlock into a normal (retried, then reported) failure.
    #[test]
    fn stalled_remote_task_is_retried_then_reported_not_hung() {
        let runtime = tokio::runtime::Builder::new_multi_thread()
            .worker_threads(1)
            .enable_all()
            .build()
            .expect("build test runtime");
        let attempts = std::cell::Cell::new(0);
        let outcome: std::result::Result<(), RemoteFailure> = retry_remote(
            "read range from s3://bucket/key",
            3,
            || {
                attempts.set(attempts.get() + 1);
                flatten_remote(block_on_remote_bounded(
                    "read range from s3://bucket/key",
                    &runtime,
                    async {
                        std::future::pending::<()>().await;
                        Ok::<(), RemoteFailure>(())
                    },
                    std::time::Duration::from_millis(100),
                ))
            },
            |_| {},
        );
        let error = outcome.expect_err("a permanently stalled op must fail, not hang");
        assert_eq!(attempts.get(), 3, "every attempt re-issued the request");
        assert!(
            error.to_string().contains("after 3 attempts"),
            "annotated with attempt count: {error}"
        );
    }

    #[test]
    fn retry_remote_gives_up_after_max_attempts_with_annotated_error() {
        let calls = Cell::new(0u32);
        let result: std::result::Result<u32, RemoteFailure> = retry_remote(
            "fetch range",
            4,
            || {
                calls.set(calls.get() + 1);
                Err(RemoteFailure::retryable("boom"))
            },
            |_attempt| {},
        );
        let message = result.expect_err("should fail after exhausting attempts").to_string();
        assert!(
            message.contains("after 4 attempts"),
            "error annotated with attempt count: {message}"
        );
        assert!(message.contains("boom"), "last error preserved: {message}");
        assert_eq!(calls.get(), 4, "op tried exactly max_attempts times");
    }

    #[test]
    fn retry_remote_sleeps_between_attempts_only() {
        // N attempts => N-1 backoffs; no sleep after the final (fatal) failure.
        let calls = Cell::new(0u32);
        let sleeps = Cell::new(0u32);
        let _: std::result::Result<u32, RemoteFailure> = retry_remote(
            "fetch range",
            3,
            || {
                calls.set(calls.get() + 1);
                Err(RemoteFailure::retryable("e"))
            },
            |_attempt| sleeps.set(sleeps.get() + 1),
        );
        assert_eq!(calls.get(), 3);
        assert_eq!(sleeps.get(), 2);
    }

    #[test]
    fn retry_remote_succeeds_first_try_without_sleeping() {
        let sleeps = Cell::new(0u32);
        let result: std::result::Result<u32, RemoteFailure> =
            retry_remote("op", 5, || Ok(7), |_| sleeps.set(sleeps.get() + 1));
        assert_eq!(result, Ok(7));
        assert_eq!(sleeps.get(), 0, "no backoff when the first attempt succeeds");
    }

    /// A definitive "no" from the store must be reported on the first attempt.
    /// The 2026-09-10 production run burned 5 attempts per sample on
    /// `InvalidObjectState` (DEEP_ARCHIVE, not restored) — an answer that cannot
    /// change until someone issues `restore-object` — turning one fatal
    /// condition into 2,865 log lines that still never named the cause.
    #[test]
    fn retry_remote_does_not_retry_a_terminal_failure() {
        let calls = Cell::new(0u32);
        let result: std::result::Result<u32, RemoteFailure> = retry_remote(
            "GetObject s3://bucket/key",
            5,
            || {
                calls.set(calls.get() + 1);
                Err(RemoteFailure::terminal(
                    "GetObject: InvalidObjectState: The operation is not valid for the object's storage class",
                ))
            },
            |_| panic!("a terminal failure must not sleep for a retry"),
        );
        let error = result.expect_err("terminal failure must propagate");
        assert_eq!(calls.get(), 1, "issued exactly once, never re-issued");
        assert!(
            error.to_string().contains("InvalidObjectState"),
            "the S3 code survives to the operator: {error}"
        );
        assert!(
            !error.to_string().contains("attempts"),
            "no attempt-count annotation on an error that was never retried: {error}"
        );
    }

    /// The terminal path must not swallow ordinary transient failures: the
    /// default stays "retry", so only an explicitly recognised code short-circuits.
    #[test]
    fn retry_remote_still_retries_a_retryable_failure() {
        let calls = Cell::new(0u32);
        let result: std::result::Result<u32, RemoteFailure> = retry_remote(
            "GetObject s3://bucket/key",
            4,
            || {
                calls.set(calls.get() + 1);
                Err(RemoteFailure::retryable("GetObject: SlowDown: Please reduce your request rate"))
            },
            |_| {},
        );
        let error = result.expect_err("exhausted");
        assert_eq!(calls.get(), 4, "retryable failures still use the whole ladder");
        assert!(error.to_string().contains("after 4 attempts"), "annotated: {error}");
    }

    #[test]
    fn terminal_s3_codes_are_exactly_the_unwinnable_ones() {
        assert!(s3_code_is_terminal("InvalidObjectState"), "archived object: restore is the only fix");
        assert!(s3_code_is_terminal("AccessDenied"));
        assert!(s3_code_is_terminal("NoSuchBucket"));
        // Throttling and 5xx are the cases the retry ladder exists for.
        assert!(!s3_code_is_terminal("SlowDown"));
        assert!(!s3_code_is_terminal("InternalError"));
        assert!(!s3_code_is_terminal("RequestTimeout"));
        assert!(!s3_code_is_terminal("ServiceUnavailable"));
        // An unrecognised code must default to retryable, never silently fatal.
        assert!(!s3_code_is_terminal("SomeCodeAwsAddedLaterThatWeDoNotKnow"));
    }

    /// The 2026-09-23 outage: a HEAD response has no body, so S3's 403 for a
    /// bucket the Batch job role could not read arrived with no error code. It
    /// rendered as "UnknownServiceError: no message" and burned all 5 attempts
    /// on every sample in that bucket.
    #[test]
    fn codeless_forbidden_is_named_and_terminal() {
        let failure = classify_service_error("HeadObject", None, None, 403);
        assert!(failure.terminal, "a 403 cannot change on retry: {failure}");
        let rendered = failure.to_string();
        assert!(rendered.contains("HTTP 403"), "the status reaches the operator: {rendered}");
        assert!(rendered.contains("access denied"), "says what a 403 means: {rendered}");
        assert!(!rendered.contains("UnknownServiceError"), "{rendered}");
    }

    #[test]
    fn codeless_server_errors_stay_retryable() {
        let failure = classify_service_error("HeadObject", None, None, 503);
        assert!(!failure.terminal, "5xx is what the retry ladder exists for: {failure}");
        assert!(failure.to_string().contains("HTTP 503"), "{failure}");
    }

    #[test]
    fn a_service_code_still_decides_the_classification() {
        let archived = classify_service_error(
            "GetObject",
            Some("InvalidObjectState"),
            Some("The operation is not valid for the object's storage class"),
            403,
        );
        assert!(archived.terminal);
        assert_eq!(
            archived.to_string(),
            "GetObject: InvalidObjectState: The operation is not valid for the object's storage class"
        );
        let throttled =
            classify_service_error("GetObject", Some("SlowDown"), Some("Please reduce your request rate"), 503);
        assert!(!throttled.terminal);
    }

    #[test]
    fn remote_backoff_is_monotonic_and_capped() {
        assert_eq!(remote_backoff(1), Duration::from_millis(100));
        assert_eq!(remote_backoff(2), Duration::from_millis(200));
        assert_eq!(remote_backoff(3), Duration::from_millis(400));
        assert_eq!(remote_backoff(4), Duration::from_millis(800));
        assert!(remote_backoff(50) <= Duration::from_millis(5_000), "capped");
        assert!(remote_backoff(50) >= remote_backoff(3), "monotonic up to the cap");
    }
}

#[cfg(test)]
mod index_tests {
    use super::*;

    #[test]
    fn parses_fixture_tabix_index() {
        let bytes = std::fs::read("tests/data/tiny.chr19.g.vcf.gz.tbi").expect("read fixture .tbi");
        let index = parse_tabix_index(bytes).expect("parse .tbi");
        match index {
            RemoteIndex::Tabix(_) => {}
            RemoteIndex::Csi(_) => panic!("expected tabix index"),
        }
    }

    #[test]
    fn parses_fixture_csi_index() {
        let bytes = std::fs::read("tests/data/tiny.chr19.g.vcf.gz.csi").expect("read fixture .csi");
        let index = parse_csi_index(bytes).expect("parse .csi");
        match index {
            RemoteIndex::Csi(_) => {}
            RemoteIndex::Tabix(_) => panic!("expected CSI index"),
        }
    }
}

#[cfg(test)]
mod readiness_tests {
    use super::*;

    /// The bug this whole path exists for: `HeadObject` SUCCEEDS on an archived
    /// object (it reports the storage class rather than failing), so a
    /// presence-only pre-flight logged "All 1093 VCF indexes verified" and the
    /// run then died 8 seconds later, one `GetObject` at a time.
    #[test]
    fn deep_archive_without_a_restore_is_not_readable() {
        assert_eq!(
            archive_readiness(Some("DEEP_ARCHIVE"), None),
            ObjectReadiness::NeedsRestore { storage_class: "DEEP_ARCHIVE".to_string() }
        );
        assert_eq!(
            archive_readiness(Some("GLACIER"), None),
            ObjectReadiness::NeedsRestore { storage_class: "GLACIER".to_string() }
        );
    }

    #[test]
    fn restore_still_thawing_is_not_yet_readable() {
        let header = r#"ongoing-request="true""#;
        assert_eq!(
            archive_readiness(Some("DEEP_ARCHIVE"), Some(header)),
            ObjectReadiness::RestoreInProgress { storage_class: "DEEP_ARCHIVE".to_string() }
        );
    }

    /// A completed restore reads normally until its expiry date — which is why
    /// the same chr19 keys that failed on 2026-09-10 GET fine afterwards.
    #[test]
    fn completed_restore_is_readable() {
        let header = r#"ongoing-request="false", expiry-date="Tue, 22 Sep 2026 00:00:00 GMT""#;
        assert_eq!(archive_readiness(Some("DEEP_ARCHIVE"), Some(header)), ObjectReadiness::Readable);
    }

    /// Glacier Instant Retrieval serves `GetObject` directly and never needs a
    /// restore; flagging it alongside the asynchronous tiers would reject
    /// perfectly readable data.
    #[test]
    fn instant_retrieval_and_ordinary_classes_are_readable() {
        assert_eq!(archive_readiness(Some("GLACIER_IR"), None), ObjectReadiness::Readable);
        assert_eq!(archive_readiness(Some("STANDARD"), None), ObjectReadiness::Readable);
        assert_eq!(archive_readiness(Some("INTELLIGENT_TIERING"), None), ObjectReadiness::Readable);
        // S3 omits the header entirely for STANDARD.
        assert_eq!(archive_readiness(None, None), ObjectReadiness::Readable);
    }

    #[test]
    fn blocker_message_names_the_object_and_the_remedy() {
        let blocker = SampleBlocker::Archived {
            object: "s3://b/k.g.vcf.gz.tbi".to_string(),
            storage_class: "DEEP_ARCHIVE".to_string(),
            restoring: false,
        };
        let rendered = blocker.to_string();
        assert!(rendered.contains("s3://b/k.g.vcf.gz.tbi"), "names the object: {rendered}");
        assert!(rendered.contains("DEEP_ARCHIVE"), "names the storage class: {rendered}");
        assert!(rendered.contains("restore"), "points at the remedy: {rendered}");

        let thawing = SampleBlocker::Archived {
            object: "s3://b/k".to_string(),
            storage_class: "DEEP_ARCHIVE".to_string(),
            restoring: true,
        };
        assert!(
            thawing.to_string().contains("in progress"),
            "an in-flight restore reads differently from one never requested: {thawing}"
        );
    }

    /// A definitive refusal is an answer, not an indeterminate probe: deferring
    /// it to the read path is what let the pre-flight log "All N VCF inputs
    /// verified readable" over 423 samples the job role could not read.
    #[test]
    fn terminal_head_failure_is_a_refusal_not_an_indeterminate_probe() {
        let refused = settle_head_outcome(
            "b",
            "k.g.vcf.gz",
            Err(RemoteFailure::terminal("HeadObject: HTTP 403 Forbidden (access denied)")),
        );
        match refused {
            Ok(ObjectState::Refused { detail }) => assert!(detail.contains("403"), "{detail}"),
            _ => panic!("a terminal failure must settle as Refused"),
        }

        let indeterminate = settle_head_outcome(
            "b",
            "k.g.vcf.gz",
            Err(RemoteFailure::retryable("HeadObject: dispatch failure (after 5 attempts)")),
        );
        let error = match indeterminate {
            Err(error) => format!("{error:#}"),
            Ok(_) => panic!("an exhausted transient failure stays indeterminate"),
        };
        assert!(error.contains("s3://b/k.g.vcf.gz"), "names the object: {error}");
    }

    #[test]
    fn refused_blocker_names_the_object_and_the_status() {
        let blocker = SampleBlocker::Refused {
            object: "s3://b/k.g.vcf.gz".to_string(),
            detail: "HeadObject: HTTP 403 Forbidden (access denied)".to_string(),
        };
        let rendered = blocker.to_string();
        assert!(rendered.contains("s3://b/k.g.vcf.gz"), "{rendered}");
        assert!(rendered.contains("HTTP 403"), "{rendered}");
        assert!(blocker.is_refused());
        assert!(!blocker.is_archived(), "a restore would not clear a refusal");
    }
}

#[cfg(test)]
mod s3object_tests {
    use super::*;
    use std::io::{Read, Seek, SeekFrom};
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Arc;

    struct MemFetcher {
        data: Vec<u8>,
        calls: Arc<AtomicUsize>,
    }
    impl RangeFetcher for MemFetcher {
        fn len(&self) -> u64 {
            self.data.len() as u64
        }
        fn fetch_range(&self, start: u64, length: u64) -> std::io::Result<Vec<u8>> {
            self.calls.fetch_add(1, Ordering::SeqCst);
            let start = start as usize;
            let end = (start + length as usize).min(self.data.len());
            Ok(self.data[start..end].to_vec())
        }
    }

    fn fetcher(len: usize) -> (MemFetcher, Arc<AtomicUsize>) {
        let data: Vec<u8> = (0..len).map(|i| (i % 251) as u8).collect();
        let calls = Arc::new(AtomicUsize::new(0));
        (MemFetcher { data, calls: calls.clone() }, calls)
    }

    #[test]
    fn sequential_read_reconstructs_and_batches_fetches() {
        let (f, calls) = fetcher(10_000);
        let expected = f.data.clone();
        let mut obj = S3Object::with_window(f, 4096);
        let mut got = Vec::new();
        obj.read_to_end(&mut got).unwrap();
        assert_eq!(got, expected);
        // ceil(10000 / 4096) == 3 windows
        assert_eq!(calls.load(Ordering::SeqCst), 3);
    }

    #[test]
    fn seek_start_then_read() {
        let (f, _) = fetcher(10_000);
        let expected = f.data.clone();
        let mut obj = S3Object::with_window(f, 4096);
        obj.seek(SeekFrom::Start(5000)).unwrap();
        let mut got = vec![0u8; 100];
        obj.read_exact(&mut got).unwrap();
        assert_eq!(got, &expected[5000..5100]);
    }

    #[test]
    fn seek_end_reads_tail() {
        let (f, _) = fetcher(10_000);
        let expected = f.data.clone();
        let mut obj = S3Object::with_window(f, 4096);
        obj.seek(SeekFrom::End(-10)).unwrap();
        let mut got = Vec::new();
        obj.read_to_end(&mut got).unwrap();
        assert_eq!(got, &expected[9990..]);
    }

    #[test]
    fn read_at_eof_returns_zero() {
        let (f, _) = fetcher(100);
        let mut obj = S3Object::with_window(f, 64);
        obj.seek(SeekFrom::Start(100)).unwrap();
        let mut got = [0u8; 8];
        assert_eq!(obj.read(&mut got).unwrap(), 0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_bucket_and_key() {
        assert_eq!(
            parse_s3_url("s3://my-bucket/path/to/sample.g.vcf.gz"),
            Some(("my-bucket".to_string(), "path/to/sample.g.vcf.gz".to_string()))
        );
    }

    #[test]
    fn rejects_local_and_malformed() {
        assert_eq!(parse_s3_url("/data/sample.g.vcf.gz"), None);
        assert_eq!(parse_s3_url("sample.g.vcf.gz"), None);
        assert_eq!(parse_s3_url("s3://bucket-only"), None);
        assert_eq!(parse_s3_url("s3://bucket/"), None);
        assert_eq!(parse_s3_url("s3:///key"), None);
    }
}

#[cfg(test)]
mod parity_tests {
    use super::*;
    use crate::reader::IndexedVcfReader;
    use glnexus_core::region::Region;

    /// Serves byte ranges of a local file — exercises the entire remote read
    /// path (S3Object + noodles indexed query) with zero network.
    struct LocalFileRangeFetcher {
        path: std::path::PathBuf,
        length: u64,
    }
    impl LocalFileRangeFetcher {
        fn open(path: &str) -> Self {
            let length = std::fs::metadata(path).unwrap().len();
            Self { path: path.into(), length }
        }
    }
    impl RangeFetcher for LocalFileRangeFetcher {
        fn len(&self) -> u64 {
            self.length
        }
        fn fetch_range(&self, start: u64, length: u64) -> io::Result<Vec<u8>> {
            use std::io::{Read, Seek, SeekFrom};
            let mut file = std::fs::File::open(&self.path)?;
            file.seek(SeekFrom::Start(start))?;
            let mut buffer = vec![0u8; length as usize];
            let n = file.read(&mut buffer)?;
            buffer.truncate(n);
            Ok(buffer)
        }
    }

    #[test]
    fn remote_path_matches_local_records() {
        let gvcf = "tests/data/tiny.chr19.g.vcf.gz";
        let region = Region::new("chr19".to_string(), 60_000, 100_000);

        // Local reference path.
        let local = IndexedVcfReader::open(gvcf).expect("open local");
        let local_records = local.query_region(&region).expect("local query");
        assert!(!local_records.is_empty(), "fixture region must contain records");

        // Remote path driven by a local-file fetcher.
        let index = {
            let bytes = std::fs::read(format!("{gvcf}.tbi")).expect("read .tbi");
            parse_tabix_index(bytes).expect("parse index")
        };
        let header =
            read_remote_header(LocalFileRangeFetcher::open(gvcf), &index).expect("remote header");
        let remote_records = query_remote_region(
            LocalFileRangeFetcher::open(gvcf),
            &index,
            &header,
            &region,
            gvcf,
        )
        .expect("remote query");

        // vcf::Record derives PartialEq/Eq (noodles-vcf record.rs) — compare directly.
        assert_eq!(remote_records.len(), local_records.len(), "record count");
        assert_eq!(remote_records, local_records, "records must be byte-identical to local");
    }
}

#[cfg(test)]
mod live_tests {
    use super::*;

    // Run manually with real creds, e.g.:
    //   AWS_PROFILE=homelab S3_TEST_URL=s3://bucket/sample.g.vcf.gz \
    //     cargo test -p glnexus-vcf live_tests -- --ignored --nocapture
    #[test]
    #[ignore]
    fn head_and_index_against_real_object() {
        let url = std::env::var("S3_TEST_URL").expect("set S3_TEST_URL");
        let (bucket, key) = parse_s3_url(&url).expect("s3:// url");
        let fetcher = S3RangeFetcher::open(bucket.clone(), key.clone()).expect("HeadObject");
        assert!(fetcher.length() > 0, "object should be non-empty");
        let _index = fetch_remote_index(&bucket, &key).expect("fetch index");
    }

    /// The 2026-09-10 outage, as a live regression: an object in DEEP_ARCHIVE
    /// with no restore must be caught by the pre-flight (HEAD succeeds on it, so
    /// a presence-only probe all-clears it) and must fail GetObject with a named,
    /// non-retried `InvalidObjectState` rather than a bare "service error".
    ///
    ///   AWS_PROFILE=default \
    ///     S3_ARCHIVED_URL=s3://bucket/archived/sample.g.vcf.gz \
    ///     cargo test -p glnexus-vcf live_tests::archived -- --ignored --nocapture
    #[test]
    #[ignore]
    fn archived_object_is_caught_by_preflight_and_named_on_read() {
        let url = std::env::var("S3_ARCHIVED_URL").expect("set S3_ARCHIVED_URL");
        let (bucket, key) = parse_s3_url(&url).expect("s3:// url");

        let blocker = remote_sample_readiness(&bucket, &key)
            .expect("probe should succeed; the object exists")
            .expect("an unrestored archived object must block the pre-flight");
        assert!(blocker.is_archived(), "classified as archived, got: {blocker}");
        eprintln!("pre-flight blocker: {blocker}");

        // And the read path names the code instead of "service error".
        let error = get_object_bytes_opt(&bucket, &format!("{key}.tbi"))
            .expect_err("GetObject on an unrestored archived object must fail");
        let rendered = format!("{error:#}");
        eprintln!("read-path error: {rendered}");
        assert!(
            rendered.contains("InvalidObjectState"),
            "the S3 code must reach the operator, got: {rendered}"
        );
        assert!(
            !rendered.contains("attempts"),
            "a terminal error must not have burned the retry ladder: {rendered}"
        );
    }

    /// The 2026-09-23 outage, as a live regression: a HEAD the credentials may
    /// not make must block the pre-flight on its first attempt with the HTTP
    /// status named, not defer as "UnknownServiceError: no message" after five.
    /// Use another account's bucket in the client's own region: `s3://data` is
    /// in us-east-1, while a bucket in another region answers 301, not 403.
    ///
    ///   S3_FORBIDDEN_URL=s3://data/sample.g.vcf.gz \
    ///     cargo test -p glnexus-vcf live_tests::forbidden -- --ignored --nocapture
    #[test]
    #[ignore]
    fn forbidden_object_is_refused_by_preflight_on_first_attempt() {
        let url = std::env::var("S3_FORBIDDEN_URL").expect("set S3_FORBIDDEN_URL");
        let (bucket, key) = parse_s3_url(&url).expect("s3:// url");

        let blocker = remote_sample_readiness(&bucket, &key)
            .expect("a 403 is a definitive answer, not an indeterminate probe")
            .expect("a forbidden object must block the pre-flight");
        let rendered = blocker.to_string();
        eprintln!("pre-flight blocker: {rendered}");
        assert!(blocker.is_refused(), "classified as refused, got: {rendered}");
        assert!(rendered.contains("HTTP 403"), "{rendered}");
        assert!(!rendered.contains("attempts"), "a terminal error must not retry: {rendered}");
    }

    // Exercises the full retry-wrapped read path (HeadObject + index + ranged
    // body reads via `fetch_range`) against a real object, optionally over a
    // region. This is the path a transient "read range body" error broke:
    //   AWS_PROFILE=homelab S3_TEST_URL=s3://bucket/sample.g.vcf.gz \
    //     S3_TEST_REGION=chr22:10500001-10600000 \
    //     cargo test -p glnexus-vcf live_tests::region_read -- --ignored --nocapture
    #[test]
    #[ignore]
    fn region_read_against_real_object() {
        let url = std::env::var("S3_TEST_URL").expect("set S3_TEST_URL");
        let (bucket, key) = parse_s3_url(&url).expect("s3:// url");
        let index = fetch_remote_index(&bucket, &key).expect("fetch index");
        let length = S3RangeFetcher::open(bucket.clone(), key.clone())
            .expect("HeadObject")
            .length();
        let header = read_remote_header(
            S3RangeFetcher::for_query(bucket.clone(), key.clone(), length),
            &index,
        )
        .expect("read header");
        if let Ok(region_string) = std::env::var("S3_TEST_REGION") {
            // "chrom:start-end" (start/end as the codebase's 0-based half-open).
            let (chrom, span) = region_string.split_once(':').expect("region chrom:span");
            let (start, end) = span.split_once('-').expect("region start-end");
            let region = Region::new(
                chrom.to_string(),
                start.parse().expect("region start"),
                end.parse().expect("region end"),
            );
            let records = query_remote_region(
                S3RangeFetcher::for_query(bucket.clone(), key.clone(), length),
                &index,
                &header,
                &region,
                &url,
            )
            .expect("region read");
            eprintln!("region {region_string}: {} records", records.len());
        }
    }
}
