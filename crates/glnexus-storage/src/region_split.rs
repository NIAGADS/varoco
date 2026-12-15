//! Density-driven region splitting for the sharded pipeline.
//!
//! `split_region.py` divides a BED into equal base-pair intervals, which ignores
//! the only thing that determines a shard's cost: how many variant sites it
//! contains. Variant density varies by orders of magnitude along a chromosome (a
//! centromere contributes bases but almost no work), so equal-width shards come
//! out badly unbalanced. Measured on the production chr21 / 80k run (not
//! reproducible from the density maps checked into this repo, which are built
//! from small subsamples), splitting 46.7 Mb into 180 equal-width regions
//! produced a 2.98x spread in sites per region, and site count predicts a
//! region's peak RSS at r = 0.78 and its runtime at r = 0.66 — the strongest
//! predictors available.
//!
//! The density source is a prior run's `unified_sites.parquet`: exact, already
//! computed, and stable for a given chromosome across cohorts. Two alternatives
//! were measured and rejected. Weighting each site by its allele width (the
//! `site_cell_weight` term) predicts peak RSS no better than a raw count
//! (r = 0.780 vs 0.782) because ~87% of sites are biallelic. Deriving density
//! from the gVCFs' own `.tbi`/`.csi` block indexes is worse than doing nothing:
//! index byte volume predicts peak RSS at only r = 0.48 and produced splits WORSE
//! than equal-width at 3 of 4 shard counts, because gVCF byte volume is dominated
//! by reference blocks that exist everywhere regardless of variant density.
//!
//! A third proxy was measured and rejected: raw variant-record density (gVCF
//! records with a non-`<NON_REF>` ALT) correlates only r=0.785 with unified-site
//! density and splits *worse* than equal base pairs at some shard counts (2.13x
//! vs 1.83x at N=10 on the 5k chr19 set). Unification collapses many samples'
//! records at one position into one site and the collapse ratio tracks allele
//! frequency, so record density over-weights common-variant windows. There is no
//! cheap substitute for unifying.
//!
//! `occupied_span()` was deleted rather than wired up: it existed to stop
//! equal-width splitting from spending whole shards on chr21's empty first 5 Mb,
//! and density splitting already handles that — empty windows carry zero weight,
//! so the first region simply spans them on its way to its site quota and no
//! shard is wasted.

use anyhow::{bail, Context, Result};
use arrow::array::UInt64Array;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use std::io::Read;
use std::path::Path;

/// Width of one density window as a power-of-two shift (16 kb). Shard cuts snap
/// to window boundaries, so this bounds the placement error — negligible against
/// the hundreds of kb a shard spans, while keeping the map small enough to carry
/// around as a text file (2,850 windows for chr21).
const WINDOW_SHIFT: u32 = 14;

/// Width of one density window in bases.
pub const WINDOW_WIDTH: u64 = 1 << WINDOW_SHIFT;

/// First line of a v1 density map. A file that does not start with this is not a
/// map, and is rejected rather than parsed leniently.
///
/// Carries the tool's former name on purpose: it is a format identifier, and the staged
/// maps and every already-deployed reader hold this exact string.
const MAP_MAGIC: &str = "# varaccam density map v1";

/// Upper bound on a plausible window-row `start` in a hand-edited/hand-merged map. The
/// largest human chromosome (chr1) is ~248 Mb; this is >17x that, ample headroom while still
/// catching an obviously-wrong value (a stray extra digit, a byte offset instead of a base
/// coordinate) before `window_index = start >> WINDOW_SHIFT` turns it into an unbounded
/// `Vec::resize` — maps are now hand-editable and hand-merged, so this is a realistic typo,
/// not a hypothetical one.
const MAX_PLAUSIBLE_START: u64 = 1 << 32;

/// Sites per 16 kb window along one chromosome.
#[derive(Debug, Default, Clone)]
pub struct SiteDensity {
    /// `sites[w]` counts sites starting in `[w << WINDOW_SHIFT, (w+1) << WINDOW_SHIFT)`.
    sites: Vec<u64>,
}

impl SiteDensity {
    /// Build from site start positions.
    pub fn from_starts(starts: impl IntoIterator<Item = u64>) -> Self {
        let mut sites: Vec<u64> = Vec::new();
        for start in starts {
            let window = (start >> WINDOW_SHIFT) as usize;
            if window >= sites.len() {
                sites.resize(window + 1, 0);
            }
            if let Some(slot) = sites.get_mut(window) {
                *slot += 1;
            }
        }
        Self { sites }
    }

    pub fn total_sites(&self) -> u64 {
        self.sites.iter().sum()
    }

    /// Total site count within `[start, end)`. Distinguishes a density that is genuinely
    /// empty (falls back to equal-width — see [`Self::split_equal_work`]) from one that has
    /// sites somewhere but none in this particular range, which is a caller error worth
    /// rejecting rather than silently degrading into the same fallback.
    pub fn sites_in_range(&self, start: u64, end: u64) -> u64 {
        self.cumulative_over(start, end).last().copied().unwrap_or(0)
    }

    /// Windows as `(start_base, site_count)`.
    pub fn windows(&self) -> impl Iterator<Item = (u64, u64)> + '_ {
        self.sites
            .iter()
            .enumerate()
            .map(|(window, count)| ((window as u64) << WINDOW_SHIFT, *count))
    }

    /// Split `[start, end)` into `shards` contiguous intervals carrying roughly
    /// equal site counts.
    ///
    /// The result always partitions `[start, end)` exactly — contiguous, ordered,
    /// no gaps or overlaps, every interval at least one base — because the
    /// pipeline concatenates the shards' outputs and a gap would silently drop
    /// variants. Falls back to equal width when no sites fall in the range, which
    /// reproduces `split_region.py` rather than failing.
    pub fn split_equal_work(&self, start: u64, end: u64, shards: usize) -> Vec<(u64, u64)> {
        if end <= start {
            return Vec::new();
        }
        let width = end - start;
        let shards = shards.max(1).min(width as usize).max(1);
        let cumulative = self.cumulative_over(start, end);
        let total = cumulative.last().copied().unwrap_or(0);
        if total == 0 {
            return equal_width(start, end, shards);
        }

        let mut out = Vec::with_capacity(shards);
        let mut cursor = start;
        for shard in 1..shards {
            let target = total * shard as u64 / shards as u64;
            let boundary = self.boundary_at_or_after(start, end, &cumulative, target);
            // Keep cuts strictly increasing AND leave one base for every shard
            // still to be emitted, so no interval can come out empty.
            let remaining = (shards - shard) as u64;
            let cut = boundary.max(cursor + 1).min(end - remaining);
            out.push((cursor, cut));
            cursor = cut;
        }
        out.push((cursor, end));
        out
    }

    /// Cumulative site count at each window boundary within `[start, end)`,
    /// starting at 0. Entry `i` is the work strictly before boundary `i`.
    fn cumulative_over(&self, start: u64, end: u64) -> Vec<u64> {
        let first = (start >> WINDOW_SHIFT) as usize;
        let last = ((end + WINDOW_WIDTH - 1) >> WINDOW_SHIFT) as usize;
        let mut cumulative = Vec::with_capacity(last.saturating_sub(first) + 1);
        cumulative.push(0);
        let mut running = 0u64;
        for window in first..last {
            running += self.sites.get(window).copied().unwrap_or(0);
            cumulative.push(running);
        }
        cumulative
    }

    /// First window boundary inside `[start, end)` whose cumulative work reaches
    /// `target`, clamped to the range.
    fn boundary_at_or_after(&self, start: u64, end: u64, cumulative: &[u64], target: u64) -> u64 {
        let first = start >> WINDOW_SHIFT;
        let position = cumulative.partition_point(|work| *work < target);
        let boundary = (first + position as u64) << WINDOW_SHIFT;
        boundary.clamp(start, end)
    }

    /// Add another map's window counts into this one.
    ///
    /// Maps are additive over disjoint regions: a site's start falls in exactly
    /// one window and pre-pass tiles do not overlap, so summing is exact. This is
    /// what lets a chromosome too large to pre-pass in one run be tiled to fit
    /// available RAM and merged afterwards — peak RSS tracks site count at
    /// roughly 90 KB/site, so tile width is a memory dial.
    pub fn merge(&mut self, other: &SiteDensity) {
        if other.sites.len() > self.sites.len() {
            self.sites.resize(other.sites.len(), 0);
        }
        for (slot, add) in self.sites.iter_mut().zip(other.sites.iter()) {
            *slot += *add;
        }
    }

    /// Write the compact map format. Sparse — only non-zero windows — which puts
    /// a whole chr21 near 11 KB against 10.7 MB for the equivalent parquet, small
    /// enough to commit per chromosome and reuse indefinitely.
    pub fn write_map(&self, path: &Path, chrom: &str, samples: Option<u64>) -> Result<()> {
        use std::fmt::Write as _;
        let mut out = String::new();
        out.push_str(MAP_MAGIC);
        write!(
            out,
            " chrom={chrom} window={WINDOW_WIDTH} sites={}",
            self.total_sites()
        )
        .context("format density map header")?;
        if let Some(samples) = samples {
            write!(out, " samples={samples}").context("format density map header")?;
        }
        out.push('\n');
        for (start, count) in self.windows() {
            if count > 0 {
                writeln!(out, "{start}\t{count}").context("format density map row")?;
            }
        }
        std::fs::write(path, out)
            .with_context(|| format!("write density map {}", path.display()))
    }
}

/// Equal-base-pair split — the fallback, and what `split_region.py` always did.
fn equal_width(start: u64, end: u64, shards: usize) -> Vec<(u64, u64)> {
    let width = end - start;
    let base = width / shards as u64;
    let remainder = width % shards as u64;
    let mut out = Vec::with_capacity(shards);
    let mut cursor = start;
    for shard in 0..shards as u64 {
        let take = base + if shard < remainder { 1 } else { 0 };
        out.push((cursor, cursor + take));
        cursor += take;
    }
    out
}

/// Read site start positions from a store's `unified_sites.parquet`.
///
/// Only the `start` column is projected, so a 211 MB chr21 store costs a few tens
/// of MB to scan. `chrom_id` is deliberately not filtered: varoco is
/// single-chromosome by design, so a store holds exactly one chromosome's sites.
pub fn site_density_from_store(unified_sites: &Path) -> Result<SiteDensity> {
    let file = std::fs::File::open(unified_sites)
        .with_context(|| format!("open {}", unified_sites.display()))?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)
        .with_context(|| format!("read parquet metadata from {}", unified_sites.display()))?;
    let start_index = builder
        .parquet_schema()
        .columns()
        .iter()
        .position(|column| column.name() == "start")
        .with_context(|| format!("{} has no `start` column", unified_sites.display()))?;
    let projection =
        parquet::arrow::ProjectionMask::leaves(builder.parquet_schema(), [start_index]);
    let reader = builder
        .with_projection(projection)
        .build()
        .context("build parquet reader")?;

    let mut starts: Vec<u64> = Vec::new();
    for batch in reader {
        let batch = batch.context("read unified_sites batch")?;
        let column = batch
            .column_by_name("start")
            .context("projected batch is missing `start`")?;
        let values = column
            .as_any()
            .downcast_ref::<UInt64Array>()
            .context("`start` is not UInt64")?;
        starts.extend(values.iter().flatten());
    }
    if starts.is_empty() {
        bail!("{} contains no sites", unified_sites.display());
    }
    Ok(SiteDensity::from_starts(starts))
}

/// A density map plus the provenance carried in its header.
#[derive(Debug, Clone)]
pub struct DensityMap {
    pub density: SiteDensity,
    pub chrom: String,
    /// Subsample size the map was built from, when the writer recorded one.
    pub samples: Option<u64>,
}

/// Parse a compact density map.
///
/// Every malformed input is an error rather than a partial or empty parse: an
/// empty `SiteDensity` silently means "split on equal base pairs", so a map that
/// reads as empty would degrade a run into the exact behaviour the map exists to
/// replace, and it would do so while the pipeline reports success.
pub fn read_density_map(path: &Path) -> Result<DensityMap> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("read density map {}", path.display()))?;
    let mut lines = text.lines();
    let header = lines
        .next()
        .with_context(|| format!("{} is empty", path.display()))?;
    let fields = header.strip_prefix(MAP_MAGIC).with_context(|| {
        format!(
            "{} is not a v1 density map (expected first line to start with `{MAP_MAGIC}`)",
            path.display()
        )
    })?;

    let mut chrom = None;
    let mut window = None;
    let mut declared_sites = None;
    let mut samples = None;
    for field in fields.split_whitespace() {
        let (key, value) = field
            .split_once('=')
            .with_context(|| format!("{}: malformed header field `{field}`", path.display()))?;
        match key {
            "chrom" => chrom = Some(value.to_string()),
            "window" => {
                window = Some(value.parse::<u64>().with_context(|| {
                    format!("{}: window={value} is not a number", path.display())
                })?)
            }
            "sites" => {
                declared_sites = Some(value.parse::<u64>().with_context(|| {
                    format!("{}: sites={value} is not a number", path.display())
                })?)
            }
            "samples" => {
                samples = Some(value.parse::<u64>().with_context(|| {
                    format!("{}: samples={value} is not a number", path.display())
                })?)
            }
            _ => {}
        }
    }

    let chrom =
        chrom.with_context(|| format!("{}: header carries no chrom=", path.display()))?;
    let window =
        window.with_context(|| format!("{}: header carries no window=", path.display()))?;
    if window != WINDOW_WIDTH {
        bail!(
            "{}: map uses window={window} but this build windows at {WINDOW_WIDTH}",
            path.display()
        );
    }

    let mut sites: Vec<u64> = Vec::new();
    for (index, line) in lines.enumerate() {
        let line_number = index + 2;
        if line.trim().is_empty() {
            continue;
        }
        let (start, count) = line.split_once('\t').with_context(|| {
            format!(
                "{}: line {line_number} is not `start<TAB>count`",
                path.display()
            )
        })?;
        let start: u64 = start.trim().parse().with_context(|| {
            format!("{}: line {line_number} has a non-numeric start", path.display())
        })?;
        let count: u64 = count.trim().parse().with_context(|| {
            format!("{}: line {line_number} has a non-numeric count", path.display())
        })?;
        if start >= MAX_PLAUSIBLE_START {
            bail!(
                "{}: line {line_number} start {start} exceeds the maximum plausible chromosome \
                 length ({MAX_PLAUSIBLE_START}); refusing to resize the density map to fit it",
                path.display()
            );
        }
        if !start.is_multiple_of(WINDOW_WIDTH) {
            bail!(
                "{}: line {line_number} start {start} is not a multiple of {WINDOW_WIDTH}",
                path.display()
            );
        }
        let window_index = (start >> WINDOW_SHIFT) as usize;
        if window_index >= sites.len() {
            sites.resize(window_index + 1, 0);
        }
        if let Some(slot) = sites.get_mut(window_index) {
            *slot += count;
        }
    }

    let density = SiteDensity { sites };
    if let Some(declared) = declared_sites {
        let actual = density.total_sites();
        if declared != actual {
            bail!(
                "{}: header declares sites={declared} but rows sum to {actual}",
                path.display()
            );
        }
    }
    if density.total_sites() == 0 {
        bail!("{}: map contains no sites", path.display());
    }
    Ok(DensityMap {
        density,
        chrom,
        samples,
    })
}

/// Read a density source that is either a compact map or a store's
/// `unified_sites.parquet`, also reporting the chromosome a map source
/// declared in its header.
///
/// Dispatch is on the parquet magic rather than the file extension, so a map is
/// read correctly whatever it is named — and, more importantly, a prior full
/// run's store keeps working untouched. A parquet store carries only a numeric
/// `chrom_id`, no name, so it always reports `None`; there is nothing to check
/// it against. A map's declared `chrom=` is real provenance and is returned so
/// callers that combine multiple sources (`--density-map`) can catch one
/// describing the wrong chromosome before it silently corrupts a merge.
pub fn load_density_labeled(path: &Path) -> Result<(SiteDensity, Option<String>)> {
    let mut file =
        std::fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut magic = [0u8; 4];
    // read_exact, not read: a single `read` may legally return fewer bytes than requested even
    // on a regular file, which would misroute a real parquet to the map parser. A file shorter
    // than the magic cannot be a parquet, so EOF simply means "try the map parser", which then
    // produces the specific error rather than a generic short-read one.
    let is_parquet = match file.read_exact(&mut magic) {
        Ok(()) => &magic == b"PAR1",
        Err(error) if error.kind() == std::io::ErrorKind::UnexpectedEof => false,
        Err(error) => {
            return Err(error).with_context(|| format!("read {}", path.display()));
        }
    };
    if is_parquet {
        Ok((site_density_from_store(path)?, None))
    } else {
        let map = read_density_map(path)?;
        Ok((map.density, Some(map.chrom)))
    }
}

/// Read a density source that is either a compact map or a store's
/// `unified_sites.parquet`, discarding the map-source chrom label.
///
/// Thin wrapper over [`load_density_labeled`] for callers that genuinely have no chrom to
/// check the map against. Its only production call site (`run_split_regions` in
/// `src/main.rs`) is NOT one of those — it has an independent `region.chrom` from its own
/// `--bed` and calls [`load_density_labeled`] directly so it can validate a map's declared
/// chrom before splitting. This wrapper exists for this module's own tests below, which parse
/// a map with no BED-derived chrom in hand at all.
pub fn load_density(path: &Path) -> Result<SiteDensity> {
    Ok(load_density_labeled(path)?.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Work concentrated in one narrow band — the shape equal-width handles
    /// worst, and the reason this module exists.
    fn skewed() -> SiteDensity {
        let mut sites = vec![0u64; 100];
        for window in sites.iter_mut().take(50).skip(40) {
            *window = 1_000;
        }
        SiteDensity { sites }
    }

    #[test]
    fn split_partitions_the_range_exactly() {
        let density = skewed();
        let end = 100 * WINDOW_WIDTH;
        for shards in [1usize, 2, 3, 7, 16, 45] {
            let parts = density.split_equal_work(0, end, shards);
            assert_eq!(parts.len(), shards, "shards={shards}");
            assert_eq!(parts[0].0, 0, "shards={shards}: starts at start");
            assert_eq!(parts[shards - 1].1, end, "shards={shards}: ends at end");
            for pair in parts.windows(2) {
                assert_eq!(pair[0].1, pair[1].0, "shards={shards}: contiguous, no gap");
            }
            for (lo, hi) in &parts {
                assert!(lo < hi, "shards={shards}: every interval non-empty");
            }
        }
    }

    /// The property that matters: every shard gets a comparable number of sites,
    /// where equal-width would hand one shard the entire load.
    #[test]
    fn split_equalizes_sites_where_equal_width_would_not() {
        let density = skewed();
        let end = 100 * WINDOW_WIDTH;
        let shards = 5;
        let count = |lo: u64, hi: u64| -> u64 {
            density
                .windows()
                .filter(|(start, _)| *start >= lo && *start < hi)
                .map(|(_, sites)| sites)
                .sum()
        };

        let equal_work: Vec<u64> = density
            .split_equal_work(0, end, shards)
            .iter()
            .map(|(lo, hi)| count(*lo, *hi))
            .collect();
        let equal_bp: Vec<u64> = equal_width(0, end, shards)
            .iter()
            .map(|(lo, hi)| count(*lo, *hi))
            .collect();

        let ideal = density.total_sites() / shards as u64;
        let spread = |work: &[u64]| work.iter().max().copied().unwrap_or(0) as f64 / ideal as f64;
        assert!(
            spread(&equal_work) <= 1.25,
            "equal-work should be within 25% of ideal, got {equal_work:?}"
        );
        assert!(
            spread(&equal_bp) >= 2.0,
            "fixture must actually defeat equal-width, got {equal_bp:?}"
        );
    }

    /// The guard's signal. Asking for more shards than the density map can
    /// resolve makes `split_equal_work`'s `max(cursor + 1)` clamp emit width-1
    /// regions — the splitter reporting it had no span left to give. This is
    /// exact, unlike "does this region hold sites", which a window histogram
    /// cannot answer for a sub-window region.
    #[test]
    fn oversplitting_produces_degenerate_width_one_regions() {
        let density = skewed();
        let end = 100 * WINDOW_WIDTH;

        let healthy = density.split_equal_work(0, end, 4);
        assert!(
            healthy.iter().all(|(lo, hi)| hi - lo > 1),
            "4 shards over this fixture should all get real span: {healthy:?}"
        );

        let oversplit = density.split_equal_work(0, end, 16);
        let degenerate = oversplit.iter().filter(|(lo, hi)| hi - lo == 1).count();
        assert_eq!(
            degenerate, 5,
            "16 shards over 10 occupied windows should strand 5: {oversplit:?}"
        );
    }

    #[test]
    fn empty_density_falls_back_to_equal_width() {
        let density = SiteDensity::default();
        assert_eq!(
            density.split_equal_work(1_000, 4_000, 3),
            vec![(1_000, 2_000), (2_000, 3_000), (3_000, 4_000)]
        );
    }

    /// The distinction `run_split_regions`'s guard depends on: a genuinely empty density
    /// (`total_sites() == 0`, the legitimate fallback above) reports zero sites in any range,
    /// same as a non-empty density whose sites all fall outside the queried range — but only
    /// the latter is a caller error the guard must reject. `sites_in_range` itself can't tell
    /// them apart; the caller distinguishes by also checking `total_sites()`.
    #[test]
    fn sites_in_range_distinguishes_empty_from_out_of_range() {
        let empty = SiteDensity::default();
        assert_eq!(empty.total_sites(), 0);
        assert_eq!(empty.sites_in_range(1_000, 4_000), 0);

        let elsewhere = SiteDensity::from_starts([500_000u64, 600_000]);
        assert!(elsewhere.total_sites() > 0);
        assert_eq!(elsewhere.sites_in_range(1_000, 4_000), 0);

        assert_eq!(elsewhere.sites_in_range(500_000, 700_000), 2);
    }

    #[test]
    fn more_shards_than_bases_are_clamped_not_empty() {
        let density = SiteDensity::default();
        assert_eq!(
            density.split_equal_work(10, 13, 9),
            vec![(10, 11), (11, 12), (12, 13)]
        );
    }

    /// Emit an equal-work split for a real store so it can be checked against the
    /// run that produced it. `UNIFIED_SITES`, `SPLIT_SHARDS`, `SPLIT_BED_END`.
    #[test]
    #[ignore]
    fn emit_split_from_store() {
        let store = std::env::var("UNIFIED_SITES").expect("UNIFIED_SITES");
        let shards: usize = std::env::var("SPLIT_SHARDS")
            .expect("SPLIT_SHARDS")
            .parse()
            .expect("SPLIT_SHARDS is a number");
        let bed_end: u64 = std::env::var("SPLIT_BED_END")
            .expect("SPLIT_BED_END")
            .parse()
            .expect("SPLIT_BED_END is a number");
        let density = site_density_from_store(Path::new(&store)).expect("density");
        let (start, end) = (0, bed_end);
        let parts = density.split_equal_work(start, end, shards);
        let counts: Vec<u64> = parts
            .iter()
            .map(|(lo, hi)| {
                density
                    .windows()
                    .filter(|(w, _)| w >= lo && w < hi)
                    .map(|(_, c)| c)
                    .sum()
            })
            .collect();
        let ideal = density.total_sites() as f64 / shards as f64;
        eprintln!(
            "sites={} shards={} span=[{start},{end}) ideal={ideal:.0} \
             min={} max={} max/ideal={:.3}x",
            density.total_sites(),
            shards,
            counts.iter().min().copied().unwrap_or(0),
            counts.iter().max().copied().unwrap_or(0),
            counts.iter().max().copied().unwrap_or(0) as f64 / ideal,
        );
    }

    #[test]
    fn map_round_trips_exactly() {
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("chr21.map");
        let density = skewed();
        density
            .write_map(&path, "chr21", Some(200))
            .expect("write map");

        let read = read_density_map(&path).expect("read map");
        assert_eq!(read.chrom, "chr21");
        assert_eq!(read.samples, Some(200));
        assert_eq!(read.density.total_sites(), density.total_sites());
        let original: Vec<(u64, u64)> = density.windows().filter(|(_, c)| *c > 0).collect();
        let restored: Vec<(u64, u64)> = read.density.windows().filter(|(_, c)| *c > 0).collect();
        assert_eq!(original, restored);
    }

    /// Zero windows must not be written; they are reconstructed as zeros. This is
    /// what keeps a whole-chromosome map near 11 KB instead of megabytes.
    #[test]
    fn map_is_sparse() {
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("sparse.map");
        skewed().write_map(&path, "chr21", None).expect("write map");
        let text = std::fs::read_to_string(&path).expect("read back");
        // skewed() has 10 non-zero windows out of 100.
        assert_eq!(text.lines().count(), 11, "header + 10 non-zero windows");
        assert!(!text.contains("samples="), "samples omitted when None");
    }

    /// The property the tiled operating recipe depends on: a map merged from
    /// disjoint tiles equals a map built over the union in one pass.
    #[test]
    fn merge_of_disjoint_tiles_equals_single_pass() {
        let all: Vec<u64> = vec![10, 20, 30, WINDOW_WIDTH + 5, WINDOW_WIDTH + 9, 5 * WINDOW_WIDTH];
        let single = SiteDensity::from_starts(all.iter().copied());

        let mut merged = SiteDensity::from_starts(vec![10u64, 20, 30]);
        merged.merge(&SiteDensity::from_starts(vec![
            WINDOW_WIDTH + 5,
            WINDOW_WIDTH + 9,
        ]));
        merged.merge(&SiteDensity::from_starts(vec![5 * WINDOW_WIDTH]));

        assert_eq!(merged.total_sites(), single.total_sites());
        let a: Vec<(u64, u64)> = single.windows().collect();
        let b: Vec<(u64, u64)> = merged.windows().collect();
        assert_eq!(a, b);
    }

    #[test]
    fn merge_grows_to_the_longer_map() {
        let mut short = SiteDensity::from_starts(vec![0u64]);
        short.merge(&SiteDensity::from_starts(vec![9 * WINDOW_WIDTH]));
        assert_eq!(short.total_sites(), 2);
        assert_eq!(
            short.windows().filter(|(_, c)| *c > 0).collect::<Vec<_>>(),
            vec![(0, 1), (9 * WINDOW_WIDTH, 1)]
        );
    }

    #[test]
    fn malformed_maps_error_rather_than_read_as_empty() {
        let dir = tempfile::tempdir().expect("tempdir");
        let cases: [(&str, &str); 7] = [
            ("no_magic.map", "chrom=chr21\n0\t5\n"),
            (
                "bad_window.map",
                "# varaccam density map v1 chrom=chr21 window=4096 sites=5\n0\t5\n",
            ),
            (
                "no_chrom.map",
                "# varaccam density map v1 window=16384 sites=5\n0\t5\n",
            ),
            (
                "unaligned.map",
                "# varaccam density map v1 chrom=chr21 window=16384 sites=5\n7\t5\n",
            ),
            (
                "sites_mismatch.map",
                "# varaccam density map v1 chrom=chr21 window=16384 sites=99\n0\t5\n",
            ),
            (
                "zero_sites.map",
                "# varaccam density map v1 chrom=chr21 window=16384 sites=0\n",
            ),
            // A modest over-bound value (the threshold itself), NOT the reviewer's
            // 491520000000000 row that drove RSS past 118 GB — this must reject before ever
            // resizing, so a huge value is neither needed nor safe to include here.
            (
                "implausible_start.map",
                "# varaccam density map v1 chrom=chr21 window=16384 sites=1\n4294967296\t1\n",
            ),
        ];
        for (name, body) in cases {
            let path = dir.path().join(name);
            std::fs::write(&path, body).expect("write case");
            assert!(
                read_density_map(&path).is_err(),
                "{name} must be rejected, not silently read as an empty density"
            );
        }
    }

    /// `--split-density` must take either format. Sniffing is by content, not
    /// extension, so a map named `.parquet` still reads correctly.
    #[test]
    fn load_density_sniffs_map_regardless_of_extension() {
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("misleading.parquet");
        skewed().write_map(&path, "chr21", None).expect("write map");
        let loaded = load_density(&path).expect("load");
        assert_eq!(loaded.total_sites(), skewed().total_sites());
    }

    /// The other half of the sniff: a REAL `unified_sites.parquet`-shaped store
    /// must still route through `site_density_from_store`, not the map parser. The
    /// misleading-extension test above only proves the negative direction (a map
    /// named `.parquet`); without this, a regression in the magic-byte check would
    /// silently misroute a real store and the only symptom would be a confusing
    /// "is not a v1 density map" error on a file that is obviously a
    /// parquet.
    #[test]
    fn load_density_reads_a_real_parquet_store() {
        use glnexus_core::types::{GenomicRange, UnifiedSite};

        let sites = vec![
            UnifiedSite::new(GenomicRange::new(0, 10, 11), b"A".to_vec()),
            UnifiedSite::new(GenomicRange::new(0, 20, 21), b"C".to_vec()),
            UnifiedSite::new(
                GenomicRange::new(0, WINDOW_WIDTH + 5, WINDOW_WIDTH + 6),
                b"G".to_vec(),
            ),
        ];
        let batch = crate::create_unified_site_batch(&sites).expect("build unified site batch");

        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("unified_sites.parquet");
        let file = std::fs::File::create(&path).expect("create parquet file");
        let mut writer = parquet::arrow::ArrowWriter::try_new(file, batch.schema(), None)
            .expect("build arrow writer");
        writer.write(&batch).expect("write batch");
        writer.close().expect("close writer");

        let via_sniff = load_density(&path).expect("load_density on a real store");
        let via_store =
            site_density_from_store(&path).expect("site_density_from_store on the same file");
        assert_eq!(via_sniff.total_sites(), via_store.total_sites());
        let sniffed: Vec<(u64, u64)> = via_sniff.windows().filter(|(_, c)| *c > 0).collect();
        let direct: Vec<(u64, u64)> = via_store.windows().filter(|(_, c)| *c > 0).collect();
        assert_eq!(sniffed, direct);
    }
}
