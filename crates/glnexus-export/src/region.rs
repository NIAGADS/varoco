//! Single-region export filter: parse a `chr:start-end` region string (bcftools `-r` semantics)
//! into an overlap predicate over site coordinates.

use anyhow::{anyhow, ensure, Result};
use noodles::core::Region;
use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RegionFilter {
    pub(crate) start_1based: u64,
    pub(crate) end_1based: u64,
    /// Exclusive lower bound on a site's 1-based start, so a site spanning in from an earlier
    /// region is claimed only by that earlier region. `0` = no bound (a single `--regions`
    /// export, and the first region of a `--regions-file`).
    pub(crate) claim_after_1based: u64,
}

impl RegionFilter {
    /// A site with 0-based `start` and 1-based-inclusive `end` (as stored in `unified_sites`)
    /// overlaps the region iff its 1-based-inclusive span `[start + 1, end]` intersects
    /// `[start_1based, end_1based]`. The `end >= start_1based` term is what includes a spanning
    /// record that begins upstream of the region start. The `claim_after_1based` term is the
    /// multi-region claim rule: it excludes a site already claimed by an earlier, disjoint region
    /// that it also spans into (see `parse_regions_file`).
    // `start + 1` is the 0-based -> 1-based conversion spelled out above; collapsing it to
    // `start < end_1based` would satisfy clippy but hide which coordinate base each side is in.
    #[allow(clippy::int_plus_one)]
    pub(crate) fn overlaps_coords(&self, start: u64, end: u64) -> bool {
        start + 1 <= self.end_1based
            && end >= self.start_1based
            && start + 1 > self.claim_after_1based
    }
}

/// Parse a single region string against the run's contig. `noodles::core::Region` gives
/// htslib-1-based-inclusive coordinates and accepts `chr`, `chr:`, `chr:start` (open end), and
/// `chr:start-end`. Missing start defaults to 1; missing end to unbounded. noodles does not check
/// start <= end, so the `ensure!` below is a live guard. The region's contig must equal `contig`
/// (export is single-contig) — a mismatch is an error, not a silent empty result.
pub(crate) fn parse_region(spec: &str, contig: &str) -> Result<RegionFilter> {
    let region: Region = spec
        .parse()
        .map_err(|e| anyhow!("invalid --regions value {spec:?}: {e}"))?;
    let name = region.name().to_string();
    ensure!(
        name == contig,
        "--regions contig {name:?} does not match --contig {contig:?}"
    );
    let interval = region.interval();
    let start_1based = interval.start().map(usize::from).unwrap_or(1) as u64;
    let end_1based = interval
        .end()
        .map(usize::from)
        .map(|e| e as u64)
        .unwrap_or(u64::MAX);
    ensure!(
        start_1based <= end_1based,
        "--regions start {start_1based} is greater than end {end_1based}"
    );
    Ok(RegionFilter { start_1based, end_1based, claim_after_1based: 0 })
}

/// Parse a regions file: one `chr:start-end` region per line, same syntax and semantics as the
/// single `--regions` flag. Lines are trimmed; lines empty after trimming are skipped.
///
/// Regions must be sorted ascending and non-overlapping: each region's start must be strictly
/// greater than the previous region's end. Adjacent regions (`...-2000` then `2001-...`) are fine;
/// a SHARED boundary coordinate is not, because a site sitting on it would overlap both regions
/// and the per-region-export + concat strategy would emit it twice.
pub(crate) fn parse_regions_file(path: &Path, contig: &str) -> Result<Vec<RegionFilter>> {
    let contents = std::fs::read_to_string(path)
        .map_err(|error| anyhow!("reading --regions-file {}: {error}", path.display()))?;
    let mut regions: Vec<RegionFilter> = Vec::new();
    for (line_number, line) in contents.lines().enumerate() {
        let spec = line.trim();
        if spec.is_empty() {
            continue;
        }
        let mut region = parse_region(spec, contig)
            .map_err(|error| anyhow!("{}:{}: {error}", path.display(), line_number + 1))?;
        if let Some(previous) = regions.last() {
            ensure!(
                region.start_1based > previous.end_1based,
                "{}:{}: regions must be sorted and non-overlapping, but {}-{} does not start after \
                 the previous region's end {}",
                path.display(),
                line_number + 1,
                region.start_1based,
                region.end_1based,
                previous.end_1based
            );
            // Claim rule: this region only takes sites starting after the previous region ended,
            // so a site spanning in from earlier is emitted once, by the region that owns it.
            region.claim_after_1based = previous.end_1based;
        }
        regions.push(region);
    }
    ensure!(!regions.is_empty(), "--regions-file {} contains no regions", path.display());
    Ok(regions)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overlaps_includes_interior_and_boundary_sites() {
        // Region chr:1000-2000 (1-based inclusive).
        let f = RegionFilter { start_1based: 1000, end_1based: 2000, claim_after_1based: 0 };
        assert!(f.overlaps_coords(1500, 1501)); // interior SNP (POS 1501)
        assert!(f.overlaps_coords(999, 1000)); // left boundary (POS 1000)
        assert!(f.overlaps_coords(1999, 2000)); // right boundary (POS 2000)
    }

    #[test]
    fn overlaps_includes_spanning_record_starting_upstream() {
        // Deletion starting before the region (POS 501) but ending inside it (1200).
        let f = RegionFilter { start_1based: 1000, end_1based: 2000, claim_after_1based: 0 };
        assert!(f.overlaps_coords(500, 1200));
    }

    #[test]
    fn overlaps_excludes_sites_entirely_outside() {
        let f = RegionFilter { start_1based: 1000, end_1based: 2000, claim_after_1based: 0 };
        assert!(!f.overlaps_coords(900, 999)); // entirely left (ends 999)
        assert!(!f.overlaps_coords(2000, 2001)); // entirely right (POS 2001)
    }

    #[test]
    fn parse_explicit_range() {
        let f = parse_region("chr19:1000-2000", "chr19").unwrap();
        assert_eq!(f, RegionFilter { start_1based: 1000, end_1based: 2000, claim_after_1based: 0 });
    }

    #[test]
    fn parse_bare_contig_is_whole_contig() {
        let f = parse_region("chr19", "chr19").unwrap();
        assert_eq!(f, RegionFilter { start_1based: 1, end_1based: u64::MAX, claim_after_1based: 0 });
    }

    #[test]
    fn parse_open_ended_start_only() {
        // noodles maps `chr:start` to `start..` (from start to end of contig).
        let f = parse_region("chr19:1000", "chr19").unwrap();
        assert_eq!(f, RegionFilter { start_1based: 1000, end_1based: u64::MAX, claim_after_1based: 0 });
    }

    #[test]
    fn parse_contig_mismatch_is_error() {
        let err = parse_region("chr20:1-2", "chr19").unwrap_err().to_string();
        assert!(err.contains("does not match"), "unexpected error: {err}");
    }

    #[test]
    fn parse_start_after_end_is_error() {
        // noodles parses "5-3" without an ordering check; the ensure! in parse_region catches it.
        let err = parse_region("chr19:5-3", "chr19").unwrap_err().to_string();
        assert!(err.contains("greater than end"), "unexpected error: {err}");
    }

    #[test]
    fn parse_malformed_interval_is_error() {
        assert!(parse_region("chr19:abc-def", "chr19").is_err());
    }

    fn write_regions(dir: &std::path::Path, lines: &[&str]) -> std::path::PathBuf {
        let path = dir.join("regions.txt");
        std::fs::write(&path, format!("{}\n", lines.join("\n"))).unwrap();
        path
    }

    #[test]
    fn parse_regions_file_reads_sorted_regions() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_regions(dir.path(), &["chr19:1000-2000", "chr19:3000-4000"]);
        let regions = parse_regions_file(&path, "chr19").unwrap();
        assert_eq!(regions.len(), 2);
        // The first region claims everything it overlaps; each later region is bounded below by
        // the previous region's end so a spanning site is claimed exactly once.
        assert_eq!(
            regions[0],
            RegionFilter { start_1based: 1000, end_1based: 2000, claim_after_1based: 0 }
        );
        assert_eq!(
            regions[1],
            RegionFilter { start_1based: 3000, end_1based: 4000, claim_after_1based: 2000 }
        );
    }

    #[test]
    fn claim_bound_excludes_a_site_already_claimed_by_the_previous_region() {
        // A site spanning the gap between two DISJOINT regions overlaps both. Region 2 must not
        // re-claim it, or the per-region concat emits it twice and can break coordinate order.
        let first = RegionFilter { start_1based: 1001, end_1based: 2000, claim_after_1based: 0 };
        let second = RegionFilter { start_1based: 4001, end_1based: 6000, claim_after_1based: 2000 };
        // 0-based start 1500, end 5000 => 1-based span [1501, 5000].
        assert!(first.overlaps_coords(1500, 5000), "the first region claims it");
        assert!(!second.overlaps_coords(1500, 5000), "the second region must NOT re-claim it");
    }

    #[test]
    fn claim_bound_still_admits_a_site_starting_inside_the_later_region() {
        let second = RegionFilter { start_1based: 4001, end_1based: 6000, claim_after_1based: 2000 };
        assert!(second.overlaps_coords(4500, 4501), "an interior site is unaffected");
        // A site starting after the previous region's end but before this one's start, reaching in.
        assert!(second.overlaps_coords(3000, 4500), "a spanning site the first region never saw");
    }

    #[test]
    fn parse_regions_file_skips_blank_lines_and_trims() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_regions(dir.path(), &["  chr19:1000-2000  ", "", "chr19:3000-4000"]);
        let regions = parse_regions_file(&path, "chr19").unwrap();
        assert_eq!(regions.len(), 2);
    }

    #[test]
    fn parse_regions_file_allows_adjacent_regions() {
        // Touching but not overlapping: prev end 2000, next start 2001. Legal.
        let dir = tempfile::tempdir().unwrap();
        let path = write_regions(dir.path(), &["chr19:1000-2000", "chr19:2001-3000"]);
        assert_eq!(parse_regions_file(&path, "chr19").unwrap().len(), 2);
    }

    #[test]
    fn parse_regions_file_rejects_shared_boundary() {
        // prev end 2000, next start 2000: a site on 2000 would satisfy BOTH regions and be
        // exported twice by the concat, so this must be rejected.
        let dir = tempfile::tempdir().unwrap();
        let path = write_regions(dir.path(), &["chr19:1000-2000", "chr19:2000-3000"]);
        let error = parse_regions_file(&path, "chr19").unwrap_err().to_string();
        assert!(error.contains("overlap"), "unexpected: {error}");
    }

    #[test]
    fn parse_regions_file_rejects_out_of_order() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_regions(dir.path(), &["chr19:3000-4000", "chr19:1000-2000"]);
        let error = parse_regions_file(&path, "chr19").unwrap_err().to_string();
        assert!(error.contains("overlap") || error.contains("sorted"), "unexpected: {error}");
    }

    #[test]
    fn parse_regions_file_propagates_contig_mismatch() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_regions(dir.path(), &["chr19:1000-2000", "chr20:3000-4000"]);
        let error = parse_regions_file(&path, "chr19").unwrap_err().to_string();
        assert!(error.contains("does not match"), "unexpected: {error}");
    }

    #[test]
    fn parse_regions_file_empty_is_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = write_regions(dir.path(), &[""]);
        let error = parse_regions_file(&path, "chr19").unwrap_err().to_string();
        assert!(error.contains("no regions"), "unexpected: {error}");
    }
}
