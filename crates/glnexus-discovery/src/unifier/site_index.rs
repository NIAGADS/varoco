//! Coordinate-bin spatial index over dynamic site ranges.
//!
//! Why: the dynamic site builder previously rescanned every site-so-far for each
//! allele (O(N×S)). Overlapping half-open intervals always share a coordinate, hence
//! a bin, so bucketing sites by `(chrom_id, coord / bin_width)` reduces an overlap
//! query to the few sites in the 1-2 bins a (short) allele spans. The index returns
//! candidates; the caller still applies the exact `DynamicSite::overlaps` test, so the
//! result set is identical to a full scan.

use std::collections::{HashMap, HashSet};

pub(crate) struct SiteIndex {
    bin_width: u64,
    bins: HashMap<(u32, u64), Vec<usize>>,
}

impl SiteIndex {
    pub(crate) fn new(bin_width: u64) -> Self {
        // bin_width 0 would divide-by-zero; callers pass a positive constant, but clamp.
        let bin_width = bin_width.max(1);
        Self { bin_width, bins: HashMap::new() }
    }

    // Bin keys a half-open [start, end) range touches. A zero/degenerate-length range
    // still occupies the bin at `start`.
    fn bin_keys(&self, chrom_id: u32, start: u64, end: u64) -> impl Iterator<Item = (u32, u64)> {
        let last = end.saturating_sub(1).max(start);
        let first_bin = start / self.bin_width;
        let last_bin = last / self.bin_width;
        (first_bin..=last_bin).map(move |bin| (chrom_id, bin))
    }

    pub(crate) fn insert(&mut self, site_idx: usize, chrom_id: u32, start: u64, end: u64) {
        let keys: Vec<(u32, u64)> = self.bin_keys(chrom_id, start, end).collect();
        for key in keys {
            self.bins.entry(key).or_default().push(site_idx);
        }
    }

    pub(crate) fn candidates(&self, chrom_id: u32, start: u64, end: u64) -> Vec<usize> {
        let mut out: Vec<usize> = Vec::new();
        for key in self.bin_keys(chrom_id, start, end) {
            if let Some(site_indices) = self.bins.get(&key) {
                out.extend_from_slice(site_indices);
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    pub(crate) fn widen(
        &mut self,
        site_idx: usize,
        chrom_id: u32,
        old_start: u64,
        old_end: u64,
        new_start: u64,
        new_end: u64,
    ) {
        // extend() only ever widens, so register the site in bins the new range covers
        // that the old range did not. Skipping already-covered bins keeps each (bin, idx)
        // unique without relying on dedup at query time.
        let old_keys: HashSet<(u32, u64)> = self.bin_keys(chrom_id, old_start, old_end).collect();
        let new_keys: Vec<(u32, u64)> = self.bin_keys(chrom_id, new_start, new_end).collect();
        for key in new_keys {
            if !old_keys.contains(&key) {
                self.bins.entry(key).or_default().push(site_idx);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Brute-force reference: indices of [s,e) intervals overlapping [qs,qe) on the same chrom.
    fn brute(ranges: &[(u32, u64, u64)], qc: u32, qs: u64, qe: u64) -> Vec<usize> {
        let mut v: Vec<usize> = ranges
            .iter()
            .enumerate()
            .filter(|&(_, &(c, s, e))| c == qc && qs < e && qe > s)
            .map(|(i, _)| i)
            .collect();
        v.sort_unstable();
        v
    }

    #[test]
    fn candidates_superset_matches_bruteforce_after_filter() {
        // Deterministic pseudo-random ranges (no Math.random in this env anyway).
        let mut ranges: Vec<(u32, u64, u64)> = Vec::new();
        let mut x: u64 = 1;
        for _ in 0..400 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let start = x % 5000;
            let len = 1 + (x >> 32) % 50;
            let chrom = (x >> 16) as u32 % 2;
            ranges.push((chrom, start, start + len));
        }
        let mut index = SiteIndex::new(256);
        for (i, &(c, s, e)) in ranges.iter().enumerate() {
            index.insert(i, c, s, e);
        }
        // For many queries: candidates filtered by the exact test == brute force.
        for &(qc, qs, qe) in &ranges {
            let mut got: Vec<usize> = index
                .candidates(qc, qs, qe)
                .into_iter()
                .filter(|&i| {
                    let (c, s, e) = ranges[i];
                    c == qc && qs < e && qe > s
                })
                .collect();
            got.sort_unstable();
            assert_eq!(got, brute(&ranges, qc, qs, qe));
        }
    }

    #[test]
    fn candidates_are_deduped_for_multi_bin_spans() {
        // A site spanning several bins must appear once, not once per bin.
        let mut index = SiteIndex::new(256);
        index.insert(7, 0, 100, 100 + 256 * 3); // spans ~4 bins
        let c = index.candidates(0, 100, 1000);
        assert_eq!(c.iter().filter(|&&i| i == 7).count(), 1);
    }

    #[test]
    fn widen_makes_site_discoverable_in_new_bins() {
        let mut index = SiteIndex::new(256);
        index.insert(3, 0, 100, 150); // bin 0 only
        // Not found far to the right yet.
        assert!(!index.candidates(0, 2000, 2100).contains(&3));
        // Site grows to cover [100, 2100): re-register the new bins.
        index.widen(3, 0, 100, 150, 100, 2100);
        assert!(index.candidates(0, 2000, 2100).contains(&3));
    }

    #[test]
    fn different_chromosomes_never_collide() {
        let mut index = SiteIndex::new(256);
        index.insert(1, 0, 100, 200);
        index.insert(2, 1, 100, 200);
        assert_eq!(index.candidates(0, 100, 200), vec![1]);
        assert_eq!(index.candidates(1, 100, 200), vec![2]);
    }

    #[test]
    fn zero_length_and_boundary_ranges_match_bruteforce() {
        // Degenerate/edge intervals the random generator never produces: zero-length sites
        // [p,p), a site straddling a bin edge, ranges ending exactly on a bin boundary, and
        // zero-length queries. candidates()+exact filter must still equal brute force, which
        // proves `last = end.saturating_sub(1).max(start)` bins these correctly.
        let ranges: Vec<(u32, u64, u64)> = vec![
            (0, 256, 256),  // zero-length, exactly on the bin 0/1 boundary
            (0, 255, 257),  // straddles the bin 0/1 boundary
            (0, 0, 0),      // zero-length at the origin
            (0, 511, 512),  // ends exactly on the bin 1/2 boundary
            (0, 100, 100),  // zero-length mid-bin
        ];
        let mut index = SiteIndex::new(256);
        for (i, &(c, s, e)) in ranges.iter().enumerate() {
            index.insert(i, c, s, e);
        }
        let queries: Vec<(u32, u64, u64)> = ranges
            .iter()
            .copied()
            .chain([(0, 256, 256), (0, 0, 1), (0, 254, 258)])
            .collect();
        for &(qc, qs, qe) in &queries {
            let mut got: Vec<usize> = index
                .candidates(qc, qs, qe)
                .into_iter()
                .filter(|&i| {
                    let (c, s, e) = ranges[i];
                    c == qc && qs < e && qe > s
                })
                .collect();
            got.sort_unstable();
            assert_eq!(got, brute(&ranges, qc, qs, qe), "mismatch for query {:?}", (qc, qs, qe));
        }
    }
}
