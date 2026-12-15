//! Sample include/exclude selection for export (`--samples-file`, bcftools `-S` semantics).

use anyhow::{Context, Result};
use std::collections::{HashMap, HashSet};
use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SelectionMode {
    Include,
    Exclude,
}

/// Ascending, deduplicated store sample indices to export. Ascending order is load-bearing:
/// `BlockProjection` relies on it to group indices into blocks in one pass.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct SampleSelection {
    pub(crate) keep_indices: Vec<usize>,
}

impl SampleSelection {
    pub(crate) fn selected_names(&self, all_names: &[String]) -> Vec<String> {
        self.keep_indices
            .iter()
            .filter_map(|&index| all_names.get(index).cloned())
            .collect()
    }
}

/// bcftools `-S`/`-s` convention: the `^` lives on the ARGUMENT, not inside the file.
pub(crate) fn parse_spec(spec: &str) -> (SelectionMode, &str) {
    match spec.strip_prefix('^') {
        Some(rest) => (SelectionMode::Exclude, rest),
        None => (SelectionMode::Include, spec),
    }
}

/// One sample name per line. Each line is trimmed (so a `\r` from a Windows-authored file does
/// not become part of the name); lines empty after trimming are skipped.
pub(crate) fn read_sample_list(path: &Path) -> Result<Vec<String>> {
    let contents = std::fs::read_to_string(path)
        .with_context(|| format!("reading sample list {}", path.display()))?;
    Ok(contents
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect())
}

/// Render at most 20 distinct names for an error message. A selection file can carry tens of
/// thousands of names; dumping all of them buries the actual signal.
fn summarize_names(names: &[&str]) -> String {
    let mut seen: HashSet<&str> = HashSet::new();
    let mut distinct: Vec<&str> = Vec::new();
    for &name in names {
        if seen.insert(name) {
            distinct.push(name);
        }
    }
    const DISPLAY_LIMIT: usize = 20;
    let remaining = distinct.len().saturating_sub(DISPLAY_LIMIT);
    let shown = distinct.iter().take(DISPLAY_LIMIT).copied().collect::<Vec<_>>().join(", ");
    if remaining > 0 {
        format!("{shown}, ... and {remaining} more")
    } else {
        shown
    }
}

pub(crate) fn resolve_selection(
    all_names: &[String],
    listed: &[String],
    mode: SelectionMode,
) -> Result<SampleSelection> {
    // Map to ALL indices per name, not just one: real stores carry duplicate sample names (the
    // chr21 80k store has 80,647 rows / 61,315 distinct), and a last-wins map would silently
    // select a different column than the user named.
    let mut indices_by_name: HashMap<&str, Vec<usize>> = HashMap::new();
    for (index, name) in all_names.iter().enumerate() {
        indices_by_name.entry(name.as_str()).or_default().push(index);
    }

    let mut listed_indices: HashSet<usize> = HashSet::new();
    let mut unmatched: Vec<&str> = Vec::new();
    let mut ambiguous: Vec<&str> = Vec::new();
    for name in listed {
        match indices_by_name.get(name.as_str()) {
            None => unmatched.push(name.as_str()),
            Some(indices) if indices.len() > 1 => ambiguous.push(name.as_str()),
            Some(indices) => {
                listed_indices.extend(indices.iter().copied());
            }
        }
    }
    anyhow::ensure!(
        unmatched.is_empty(),
        "--samples-file names {} sample(s) not present in sample_map.parquet: {}",
        unmatched.iter().copied().collect::<HashSet<_>>().len(),
        summarize_names(&unmatched)
    );
    anyhow::ensure!(
        ambiguous.is_empty(),
        "--samples-file names {} sample(s) that are ambiguous (each appears at more than one \
         sample_idx in the store, so the intended column cannot be determined): {}",
        ambiguous.iter().copied().collect::<HashSet<_>>().len(),
        summarize_names(&ambiguous)
    );

    let keep_indices: Vec<usize> = match mode {
        SelectionMode::Include => {
            let mut indices: Vec<usize> = listed_indices.into_iter().collect();
            indices.sort_unstable();
            indices
        }
        SelectionMode::Exclude => (0..all_names.len())
            .filter(|index| !listed_indices.contains(index))
            .collect(),
    };
    anyhow::ensure!(
        !keep_indices.is_empty(),
        "--samples-file selects zero samples out of {} in the store; refusing to export an \
         empty sample set",
        all_names.len()
    );
    Ok(SampleSelection { keep_indices })
}

pub(crate) fn load_selection(spec: &str, all_names: &[String]) -> Result<SampleSelection> {
    let (mode, path) = parse_spec(spec);
    let listed = read_sample_list(Path::new(path))?;
    resolve_selection(all_names, &listed, mode)
}

/// Which Parquet sample-block columns to read, and which offsets within each. Blocks holding no
/// selected sample are absent, so `ProjectionMask` never fetches their column chunks.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct BlockProjection {
    pub(crate) blocks: Vec<(usize, Vec<usize>)>,
}

impl BlockProjection {
    /// `block_sizes` comes from `BlockLayout::block_sizes` (the FULL store layout, never a
    /// projected schema). Relies on `selection.keep_indices` being ascending: block groups then
    /// come out ascending and contiguous in one pass, with no sort afterwards.
    pub(crate) fn new(selection: &SampleSelection, block_sizes: &[usize]) -> Result<Self> {
        let mut block_starts = Vec::with_capacity(block_sizes.len());
        let mut running_total = 0usize;
        for &size in block_sizes {
            block_starts.push(running_total);
            running_total += size;
        }
        let total_samples = running_total;

        let mut blocks: Vec<(usize, Vec<usize>)> = Vec::new();
        for &sample_index in &selection.keep_indices {
            anyhow::ensure!(
                sample_index < total_samples,
                "sample index {sample_index} is out of range for a store with {total_samples} samples"
            );
            // block_starts is ascending, so the owning block is the last one starting at or before
            // sample_index. partition_point returns the count of starts <= sample_index, which is
            // >= 1 because block_starts[0] == 0 <= sample_index.
            let block = block_starts.partition_point(|&start| start <= sample_index) - 1;
            let local_offset = sample_index - block_starts[block];
            match blocks.last_mut() {
                Some((last_block, offsets)) if *last_block == block => offsets.push(local_offset),
                _ => blocks.push((block, vec![local_offset])),
            }
        }
        Ok(Self { blocks })
    }

    /// Every sample of every block, for a reader that must project columns without a selection.
    pub(crate) fn all(block_sizes: &[usize]) -> Self {
        let blocks = block_sizes.iter().enumerate().map(|(block, &size)| (block, (0..size).collect())).collect();
        Self { blocks }
    }

    /// Column names for `ProjectionMask::columns`: always `start`/`end`, plus each selected
    /// block's column under every prefix. `columns()` compares dot-split path components with
    /// exact per-component equality, so `gt_block_5` selects that root's leaves whatever the
    /// internal FixedSizeList/List nesting, and never matches `gt_block_50`.
    pub(crate) fn column_names(&self, prefixes: &[&str]) -> Vec<String> {
        let mut names = vec!["start".to_string(), "end".to_string()];
        for (block, _) in &self.blocks {
            for prefix in prefixes {
                names.push(format!("{prefix}{block}"));
            }
        }
        names
    }

    pub(crate) fn num_selected(&self) -> usize {
        self.blocks.iter().map(|(_, offsets)| offsets.len()).sum()
    }

    pub(crate) fn first_block_index(&self) -> Option<usize> {
        self.blocks.first().map(|(block, _)| *block)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names(list: &[&str]) -> Vec<String> {
        list.iter().map(|name| name.to_string()).collect()
    }

    #[test]
    fn parse_spec_strips_caret_for_exclude() {
        assert_eq!(parse_spec("keep.txt"), (SelectionMode::Include, "keep.txt"));
        assert_eq!(parse_spec("^drop.txt"), (SelectionMode::Exclude, "drop.txt"));
    }

    #[test]
    fn read_sample_list_trims_and_skips_blank_lines() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("samples.txt");
        // Trailing \r (Windows-authored file), surrounding spaces, and blank lines.
        std::fs::write(&path, "S0\r\n  S2  \n\n\nS4\n").unwrap();
        let listed = read_sample_list(&path).unwrap();
        assert_eq!(listed, names(&["S0", "S2", "S4"]));
    }

    #[test]
    fn include_keeps_listed_in_ascending_store_order() {
        let all = names(&["S0", "S1", "S2", "S3"]);
        // Deliberately out of order in the file: output must still be ascending store order.
        let listed = names(&["S3", "S1"]);
        let selection = resolve_selection(&all, &listed, SelectionMode::Include).unwrap();
        assert_eq!(selection.keep_indices, vec![1, 3]);
    }

    #[test]
    fn include_deduplicates_repeated_names() {
        let all = names(&["S0", "S1", "S2"]);
        let listed = names(&["S1", "S1", "S1"]);
        let selection = resolve_selection(&all, &listed, SelectionMode::Include).unwrap();
        assert_eq!(selection.keep_indices, vec![1]);
    }

    #[test]
    fn exclude_keeps_the_complement() {
        let all = names(&["S0", "S1", "S2", "S3"]);
        let listed = names(&["S1"]);
        let selection = resolve_selection(&all, &listed, SelectionMode::Exclude).unwrap();
        assert_eq!(selection.keep_indices, vec![0, 2, 3]);
    }

    #[test]
    fn unknown_names_error_and_are_all_listed() {
        let all = names(&["S0", "S1"]);
        let listed = names(&["S0", "NOPE", "ALSO_NOPE"]);
        let error = resolve_selection(&all, &listed, SelectionMode::Include)
            .unwrap_err()
            .to_string();
        assert!(error.contains("NOPE"), "unexpected: {error}");
        assert!(error.contains("ALSO_NOPE"), "every unmatched name must be listed: {error}");
    }

    #[test]
    fn ambiguous_listed_name_is_error() {
        // Real stores have duplicate sample names: the chr21 80k store has 80,647 rows but only
        // 61,315 distinct names. A name -> index map keeps only the LAST index, so selecting a
        // duplicated name would silently export a different column than the user meant.
        let all = names(&["S0", "DUP", "S2", "DUP"]);
        let error = resolve_selection(&all, &names(&["DUP"]), SelectionMode::Include)
            .unwrap_err()
            .to_string();
        assert!(error.contains("DUP"), "the ambiguous name must be named: {error}");
        assert!(error.contains("ambiguous") || error.contains("more than one"), "unexpected: {error}");
    }

    #[test]
    fn duplicates_elsewhere_in_the_store_are_fine() {
        // A store containing duplicates is still exportable — the error fires only when the
        // LISTED name is the ambiguous one.
        let all = names(&["S0", "DUP", "S2", "DUP"]);
        let selection = resolve_selection(&all, &names(&["S0", "S2"]), SelectionMode::Include).unwrap();
        assert_eq!(selection.keep_indices, vec![0, 2]);
    }

    #[test]
    fn exclude_of_an_ambiguous_name_is_also_error() {
        let all = names(&["DUP", "DUP"]);
        let error = resolve_selection(&all, &names(&["DUP"]), SelectionMode::Exclude)
            .unwrap_err()
            .to_string();
        assert!(error.contains("DUP"), "unexpected: {error}");
    }

    #[test]
    fn empty_selection_is_error_for_include() {
        let all = names(&["S0", "S1"]);
        let error = resolve_selection(&all, &[], SelectionMode::Include)
            .unwrap_err()
            .to_string();
        assert!(error.contains("zero samples"), "unexpected: {error}");
    }

    #[test]
    fn exclude_everything_is_error() {
        let all = names(&["S0", "S1"]);
        let listed = names(&["S0", "S1"]);
        let error = resolve_selection(&all, &listed, SelectionMode::Exclude)
            .unwrap_err()
            .to_string();
        assert!(error.contains("zero samples"), "unexpected: {error}");
    }

    #[test]
    fn selected_names_follow_store_order() {
        let all = names(&["S0", "S1", "S2", "S3"]);
        let selection = SampleSelection { keep_indices: vec![1, 3] };
        assert_eq!(selection.selected_names(&all), names(&["S1", "S3"]));
    }

    #[test]
    fn projection_buckets_indices_into_blocks() {
        // Three blocks of 1000. Selection spans blocks 0 and 2; block 1 has no selected sample.
        let selection = SampleSelection { keep_indices: vec![0, 999, 2000, 2500] };
        let projection = BlockProjection::new(&selection, &[1000, 1000, 1000]).unwrap();
        assert_eq!(
            projection.blocks,
            vec![(0, vec![0, 999]), (2, vec![0, 500])],
            "block 1 holds no selected sample and must be omitted entirely"
        );
        assert_eq!(projection.num_selected(), 4);
        assert_eq!(projection.first_block_index(), Some(0));
    }

    #[test]
    fn projection_omits_leading_blocks_with_no_selection() {
        // Selection entirely inside block 2: blocks 0 and 1 are dropped, so the FIRST projected
        // block is 2 — the case that breaks any hardcoded `_block_0` probe.
        let selection = SampleSelection { keep_indices: vec![2001] };
        let projection = BlockProjection::new(&selection, &[1000, 1000, 1000]).unwrap();
        assert_eq!(projection.blocks, vec![(2, vec![1])]);
        assert_eq!(projection.first_block_index(), Some(2));
    }

    #[test]
    fn projection_handles_ragged_final_block() {
        // Real stores have a short final block (e.g. 80_647 samples => last block is 647).
        let selection = SampleSelection { keep_indices: vec![1000, 1646] };
        let projection = BlockProjection::new(&selection, &[1000, 647]).unwrap();
        assert_eq!(projection.blocks, vec![(1, vec![0, 646])]);
    }

    #[test]
    fn projection_column_names_include_coordinates_and_selected_blocks_only() {
        let selection = SampleSelection { keep_indices: vec![0, 2000] };
        let projection = BlockProjection::new(&selection, &[1000, 1000, 1000]).unwrap();
        let names = projection.column_names(&["gt_block_", "dp_gq_block_", "rnc_block_"]);
        assert_eq!(
            names,
            vec![
                "start".to_string(),
                "end".to_string(),
                "gt_block_0".to_string(),
                "dp_gq_block_0".to_string(),
                "rnc_block_0".to_string(),
                "gt_block_2".to_string(),
                "dp_gq_block_2".to_string(),
                "rnc_block_2".to_string(),
            ],
            "block 1's columns must be absent, and start/end always present"
        );
    }

    #[test]
    fn projection_index_past_last_sample_is_error() {
        let selection = SampleSelection { keep_indices: vec![5000] };
        let error = BlockProjection::new(&selection, &[1000, 1000])
            .unwrap_err()
            .to_string();
        assert!(error.contains("5000"), "unexpected: {error}");
    }
}
