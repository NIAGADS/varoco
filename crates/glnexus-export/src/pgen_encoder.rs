//! PLINK 2 `.pgen` / `.pvar` / `.psam` encoder. The byte format was verified against plink2
//! v2.00a6 output rather than derived from documentation.

use anyhow::{Context, Result};
use std::io::{Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use crate::plink_encoder::{fileset_path, validate_plink_inputs};
use crate::{Call, SiteMeta};

/// Test-only alias so `glnexus-export.rs`'s test module (a different module from this one) can
/// build shard fixtures at the same paths `write_pgen`/`concat_pgen_shards` use, without
/// duplicating `fileset_path`'s append-not-replace logic.
#[cfg(test)]
pub(crate) use crate::plink_encoder::fileset_path as fileset_path_for_test;

pub(crate) const DIFFLIST_GROUP: usize = 64;

pub(crate) fn write_varint(mut value: u64, out: &mut Vec<u8>) {
    while value >= 0x80 {
        out.push((value as u8) | 0x80);
        value >>= 7;
    }
    out.push(value as u8);
}

pub(crate) fn varint_len(mut value: u64) -> usize {
    let mut length = 1;
    while value >= 0x80 {
        value >>= 7;
        length += 1;
    }
    length
}

/// Difflist anchor width: the bytes needed to represent `num_samples` ITSELF, not the largest
/// sample ID `num_samples - 1`. The boundaries are strict `<` — measured against plink2, which
/// uses 2-byte anchors at N=256 and 3-byte at N=65536. Getting this off by one writes every
/// anchor one byte too narrow for those exact cohort sizes, shifting every subsequent field and
/// silently corrupting the whole file. N=65536 is inside this project's 50k-100k production range.
pub(crate) fn anchor_width(num_samples: usize) -> usize {
    if num_samples < 1 << 8 { 1 }
    else if num_samples < 1 << 16 { 2 }
    else if num_samples < 1 << 24 { 3 }
    else { 4 }
}

pub(crate) fn pack_2bit(values: impl Iterator<Item = u8>, out: &mut Vec<u8>) {
    let mut byte = 0u8;
    let mut slot = 0u32;
    for value in values {
        byte |= (value & 0b11) << (2 * slot);
        slot += 1;
        if slot == 4 {
            out.push(byte);
            byte = 0;
            slot = 0;
        }
    }
    if slot != 0 {
        out.push(byte);
    }
}

pub(crate) fn pack_bits(bits: impl Iterator<Item = bool>, out: &mut Vec<u8>) {
    let mut byte = 0u8;
    let mut slot = 0u32;
    for bit in bits {
        if bit {
            byte |= 1 << slot;
        }
        slot += 1;
        if slot == 8 {
            out.push(byte);
            byte = 0;
            slot = 0;
        }
    }
    if slot != 0 {
        out.push(byte);
    }
}

pub(crate) fn pack_fixed_width(values: impl Iterator<Item = u32>, width: u32, out: &mut Vec<u8>) {
    if width == 0 {
        return;
    }
    let mask = (1u64 << width) - 1;
    let mut accumulator = 0u64;
    let mut filled = 0u32;
    for value in values {
        accumulator |= ((value as u64) & mask) << filled;
        filled += width;
        while filled >= 8 {
            out.push(accumulator as u8);
            accumulator >>= 8;
            filled -= 8;
        }
    }
    if filled > 0 {
        out.push(accumulator as u8);
    }
}

/// Build each group's delta run. Split out because the group-size hints must be written
/// *before* the runs but are computed *from* them.
fn difflist_delta_runs(sample_ids: &[u32]) -> Result<Vec<Vec<u8>>> {
    let group_count = sample_ids.len().div_ceil(DIFFLIST_GROUP);
    let mut runs = Vec::with_capacity(group_count);
    for group in 0..group_count {
        let start = group * DIFFLIST_GROUP;
        let end = (start + DIFFLIST_GROUP).min(sample_ids.len());
        let mut run = Vec::new();
        for index in (start + 1)..end {
            let delta = sample_ids[index]
                .checked_sub(sample_ids[index - 1])
                .filter(|delta| *delta > 0);
            let Some(delta) = delta else {
                anyhow::bail!(
                    "difflist sample IDs must be strictly ascending; {} follows {}",
                    sample_ids[index], sample_ids[index - 1],
                );
            };
            write_varint(delta as u64, &mut run);
        }
        runs.push(run);
    }
    Ok(runs)
}

pub(crate) fn encode_difflist(
    sample_ids: &[u32],
    categories: &[u8],
    num_samples: usize,
    out: &mut Vec<u8>,
) -> Result<()> {
    anyhow::ensure!(
        sample_ids.len() == categories.len(),
        "difflist has {} IDs but {} categories", sample_ids.len(), categories.len(),
    );
    if sample_ids.is_empty() {
        write_varint(0, out);
        return Ok(());
    }
    // Validate BEFORE touching `out`: writing the count first would leave a stray byte in the
    // caller's buffer when the IDs turn out to be unsorted.
    let runs = difflist_delta_runs(sample_ids)?;
    write_varint(sample_ids.len() as u64, out);
    let width = anchor_width(num_samples);
    for group in 0..runs.len() {
        let anchor = sample_ids[group * DIFFLIST_GROUP];
        out.extend_from_slice(&anchor.to_le_bytes()[..width]);
    }
    // Only non-final groups get hints, and a non-final group always holds 64 entries whose 63
    // deltas occupy at least 63 bytes -- so the bias can never underflow. Checked anyway
    // because a silent wrap here would corrupt every downstream reader's random access.
    for run in runs.iter().take(runs.len().saturating_sub(1)) {
        let Some(hint) = run.len().checked_sub(63).filter(|hint| *hint <= u8::MAX as usize) else {
            anyhow::bail!("difflist group delta run of {} bytes cannot be biased into a hint byte", run.len());
        };
        out.push(hint as u8);
    }
    pack_2bit(categories.iter().copied(), out);
    for run in &runs {
        out.extend_from_slice(run);
    }
    Ok(())
}

/// Byte length `encode_difflist` will produce, without building it. Used to choose the
/// cheapest encoding for a record.
pub(crate) fn difflist_len(sample_ids: &[u32], num_samples: usize) -> Result<usize> {
    if sample_ids.is_empty() {
        return Ok(1);
    }
    let runs = difflist_delta_runs(sample_ids)?;
    let group_count = runs.len();
    Ok(varint_len(sample_ids.len() as u64)
        + anchor_width(num_samples) * group_count
        + group_count.saturating_sub(1)
        + sample_ids.len().div_ceil(4)
        + runs.iter().map(|run| run.len()).sum::<usize>())
}

pub(crate) const CAT_HOM_REF: u8 = 0;
pub(crate) const CAT_HET: u8 = 1;
pub(crate) const CAT_HOM_ALT: u8 = 2;
pub(crate) const CAT_MISSING: u8 = 3;

/// PGEN's four hard-call categories. A half call has no PGEN representation and becomes
/// missing, exactly as it does in `.bed`.
pub(crate) fn category(gt: (Option<u8>, Option<u8>)) -> u8 {
    let (Some(first), Some(second)) = gt else {
        return CAT_MISSING;
    };
    match (first == 0, second == 0) {
        (true, true) => CAT_HOM_REF,
        (false, false) => CAT_HOM_ALT,
        _ => CAT_HET,
    }
}

/// The "1-bit" form's leading byte, naming the two commonest categories. Verified against
/// the published code list: (0,1)=1 (0,2)=2 (0,3)=3 (1,2)=5 (1,3)=6 (2,3)=9.
fn category_pair_code(lower: u8, higher: u8) -> u8 {
    3 * lower + higher
}

fn collect_difflist(categories: &[u8], excluded: u8) -> (Vec<u32>, Vec<u8>) {
    let mut ids = Vec::new();
    let mut values = Vec::new();
    for (index, value) in categories.iter().enumerate() {
        if *value != excluded {
            ids.push(index as u32);
            values.push(*value);
        }
    }
    (ids, values)
}

/// vrtype 3 compares against the reference with hom-REF and hom-ALT swapped.
fn invert_hom(value: u8) -> u8 {
    match value {
        CAT_HOM_REF => CAT_HOM_ALT,
        CAT_HOM_ALT => CAT_HOM_REF,
        other => other,
    }
}

// `zip` rather than `reference[index]`: the lengths are checked by the caller, but indexing a
// slice with another slice's index is exactly the panic the project's rules forbid.
//
// For vrtype 3, plink2 does not store `current[index]` verbatim in the difflist. Measured by
// writing a minimal 1000-sample, no-aux1, vrtype-3 record with a few hom-REF entries and reading
// it back with plink2 `--export vcf`: with the raw current value stored, those entries silently
// decoded back to hom-ALT instead of hom-REF. Storing `invert_hom(current[index])` instead fixed
// it. This is consistent with the ALREADY-verified empty-difflist case (reference `[0,1,2,3]`
// decodes to `[2,1,0,3]`): plink2 evidently decodes a vrtype-3 record by applying the difflist
// onto the RAW (non-inverted) reference first, then inverting the WHOLE resulting array once at
// the end, rather than inverting only the inherited (non-difflist) positions -- so the stored
// value must anticipate that final inversion. `invert_hom` is its own inverse, so storing
// `invert_hom(current[index])` here and applying `invert_hom` again on read (see
// `decode_main_track_for_test`) reproduces `current[index]`. HET and MISSING values are
// unaffected (`invert_hom` is identity on them), which is why this was invisible in every
// existing test and in most of a real run: it only corrupts a hom-REF or hom-ALT value actually
// stored in a NON-EMPTY vrtype-3 difflist.
fn ld_difference(current: &[u8], reference: &[u8], inverted: bool) -> (Vec<u32>, Vec<u8>) {
    let mut ids = Vec::new();
    let mut values = Vec::new();
    for (index, (value, base)) in current.iter().zip(reference).enumerate() {
        let baseline = if inverted { invert_hom(*base) } else { *base };
        if *value != baseline {
            ids.push(index as u32);
            values.push(if inverted { invert_hom(*value) } else { *value });
        }
    }
    (ids, values)
}

fn ld_difference_ids(current: &[u8], reference: &[u8], inverted: bool) -> Vec<u32> {
    current
        .iter()
        .zip(reference)
        .enumerate()
        .filter(|(_, (value, base))| {
            **value != if inverted { invert_hom(**base) } else { **base }
        })
        .map(|(index, _)| index as u32)
        .collect()
}

/// plink2 hard-rejects a `.pgen` whose difflist exceeds this length -- observed as
/// `Error: Invalid LD difflist for (0-based) variant #N` -- so this is a validity limit, not a
/// size heuristic to weigh against byte count. Covers vrtypes 2, 3 (LD) and 4, 6, 7 (plain);
/// vrtype 1's rare-category list has its own, strictly tighter cap in
/// `rare_list_length_eligible`, measured independently -- do not collapse the two into one
/// shared constant. Multiplying rather than dividing keeps small cohorts correct with no special
/// case: at N=6, `length * 8 <= 6` is false for every length >= 1, so no difflist is ever
/// eligible and vrtype 0 wins, exactly as plink2 itself does. Bounds measured by binary search
/// against plink2 at N = 5000 / 800 / 80000 (625 / 100 / 10000).
fn difflist_length_eligible(length: usize, num_samples: usize) -> bool {
    length * 8 <= num_samples
}

/// Same plink2 validity limit as `difflist_length_eligible`, but for vrtype 1's rare-category
/// difflist, whose cap plink2 enforces strictly tighter than half of the other encodings'.
/// Measured by binary search against plink2 at N = 5000 / 800 / 80000 (311 / 49 / 4999).
///
/// The cap is `floor(N / 16) - 1`, NOT `N / 16 - 1` read as "cross-multiply and compare with
/// `<`" -- those agree only when N is a multiple of 16. At N=5000 (`floor(5000/16) - 1 == 311`)
/// a real 5000-sample export produced a 312-entry rare list that `length * 16 < num_samples`
/// (4992 < 5000) wrongly called eligible; plink2 rejected the resulting file with `Error:
/// Invalid 1-bit genotype record`. `eligible iff length <= floor(N/16) - 1` is equivalent to
/// `eligible iff (length + 1) * 16 <= N` (move the `-1` inside before cross-multiplying), which
/// is exact for every N, not just multiples of 16, and needs no subtraction to reach it.
fn rare_list_length_eligible(length: usize, num_samples: usize) -> bool {
    (length + 1) * 16 <= num_samples
}

/// Byte length of every ELIGIBLE candidate encoding, paired with its vrtype. `reference` adds
/// the two LD candidates. Pricing is separate from emission so only the winner is ever built.
/// A difflist candidate over plink2's length cap is left out of `priced` entirely rather than
/// priced and out-competed -- pricing it would let an over-cap difflist win on byte count alone
/// and produce a file plink2 rejects. Vrtype 0 has no cap and is always pushed first, so
/// `priced` is never empty even when every difflist form is ineligible.
fn price_candidates(
    categories: &[u8],
    num_samples: usize,
    reference: Option<&[u8]>,
) -> Result<Vec<(usize, u8)>> {
    let mut counts = [0usize; 4];
    for value in categories {
        let Some(slot) = counts.get_mut(*value as usize) else {
            anyhow::bail!("category {value} is out of range");
        };
        *slot += 1;
    }
    let (lower, higher) = two_commonest(&counts);
    let mut priced = Vec::with_capacity(7);
    priced.push((num_samples.div_ceil(4), 0u8));
    let rare = collect_rare_ids(categories, lower, higher);
    if rare_list_length_eligible(rare.len(), num_samples) {
        priced.push((1 + num_samples.div_ceil(8) + difflist_len(&rare, num_samples)?, 1u8));
    }
    if let Some(reference) = reference {
        for (vrtype, inverted) in [(2u8, false), (3u8, true)] {
            let ids = ld_difference_ids(categories, reference, inverted);
            if difflist_length_eligible(ids.len(), num_samples) {
                priced.push((difflist_len(&ids, num_samples)?, vrtype));
            }
        }
    }
    for (vrtype, excluded) in [(4u8, CAT_HOM_REF), (6u8, CAT_HOM_ALT), (7u8, CAT_MISSING)] {
        let ids = collect_excluding_ids(categories, excluded);
        if difflist_length_eligible(ids.len(), num_samples) {
            priced.push((difflist_len(&ids, num_samples)?, vrtype));
        }
    }
    Ok(priced)
}

/// Smallest candidate; ties break to the LOWEST vrtype number, because the key is
/// `(length, vrtype)` rather than evaluation order. The spec promises exactly this, and it is
/// what makes output reproducible across runs and across shard layouts.
fn best_candidate(priced: &[(usize, u8)]) -> Result<u8> {
    let Some((_, vrtype)) = priced.iter().copied().min_by_key(|(length, vrtype)| (*length, *vrtype))
    else {
        anyhow::bail!("no encoding candidate was priced");
    };
    Ok(vrtype)
}

/// Emit the chosen encoding's bytes. `reference` must be `Some` iff `vrtype` is 2 or 3.
fn emit_main_track(
    categories: &[u8],
    num_samples: usize,
    reference: Option<&[u8]>,
    vrtype: u8,
    out: &mut Vec<u8>,
) -> Result<()> {
    let mut counts = [0usize; 4];
    for value in categories {
        let Some(slot) = counts.get_mut(*value as usize) else {
            anyhow::bail!("category {value} is out of range");
        };
        *slot += 1;
    }
    let (lower, higher) = two_commonest(&counts);
    match vrtype {
        0 => pack_2bit(categories.iter().copied(), out),
        1 => {
            out.push(category_pair_code(lower, higher));
            // plink2 writes 0 for samples the difflist overrides (verified across 49,936
            // overridden slots), so mirror that rather than leaving the bit arbitrary.
            pack_bits(categories.iter().map(|value| *value == higher), out);
            let (ids, values) = collect_rare(categories, lower, higher);
            encode_difflist(&ids, &values, num_samples, out)?;
        }
        2 | 3 => {
            let Some(reference) = reference else {
                anyhow::bail!("vrtype {vrtype} needs an LD reference but none was supplied");
            };
            let (ids, values) = ld_difference(categories, reference, vrtype == 3);
            encode_difflist(&ids, &values, num_samples, out)?;
        }
        4 | 6 | 7 => {
            let excluded = match vrtype { 4 => CAT_HOM_REF, 6 => CAT_HOM_ALT, _ => CAT_MISSING };
            let (ids, values) = collect_difflist(categories, excluded);
            encode_difflist(&ids, &values, num_samples, out)?;
        }
        other => anyhow::bail!("unreachable main-track vrtype {other}"),
    }
    Ok(())
}

/// Encode one variant's main data track, considering the LD forms when a reference is
/// available. Returns the vrtype's bits 0-2. `reference` must be the last record written
/// NON-LD, since that is what a decoder reconstructs from; passing `None` restarts the chain.
pub(crate) fn encode_record(
    categories: &[u8],
    reference: Option<&[u8]>,
    out: &mut Vec<u8>,
) -> Result<u8> {
    let num_samples = categories.len();
    if let Some(reference) = reference {
        anyhow::ensure!(
            reference.len() == num_samples,
            "LD reference covers {} samples but the record has {}", reference.len(), num_samples,
        );
    }
    let vrtype = best_candidate(&price_candidates(categories, num_samples, reference)?)?;
    emit_main_track(categories, num_samples, reference, vrtype, out)?;
    Ok(vrtype)
}

fn collect_excluding_ids(categories: &[u8], excluded: u8) -> Vec<u32> {
    categories
        .iter()
        .enumerate()
        .filter(|(_, value)| **value != excluded)
        .map(|(index, _)| index as u32)
        .collect()
}

fn collect_rare_ids(categories: &[u8], lower: u8, higher: u8) -> Vec<u32> {
    categories
        .iter()
        .enumerate()
        .filter(|(_, value)| **value != lower && **value != higher)
        .map(|(index, _)| index as u32)
        .collect()
}

/// The two commonest categories, returned ascending. Ties resolve to the lower category
/// index so the choice is deterministic.
fn two_commonest(counts: &[usize; 4]) -> (u8, u8) {
    let mut order: Vec<u8> = (0..4u8).collect();
    order.sort_by(|left, right| {
        counts[*right as usize].cmp(&counts[*left as usize]).then(left.cmp(right))
    });
    let first = order[0];
    let second = order[1];
    (first.min(second), first.max(second))
}

fn collect_rare(categories: &[u8], lower: u8, higher: u8) -> (Vec<u32>, Vec<u8>) {
    let mut ids = Vec::new();
    let mut values = Vec::new();
    for (index, value) in categories.iter().enumerate() {
        if *value != lower && *value != higher {
            ids.push(index as u32);
            values.push(*value);
        }
    }
    (ids, values)
}

/// Bit width of a category-1 patch's allele index, stored as `alt_index - 2`.
pub(crate) fn cat1_index_bits(alt_count: usize) -> u32 {
    match alt_count {
        0..=2 => 0,
        3 => 1,
        4..=5 => 2,
        6..=17 => 4,
        18..=257 => 8,
        258..=65537 => 16,
        _ => 24,
    }
}

/// Bit width of ONE index within a category-2 patch's allele pair, stored as `alt_index - 1`.
pub(crate) fn cat2_index_bits(alt_count: usize) -> u32 {
    match alt_count {
        0..=4 => 2,
        5..=16 => 4,
        17..=256 => 8,
        257..=65536 => 16,
        _ => 24,
    }
}

fn het_alt_index(gt: (Option<u8>, Option<u8>)) -> Option<u8> {
    match gt {
        (Some(0), Some(other)) => Some(other),
        (Some(other), Some(0)) => Some(other),
        _ => None,
    }
}

fn hom_alt_pair(gt: (Option<u8>, Option<u8>)) -> Option<(u8, u8)> {
    let (Some(first), Some(second)) = gt else { return None };
    Some((first.min(second), first.max(second)))
}

/// Append the multiallelic patch track. Category-1 calls are assumed REF/ALT1 and category-2
/// calls hom-ALT1; the patch sets correct every exception. Returns whether anything was
/// written -- the caller sets vrtype bit 3 iff this is true.
pub(crate) fn encode_aux1(
    categories: &[u8],
    gts: &[(Option<u8>, Option<u8>)],
    alt_count: usize,
    out: &mut Vec<u8>,
) -> Result<bool> {
    anyhow::ensure!(
        categories.len() == gts.len(),
        "aux1 has {} categories for {} genotypes", categories.len(), gts.len(),
    );
    let mut cat1_members = Vec::new();
    let mut cat2_members = Vec::new();
    for (index, value) in categories.iter().enumerate() {
        match *value {
            CAT_HET => cat1_members.push(index),
            CAT_HOM_ALT => cat2_members.push(index),
            _ => {}
        }
    }

    // An allele index above the site's ALT count would be written into a field too narrow to
    // hold it, or -- at a 2-ALT site, where the cat2 branch is a bare hom-ALT2-vs-het bitarray
    // -- silently recorded as a DIFFERENT genotype with no error at all. Reject it instead.
    let mut cat1_patched = Vec::new();
    for index in &cat1_members {
        let Some(gt) = gts.get(*index) else {
            anyhow::bail!("category-1 sample {index} is out of range");
        };
        let Some(alt) = het_alt_index(*gt) else {
            anyhow::bail!("category-1 sample {index} has no single ALT allele");
        };
        anyhow::ensure!(
            alt as usize <= alt_count,
            "sample {index} references ALT {alt} at a site with only {alt_count} ALT alleles",
        );
        if alt >= 2 {
            cat1_patched.push((*index, alt));
        }
    }
    let mut cat2_patched = Vec::new();
    for index in &cat2_members {
        let Some(gt) = gts.get(*index) else {
            anyhow::bail!("category-2 sample {index} is out of range");
        };
        let Some((low, high)) = hom_alt_pair(*gt) else {
            anyhow::bail!("category-2 sample {index} has a missing allele");
        };
        anyhow::ensure!(
            high as usize <= alt_count,
            "sample {index} references ALT {high} at a site with only {alt_count} ALT alleles",
        );
        // `low - 1` below would underflow if `low` were 0 (a REF allele has no place in a
        // hom-ALT pair); categories and genotypes disagreeing is the only way that can happen.
        anyhow::ensure!(
            low >= 1,
            "sample {index} has a REF allele in a category-2 slot; categories and genotypes disagree",
        );
        if (low, high) != (1, 1) {
            cat2_patched.push((*index, low, high));
        }
    }

    if cat1_patched.is_empty() && cat2_patched.is_empty() {
        return Ok(false);
    }

    let cat1_format: u8 = if cat1_patched.is_empty() { 15 } else { 0 };
    let cat2_format: u8 = if cat2_patched.is_empty() { 15 } else { 0 };
    out.push(cat1_format | (cat2_format << 4));

    if !cat1_patched.is_empty() {
        let patched: std::collections::HashSet<usize> =
            cat1_patched.iter().map(|(index, _)| *index).collect();
        pack_bits(cat1_members.iter().map(|index| patched.contains(index)), out);
        pack_fixed_width(
            cat1_patched.iter().map(|(_, alt)| (*alt as u32) - 2),
            cat1_index_bits(alt_count),
            out,
        );
    }

    if !cat2_patched.is_empty() {
        let patched: std::collections::HashSet<usize> =
            cat2_patched.iter().map(|(index, _, _)| *index).collect();
        pack_bits(cat2_members.iter().map(|index| patched.contains(index)), out);
        if alt_count == 2 {
            // With exactly 2 ALTs the only options are hom-ALT2 and het-ALT1/ALT2, so one bit
            // distinguishes them instead of a packed index pair.
            pack_bits(cat2_patched.iter().map(|(_, low, high)| (*low, *high) == (2, 2)), out);
        } else {
            let width = cat2_index_bits(alt_count);
            let mut values = Vec::with_capacity(cat2_patched.len() * 2);
            for (_, low, high) in &cat2_patched {
                values.push((*low as u32) - 1);
                values.push((*high as u32) - 1);
            }
            pack_fixed_width(values.into_iter(), width, out);
        }
    }
    Ok(true)
}

pub(crate) const PGEN_MAGIC: [u8; 2] = [0x6c, 0x1b];
pub(crate) const PGEN_MODE_STANDARD: u8 = 0x10;
pub(crate) const VARIANTS_PER_BLOCK: usize = 65536;

/// Read just the declared variant count `M` (bytes 3..7) from a completed shard/region's
/// `.pgen` header. `run_regions_file_export` uses this to accumulate each region's contribution
/// to the next region's `variant_offset` without decoding anything else from the file.
pub(crate) fn read_pgen_variant_count(prefix: &Path) -> Result<usize> {
    use std::io::Read;
    let path = fileset_path(prefix, "pgen");
    let mut file = std::fs::File::open(&path)
        .with_context(|| format!("opening {}", path.display()))?;
    let mut header = [0u8; 7];
    file.read_exact(&mut header)
        .with_context(|| format!("{} is too short to be a .pgen", path.display()))?;
    anyhow::ensure!(
        header[..2] == PGEN_MAGIC && header[2] == PGEN_MODE_STANDARD,
        "{} is not a storage-mode 0x10 .pgen", path.display(),
    );
    Ok(u32::from_le_bytes([header[3], header[4], header[5], header[6]]) as usize)
}

pub(crate) fn pgen_prefix(output: &Path) -> PathBuf {
    match output.extension().and_then(|extension| extension.to_str()) {
        Some("pgen") => output.with_extension(""),
        _ => output.to_path_buf(),
    }
}

fn max_record_bytes(num_samples: usize) -> usize {
    num_samples.div_ceil(4)
        + 1
        + num_samples.div_ceil(8) + 3 * num_samples
        + num_samples.div_ceil(8) + 6 * num_samples
}

pub(crate) fn length_width(num_samples: usize) -> Result<usize> {
    let bound = max_record_bytes(num_samples);
    for width in 1..=4usize {
        if bound < 1usize << (8 * width) {
            return Ok(width);
        }
    }
    anyhow::bail!("{num_samples} samples need a record longer than a 4-byte length field can describe")
}

fn block_count(variants: usize) -> usize {
    variants.div_ceil(VARIANTS_PER_BLOCK).max(1)
}

/// Header bytes for `variants` records: fixed prefix, block offsets, then per-block vrtype and
/// length arrays INTERLEAVED (not one global array of each).
fn header_size(variants: usize, width: usize) -> usize {
    let blocks = block_count(variants);
    let mut size = 12 + 8 * blocks;
    for block in 0..blocks {
        let in_block = VARIANTS_PER_BLOCK.min(variants.saturating_sub(block * VARIANTS_PER_BLOCK));
        size += in_block.div_ceil(2) + in_block * width;
    }
    size
}

fn build_header(
    variants: usize,
    num_samples: usize,
    width: usize,
    vrtypes: &[u8],
    lengths: &[usize],
    block_offsets: &[u64],
) -> Result<Vec<u8>> {
    anyhow::ensure!(
        (1..=4).contains(&width),
        "length-field width {width} is outside the representable 1..=4",
    );
    // The single most valuable invariant in this file. Block offsets index THIS file's
    // variants, so there must be exactly one per block; a mismatch means the caller keyed them
    // on something else (e.g. a global index) and the emitted header would be the wrong length,
    // shifting every vrtype and length. Checking it here turns a corrupt .pgen into a loud error.
    anyhow::ensure!(
        block_offsets.len() == block_count(variants),
        "{} block offsets for {} variants ({} blocks)",
        block_offsets.len(), variants, block_count(variants),
    );
    let mut header = Vec::with_capacity(header_size(variants, width));
    header.extend_from_slice(&PGEN_MAGIC);
    header.push(PGEN_MODE_STANDARD);
    header.extend_from_slice(&(variants as u32).to_le_bytes());
    header.extend_from_slice(&(num_samples as u32).to_le_bytes());
    header.push(((width as u8) - 1) | (1 << 6));
    for offset in block_offsets {
        header.extend_from_slice(&offset.to_le_bytes());
    }
    for block in 0..block_count(variants) {
        let start = block * VARIANTS_PER_BLOCK;
        let end = (start + VARIANTS_PER_BLOCK).min(variants);
        let Some(block_vrtypes) = vrtypes.get(start..end) else {
            anyhow::bail!("vrtype array is shorter than the declared variant count");
        };
        let mut packed = 0u8;
        for (position, vrtype) in block_vrtypes.iter().enumerate() {
            if position % 2 == 0 {
                packed = vrtype & 0x0f;
                if position + 1 == block_vrtypes.len() {
                    header.push(packed);
                }
            } else {
                header.push(packed | ((vrtype & 0x0f) << 4));
            }
        }
        let Some(block_lengths) = lengths.get(start..end) else {
            anyhow::bail!("length array is shorter than the declared variant count");
        };
        for length in block_lengths {
            // Silent truncation here would desynchronise every record offset that follows, and
            // the spec calls the width bound a correctness requirement -- so enforce it rather
            // than trusting `max_record_bytes` to have been computed correctly.
            anyhow::ensure!(
                *length < 1usize << (8 * width),
                "record of {length} bytes exceeds the {width}-byte length field",
            );
            header.extend_from_slice(&length.to_le_bytes()[..width]);
        }
    }
    Ok(header)
}

pub(crate) struct PgenWriteOptions<'a> {
    pub prefix: &'a Path,
    pub contig: &'a str,
    pub sample_names: &'a [String],
    pub contig_length: Option<u64>,
    pub variant_offset: usize,
    pub row_group_boundaries: &'a [usize],
    pub max_variants: usize,
    pub qc: Option<crate::QcThresholds>,
}

pub(crate) fn write_pgen(
    options: PgenWriteOptions<'_>,
    paired: impl IntoIterator<Item = Result<(SiteMeta, Vec<Call>)>>,
) -> Result<usize> {
    validate_plink_inputs(options.contig, options.sample_names)?;
    let mut created = false;
    match write_pgen_inner(&options, paired, &mut created) {
        Ok(written) => Ok(written),
        Err(error) => {
            // Identical rationale to concat_plink_shards: only delete when THIS call created
            // output, so a failure before the first write leaves a prior good fileset intact.
            if created {
                for extension in ["pgen", "pvar", "psam"] {
                    std::fs::remove_file(fileset_path(options.prefix, extension)).ok();
                }
            }
            Err(error)
        }
    }
}

fn write_pgen_inner(
    options: &PgenWriteOptions<'_>,
    paired: impl IntoIterator<Item = Result<(SiteMeta, Vec<Call>)>>,
    created: &mut bool,
) -> Result<usize> {
    let num_samples = options.sample_names.len();
    let width = length_width(num_samples)?;

    let mut psam = std::io::BufWriter::new(std::fs::File::create(fileset_path(options.prefix, "psam"))?);
    *created = true;
    writeln!(psam, "#FID\tIID\tSEX")?;
    for name in options.sample_names {
        writeln!(psam, "0\t{name}\tNA")?;
    }
    psam.flush()?;

    let mut pvar = std::io::BufWriter::new(std::fs::File::create(fileset_path(options.prefix, "pvar"))?);
    if let Some(length) = options.contig_length {
        writeln!(pvar, "##contig=<ID={},length={}>", options.contig, length)?;
    }
    if let Some(thresholds) = options.qc {
        writeln!(pvar, "##varoco_exportQC={}", thresholds.header_value())?;
    }
    writeln!(pvar, "#CHROM\tPOS\tID\tREF\tALT")?;

    let mut pgen = std::fs::File::create(fileset_path(options.prefix, "pgen"))?;
    let reserved = header_size(options.max_variants.max(1), width);
    pgen.write_all(&vec![0u8; reserved])?;
    let mut pgen = std::io::BufWriter::new(pgen);

    let mut vrtypes: Vec<u8> = Vec::new();
    let mut lengths: Vec<usize> = Vec::new();
    let mut block_offsets: Vec<u64> = Vec::new();
    let mut file_position = reserved as u64;
    let mut reference: Option<Vec<u8>> = None;
    let mut record = Vec::new();
    let mut categories = Vec::with_capacity(num_samples);
    let mut gts: Vec<(Option<u8>, Option<u8>)> = Vec::with_capacity(num_samples);
    let mut written = 0usize;
    let mut seen_at_position: Vec<(Vec<u8>, Vec<Vec<u8>>)> = Vec::new();
    let mut current_position = u64::MAX;

    // binary_search silently answers "not found" on unsorted input, which would skip LD-chain
    // restarts and quietly break byte-identity with sharded output -- wrong output rather than
    // an error, so the ordering this loop assumes is checked up front.
    //
    // Deliberately non-strict: a parquet file may legitimately hold a zero-row row group,
    // which yields two equal boundaries. That is harmless (binary_search still finds the value,
    // and the repeated index really is where the next non-empty row group begins), and
    // demanding strict ascent made `--format pgen` reject a store that `--format plink` and
    // `--format vcf` both accept.
    anyhow::ensure!(
        options.row_group_boundaries.windows(2).all(|pair| pair[0] <= pair[1]),
        "row group boundaries must be ascending",
    );

    for entry in paired {
        let (site, calls) = entry?;
        anyhow::ensure!(
            calls.len() == num_samples,
            "sample count mismatch at position {}: {} calls but {} sample names",
            site.start + 1, calls.len(), num_samples,
        );
        anyhow::ensure!(
            !site.alt_alleles.is_empty(),
            "site at {} has no ALT alleles", site.start + 1,
        );
        // Allele index 255 is the store's missing sentinel, so it can never be a real ALT.
        anyhow::ensure!(
            site.alt_alleles.len() <= 254,
            "site at {} has more than 254 ALT alleles", site.start + 1,
        );
        let position_1based = site.start + 1;
        // Sites arrive coordinate-sorted, so a .pvar ID can only collide at the same position;
        // a global set would be gigabytes at 45M variants. Mirrors plink_encoder.rs:182-220.
        // Note the ID here is `chrom:pos:ref:alt1,alt2,...` -- one key per SITE, not per ALT.
        if position_1based != current_position {
            seen_at_position.clear();
            current_position = position_1based;
        }
        let key = (site.ref_allele.clone(), site.alt_alleles.clone());
        anyhow::ensure!(
            !seen_at_position.contains(&key),
            "duplicate variant ID at {}:{} -- .pvar IDs must be unique",
            options.contig, position_1based,
        );
        seen_at_position.push(key);

        // Two DIFFERENT block indices, and conflating them corrupts every sharded export.
        //
        // The header's block structure is LOCAL: this file declares M = `written`, so its own
        // blocks start at local 0, 65536, ... and `build_header` emits exactly
        // `block_count(written)` offsets. Keying these on the global index instead makes the
        // offset array disagree with the reserved header size whenever `variant_offset` is not
        // a multiple of 65536 -- which is every shard after the first, since production
        // row-group sizes are 10_000 and 1_000_000, neither a multiple of 65536.
        //
        // The LD restart is GLOBAL, because it exists to keep the CONCATENATED file valid:
        // after concat, blocks fall on global multiples, and the record at each must be non-LD.
        let global_index = options.variant_offset + written;
        if written % VARIANTS_PER_BLOCK == 0 {
            block_offsets.push(file_position);
        }
        let restarts = written == 0
            || global_index % VARIANTS_PER_BLOCK == 0
            || options.row_group_boundaries.binary_search(&written).is_ok();
        if restarts {
            reference = None;
        }

        categories.clear();
        categories.extend(calls.iter().map(|call| category(call.gt)));

        record.clear();
        let main_vrtype = encode_record(&categories, reference.as_deref(), &mut record)?;
        gts.clear();
        gts.extend(calls.iter().map(|call| call.gt));
        let multiallelic = encode_aux1(&categories, &gts, site.alt_alleles.len(), &mut record)?;
        let vrtype = main_vrtype | if multiallelic { 0b1000 } else { 0 };

        pgen.write_all(&record)?;
        file_position += record.len() as u64;
        vrtypes.push(vrtype);
        lengths.push(record.len());
        if !matches!(main_vrtype, 2 | 3) {
            reference = Some(categories.clone());
        }

        write!(pvar, "{}\t{}\t{}:{}:", options.contig, position_1based, options.contig, position_1based)?;
        pvar.write_all(&site.ref_allele)?;
        write!(pvar, ":")?;
        for (index, alt) in site.alt_alleles.iter().enumerate() {
            if index > 0 {
                write!(pvar, ",")?;
            }
            pvar.write_all(alt)?;
        }
        write!(pvar, "\t")?;
        pvar.write_all(&site.ref_allele)?;
        write!(pvar, "\t")?;
        for (index, alt) in site.alt_alleles.iter().enumerate() {
            if index > 0 {
                write!(pvar, ",")?;
            }
            pvar.write_all(alt)?;
        }
        writeln!(pvar)?;

        written += 1;
    }
    pvar.flush()?;
    pgen.flush()?;

    // The reserved gap was sized from `max_variants`; a real header longer than it would
    // overwrite the first records. `expected_site_count()` is exact or an upper bound, so this
    // holds -- but it is an unchecked cross-module invariant guarding silent corruption.
    anyhow::ensure!(
        written <= options.max_variants.max(1),
        "wrote {written} variants but only reserved header space for {}",
        options.max_variants.max(1),
    );
    // An empty stream still has one (empty) block, and build_header now REQUIRES
    // block_offsets.len() == block_count(written). Note this is the only case that needs a
    // push here: for written > 0 the loop above pushed at every local multiple of 65536,
    // starting with written == 0.
    if block_offsets.is_empty() {
        block_offsets.push(reserved as u64);
    }
    let header = build_header(written, num_samples, width, &vrtypes, &lengths, &block_offsets)?;
    let mut pgen = pgen.into_inner().map_err(|error| anyhow::anyhow!("flushing .pgen: {error}"))?;
    pgen.seek(SeekFrom::Start(0))?;
    pgen.write_all(&header)?;
    pgen.flush()?;
    Ok(written)
}

/// Read every shard's `.psam` and confirm they agree, returning the shared bytes. Pure
/// validation: runs before anything at `out_prefix` is touched, so a caller error here cannot
/// destroy a prior good fileset.
fn validate_shard_psam_agreement(shard_prefixes: &[PathBuf]) -> Result<Vec<u8>> {
    let Some((first, rest)) = shard_prefixes.split_first() else {
        anyhow::bail!("no shards to concatenate");
    };
    let first_path = fileset_path(first, "psam");
    let psam_bytes = std::fs::read(&first_path)
        .with_context(|| format!("reading {}", first_path.display()))?;
    for shard in rest {
        let path = fileset_path(shard, "psam");
        let bytes = std::fs::read(&path).with_context(|| format!("reading {}", path.display()))?;
        anyhow::ensure!(
            bytes == psam_bytes,
            "shard {} has a different sample set than {}", path.display(), first_path.display(),
        );
    }
    Ok(psam_bytes)
}

/// Parse a shard header far enough to recover its variant count, vrtypes, lengths, and the
/// offset at which its records begin.
struct ShardHeader {
    variants: usize,
    num_samples: usize,
    width: usize,
    vrtypes: Vec<u8>,
    lengths: Vec<usize>,
    records_start: u64,
}

/// Reads ONLY the header, never the whole file. A chromosome-scale shard is multiple GB; the
/// PLINK 1 sibling reads only the cohort-bounded `.fam` whole for the same reason.
fn read_shard_header(path: &Path) -> Result<ShardHeader> {
    use std::io::Read;
    let mut file = std::fs::File::open(path)
        .with_context(|| format!("opening {}", path.display()))?;
    let mut prefix = [0u8; 12];
    file.read_exact(&mut prefix)
        .with_context(|| format!("{} is too short to be a .pgen", path.display()))?;
    anyhow::ensure!(
        prefix[..2] == PGEN_MAGIC && prefix[2] == PGEN_MODE_STANDARD,
        "{} is not a storage-mode 0x10 .pgen", path.display(),
    );
    let variants = u32::from_le_bytes([prefix[3], prefix[4], prefix[5], prefix[6]]) as usize;
    let num_samples = u32::from_le_bytes([prefix[7], prefix[8], prefix[9], prefix[10]]) as usize;
    // Bits 0-3 select BOTH the vrtype width and the length width: 0-3 mean 4-bit vrtypes with
    // 1-4 length bytes, 4-7 mean 8-bit vrtypes. Masking the whole nibble and adding 1 would
    // yield a width up to 16, and `value[..width]` on a [u8; 8] then PANICS. We only ever emit
    // 4-bit vrtypes, so reject anything else rather than mis-parse it.
    let selector = prefix[11] & 0x0f;
    anyhow::ensure!(
        selector <= 3,
        "{} declares 8-bit variant record types, which this writer never produces", path.display(),
    );
    let width = selector as usize + 1;
    let blocks = block_count(variants);
    let Some(remaining) = header_size(variants, width).checked_sub(12) else {
        anyhow::bail!("{} declares an impossible header size", path.display());
    };
    let mut body = vec![0u8; remaining];
    file.read_exact(&mut body)
        .with_context(|| format!("{} is truncated inside its header", path.display()))?;

    let Some(first_offset) = body.get(..8) else {
        anyhow::bail!("{} carries no block offsets", path.display());
    };
    let mut offset_bytes = [0u8; 8];
    offset_bytes.copy_from_slice(first_offset);
    let records_start = u64::from_le_bytes(offset_bytes);

    let mut position = 8 * blocks;
    let mut vrtypes = Vec::with_capacity(variants);
    let mut lengths = Vec::with_capacity(variants);
    for block in 0..blocks {
        let start = block * VARIANTS_PER_BLOCK;
        let in_block = VARIANTS_PER_BLOCK.min(variants.saturating_sub(start));
        let packed_len = in_block.div_ceil(2);
        let Some(packed) = body.get(position..position + packed_len) else {
            anyhow::bail!("{} truncated in its vrtype array", path.display());
        };
        for index in 0..in_block {
            vrtypes.push((packed[index / 2] >> (4 * (index % 2))) & 0x0f);
        }
        position += packed_len;
        for _ in 0..in_block {
            let Some(raw) = body.get(position..position + width) else {
                anyhow::bail!("{} truncated in its length array", path.display());
            };
            let mut value = [0u8; 8];
            value[..width].copy_from_slice(raw);
            lengths.push(u64::from_le_bytes(value) as usize);
            position += width;
        }
    }
    Ok(ShardHeader { variants, num_samples, width, vrtypes, lengths, records_start })
}

/// Test-only window onto `read_shard_header`'s `vrtypes` array, so a test can assert the LD
/// block-boundary rule (vrtype must not be 2 or 3 at a multiple of `VARIANTS_PER_BLOCK`) by real
/// decode, without needing plink2 installed to judge it.
#[cfg(test)]
pub(crate) fn read_shard_vrtype_for_test(path: &Path, variant_index: usize) -> Result<u8> {
    let header = read_shard_header(path)?;
    header.vrtypes.get(variant_index).copied().ok_or_else(|| {
        anyhow::anyhow!(
            "{} has only {} variants, cannot read vrtype at index {variant_index}",
            path.display(),
            header.variants,
        )
    })
}

pub(crate) fn concat_pgen_shards(shard_prefixes: &[PathBuf], out_prefix: &Path) -> Result<()> {
    let psam_bytes = validate_shard_psam_agreement(shard_prefixes)?;
    let mut created = false;
    match concat_pgen_shards_inner(shard_prefixes, out_prefix, &psam_bytes, &mut created) {
        Ok(()) => Ok(()),
        Err(error) => {
            if created {
                for extension in ["pgen", "pvar", "psam"] {
                    std::fs::remove_file(fileset_path(out_prefix, extension)).ok();
                }
            }
            Err(error)
        }
    }
}

fn concat_pgen_shards_inner(
    shard_prefixes: &[PathBuf],
    out_prefix: &Path,
    psam_bytes: &[u8],
    created: &mut bool,
) -> Result<()> {
    let headers: Vec<ShardHeader> = shard_prefixes
        .iter()
        .map(|prefix| read_shard_header(&fileset_path(prefix, "pgen")))
        .collect::<Result<_>>()?;
    let Some(first) = headers.first() else {
        anyhow::bail!("no shards to concatenate");
    };
    for header in &headers {
        anyhow::ensure!(
            header.num_samples == first.num_samples && header.width == first.width,
            "shards disagree on sample count or length width",
        );
    }
    let total: usize = headers.iter().map(|header| header.variants).sum();
    let width = first.width;
    let reserved = header_size(total.max(1), width);

    std::fs::write(fileset_path(out_prefix, "psam"), psam_bytes)?;
    *created = true;

    let mut vrtypes = Vec::with_capacity(total);
    let mut lengths = Vec::with_capacity(total);
    let mut block_offsets = Vec::new();
    let mut file_position = reserved as u64;
    let mut pgen = std::io::BufWriter::new(std::fs::File::create(fileset_path(out_prefix, "pgen"))?);
    pgen.write_all(&vec![0u8; reserved])?;

    let mut pvar = std::io::BufWriter::new(std::fs::File::create(fileset_path(out_prefix, "pvar"))?);
    for (index, (prefix, header)) in shard_prefixes.iter().zip(&headers).enumerate() {
        for (local, length) in header.lengths.iter().enumerate() {
            if (vrtypes.len()) % VARIANTS_PER_BLOCK == 0 {
                block_offsets.push(file_position);
            }
            let Some(vrtype) = header.vrtypes.get(local) else {
                anyhow::bail!("shard {} vrtype array is short", prefix.display());
            };
            vrtypes.push(*vrtype);
            lengths.push(*length);
            file_position += *length as u64;
        }
        let mut records = std::fs::File::open(fileset_path(prefix, "pgen"))?;
        records.seek(SeekFrom::Start(header.records_start))?;
        std::io::copy(&mut records, &mut pgen)?;

        // Streamed line by line: a 45M-variant .pvar is gigabytes, and read_to_string would
        // hold all of it plus the UTF-8 validation copy.
        let source = std::io::BufReader::new(std::fs::File::open(fileset_path(prefix, "pvar"))?);
        for line in std::io::BufRead::lines(source) {
            let line = line?;
            if line.starts_with('#') && index > 0 {
                continue;
            }
            writeln!(pvar, "{line}")?;
        }
    }
    pvar.flush()?;
    pgen.flush()?;

    if block_offsets.is_empty() {
        block_offsets.push(reserved as u64);
    }
    let header = build_header(total, first.num_samples, width, &vrtypes, &lengths, &block_offsets)?;
    let mut pgen = pgen.into_inner().map_err(|error| anyhow::anyhow!("flushing .pgen: {error}"))?;
    pgen.seek(SeekFrom::Start(0))?;
    pgen.write_all(&header)?;
    pgen.flush()?;
    Ok(())
}

// Validation scaffolding only -- a .pgen reader is explicitly out of scope for this project, so
// this decoder exists purely to round-trip what the writer above produces in tests.
#[cfg(test)]
fn read_varint(buffer: &[u8], mut position: usize) -> Option<(u64, usize)> {
    let mut value = 0u64;
    let mut shift = 0u32;
    loop {
        let byte = *buffer.get(position)?;
        position += 1;
        value |= ((byte & 0x7f) as u64) << shift;
        if byte & 0x80 == 0 {
            return Some((value, position));
        }
        shift += 7;
    }
}

#[cfg(test)]
fn decode_difflist_for_test(buffer: &[u8], num_samples: usize) -> Option<(Vec<u32>, Vec<u8>)> {
    let (count, mut position) = read_varint(buffer, 0)?;
    let count = count as usize;
    if count == 0 {
        return Some((Vec::new(), Vec::new()));
    }
    let group_count = count.div_ceil(DIFFLIST_GROUP);
    let width = anchor_width(num_samples);
    let mut anchors = Vec::with_capacity(group_count);
    for _ in 0..group_count {
        let mut bytes = [0u8; 4];
        bytes[..width].copy_from_slice(buffer.get(position..position + width)?);
        anchors.push(u32::from_le_bytes(bytes));
        position += width;
    }
    position += group_count - 1;
    let category_bytes = count.div_ceil(4);
    let packed = buffer.get(position..position + category_bytes)?;
    let categories: Vec<u8> =
        (0..count).map(|index| (packed[index / 4] >> (2 * (index % 4))) & 0b11).collect();
    position += category_bytes;
    let mut ids = Vec::with_capacity(count);
    for group in 0..group_count {
        let mut current = anchors[group];
        ids.push(current);
        let group_len = DIFFLIST_GROUP.min(count - group * DIFFLIST_GROUP);
        for _ in 1..group_len {
            let (delta, next) = read_varint(buffer, position)?;
            position = next;
            current += delta as u32;
            ids.push(current);
        }
    }
    Some((ids, categories))
}

#[cfg(test)]
fn read_u32_le(bytes: &[u8], offset: usize) -> Result<u32> {
    let slice = bytes.get(offset..offset + 4)
        .ok_or_else(|| anyhow::anyhow!("truncated u32 field at offset {offset}"))?;
    let mut array = [0u8; 4];
    array.copy_from_slice(slice);
    Ok(u32::from_le_bytes(array))
}

#[cfg(test)]
fn read_u64_le(bytes: &[u8], offset: usize) -> Result<u64> {
    let slice = bytes.get(offset..offset + 8)
        .ok_or_else(|| anyhow::anyhow!("truncated u64 field at offset {offset}"))?;
    let mut array = [0u8; 8];
    array.copy_from_slice(slice);
    Ok(u64::from_le_bytes(array))
}

/// Reverse of `category_pair_code`: the six codes plink2 actually emits, spelled out because the
/// forward formula (`3 * lower + higher`) is not invertible without knowing which of the two
/// candidate factorizations is the real one.
#[cfg(test)]
fn decode_category_pair_code(code: u8) -> Result<(u8, u8)> {
    match code {
        1 => Ok((0, 1)),
        2 => Ok((0, 2)),
        3 => Ok((0, 3)),
        5 => Ok((1, 2)),
        6 => Ok((1, 3)),
        9 => Ok((2, 3)),
        other => anyhow::bail!("unrecognized category-pair code {other}"),
    }
}

#[cfg(test)]
fn unpack_bits_for_test(bytes: &[u8], count: usize) -> Result<Vec<bool>> {
    let needed = count.div_ceil(8);
    let slice = bytes.get(..needed)
        .ok_or_else(|| anyhow::anyhow!("truncated bitarray: need {needed} bytes for {count} bits"))?;
    Ok((0..count).map(|index| (slice[index / 8] >> (index % 8)) & 1 == 1).collect())
}

/// Reverse of `pack_fixed_width`: values were packed LSB-first into a shared bit accumulator, so
/// they must be pulled back out the same way rather than read byte-aligned.
#[cfg(test)]
fn unpack_fixed_width_for_test(bytes: &[u8], width: u32, count: usize) -> Result<Vec<u32>> {
    if width == 0 {
        return Ok(vec![0u32; count]);
    }
    let mask = (1u64 << width) - 1;
    let mut accumulator = 0u64;
    let mut filled = 0u32;
    let mut byte_index = 0usize;
    let mut values = Vec::with_capacity(count);
    for _ in 0..count {
        while filled < width {
            let byte = *bytes.get(byte_index)
                .ok_or_else(|| anyhow::anyhow!("truncated fixed-width array"))?;
            accumulator |= (byte as u64) << filled;
            filled += 8;
            byte_index += 1;
        }
        values.push((accumulator & mask) as u32);
        accumulator >>= width;
        filled -= width;
    }
    Ok(values)
}

/// Decode one record's main track. Returns the categories and the number of bytes consumed, so
/// the caller can find the trailing aux1 track without re-deriving it from the vrtype.
#[cfg(test)]
fn decode_main_track_for_test(
    vrtype: u8,
    record: &[u8],
    num_samples: usize,
    reference: Option<&[u8]>,
) -> Result<(Vec<u8>, usize)> {
    match vrtype {
        0 => {
            let byte_len = num_samples.div_ceil(4);
            let slice = record.get(..byte_len)
                .ok_or_else(|| anyhow::anyhow!("truncated uncompressed main track"))?;
            let categories: Vec<u8> =
                (0..num_samples).map(|index| (slice[index / 4] >> (2 * (index % 4))) & 0b11).collect();
            Ok((categories, byte_len))
        }
        1 => {
            let pair_code = *record.first()
                .ok_or_else(|| anyhow::anyhow!("truncated type-1 pair code"))?;
            let (lower, higher) = decode_category_pair_code(pair_code)?;
            let bit_bytes = num_samples.div_ceil(8);
            let bits = unpack_bits_for_test(
                record.get(1..).ok_or_else(|| anyhow::anyhow!("truncated type-1 record"))?,
                num_samples,
            )?;
            let mut categories: Vec<u8> =
                bits.iter().map(|bit| if *bit { higher } else { lower }).collect();
            let difflist_bytes = record.get(1 + bit_bytes..)
                .ok_or_else(|| anyhow::anyhow!("truncated type-1 difflist"))?;
            let (ids, values) = decode_difflist_for_test(difflist_bytes, num_samples)
                .ok_or_else(|| anyhow::anyhow!("malformed type-1 difflist"))?;
            for (id, value) in ids.iter().zip(values.iter()) {
                let slot = categories.get_mut(*id as usize)
                    .ok_or_else(|| anyhow::anyhow!("difflist id {id} out of range"))?;
                *slot = *value;
            }
            let consumed = 1 + bit_bytes + difflist_len(&ids, num_samples)?;
            Ok((categories, consumed))
        }
        2 | 3 => {
            let reference = reference.ok_or_else(|| {
                anyhow::anyhow!("vrtype {vrtype} needs an LD reference but none was supplied")
            })?;
            anyhow::ensure!(
                reference.len() == num_samples,
                "LD reference covers {} samples but the record has {num_samples}", reference.len(),
            );
            let inverted = vrtype == 3;
            let mut categories: Vec<u8> =
                reference.iter().map(|value| if inverted { invert_hom(*value) } else { *value }).collect();
            let (ids, values) = decode_difflist_for_test(record, num_samples)
                .ok_or_else(|| anyhow::anyhow!("malformed LD difflist"))?;
            // Mirrors `ld_difference`: vrtype 3 stores `invert_hom(current)`, so reading it back
            // un-inverts. `invert_hom` is its own inverse, so this recovers the stored value
            // unchanged for vrtype 2 (`inverted` false).
            for (id, value) in ids.iter().zip(values.iter()) {
                let slot = categories.get_mut(*id as usize)
                    .ok_or_else(|| anyhow::anyhow!("difflist id {id} out of range"))?;
                *slot = if inverted { invert_hom(*value) } else { *value };
            }
            let consumed = difflist_len(&ids, num_samples)?;
            Ok((categories, consumed))
        }
        4 | 6 | 7 => {
            let excluded = match vrtype {
                4 => CAT_HOM_REF,
                6 => CAT_HOM_ALT,
                _ => CAT_MISSING,
            };
            let mut categories = vec![excluded; num_samples];
            let (ids, values) = decode_difflist_for_test(record, num_samples)
                .ok_or_else(|| anyhow::anyhow!("malformed difflist"))?;
            for (id, value) in ids.iter().zip(values.iter()) {
                let slot = categories.get_mut(*id as usize)
                    .ok_or_else(|| anyhow::anyhow!("difflist id {id} out of range"))?;
                *slot = *value;
            }
            let consumed = difflist_len(&ids, num_samples)?;
            Ok((categories, consumed))
        }
        other => anyhow::bail!("unsupported main-track vrtype {other} in test decoder"),
    }
}

/// The pre-patch default genotype for each category: REF/ALT1 for a het, ALT1/ALT1 for a
/// hom-alt. `apply_aux1_for_test` overwrites the entries the patch track actually names.
#[cfg(test)]
fn categories_to_genotypes(categories: &[u8]) -> Vec<(Option<u8>, Option<u8>)> {
    categories.iter().map(|category| match *category {
        CAT_HOM_REF => (Some(0), Some(0)),
        CAT_HET => (Some(0), Some(1)),
        CAT_HOM_ALT => (Some(1), Some(1)),
        _ => (None, None),
    }).collect()
}

#[cfg(test)]
fn apply_aux1_for_test(
    categories: &[u8],
    genotypes: &mut [(Option<u8>, Option<u8>)],
    alt_count: usize,
    aux1: &[u8],
) -> Result<()> {
    let format_byte = *aux1.first().ok_or_else(|| anyhow::anyhow!("truncated aux1 format byte"))?;
    let cat1_format = format_byte & 0x0f;
    let cat2_format = (format_byte >> 4) & 0x0f;
    let mut position = 1usize;

    let cat1_members: Vec<usize> = categories.iter().enumerate()
        .filter(|(_, value)| **value == CAT_HET).map(|(index, _)| index).collect();
    let cat2_members: Vec<usize> = categories.iter().enumerate()
        .filter(|(_, value)| **value == CAT_HOM_ALT).map(|(index, _)| index).collect();

    if cat1_format != 15 {
        let flags = unpack_bits_for_test(
            aux1.get(position..).ok_or_else(|| anyhow::anyhow!("truncated aux1 category-1 flags"))?,
            cat1_members.len(),
        )?;
        position += cat1_members.len().div_ceil(8);
        let patched_count = flags.iter().filter(|flag| **flag).count();
        let width = cat1_index_bits(alt_count);
        let values = unpack_fixed_width_for_test(
            aux1.get(position..).ok_or_else(|| anyhow::anyhow!("truncated aux1 category-1 values"))?,
            width,
            patched_count,
        )?;
        position += (patched_count * width as usize).div_ceil(8);
        let mut value_iter = values.into_iter();
        for (member_index, flagged) in cat1_members.iter().zip(flags.iter()) {
            if *flagged {
                let raw = value_iter.next()
                    .ok_or_else(|| anyhow::anyhow!("aux1 category-1 value stream ran short"))?;
                let slot = genotypes.get_mut(*member_index)
                    .ok_or_else(|| anyhow::anyhow!("aux1 category-1 member {member_index} out of range"))?;
                *slot = (Some(0), Some(raw as u8 + 2));
            }
        }
    }

    if cat2_format != 15 {
        let flags = unpack_bits_for_test(
            aux1.get(position..).ok_or_else(|| anyhow::anyhow!("truncated aux1 category-2 flags"))?,
            cat2_members.len(),
        )?;
        position += cat2_members.len().div_ceil(8);
        let patched_count = flags.iter().filter(|flag| **flag).count();
        if alt_count == 2 {
            let bits = unpack_bits_for_test(
                aux1.get(position..).ok_or_else(|| anyhow::anyhow!("truncated aux1 category-2 bits"))?,
                patched_count,
            )?;
            let mut bit_iter = bits.into_iter();
            for (member_index, flagged) in cat2_members.iter().zip(flags.iter()) {
                if *flagged {
                    let is_hom_alt2 = bit_iter.next()
                        .ok_or_else(|| anyhow::anyhow!("aux1 category-2 bit stream ran short"))?;
                    let pair = if is_hom_alt2 { (2u8, 2u8) } else { (1u8, 2u8) };
                    let slot = genotypes.get_mut(*member_index).ok_or_else(|| {
                        anyhow::anyhow!("aux1 category-2 member {member_index} out of range")
                    })?;
                    *slot = (Some(pair.0), Some(pair.1));
                }
            }
        } else {
            let width = cat2_index_bits(alt_count);
            let values = unpack_fixed_width_for_test(
                aux1.get(position..).ok_or_else(|| anyhow::anyhow!("truncated aux1 category-2 values"))?,
                width,
                patched_count * 2,
            )?;
            let mut value_iter = values.into_iter();
            for (member_index, flagged) in cat2_members.iter().zip(flags.iter()) {
                if *flagged {
                    let low = value_iter.next()
                        .ok_or_else(|| anyhow::anyhow!("aux1 category-2 value stream ran short"))?;
                    let high = value_iter.next()
                        .ok_or_else(|| anyhow::anyhow!("aux1 category-2 value stream ran short"))?;
                    let slot = genotypes.get_mut(*member_index).ok_or_else(|| {
                        anyhow::anyhow!("aux1 category-2 member {member_index} out of range")
                    })?;
                    *slot = (Some(low as u8 + 1), Some(high as u8 + 1));
                }
            }
        }
    }
    Ok(())
}

/// `path` is the `.pgen`; its sibling `.pvar` supplies the per-variant ALT count the aux1 patch
/// track needs (`path` always ends in a literal `.pgen`, so `with_extension` is safe here, unlike
/// the fileset-prefix case `fileset_path` exists to handle).
#[cfg(test)]
fn read_pvar_alt_counts_for_test(pgen_path: &Path) -> Result<Vec<usize>> {
    let pvar_path = pgen_path.with_extension("pvar");
    let content = std::fs::read_to_string(&pvar_path)
        .map_err(|error| anyhow::anyhow!("reading {}: {error}", pvar_path.display()))?;
    Ok(content
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            line.split('\t').nth(4)
                .ok_or_else(|| anyhow::anyhow!("malformed .pvar row: {line}"))
                .map(|alt_field| alt_field.split(',').count())
        })
        .collect::<Result<Vec<usize>>>()?)
}

#[cfg(test)]
pub(crate) fn decode_pgen_genotypes_for_test(
    path: &Path,
    num_samples: usize,
) -> Result<Vec<Vec<(Option<u8>, Option<u8>)>>> {
    let bytes = std::fs::read(path)
        .map_err(|error| anyhow::anyhow!("reading {}: {error}", path.display()))?;
    anyhow::ensure!(bytes.len() >= 12, "file too short for a .pgen header");
    let magic: [u8; 2] = bytes.get(0..2)
        .and_then(|slice| slice.try_into().ok())
        .ok_or_else(|| anyhow::anyhow!("truncated .pgen magic"))?;
    anyhow::ensure!(magic == PGEN_MAGIC, "bad .pgen magic {magic:?}");
    let mode = *bytes.get(2).ok_or_else(|| anyhow::anyhow!("truncated .pgen mode byte"))?;
    anyhow::ensure!(mode == PGEN_MODE_STANDARD, "unsupported .pgen storage mode {mode}");
    let variants = read_u32_le(&bytes, 3)? as usize;
    let header_samples = read_u32_le(&bytes, 7)? as usize;
    anyhow::ensure!(
        header_samples == num_samples,
        "header declares {header_samples} samples but caller passed {num_samples}",
    );
    let storage_byte = *bytes.get(11).ok_or_else(|| anyhow::anyhow!("truncated .pgen storage byte"))?;
    anyhow::ensure!(storage_byte >> 6 == 1, "expected no provisional REFs in the storage byte");
    anyhow::ensure!((storage_byte >> 4) & 0b11 == 0, "expected no allele-count array in the storage byte");
    let width = ((storage_byte & 0x0f) as usize) + 1;

    let blocks = block_count(variants);
    let mut position = 12usize;
    let mut block_offsets = Vec::with_capacity(blocks);
    for _ in 0..blocks {
        block_offsets.push(read_u64_le(&bytes, position)?);
        position += 8;
    }

    let mut vrtypes = Vec::with_capacity(variants);
    let mut lengths = Vec::with_capacity(variants);
    for block in 0..blocks {
        let start = block * VARIANTS_PER_BLOCK;
        let end = (start + VARIANTS_PER_BLOCK).min(variants);
        let count = end - start;
        let vrtype_bytes = count.div_ceil(2);
        let slice = bytes.get(position..position + vrtype_bytes)
            .ok_or_else(|| anyhow::anyhow!("truncated vrtype array for block {block}"))?;
        for index in 0..count {
            let byte = slice[index / 2];
            vrtypes.push(if index % 2 == 0 { byte & 0x0f } else { (byte >> 4) & 0x0f });
        }
        position += vrtype_bytes;
        for _ in 0..count {
            let field = bytes.get(position..position + width)
                .ok_or_else(|| anyhow::anyhow!("truncated length array for block {block}"))?;
            let mut array = [0u8; 8];
            array[..width].copy_from_slice(field);
            lengths.push(u64::from_le_bytes(array) as usize);
            position += width;
        }
    }

    let alt_counts = read_pvar_alt_counts_for_test(path)?;
    let pvar_path = path.with_extension("pvar");
    anyhow::ensure!(
        alt_counts.len() == variants,
        "{} has {} data rows but the .pgen header declares {variants} variants",
        pvar_path.display(), alt_counts.len(),
    );

    let mut genotypes = Vec::with_capacity(variants);
    let mut reference: Option<Vec<u8>> = None;
    let mut current_block = usize::MAX;
    let mut record_offset = 0u64;

    for index in 0..variants {
        let block = index / VARIANTS_PER_BLOCK;
        if block != current_block {
            record_offset = *block_offsets.get(block)
                .ok_or_else(|| anyhow::anyhow!("missing block offset for block {block}"))?;
            current_block = block;
        }
        let record_start = record_offset as usize;
        let record_len = *lengths.get(index)
            .ok_or_else(|| anyhow::anyhow!("missing length for variant {index}"))?;
        let record = bytes.get(record_start..record_start + record_len).ok_or_else(|| {
            anyhow::anyhow!("record {index} at offset {record_start} (len {record_len}) runs past the file")
        })?;

        let vrtype = *vrtypes.get(index).ok_or_else(|| anyhow::anyhow!("missing vrtype for variant {index}"))?;
        let main_vrtype = vrtype & 7;
        let (categories, consumed) =
            decode_main_track_for_test(main_vrtype, record, num_samples, reference.as_deref())?;
        let mut genotype_row = categories_to_genotypes(&categories);
        if vrtype & 0b1000 != 0 {
            let alt_count = *alt_counts.get(index)
                .ok_or_else(|| anyhow::anyhow!("missing .pvar ALT count for variant {index}"))?;
            let aux1 = record.get(consumed..)
                .ok_or_else(|| anyhow::anyhow!("record {index} has no room for its aux1 track"))?;
            apply_aux1_for_test(&categories, &mut genotype_row, alt_count, aux1)?;
        }
        if !matches!(main_vrtype, 2 | 3) {
            reference = Some(categories);
        }
        genotypes.push(genotype_row);
        record_offset += record_len as u64;
    }

    Ok(genotypes)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn varint_round_trip() {
        for value in [0u64, 1, 127, 128, 300, 16383, 16384, 1 << 30] {
            let mut buffer = Vec::new();
            write_varint(value, &mut buffer);
            assert_eq!(buffer.len(), varint_len(value), "varint_len disagrees for {value}");
            let (decoded, consumed) = read_varint(&buffer, 0).unwrap();
            assert_eq!(decoded, value);
            assert_eq!(consumed, buffer.len());
        }
    }

    // Boundaries measured against plink2: a 256-sample cohort gets 2-byte anchors and a
    // 65536-sample cohort gets 3-byte. The width covers `num_samples` itself, NOT the largest
    // sample ID. Do not "simplify" these to `<=` — that is a silent whole-file corruption at
    // exactly N = 256 / 65536 / 16777216.
    #[test]
    fn anchor_width_thresholds() {
        assert_eq!(anchor_width(1), 1);
        assert_eq!(anchor_width(255), 1);
        assert_eq!(anchor_width(256), 2);
        assert_eq!(anchor_width(65_535), 2);
        assert_eq!(anchor_width(65_536), 3);
        assert_eq!(anchor_width(16_777_215), 3);
        assert_eq!(anchor_width(16_777_216), 4);
    }

    #[test]
    fn pack_2bit_low_order_pair_first() {
        let mut buffer = Vec::new();
        pack_2bit([0u8, 1, 2, 3].into_iter(), &mut buffer);
        assert_eq!(buffer, vec![0b11_10_01_00]);
        buffer.clear();
        pack_2bit([0u8, 1, 2, 3, 1].into_iter(), &mut buffer);
        assert_eq!(buffer, vec![0b11_10_01_00, 0b01], "tail bits must be zero");
    }

    #[test]
    fn pack_bits_low_order_first() {
        let mut buffer = Vec::new();
        pack_bits([true, false, true].into_iter(), &mut buffer);
        assert_eq!(buffer, vec![0b101]);
    }

    #[test]
    fn pack_fixed_width_zero_width_emits_nothing() {
        let mut buffer = Vec::new();
        pack_fixed_width([0u32, 0, 0].into_iter(), 0, &mut buffer);
        assert!(buffer.is_empty());
    }

    #[test]
    fn pack_fixed_width_two_bits() {
        let mut buffer = Vec::new();
        pack_fixed_width([0u32, 1, 2, 2].into_iter(), 2, &mut buffer);
        assert_eq!(buffer, vec![0b10_10_01_00]);
    }

    // Group-size hints are only emitted for non-final groups, which are always full (64 entries),
    // so `run_len - 63` can never underflow. This proves the boundary rather than assuming it.
    #[test]
    fn difflist_exactly_one_full_group_has_no_hints() {
        let ids: Vec<u32> = (0..64).collect();
        let categories = vec![1u8; 64];
        let mut buffer = Vec::new();
        encode_difflist(&ids, &categories, 1000, &mut buffer).unwrap();
        let (decoded_ids, decoded_categories) = decode_difflist_for_test(&buffer, 1000).unwrap();
        assert_eq!(decoded_ids, ids);
        assert_eq!(decoded_categories, categories);
    }

    #[test]
    fn difflist_two_groups_round_trip() {
        let ids: Vec<u32> = (0..65).map(|index| index * 3).collect();
        let categories: Vec<u8> = (0..65).map(|index| (index % 3 + 1) as u8).collect();
        let mut buffer = Vec::new();
        encode_difflist(&ids, &categories, 5000, &mut buffer).unwrap();
        assert_eq!(buffer.len(), difflist_len(&ids, 5000).unwrap(), "predicted length must match");
        let (decoded_ids, decoded_categories) = decode_difflist_for_test(&buffer, 5000).unwrap();
        assert_eq!(decoded_ids, ids);
        assert_eq!(decoded_categories, categories);
    }

    #[test]
    fn difflist_empty_is_single_zero_byte() {
        let mut buffer = Vec::new();
        encode_difflist(&[], &[], 5000, &mut buffer).unwrap();
        assert_eq!(buffer, vec![0u8]);
    }

    #[test]
    fn difflist_rejects_unsorted_ids() {
        let mut buffer = Vec::new();
        assert!(encode_difflist(&[5, 3], &[1, 1], 5000, &mut buffer).is_err());
        // A rejected call must not have dirtied the caller's buffer.
        assert!(buffer.is_empty(), "failed encode left {} stray bytes", buffer.len());
    }

    #[test]
    fn category_mapping_including_half_calls() {
        assert_eq!(category((Some(0), Some(0))), CAT_HOM_REF);
        assert_eq!(category((Some(0), Some(1))), CAT_HET);
        assert_eq!(category((Some(3), Some(0))), CAT_HET);
        assert_eq!(category((Some(1), Some(1))), CAT_HOM_ALT);
        assert_eq!(category((Some(1), Some(2))), CAT_HOM_ALT);
        assert_eq!(category((None, None)), CAT_MISSING);
        // PGEN has no half-call category, so a half call collapses to missing -- same as .bed.
        assert_eq!(category((Some(0), None)), CAT_MISSING);
        assert_eq!(category((None, Some(1))), CAT_MISSING);
    }

    // Golden vector: plink2's own uncompressed main track for genotypes 0/0, 0/1, 1/1, ./., 0/1
    // over 5 samples, taken from tiny.pgen record 0. This pins the CATEGORY POLARITY, which is
    // inverted relative to .bed -- the single easiest thing to get backwards here.
    // (Deliberately calls pack_2bit directly: with 5 samples a difflist beats the uncompressed
    // form, so the encoder would not select vrtype 0 for this input.)
    #[test]
    fn packed_categories_match_plink2_golden_bytes() {
        let categories = [CAT_HOM_REF, CAT_HET, CAT_HOM_ALT, CAT_MISSING, CAT_HET];
        let mut buffer = Vec::new();
        pack_2bit(categories.iter().copied(), &mut buffer);
        assert_eq!(buffer, vec![0xe4, 0x01]);
    }

    #[test]
    fn all_hom_ref_picks_difflist_type_4() {
        let categories = vec![CAT_HOM_REF; 1000];
        let mut buffer = Vec::new();
        let vrtype = encode_record(&categories, None, &mut buffer).unwrap();
        assert_eq!(vrtype, 4, "an all-hom-ref record is one empty difflist");
        assert_eq!(buffer, vec![0u8]);
    }

    #[test]
    fn all_missing_picks_difflist_type_7() {
        let categories = vec![CAT_MISSING; 1000];
        let mut buffer = Vec::new();
        let vrtype = encode_record(&categories, None, &mut buffer).unwrap();
        assert_eq!(vrtype, 7);
        assert_eq!(buffer, vec![0u8]);
    }

    #[test]
    fn all_hom_alt_picks_difflist_type_6() {
        let categories = vec![CAT_HOM_ALT; 1000];
        let mut buffer = Vec::new();
        let vrtype = encode_record(&categories, None, &mut buffer).unwrap();
        assert_eq!(vrtype, 6);
        assert_eq!(buffer, vec![0u8]);
    }

    // Half het / half hom-ref over many samples: no single category dominates enough for a
    // difflist, so the two-category 1-bit form must win over both uncompressed and difflist.
    #[test]
    fn balanced_two_category_record_picks_type_1() {
        let categories: Vec<u8> =
            (0..4000).map(|index| if index % 2 == 0 { CAT_HOM_REF } else { CAT_HET }).collect();
        let mut buffer = Vec::new();
        let vrtype = encode_record(&categories, None, &mut buffer).unwrap();
        assert_eq!(vrtype, 1);
        assert_eq!(buffer[0], 1, "category pair (0,1) is coded 1");
        assert!(buffer.len() < 4000usize.div_ceil(4), "type 1 must beat uncompressed here");
    }

    // Plink2 rejects a `.pgen` whose difflist exceeds its length cap even when the difflist is
    // smaller in bytes than the uncompressed form. 5000 samples: 700 are non-hom-ref (350 HET +
    // 350 HOM_ALT), 4300 hom-ref. Before the eligibility gate this record priced as: vrtype 0
    // (uncompressed) = 5000/4 = 1250 bytes; vrtype 1 (rare-list) = 1 + 625 + difflist_len(350
    // rare ids) = 1077 bytes; vrtype 4 (difflist excluding hom-ref) = difflist_len(700 ids) =
    // 898 bytes -- the smallest, so the OLD code picked vrtype 4. But 700 > N/8 = 625, so vrtype
    // 4 is invalid, AND its 350-entry rare list also exceeds vrtype 1's tighter N/16-1 = 311
    // cap, so vrtype 1 is invalid too. Only vrtype 0 remains eligible.
    #[test]
    fn oversized_plain_difflist_falls_back_to_uncompressed() {
        let num_samples = 5000usize;
        let mut categories = vec![CAT_HOM_REF; num_samples];
        for (index, category) in categories.iter_mut().take(700).enumerate() {
            *category = if index % 2 == 0 { CAT_HET } else { CAT_HOM_ALT };
        }
        let mut buffer = Vec::new();
        let vrtype = encode_record(&categories, None, &mut buffer).unwrap();
        assert_eq!(vrtype, 0, "a difflist and rare-list both over their caps must fall back to vrtype 0");
        assert_eq!(buffer.len(), num_samples.div_ceil(4));
    }

    // Vrtype 1's rare-category list has its own cap (N/16 - 1 = 49 at N=800), tighter than the
    // other encodings' N/8. 800 samples: 540 hom-ref, 200 het, 60 hom-alt. The two commonest
    // categories are hom-ref and het, so the rare list is the 60 hom-alt samples -- 60 > 49.
    // Before the eligibility gate this priced as: vrtype 0 = 800/4 = 200 bytes; vrtype 1 = 1 +
    // 100 + difflist_len(60 rare ids) = 178 bytes -- the smallest, so the OLD code picked
    // vrtype 1. vrtype 4 (difflist excluding hom-ref, 260 ids) is also over its own N/8 = 100
    // cap regardless, so only vrtype 0 remains eligible after the fix.
    #[test]
    fn oversized_rare_list_does_not_select_type_1() {
        let num_samples = 800usize;
        let mut categories = vec![CAT_HOM_REF; num_samples];
        categories[540..740].fill(CAT_HET);
        categories[740..800].fill(CAT_HOM_ALT);
        let mut buffer = Vec::new();
        let vrtype = encode_record(&categories, None, &mut buffer).unwrap();
        assert_ne!(vrtype, 1, "a rare list over the N/16-1 cap must not select vrtype 1");
        assert_eq!(vrtype, 0, "every difflist candidate here is over its own cap");
        assert_eq!(buffer.len(), num_samples.div_ceil(4));
    }

    // Same shape as `oversized_plain_difflist_falls_back_to_uncompressed`, but through the LD
    // path: a reference of all hom-ref compared against a current record with 700 differing
    // samples (350 het + 350 hom-alt). Before the fix, vrtype 2 (plain LD difflist, 700 ids) and
    // vrtype 4 (700 ids, same set) both priced at 898 bytes; ties break to the lower vrtype
    // number, so the OLD code picked vrtype 2. 700 > N/8 = 625 makes both invalid, and the
    // inverted LD form (vrtype 3) differs at all 5000 positions -- also invalid and far more
    // expensive besides -- so LD must not be selected at all here.
    #[test]
    fn oversized_ld_difflist_does_not_select_type_2_or_3() {
        let num_samples = 5000usize;
        let reference = vec![CAT_HOM_REF; num_samples];
        let mut current = reference.clone();
        for (index, category) in current.iter_mut().take(700).enumerate() {
            *category = if index % 2 == 0 { CAT_HET } else { CAT_HOM_ALT };
        }
        let mut buffer = Vec::new();
        let vrtype = encode_record(&current, Some(&reference), &mut buffer).unwrap();
        assert!(!matches!(vrtype, 2 | 3), "an LD difflist over the N/8 cap must not be selected");
        assert_eq!(vrtype, 0, "every eligible non-LD candidate is over its cap too, except uncompressed");
        assert_eq!(buffer.len(), num_samples.div_ceil(4));
    }

    // The N/8 cap is INCLUSIVE: a difflist landing exactly on the boundary (length * 8 ==
    // num_samples) is still a legal candidate, not excluded as if the predicate were `<` instead
    // of `<=`. 800 samples, 100 non-hom-ref (100 * 8 == 800), so vrtype 4's difflist sits exactly
    // at the cap.
    #[test]
    fn difflist_length_cap_is_inclusive_at_the_boundary() {
        let num_samples = 800usize;
        let mut categories = vec![CAT_HOM_REF; num_samples];
        categories[0..100].fill(CAT_HET);
        let priced = price_candidates(&categories, num_samples, None).unwrap();
        assert!(
            priced.iter().any(|(_, vrtype)| *vrtype == 4),
            "a 100-entry difflist at N=800 (cap = N/8 = 100) must still be priced as vrtype 4",
        );
    }

    // Regression test for a real failure: a genuine 5000-sample export produced a 312-entry
    // rare list here. The ORIGINAL predicate `length * 16 < num_samples` wrongly called this
    // eligible (312 * 16 = 4992 < 5000); plink2 rejected the file with `Error: Invalid 1-bit
    // genotype record`. `floor(5000 / 16) - 1 == 311`, so 312 must be excluded.
    #[test]
    fn rare_list_312_at_n5000_is_ineligible() {
        let mut categories = vec![CAT_HOM_REF; 4200];
        categories.extend(vec![CAT_HET; 488]);
        categories.extend(vec![CAT_HOM_ALT; 312]);
        assert_eq!(categories.len(), 5000);
        let priced = price_candidates(&categories, 5000, None).unwrap();
        assert!(
            priced.iter().all(|(_, vrtype)| *vrtype != 1),
            "a 312-entry rare list at N=5000 (cap = floor(N/16)-1 = 311) must not be priced as vrtype 1",
        );
    }

    // The N/16-1 cap is inclusive at the true boundary: 311 entries at N=5000 (not a multiple of
    // 16, where the naive `N/16 - 1` cross-multiplication disagrees with the true floor-based
    // cap) must remain an eligible candidate.
    #[test]
    fn rare_list_311_at_n5000_is_eligible() {
        let mut categories = vec![CAT_HOM_REF; 4200];
        categories.extend(vec![CAT_HET; 489]);
        categories.extend(vec![CAT_HOM_ALT; 311]);
        assert_eq!(categories.len(), 5000);
        let priced = price_candidates(&categories, 5000, None).unwrap();
        assert!(
            priced.iter().any(|(_, vrtype)| *vrtype == 1),
            "a 311-entry rare list at N=5000 (cap = floor(N/16)-1 = 311) must still be priced as vrtype 1",
        );
    }

    // Every candidate is priced and the smallest wins; ties go to the lowest vrtype.
    #[test]
    fn chosen_encoding_never_exceeds_uncompressed() {
        for seed in 0..40u32 {
            let categories: Vec<u8> =
                (0..500u32).map(|index| ((index.wrapping_mul(seed).wrapping_add(index / 7)) % 4) as u8).collect();
            let mut buffer = Vec::new();
            let vrtype = encode_record(&categories, None, &mut buffer).unwrap();
            assert!(buffer.len() <= 500usize.div_ceil(4), "seed {seed} chose a larger encoding (vrtype {vrtype})");
            assert!(matches!(vrtype, 0 | 1 | 4 | 6 | 7), "unexpected vrtype {vrtype}");
        }
    }

    // plink2 golden vector: site C -> T,G (2 ALTs), genotypes 0/1, 0/2, 1/2, 2/2, ./.
    #[test]
    fn aux1_two_alt_site_matches_plink2_bytes() {
        let gts = [
            (Some(0), Some(1)), (Some(0), Some(2)), (Some(1), Some(2)), (Some(2), Some(2)), (None, None),
        ];
        let categories: Vec<u8> = gts.iter().map(|gt| category(*gt)).collect();
        let mut buffer = Vec::new();
        let emitted = encode_aux1(&categories, &gts, 2, &mut buffer).unwrap();
        assert!(emitted);
        assert_eq!(buffer, vec![0x00, 0x02, 0x03, 0x02]);
    }

    // plink2 golden vector: site T -> C,A,GG (3 ALTs), genotypes 0/3, 1/2, 3/3, 0/0, ./.
    #[test]
    fn aux1_three_alt_site_matches_plink2_bytes() {
        let gts = [
            (Some(0), Some(3)), (Some(1), Some(2)), (Some(3), Some(3)), (Some(0), Some(0)), (None, None),
        ];
        let categories: Vec<u8> = gts.iter().map(|gt| category(*gt)).collect();
        let mut buffer = Vec::new();
        let emitted = encode_aux1(&categories, &gts, 3, &mut buffer).unwrap();
        assert!(emitted);
        assert_eq!(buffer, vec![0x00, 0x01, 0x01, 0x03, 0xa4]);
    }

    // A site can declare 2+ ALTs in .pvar while no sample actually uses ALT2. plink2 emits vrtype
    // 0x00 with bit 3 CLEAR for exactly this shape (verified against its own output), so matching
    // it is correct rather than merely convenient.
    #[test]
    fn aux1_absent_when_no_genotype_uses_a_later_alt() {
        let gts = [(Some(0), Some(1)), (Some(1), Some(1)), (Some(0), Some(0)), (None, None)];
        let categories: Vec<u8> = gts.iter().map(|gt| category(*gt)).collect();
        let mut buffer = Vec::new();
        let emitted = encode_aux1(&categories, &gts, 2, &mut buffer).unwrap();
        assert!(!emitted);
        assert!(buffer.is_empty(), "no patch track means no bytes at all");
    }

    // At a 2-ALT site the category-2 patch is a bare hom-ALT2-vs-het bitarray with no room for an
    // allele index, so an out-of-range allele would be silently recorded as a DIFFERENT genotype.
    #[test]
    fn aux1_rejects_an_allele_index_above_the_alt_count() {
        let gts = [(Some(0), Some(3)), (Some(0), Some(0))];
        let categories: Vec<u8> = gts.iter().map(|gt| category(*gt)).collect();
        let mut buffer = Vec::new();
        assert!(encode_aux1(&categories, &gts, 2, &mut buffer).is_err());
        assert!(buffer.is_empty(), "failed encode left stray bytes");
    }

    // Same rejection, but through the category-2 (hom-ALT) branch: a hom-ALT3 call at a 2-ALT
    // site references an allele the site does not have.
    #[test]
    fn aux1_rejects_an_out_of_range_hom_alt_pair() {
        let gts = [(Some(3), Some(3)), (Some(0), Some(0))];
        let categories: Vec<u8> = gts.iter().map(|gt| category(*gt)).collect();
        let mut buffer = Vec::new();
        assert!(encode_aux1(&categories, &gts, 2, &mut buffer).is_err());
        assert!(buffer.is_empty(), "failed encode left stray bytes");
    }

    // Only one category needs patching -> the other nibble is the empty-patch code 15.
    #[test]
    fn aux1_uses_empty_patch_code_for_unpatched_category() {
        let gts = [(Some(0), Some(2)), (Some(1), Some(1)), (Some(0), Some(0))];
        let categories: Vec<u8> = gts.iter().map(|gt| category(*gt)).collect();
        let mut buffer = Vec::new();
        let emitted = encode_aux1(&categories, &gts, 2, &mut buffer).unwrap();
        assert!(emitted);
        assert_eq!(buffer[0] & 0x0f, 0, "category 1 has a patch");
        assert_eq!(buffer[0] >> 4, 15, "category 2 has none");
    }

    #[test]
    fn aux1_index_widths() {
        assert_eq!(cat1_index_bits(2), 0);
        assert_eq!(cat1_index_bits(3), 1);
        assert_eq!(cat1_index_bits(5), 2);
        assert_eq!(cat1_index_bits(17), 4);
        assert_eq!(cat1_index_bits(257), 8);
        assert_eq!(cat2_index_bits(4), 2);
        assert_eq!(cat2_index_bits(16), 4);
        assert_eq!(cat2_index_bits(256), 8);
    }

    #[test]
    fn identical_record_encodes_as_empty_ld_difflist() {
        let previous: Vec<u8> = (0..1000).map(|index| (index % 4) as u8).collect();
        let current = previous.clone();
        let mut buffer = Vec::new();
        let vrtype = encode_record(&current, Some(&previous), &mut buffer).unwrap();
        assert_eq!(vrtype, 2, "an unchanged record is one empty LD difflist");
        assert_eq!(buffer, vec![0u8]);
    }

    // Type 3 compares against the reference with categories 0 and 2 swapped. A record that is the
    // exact inversion of its predecessor is therefore free under type 3 and expensive under type 2.
    #[test]
    fn inverted_record_encodes_as_type_3() {
        let previous: Vec<u8> = (0..1000)
            .map(|index| if index % 2 == 0 { CAT_HOM_REF } else { CAT_HOM_ALT })
            .collect();
        let current: Vec<u8> = previous
            .iter()
            .map(|value| match *value { CAT_HOM_REF => CAT_HOM_ALT, CAT_HOM_ALT => CAT_HOM_REF, other => other })
            .collect();
        let mut buffer = Vec::new();
        let vrtype = encode_record(&current, Some(&previous), &mut buffer).unwrap();
        assert_eq!(vrtype, 3);
        assert_eq!(buffer, vec![0u8]);
    }

    #[test]
    fn no_reference_never_selects_an_ld_type() {
        let current: Vec<u8> = (0..1000).map(|index| (index % 4) as u8).collect();
        let mut buffer = Vec::new();
        let vrtype = encode_record(&current, None, &mut buffer).unwrap();
        assert!(!matches!(vrtype, 2 | 3), "restarting records must not be LD-compressed");
    }

    #[test]
    fn ld_never_chosen_when_a_non_ld_form_is_smaller() {
        // The reference must differ from the current record under BOTH the plain and the inverted
        // comparison, or one of the LD candidates ties the winner. all-missing inverts to
        // all-missing (invert_hom only swaps hom-REF/hom-ALT), so both LD difflists span every
        // sample while type 4's is empty.
        let previous = vec![CAT_MISSING; 1000];
        let current = vec![CAT_HOM_REF; 1000];
        let mut buffer = Vec::new();
        let vrtype = encode_record(&current, Some(&previous), &mut buffer).unwrap();
        assert_eq!(vrtype, 4);
        assert_eq!(buffer, vec![0u8]);
    }

    // The spec promises ties break to the LOWEST vrtype. Here type 3 (inverted reference matches
    // exactly -> empty difflist) and type 4 (all hom-REF -> empty difflist) are both 1 byte, so
    // the lower number must win. Code that instead takes whichever candidate it evaluated first
    // would return 4 and fail here.
    #[test]
    fn equal_length_candidates_break_to_the_lowest_vrtype() {
        let previous = vec![CAT_HOM_ALT; 1000];
        let current = vec![CAT_HOM_REF; 1000];
        let mut buffer = Vec::new();
        let vrtype = encode_record(&current, Some(&previous), &mut buffer).unwrap();
        assert_eq!(vrtype, 3);
        assert_eq!(buffer, vec![0u8]);
    }

    // vrtype 3 stores `invert_hom(current)` in its difflist, not `current` verbatim -- confirmed
    // against real plink2 (`--export vcf`): a directly-stored hom-REF entry decoded back as
    // hom-ALT. `invert_hom` is identity on HET/MISSING, so this only bites hom-REF/hom-ALT
    // difflist entries, which is why every prior LD test (all HET/MISSING-only difflists, or
    // empty ones) missed it. Checking the raw wire bytes here (not just a round trip through our
    // own decoder) pins the actual stored value, guarding against regressing to the naive form.
    #[test]
    fn ld_inverted_difflist_stores_the_inverted_value_not_the_raw_one() {
        let reference = vec![CAT_HOM_REF; 100];
        let mut current = vec![CAT_HOM_ALT; 100]; // matches invert_hom(reference) everywhere
        current[10] = CAT_HOM_REF; // must become a difflist entry; the naive fix stores 0 (wrong)
        current[20] = CAT_HET; // invert_hom is identity on HET, so both models agree here
        let mut buffer = Vec::new();
        let vrtype = encode_record(&current, Some(&reference), &mut buffer).unwrap();
        assert_eq!(vrtype, 3);
        let (ids, raw_values) = decode_difflist_for_test(&buffer, 100).unwrap();
        assert_eq!(ids, vec![10, 20]);
        assert_eq!(
            raw_values, vec![CAT_HOM_ALT, CAT_HET],
            "the wire value for a hom-REF entry must be invert_hom(hom-REF) = hom-ALT, not hom-REF itself",
        );
        let (decoded, _) = decode_main_track_for_test(vrtype, &buffer, 100, Some(&reference)).unwrap();
        assert_eq!(decoded, current, "decoding must undo the inversion and recover the true categories");
    }

    #[test]
    fn length_width_bound() {
        assert_eq!(length_width(1).unwrap(), 1);
        assert_eq!(length_width(80_000).unwrap(), 3);
    }

    #[test]
    fn pgen_prefix_strips_only_a_pgen_extension() {
        assert_eq!(pgen_prefix(Path::new("run.chr21.pgen")), PathBuf::from("run.chr21"));
        // A prefix with no extension must pass through untouched; with_extension("") would
        // truncate "run.chr21" to "run", losing the contig.
        assert_eq!(pgen_prefix(Path::new("run.chr21")), PathBuf::from("run.chr21"));
    }

    #[test]
    fn writes_all_three_files_with_expected_shape() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("out");
        let names = vec!["S0".to_string(), "S1".to_string()];
        let sites = vec![
            Ok((site_meta(100, b"A", &[b"G".to_vec()]), vec![call(0, 0), call(0, 1)])),
            Ok((site_meta(200, b"C", &[b"T".to_vec(), b"G".to_vec()]), vec![call(1, 2), call(0, 0)])),
        ];
        let written = write_pgen(
            PgenWriteOptions {
                prefix: &prefix, contig: "chr21", sample_names: &names, contig_length: None,
                variant_offset: 0, row_group_boundaries: &[0], max_variants: 2, qc: None,
            },
            sites,
        ).unwrap();
        assert_eq!(written, 2, "one row per SITE, never per ALT");

        let pvar = std::fs::read_to_string(prefix.with_file_name("out.pvar")).unwrap();
        let rows: Vec<&str> = pvar.lines().filter(|line| !line.starts_with('#')).collect();
        assert_eq!(rows.len(), 2, "multiallelic site must stay ONE row");
        assert!(rows[1].contains("\tC\tT,G"), "ALTs are comma-joined in store order: {}", rows[1]);
        // SiteMeta.start is 0-based and .pvar POS is 1-based, so start=200 emits POS 201. If this
        // assertion ever fails, fix the TEST only after confirming the implementation still does
        // `site.start + 1` -- "correcting" the implementation to match a 200 here would silently
        // ship 0-based coordinates in every .pvar.
        assert!(rows[1].starts_with("chr21\t201\tchr21:201:C:T,G\t"), "literal contig and ID: {}", rows[1]);
        assert!(!pvar.starts_with("##"), "no ##contig without --fai");

        let psam = std::fs::read_to_string(prefix.with_file_name("out.psam")).unwrap();
        assert_eq!(psam, "#FID\tIID\tSEX\n0\tS0\tNA\n0\tS1\tNA\n");

        let pgen = std::fs::read(prefix.with_file_name("out.pgen")).unwrap();
        assert_eq!(&pgen[..3], &[0x6c, 0x1b, 0x10]);
        assert_eq!(u32::from_le_bytes(pgen[3..7].try_into().unwrap()), 2);
        assert_eq!(u32::from_le_bytes(pgen[7..11].try_into().unwrap()), 2);
        assert_eq!(pgen[11] >> 6, 1, "no provisional REFs");
        assert_eq!((pgen[11] >> 4) & 0b11, 0, "no allele-count array");
    }

    #[test]
    fn contig_header_line_emitted_only_with_length() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("out");
        let names = vec!["S0".to_string()];
        let sites = vec![Ok((site_meta(10, b"A", &[b"G".to_vec()]), vec![call(0, 1)]))];
        write_pgen(
            PgenWriteOptions {
                prefix: &prefix, contig: "chr21", sample_names: &names, contig_length: Some(46709983),
                variant_offset: 0, row_group_boundaries: &[0], max_variants: 1, qc: None,
            },
            sites,
        ).unwrap();
        let pvar = std::fs::read_to_string(prefix.with_file_name("out.pvar")).unwrap();
        assert!(pvar.starts_with("##contig=<ID=chr21,length=46709983>\n"));
    }

    // The reserved header is sized from max_variants; writing fewer must still produce a file
    // whose declared M is the ACTUAL count and whose block offset points past the gap.
    #[test]
    fn overestimated_max_variants_still_declares_the_actual_count() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("out");
        let names = vec!["S0".to_string()];
        let sites = vec![Ok((site_meta(10, b"A", &[b"G".to_vec()]), vec![call(0, 1)]))];
        write_pgen(
            PgenWriteOptions {
                prefix: &prefix, contig: "chr21", sample_names: &names, contig_length: None,
                variant_offset: 0, row_group_boundaries: &[0], max_variants: 500, qc: None,
            },
            sites,
        ).unwrap();
        let pgen = std::fs::read(prefix.with_file_name("out.pgen")).unwrap();
        assert_eq!(u32::from_le_bytes(pgen[3..7].try_into().unwrap()), 1);
        let first_record = u64::from_le_bytes(pgen[12..20].try_into().unwrap()) as usize;
        assert!(first_record <= pgen.len(), "block offset must point inside the file");
    }

    // THE most important test in this task. The per-block interleaved header layout is invisible
    // below 65,537 variants, and every other test here uses a handful -- so this is the only test
    // that exercises a second block, a truncated final block, and a shard-shaped non-aligned
    // variant_offset. Two samples keeps it well under a second.
    #[test]
    fn multi_block_header_survives_a_nonaligned_variant_offset() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("out");
        let names = vec!["S0".to_string(), "S1".to_string()];
        let count = VARIANTS_PER_BLOCK + 100;
        let sites: Vec<_> = (0..count)
            .map(|index| {
                Ok((site_meta(index as u64 * 10, b"A", &[b"G".to_vec()]), vec![call(0, 0), call(0, 1)]))
            })
            .collect();
        let written = write_pgen(
            PgenWriteOptions {
                prefix: &prefix, contig: "chr21", sample_names: &names, contig_length: None,
                // Deliberately NOT a multiple of 65536 -- this is the shape of every production
                // shard after the first, and it is what breaks if block offsets are keyed on the
                // global variant index instead of the local one.
                variant_offset: 100, row_group_boundaries: &[0], max_variants: count, qc: None,
            },
            sites,
        ).unwrap();
        assert_eq!(written, count);

        let path = prefix.with_file_name("out.pgen");
        let pgen = std::fs::read(&path).unwrap();
        assert_eq!(u32::from_le_bytes(pgen[3..7].try_into().unwrap()) as usize, count);
        assert_eq!(block_count(count), 2, "this test is pointless with only one block");
        let width = length_width(2).unwrap();
        let second_offset = u64::from_le_bytes(pgen[20..28].try_into().unwrap()) as usize;
        assert!(
            second_offset > header_size(count, width) && second_offset < pgen.len(),
            "block 1 offset {second_offset} must point at a real record",
        );
        // Round-trip proves the vrtype and length arrays landed where a reader expects them.
        let genotypes = decode_pgen_genotypes_for_test(&path, 2).unwrap();
        assert_eq!(genotypes.len(), count);
        assert_eq!(genotypes[0], vec![(Some(0), Some(0)), (Some(0), Some(1))]);
        assert_eq!(genotypes[count - 1], vec![(Some(0), Some(0)), (Some(0), Some(1))]);
    }

    #[test]
    fn concat_keeps_the_qc_line_exactly_once() {
        let dir = tempfile::tempdir().unwrap();
        let names = vec!["S0".to_string(), "S1".to_string()];
        let thresholds = Some(crate::QcThresholds { min_dp: 11, min_gq: 20 });
        let shard_prefixes: Vec<PathBuf> = (0..2).map(|index| dir.path().join(format!("shard{index}"))).collect();
        for (index, prefix) in shard_prefixes.iter().enumerate() {
            write_pgen(
                PgenWriteOptions {
                    prefix, contig: "chr21", sample_names: &names, contig_length: Some(1000),
                    variant_offset: index, row_group_boundaries: &[0], max_variants: 1, qc: thresholds,
                },
                vec![Ok((site_meta(100 + index as u64, b"A", &[b"G".to_vec()]), vec![call(0, 0), call(0, 1)]))],
            ).unwrap();
        }
        let joined = dir.path().join("joined");
        concat_pgen_shards(&shard_prefixes, &joined).unwrap();

        let pvar = std::fs::read_to_string(joined.with_file_name("joined.pvar")).unwrap();
        let qc_lines = pvar.lines().filter(|line| line.starts_with("##varoco_exportQC=")).count();
        assert_eq!(qc_lines, 1, "{pvar}");
        assert_eq!(pvar.lines().filter(|line| !line.starts_with('#')).count(), 2);
    }

    #[test]
    fn rejects_sample_count_mismatch() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("out");
        let names = vec!["S0".to_string(), "S1".to_string()];
        let sites = vec![Ok((site_meta(10, b"A", &[b"G".to_vec()]), vec![call(0, 1)]))];
        let result = write_pgen(
            PgenWriteOptions {
                prefix: &prefix, contig: "chr21", sample_names: &names, contig_length: None,
                variant_offset: 0, row_group_boundaries: &[0], max_variants: 1, qc: None,
            },
            sites,
        );
        assert!(result.is_err());
    }

    fn site_meta(start: u64, ref_allele: &[u8], alts: &[Vec<u8>]) -> SiteMeta {
        SiteMeta {
            start, end: start + ref_allele.len() as u64,
            ref_allele: ref_allele.to_vec(), alt_alleles: alts.to_vec(),
            ac: vec![0; alts.len()], af: vec![0.0; alts.len()], an: 0,
            monoallelic: false, qual: None,
        }
    }

    fn call(first: u8, second: u8) -> Call {
        Call {
            gt: (Some(first), Some(second)), dp: None, gq: None, rnc: ('.', '.'),
        }
    }

    // A zero-row row group is legal parquet and produces two equal boundaries. Rejecting that
    // made --format pgen fail on a store --format plink and --format vcf both accept.
    #[test]
    fn repeated_row_group_boundary_is_accepted() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("out");
        let names = vec!["S0".to_string()];
        let sites: Vec<_> = (0..4)
            .map(|index| Ok((site_meta(index as u64 * 10, b"A", &[b"G".to_vec()]), vec![call(0, 1)])))
            .collect();
        let written = write_pgen(
            PgenWriteOptions {
                prefix: &prefix, contig: "chr21", sample_names: &names, contig_length: None,
                variant_offset: 0, row_group_boundaries: &[0, 2, 2], max_variants: 4, qc: None,
            },
            sites,
        ).unwrap();
        assert_eq!(written, 4);
    }

    #[test]
    fn descending_row_group_boundaries_are_rejected() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("out");
        let names = vec!["S0".to_string()];
        let sites: Vec<_> = (0..4)
            .map(|index| Ok((site_meta(index as u64 * 10, b"A", &[b"G".to_vec()]), vec![call(0, 1)])))
            .collect();
        let result = write_pgen(
            PgenWriteOptions {
                prefix: &prefix, contig: "chr21", sample_names: &names, contig_length: None,
                variant_offset: 0, row_group_boundaries: &[0, 3, 1], max_variants: 4, qc: None,
            },
            sites,
        );
        assert!(result.is_err(), "unsorted boundaries must still be rejected");
    }
}
