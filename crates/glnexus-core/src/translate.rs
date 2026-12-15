//! Pure per-(site,sample) genotype translation — the single ordered flow that
//! mirrors C++ prepare_dataset_records + translate_genotypes + fill_allele.
//! Stage 1 defines the interface; Stage 2 adds `finalize_call`; Stage 3 adds
//! `translate_genotypes`.

/// Per-allele depths for one source record: reference + one entry per ALT
/// (in the record's own allele order). `None` = absent in the source.
#[derive(Debug, Clone, PartialEq)]
pub struct AlleleDepths {
    pub reference: Option<u32>,
    pub alt: Vec<Option<u32>>,
}

/// One source gVCF record overlapping the site for one sample — everything the
/// translation needs, nothing it doesn't. Built by the loader (Stage 3).
#[derive(Debug, Clone, PartialEq)]
pub struct RecordView {
    /// record-allele-idx -> unified-site-idx, or -1 for lost/unmapped. Index 0 = REF (=0).
    pub allele_map: Vec<i32>,
    /// Per record allele: true iff the allele has a LOST observation (mirrors the
    /// loader's `lost_allele_info` membership). Distinct from `allele_map[a] < 0`,
    /// which is ALSO true for alleles with no observation at all. Index 0 (REF) is
    /// always false. Drives the RNC 'L'/'-' marking; a no-obs allele stays '.'.
    pub lost: Vec<bool>,
    /// Per record allele: true if it is a spanning deletion (for `-` vs `L`).
    pub is_deletion: Vec<bool>,
    /// Full multiallelic PL over the record's genotypes (diploid gt-index order).
    pub pl_full: Vec<i32>,
    /// The record's representative biallelic PL `[hom_ref, het, hom_alt]` (the
    /// first obs's `pl`), DISTINCT from `pl_full`. Becomes the half-call/single
    /// `SampleGenotype.pl` that `finalize_call` reads for biallelic revise.
    pub pl: Option<Vec<i32>>,
    pub ad: AlleleDepths,
    /// Source record range [start, end), for the unphased-intersection test.
    pub range: (u64, u64),
    /// The record's first observation's ALT depth (`record_obs[0].alt_ad`); used by
    /// the half-call candidate to match the loader exactly. The loader always reads
    /// obs[0]'s alt depth for the candidate regardless of WHICH allele is usable, so
    /// this can differ from `ad.alt[usable-1]` on a multi-obs record.
    pub primary_alt_ad: Option<u32>,
    pub dp: Option<u32>,
    pub gq: Option<u32>,
    /// The source record's QUAL: C++ ranks usable half-calls by it (genotyper.cc:519-538).
    pub qual: Option<f32>,
    /// The record's own called genotype (record-allele indices; 0xFF = missing).
    pub gt: (u8, u8),
    /// True if any obs in the record calls the '*' (spanning-deletion) allele.
    /// Backs the STAR heuristic in the >=2-record half-call decision.
    pub calls_star: bool,
    /// Lifted SB 4-tuple from this record's input FORMAT (`Number=4`, positional, no remap).
    /// `None` when the source record carried no SB. Combined + censored in Task 3.
    pub sb: Option<[i32; 4]>,
}

/// Read-only access to the per-sample reference-band coverage track (ref bands and 0/0
/// variant records). The genotyper implements this over its coverage store; `core` stays
/// data-source agnostic.
pub trait CoverageQuery {
    /// Minimum DP and minimum GQ over the bands overlapping [start, end). The DP is C++'s
    /// `rd`; `None` == C++ `rd < 0` (no overlapping band -> the depth gate passes).
    fn min_ref_dp_gq(&self, sample_idx: u32, start: u64, end: u64) -> Option<(u32, u32)>;

    /// True if the reference-band coverage track has any band overlapping
    /// [start, end) for this sample. Backs the PartialData gap-fill test;
    /// == the genotyper's `query_range(...).is_some()`.
    fn covers_range(&self, sample_idx: u32, start: u64, end: u64) -> bool;
}

/// Config inputs the translation needs (subset of the genotyper config).
#[derive(Debug, Clone)]
pub struct TranslateConfig {
    pub required_dp: u32,
    pub revise_genotypes: bool,
    pub min_assumed_allele_frequency: f64,
    /// PHASE 1: carried for parity but NOT consulted. The live loader half-call
    /// path (`parquet_loader.rs:818-845`) always builds a top-2 het regardless of
    /// this flag (a known latent bug — MEMORY.md). Branching on it would CHANGE
    /// behavior and break the == 10,647 gate; a later phase fixes the >2-usable
    /// case to a single `./X`.
    pub top_two_half_calls: bool,

    /// `--liftover-fields`: emit the per-slot-optional AD sidecar. Gates ALL AD
    /// computation (Task 3): off (the default), `SampleCall.ad` is always `None`
    /// and neither `to_opt_ad` nor `censor_ad` is ever called -- no per-cell `Vec`
    /// allocation. On, AD is computed and C++-censored exactly as Task 2 built it.
    pub liftover: bool,
}

/// The result for one (site,sample): the final call, ready for columnar packing.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleCall {
    /// Unified-allele indices; `None` = missing haplotype.
    pub gt: (Option<usize>, Option<usize>),
    pub rnc: [char; 2],
    pub dp: Option<u32>,
    pub gq: Option<u32>,
    /// Per-slot-optional, unified-allele-indexed AD, C++-censored via `censor_ad`.
    /// A `None` slot is the BCF missing `.` sentinel, distinct from `Some(0)`.
    /// The vector itself is `None` when there is no AD data at all, or when the
    /// censor rule withholds it entirely (PartialData/MissingData, or a
    /// non-half-call Unphased/Overlapping bail).
    pub ad: Option<Vec<Option<u32>>>,
    /// Per-slot-optional, unified-allele-indexed PL (`Number=G`), C++-censored via
    /// `gated_pl`. Unlike AD, PL is NEVER REF-only-censored -- any censor reason
    /// (including `half_call`) withholds the WHOLE vector, so a `Some` value here
    /// only ever appears on a genuine, uncensored main-path call. Not yet emitted
    /// (Task 2 wires this into the sidecar); populated additively here.
    pub pl: Option<Vec<Option<i32>>>,
    /// Per-slot-optional strand-bias 4-tuple (`Number=4`, positional, unremapped), C++-censored
    /// via `gated_sb`. Mirrors `pl`'s censoring exactly: any censor reason (including
    /// `half_call`) withholds the WHOLE vector, so a `Some` value here only ever appears on a
    /// genuine, uncensored main-path call.
    pub sb: Option<Vec<Option<i32>>>,
    pub provenance: u8,
    pub half_call: bool,
}

use crate::provenance;
use crate::types::gt;

/// Unpack a final packed `u16` genotype into the `SampleCall.gt` form:
/// `0xFF` slot -> `None`, otherwise `Some(allele as usize)`.
#[inline]
fn unpack_to_call_gt(packed_gt: u16) -> (Option<usize>, Option<usize>) {
    let (a1, a2) = gt::unpack(packed_gt);
    let to_opt = |a: u8| if a == 0xFF { None } else { Some(a as usize) };
    (to_opt(a1), to_opt(a2))
}

/// Derive the per-haplotype RNC from a final packed genotype: a called haplotype
/// slot gets N_A ('.'), a missing slot (0xFF) gets `missing_reason`. The genotype
/// must already be normalized so the slot order matches the emitted GT.
///
/// Re-expressed from the genotyper's `rnc_from_gt` to return `[char; 2]` (the
/// `SampleCall.rnc` form) rather than a packed `u16`, because the packing lives in
/// `glnexus-storage` and `core` must not depend on storage.
#[inline]
fn rnc_from_gt(packed_gt: u16, missing_reason: char) -> [char; 2] {
    let (a1, a2) = gt::unpack(packed_gt);
    let r0 = if a1 == 0xFF { missing_reason } else { '.' };
    let r1 = if a2 == 0xFF { missing_reason } else { '.' };
    [r0, r1]
}

/// Render a `SampleCall.gt` slot as its allele string or `.` (missing).
#[inline]
fn call_slot_string(slot: Option<usize>) -> String {
    match slot {
        Some(a) => a.to_string(),
        None => String::from("."),
    }
}

/// Build the `Inputs` trace stage from the per-(site,sample) record views: one entry
/// per record across `ref_ad`/`dp`/`pl`, the alt depths flattened, and the per-record
/// allele_map rendered as `obs_alts` (record-allele -> unified index). Diagnostic only;
/// never consulted by the decision logic. `-1` marks an absent depth.
fn record_inputs_stage(records: &[RecordView]) -> crate::trace::TraceStage {
    let obs_alts: Vec<String> = records
        .iter()
        .map(|r| {
            r.allele_map
                .iter()
                .map(|m| m.to_string())
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect();
    let ref_ad: Vec<i32> = records
        .iter()
        .map(|r| r.ad.reference.map(|d| d as i32).unwrap_or(-1))
        .collect();
    let alt_ad: Vec<i32> = records
        .iter()
        .flat_map(|r| r.ad.alt.iter().map(|d| d.map(|v| v as i32).unwrap_or(-1)))
        .collect();
    let dp: Vec<i32> = records
        .iter()
        .map(|r| r.dp.map(|d| d as i32).unwrap_or(-1))
        .collect();
    let pl: Vec<Vec<i32>> = records
        .iter()
        .map(|r| r.pl.clone().unwrap_or_default())
        .collect();
    crate::trace::TraceStage::Inputs {
        n_records: records.len(),
        obs_alts,
        ref_ad,
        alt_ad,
        dp,
        pl,
    }
}

/// Tail helper that records the `Final` trace stage for a `SampleCall` and returns
/// the call unchanged. Routing every `SampleCall` return through this keeps the
/// `Final` recording identical across all return sites; `None` is a no-op (the
/// off-trace path is byte-identical).
#[inline]
fn finish(call: SampleCall, trace: Option<&mut crate::trace::GenotypeTrace>) -> SampleCall {
    if let Some(t) = trace {
        let gt = format!(
            "{}/{}",
            call_slot_string(call.gt.0),
            call_slot_string(call.gt.1)
        );
        let rnc: String = call.rnc.iter().collect();
        t.push(crate::trace::TraceStage::Final {
            gt,
            rnc,
            provenance: call.provenance,
        });
    }
    call
}

/// Term-1 of the C++ `fill_allele` gate: whether allele `al` has `AD[al] >=
/// required_dp`. Per C++ `genotyper_utils.h:1027-1037`, an absent AD entry means
/// depth 0 (gate fails) — there is NO fall-back to total DP. A missing slot
/// (0xFF) never has depth; `required_dp == 0` disables the gate.
#[inline]
fn has_allele_depth(allele: u8, ad: Option<&Vec<u32>>, required_dp: u32) -> bool {
    if allele == 0xFF {
        return false;
    }
    if required_dp == 0 {
        return true;
    }
    match ad.and_then(|v| v.get(allele as usize).copied()) {
        Some(d) => d >= required_dp,
        None => false,
    }
}

/// Combine two `min_ref_depth` contributions like C++ (`-1`-init then `min`): the min
/// where both are present, the lone present value, or `None` if neither constrains.
/// C++ folds ref-band depth (prepare_dataset_records) and `records_00` AD[0]
/// (translate_genotypes, genotyper.cc:395-397) into one `min_ref_depth`; this is that fold.
fn min_opt(a: Option<u32>, b: Option<u32>) -> Option<u32> {
    match (a, b) {
        (Some(x), Some(y)) => Some(x.min(y)),
        (Some(x), None) => Some(x),
        (None, Some(y)) => Some(y),
        (None, None) => None,
    }
}

/// Convert a unified per-allele AD vector (`sample_gt.ad`; each present entry a
/// depth, the vector itself absent when no AD data exists at all) into the
/// per-slot-optional `SampleCall.ad` shape. Every present depth wraps in
/// `Some`; a bare `None` slot (the BCF missing `.` sentinel) is introduced only
/// by `censor_ad` below, never here.
#[inline]
fn to_opt_ad(ad: Option<&Vec<u32>>) -> Option<Vec<Option<u32>>> {
    ad.map(|v| v.iter().map(|&d| Some(d)).collect())
}

/// C++ AD-censor rule (Global Constraints), applied uniformly at every
/// `SampleCall` construction site: zero out per-slot AD visibility to match
/// what the RNC already says was withheld from the caller.
///
/// - `PartialData`/`MissingData` (`['P','P']`/`['M','M']`) censor the WHOLE
///   vector -- `None` -- regardless of `half_call`.
/// - `Unphased`/`Overlapping` on EITHER slot (`'U'`/`'O'`): full censor unless
///   this is a genuine half-call, in which case only the REF slot (index 0) is
///   censored (the C++ half-call AD carries only the called ALT's own depth).
/// - Any OTHER genuine half-call (the monoallelic `'1'`/`'I'`/`'D'` RNC
///   alphabet, no `'U'`/`'O'`) is REF-only-censored too.
/// - Everything else (`'L'`/`'-'`/`'I'`/`'D'` alone, not a half-call, the
///   normal main-path call) is left uncensored.
///
/// `pub`: also the choke point the columnar genotyper's ref-fill loop
/// (`glnexus-genotyper::columnar_genotyper`) calls directly for its
/// no-observation samples (InputNonCalled/insufficient-depth/no-coverage),
/// which build their full-R zero-filled pre-censor AD outside `translate_genotypes`
/// but must apply the identical C++-mirrored censor rule.
pub fn censor_ad(
    ad: Option<Vec<Option<u32>>>,
    rnc: [char; 2],
    half_call: bool,
) -> Option<Vec<Option<u32>>> {
    let mut ad = ad?;
    if rnc == ['P', 'P'] || rnc == ['M', 'M'] {
        return None;
    }
    let has_u_or_o = rnc[0] == 'U' || rnc[1] == 'U' || rnc[0] == 'O' || rnc[1] == 'O';
    if has_u_or_o && !half_call {
        return None;
    }
    if half_call && let Some(slot0) = ad.get_mut(0) {
        *slot0 = None;
    }
    Some(ad)
}

/// Task 3 gate: the single choke point every `finalize_call` construction site
/// calls instead of `censor_ad(to_opt_ad(..), ..)` directly. When `cfg.liftover`
/// is off, returns `None` WITHOUT calling `to_opt_ad`/`censor_ad` at all -- no
/// per-slot `Vec` is ever allocated on the default (off) path. When on, computes
/// AD exactly as before (Task 2): unify to per-slot-optional, then C++-censor,
/// then (F1) min-fold `ref_band_min` into the REF slot.
///
/// F1: C++ combines AD over `all_records` (variant records + overlapping ref bands)
/// with `combi:min` (genotyper_utils.h `AD combine_format_data`), folding a ref
/// band's `MIN_DP` into slot 0. `assemble_unified_ad` only sees the variant-record
/// bundle and MAX-combines, so the assembled REF depth can sit ABOVE what an
/// overlapping ref band actually saw. `ref_band_min` (every call site passes `rd`,
/// `finalize_call`'s combined `min_ref_depth`) closes that gap on the AD OUTPUT
/// ONLY, applied AFTER censoring so it can only lower an already-surviving slot 0
/// -- never resurrect a slot the censor rule zeroed to `None`, and never touch
/// ALT slots. `None` (no overlapping ref band) leaves slot 0 unchanged.
#[inline]
fn gated_ad(
    cfg: &TranslateConfig,
    ad: Option<&Vec<u32>>,
    rnc: [char; 2],
    half_call: bool,
    ref_band_min: Option<u32>,
) -> Option<Vec<Option<u32>>> {
    if !cfg.liftover {
        return None;
    }
    let mut ad = censor_ad(to_opt_ad(ad), rnc, half_call)?;
    if let Some(min_depth) = ref_band_min
        && let Some(slot0) = ad.get_mut(0)
        && let Some(depth) = *slot0
    {
        *slot0 = Some(depth.min(min_depth));
    }
    Some(ad)
}

/// Port of `get_out_ind_of_value`'s GENOTYPE case (`genotyper_utils.h:109-128`): push one
/// record's own-space PL onto the unified-genotype accumulator `acc` (indexed by
/// `diploid::gt_index`). Dual source: the record's full multiallelic `pl_full` when it has
/// more than 2 alleles and pl_full is populated, else the biallelic 3-value `pl` -- the exact
/// gate `revise_record_working` already uses (`:1083` at time of writing) to decide which PL
/// a record exposes, so a biallelic record's `pl_full` (left empty by the loader) is never
/// mistaken for "no PL". A genotype touching a lost/unmapped record allele (`allele_map[a] <
/// 0`) is dropped entirely -- it carries no meaningful unified-slot identity.
fn push_record_pl(rec: &RecordView, _unified_n_alleles: usize, acc: &mut [Vec<i32>]) {
    let pl_source: &[i32] = if rec.allele_map.len() > 2 && !rec.pl_full.is_empty() {
        &rec.pl_full
    } else {
        match &rec.pl {
            Some(p) => p,
            None => return,
        }
    };
    let n_record_alleles = rec.allele_map.len();
    for (g, &val) in pl_source.iter().enumerate() {
        let (a, b) = crate::types::diploid::gt_alleles(g);
        if a >= n_record_alleles || b >= n_record_alleles {
            continue;
        }
        let (ma, mb) = (rec.allele_map[a], rec.allele_map[b]);
        if ma < 0 || mb < 0 {
            continue;
        }
        let slot = crate::types::diploid::gt_index(ma as usize, mb as usize);
        if slot < acc.len() {
            acc[slot].push(val);
        }
    }
}

/// Port of `PLFieldHelper::combine_format_data` (`genotyper_utils.h:480-516`) -- the
/// WHOLE-SAMPLE gate (unlike AD's per-slot `max`-combine): over every unified slot, `zeroes`
/// counts slots with exactly one pushed value `==0`, `nonzeroes` counts slots with exactly one
/// pushed nonzero value, and `multi` is set if ANY slot got 2+ pushes (an ambiguous combine). If
/// `multi`, or there is no zero anchor at all (`zeroes==0`), or the only information is the
/// zero anchor itself (`zeroes==1 && nonzeroes==0`), the WHOLE array is missing. Otherwise each
/// slot survives as its single push, or is individually missing if it got zero pushes.
fn resolve_pl_combine(acc: Vec<Vec<i32>>) -> Option<Vec<Option<i32>>> {
    let (mut zeroes, mut nonzeroes, mut multi) = (0usize, 0usize, false);
    for v in &acc {
        match v.len() {
            1 => {
                if v[0] == 0 {
                    zeroes += 1
                } else {
                    nonzeroes += 1
                }
            }
            n if n > 1 => multi = true,
            _ => {}
        }
    }
    if multi || zeroes == 0 || (zeroes == 1 && nonzeroes == 0) {
        return None;
    }
    Some(acc.into_iter().map(|v| if v.len() == 1 { Some(v[0]) } else { None }).collect())
}

/// Compute the pre-censor unified-G PL for a sample from its contributing records (called in
/// `translate_genotypes`, where `records` are in scope; mirrors how `assemble_unified_ad`
/// produces `sample_gt.ad` there). Liftover-gated so the off path does zero PL work -- no
/// accumulator `Vec` is allocated when the flag is off.
///
/// `ref_band_slot0`: the 0/0 arm passes `true` when a reference band overlaps the site. C++'s
/// `all_records` (which a hom-ref sample's PL falls back to, since `variant_records_used` is
/// empty -- `genotyper.cc:427-431`) includes that ref band, whose max-likelihood genotype is
/// hom-ref, so it pushes `PL[0]=0` onto unified slot 0. Rust carries ref bands as coverage (not
/// `RecordView`s), so inject that single slot-0 contributor here; with the variant record's own
/// slot-0 push it makes slot 0 hold >=2 contributors -> `multi` -> whole-PL censor
/// (`genotyper_utils.h:489-513`). The value is always 0 (the hom-ref anchor); only the
/// contributor COUNT drives `multi`, so one synthetic push suffices. Every non-0/0-arm caller
/// passes `false` (they use the `variant_records_used` subset, which excludes ref bands).
fn combine_pl(
    cfg: &TranslateConfig,
    records: &[&RecordView],
    unified_n_alleles: usize,
    ref_band_slot0: bool,
) -> Option<Vec<Option<i32>>> {
    if !cfg.liftover {
        return None;
    }
    let mut acc = vec![Vec::new(); crate::types::diploid::num_genotypes(unified_n_alleles)];
    for r in records {
        push_record_pl(r, unified_n_alleles, &mut acc);
    }
    if ref_band_slot0 && let Some(slot0) = acc.get_mut(0) {
        slot0.push(0);
    }
    resolve_pl_combine(acc)
}

/// Censor-only PL gate in `finalize_call` (mirrors `gated_ad`'s role, but PL is never
/// DP/GQ/FT-whitelisted like AD -- it is ALWAYS fully censored, never REF-only, on any of
/// `{['P','P'], ['M','M'], a 'U'/'O' on either slot, half_call}`; C++ `genotyper.cc:790-821`).
/// Consumes the precomputed `sample_gt.pl_combined`; never recomputes it.
fn gated_pl(
    cfg: &TranslateConfig,
    pl_combined: Option<&Vec<Option<i32>>>,
    rnc: [char; 2],
    half_call: bool,
) -> Option<Vec<Option<i32>>> {
    if !cfg.liftover {
        return None;
    }
    if rnc == ['P', 'P'] || rnc == ['M', 'M'] {
        return None;
    }
    if rnc.contains(&'U') || rnc.contains(&'O') {
        return None;
    }
    if half_call {
        return None;
    }
    pl_combined.cloned()
}

/// Combine SB across a sample's contributing records, mirroring C++'s BASIC-field
/// `missing_element_wrapper` (`genotyper_utils.h:162-164`): SB is all-or-nothing per record,
/// so exactly ONE contributing record -> passthrough its 4 ints; zero or ≥2 -> missing (an
/// ambiguous merge). Liftover-gated so the off path allocates nothing. Unlike `combine_pl`,
/// SB is positional and needs no genotype-count sizing, so there is no `unified_n_alleles` arg.
fn combine_sb(cfg: &TranslateConfig, records: &[&RecordView]) -> Option<Vec<i32>> {
    if !cfg.liftover {
        return None;
    }
    let mut found: Option<[i32; 4]> = None;
    for r in records {
        if let Some(sb) = r.sb {
            if found.is_some() {
                return None; // ≥2 contributing records -> missing
            }
            found = Some(sb);
        }
    }
    found.map(|sb| sb.to_vec())
}

/// Censor-only SB gate in `finalize_call` (mirrors `gated_pl` exactly — SB is on no DP/GQ/FT
/// whitelist, so it is ALWAYS fully censored on any of `{['P','P'], ['M','M'], a 'U'/'O' on
/// either slot, half_call}`; C++ `genotyper.cc:794-821`). Widens the surviving 4 ints to the
/// sidecar's per-slot-optional shape. Consumes `sample_gt.sb_combined`; never recomputes it.
fn gated_sb(
    cfg: &TranslateConfig,
    sb_combined: Option<&Vec<i32>>,
    rnc: [char; 2],
    half_call: bool,
) -> Option<Vec<Option<i32>>> {
    if !cfg.liftover {
        return None;
    }
    if rnc == ['P', 'P'] || rnc == ['M', 'M'] {
        return None;
    }
    if rnc.contains(&'U') || rnc.contains(&'O') {
        return None;
    }
    if half_call {
        return None;
    }
    sb_combined.map(|sb| sb.iter().map(|&v| Some(v)).collect())
}

/// `dp`/`gq` for a branch that bails out with a fixed final GT (e.g. the true
/// UnphasedVariants/OverlappingVariants RNC-preserving early returns below), matching
/// what falling through to the `TOTAL_DP_GATE` block further down in `finalize_call`
/// would have produced: replicates that block's exact firing condition
/// (`required_dp > 0 && dp_val < required_dp`) and its exact `dp`/`gq` output
/// (`Some(dp_val)`/`None`) when it fires, else passes the sample's own `dp`/`gq`
/// through unchanged (the path the gate falls through to). Keeps these early-return
/// branches dp/gq-neutral relative to pre-fix behavior without duplicating the gate's
/// trace/return machinery (see call sites).
#[inline]
fn dp_gq_for_total_dp_gate(
    dp: Option<u32>,
    gq: Option<u32>,
    required_dp: u32,
) -> (Option<u32>, Option<u32>) {
    let dp_val = dp.unwrap_or(0);
    if required_dp > 0 && dp_val < required_dp {
        (Some(dp_val), None)
    } else {
        (dp, gq)
    }
}

/// Apply the C++ `fill_allele` depth gate to a branch's candidate genotype before
/// it is emitted, returning the normalized gated genotype and its matching
/// per-haplotype RNC.
///
/// This mirrors the C++ `fill_allele` depth check (`genotyper.cc:539-540`), which
/// is a two-term gate per called allele: term-1 is the per-allele AD check
/// (`AD[allele] >= required_dp`, see `has_allele_depth`), and term-2 is the
/// across-site `rd` (min_ref_depth) term (`rd < 0 || rd >= required_dp`). A
/// `None` `rd` corresponds to C++ `rd < 0` (no overlapping reference band), which
/// passes term-2. The lost-allele revision and half-call branches of
/// `genotype_site_columnar` previously emitted their result without this check;
/// this brings them in line with the main path. Per-slot RNC: a slot that fails
/// either term gets 'D' (InsufficientDepth, which takes precedence in C++
/// `fill_allele`), a slot that was already missing keeps `branch_reason`, and a
/// surviving called slot gets N_A ('.'). The returned RNC stays paired with the
/// normalized slot order.
///
/// Re-expressed from the genotyper's `gate_and_rnc` to return `[char; 2]` instead
/// of a packed `u16` RNC (core must not depend on storage); the packed GT half is
/// unchanged.
fn gate_and_rnc(
    pre_gt: u16,
    ad: Option<&Vec<u32>>,
    rd: Option<u32>,
    required_dp: u32,
    branch_reason: char,
    mut trace: Option<&mut crate::trace::GenotypeTrace>,
) -> (u16, [char; 2]) {
    let (a1, a2) = gt::unpack(pre_gt);
    // Term-2 of C++ fill_allele: (rd < 0 || rd >= required_dp). None == rd < 0.
    let rd_ok = required_dp == 0 || rd.is_none_or(|v| v >= required_dp);
    let mut slot = |al: u8| -> (u8, char) {
        if al == 0xFF {
            return (0xFF, branch_reason);
        }
        let allele_depth = ad.and_then(|v| v.get(al as usize).copied());
        let passed = has_allele_depth(al, ad, required_dp) && rd_ok;
        if let Some(t) = trace.as_deref_mut() {
            t.push(crate::trace::TraceStage::DepthGate {
                allele: al as u32,
                depth: allele_depth.map(|d| d as i32).unwrap_or(-1),
                required: required_dp as i32,
                passed,
            });
        }
        if passed {
            (al, '.')
        } else {
            (0xFF, 'D')
        }
    };
    let (g1, r1) = slot(a1);
    let (g2, r2) = slot(a2);
    let gated = gt::pack(g1, g2);
    let norm = normalize_packed_genotype(gated);
    // normalize_packed_genotype either leaves the slots or swaps them; keep RNC paired.
    let rnc = if norm == gated { [r1, r2] } else { [r2, r1] };
    (norm, rnc)
}

/// Pack genotype alleles into u16
#[inline]
fn pack_genotype(alleles: &[Option<usize>]) -> u16 {
    let a1 = alleles.first()
        .and_then(|a| *a)
        .map(|i| i.min(254) as u8)
        .unwrap_or(255);

    let a2 = alleles.get(1)
        .and_then(|a| *a)
        .map(|i| i.min(254) as u8)
        .unwrap_or(255);

    (a2 as u16) << 8 | (a1 as u16)
}

/// Normalize packed genotype to match C++ GLnexus slot ordering
///
/// Ensures alleles are ordered with missing (0xFF) before real alleles,
/// and smaller allele indices before larger ones. This matches the
/// `None < Some(0) < Some(1)` convention used throughout the codebase.
///
/// PERFORMANCE: Fast path when already sorted (~1 CPU cycle), slow path with swap (~2 cycles)
#[inline]
fn normalize_packed_genotype(gt: u16) -> u16 {
    let a1 = (gt & 0xFF) as u8;        // Lower byte
    let a2 = ((gt >> 8) & 0xFF) as u8; // Upper byte

    // Normalize: 0xFF (missing) sorts before real alleles (None < Some ordering)
    let should_swap = if a2 == 0xFF {
        // a2 is missing, should come first — swap unless a1 is also missing
        a1 != 0xFF
    } else if a1 == 0xFF {
        // a1 is missing and already first — no swap
        false
    } else {
        // Both real: put smaller first
        a1 > a2
    };

    if should_swap {
        (a1 as u16) << 8 | (a2 as u16)
    } else {
        gt
    }
}

/// Finalize one (site,sample) call for a sample that HAS a variant observation.
///
/// This is the pure extraction of the WITH-observation per-sample loop body of the
/// genotyper's `genotype_site_columnar`. Each branch that previously wrote into the
/// `gt[idx]`/`dp[idx]`/`gq[idx]`/`rnc[idx]`/`prov[idx]` arrays and `continue`d now
/// returns a `SampleCall`. The decision flow and every threshold are preserved
/// exactly (the separate ref-fill loop for samples WITHOUT an observation stays in
/// the genotyper). `dp`/`gq` are returned raw (un-clamped) `Option<u32>`; the
/// genotyper applies its `dp.min(65535)`/`gq.min(99)` packing — byte-identical
/// because `dp_gq_packed::pack` re-caps DP to 510 and GQ to 99, so the source
/// branches' `.min(65535)`/`.min(255)` intermediate caps were never observable.
pub fn finalize_call(
    sample_gt: &crate::types::SampleGenotype,
    site: &crate::types::UnifiedSite,
    coverage: &dyn CoverageQuery,
    sample_idx: u32,
    cfg: &TranslateConfig,
    records_00_min_ref: Option<u32>,
    mut trace: Option<&mut crate::trace::GenotypeTrace>,
) -> SampleCall {
    // C++ min_ref_depth (rd): the MIN of two stages -- ref-band depth (coverage track) and
    // the records_00 AD[0] min (genotyper.cc:395-397). `records_00_min_ref` is the second
    // stage, computed by translate_genotypes; None for the bare/standalone callers.
    // None == C++ rd < 0 (gate passes). Computed once and used by every called-allele gate below.
    let rd = min_opt(
        coverage
            .min_ref_dp_gq(sample_idx, site.range.start, site.range.end)
            .map(|(dp, _)| dp),
        records_00_min_ref,
    );

    // PartialData check: If observation doesn't span the site AND coverage doesn't
    // fill the gaps, the sample gets PartialData (./.) per C++ GLnexus logic.
    // See genotyper.cc:302-310 - if records don't span the site, all samples get PartialData.
    //
    // Key insight: The observation provides coverage for its range, so we only need
    // coverage to fill the GAPS (parts of the site NOT covered by the observation).
    if let Some((obs_start, obs_end)) = sample_gt.obs_range {
        let obs_spans_site = obs_start <= site.range.start && obs_end >= site.range.end;
        if !obs_spans_site {
            // Check if coverage fills the gaps left by the observation
            // Gap before observation: [site.start, obs_start)
            // Gap after observation: [obs_end, site.end)
            let gap_before_filled = obs_start <= site.range.start
                || coverage.covers_range(sample_idx, site.range.start, obs_start);

            let gap_after_filled = obs_end >= site.range.end
                || coverage.covers_range(sample_idx, obs_end, site.range.end);

            if !gap_before_filled || !gap_after_filled {
                // Coverage doesn't fill all gaps → PartialData
                let half_call = sample_gt.force_half_call;
                return finish(
                    SampleCall {
                        gt: (None, None),
                        rnc: ['P', 'P'],
                        dp: sample_gt.dp,
                        gq: None, // gq stays None for PartialData
                        ad: gated_ad(cfg, sample_gt.ad_combined.as_ref().or(sample_gt.ad.as_ref()), ['P', 'P'], half_call, rd),
                        pl: gated_pl(cfg, sample_gt.pl_combined.as_ref(), ['P', 'P'], half_call),
                        sb: gated_sb(cfg, sample_gt.sb_combined.as_ref(), ['P', 'P'], half_call),
                        provenance: provenance::PARTIAL_DATA,
                        half_call,
                    },
                    trace.as_deref_mut(),
                );
            }
        }
    }

    // Check for lost allele
    // RNC codes for lost alleles:
    // - 'L' = same-position lost allele (ALT at same pos doesn't match site ALT)
    // - '-' = spanning lost allele (observation is a deletion spanning this site)
    //
    // For same-position lost alleles ('L'): can infer HOM_REF if other allele is REF
    // For spanning lost alleles ('-'): should remain MISSING (can't assert REF under a deletion)
    let same_pos_lost_count = sample_gt.rnc.iter().filter(|&&c| c == 'L').count();
    let spanning_lost_count = sample_gt.rnc.iter().filter(|&&c| c == '-').count();
    let total_lost_count = same_pos_lost_count + spanning_lost_count;

    // Spanning lost alleles (deletions overlapping this site)
    // These are observations at a DIFFERENT position than the unified site.
    //
    // C++ GLnexus applies Bayesian revision to these, BUT with hom-alt protection:
    // - If original GT was 1/1 (spanning_lost_count >= 2), don't allow 0/0
    // - If original GT was 0/1 (spanning_lost_count == 1), allow 0/0
    if spanning_lost_count > 0 {
        // Reached only when revise_record_working KEPT the all-lost 1/1 (high pl_hom_ref); a
        // low-pl_hom_ref all-lost spanning deletion was already rounded to 0/0 pre-split.
        if let Some(t) = trace.as_deref_mut() {
            t.push(crate::trace::TraceStage::LostAllele {
                allele: 0,
                kind: format!("spanning_lost_count={spanning_lost_count}"),
            });
        }
        if spanning_lost_count >= 2 {
            // Original was 1/1 with spanning lost alleles - emit MISSING
            let half_call = sample_gt.force_half_call;
            return finish(
                SampleCall {
                    gt: (None, None),
                    rnc: ['-', '-'],
                    dp: sample_gt.dp,
                    gq: sample_gt.gq,
                    ad: gated_ad(cfg, sample_gt.ad_combined.as_ref().or(sample_gt.ad.as_ref()), ['-', '-'], half_call, rd),
                    pl: gated_pl(cfg, sample_gt.pl_combined.as_ref(), ['-', '-'], half_call),
                    sb: gated_sb(cfg, sample_gt.sb_combined.as_ref(), ['-', '-'], half_call),
                    provenance: provenance::LOST_HOMALT,
                    half_call,
                },
                trace.as_deref_mut(),
            );
        }

        // spanning_lost_count == 1: one allele is spanning lost, other is callable.
        // Revision now runs PRE-SPLIT (translate_genotypes::revise_record_working);
        // finalize is GATE-ONLY. C++ fill_allele (genotyper.cc:531-555) gates the
        // REVISED record GT directly: a slot with sufficient AD is kept, the lost allele
        // (carried as a 0xFF slot in the pre-split-revised working GT) becomes
        // LostDeletion '-', an under-depth allele becomes 'D'. Gate the working GT
        // itself — NOT a rebuilt candidate from a callable-allele search, which
        // misaligns with the slot-reordered revised GT and collapses revised survivors
        // to ./. (the Gate-B regression). Since gate_and_rnc normalizes internally,
        // gating the (normalized) working GT reproduces the old revise+gate exactly.
        let candidate = pack_genotype(&sample_gt.gt);
        let (gated_gt, gated_rnc) = gate_and_rnc(
            candidate,
            sample_gt.ad.as_ref(),
            rd,
            cfg.required_dp,
            '-',
            trace.as_deref_mut(),
        );
        // C++ reaches this via the single-record full-diploid fill (call_mode==2), which
        // leaves half_call unset (false) -- this is a genuine ./X call, not a multi-record
        // half-call merge. `force_half_call` (set only by the 2-usable compound-het arm,
        // which never carries a spanning-lost RNC) is always false here in practice, but
        // OR it in anyway to stay mechanically identical to every other branch.
        let half_call = sample_gt.force_half_call;
        return finish(
            SampleCall {
                gt: unpack_to_call_gt(gated_gt),
                rnc: gated_rnc,
                dp: sample_gt.dp,
                gq: sample_gt.gq,
                ad: gated_ad(cfg, sample_gt.ad_combined.as_ref().or(sample_gt.ad.as_ref()), gated_rnc, half_call, rd),
                pl: gated_pl(cfg, sample_gt.pl_combined.as_ref(), gated_rnc, half_call),
                sb: gated_sb(cfg, sample_gt.sb_combined.as_ref(), gated_rnc, half_call),
                provenance: provenance::LOST_HALFCALL,
                half_call,
            },
            trace.as_deref_mut(),
        );
    }

    if total_lost_count == 2 {
        // Both alleles lost - original GT was hom-alt (1/1)
        // C++ GLnexus has "homozygous-ALT protection" (genotyper.cc:203-206)
        // that prevents 1/1 → 0/0 revision. When MAP would be 0/0, it uses
        // the silver (2nd-best) genotype instead.
        //
        // For lost alleles, the silver genotype (0/1 or 1/1) would still
        // have the lost allele, resulting in ./. output. So we skip
        // revision entirely for this case and emit MISSING directly.
        //
        // Note: The same_pos_lost_count==1 case below (0/1 with one lost)
        // CAN be revised to 0/0 since the original wasn't hom-alt.
        if let Some(t) = trace.as_deref_mut() {
            t.push(crate::trace::TraceStage::LostAllele {
                allele: 0,
                kind: String::from("total_lost_count=2"),
            });
        }
        let half_call = sample_gt.force_half_call;
        return finish(
            SampleCall {
                gt: (None, None),
                rnc: ['L', 'L'],
                dp: sample_gt.dp,
                gq: sample_gt.gq,
                ad: gated_ad(cfg, sample_gt.ad_combined.as_ref().or(sample_gt.ad.as_ref()), ['L', 'L'], half_call, rd),
                pl: gated_pl(cfg, sample_gt.pl_combined.as_ref(), ['L', 'L'], half_call),
                sb: gated_sb(cfg, sample_gt.sb_combined.as_ref(), ['L', 'L'], half_call),
                provenance: provenance::LOST_HOMALT,
                half_call,
            },
            trace.as_deref_mut(),
        );
    }

    if same_pos_lost_count == 1 {
        // same_pos_lost_count == 1: one allele lost at same position, other callable.
        // Revision now runs PRE-SPLIT (translate_genotypes::revise_record_working);
        // finalize is GATE-ONLY. As in the spanning branch above, gate the REVISED
        // working GT directly (C++ fill_allele): its 0xFF (lost) slot becomes
        // LostAllele 'L', an under-depth slot 'D'. Avoids the callable-allele rebuild
        // that misaligned with the slot-reordered revised GT (the Gate-B ./. regression);
        // gate_and_rnc normalizes internally, reproducing the old revise+gate output.
        if let Some(t) = trace.as_deref_mut() {
            t.push(crate::trace::TraceStage::LostAllele {
                allele: 0,
                kind: String::from("same_pos_lost_count=1"),
            });
        }
        let candidate = pack_genotype(&sample_gt.gt);
        let (gated_gt, gated_rnc) = gate_and_rnc(
            candidate,
            sample_gt.ad.as_ref(),
            rd,
            cfg.required_dp,
            'L',
            trace.as_deref_mut(),
        );
        // Same rationale as the spanning-lost branch above: C++'s call_mode==2
        // single-record full-diploid fill leaves half_call=false.
        let half_call = sample_gt.force_half_call;
        return finish(
            SampleCall {
                gt: unpack_to_call_gt(gated_gt),
                rnc: gated_rnc,
                dp: sample_gt.dp,
                gq: sample_gt.gq,
                ad: gated_ad(cfg, sample_gt.ad_combined.as_ref().or(sample_gt.ad.as_ref()), gated_rnc, half_call, rd),
                pl: gated_pl(cfg, sample_gt.pl_combined.as_ref(), gated_rnc, half_call),
                sb: gated_sb(cfg, sample_gt.sb_combined.as_ref(), gated_rnc, half_call),
                provenance: provenance::LOST_HALFCALL,
                half_call,
            },
            trace.as_deref_mut(),
        );
    }

    // Check for overlapping variants (RNC='O') - these trigger half-calls.
    let overlapping_count = sample_gt.rnc.iter().filter(|&&c| c == 'O').count();
    if overlapping_count == 1 {
        let mut candidate = gt::MISSING;
        // One allele has overlapping variants - produce half-call
        let non_overlapping_allele = sample_gt.gt.iter()
            .zip(sample_gt.rnc.iter())
            .find(|&(_, &rnc)| rnc != 'O')
            .and_then(|(allele, _)| *allele);

        if let Some(allele) = non_overlapping_allele {
            // Have a non-overlapping allele - produce half-call (missing + allele)
            candidate = gt::pack(0xFF, allele as u8);
        }
        // else: No non-overlapping allele found, leave as MISSING
        // Depth-gate the half-call's called allele (matches C++ fill_allele).
        let (gated_gt, gated_rnc) = gate_and_rnc(
            candidate,
            sample_gt.ad.as_ref(),
            rd,
            cfg.required_dp,
            'O',
            trace.as_deref_mut(),
        );
        return finish(
            SampleCall {
                gt: unpack_to_call_gt(gated_gt),
                rnc: gated_rnc,
                dp: sample_gt.dp,
                gq: sample_gt.gq,
                // Already a genuine half-call regardless of `force_half_call`.
                ad: gated_ad(cfg, sample_gt.ad_combined.as_ref().or(sample_gt.ad.as_ref()), gated_rnc, true, rd),
                pl: gated_pl(cfg, sample_gt.pl_combined.as_ref(), gated_rnc, true),
                sb: gated_sb(cfg, sample_gt.sb_combined.as_ref(), gated_rnc, true),
                provenance: provenance::OVERLAP_HALFCALL,
                half_call: true,
            },
            trace.as_deref_mut(),
        );
    }

    // Structural no-call bails from translate_genotypes that already carry their true,
    // final per-haplotype RNC and a gt of (None,None) with no callable slot: the
    // disjoint-ranges UnphasedVariants bail (:1273-1283 builds rnc ['U','U']) and the
    // 0-usable-half-calls OverlappingVariants arm (:1447-1455 builds rnc ['O','O'];
    // `overlapping_count` from just above is exactly 2 only for this arm -- the
    // single-'O' half-call case was already returned above). Both must be returned
    // here, BEFORE the generic bottom path's `rnc_from_gt` (which derives RNC purely
    // from the (missing) gt slots and always writes 'D') -- otherwise that generic
    // rewrite silently collapses the true bail reason to ['D','D'].
    //
    // These returns sit BEFORE the `TOTAL_DP_GATE` check below, so on their own they'd
    // change `dp`/`gq` relative to the pre-this-fix code in the sub-threshold-DP window
    // (where falling through to that gate would have produced `Some(dp_val)`/`None`
    // instead of the raw `sample_gt.dp`/`sample_gt.gq`). `dp_gq_for_total_dp_gate`
    // replicates that gate's condition and output so only `rnc`/`half_call` change here.
    if sample_gt.rnc == ['U', 'U'] {
        let (dp, gq) = dp_gq_for_total_dp_gate(sample_gt.dp, sample_gt.gq, cfg.required_dp);
        let half_call = sample_gt.force_half_call;
        return finish(
            SampleCall {
                gt: (None, None),
                rnc: ['U', 'U'],
                dp,
                gq,
                ad: gated_ad(cfg, sample_gt.ad_combined.as_ref().or(sample_gt.ad.as_ref()), ['U', 'U'], half_call, rd),
                pl: gated_pl(cfg, sample_gt.pl_combined.as_ref(), ['U', 'U'], half_call),
                sb: gated_sb(cfg, sample_gt.sb_combined.as_ref(), ['U', 'U'], half_call),
                provenance: provenance::MAIN_CALL,
                half_call,
            },
            trace.as_deref_mut(),
        );
    }
    if overlapping_count == 2 {
        let (dp, gq) = dp_gq_for_total_dp_gate(sample_gt.dp, sample_gt.gq, cfg.required_dp);
        let half_call = sample_gt.force_half_call;
        return finish(
            SampleCall {
                gt: (None, None),
                rnc: ['O', 'O'],
                dp,
                gq,
                ad: gated_ad(cfg, sample_gt.ad_combined.as_ref().or(sample_gt.ad.as_ref()), ['O', 'O'], half_call, rd),
                pl: gated_pl(cfg, sample_gt.pl_combined.as_ref(), ['O', 'O'], half_call),
                sb: gated_sb(cfg, sample_gt.sb_combined.as_ref(), ['O', 'O'], half_call),
                provenance: provenance::MAIN_CALL,
                half_call,
            },
            trace.as_deref_mut(),
        );
    }

    // Check depth requirement before accepting genotype. The compound half-call skips it: its dp
    // is one of its two records', and C++ gates each slot on its own record's depth instead
    // (genotyper.cc:597-612), which the per-allele gate below reproduces.
    let dp_val = sample_gt.dp.unwrap_or(0);
    if cfg.required_dp > 0 && dp_val < cfg.required_dp && !sample_gt.force_half_call {
        // Leave as MISSING but record the DP
        if let Some(t) = trace.as_deref_mut() {
            t.push(crate::trace::TraceStage::DepthGate {
                allele: u32::MAX, // sentinel: total-DP gate, not a per-allele gate
                depth: dp_val as i32,
                required: cfg.required_dp as i32,
                passed: false,
            });
        }
        let half_call = sample_gt.force_half_call;
        // C++ `default_type:zero` (F2): every COVERED sample gets a full-R AD, even
        // one whose only record carries no AD/MIN_DP at all -- Rust otherwise leaves
        // `ad: None` here. Only for a sample that reached this gate WITH a variant
        // observation (`obs_range.is_some()`): the defensive no-observation
        // SampleGenotype (`translate_genotypes` on an empty records slice, standing
        // in for a genuinely no-coverage/M,M sample) must keep `ad: None`. Slot 0 is
        // `rd` (the combined min_ref_depth already computed above) so an overlapping
        // ref band's MIN_DP survives via the AD NOT_FOUND -> MIN_DP fallback, exactly
        // like the band-free case's `0`; every ALT slot is `0`. Built explicitly
        // (not `zero_filled_ad`, which returns `None` when `rd` is `None` and would
        // drop the common band-free `0,0` case). `censor_ad` (via `gated_ad`) still
        // applies on top, so a `force_half_call` sample gets its REF slot censored.
        let zero_filled_dp_gate_ad: Option<Vec<u32>> =
            if cfg.liftover && sample_gt.ad.is_none() && sample_gt.obs_range.is_some() {
                let n_alleles = 1 + site.alt_alleles.len();
                let mut ad = vec![0u32; n_alleles];
                ad[0] = rd.unwrap_or(0);
                Some(ad)
            } else {
                None
            };
        let ad_for_gate = zero_filled_dp_gate_ad.as_ref().or(sample_gt.ad.as_ref());
        // C++ fill_allele defaults each slot to InputNonCalled and only overwrites it when the
        // input GT slot has a real allele (genotyper.cc:558): a slot whose input was missing
        // (./.) stays 'I', a real-allele slot that fails the depth gate is 'D'. sample_gt.rnc
        // carries 'I' for a missing input slot (via rnc_for_gt), so mirror C++ per-slot here
        // instead of a blanket 'D','D'. 'I' and 'D' censor identically in censor_ad/gated_pl/
        // gated_sb, so AD/PL/SB are byte-unchanged; only the emitted RNC reason differs.
        let dp_gate_rnc = [
            if sample_gt.rnc[0] == 'I' { 'I' } else { 'D' },
            if sample_gt.rnc[1] == 'I' { 'I' } else { 'D' },
        ];
        return finish(
            SampleCall {
                gt: (None, None),
                rnc: dp_gate_rnc,
                dp: Some(dp_val),
                gq: None,
                ad: gated_ad(cfg, sample_gt.ad_combined.as_ref().or(ad_for_gate), dp_gate_rnc, half_call, rd),
                pl: gated_pl(cfg, sample_gt.pl_combined.as_ref(), dp_gate_rnc, half_call),
                sb: gated_sb(cfg, sample_gt.sb_combined.as_ref(), dp_gate_rnc, half_call),
                provenance: provenance::TOTAL_DP_GATE,
                half_call,
            },
            trace.as_deref_mut(),
        );
    }

    // Normalize allele slots to match C++ GLnexus behavior (same as TranslationResult)
    // Fast path: check if swap is needed and pack accordingly
    // This matches C++ genotyper.cc:863-867 which swaps if:
    //   - slot 0 is Some and slot 1 is None (move missing to slot 1)
    //   - slot 0 > slot 1 (numeric ordering)
    // Normalize allele slots to match C++ GLnexus behavior
    let needs_swap = sample_gt.gt[0] > sample_gt.gt[1];
    let packed_gt = if needs_swap {
        // Slow path: need to swap - copy (stack, diploid array) and normalize
        let mut gt = sample_gt.gt;
        gt.swap(0, 1);
        pack_genotype(&gt)
    } else {
        // Fast path: already sorted or no alleles to swap
        pack_genotype(&sample_gt.gt)
    };

    // finalize is GATE-ONLY (Phase 2): hom-alt revision now runs PRE-SPLIT in
    // translate_genotypes::revise_record_working (mirroring C++ revise_genotypes, which
    // revises before the records_non00 split + fill_allele). Here we simply carry the
    // normalized GT and the record's own GQ into the per-allele depth gate below.
    let (revised_gt, revised_gq) = (packed_gt, sample_gt.gq.map(|g| g.min(255) as u8));

    // Apply per-allele depth filtering (matches C++ fill_allele macro)
    // For each allele in the genotype, check AD[allele] >= required_dp
    // If an allele fails, no-call that slot
    let (final_gt, final_gq) = if cfg.required_dp > 0 {
        let ad = sample_gt.ad.as_ref();
        let (a1, a2) = gt::unpack(revised_gt);

        // C++ fill_allele: per-allele AD term AND the rd term.
        let rd_ok = rd.is_none_or(|v| v >= cfg.required_dp);
        let a1_ok = has_allele_depth(a1, ad, cfg.required_dp) && rd_ok;
        let a2_ok = has_allele_depth(a2, ad, cfg.required_dp) && rd_ok;

        if let Some(t) = trace.as_deref_mut() {
            for (al, passed) in [(a1, a1_ok), (a2, a2_ok)] {
                if al != 0xFF {
                    t.push(crate::trace::TraceStage::DepthGate {
                        allele: al as u32,
                        depth: ad
                            .and_then(|v| v.get(al as usize).copied())
                            .map(|d| d as i32)
                            .unwrap_or(-1),
                        required: cfg.required_dp as i32,
                        passed,
                    });
                }
            }
        }

        match (a1_ok, a2_ok) {
            (true, true) => (revised_gt, revised_gq),
            (true, false) => (gt::pack(a1, 0xFF), revised_gq),
            (false, true) => (gt::pack(0xFF, a2), revised_gq),
            (false, false) => (gt::MISSING, revised_gq),
        }
    } else {
        (revised_gt, revised_gq)
    };

    // FINAL NORMALIZATION: Ensure allele slots match C++ GLnexus behavior
    // After all revisions and conversions, normalize to (lower_allele, higher_allele)
    // This is a final "cleanup" pass matching C++ genotyper.cc:863-867
    let normalized_final_gt = normalize_packed_genotype(final_gt);

    // Per-allele depth gate done (C++ fill_allele); any missing slot here was dropped
    // by the filter. Monoallelic sites no longer reach finalize_call — they are
    // dispatched to translate_monoallelic (C++ genotype_site:779-785).
    let final_rnc = rnc_from_gt(normalized_final_gt, 'D');
    // This is the only path `force_half_call` (the 2-usable compound-het arm) actually
    // reaches in practice: that arm's rnc is ['.','.'] and it has no lost/overlap markers,
    // so it falls all the way through to this generic path. ORing it in here makes the
    // emitted `half_call` -- and therefore AD/PL censoring -- match C++'s unconditional
    // `half_call = true` for every multi-record-derived call (genotyper.cc:566,579).
    let half_call = sample_gt.force_half_call;
    finish(
        SampleCall {
            gt: unpack_to_call_gt(normalized_final_gt),
            rnc: final_rnc,
            dp: sample_gt.dp,
            gq: final_gq.map(|g| g as u32),
            ad: gated_ad(cfg, sample_gt.ad_combined.as_ref().or(sample_gt.ad.as_ref()), final_rnc, half_call, rd),
            pl: gated_pl(cfg, sample_gt.pl_combined.as_ref(), final_rnc, half_call),
            sb: gated_sb(cfg, sample_gt.sb_combined.as_ref(), final_rnc, half_call),
            provenance: provenance::MAIN_CALL,
            half_call,
        },
        trace,
    )
}

// ===========================================================================
// translate_genotypes — Stage 3: the per-(site,sample) STRUCTURAL decision on a
// `&[RecordView]` bundle, building the `SampleGenotype` shape the loader formerly
// built inline, then deferring to `finalize_call`. This is the LIVE genotyper
// path: `columnar_genotyper.rs:597` feeds it the loader's `RecordView` bundles for
// every observed (site, sample). Every branch, threshold, and the STAR heuristic
// mirror the original loader logic exactly.
// ===========================================================================

/// `RecordView`-side reproduction of the loader's `remap_genotype` (it remaps
/// `gt_packed` through the per-record `allele_map`): a missing slot (`0xFF`) and a
/// lost/unmapped allele (`allele_map[k] < 0`, or out of range) both become `None`;
/// a mapped allele becomes `Some(unified_idx)`. Index 0 = REF -> 0.
#[inline]
fn remap_view_gt(view: &RecordView) -> [Option<usize>; 2] {
    let map_allele = |a: u8| -> Option<usize> {
        if a == 0xFF {
            return None;
        }
        match view.allele_map.get(a as usize).copied() {
            Some(u) if u >= 0 => Some(u as usize),
            _ => None,
        }
    };
    [map_allele(view.gt.0), map_allele(view.gt.1)]
}

/// `RecordView`-side reproduction of the loader's per-slot `get_rnc` closure
/// (`parquet_loader.rs:306-314`): a missing slot is `'.'`; an allele with a LOST
/// observation is `'-'` when it is a spanning deletion (`is_deletion[a]`) else `'L'`;
/// every other allele (mapped OR no-observation) is `'.'`.
///
/// FIDELITY: the loader keys on `lost_allele_info` membership — populated ONLY from
/// obs with `obs.lost_allele == true` — NOT on `allele_map`. So it must consult
/// `view.lost` (the LOST-obs marker), not `allele_map[a] < 0` (which is also set for
/// a no-obs allele the GT references — that case stays `'.'`, and finalize's
/// monoallelic/main path handles the slot). `remap_view_gt` still uses `allele_map`
/// for the GT (unmapped -> None, matching the loader for both lost and no-obs).
/// Derives the 2-char RNC for a GIVEN record-allele `gt` pair — at the call site the
/// REVISED `record_gt` (= C++, which mutates `rp->gt` in place before the RNC derivation,
/// genotyper.cc:319-320), NOT the raw `view.gt`. The `lost`/`is_deletion` lookups stay on
/// `view` (record-allele space, valid for the revised gt's indices).
#[inline]
fn rnc_for_gt(gt: (u8, u8), view: &RecordView) -> [char; 2] {
    let slot = |a: u8| -> char {
        if a == 0xFF {
            // C++ fill_allele (genotyper.cc:558) defaults a slot to InputNonCalled and only
            // overwrites it when the input GT slot has a real allele; a missing input slot
            // (the sample was ./. in the source) stays 'I', not '.'.
            return 'I';
        }
        // 'L'/'-' ONLY for alleles with a LOST observation; an unmapped-but-not-lost
        // (no-obs) allele is '.'.
        if view.lost.get(a as usize).copied().unwrap_or(false) {
            if view.is_deletion.get(a as usize).copied().unwrap_or(false) {
                '-'
            } else {
                'L'
            }
        } else {
            '.'
        }
    };
    [slot(gt.0), slot(gt.1)]
}

/// `RecordView`-side reproduction of the loader's unified-indexed AD aggregation
/// (`parquet_loader.rs:312-340`): `AD[0]` = max `reference` across the given
/// records; each non-lost record-ALT `k` writes `AD[allele_map[k]] = ad.alt[k-1]`.
///
/// FIDELITY: the loader only ever creates the AD vec once it has seen a `ref_ad`
/// (`get_or_insert_with`), and applies an `alt_ad` only when the vec already
/// exists — so a record set with ALT depths but no REF depth yields `None`. We
/// reproduce that: `None` unless some `reference` is present. (The loader's
/// obs-order subtlety — an alt seen strictly before the first ref obs is dropped —
/// is not observable here because `RecordView.ad.reference` is the per-record max;
/// for realistic gVCF AD, where AD[0] is always present when AD exists, the result
/// is identical.)
///
/// `unified_len` is the unified site's full allele count (`1 + n_alts`): C++'s AD
/// FORMAT field is configured `number: alleles` + `default_type: zero`
/// (`cli_utils.cc:491-498`; `genotyper_utils.h:214-236`), i.e. every present AD is
/// full-R and zero-filled at every slot it didn't observe -- never ragged. The
/// vec (once anchored by a `ref_ad`) is allocated at that full width up front, so
/// every write below lands in an already-zeroed slot instead of growing the vec.
fn assemble_unified_ad(views: &[&RecordView], unified_len: usize) -> Option<Vec<u32>> {
    let mut ad_vec: Option<Vec<u32>> = None;
    for view in views {
        if let Some(ref_ad) = view.ad.reference {
            let vec = ad_vec.get_or_insert_with(|| vec![0u32; unified_len]);
            if vec[0] < ref_ad {
                vec[0] = ref_ad;
            }
        }
        // Only apply ALT depths once the REF-anchored vec exists (loader parity).
        if let Some(vec) = &mut ad_vec {
            // record-ALT index k (1-based) -> unified idx via allele_map[k].
            for (k, alt_depth) in view.ad.alt.iter().enumerate() {
                let orig_idx = k + 1;
                let unified = match view.allele_map.get(orig_idx).copied() {
                    Some(u) if u >= 0 => u as usize,
                    _ => continue, // lost/unmapped: skip (no AD), matches loader
                };
                if let Some(depth) = alt_depth {
                    // `unified` is always < unified_len by construction (a valid
                    // unified-site allele index); `get_mut` is a defensive no-panic
                    // guard rather than a reachable branch.
                    if let Some(slot) = vec.get_mut(unified) {
                        *slot = *depth;
                    }
                }
            }
        }
    }
    ad_vec
}

/// C++ `ADFieldHelper` combine: the emitted AD field is a per-slot `min` over
/// ALL the sample's overlapping records (`combi:min`, `all_records`), assembled
/// independently of the genotype call. `base` supplies slot 0 (REF) verbatim --
/// the validated F1 REF behavior is preserved and the depth gate's raw `ad` is
/// never touched. Each ALT slot (index >= 1) is overlaid with the `min` over
/// every record that maps an original allele there via `allele_map`; a slot no
/// record maps to keeps `base`'s zero-fill default (`default_type:zero`) -- a
/// phantom 0 is never fed into the `min`. `None` off-path / no base AD.
fn combine_ad(
    cfg: &TranslateConfig,
    base: Option<&Vec<u32>>,
    records: &[&RecordView],
) -> Option<Vec<u32>> {
    if !cfg.liftover {
        return None;
    }
    let mut ad = base?.clone();
    let width = ad.len();
    // Per-slot min accumulator; None = no record has mapped an allele here yet.
    let mut combined: Vec<Option<u32>> = vec![None; width];
    for view in records {
        for (k, alt_depth) in view.ad.alt.iter().enumerate() {
            let unified = match view.allele_map.get(k + 1).copied() {
                // >= 1: an ALT slot. Slot 0 (REF) is owned by `base`, never overlaid.
                Some(u) if u >= 1 => u as usize,
                _ => continue,
            };
            if unified >= width {
                continue;
            }
            if let Some(depth) = alt_depth {
                combined[unified] =
                    Some(combined[unified].map_or(*depth, |current| current.min(*depth)));
            }
        }
    }
    for (slot, value) in combined.iter().enumerate().skip(1) {
        if let Some(depth) = value
            && let Some(target) = ad.get_mut(slot)
        {
            *target = *depth;
        }
    }
    Some(ad)
}

/// Full-R zero-filled AD with only the REF depth (slot 0) set -- the "ref depth
/// known, no ALT depth to place" shape shared by the disjoint-range UnphasedVariants
/// bail, the zero-usable-half-calls OverlappingVariants bail, and the two-usable-
/// half-calls partial-data fallback. `None` (no ref depth at all) passes through,
/// matching every other AD builder here.
fn zero_filled_ad(unified_len: usize, ref_ad: Option<u32>) -> Option<Vec<u32>> {
    let ref_ad = ref_ad?;
    let mut ad = vec![0u32; unified_len];
    ad[0] = ref_ad;
    Some(ad)
}

/// `RecordView`-side reproduction of the loader's `(full_pl, full_allele_mapping)`
/// build (`parquet_loader.rs:345-368`): only when the record has `n_alts > 1`,
/// `pl_full` is the record's full multiallelic PL and `allele_mapping` is the
/// record's `allele_map` vec (index 0 = REF -> 0, lost -> -1). Otherwise both
/// `None`. `RecordView` already stores these in exactly that shape.
#[inline]
fn full_pl_and_mapping(view: &RecordView) -> (Option<Vec<i32>>, Option<Vec<i32>>) {
    let n_alts = view.allele_map.len().saturating_sub(1);
    if n_alts > 1 {
        let pl_full = if view.pl_full.is_empty() {
            None
        } else {
            Some(view.pl_full.clone())
        };
        (pl_full, Some(view.allele_map.clone()))
    } else {
        (None, None)
    }
}

/// One record's once-revised working state, computed BEFORE the records_non00
/// split (mirrors C++ revise_genotypes mutating the record GT in
/// prepare_dataset_records, genotyper.cc:319-320). `working_gt` is in UNIFIED
/// allele space (the revise fns already map record->unified via allele_map);
/// `revised_gq` is the revised GQ whenever revision applied, else None (keep the record's gq).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RevisedRecord {
    /// Unified-space working genotype after revise (0xFF = missing).
    pub working_gt: u16,
    /// Revised genotype in RECORD-allele space (0xFF = missing) — the C++ `rp->gt`-after-
    /// revise equivalent the multi-record overlap loop reads (multi-ALT bail + usable
    /// detection), so a revise-rounded lost allele no longer counts as an ALT.
    pub record_gt: (u8, u8),
    /// Revised GQ whenever revision applied, GT changed or not; None to keep the record's own gq.
    pub revised_gq: Option<u8>,
}

/// Back-map a BIALLELIC record's revised unified `working_gt` to record-allele space.
/// A biallelic record has exactly one ALT (record-allele 1), so any non-REF, non-missing
/// unified slot is that ALT -> record 1; REF(0)->0; missing(0xFF)->0xFF. Used ONLY for the
/// biallelic revise arms (the full-PL multi-allelic path supplies its own record-allele MAP
/// pair, and no-revise uses the raw gt) — `revise_record_working` only reaches the biallelic
/// fallback when `allele_map.len() <= 2`.
fn biallelic_record_gt(working_gt: u16) -> (u8, u8) {
    let back = |u: u8| -> u8 { if u == 0 || u == 0xFF { u } else { 1 } };
    let (a, b) = gt::unpack(working_gt);
    (back(a), back(b))
}

/// The source record's ALT count is not stored: `n_alts` (and hence `allele_map`) is the
/// POST-drop count (`streaming_pipeline.rs:865`), because the reader strips `<NON_REF>`/IUPAC
/// ALTs (`glnexus-vcf record.rs:83-90`). `pl_full` IS stored verbatim, so its length recovers
/// the raw allele count: `num_genotypes(n) = n*(n+1)/2` is strictly increasing, so the inverse
/// is unique. Returns None for a length that is not a triangular number (malformed PL).
fn raw_allele_count(pl_len: usize) -> Option<usize> {
    (2..=usize::from(u8::MAX)).find(|&n| crate::types::diploid::num_genotypes(n) == pl_len)
}

/// Revise ONE record's working GT once, ahead of the split. Hoists the revise
/// logic currently inside `finalize_call` (lost branches + hom-alt main path)
/// so it runs exactly once, in one place. Returns the unified-space working GT:
/// the revise result when it fired (lost->0/0 round-down, or hom-alt->het), else
/// the record's plain remapped GT (`remap_view_gt` packed). NB `plain` is left
/// un-normalized (finalize re-normalizes downstream; the `!= HOM_REF` split test
/// is normalization-invariant).
pub(crate) fn revise_record_working(
    rec: &RecordView,
    site: &crate::types::UnifiedSite,
    cfg: &TranslateConfig,
    mut trace: Option<&mut crate::trace::GenotypeTrace>,
) -> RevisedRecord {
    // Default: the record's plain remapped working GT (no revision).
    let plain = {
        let g = remap_view_gt(rec); // Vec<Option<usize>>, len 2
        let o2u8 = |o: Option<usize>| o.map(|x| x as u8).unwrap_or(0xFF);
        gt::pack(o2u8(g[0]), o2u8(g[1]))
    };
    // Closure-free helper to render a packed GT for the Revise trace stage.
    let gt_str = |packed: u16| -> String {
        let (a, b) = gt::unpack(packed);
        let slot = |x: u8| if x == 0xFF { String::from(".") } else { x.to_string() };
        format!("{}/{}", slot(a), slot(b))
    };
    if !cfg.revise_genotypes {
        if let Some(t) = trace.as_deref_mut() {
            t.push(crate::trace::TraceStage::Revise {
                applied: false,
                pre_gt: gt_str(plain),
                post_gt: gt_str(plain),
                reason: String::from("revise_genotypes_disabled"),
            });
        }
        return RevisedRecord { working_gt: plain, record_gt: (rec.gt.0, rec.gt.1), revised_gq: None };
    }
    // Which alleles of this record's GT are LOST? Use the explicit `rec.lost`
    // flag, NOT `allele_map[a] < 0` — the latter conflates lost with no-obs and
    // re-introduces the Phase-1 Stage-3 lost-vs-no-obs bug.
    // C++ `needs_revision` ignores lost alleles at a monoallelic site (genotyper.cc:146-152).
    let lost_count = [rec.gt.0, rec.gt.1].iter().filter(|&&a| {
        !site.monoallelic && a != 0xFF && a as usize != 0
            && rec.lost.get(a as usize).copied().unwrap_or(false)
    }).count();
    let is_hom_alt = gt::is_hom_alt(plain); // unified-space hom-alt after remap

    // C++ `needs_revision` fires on `allele_mapping[a] == -1 && !us.monoallelic`
    // (genotyper.cc:146-152). `<NON_REF>`/IUPAC ALTs are DROPPED at parse time
    // (glnexus-vcf record.rs:83-90) rather than mapped to -1, while `gt_packed` still carries
    // the raw VCF allele index (streaming_pipeline.rs:905) -- so C++'s "-1" surfaces here as an
    // index past the end of the (post-drop-sized) `allele_map`. Deliberately NOT
    // `allele_map[a] < 0`: that is ALSO true for an in-range no-obs allele which C++ maps to
    // >= 0 and does not revise; conflating them regressed GT 0->3 / AD RUST_ONLY 0->42.
    // Out-of-range is a strict subset of C++'s trigger. Safe only because the revision now sees
    // the raw allele space (the padded map above) and so KEEPS a confident call exactly where
    // C++ keeps it.
    //
    // `!pl_full.is_empty()` is REQUIRED, not incidental. `pl_full` is stored only for `n_alts>1`
    // (discovery streaming_pipeline.rs:869), so an `n_alts<=1` dropped-allele record (e.g.
    // `T -> TCC,<NON_REF>` GT=2/2, post-drop 1 ALT) has no raw PL: the padded full-PL path can
    // NOT run, and the fire would fall through to the biallelic fallback, which revises on
    // allele-1's PL -- the WRONG likelihoods for a `<NON_REF>` call -- rounding 2/2 -> 0/0 and
    // over-calling at wide STR sites (25k: +79 AD RUST_ONLY / +12 GT across 3 n_alt=31 sites).
    // C++ holds the full raw PL and revises faithfully; Rust, lacking it, must DECLINE rather
    // than revise on the wrong PL. Both 5k fixed sites keep a `*` ALT (n_alts=2, pl_full present)
    // so they are unaffected.
    let calls_dropped_allele = !site.monoallelic
        && !rec.pl_full.is_empty()
        && [rec.gt.0, rec.gt.1]
            .iter()
            .any(|&a| a != 0xFF && a as usize >= rec.allele_map.len());

    // Revise applies to ANY record with a lost ALT allele OR a (non-lost) hom-alt -- exactly
    // C++ `needs_revision` (genotyper.cc:106-126; the lost-allele check precedes the hom-alt
    // check, so `homalt` is FALSE for a LOST hom-alt). For an all-lost hom-alt (lost_count==2,
    // a low-confidence spanning deletion) `is_hom_alt` is FALSE here (plain = pack(0xFF,0xFF)),
    // so the round-down is NOT blocked: revise yields 0/0 when pl_hom_ref is low (C++ rounds it)
    // and keeps the lost hom-alt (-> finalize `--`/`LL`) when pl_hom_ref is high.
    let revise_applies = lost_count >= 1 || is_hom_alt || calls_dropped_allele;
    if !revise_applies {
        if let Some(t) = trace.as_deref_mut() {
            t.push(crate::trace::TraceStage::Revise {
                applied: false,
                pre_gt: gt_str(plain),
                post_gt: gt_str(plain),
                reason: String::from("no_lost_no_homalt"),
            });
        }
        return RevisedRecord { working_gt: plain, record_gt: (rec.gt.0, rec.gt.1), revised_gq: None };
    }

    // Prefer full multiallelic revision (matches C++ revise_genotypes exactly),
    // else biallelic fallback. SAME calls finalize_call uses today.
    //
    // CRITICAL: finalize only reaches `revise_lost_allele_full_pl` when
    // `sample_gt.pl_full`/`allele_mapping` are `Some`, and `full_pl_and_mapping`
    // (above) sets those ONLY when `n_alts > 1`. The loader populates
    // `RecordView.pl_full` UNCONDITIONALLY, so we MUST replicate the `n_alts > 1`
    // gate here (n_alts = allele_map.len()-1) — otherwise a biallelic record with a
    // 3-value pl_full takes the full-PL path where finalize takes the biallelic
    // fallback, diverging the revised GT/GQ.
    // C++ revises over the RAW allele space (`nGT = diploid::genotypes(record->n_allele)`,
    // genotyper.cc:171), where a dropped `<NON_REF>` is still a real allele with
    // allele_mapping == -1. Rust's `allele_map` is sized by the POST-drop ALT count, so an
    // un-padded call evaluates only the first `num_genotypes(len)` PLs and can never select the
    // dropped allele's genotype -- while C++ selects it whenever PL[0] > 40 (revise.rs:5-11).
    // Revising those away changes `record_gt`, kills the multi-ALT bail, and overcalls
    // ('OO'->'O.'). Pad a LOCAL copy only: padding `rec.allele_map` itself would destroy the
    // out-of-range test that Task 2's trigger depends on.
    let padded_map: Vec<i32> = match raw_allele_count(rec.pl_full.len()) {
        Some(n_raw) if n_raw > rec.allele_map.len() => (0..n_raw)
            .map(|i| rec.allele_map.get(i).copied().unwrap_or(-1))
            .collect(),
        _ => rec.allele_map.clone(),
    };
    if padded_map.len() > 2 && !rec.pl_full.is_empty()
        && let Some((rev_gt, rev_record_gt, rev_gq)) = crate::revise::revise_lost_allele_full_pl(
            &rec.pl_full,
            &padded_map,
            cfg.min_assumed_allele_frequency,
            site.lost_allele_frequency,
            &site.allele_frequencies,
            site.monoallelic,
            is_hom_alt,
        ) {
        let wgt = normalize_packed_genotype(rev_gt);
        if let Some(t) = trace.as_deref_mut() {
            t.push(crate::trace::TraceStage::Revise {
                applied: true,
                pre_gt: gt_str(plain),
                post_gt: gt_str(wgt),
                reason: String::from("full_pl"),
            });
        }
        return RevisedRecord {
            working_gt: wgt,
            record_gt: rev_record_gt,
            revised_gq: Some(rev_gq),
        };
    }
    // Biallelic fallback on the record's 3-value `pl` (mirrors finalize when
    // pl_full is unavailable, OR when full-PL revise returned None).
    if let Some(pl) = rec.pl.as_ref() {
        if is_hom_alt {
            let (a1, _) = gt::unpack(plain);
            let called_freq = if a1 > 0 {
                site.allele_frequencies
                    .get((a1 - 1) as usize)
                    .copied()
                    .unwrap_or(cfg.min_assumed_allele_frequency)
            } else {
                cfg.min_assumed_allele_frequency
            };
            if let Some(revised) = crate::revise::revise_genotype(
                plain,
                pl,
                &[called_freq],
                cfg.min_assumed_allele_frequency,
                2,
            ) {
                let remapped = if a1 > 1 {
                    let (r1, r2) = gt::unpack(revised.gt);
                    gt::pack(
                        if r1 == 1 { a1 } else { r1 },
                        if r2 == 1 { a1 } else { r2 },
                    )
                } else {
                    revised.gt
                };
                let wgt = normalize_packed_genotype(remapped);
                if let Some(t) = trace.as_deref_mut() {
                    t.push(crate::trace::TraceStage::Revise {
                        applied: true,
                        pre_gt: gt_str(plain),
                        post_gt: gt_str(wgt),
                        reason: String::from("biallelic_homalt"),
                    });
                }
                return RevisedRecord {
                    working_gt: wgt,
                    record_gt: biallelic_record_gt(wgt),
                    revised_gq: Some(revised.gq),
                };
            }
        } else {
            // non-hom-alt lost biallelic (lost_count>=1, is_hom_alt false): rounds 0/X or all-lost
            // X/X -> 0/0 when pl_hom_ref is low; otherwise keeps the call but still revises its GQ.
            if let Some((rounds_to_hom_ref, rev_gq)) = crate::revise::revise_lost_allele_genotype(
                pl,
                cfg.min_assumed_allele_frequency,
                site.lost_allele_frequency,
            ) {
                let (working_gt, record_gt) = if rounds_to_hom_ref {
                    (gt::HOM_REF, biallelic_record_gt(gt::HOM_REF))
                } else {
                    (plain, (rec.gt.0, rec.gt.1))
                };
                if let Some(t) = trace.as_deref_mut() {
                    t.push(crate::trace::TraceStage::Revise {
                        applied: rounds_to_hom_ref,
                        pre_gt: gt_str(plain),
                        post_gt: gt_str(working_gt),
                        reason: String::from(if rounds_to_hom_ref { "biallelic_lost" } else { "applies_but_kept" }),
                    });
                }
                return RevisedRecord { working_gt, record_gt, revised_gq: Some(rev_gq) };
            }
        }
    }
    // revise_applies was true but no revise fired (e.g. pl absent, or revise returned None -> kept).
    if let Some(t) = trace {
        t.push(crate::trace::TraceStage::Revise {
            applied: false,
            pre_gt: gt_str(plain),
            post_gt: gt_str(plain),
            reason: String::from("applies_but_kept"),
        });
    }
    RevisedRecord { working_gt: plain, record_gt: (rec.gt.0, rec.gt.1), revised_gq: None }
}

/// All-haplotypes no-call for a monoallelic site (RNC `reason` on both haps). C++
/// `translate_monoallelic` emits these before loading depth (genotyper.cc:622-640), so gt
/// stays unset; DP/GQ are the FORMAT values the caller computed. `half_call` mirrors C++
/// genotype_site:799 (always true at mono).
///
/// AD is NOT simply absent here, even though no depth was loaded for THIS call: C++'s
/// `NumericFormatFieldHelper::combine_format_data` (genotyper_utils.h) zero-default-fills
/// the AD FORMAT field for every sample unconditionally (`number: alleles` + `default_type:
/// zero`) BEFORE any RNC-driven censoring is applied downstream in `genotype_site`
/// (:791-819) — there is no code path that leaves AD fully absent except the true
/// dataset-level `MissingData`/`PartialData` RNC (censored whole-field regardless of
/// half_call; handled entirely upstream of `translate_monoallelic`, never reaching this
/// function — see `Scratch::reset`'s `('M','M')` default in `columnar_genotyper.rs`, whose
/// `None` AD already round-trips correctly through `censor_ad`). Both reasons this fn is
/// called with ('O' OverlappingVariants, '1' MonoallelicSite) fall through to the mono
/// `half_call == true` branch (genotyper.cc:813-819), which REF-only-censors: slot 0 is
/// always wiped regardless of its pre-censor value, so `ref_depth` — when the call site
/// has no record to draw one from — is safely `None` (-> a placeholder 0 that gets
/// censored away either way); only the ALT slot's `Some(0)` needs to survive to produce
/// the CLI's `[., 0]`. Task 3: liftover-gated, matching every other AD builder in this file.
fn mono_no_call(
    reason: char,
    cfg: &TranslateConfig,
    ref_depth: Option<u32>,
    (dp, gq): (Option<u32>, Option<u32>),
) -> SampleCall {
    let ad = if cfg.liftover {
        let raw = vec![Some(ref_depth.unwrap_or(0)), Some(0)];
        censor_ad(Some(raw), [reason, reason], true)
    } else {
        None
    };
    SampleCall {
        gt: (None, None),
        rnc: [reason, reason],
        dp,
        gq,
        ad,
        // Mono never has a `pl_combined` source (translate_monoallelic sets it None
        // below/at its own SampleCall); full-censored anyway (half_call is always true
        // at mono).
        pl: None,
        // Same rationale as `pl` above: no `sb_combined` source here, and mono is
        // always `half_call` so it would censor to None regardless.
        sb: None,
        provenance: provenance::MAIN_MONOALLELIC,
        half_call: true,
    }
}

/// Monoallelic-site genotyping — the faithful Rust port of C++ `translate_monoallelic`
/// (genotyper.cc:594-680), dispatched for `site.monoallelic` (C++ genotype_site:779-785).
/// Mono sites are biallelic (REF + one ALT mapping to unified allele 1). Pure
/// per-(site,sample) function over the sample's RecordView bundle (the same per-sample
/// adaptation `translate_genotypes` uses). Mono uses no rd; `coverage` feeds only the FORMAT
/// DP/GQ of a sample with no carrier record.
pub fn translate_monoallelic(
    records: &[RecordView],
    site: &crate::types::UnifiedSite,
    coverage: &dyn CoverageQuery,
    sample_idx: u32,
    cfg: &TranslateConfig,
    mut trace: Option<&mut crate::trace::GenotypeTrace>,
) -> SampleCall {
    if let Some(t) = trace.as_deref_mut() {
        t.push(record_inputs_stage(records));
    }

    // Step 1: find the carrier — the record whose allele_map sends some non-REF record
    // allele to the unified mono ALT (index 1). Mirrors C++ scanning allele_mapping for
    // ==1. Two carriers -> OverlappingVariants; none -> MonoallelicSite.
    let mut carrier: Option<&RecordView> = None;
    let mut multiple = false;
    for rec in records {
        let carries_mono_alt = rec
            .allele_map
            .iter()
            .skip(1)
            .any(|&unified| unified == 1);
        if carries_mono_alt {
            if carrier.is_some() {
                multiple = true;
                break;
            }
            carrier = Some(rec);
        }
    }
    if multiple {
        // `carrier` still holds the FIRST carrier found (never cleared when the
        // second is detected) -- C++ likewise leaves that one record in
        // `variant_records_used` before returning (genotyper.cc:617-620), so its
        // REF depth is a real (if ultimately censored-away) value here too.
        let ref_depth = carrier.and_then(|r| r.ad.reference);
        let format = carrier
            .map(|r| record_dp_gq(r, &revise_record_working(r, site, cfg, None)))
            .unwrap_or((None, None));
        return finish(mono_no_call('O', cfg, ref_depth, format), trace.as_deref_mut());
    }
    let rec = match carrier {
        Some(r) => r,
        None => {
            let revised: Vec<RevisedRecord> =
                records.iter().map(|r| revise_record_working(r, site, cfg, None)).collect();
            let format = all_records_dp_gq(records, &revised, coverage, sample_idx, site);
            return finish(mono_no_call('1', cfg, None, format), trace.as_deref_mut());
        }
    };

    // Step 2: per-haplotype fill from the carrier's gt slots (C++ fill_monoallelic:654-673).
    // Per-allele depth ONLY (no rd term, unlike fill_allele): the record's own AD for the RECORD
    // allele `al`. Missing slot -> 'I' (InputNonCalled); REF/lost/unmapped -> '1' (MonoallelicSite);
    // mapped ALT -> call iff per-allele depth suffices.
    let depth_ok = |al: u8| -> bool {
        if cfg.required_dp == 0 {
            return true;
        }
        let d = if al == 0 {
            rec.ad.reference
        } else {
            rec.ad.alt.get((al - 1) as usize).copied().flatten()
        };
        d.is_some_and(|v| v >= cfg.required_dp)
    };
    let fill = |al: u8| -> (Option<usize>, char) {
        if al == 0xFF {
            return (None, 'I'); // InputNonCalled (missing slot)
        }
        match rec.allele_map.get(al as usize).copied() {
            Some(unified) if unified > 0 => {
                if depth_ok(al) {
                    (Some(unified as usize), '.')
                } else {
                    (None, 'D') // InsufficientDepth
                }
            }
            _ => (None, '1'), // REF (0) or lost/unmapped (<0, or out of range) -> MonoallelicSite
        }
    };
    let (mut c0, c1) = (fill(rec.gt.0), fill(rec.gt.1));

    // C++ revises variant records in prepare_dataset_records BEFORE the mono dispatch; its hom-alt
    // arm is NOT mono-gated (genotyper.cc:120-125), so a low-confidence hom-alt carrier of a
    // low-frequency allele is rounded 1/1 -> 0/1, turning one called-ALT slot into REF ->
    // MonoallelicSite (the ./A half-call CLI emits). revise_record_working is mono-aware and the
    // homalt==map0 guard prevents 1/1 -> 0/0, so at most one copy rounds: detect the downgrade and
    // round the first slot. All other fill semantics ('I'/'1'/'D') are unchanged.
    let revised = revise_record_working(rec, site, cfg, trace.as_deref_mut());
    let orig_carrier_hom_alt = {
        let m = |a: u8| rec.allele_map.get(a as usize).copied().unwrap_or(0);
        rec.gt.0 != 0xFF && rec.gt.1 != 0xFF && m(rec.gt.0) > 0 && m(rec.gt.0) == m(rec.gt.1)
    };
    if orig_carrier_hom_alt && !gt::is_hom_alt(revised.working_gt) {
        c0 = (None, '1');
    }
    let (a0, r0) = c0;
    let (a1, r1) = c1;

    // Unified AD for the mono site (REF + one ALT at unified index 1): the carrier's
    // own REF depth plus its ALT depth at whichever record-allele index actually maps
    // to the mono ALT (not necessarily record-allele 1 -- e.g. a 1/2 carrier's mono
    // ALT can be at record index 2). Mirrors `assemble_unified_ad`'s ref-anchored
    // shape: no REF depth at all -> no AD (loader parity), matching the non-mono path.
    // Task 3: gated behind `cfg.liftover` -- off, no lookup/Vec/censor call at all.
    let ad = if cfg.liftover {
        let mono_alt_record_idx = rec
            .allele_map
            .iter()
            .enumerate()
            .skip(1)
            .find(|&(_, &unified)| unified == 1)
            .map(|(k, _)| k);
        // C++ AD is `default_type: zero`: EVERY mono sample gets a zero-filled `[ref, alt]`
        // unconditionally (not gated on a loaded REF depth), then REF-only censor (half_call)
        // wipes slot 0 -> the CLI's `[., alt_or_0]`. Empirically confirmed at real mono sites
        // (all-`./.` sites emit `.,0`). The `.map` gate here previously returned whole-field
        // `None` when `rec.ad.reference` was absent, diverging from the CLI's zero-fill.
        let alt_depth = mono_alt_record_idx
            .and_then(|k| k.checked_sub(1))
            .and_then(|k| rec.ad.alt.get(k).copied().flatten());
        let mono_ad = Some(vec![Some(rec.ad.reference.unwrap_or(0)), Some(alt_depth.unwrap_or(0))]);
        censor_ad(mono_ad, [r0, r1], true)
    } else {
        None
    };

    finish(
        SampleCall {
            gt: (a0, a1),
            rnc: [r0, r1],
            dp: rec.dp,
            gq: record_dp_gq(rec, &revised).1,
            ad,
            // Task 1 is additive for PL: mono has no `pl_combined` to censor (and would
            // always full-censor to None anyway, since half_call is always true at mono).
            pl: None,
            // Same as `pl` above: no `sb_combined` source, and half_call is always true.
            sb: None,
            provenance: provenance::MAIN_MONOALLELIC,
            half_call: true,
        },
        trace,
    )
}

/// The crux of Stage 3: reproduce the loader's per-(site,sample) STRUCTURAL
/// decision over `records`, build the SAME `SampleGenotype`, then defer to
/// `finalize_call`. See the module + `load_observations_into_sites` for the source
/// of truth. `records` are the per-source-record views for ONE (site,sample); an
/// empty slice yields a no-observation no-call (the loader never invokes its
/// per-sample body for a sample with no observations, so this only guards misuse).
pub fn translate_genotypes(
    records: &[RecordView],
    site: &crate::types::UnifiedSite,
    coverage: &dyn CoverageQuery,
    sample_idx: u32,
    cfg: &TranslateConfig,
    mut trace: Option<&mut crate::trace::GenotypeTrace>,
) -> SampleCall {
    use crate::types::SampleGenotype;

    // Unified site's full allele count (REF + every ALT). Every AD vector this
    // function builds is allocated at this fixed width, C++-style (`number:
    // alleles`), zero-filled before any censoring -- never grown ragged to just
    // the max OBSERVED allele.
    let unified_len = 1 + site.alt_alleles.len();

    if let Some(t) = trace.as_deref_mut() {
        t.push(record_inputs_stage(records));
    }

    // No observations: nothing for the structural decision to do. The live loader
    // only runs its body for (site,sample) pairs that HAVE observations, so this is
    // a defensive guard, not a reproduced branch. Hand finalize_call a bare
    // missing genotype (no obs_range -> no PartialData; no lost/overlap RNC).
    let first = match records.first() {
        Some(r) => r,
        None => {
            let sg = SampleGenotype::new(empty_sample_id(), [None, None], None, None, None);
            return finalize_call(&sg, site, coverage, sample_idx, cfg, None, trace.as_deref_mut());
        }
    };

    // Combined observation range across all records (loader `combined_start/end`,
    // :266-268). Drives finalize_call's PartialData gap-fill test.
    let combined_start = records.iter().map(|r| r.range.0).min().unwrap_or(0);
    let combined_end = records.iter().map(|r| r.range.1).max().unwrap_or(0);
    let obs_range = Some((combined_start, combined_end));

    // C++ revise_genotypes (genotyper.cc:319-320) revises each record's GT ONCE,
    // BEFORE the records_non00 split. Compute the revised working GT per record here;
    // the split and every call branch read it by index. (In Stage A, finalize_call
    // still contains its own revise — a redundant, idempotent second pass for any
    // SURVIVING lost record; Stage B / Task 5 removes it for true revise-once parity.)
    let mut revised: Vec<RevisedRecord> = Vec::with_capacity(records.len());
    for r in records {
        revised.push(revise_record_working(r, site, cfg, trace.as_deref_mut()));
    }

    // -------- 0/0 vs non-0/0 split on the REVISED GT (loader :404-419; C++ post-revise) --------
    // A record is non-0/0 iff its REVISED working GT != 0/0. Carrying the index lets the
    // branches read `revised[i]`. A record that revise rounded to 0/0 joins records_00
    // even though its raw gt != 0 — this empties records_non00 and lands Population A.
    //
    // The old `records.len() == 1` early-return is REMOVED: a single record now flows
    // through this split uniformly (single revised-0/0 -> empty path; single non-0/0 ->
    // single-non00 path) — the faithful revise-then-split structure, behavior-identical
    // to the old branch for a non-revised single record.
    let records_non00: Vec<(usize, &RecordView)> = records
        .iter()
        .enumerate()
        .filter(|(i, _)| revised[*i].working_gt != gt::HOM_REF)
        .collect();

    // C++ update_min_ref_depth(records_00) (genotyper.cc:395-397): min AD[0] across the
    // hom-ref VARIANT records (the complement of records_non00). Folded into finalize_call's
    // rd so a site whose own record reports AD[0]=0 no-calls DD (not 0/0), matching C++.
    let records_00_min_ref: Option<u32> = records
        .iter()
        .enumerate()
        .filter(|(i, _)| revised[*i].working_gt == gt::HOM_REF)
        .filter_map(|(_, r)| r.ad.reference)
        .min();

    // -------- All records 0/0 -> hom-ref path (loader :424-497) --------
    // The loader sends the FIRST obs through a single-record-style build over ALL
    // obs; finalize_call then applies the hom-ref depth gate / monoallelic masking.
    if records_non00.is_empty() {
        // Every record revised to 0/0 -> the sample is hom-ref. Build an explicit
        // 0/0 with '.','.' (NOT remap_view_gt(first)/rnc_for_gt(.., first)): a lost
        // record that revise rounded into this set must not carry its 'L'/[Some(0),None]
        // — it is now a called hom-ref. For a genuine all-0/0 set this is identical to
        // the old build (remap of a 0/0 GT is already [Some(0),Some(0)]/'..'). The
        // loader's all-hom-ref branch leaves pl_full/allele_mapping None -> reproduce.
        // finalize_call then applies the hom-ref rd>=required_dp depth gate.
        let all: Vec<&RecordView> = records.iter().collect();
        let ad = assemble_unified_ad(&all, unified_len);
        let mut sg = SampleGenotype::with_obs_range(
            empty_sample_id(),
            [Some(0), Some(0)],
            first.dp,
            first.gq,
            first.pl.clone(),
            ad,
            ['.', '.'],
            obs_range,
        );
        // Multi-record accumulation: C++'s `variant_records_used` is empty on this path
        // (records_non00.size()==0 never populates it), so PLFieldHelper's combine falls back
        // to ALL records for the sample (genotyper_utils.h:951-958), INCLUDING the reference
        // band. Rust carries ref bands as coverage, not RecordViews, so `combine_pl` never sees
        // that ref-band slot-0 contributor. Reconstruct its presence: in a single-sample gVCF
        // partition a ref band overlaps the site iff the sample's variant records do not span
        // it (a gap is filled by coverage -- else finalize_call would return PartialData and
        // censor PL anyway). `ref_band_slot0` then injects the missing slot-0 `0` so slot 0 has
        // >=2 contributors -> `multi` -> censor, matching C++. (SB uses `all_records` too, but a
        // ref band carries no SB, so it never contributes there -- combine_sb is unchanged.)
        let obs_spans_site =
            combined_start <= site.range.start && combined_end >= site.range.end;
        sg.pl_combined = combine_pl(cfg, &all, unified_len, !obs_spans_site);
        sg.sb_combined = combine_sb(cfg, &all);
        let format = all_records_dp_gq(records, &revised, coverage, sample_idx, site);
        let call = finalize_call(&sg, site, coverage, sample_idx, cfg, records_00_min_ref, trace.as_deref_mut());
        return with_format_dp_gq(call, format);
    }

    // -------- Exactly one non-0/0 record -> full diploid (call_mode=2, loader :508-606) --------
    if records_non00.len() == 1 {
        // Guard replaces the loader's `.unwrap()` at :509 (which is safe because
        // len()==1, but core must not panic).
        let (idx, rec) = match records_non00.first() {
            Some(&(i, r)) => (i, r),
            None => (0, first),
        };
        // Build the GT/GQ from the REVISED working state: identical to remap_view_gt(rec)
        // for a non-revised survivor; the revised het + revised GQ for a hom-alt that
        // revise turned into 0/1 (Stage-B-authoritative; in Stage A finalize's still-
        // present hom-alt revise yields the same value). rnc_for_gt derives the
        // structural 'L'/'-' from the same REVISED record_gt (= C++, no raw/revised
        // duality) — a revised-away lost allele no longer marks the now-called slot.
        let gt = working_gt_unpacked(&revised[idx]);
        let rnc = rnc_for_gt(revised[idx].record_gt, rec);
        let ad = assemble_unified_ad(&[rec], unified_len);
        let (pl_full, allele_mapping) = full_pl_and_mapping(rec);
        let gq = revised[idx].revised_gq.map(|g| g as u32).or(rec.gq);
        let mut sg = SampleGenotype::with_obs_range(
            empty_sample_id(),
            gt,
            rec.dp,
            gq,
            rec.pl.clone(),
            ad,
            rnc,
            obs_range,
        );
        sg.pl_full = pl_full;
        sg.allele_mapping = allele_mapping;
        // SB combines over ALL overlapping records (C++ all_records -- genotyper_utils.h:957):
        // a sibling/spanning record makes the positional combine ambiguous (>=2 contributors
        // -> missing), matching C++. Validated: SB residual 17,141 -> 0.
        //
        // PL, however, stays scoped to the called record. Combining PL over records_all here
        // was measured to OVER-censor (+35.8k CLI_ONLY, net PL regression): C++ does NOT
        // multi-censor these single-call sites, because its variant_records set and Number=G
        // slot mapping at co-unified multiallelic sites diverge from Rust's record bundle --
        // the same deep divergence behind the parked hom-ref PL residual (see results doc).
        //
        // Output-only fields: the GT/RNC above and the depth gate (raw sample_gt.ad) are
        // untouched, so the genotype is invariant regardless.
        let records_all: Vec<&RecordView> = records.iter().collect();
        // false: this arm uses the `variant_records_used` subset (the called record), which
        // excludes ref bands -- no synthetic slot-0 contributor (unlike the 0/0 arm).
        sg.pl_combined = combine_pl(cfg, &[rec], unified_len, false);
        sg.sb_combined = combine_sb(cfg, &records_all);
        sg.ad_combined = combine_ad(cfg, sg.ad.as_ref(), &records_all);
        let format = used_records_dp_gq(records, &revised, &[idx]);
        let call = finalize_call(&sg, site, coverage, sample_idx, cfg, records_00_min_ref, trace.as_deref_mut());
        return with_format_dp_gq(call, format);
    }

    // -------- 2+ non-0/0 records -> half-call logic (loader :609-868) --------
    // Step 1: range intersection of non-0/0 records (loader :620-627).
    let mut intersection_start = combined_start;
    let mut intersection_end = combined_end;
    for &(_, r) in &records_non00 {
        intersection_start = intersection_start.max(r.range.0);
        intersection_end = intersection_end.min(r.range.1);
    }
    let has_intersection = intersection_start < intersection_end;

    if !has_intersection {
        // Disjoint ranges -> UnphasedVariants for both alleles (loader :629-652).
        // dp/gq/pl/ad come from the FIRST obs (`obs_list[0]`); on a RecordView slice
        // the faithful stand-in is `first` (records[0]). See report's fidelity note.
        // `pl_combined` stays the constructor default `None`: C++ never populates
        // `variant_records_used` on this early-return path either, and `gated_pl`
        // always censors a ['U','U'] rnc to None regardless, so the exact combine
        // value is unobservable -- leaving it unset avoids computing it for nothing.
        let sg = SampleGenotype::with_obs_range(
            empty_sample_id(),
            [None, None],
            first.dp,
            first.gq,
            first.pl.clone(),
            zero_filled_ad(unified_len, first.ad.reference),
            ['U', 'U'],
            obs_range,
        );
        let format = all_records_dp_gq(records, &revised, coverage, sample_idx, site);
        let call = finalize_call(&sg, site, coverage, sample_idx, cfg, records_00_min_ref, trace.as_deref_mut());
        return with_format_dp_gq(call, format);
    }

    // Steps 2-3: collect usable half-calls + STAR heuristic (loader :655-758).
    struct HalfCallCandidate {
        record: usize,
        unified_allele: usize,
        gq: u32,
        qual: Option<f32>,
        dp: Option<u32>,
        pl: Option<Vec<i32>>,
        ref_ad: Option<u32>,
        alt_ad: Option<u32>,
    }

    let mut usable_half_calls: Vec<HalfCallCandidate> = Vec::new();
    let mut has_multi_alt_record = false;

    // NB: the half-call enumeration keys on each record's REVISED gt in RECORD-allele
    // space (`revised[idx].record_gt`), then allele_map — matching C++, where
    // revise_genotypes mutates rp->gt IN PLACE before this loop (genotyper.cc:319-320,
    // read at :464-490). NOT the unified-space `working_gt` (re-mapping that through
    // allele_map would double-map); NOT the raw `rec.gt` (that misses revise — the
    // O.->DD bug: a revise-rounded lost allele still looked like an ALT -> spurious bail).
    //
    // Phase 2 removed the STAR_RECORD_GQ_THRESHOLD heuristic (a Rust-only, confidence-blind
    // approximation absent from C++): low-GQ het `0/*` records are no longer pre-filtered
    // out of the half-call count, and there is no confident-non-star-vs-star truncation.
    // The confidence-aware pre-split revise subsumes it.
    for &(idx, rec) in &records_non00 {
        let (al0, al1) = revised[idx].record_gt;
        let record_gq = rec.gq.unwrap_or(0);

        // Multi-ALT record (both alleles ALT) kills all half-calls (loader :721-724).
        let al0_is_alt = al0 != 255 && al0 > 0;
        let al1_is_alt = al1 != 255 && al1 > 0;
        if al0_is_alt && al1_is_alt {
            has_multi_alt_record = true;
            break;
        }

        // Usable iff exactly ONE ALT allele (>0) maps to a unified ALT. In
        // RecordView terms "mapped" = allele_map[al] >= 0 (loader's record_allele_map
        // .contains_key holds for every mapped, non-lost allele; REF maps to 0 but
        // al>0 is required, so REF never makes a record usable).
        let mapped = |al: u8| -> Option<usize> {
            if al != 255 && al > 0 {
                match rec.allele_map.get(al as usize).copied() {
                    Some(u) if u >= 0 => Some(u as usize),
                    _ => None,
                }
            } else {
                None
            }
        };
        let al0_mapped = mapped(al0);
        let al1_mapped = mapped(al1);

        // Half-call candidate ALT depth: C++ fill_allele gates on `depth.get(usable_al)`
        // — the USABLE record-allele's OWN ALT depth, not obs[0]'s. The loader's
        // `primary_alt_ad` (record_obs[0].alt_ad) diverges on a multi-obs record whose
        // obs[0] is a different/lost allele: it wrongly fails finalize_call's term-1 depth
        // gate -> 'D' (the O.->OD family). `usable_al` is al0 if al0 mapped else al1; its
        // record-alt index is `usable_al - 1` into `ad.alt` (alt[0] = record-allele 1).
        match (al0_mapped, al1_mapped) {
            (Some(u), None) | (None, Some(u)) => {
                let usable_al = if al0_mapped.is_some() { al0 } else { al1 };
                let alt_ad = (usable_al as usize)
                    .checked_sub(1)
                    .and_then(|k| rec.ad.alt.get(k).copied().flatten());
                usable_half_calls.push(HalfCallCandidate {
                    record: idx,
                    unified_allele: u,
                    gq: record_gq,
                    qual: rec.qual,
                    dp: rec.dp,
                    pl: rec.pl.clone(),
                    ref_ad: rec.ad.reference,
                    alt_ad,
                });
            }
            _ => {}
        }
    }

    if has_multi_alt_record {
        usable_half_calls.clear();
    }

    // Step 4: rank usable half-calls by record QUAL, highest first; the stable sort keeps record
    // order on ties (C++ sorts on (-QUAL, insertion index), genotyper.cc:519-538). PL-derived
    // AQ is no proxy for QUAL (prod R5 chr21:10,446,741: AQ 0/31/22 vs QUAL 65.6/60.0/145.1).
    // C++ compares a missing (NaN) QUAL as equal to everything, which no total order can
    // reproduce, so it ranks last here.
    usable_half_calls.sort_by(|a, b| {
        let rank = |qual: Option<f32>| qual.unwrap_or(f32::NEG_INFINITY);
        rank(b.qual).total_cmp(&rank(a.qual))
    });

    if let Some(t) = trace.as_deref_mut() {
        let top2: Vec<u32> = usable_half_calls
            .iter()
            .take(2)
            .map(|hc| hc.unified_allele as u32)
            .collect();
        let scores: Vec<Option<f32>> = usable_half_calls
            .iter()
            .take(2)
            .map(|hc| hc.qual)
            .collect();
        t.push(crate::trace::TraceStage::HalfCallSelect { top2, scores });
    }

    // Helper mirroring the loader's `build_ad` (:780-793), full-R zero-filled
    // (C++ `default_type: zero`): `None` only when there's no ref depth at all;
    // otherwise ref at slot 0, the usable allele's depth at its unified slot (if
    // known), every other slot zero.
    let build_ad = |ref_ad: Option<u32>, alt_ad: Option<u32>, unified_idx: usize| -> Option<Vec<u32>> {
        let r = ref_ad?;
        let mut ad = vec![0u32; unified_len];
        ad[0] = r;
        if let Some(a) = alt_ad {
            // `unified_idx` is always < unified_len by construction; `get_mut` is a
            // defensive no-panic guard rather than a reachable branch.
            if let Some(slot) = ad.get_mut(unified_idx) {
                *slot = a;
            }
        }
        Some(ad)
    };

    // Step 5: build (gt,rnc,dp,gq,pl,ad) by usable count (loader :795-847). PL/SB combine
    // over ALL overlapping records below (records_all, C++ variant_records/all_records), not
    // this subset, so `pl_records` is gone. `force_half_call` marks the ONE arm (2-usable,
    // or top_two_half_calls with >2) that
    // C++ marks `half_call = true` on BOTH slots (genotyper.cc:566,579) -- every other
    // arm here already reaches finalize_call's own half_call==true branch (the 1-usable
    // and >2-top-1 arms both carry rnc ['O','.'], caught by `overlapping_count == 1`) or
    // stays false (the 0-usable ['O','O'] arm, gated_pl/gated_ad still censor it via 'O').
    let (gt, rnc, dp, gq, pl, ad, force_half_call) = match usable_half_calls.len() {
        0 => (
            [None, None],
            ['O', 'O'],
            first.dp,
            first.gq,
            first.pl.clone(),
            zero_filled_ad(unified_len, first.ad.reference),
            false,
        ),
        1 => {
            let hc = &usable_half_calls[0];
            (
                [None, Some(hc.unified_allele)],
                ['O', '.'],
                hc.dp,
                Some(hc.gq),
                hc.pl.clone(),
                build_ad(hc.ref_ad, hc.alt_ad, hc.unified_allele),
                false,
            )
        }
        _ => {
            // 2+ usable half-calls. Per C++ genotyper.cc:509, combine the top two into a
            // compound het ONLY when there are exactly two, or top_two_half_calls is set
            // and there are more than two. Otherwise (>2 without top_two_half_calls) call
            // the single top-quality allele and mark the other haplotype OverlappingVariants
            // (identical to the one-usable arm) — matching the C++ fill's call_mode2 == -1
            // path (genotyper.cc:558-569).
            if usable_half_calls.len() == 2 || cfg.top_two_half_calls {
                let hc1 = &usable_half_calls[0];
                let hc2 = &usable_half_calls[1];
                let ad = match (hc1.ref_ad, hc1.alt_ad, hc2.alt_ad) {
                    (Some(r), Some(a1), Some(a2)) => {
                        let mut ad = vec![0u32; unified_len];
                        ad[0] = r;
                        if let Some(slot) = ad.get_mut(hc1.unified_allele) {
                            *slot = a1;
                        }
                        if let Some(slot) = ad.get_mut(hc2.unified_allele) {
                            *slot = a2;
                        }
                        Some(ad)
                    }
                    (Some(r), _, _) => zero_filled_ad(unified_len, Some(r)),
                    _ => None,
                };
                (
                    [Some(hc1.unified_allele), Some(hc2.unified_allele)],
                    ['.', '.'],
                    hc1.dp,
                    Some(hc1.gq.min(hc2.gq)),
                    None, // PL censored for half-calls
                    ad,
                    true,
                )
            } else {
                // >2 usable without top_two_half_calls: top-1 allele + OverlappingVariants
                // on the other haplotype (same construction as the `1` arm).
                let hc = &usable_half_calls[0];
                (
                    [None, Some(hc.unified_allele)],
                    ['O', '.'],
                    hc.dp,
                    Some(hc.gq),
                    hc.pl.clone(),
                    build_ad(hc.ref_ad, hc.alt_ad, hc.unified_allele),
                    false,
                )
            }
        }
    };

    // C++ uses the top half-call record, plus the second when it builds the compound het
    // (genotyper.cc:542-553); with none usable it bails having used no record.
    let format = match usable_half_calls.len() {
        0 => all_records_dp_gq(records, &revised, coverage, sample_idx, site),
        n => {
            let used_count = if n == 2 || cfg.top_two_half_calls { 2 } else { 1 };
            let used: Vec<usize> = usable_half_calls.iter().take(used_count).map(|hc| hc.record).collect();
            used_records_dp_gq(records, &revised, &used)
        }
    };
    let mut sg = SampleGenotype::with_obs_range(
        empty_sample_id(),
        gt,
        dp,
        gq,
        pl,
        ad,
        rnc,
        obs_range,
    );
    // This arm's PL and SB are output-inert: every RNC it can produce (['O','O'], ['O','.'],
    // or force_half_call=true on the compound het) is fully censored by gated_pl/gated_sb, so
    // the combined values are never emitted -- the record slice here has no observable effect.
    // Combine over records_all anyway (already built for AD) for consistency; AD is the only
    // one of the three whose value survives this arm.
    let records_all: Vec<&RecordView> = records.iter().collect();
    // false: half-call PL is output-inert (gated_pl censors this arm's RNCs) and it uses the
    // used-record subset regardless; no ref-band synthetic contributor here.
    sg.pl_combined = combine_pl(cfg, &records_all, unified_len, false);
    sg.sb_combined = combine_sb(cfg, &records_all);
    sg.ad_combined = combine_ad(cfg, sg.ad.as_ref(), &records_all);
    sg.force_half_call = force_half_call;
    with_format_dp_gq(finalize_call(&sg, site, coverage, sample_idx, cfg, records_00_min_ref, trace), format)
}

/// Unpack a `RevisedRecord`'s unified-space `working_gt` into the `SampleGenotype.gt`
/// slot form (`0xFF` -> `None`). Used by the single-non00 build so the call reads the
/// revised GT. (Replaces `pack_view_gt`: the 0/0 split now keys on `revised[i].working_gt`.)
#[inline]
fn working_gt_unpacked(rev: &RevisedRecord) -> [Option<usize>; 2] {
    let (a, b) = gt::unpack(rev.working_gt);
    let map = |x: u8| if x == 0xFF { None } else { Some(x as usize) };
    [map(a), map(b)]
}

/// One record's FORMAT DP/GQ as C++ reads them after revise_genotypes, which rewrites GQ
/// whenever revision applies, GT changed or not (genotyper.cc:248-251).
fn record_dp_gq(rec: &RecordView, revised: &RevisedRecord) -> (Option<u32>, Option<u32>) {
    (rec.dp, revised.revised_gq.map(u32::from).or(rec.gq))
}

/// C++ update_format_fields for DP/GQ (genotyper_utils.h:932-975): the MIN over the records
/// given. A record without the field adds nothing.
fn min_dp_gq(values: impl IntoIterator<Item = (Option<u32>, Option<u32>)>) -> (Option<u32>, Option<u32>) {
    values
        .into_iter()
        .fold((None, None), |(dp, gq), (other_dp, other_gq)| (min_opt(dp, other_dp), min_opt(gq, other_gq)))
}

/// FORMAT DP/GQ over the records the call was made from (C++ `variant_records_used`).
fn used_records_dp_gq(records: &[RecordView], revised: &[RevisedRecord], used: &[usize]) -> (Option<u32>, Option<u32>) {
    min_dp_gq(used.iter().filter_map(|&i| Some(record_dp_gq(records.get(i)?, revised.get(i)?))))
}

/// FORMAT DP/GQ for a call made from no variant record: C++ then reads every record
/// overlapping the site, so the coverage track's ref bands and 0/0 variant records count too.
fn all_records_dp_gq(
    records: &[RecordView],
    revised: &[RevisedRecord],
    coverage: &dyn CoverageQuery,
    sample_idx: u32,
    site: &crate::types::UnifiedSite,
) -> (Option<u32>, Option<u32>) {
    let band = coverage.min_ref_dp_gq(sample_idx, site.range.start, site.range.end);
    let band = (band.map(|(dp, _)| dp), band.map(|(_, gq)| gq));
    min_dp_gq(records.iter().zip(revised).map(|(rec, rev)| record_dp_gq(rec, rev)).chain(std::iter::once(band)))
}

/// Give a call the FORMAT DP/GQ C++ emits, leaving its GT untouched. MissingData and
/// PartialData keep theirs: C++ leaves prepare_dataset_records with no records for them.
fn with_format_dp_gq(mut call: SampleCall, (dp, gq): (Option<u32>, Option<u32>)) -> SampleCall {
    if !matches!(call.rnc[0], 'M' | 'P') {
        call.dp = dp;
        call.gq = gq;
    }
    call
}

/// Placeholder sample id for the `SampleGenotype` that `translate_genotypes` builds
/// then immediately consumes. `finalize_call` never reads `sample_id`, and the
/// returned `SampleCall` carries none — so the value is unobservable. (The loader
/// threads the real `sample_name`; on the pure path the sample is `sample_idx`.)
///
/// Returns a clone of a thread-local cached empty `Arc<str>` (an atomic refcount
/// bump, no allocation) rather than `Arc::<str>::from("")`, which heap-allocates on
/// every observed cell. Thread-local so clone/drop stay on one rayon worker and
/// never contend the refcount across cores.
fn empty_sample_id() -> std::sync::Arc<str> {
    thread_local! {
        static EMPTY: std::sync::Arc<str> = std::sync::Arc::from("");
    }
    EMPTY.with(std::sync::Arc::clone)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{diploid, SampleGenotype, UnifiedSite};

    /// Coverage mock: `0` is the band depth (the `rd` term) and its presence the PartialData
    /// `covers_range` gap-fill test. The band GQ is 99, so it never wins a GQ minimum.
    struct FixedCoverage(Option<u32>);
    impl CoverageQuery for FixedCoverage {
        fn min_ref_dp_gq(&self, _sample_idx: u32, _start: u64, _end: u64) -> Option<(u32, u32)> {
            self.0.map(|dp| (dp, 99))
        }
        fn covers_range(&self, _sample_idx: u32, _start: u64, _end: u64) -> bool {
            // For these tests, `rd` presence stands in for band presence: a
            // `Some` min_ref_depth means a band overlaps, so gaps are filled.
            self.0.is_some()
        }
    }

    fn cfg_default() -> TranslateConfig {
        TranslateConfig {
            required_dp: 1,
            revise_genotypes: true,
            min_assumed_allele_frequency: 1e-4,
            top_two_half_calls: false,
            // `true` so the many pre-existing `.ad` assertions below (Task 2) keep
            // exercising the AD-populated path unchanged; the off (production-default)
            // path is exercised by its own dedicated tests further down.
            liftover: true,
        }
    }

    #[test]
    fn record_view_and_sample_call_construct() {
        let rv = RecordView {
            gt: (0, 1),
            allele_map: vec![0, -1],
            lost: vec![false, false],
            is_deletion: vec![false, false],
            pl_full: vec![0, 10, 20],
            pl: Some(vec![0, 10, 20]),
            ad: AlleleDepths { reference: Some(7), alt: vec![Some(1)] },
            primary_alt_ad: Some(1),
            dp: Some(8),
            gq: Some(50),
            qual: None,
            calls_star: false,
            sb: None,
            range: (75138, 75142),
        };
        assert_eq!(rv.gt, (0, 1));
        assert_eq!(rv.allele_map[1], -1);
        assert_eq!(rv.lost, vec![false, false]);
        assert_eq!(rv.pl, Some(vec![0, 10, 20]));
        assert_eq!(rv.primary_alt_ad, Some(1));
        assert!(!rv.calls_star);

        let cov = FixedCoverage(Some(3));
        assert_eq!(cov.min_ref_dp_gq(0, 75138, 75142), Some((3, 99)));

        let call = SampleCall {
            gt: (Some(0), Some(0)),
            rnc: ['.', '.'],
            dp: Some(8),
            gq: Some(50),
            ad: Some(vec![Some(7), Some(1)]),
            pl: None,
            sb: None,
            provenance: crate::provenance::MAIN_CALL,
            half_call: false,
        };
        assert_eq!(call.gt, (Some(0), Some(0)));
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
    }

    // (a) PartialData: observation strictly inside the site and no coverage band
    // to fill the gaps -> ['P','P'], (None,None), prov PARTIAL_DATA.
    #[test]
    fn finalize_partial_data_when_obs_short_and_no_coverage() {
        let site = UnifiedSite::test_site(75138, 75142, b"CTTT", &[b"C".to_vec()]);
        let mut sg = SampleGenotype::new(
            "S1".into(),
            [Some(0), Some(1)],
            Some(8),
            Some(50),
            None,
        );
        sg.obs_range = Some((75139, 75141)); // strictly inside -> gap not covered
        let cov = FixedCoverage(None); // no band -> covers_range false
        let call = finalize_call(&sg, &site, &cov, 0, &cfg_default(), None, None);
        assert_eq!(call.rnc, ['P', 'P']);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.provenance, crate::provenance::PARTIAL_DATA);
    }

    // (b) GATE-ONLY (Phase 2): finalize NO LONGER revises a same-position lost het to
    // 0/0 — that round-down moved PRE-SPLIT to revise_record_working (covered by
    // `revise_record_low_conf_lost_rounds_to_homref` + the translate-level
    // `translate_genotypes_low_conf_lost_revises_out_to_homref`). Handed this input
    // directly, gate-only finalize takes the lost half-call branch (the callable REF
    // allele has AD[0]=5 >= required_dp), NOT a 0/0 revise.
    #[test]
    fn finalize_lost_het_gate_only_half_call() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let mut sg = SampleGenotype::with_ad_rnc(
            "S1".into(),
            [Some(0), Some(1)],
            Some(8),
            Some(50),
            Some(vec![12, 0, 40]),
            Some(vec![5]), // AD[0]=5 (REF), no ALT entry
            ['.', 'L'],    // one same-position lost allele
        );
        sg.obs_range = Some((100, 101)); // spans the site
        let cov = FixedCoverage(None); // rd None -> term-2 passes
        let call = finalize_call(&sg, &site, &cov, 0, &cfg_default(), None, None);
        assert_ne!(call.gt, (Some(0), Some(0)), "gate-only finalize must NOT revise to 0/0");
        assert_eq!(call.provenance, crate::provenance::LOST_HALFCALL);
        // C++ reaches this via the single-record full-diploid fill (call_mode==2), which
        // leaves half_call=false; the old Rust code wrongly set it true (translate.rs:523).
        assert!(!call.half_call);
    }

    // Spanning-lost counterpart of the test above (translate.rs:406-459, branch_reason
    // '-'): same gate-only-halfcall shape, RNC one slot spanning-lost. C++ reaches this
    // via the same single-record full-diploid fill (call_mode==2) -> half_call=false, not
    // the old Rust literal `true` at translate.rs:456. No prior unit test exercised this
    // branch directly through finalize_call.
    #[test]
    fn finalize_spanning_lost_halfcall_is_not_half_call_flag() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let mut sg = SampleGenotype::with_ad_rnc(
            "S1".into(),
            [Some(0), Some(1)],
            Some(8),
            Some(50),
            Some(vec![12, 0, 40]),
            Some(vec![5]), // AD[0]=5 (REF), no ALT entry
            ['-', '.'],    // one spanning-lost allele
        );
        sg.obs_range = Some((100, 101)); // spans the site
        let cov = FixedCoverage(None); // rd None -> term-2 passes
        let call = finalize_call(&sg, &site, &cov, 0, &cfg_default(), None, None);
        assert_eq!(call.provenance, crate::provenance::LOST_HALFCALL);
        assert!(!call.half_call, "C++ call_mode==2 leaves half_call=false for the spanning-lost fill");
        // REF (AD[0]=5) passes the depth gate; the ALT slot has no AD entry so it fails
        // and is dropped ('D'), NOT labeled with the incoming '-' branch_reason (that
        // label only applies to a slot that was ALREADY missing on entry to the gate).
        assert_eq!(call.gt, (None, Some(0)));
        assert_eq!(call.rnc, ['D', '.']);
    }

    // (b'') Gate-B regression guard. A pre-split-revised lost SURVIVOR reaches finalize
    // with the REVISED working GT (lost allele = 0xFF, slots normalized so REF lands in
    // slot 1) but a record-based rnc -> gt=[None,Some(0)], rnc=['.','L']. The old
    // callable-allele rebuild found no (rnc!='L' && is_some) slot and collapsed it to
    // ./. (LL) -- the +13k Gate-B regression. The gate-only fill_allele gate now gates
    // the working GT directly: REF kept, the 0xFF slot labeled 'L' -> REF half-call.
    #[test]
    fn finalize_revised_lost_survivor_not_collapsed_to_nocall() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let mut sg = SampleGenotype::with_ad_rnc(
            "S1".into(),
            [None, Some(0)], // revised working GT: REF in slot 1, lost slot 0 -> None
            Some(8),
            Some(50),
            Some(vec![12, 0, 40]),
            Some(vec![5]), // AD[0]=5 (REF) >= required_dp
            ['.', 'L'],    // record-based rnc (misaligned with the reordered revised gt)
        );
        sg.obs_range = Some((100, 101));
        let cov = FixedCoverage(None);
        let call = finalize_call(&sg, &site, &cov, 0, &cfg_default(), None, None);
        assert_eq!(call.gt, (None, Some(0)), "REF half-call, NOT ./. (the Gate-B regression)");
        assert!(!call.half_call, "call_mode==2 lost-allele fill: C++ leaves half_call=false");
    }

    // (c) Clean main-path 0/1: no lost/overlap, both alleles have AD >= required_dp,
    // rd None -> kept as 0/1 via MAIN_CALL.
    #[test]
    fn finalize_clean_main_call_het() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let mut sg = SampleGenotype::with_ad_rnc(
            "S1".into(),
            [Some(0), Some(1)],
            Some(10),
            Some(50),
            None,
            Some(vec![5, 5]),
            ['.', '.'],
        );
        sg.obs_range = Some((100, 101));
        let cov = FixedCoverage(None);
        let call = finalize_call(&sg, &site, &cov, 0, &cfg_default(), None, None);
        assert_eq!(call.gt, (Some(0), Some(1)));
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
    }

    // ------------------------------------------------------------------
    // Unit tests for the helper fns moved here from the genotyper. (The
    // `gate_and_rnc`/`rnc_from_gt` RNC outputs are now `[char; 2]` instead of a
    // packed u16; assertions adapted accordingly.)
    // ------------------------------------------------------------------

    // ==================================================================
    // translate_genotypes characterization tests (Stage 3). Each builds a
    // Vec<RecordView> for ONE (site,sample) and asserts the SampleCall, with the
    // expected output read off the current loader -> finalize_call flow. NB:
    // finalize_call rewrites structural RNC for the no-call branches: a ['U','U']
    // (UU) and a ['O','O'] (OO, count==2 -> NOT the overlap-half-call branch)
    // sample both collapse to gt (None,None) with RNC ['D','D'] because the per-
    // allele depth filter no-calls both missing slots. The single-usable ['O','.']
    // (count==1) DOES hit the overlap-half-call branch and survives as ./X.
    // ==================================================================

    /// Build a RecordView with the structural fields these tests exercise.
    /// `primary_alt_ad` is derived as the first present `Some` in `alt`, which for
    /// these single-mapped-ALT records equals the loader's obs[0] alt depth (obs[0]
    /// is the mapped ALT obs); the dedicated multi-obs quirk test uses a literal.
    /// `lost` is derived from `allele_map` (`allele_map[k] < 0` for k>=1, REF false):
    /// in these synthetic records every unmapped GT-referenced allele is a genuine
    /// lost allele, so this preserves the OLD allele_map==lost semantics for them.
    /// (The no-obs-vs-lost distinction the fix introduces is exercised by the
    /// dedicated literal-based regression tests, not via this helper.)
    #[allow(clippy::too_many_arguments)]
    fn rv(
        gt: (u8, u8),
        allele_map: Vec<i32>,
        is_deletion: Vec<bool>,
        ref_ad: Option<u32>,
        alt: Vec<Option<u32>>,
        gq: Option<u32>,
        calls_star: bool,
        range: (u64, u64),
    ) -> RecordView {
        let primary_alt_ad = alt.iter().find_map(|d| *d);
        let lost: Vec<bool> = allele_map
            .iter()
            .enumerate()
            .map(|(k, &m)| k > 0 && m < 0)
            .collect();
        RecordView {
            gt,
            allele_map,
            lost,
            is_deletion,
            pl_full: Vec::new(),
            pl: None,
            ad: AlleleDepths { reference: ref_ad, alt },
            primary_alt_ad,
            dp: Some(8),
            gq,
            qual: None,
            calls_star,
            sb: None,
            range,
        }
    }

    // ==================================================================
    // translate_monoallelic — the dedicated monoallelic path (port of C++
    // fill_monoallelic). Per-allele depth ONLY (no rd term); REF/lost slots
    // -> MonoallelicSite '1'; a 0/1 carrier with ALT depth -> '1.' half-call.
    // ==================================================================

    #[test]
    fn mono_carrier_calls_alt_masks_ref() {
        // 0/1 carrier, mono ALT (->unified 1) depth ok -> REF slot '1', ALT slot called -> '1.'.
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let rec = rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(5)], Some(50), false, (100, 101));
        let cov = FixedCoverage(None);
        let call = translate_monoallelic(&[rec], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, Some(1)));
        assert_eq!(call.rnc, ['1', '.']);
        assert_eq!(call.provenance, crate::provenance::MAIN_MONOALLELIC);
        assert!(call.half_call);
    }

    #[test]
    fn mono_carrier_alt_depth_fail_is_d() {
        // 0/1 carrier, ALT depth 0 < required_dp -> ALT slot 'D' (InsufficientDepth), REF '1'.
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let rec = rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(0)], Some(50), false, (100, 101));
        let cov = FixedCoverage(None);
        let call = translate_monoallelic(&[rec], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['1', 'D']);
    }

    #[test]
    fn mono_hom_alt_carrier_both_called() {
        // 1/1 of the mono ALT -> both slots called.
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let rec = rv((1, 1), vec![0, 1], vec![false, false], Some(0), vec![Some(9)], Some(50), false, (100, 101));
        let cov = FixedCoverage(None);
        let call = translate_monoallelic(&[rec], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(1), Some(1)));
        assert_eq!(call.rnc, ['.', '.']);
    }

    #[test]
    fn mono_homalt_low_freq_carrier_revises_to_half_call() {
        // Real 125516 carrier: 1/1 of a low-freq (af=0.0002) mono ALT, weak PL ([134,10,0]).
        // C++ revises hom-alt mono carriers (1/1 -> 0/1) -> ./A. Rust's mono path must too
        // (it used raw 1/1 -> A/A). RED today (A/A); GREEN after wiring revise.
        let mut site = UnifiedSite::test_site(125516, 125525, b"AAAAGAAAG", &[b"A".to_vec()]);
        site.monoallelic = true;
        site.allele_frequencies = vec![0.0002];
        let rec = RecordView {
            gt: (1, 1), allele_map: vec![0, 1], lost: vec![false, false],
            is_deletion: vec![false, true], pl_full: vec![], pl: Some(vec![134, 10, 0]),
            ad: AlleleDepths { reference: Some(0), alt: vec![Some(3)] },
            primary_alt_ad: Some(3), dp: Some(3), gq: Some(10), calls_star: false, sb: None, range: (125516, 125525),
            qual: None,
        };
        let cov = FixedCoverage(None);
        let call = translate_monoallelic(&[rec], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, Some(1))); // ./A
        assert_eq!(call.rnc, ['1', '.']);
    }

    #[test]
    fn mono_two_carriers_overlapping() {
        // Two records both calling the mono ALT -> OverlappingVariants.
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let r1 = rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(5)], Some(50), false, (100, 101));
        let r2 = rv((0, 1), vec![0, 1], vec![false, false], Some(4), vec![Some(4)], Some(40), false, (100, 101));
        let cov = FixedCoverage(None);
        let call = translate_monoallelic(&[r1, r2], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['O', 'O']);
    }

    #[test]
    fn mono_no_carrier_is_mono_nocall() {
        // The sample's record does NOT carry the mono ALT (allele 1 is lost) -> MonoallelicSite.
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let rec = rv((0, 1), vec![0, -1], vec![false, false], Some(5), vec![Some(5)], Some(50), false, (100, 101));
        let cov = FixedCoverage(None);
        let call = translate_monoallelic(&[rec], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['1', '1']);
    }

    #[test]
    fn mono_unmapped_slot_allele_is_mono() {
        // Carrier gt=1/2: allele 1 -> unified 1 (called), allele 2 lost (map -1) -> MonoallelicSite.
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let rec = rv((1, 2), vec![0, 1, -1], vec![false, false, false], Some(0), vec![Some(7), None], Some(50), false, (100, 101));
        let cov = FixedCoverage(None);
        let call = translate_monoallelic(&[rec], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(1), None));
        assert_eq!(call.rnc, ['.', '1']);
    }

    // (a) Empty non00 (all records 0/0) -> hom-ref. Two 0/0 records spanning the
    // site, REF depth >= required_dp -> finalize keeps 0/0 via MAIN_CALL.
    #[test]
    fn translate_genotypes_empty_non00_homref() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let records = vec![
            rv((0, 0), vec![0, -1], vec![false, false], Some(5), vec![None], Some(50), false, (100, 101)),
            rv((0, 0), vec![0, -1], vec![false, false], Some(6), vec![None], Some(50), false, (99, 101)),
        ];
        let cov = FixedCoverage(Some(3)); // band present -> gaps filled, rd passes
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(0), Some(0)));
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
        assert!(!call.half_call);
    }

    // records_00 min_ref_depth fold (C++ genotyper.cc:395-397 update_min_ref_depth(records_00)).
    // Two hom-ref records over one site: a WIDE one with ref_ad=28 and the site's OWN one with
    // ref_ad=0, NO ref band (FixedCoverage(None)). C++ mins AD[0] across records_00 -> min(28,0)=0
    // -> rd=0 < required_dp=1 -> DD. Before the fix Rust's rd = coverage only = None -> passes -> 0/0.
    // Ground truth: sample 1785 @ 350101 (wide 350098 AD[0]=28 + site 350102 AD[0]=0).
    #[test]
    fn translate_genotypes_records00_zero_ref_forces_dd() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let records = vec![
            rv((0, 0), vec![0, -1], vec![false, false], Some(28), vec![None], Some(50), false, (90, 105)),
            rv((0, 0), vec![0, -1], vec![false, false], Some(0), vec![None], Some(50), false, (100, 101)),
        ];
        let cov = FixedCoverage(None); // no ref band: rd must come from records_00
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None), "records_00 AD[0]=0 -> rd=0 -> DD, not 0/0");
        assert_eq!(call.rnc, ['D', 'D']);
    }

    // Guard: records_00 all >= required_dp AND no ref band -> records_00 SUPPLIES rd -> 0/0
    // (the records_00 min contributes positively too, faithful to C++).
    #[test]
    fn translate_genotypes_records00_supplies_rd_homref() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let records = vec![
            rv((0, 0), vec![0, -1], vec![false, false], Some(7), vec![None], Some(50), false, (90, 105)),
            rv((0, 0), vec![0, -1], vec![false, false], Some(4), vec![None], Some(50), false, (100, 101)),
        ];
        let cov = FixedCoverage(None);
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(0), Some(0)), "min(7,4)=4 >= 1 -> 0/0");
        assert_eq!(call.rnc, ['.', '.']);
    }

    #[test]
    fn min_opt_combines_like_cpp_min_ref_depth() {
        assert_eq!(min_opt(Some(3), Some(0)), Some(0));
        assert_eq!(min_opt(Some(3), Some(5)), Some(3));
        assert_eq!(min_opt(Some(4), None), Some(4));
        assert_eq!(min_opt(None, Some(2)), Some(2));
        assert_eq!(min_opt(None, None), None);
    }

    // (b) Exactly one non-0/0 record among several (call_mode=2 branch): one 0/0 +
    // one het 0/1 whose ALT maps to unified idx 1 -> clean 0/1 via MAIN_CALL.
    #[test]
    fn translate_genotypes_single_non00_call_mode2() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let records = vec![
            rv((0, 0), vec![0, -1], vec![false, false], Some(4), vec![None], Some(40), false, (98, 101)),
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 101)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(0), Some(1)));
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
    }

    // (b') A single total record (records.len()==1) goes through the single-record
    // branch and yields the same full-diploid 0/1 call.
    #[test]
    fn translate_genotypes_single_record_full_diploid() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let records = vec![rv(
            (0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 101),
        )];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(0), Some(1)));
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
    }

    // Regression: at the single-call arm C++ combines SB over ALL overlapping records
    // (all_records -- genotyper_utils.h:957); an overlapping sibling record makes the
    // positional combine ambiguous (>=2 contributors) -> combi:missing -> SB censored.
    // PL, by contrast, stays scoped to the called record (combining PL over all records
    // over-censors vs C++, so it is intentionally NOT changed) and survives here. The
    // genotype is unchanged either way (GT-invariant: the gate reads raw sample_gt.ad).
    #[test]
    fn translate_genotypes_single_call_censors_sb_but_not_pl_over_sibling_record() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        // Called 0/1 record (the only non-0/0 -> single-call arm) carrying SB + a 0-anchored PL.
        let mut called = rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 101));
        called.sb = Some([1, 2, 3, 4]);
        called.pl = Some(vec![0, 10, 20]);
        // Overlapping 0/0 sibling record, also carrying SB -> a second SB contributor.
        let mut sibling = rv((0, 0), vec![0, 1], vec![false, false], Some(5), vec![Some(0)], Some(50), false, (100, 101));
        sibling.sb = Some([5, 6, 7, 8]);
        sibling.pl = Some(vec![0, 5, 15]);
        let records = vec![called, sibling];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(0), Some(1)), "genotype must be unchanged (GT-invariant)");
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(call.sb, None, "SB censored: 2 overlapping records contribute -> combi:missing");
        assert_eq!(
            call.pl,
            Some(vec![Some(0), Some(10), Some(20)]),
            "PL scoped to the called record -> survives (records_all over-censors PL vs C++)"
        );
    }

    // Regression: 0/0 arm. A hom-ref sample whose variant record spans LESS than the site has a
    // reference band filling the gap; C++'s all_records includes it, pushing PL[0]=0 to slot 0 ->
    // with the record's own slot-0 push, slot 0 has 2 contributors -> multi -> PL censored. Rust
    // reconstructs the ref-band contributor from !obs_spans_site. GT stays 0/0 (output-only).
    #[test]
    fn translate_genotypes_homref_refband_censors_pl_when_record_narrower_than_site() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"CT".to_vec()]);
        let cov = FixedCoverage(Some(3)); // ref band present -> fills the gap, min_ref_depth Some
        // Record narrower than the site (span [100,101) vs site [100,102)) -> ref band fills [101,102).
        let mut narrow = rv((0, 0), vec![0, 1], vec![false, false], Some(5), vec![Some(0)], Some(50), false, (100, 101));
        narrow.pl = Some(vec![0, 10, 20]);
        let call = translate_genotypes(&[narrow], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(0), Some(0)), "genotype unchanged (GT-invariant)");
        assert_eq!(call.pl, None, "ref band injects slot-0 contributor -> multi -> PL censored");

        // Same record but spanning the FULL site -> no ref band in the site -> single slot-0
        // contributor -> PL survives (C++ emits it too).
        let mut full = rv((0, 0), vec![0, 1], vec![false, false], Some(5), vec![Some(0)], Some(50), false, (100, 102));
        full.pl = Some(vec![0, 10, 20]);
        let call2 = translate_genotypes(&[full], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call2.gt, (Some(0), Some(0)), "genotype unchanged");
        assert_eq!(call2.pl, Some(vec![Some(0), Some(10), Some(20)]), "no ref band -> PL survives");
    }

    // Regression: a record whose INPUT GT is missing (./.) with no depth is a no-call. C++ marks
    // it InputNonCalled ('I','I') via fill_allele's default, NOT InsufficientDepth ('D','D').
    // GT-invariant: still a no-call; only the RNC reason differs.
    #[test]
    fn translate_genotypes_missing_input_gt_is_input_non_called() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let mut rec = rv((0xFF, 0xFF), vec![0, 1], vec![false, false], None, vec![None], None, false, (100, 101));
        rec.dp = None; // no depth -> reaches the total-DP gate (like a ./. source record)
        let cov = FixedCoverage(None);
        let call = translate_genotypes(&[rec], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None), "still a no-call (GT-invariant)");
        assert_eq!(call.rnc, ['I', 'I'], "missing input -> InputNonCalled, not 'D'");
        assert_eq!(call.provenance, crate::provenance::TOTAL_DP_GATE);
    }

    // Task 6: with a trace attached, translate_genotypes records an `Inputs` stage and
    // a `Final` stage whose provenance matches the returned call. With `None` the path
    // is byte-identical (covered by every other test passing unchanged).
    #[test]
    fn trace_captures_final_and_inputs() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let records = vec![rv(
            (0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 101),
        )];
        let cov = FixedCoverage(Some(3));
        let mut trace = crate::trace::GenotypeTrace::new(100, 0);
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), Some(&mut trace));
        assert!(trace.stages.iter().any(|s| matches!(s, crate::trace::TraceStage::Inputs { .. })));
        let final_prov = trace.stages.iter().find_map(|s| match s {
            crate::trace::TraceStage::Final { provenance, .. } => Some(*provenance),
            _ => None,
        });
        assert_eq!(final_prov, Some(call.provenance));
    }

    // (c) 2+ non00 records with DISJOINT ranges -> structural UU; finalize now preserves
    // the true RNC verbatim (gt stays (None,None) -- the bail never had a callable slot).
    #[test]
    fn translate_genotypes_disjoint_ranges_unphased() {
        // Site spans both records so PartialData does not fire (obs_range covers it).
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 101)),
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (200, 201)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['U', 'U'], "true UnphasedVariants RNC, not the generic-path 'D' rewrite");
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
        assert!(!call.half_call);
    }

    // (d) 2+ non00 overlapping records, NO usable half-call -> structural OO. A
    // multi-ALT (1/2) record clears all half-calls; finalize now preserves the true
    // OverlappingVariants RNC verbatim instead of collapsing it to ['D','D'].
    #[test]
    fn translate_genotypes_no_usable_overlapping() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec()]);
        let records = vec![
            // 1/2: both alleles ALT -> has_multi_alt_record -> clears usable.
            rv((1, 2), vec![0, 1, 2], vec![false, false, false], Some(5), vec![Some(3), Some(2)], Some(50), false, (100, 102)),
            rv((0, 1), vec![0, 1, -1], vec![false, false, false], Some(5), vec![Some(3), None], Some(40), false, (100, 102)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['O', 'O'], "true OverlappingVariants RNC (count 2), not the generic-path 'D' rewrite");
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
        assert!(!call.half_call);
    }

    // dp/gq neutrality (review fix): the ['U','U'] and ['O','O'] early returns in
    // finalize_call sit BEFORE the TOTAL_DP_GATE check, so on their own they'd emit
    // `dp: sample_gt.dp, gq: sample_gt.gq` even when the sample is BELOW required_dp --
    // whereas pre-fix, falling through to that gate would have produced
    // `dp: Some(dp_val), gq: None`. These two direct-finalize_call tests drive dp below
    // required_dp and confirm dp_gq_for_total_dp_gate reproduces the gate's values
    // while still preserving the true rnc/gt (only rnc/half_call are meant to change).
    #[test]
    fn finalize_unphased_bail_matches_total_dp_gate_when_below_required_dp() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let sg = SampleGenotype::with_ad_rnc(
            "S1".into(),
            [None, None],
            None, // dp below required_dp (None -> unwrap_or(0) -> 0 < 1)
            Some(30),
            None,
            None,
            ['U', 'U'],
        );
        let cov = FixedCoverage(None);
        let cfg = TranslateConfig { required_dp: 1, ..cfg_default() };
        let call = finalize_call(&sg, &site, &cov, 0, &cfg, None, None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['U', 'U'], "true UnphasedVariants RNC preserved even in the DP-gate window");
        assert_eq!(call.dp, Some(0), "must match TOTAL_DP_GATE's dp (Some(dp_val)), not raw sample_gt.dp");
        assert_eq!(call.gq, None, "must match TOTAL_DP_GATE's gq (None), not raw sample_gt.gq");
        assert!(!call.half_call);
    }

    #[test]
    fn finalize_overlapping_bail_matches_total_dp_gate_when_below_required_dp() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let sg = SampleGenotype::with_ad_rnc(
            "S1".into(),
            [None, None],
            Some(0), // dp below required_dp
            Some(30),
            None,
            None,
            ['O', 'O'],
        );
        let cov = FixedCoverage(None);
        let cfg = TranslateConfig { required_dp: 1, ..cfg_default() };
        let call = finalize_call(&sg, &site, &cov, 0, &cfg, None, None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['O', 'O'], "true OverlappingVariants RNC preserved even in the DP-gate window");
        assert_eq!(call.dp, Some(0), "must match TOTAL_DP_GATE's dp (Some(dp_val)), not raw sample_gt.dp");
        assert_eq!(call.gq, None, "must match TOTAL_DP_GATE's gq (None), not raw sample_gt.gq");
        assert!(!call.half_call);
    }

    // F2: C++ `default_type:zero` fills EVERY covered sample's AD, so a bare `./.`
    // (no AD/MIN_DP at all) reaching the total-DP gate must emit a zero-filled
    // full-R AD, not `None`. Only for a sample that reached the gate WITH a variant
    // observation (`obs_range.is_some()`) -- the defensive no-observation
    // SampleGenotype that `translate_genotypes` builds for an empty records slice
    // (the in-file proxy for a genuinely no-coverage/M,M sample, which never reaches
    // `finalize_call` in production) must stay `ad: None`, part (c) below.
    #[test]
    fn dp_gate_zero_fills_ad_under_liftover() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let cfg = TranslateConfig { required_dp: 1, ..cfg_default() };

        // (a) band-free: FixedCoverage(None) -> min_ref_depth None -> zero-fill [0, 0].
        let mut sg = SampleGenotype::new("S1".into(), [None, None], Some(0), None, None);
        sg.obs_range = Some((100, 101)); // spans the site -> not PartialData
        let cov = FixedCoverage(None);
        let call = finalize_call(&sg, &site, &cov, 0, &cfg, None, None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['D', 'D']);
        assert_eq!(call.provenance, crate::provenance::TOTAL_DP_GATE);
        assert_eq!(call.ad, Some(vec![Some(0), Some(0)]));

        // (b) overlapping ref band: FixedCoverage(Some(k)) -> min_ref_depth Some(k)
        // fills slot 0 (the AD NOT_FOUND -> MIN_DP fallback), not a hard 0.
        let cov_band = FixedCoverage(Some(7));
        let call_band = finalize_call(&sg, &site, &cov_band, 0, &cfg, None, None);
        assert_eq!(call_band.ad, Some(vec![Some(7), Some(0)]));

        // (c) genuinely no observation (obs_range None, as the empty-records defensive
        // SampleGenotype has it) -> the new zero-fill must NOT fire; ad stays None
        // exactly as before this fix.
        let sg_no_obs = SampleGenotype::new("S1".into(), [None, None], None, None, None);
        let call_no_obs = finalize_call(&sg_no_obs, &site, &cov, 0, &cfg, None, None);
        assert_eq!(call_no_obs.ad, None);
        assert_eq!(call_no_obs.provenance, crate::provenance::TOTAL_DP_GATE);
    }

    // (e) Exactly ONE usable half-call -> ./X with RNC ['O','.'] (OVERLAP_HALFCALL).
    // rec1 maps its ALT (usable); rec2's ALT is lost (not usable). Neither is '*'.
    #[test]
    fn translate_genotypes_one_usable_halfcall() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 102)),
            // ALT lost (allele_map[1] = -1) -> contributes no usable half-call.
            rv((0, 1), vec![0, -1], vec![false, false], Some(4), vec![None], Some(30), false, (100, 102)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, Some(1)));
        assert_eq!(call.rnc, ['O', '.']);
        assert_eq!(call.provenance, crate::provenance::OVERLAP_HALFCALL);
        assert!(call.half_call);
    }

    // (f) THREE usable half-calls with top_two_half_calls=false -> top-1 + OverlappingVariants
    // (C++ genotyper.cc:509: combine only when size==2, or top_two && size>2). Three
    // separate 0/X records each map one distinct unified ALT; with no QUAL the ranking keeps record order.
    // This is the chr22 STR over-resolve family (Rust previously built the top-2 compound het).
    #[test]
    fn translate_genotypes_three_usable_no_top_two_half_calls() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec(), b"T".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(9)], Some(60), false, (100, 102)),
            rv((0, 1), vec![0, 2], vec![false, false], Some(5), vec![Some(8)], Some(50), false, (100, 102)),
            rv((0, 1), vec![0, 3], vec![false, false], Some(5), vec![Some(7)], Some(40), false, (100, 102)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, Some(1)), "top-1 allele (unified 1) on one hap, other no-call");
        assert_eq!(call.rnc, ['O', '.'], "other haplotype is OverlappingVariants");
        assert_eq!(call.provenance, crate::provenance::OVERLAP_HALFCALL);
        assert!(call.half_call);
    }

    // (i) THREE usable half-calls: C++ keeps the record with the highest input QUAL
    // (genotyper.cc:519-538), whatever its PL-derived AQ. A production sample @ chr21:10,446,741:
    // QUAL 65.6/60.0/145.1 vs AQ 0/31/22 -> GLnexus ./1, an AQ rank ./3.
    #[test]
    fn translate_genotypes_three_usable_ranks_by_qual_not_aq() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec(), b"T".to_vec()]);
        let mut biallelic = rv((0, 1), vec![0, 2], vec![false, false], Some(5), vec![Some(8)], Some(60), false, (100, 102));
        biallelic.qual = Some(65.6); // empty pl_full -> AQ 0
        let mut highest_aq = rv((0, 1), vec![0, 3], vec![false, false], Some(5), vec![Some(7)], Some(60), false, (100, 102));
        highest_aq.pl_full = vec![31, 0, 31];
        highest_aq.qual = Some(60.0);
        let mut highest_qual = rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(9)], Some(60), false, (100, 102));
        highest_qual.pl_full = vec![22, 0, 22];
        highest_qual.qual = Some(145.1);
        let records = vec![biallelic, highest_aq, highest_qual];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, Some(1)), "highest-QUAL record (unified 1), not highest AQ (unified 3)");
        assert_eq!(call.rnc, ['O', '.']);
        assert_eq!(call.provenance, crate::provenance::OVERLAP_HALFCALL);
        assert!(call.half_call);
    }

    // (i') Equal QUAL falls back to record order (C++'s second sort key, the insertion index),
    // even when the later record has the higher AQ.
    #[test]
    fn translate_genotypes_three_usable_qual_tie_keeps_record_order() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec(), b"T".to_vec()]);
        let mut first = rv((0, 1), vec![0, 2], vec![false, false], Some(5), vec![Some(8)], Some(60), false, (100, 102));
        first.qual = Some(50.0);
        let mut second = rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(9)], Some(60), false, (100, 102));
        second.pl_full = vec![40, 0, 40];
        second.qual = Some(50.0);
        let mut third = rv((0, 1), vec![0, 3], vec![false, false], Some(5), vec![Some(7)], Some(60), false, (100, 102));
        third.qual = Some(10.0);
        let records = vec![first, second, third];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, Some(2)), "tied QUAL keeps the first record (unified 2)");
        assert_eq!(call.rnc, ['O', '.']);
    }

    // (g) THREE usable half-calls WITH top_two_half_calls=true -> top-2 compound het
    // (C++:509 second clause). Same fixture as (f), only the config flag flips.
    #[test]
    fn translate_genotypes_three_usable_top_two_half_calls() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec(), b"T".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(9)], Some(60), false, (100, 102)),
            rv((0, 1), vec![0, 2], vec![false, false], Some(5), vec![Some(8)], Some(50), false, (100, 102)),
            rv((0, 1), vec![0, 3], vec![false, false], Some(5), vec![Some(7)], Some(40), false, (100, 102)),
        ];
        let cov = FixedCoverage(Some(3));
        let cfg = TranslateConfig { top_two_half_calls: true, ..cfg_default() };
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg, None);
        assert_eq!(call.gt, (Some(1), Some(2)), "top-2 compound het of the first two records (no QUAL: record order)");
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
    }

    // (h) EXACTLY TWO usable half-calls -> top-2 compound het regardless of top_two_half_calls
    // (C++:509 first clause). Guards against over-correcting the size==2 case.
    #[test]
    fn translate_genotypes_two_usable_compound_unchanged() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(9)], Some(60), false, (100, 102)),
            rv((0, 1), vec![0, 2], vec![false, false], Some(5), vec![Some(8)], Some(50), false, (100, 102)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(1), Some(2)));
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
    }

    // (h') TWO usable half-calls where the top-QUAL record has no reads (DP 0, AD 0,0) and the
    // other is a supported deletion: C++ gates each slot on its own record's AD
    // (genotyper.cc:597-612) -> ./1 with RNC D. on the empty slot. A whole-genotype gate on the
    // top record's DP no-called both slots (prod R5 chr21:41,931,926, 89 samples).
    #[test]
    fn translate_genotypes_two_usable_zero_read_top_record_keeps_other_allele() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec()]);
        let mut empty = rv((0, 1), vec![0, 2], vec![false, false], Some(0), vec![Some(0)], Some(0), false, (100, 102));
        empty.dp = Some(0);
        empty.qual = Some(80.0);
        let mut deletion = rv((0, 1), vec![0, 1], vec![false, false], Some(10), vec![Some(10)], Some(99), false, (100, 102));
        deletion.dp = Some(20);
        deletion.qual = Some(40.0);
        let records = vec![empty, deletion];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, Some(1)), "the deletion survives its own depth gate");
        assert_eq!(call.rnc, ['D', '.']);
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
        assert!(call.half_call);
    }

    // (e') Overlap half-call ALT depth comes from the USABLE record-allele's OWN `ad.alt`,
    // matching C++ fill_allele's `depth.get(usable_al)` — NOT obs[0]'s `primary_alt_ad`.
    // rec_usable is a multi-obs `0/2` record whose obs[0] is the LOST ALT idx 1 (alt_ad=0)
    // while the USABLE mapped ALT idx 2 (-> unified 1) has its OWN depth 5. The old loader
    // approximation used obs[0]'s 0, so the ./X call's term-1 gate FAILED -> the called slot
    // was no-called 'D' (gt (None,None)) = the O.->OD family. The fix reads ad.alt[usable-1]=5
    // >= required_dp -> the C deletion is called (./1). Ground truth: site 94881 sample 257.
    #[test]
    fn overlap_halfcall_gates_usable_allele_own_depth() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec()]);
        // rec_usable: GT 0/2; allele_map = [REF->0, alt1 LOST->-1, alt2->unified1].
        // ad.alt = [0 (lost alt1), 5 (usable alt2)]; primary_alt_ad = obs[0] = lost
        // alt1's depth 0 (set explicitly, diverges from the usable allele's own 5).
        let rec_usable = RecordView {
            gt: (0, 2),
            allele_map: vec![0, -1, 1],
            lost: vec![false, true, false], // alt1 is a genuine lost-obs allele
            is_deletion: vec![false, false, false],
            pl_full: Vec::new(),
            pl: None,
            ad: AlleleDepths { reference: Some(5), alt: vec![Some(0), Some(5)] },
            primary_alt_ad: Some(0), // record_obs[0].alt_ad = the lost ALT's depth (diverges)
            dp: Some(8),
            gq: Some(50),
            qual: None,
            calls_star: false,
            sb: None,
            range: (100, 102),
        };
        // Second non-0/0 record contributes no usable half-call (ALT lost) -> keeps
        // usable count at exactly 1 so the ./X half-call branch runs.
        let rec_other = rv((0, 1), vec![0, -1], vec![false, false], Some(4), vec![None], Some(30), false, (100, 102));
        let records = vec![rec_usable, rec_other];
        let cov = FixedCoverage(Some(3)); // rd present & sufficient -> term-2 passes
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        // The usable allele's own depth (5) >= required_dp -> the C deletion (unified 1)
        // is called on one hap; the other slot = OverlappingVariants.
        assert!(
            call.gt == (None, Some(1)) || call.gt == (Some(1), None),
            "expected a half-call with the C deletion (unified 1), got {:?}", call.gt
        );
        assert!(!call.rnc.contains(&'D'), "expected no 'D' slot, got {:?}", call.rnc);
        assert_eq!(call.provenance, crate::provenance::OVERLAP_HALFCALL);
        assert!(call.half_call);
    }

    // REGRESSION (Stage-3 parity): rnc_for_gt must mark an allele lost ('L'/'-')
    // ONLY when it has a LOST observation (`lost[a]`), NOT merely because it is
    // unmapped (`allele_map[a] < 0`). A GT-referenced allele with NO observation
    // (allele_map -1 but lost false) gets '.', matching the loader's get_rnc (which
    // keys on lost_allele_info, not allele_map). Conflating them flipped ~2650 cells
    // (old '11'/'1.'/'D.'/'DD' -> new 'LL'/'L.') in the concordance gate.
    fn rv_literal(gt: (u8, u8), allele_map: Vec<i32>, lost: Vec<bool>, is_deletion: Vec<bool>) -> RecordView {
        RecordView {
            gt,
            allele_map,
            lost,
            is_deletion,
            pl_full: Vec::new(),
            pl: None,
            ad: AlleleDepths { reference: Some(5), alt: vec![None, None] },
            primary_alt_ad: None,
            dp: Some(8),
            gq: Some(50),
            qual: None,
            calls_star: false,
            sb: None,
            range: (100, 102),
        }
    }

    #[test]
    fn rnc_for_gt_uses_passed_gt_not_view_gt() {
        // Approach C: rnc must derive reason codes from the PASSED gt (the revised record_gt),
        // not view.gt. A multiallelic record raw gt=(1,2), record-allele 1 = a LOST deletion;
        // revise can round allele 1 away to REF while keeping the record non-0/0 ->
        // revised record_gt=(0,2). The now-called REF slot must read '.' (revised), not the
        // stale '-' from the raw gt (= C++, which mutates rp->gt before the RNC derivation).
        let v = rv_literal((1, 2), vec![0, -1, 2], vec![false, true, false], vec![false, true, false]);
        assert_eq!(rnc_for_gt((1, 2), &v), ['-', '.']); // raw gt: allele 1 = lost deletion
        assert_eq!(rnc_for_gt((0, 2), &v), ['.', '.']); // revised gt: allele 1 rounded to REF
    }

    #[test]
    fn rnc_for_gt_no_obs_allele_is_not_lost() {
        // gt=0/2, allele 2 unmapped (allele_map=-1) but NO lost observation -> '.'. Pass
        // view.gt explicitly (the no-revise case = the old raw semantics).
        let no_obs = rv_literal((0, 2), vec![0, 1, -1], vec![false, false, false], vec![false, false, false]);
        assert_eq!(rnc_for_gt(no_obs.gt, &no_obs), ['.', '.']);
        // Same record but allele 2 HAS a lost observation -> 'L'.
        let lost = rv_literal((0, 2), vec![0, 1, -1], vec![false, false, true], vec![false, false, false]);
        assert_eq!(rnc_for_gt(lost.gt, &lost), ['.', 'L']);
        // Lost spanning-deletion allele -> '-'.
        let del = rv_literal((0, 2), vec![0, 1, -1], vec![false, false, true], vec![false, false, true]);
        assert_eq!(rnc_for_gt(del.gt, &del), ['.', '-']);
    }

    #[test]
    fn rnc_for_gt_missing_slot_is_input_non_called() {
        // C++ fill_allele (genotyper.cc:558) defaults a slot to InputNonCalled ('I') and only
        // overwrites it when the input GT slot has a real allele. So a MISSING input slot (0xFF,
        // the sample was ./. in the source) stays 'I', never '.'.
        let v = rv_literal((0, 2), vec![0, 1, -1], vec![false, false, false], vec![false, false, false]);
        assert_eq!(rnc_for_gt((0xFF, 0xFF), &v), ['I', 'I']); // fully-missing input (./.)
        assert_eq!(rnc_for_gt((0xFF, 1), &v), ['I', '.']);    // one hap missing, the other called
    }

    // (f) TWO usable half-calls -> top-2 het. rec1->unified1 (gq50), rec2->unified2
    // (gq40); both ALT depths present -> finalize keeps 1/2 via MAIN_CALL.
    #[test]
    fn translate_genotypes_two_usable_top2_het() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1, -1], vec![false, false, false], Some(5), vec![Some(3), None], Some(50), false, (100, 102)),
            rv((0, 2), vec![0, -1, 2], vec![false, false, false], Some(5), vec![None, Some(4)], Some(40), false, (100, 102)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(1), Some(2)));
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
        // Stage 2b `force_half_call` fix: this IS the 2-usable compound-het arm, which
        // C++ marks half_call=true on both slots (genotyper.cc:566,579) -- was wrongly
        // `false` before the fix (GT/RNC/provenance unchanged; only half_call flips,
        // which also REF-censors AD and full-censors PL for this arm, matching the CLI).
        assert!(call.half_call);
    }

    // (g) A het `0/*` record whose '*' is the record's LOST ALT (allele_map[1]=-1)
    // contributes NO usable half-call regardless of GQ, so the two real usable
    // half-calls survive as a top-2 het. (Phase 2 removed the STAR_RECORD_GQ_THRESHOLD
    // heuristic; GQ no longer gates half-call counting — see the companion (g').)
    #[test]
    fn translate_genotypes_star_record_lost_alt_not_usable() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1, -1], vec![false, false, false], Some(5), vec![Some(3), None], Some(50), false, (100, 102)),
            rv((0, 2), vec![0, -1, 2], vec![false, false, false], Some(5), vec![None, Some(4)], Some(40), false, (100, 102)),
            // Low-GQ het 0/* (gq 5 < 10): '*' is the record's lost ALT idx 1.
            rv((0, 1), vec![0, -1], vec![false, true], Some(4), vec![None], Some(5), true, (100, 102)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        // Star excluded -> 2 usable -> top-2 het 1/2 (NOT truncated to ./X).
        assert_eq!(call.gt, (Some(1), Some(2)));
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
    }

    // (g') Phase 2 removed the STAR heuristic: a CONFIDENT (gq>=10) het 0/* no longer
    // truncates the usable set to ./X. Same records as (g) but the star record is at
    // gq 15 — with no STAR truncation its lost ALT is still not usable, so the two real
    // usable half-calls survive as a top-2 het 1/2 (identical to the low-GQ case). This
    // characterizes the removed heuristic: GQ no longer gates the half-call count.
    #[test]
    fn translate_genotypes_confident_star_no_longer_truncates() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1, -1], vec![false, false, false], Some(5), vec![Some(3), None], Some(50), false, (100, 102)),
            rv((0, 2), vec![0, -1, 2], vec![false, false, false], Some(5), vec![None, Some(4)], Some(40), false, (100, 102)),
            // Confident het 0/* (gq 15): STAR removed -> no truncation; its lost ALT is
            // still not usable, so it contributes nothing to the count.
            rv((0, 1), vec![0, -1], vec![false, true], Some(4), vec![None], Some(15), true, (100, 102)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(1), Some(2)));
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
        // Stage 2b `force_half_call` fix (see the identical note in
        // `translate_genotypes_two_usable_top2_het`): this is also the 2-usable
        // compound-het arm, so half_call is now true (GT/RNC/provenance unchanged).
        assert!(call.half_call);
    }

    // (f') The 2-usable compound-het arm with both ALT depths under the required-DP gate.
    // The two `..._top2_het` tests above only exercise it with sufficient depth; this pins the
    // sub-threshold corner. Both slots fail their own per-allele gate (C++ fill_allele, no
    // whole-genotype gate), and `force_half_call` must survive that no-call so AD stays
    // REF-censored and PL stays fully censored -- a lost `half_call` would silently un-censor both.
    #[test]
    fn translate_genotypes_two_usable_under_dp_gate_keeps_half_call_censor() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1, -1], vec![false, false, false], Some(5), vec![Some(3), None], Some(50), false, (100, 102)),
            rv((0, 2), vec![0, -1, 2], vec![false, false, false], Some(5), vec![None, Some(4)], Some(40), false, (100, 102)),
        ];
        let cov = FixedCoverage(Some(10));
        // required_dp 10 > both ALT depths (3, 4) -> each slot fails its own gate.
        let cfg = TranslateConfig { required_dp: 10, ..cfg_default() };
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg, None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['D', 'D']);
        assert_eq!(call.provenance, crate::provenance::MAIN_CALL);
        // The corner under test: half_call survives the per-allele no-call...
        assert!(call.half_call);
        // ...so PL is fully censored and AD is REF-censored (slot 0 None, ALT depths kept).
        assert_eq!(call.pl, None);
        assert_eq!(call.ad, Some(vec![None, Some(3), Some(4)]));
    }

    // Lever-B Approach A: a single multi-allelic record raw-gt (1,2)=(*,A) whose revise
    // rounds the lost `*` away (record_gt -> (0,2)=REF,A) must NOT trip the multi-ALT bail.
    // The multi-record loop reads the REVISED record-allele gt (= C++ revise-in-place), so
    // `A` survives as a usable half-call. With the OLD raw-gt read, (1,2) both>0 -> bail ->
    // OverlappingVariants ./.  Ground truth: sample 147 @ 298495 (the O.->DD family).
    #[test]
    fn translate_genotypes_multiallelic_star_revised_to_halfcall() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec()]); // 1 alt -> unified 1
        // rec1: GT (1,2); allele_map [REF->0, `*`->-1 LOST, A->unified 1]; pl_full rounds 1/2->0/2.
        let rec1 = RecordView {
            gt: (1, 2),
            allele_map: vec![0, -1, 1],
            lost: vec![false, true, false],
            is_deletion: vec![false, false, false],
            pl_full: vec![20, 30, 99, 5, 0, 40], // 0/0,0/1,1/1,0/2,1/2,2/2 ; MAP=0/2
            pl: None,
            ad: AlleleDepths { reference: Some(11), alt: vec![Some(0), Some(7)] },
            primary_alt_ad: Some(0),
            dp: Some(11),
            gq: Some(50),
            qual: None,
            calls_star: true,
            sb: None,
            range: (100, 102),
        };
        // rec2: a second non-0/0 record whose ALT is lost -> contributes no usable half-call,
        // keeping the usable count at exactly 1 (the ./X half-call branch).
        let rec2 = rv((0, 1), vec![0, -1], vec![false], Some(4), vec![None], Some(30), false, (100, 102));
        let records = vec![rec1, rec2];
        let cov = FixedCoverage(Some(3)); // rd present & sufficient
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        // The `*` rounded away -> single usable ALT (A -> unified 1) -> ./1 half-call, NOT ./. OO.
        assert!(
            call.gt == (None, Some(1)) || call.gt == (Some(1), None),
            "expected ./1 half-call (the * revised away), got {:?}", call.gt
        );
        assert_ne!(call.gt, (None, None), "must NOT bail to OverlappingVariants ./.");
        assert!(call.half_call);
    }

    // Companion: a genuinely two-ALT record (both mapped, no revise) STILL bails to
    // OverlappingVariants (= C++ `al0>0 && al1>0`). record_gt = raw (1,2) here.
    #[test]
    fn translate_genotypes_two_mapped_alts_still_bails() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec()]);
        let rec1 = rv((1, 2), vec![0, 1, 2], vec![false, false, false], Some(5), vec![Some(3), Some(4)], Some(50), false, (100, 102));
        let rec2 = rv((0, 1), vec![0, -1], vec![false], Some(4), vec![None], Some(30), false, (100, 102));
        let records = vec![rec1, rec2];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None), "two mapped ALTs -> OverlappingVariants ./.");
    }

    // Empty records slice: defensive no-call (no panic). Not a reproduced loader
    // branch (the loader never runs its body for a sample with no observations).
    #[test]
    fn translate_genotypes_empty_records_no_panic() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let cov = FixedCoverage(None);
        let call = translate_genotypes(&[], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None));
    }

    #[test]
    fn test_pack_genotype() {
        // 0/0
        assert_eq!(pack_genotype(&[Some(0), Some(0)]), 0x0000);
        // 0/1
        assert_eq!(pack_genotype(&[Some(0), Some(1)]), 0x0100);
        // 1/1
        assert_eq!(pack_genotype(&[Some(1), Some(1)]), 0x0101);
        // ./.
        assert_eq!(pack_genotype(&[None, None]), 0xFFFF);
        // ./1
        assert_eq!(pack_genotype(&[None, Some(1)]), 0x01FF);
    }

    #[test]
    fn test_diploid_gt_alleles() {
        // Standard VCF order: 0/0=0, 0/1=1, 1/1=2, 0/2=3, 1/2=4, 2/2=5
        assert_eq!(diploid::gt_alleles(0), (0, 0)); // 0/0
        assert_eq!(diploid::gt_alleles(1), (0, 1)); // 0/1
        assert_eq!(diploid::gt_alleles(2), (1, 1)); // 1/1
        assert_eq!(diploid::gt_alleles(3), (0, 2)); // 0/2
        assert_eq!(diploid::gt_alleles(4), (1, 2)); // 1/2
        assert_eq!(diploid::gt_alleles(5), (2, 2)); // 2/2
    }

    #[test]
    fn test_diploid_num_genotypes() {
        assert_eq!(diploid::num_genotypes(2), 3); // 0/0, 0/1, 1/1
        assert_eq!(diploid::num_genotypes(3), 6); // add 0/2, 1/2, 2/2
        assert_eq!(diploid::num_genotypes(4), 10);
    }

    #[test]
    fn test_has_allele_depth_absent_ad_fails() {
        // C++ treats absent AD as depth 0 -> gate fails (no DP fallback).
        assert!(!has_allele_depth(1, None, 1));
        let ad = vec![5u32]; // only REF entry present; alt index 1 absent
        assert!(!has_allele_depth(1, Some(&ad), 1));
        // Present and sufficient.
        let ad2 = vec![5u32, 3u32];
        assert!(has_allele_depth(1, Some(&ad2), 1));
        // Present and zero -> fails.
        let ad3 = vec![5u32, 0u32];
        assert!(!has_allele_depth(1, Some(&ad3), 1));
        // required_dp == 0 disables the gate.
        assert!(has_allele_depth(1, None, 0));
    }

    #[test]
    fn test_gate_and_rnc_rd_term() {
        let ad = vec![5u32, 5u32];
        // rd present and below required -> both called slots become 'D'.
        let (g, r) = gate_and_rnc(gt::pack(0, 1), Some(&ad), Some(0), 1, 'L', None);
        assert_eq!(g, gt::MISSING);
        assert_eq!(r, ['D', 'D']);
        // rd None (no band) -> rd term passes; AD sufficient -> called.
        let (g2, _) = gate_and_rnc(gt::pack(0, 1), Some(&ad), None, 1, 'L', None);
        assert_eq!(g2, gt::pack(0, 1));
        // rd sufficient -> called.
        let (g3, _) = gate_and_rnc(gt::pack(0, 1), Some(&ad), Some(2), 1, 'L', None);
        assert_eq!(g3, gt::pack(0, 1));
    }

    #[test]
    fn test_gate_and_rnc_depth_filters_slots() {
        // REF/REF with zero REF depth and required_dp=1 -> both slots no-called 'D'.
        let (gt0, rnc0) = gate_and_rnc(gt::pack(0, 0), Some(&vec![0u32]), None, 1, 'L', None);
        assert_eq!(gt0, gt::MISSING);
        assert_eq!(rnc0, ['D', 'D']);

        // Half-call (lost on one hap) whose called allele lacks depth -> both missing,
        // one slot 'D' (depth) and one slot the branch reason ('L').
        let (gt1, rnc1) = gate_and_rnc(gt::pack(0xFF, 0), Some(&vec![0u32, 5]), None, 1, 'L', None);
        assert_eq!(gt1, gt::MISSING);
        assert!(rnc1.contains(&'D') && rnc1.contains(&'L'), "got {:?}", rnc1);

        // Sufficient depth -> genotype unchanged, both called.
        let (gt2, rnc2) = gate_and_rnc(gt::pack(0, 1), Some(&vec![5u32, 5]), None, 1, 'L', None);
        assert_eq!(gt2, gt::pack(0, 1));
        assert_eq!(rnc2, ['.', '.']);

        // required_dp == 0 -> no gating.
        let (gt3, _) = gate_and_rnc(gt::pack(0, 0), Some(&vec![0u32]), None, 0, 'L', None);
        assert_eq!(gt3, gt::pack(0, 0));
    }

    #[test]
    fn revise_record_low_conf_lost_rounds_to_homref() {
        // single lost ALT (allele_map[1]=-1, lost[1]=true), small pl_hom_ref -> rounds to 0/0
        let mut site = crate::types::UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.allele_frequencies = vec![0.0001];
        let rec = RecordView {
            gt: (0, 1), allele_map: vec![0, -1], lost: vec![false, true],
            is_deletion: vec![false, false], pl_full: vec![], pl: Some(vec![12, 0, 40]),
            ad: AlleleDepths { reference: Some(5), alt: vec![Some(2)] },
            primary_alt_ad: Some(2), dp: Some(7), gq: Some(20), calls_star: false, sb: None, range: (100, 101),
            qual: None,
        };
        let cfg = TranslateConfig { required_dp: 1, revise_genotypes: true, min_assumed_allele_frequency: 1e-4, top_two_half_calls: false, liftover: false };
        let r = revise_record_working(&rec, &site, &cfg, None);
        assert_eq!(r.working_gt, gt::HOM_REF); // rounded to 0/0
    }

    #[test]
    fn revise_record_high_conf_lost_kept() {
        // large pl_hom_ref -> NOT rounded; working_gt keeps the (remapped) lost het
        let mut site = crate::types::UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.allele_frequencies = vec![0.0001];
        let rec = RecordView {
            gt: (0, 1), allele_map: vec![0, -1], lost: vec![false, true],
            is_deletion: vec![false, false], pl_full: vec![], pl: Some(vec![135, 0, 200]),
            ad: AlleleDepths { reference: Some(5), alt: vec![Some(8)] },
            primary_alt_ad: Some(8), dp: Some(13), gq: Some(80), calls_star: false, sb: None, range: (100, 101),
            qual: None,
        };
        let cfg = TranslateConfig { required_dp: 1, revise_genotypes: true, min_assumed_allele_frequency: 1e-4, top_two_half_calls: false, liftover: false };
        let r = revise_record_working(&rec, &site, &cfg, None);
        assert_ne!(r.working_gt, gt::HOM_REF); // kept (the lost allele -> None slot, not 0/0)
    }

    #[test]
    fn revise_record_all_lost_homalt_low_conf_rounds_to_homref() {
        // dig-72: an all-lost hom-alt deletion (both haps the lost ALT, lost_count==2) with a
        // LOW pl_hom_ref must round to 0/0 -- C++ revise_genotypes does this (homalt=false for a
        // LOST hom-alt, genotyper.cc:106-126/203-206). Ground truth sample 1454 @ 350226 (1|1
        // del, PL(0/0)=22). Before the gate fix revise_applies excludes lost_count==2 -> returns
        // plain (pack(0xFF,0xFF)) -> finalize `--`.
        let mut site = crate::types::UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.allele_frequencies = vec![0.0001];
        let rec = RecordView {
            gt: (1, 1), allele_map: vec![0, -1, -1], lost: vec![false, true, true],
            is_deletion: vec![false, true, false], pl_full: vec![22, 5, 0, 29, 13, 74], pl: None,
            ad: AlleleDepths { reference: Some(1), alt: vec![Some(1), Some(0)] },
            primary_alt_ad: Some(1), dp: Some(2), gq: Some(5), calls_star: false, sb: None, range: (90, 200),
            qual: None,
        };
        let cfg = cfg_default();
        let r = revise_record_working(&rec, &site, &cfg, None);
        assert_eq!(r.working_gt, gt::HOM_REF); // all-lost hom-alt rounds to 0/0
    }

    #[test]
    fn revise_record_all_lost_homalt_high_conf_kept() {
        // Guard: an all-lost hom-alt with a HIGH pl_hom_ref must NOT round -> stays the lost
        // hom-alt (working_gt != HOM_REF) -> finalize `--`. (The lost-allele prior is not enough
        // to overcome a confident 1/1.) Passes before and after the fix.
        let mut site = crate::types::UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.allele_frequencies = vec![0.0001];
        let rec = RecordView {
            gt: (1, 1), allele_map: vec![0, -1, -1], lost: vec![false, true, true],
            is_deletion: vec![false, true, false], pl_full: vec![135, 8, 0, 140, 12, 200], pl: None,
            ad: AlleleDepths { reference: Some(0), alt: vec![Some(2), Some(0)] },
            primary_alt_ad: Some(2), dp: Some(2), gq: Some(8), calls_star: false, sb: None, range: (90, 200),
            qual: None,
        };
        let cfg = cfg_default();
        let r = revise_record_working(&rec, &site, &cfg, None);
        assert_ne!(r.working_gt, gt::HOM_REF); // high-confidence lost hom-alt preserved
    }

    #[test]
    fn revise_record_mono_homalt_low_freq_rounds_to_het() {
        // De-risk the mono-revise fix on the REAL 125516 carrier (sample 2029): 1/1 of a 9bp
        // deletion, site af=0.0002, pl=[134,10,0], GQ=10. C++ revise_genotypes' hom-alt arm is
        // NOT mono-gated (genotyper.cc:120-125): the allele-frequency prior penalizes 1/1, MAP
        // drops to 0/1, and fill_monoallelic renders ./A (= CLI). This proves revise_record_working
        // returns the revised het in UNIFIED space, so translate_monoallelic can fill from
        // working_gt to match CLI (it currently uses raw 1/1 -> A/A).
        let mut site = crate::types::UnifiedSite::test_site(125516, 125525, b"AAAAGAAAG", &[b"A".to_vec()]);
        site.monoallelic = true;
        site.allele_frequencies = vec![0.0002];
        let rec = RecordView {
            gt: (1, 1), allele_map: vec![0, 1], lost: vec![false, false],
            is_deletion: vec![false, true], pl_full: vec![], pl: Some(vec![134, 10, 0]),
            ad: AlleleDepths { reference: Some(0), alt: vec![Some(3)] },
            primary_alt_ad: Some(3), dp: Some(3), gq: Some(10), calls_star: false, sb: None, range: (125516, 125525),
            qual: None,
        };
        let cfg = TranslateConfig { required_dp: 1, revise_genotypes: true, min_assumed_allele_frequency: 1e-4, top_two_half_calls: false, liftover: false };
        let r = revise_record_working(&rec, &site, &cfg, None);
        let (u0, u1) = gt::unpack(r.working_gt);
        assert!(!gt::is_hom_alt(r.working_gt), "expected revised het, got hom-alt {:?}", (u0, u1));
        assert!((u0 == 0 && u1 == 1) || (u0 == 1 && u1 == 0), "expected unified 0/1, got {:?}", (u0, u1));
    }

    #[test]
    fn finalize_call_no_longer_revises_hom_alt() {
        // finalize is gate-only after Stage B: a hom-alt 1/1 of a low-freq allele with a
        // PL that WOULD have revised 1/1->0/1 under the old code must stay 1/1 (gated).
        // (Revision is the pre-split helper's job now.)
        let mut site = crate::types::UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.allele_frequencies = vec![0.0001];
        let mut sg = crate::types::SampleGenotype::new(
            "S".into(),
            [Some(1), Some(1)],
            Some(20),
            Some(50),
            Some(vec![100, 10, 0]),
        );
        sg.ad = Some(vec![0, 20]);
        sg.obs_range = Some((100, 101));
        let cov = FixedCoverage(Some(20));
        let cfg = TranslateConfig { required_dp: 1, revise_genotypes: true, min_assumed_allele_frequency: 1e-4, top_two_half_calls: false, liftover: false };
        let call = finalize_call(&sg, &site, &cov, 0, &cfg, None, None);
        assert_eq!(call.gt, (Some(1), Some(1))); // NOT revised to 0/1
    }

    #[test]
    fn translate_genotypes_low_conf_lost_revises_out_to_homref() {
        // Population A: two overlapping lost-het records, both low pl_hom_ref. CURRENT
        // code splits on the RAW gt -> both land in records_non00 -> 2+ half-call path
        // where neither lost allele maps to a usable ALT -> usable_half_calls empty ->
        // 'O'/'O' no-call. The FIX revises each record BEFORE the split: both round to
        // 0/0 -> records_non00 empties -> hom-ref path -> 0/0. (A single lost record is
        // NOT a valid RED here: it already reaches single-non00 -> finalize's
        // same_pos_lost_count==1 revise, which rounds it today.)
        let mut site = crate::types::UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.allele_frequencies = vec![0.0001];
        let lost_a = RecordView {
            gt: (0, 1), allele_map: vec![0, -1], lost: vec![false, true],
            is_deletion: vec![false, false], pl_full: vec![], pl: Some(vec![12, 0, 40]),
            ad: AlleleDepths { reference: Some(6), alt: vec![Some(2)] },
            primary_alt_ad: Some(2), dp: Some(8), gq: Some(20), calls_star: false, sb: None, range: (100, 101),
            qual: None,
        };
        let lost_b = RecordView {
            gt: (0, 1), allele_map: vec![0, -1], lost: vec![false, true],
            is_deletion: vec![false, false], pl_full: vec![], pl: Some(vec![10, 0, 38]),
            ad: AlleleDepths { reference: Some(7), alt: vec![Some(3)] },
            primary_alt_ad: Some(3), dp: Some(10), gq: Some(22), calls_star: false, sb: None, range: (100, 101),
            qual: None,
        };
        let cov = FixedCoverage(Some(9)); // rd >= required_dp -> hom-ref calls 0/0
        let cfg = TranslateConfig { required_dp: 1, revise_genotypes: true, min_assumed_allele_frequency: 1e-4, top_two_half_calls: false, liftover: false };
        let call = translate_genotypes(&[lost_a, lost_b], &site, &cov, 0, &cfg, None);
        assert_eq!(call.gt, (Some(0), Some(0))); // 0/0, not ./.
        assert_eq!(call.rnc, ['.', '.']);        // called, NOT 'O'/'O'
    }

    // ==================================================================
    // Task 2: per-slot-optional unified AD (`SampleCall.ad`) + the C++
    // censor rule (`censor_ad`). Additive only -- gt/dp/gq/rnc are asserted
    // unchanged by the pre-existing tests above; these add `.ad` coverage.
    // ==================================================================

    #[test]
    fn censor_ad_normal_call_uncensored() {
        // 'L'/'-'/'I'/'D' alone (here plain '.'), not a half-call -> pass through.
        let ad = Some(vec![Some(5), Some(3)]);
        assert_eq!(censor_ad(ad, ['.', '.'], false), Some(vec![Some(5), Some(3)]));
    }

    #[test]
    fn censor_ad_lost_allele_uncensored() {
        // 'L' alone, not a half-call -> pass through (no censor).
        let ad = Some(vec![Some(5), Some(3)]);
        assert_eq!(censor_ad(ad, ['L', 'L'], false), Some(vec![Some(5), Some(3)]));
    }

    #[test]
    fn censor_ad_halfcall_overlap_ref_only() {
        // 'O' present + half_call=true -> REF-only censor (slot 0 -> None).
        let ad = Some(vec![Some(5), Some(3)]);
        assert_eq!(censor_ad(ad, ['O', '.'], true), Some(vec![None, Some(3)]));
    }

    #[test]
    fn censor_ad_halfcall_unphased_ref_only() {
        // 'U' present + half_call=true -> REF-only censor too (symmetric with 'O').
        let ad = Some(vec![Some(5), Some(3)]);
        assert_eq!(censor_ad(ad, ['U', '.'], true), Some(vec![None, Some(3)]));
    }

    #[test]
    fn censor_ad_halfcall_no_uo_ref_only() {
        // A genuine half-call with neither 'U' nor 'O' (the monoallelic '1'/'.'
        // RNC alphabet) is REF-only-censored too.
        let ad = Some(vec![Some(5), Some(3)]);
        assert_eq!(censor_ad(ad, ['1', '.'], true), Some(vec![None, Some(3)]));
    }

    #[test]
    fn censor_ad_partial_data_full_censor() {
        assert_eq!(censor_ad(Some(vec![Some(5), Some(3)]), ['P', 'P'], false), None);
    }

    #[test]
    fn censor_ad_missing_data_full_censor() {
        assert_eq!(censor_ad(Some(vec![Some(5), Some(3)]), ['M', 'M'], false), None);
    }

    #[test]
    fn censor_ad_nonhalf_unphased_full_censor() {
        // 'U' present, NOT a half-call -> full censor (None), not REF-only.
        assert_eq!(censor_ad(Some(vec![Some(5), Some(3)]), ['U', 'U'], false), None);
    }

    #[test]
    fn censor_ad_nonhalf_overlapping_full_censor() {
        assert_eq!(censor_ad(Some(vec![Some(5), Some(3)]), ['O', 'O'], false), None);
    }

    #[test]
    fn censor_ad_none_input_stays_none() {
        assert_eq!(censor_ad(None, ['.', '.'], false), None);
        assert_eq!(censor_ad(None, ['P', 'P'], false), None);
    }

    // -------- wiring: SampleCall.ad through finalize_call / translate_genotypes / mono --------

    // Reuses the `translate_genotypes_single_non00_call_mode2` fixture: a clean 0/1
    // main-path call. Unified AD = assemble_unified_ad of the surviving record
    // (ref=5, alt[unified 1]=3); rnc ['.','.'], not a half-call -> uncensored.
    // F1: `FixedCoverage(Some(3))`'s ref band (rd=3) is genuinely BELOW the
    // assembled REF depth (5) -- exactly the `combi:min` case this fix folds, so
    // slot 0 correctly comes out 3, not the pre-fold 5.
    #[test]
    fn translate_genotypes_normal_call_ad_uncensored() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let records = vec![
            rv((0, 0), vec![0, -1], vec![false, false], Some(4), vec![None], Some(40), false, (98, 101)),
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 101)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(0), Some(1)));
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(
            call.ad,
            Some(vec![Some(3), Some(3)]),
            "unified AD, uncensored on a normal call, REF min-folded to the ref-band depth (F1)"
        );
    }

    // Reuses `translate_genotypes_one_usable_halfcall`: ./1 half-call (RNC ['O','.']).
    // Unified AD = [ref=5, alt(unified 1)=3]; half_call=true -> REF-only censor.
    #[test]
    fn translate_genotypes_one_usable_halfcall_ad_ref_only() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 102)),
            rv((0, 1), vec![0, -1], vec![false, false], Some(4), vec![None], Some(30), false, (100, 102)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, Some(1)));
        assert_eq!(call.rnc, ['O', '.']);
        assert!(call.half_call);
        assert_eq!(call.ad, Some(vec![None, Some(3)]), "REF slot censored, ALT depth kept");
    }

    // CRITICAL #1 regression coverage: a triallelic site (unified ALTs 1=C, 2=G,
    // R=3) where the single usable half-call maps to unified 1 -- NOT the site's
    // max index. The old `build_ad` grew the AD only to the max OBSERVED unified
    // index, so this exact shape used to emit a ragged length-2 AD, silently
    // dropping the site's second ALT slot entirely. C++ (`number: alleles` +
    // `default_type: zero`) always emits the full R=3, zero-filled at every slot
    // the sample didn't touch.
    #[test]
    fn translate_genotypes_one_usable_halfcall_ad_full_r_triallelic() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 102)),
            rv((0, 1), vec![0, -1], vec![false, false], Some(4), vec![None], Some(30), false, (100, 102)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, Some(1)));
        assert_eq!(call.rnc, ['O', '.']);
        assert!(call.half_call);
        assert_eq!(
            call.ad,
            Some(vec![None, Some(3), Some(0)]),
            "full-R (3) zero-filled AD (REF censored by the half-call rule), not ragged length-2"
        );
    }

    // CRITICAL #1 regression coverage: the "all records 0/0" hom-ref path
    // (`assemble_unified_ad` over every record) at a triallelic site. Neither
    // record ever reports an ALT depth, so the OLD max-observed growth produced a
    // length-1 AD (just the REF slot) -- C++ still zero-fills the full R=3.
    // F1: `FixedCoverage(Some(3))`'s ref band (rd=3) is below the assembled
    // max-across-records REF depth (6), so slot 0 is correctly folded to 3.
    #[test]
    fn translate_genotypes_empty_non00_homref_ad_full_r_triallelic() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec(), b"G".to_vec()]);
        let records = vec![
            rv((0, 0), vec![0, -1], vec![false, false], Some(5), vec![None], Some(50), false, (100, 101)),
            rv((0, 0), vec![0, -1], vec![false, false], Some(6), vec![None], Some(50), false, (99, 101)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(0), Some(0)));
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(
            call.ad,
            Some(vec![Some(3), Some(0), Some(0)]),
            "all-hom-ref path: full-R (3) zero-filled AD, REF min-folded to the ref-band depth (F1)"
        );
    }

    // CRITICAL #1 regression coverage: the single-non00-record main path
    // (`assemble_unified_ad` over one record) at a triallelic site, where the
    // record's own ALT maps to unified 1 (not the site's max index 2). The OLD
    // max-observed growth produced a length-2 AD, dropping the unified-2 slot.
    // F1: `FixedCoverage(Some(3))`'s ref band (rd=3) is below the assembled REF
    // depth (5), so slot 0 is correctly folded to 3.
    #[test]
    fn translate_genotypes_single_non00_ad_full_r_triallelic() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec(), b"G".to_vec()]);
        let records = vec![
            rv((0, 0), vec![0, -1], vec![false, false], Some(4), vec![None], Some(40), false, (98, 101)),
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 101)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(0), Some(1)));
        assert_eq!(call.rnc, ['.', '.']);
        assert_eq!(
            call.ad,
            Some(vec![Some(3), Some(3), Some(0)]),
            "full-R (3) zero-filled AD, not ragged length-2, REF min-folded to the ref-band depth (F1)"
        );
    }

    // Reuses `translate_genotypes_disjoint_ranges_unphased`: true UnphasedVariants bail,
    // NOT a half-call. The branch carries `first.ad` (ref=5) into the SampleGenotype, so
    // this proves censor_ad genuinely blanks non-null AD, not just passing through None.
    #[test]
    fn translate_genotypes_disjoint_unphased_ad_full_censor() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 101)),
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (200, 201)),
        ];
        let cov = FixedCoverage(Some(3));
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['U', 'U']);
        assert!(!call.half_call);
        assert_eq!(call.ad, None, "non-half Unphased bail fully censors AD");
    }

    // -------- combine_ad: C++ ADFieldHelper combi:min over all_records --------

    #[test]
    fn combine_ad_mins_alt_over_records_keeps_slot0() {
        let cfg = cfg_default(); // liftover on
        let base = vec![10u32, 3, 0, 0];
        // r1 maps its ALT1 -> unified 1 (depth 3); r2 maps its ALT1 -> unified 2 (depth 5).
        let r1 = rv((0, 1), vec![0, 1], vec![false, false], Some(10), vec![Some(3)], Some(50), false, (100, 101));
        let r2 = rv((0, 1), vec![0, 2], vec![false, false], Some(10), vec![Some(5)], Some(50), false, (100, 101));
        let out = combine_ad(&cfg, Some(&base), &[&r1, &r2]).unwrap();
        assert_eq!(out[0], 10);      // slot 0 preserved verbatim
        assert_eq!(out[1], 3);       // from r1
        assert_eq!(out[2], 5);       // sibling ALT recovered from r2
        assert_eq!(out[3], 0);       // untouched -> zero-fill default
    }

    #[test]
    fn combine_ad_takes_per_slot_min_not_last_wins() {
        let cfg = cfg_default();
        // base slot 1 = 5 is distinct from both record depths, so the assertion
        // separates three behaviors: min=2 (correct), last-wins=7, base-leak=5.
        // SMALLER depth (2) FIRST, LARGER (7) LAST: a last-wins bug would yield 7.
        let base = vec![9u32, 5, 0];
        let r1 = rv((0, 1), vec![0, 1], vec![false, false], Some(9), vec![Some(2)], Some(50), false, (100, 101));
        let r2 = rv((0, 1), vec![0, 1], vec![false, false], Some(9), vec![Some(7)], Some(50), false, (100, 101));
        let out = combine_ad(&cfg, Some(&base), &[&r1, &r2]).unwrap();
        assert_eq!(out, vec![9, 2, 0], "per-slot min (2), not last-wins (7) or base-leak (5)");
    }

    #[test]
    fn combine_ad_skips_lost_allele_and_keeps_base() {
        let cfg = cfg_default();
        let base = vec![8u32, 4, 0];
        // r1's ALT is lost (allele_map[1] == -1): its depth must NOT be written.
        let r1 = rv((0, 1), vec![0, -1], vec![false, false], Some(8), vec![Some(9)], Some(50), false, (100, 101));
        let out = combine_ad(&cfg, Some(&base), &[&r1]).unwrap();
        // slot 1 keeps base's 4 (no mapped record touched it); slot 2 stays zero-fill.
        assert_eq!(out, vec![8, 4, 0], "lost allele (allele_map -1) skipped; base ALT + zero-fill preserved");
    }

    #[test]
    fn combine_ad_off_path_is_none() {
        let mut cfg = cfg_default();
        cfg.liftover = false;
        let base = vec![10u32, 3];
        let r1 = rv((0, 1), vec![0, 1], vec![false, false], Some(10), vec![Some(3)], Some(50), false, (100, 101));
        assert!(combine_ad(&cfg, Some(&base), &[&r1]).is_none());
    }

    #[test]
    fn combine_ad_none_base_is_none() {
        let cfg = cfg_default(); // liftover on, but no base AD to anchor
        let r1 = rv((0, 1), vec![0, 1], vec![false, false], Some(10), vec![Some(3)], Some(50), false, (100, 101));
        assert!(combine_ad(&cfg, None, &[&r1]).is_none());
    }

    // Reuses `finalize_partial_data_when_obs_short_and_no_coverage`'s shape but supplies a
    // non-null AD, proving PartialData genuinely blanks it (not merely passing through
    // an absent value).
    #[test]
    fn finalize_partial_data_ad_full_censor() {
        let site = UnifiedSite::test_site(75138, 75142, b"CTTT", &[b"C".to_vec()]);
        let mut sg = SampleGenotype::with_ad_rnc(
            "S1".into(),
            [Some(0), Some(1)],
            Some(8),
            Some(50),
            None,
            Some(vec![5, 3]),
            ['.', '.'],
        );
        sg.obs_range = Some((75139, 75141)); // strictly inside -> gap not covered
        let cov = FixedCoverage(None);
        let call = finalize_call(&sg, &site, &cov, 0, &cfg_default(), None, None);
        assert_eq!(call.rnc, ['P', 'P']);
        assert_eq!(call.ad, None, "PartialData fully censors AD even though input ad was Some");
    }

    // Direct finalize_call drive of the total_lost_count==2 branch (both alleles lost,
    // rnc ['L','L'], half_call=false) -- brief's "uncensored for a lost-allele" case.
    // F1: `FixedCoverage(Some(3))`'s ref band (rd=3) is below the assembled REF
    // depth (7), so slot 0 is correctly folded to 3.
    #[test]
    fn finalize_total_lost_count_two_ad_uncensored() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let sg = SampleGenotype::with_ad_rnc(
            "S1".into(),
            [Some(1), Some(1)],
            Some(8),
            Some(50),
            None,
            Some(vec![7, 2]),
            ['L', 'L'],
        );
        let cov = FixedCoverage(Some(3));
        let call = finalize_call(&sg, &site, &cov, 0, &cfg_default(), None, None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['L', 'L']);
        assert!(!call.half_call);
        assert_eq!(
            call.ad,
            Some(vec![Some(3), Some(2)]),
            "lost-allele bail leaves AD uncensored, REF min-folded to the ref-band depth (F1)"
        );
    }

    // F1: C++ combines AD over `all_records` (variant records + overlapping ref bands)
    // with `combi:min`, folding a ref band's MIN_DP into slot 0 -- `assemble_unified_ad`
    // only sees the variant-record bundle and MAX-combines, so the assembled REF depth
    // can sit ABOVE what an overlapping ref band actually saw. `gated_ad`'s `ref_band_min`
    // (fed `rd`, the same combined min_ref_depth the depth gate reads) closes that gap on
    // the AD OUTPUT only, post-censor: main-path call, non-censoring rnc, so AD passes
    // through `censor_ad` unchanged and the fold is the only thing that can move slot 0.
    #[test]
    fn finalize_call_min_folds_ref_band_depth_into_ad0() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec(), b"T".to_vec()]);
        let sg = SampleGenotype::with_ad_rnc(
            "S1".into(),
            [Some(0), Some(1)],
            Some(50),
            Some(90),
            None,
            Some(vec![157, 21, 0]), // assembled REF slot (157) sits above the ref band (38)
            ['.', '.'],
        );
        let cov = FixedCoverage(Some(38)); // rd = Some(38)
        let call = finalize_call(&sg, &site, &cov, 0, &cfg_default(), None, None);
        assert_eq!(call.gt, (Some(0), Some(1)), "gt unaffected by the AD-output-only fold");
        assert_eq!(
            call.ad,
            Some(vec![Some(38), Some(21), Some(0)]),
            "REF slot min-folded to the ref-band depth; ALT slots unchanged"
        );
    }

    // Companion (a): no overlapping ref band (`rd = None`) -> the fold is inert, slot 0
    // keeps the assembled value exactly as `assemble_unified_ad` produced it.
    #[test]
    fn finalize_call_no_ref_band_leaves_ad0_unchanged() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec(), b"T".to_vec()]);
        let sg = SampleGenotype::with_ad_rnc(
            "S1".into(),
            [Some(0), Some(1)],
            Some(50),
            Some(90),
            None,
            Some(vec![157, 21, 0]),
            ['.', '.'],
        );
        let cov = FixedCoverage(None); // rd = None -> fold does not fire
        let call = finalize_call(&sg, &site, &cov, 0, &cfg_default(), None, None);
        assert_eq!(call.ad, Some(vec![Some(157), Some(21), Some(0)]));
    }

    // Companion (b): a genuine half-call REF-only-censors slot 0 to `None` BEFORE the
    // fold runs (OVERLAP_HALFCALL branch, half_call forced true regardless of
    // `force_half_call`). Even with an ref-band `rd` that would otherwise fold a
    // present value downward, the fold must be a no-op on an already-censored `None`
    // slot -- it must never resurrect a censored REF depth.
    #[test]
    fn finalize_call_halfcall_censored_ad0_fold_is_noop() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let sg = SampleGenotype::with_ad_rnc(
            "S1".into(),
            [None, Some(1)],
            Some(50),
            Some(90),
            None,
            Some(vec![157, 21]),
            ['O', '.'],
        );
        let cov = FixedCoverage(Some(38)); // rd = Some(38); would fold a present slot 0
        let call = finalize_call(&sg, &site, &cov, 0, &cfg_default(), None, None);
        assert_eq!(call.provenance, crate::provenance::OVERLAP_HALFCALL);
        assert!(call.half_call);
        assert_eq!(call.ad, Some(vec![None, Some(21)]), "REF slot stays censored None, fold does not fire");
    }

    // Reuses `mono_carrier_calls_alt_masks_ref`: 0/1 carrier, mono ALT depth ok ->
    // ./1 half-call. AD = [ref=5, alt(unified 1)=5]; half_call=true (mono always) and no
    // 'U'/'O' in rnc ['1','.'] -> REF-only censor.
    #[test]
    fn mono_carrier_ad_ref_only() {
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let rec = rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(5)], Some(50), false, (100, 101));
        let cov = FixedCoverage(None);
        let call = translate_monoallelic(&[rec], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, Some(1)));
        assert_eq!(call.rnc, ['1', '.']);
        assert_eq!(call.ad, Some(vec![None, Some(5)]), "mono half-call: REF censored, ALT depth kept");
    }

    // Reuses `mono_no_carrier_is_mono_nocall`: the sample's record does not carry the
    // mono ALT -> true no-carrier arm. C++ still zero-default-fills AD for every
    // sample (genotyper_utils.h combine_format_data) then REF-only-censors it (mono
    // half_call is always true) -- CLI emits `[., 0]`, never a fully-absent AD, for
    // this non-carrier. This is the fix for the measured 512-site / ~2.55M-cell
    // CLI_ONLY AD gap (mono non-carriers).
    #[test]
    fn mono_no_carrier_ad_ref_censored() {
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let rec = rv((0, 1), vec![0, -1], vec![false, false], Some(5), vec![Some(5)], Some(50), false, (100, 101));
        let cov = FixedCoverage(None);
        let call = translate_monoallelic(&[rec], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['1', '1']);
        assert_eq!(call.ad, Some(vec![None, Some(0)]), "mono non-carrier: REF censored, ALT zero-filled (CLI [., 0])");
    }

    // Same fixture as `mono_no_carrier_ad_ref_censored` but liftover OFF: must stay
    // `None` (byte-identical off-path, no per-cell Vec ever allocated).
    #[test]
    fn mono_no_carrier_liftover_off_ad_none() {
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let rec = rv((0, 1), vec![0, -1], vec![false, false], Some(5), vec![Some(5)], Some(50), false, (100, 101));
        let cov = FixedCoverage(None);
        let cfg = TranslateConfig { liftover: false, ..cfg_default() };
        let call = translate_monoallelic(&[rec], &site, &cov, 0, &cfg, None);
        assert_eq!(call.gt, (None, None), "gt unaffected by the AD gate");
        assert_eq!(call.rnc, ['1', '1'], "rnc unaffected by the AD gate");
        assert_eq!(call.ad, None, "liftover=false must yield ad:None, not the computed AD");
    }

    // Reuses `mono_two_carriers_overlapping`: two records both carry the mono ALT ->
    // OverlappingVariants ('O','O') no-carrier arm. Same zero-fill + REF-only-censor
    // as the plain no-carrier arm -> `[., 0]`, even though BOTH source records have
    // real AD data (proves the ALT slot is the fixed zero default, not a pass-through
    // of either record's actual depth).
    #[test]
    fn mono_two_carriers_ad_ref_censored() {
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let r1 = rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(5)], Some(50), false, (100, 101));
        let r2 = rv((0, 1), vec![0, 1], vec![false, false], Some(4), vec![Some(4)], Some(40), false, (100, 101));
        let cov = FixedCoverage(None);
        let call = translate_monoallelic(&[r1, r2], &site, &cov, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None));
        assert_eq!(call.rnc, ['O', 'O']);
        assert_eq!(call.ad, Some(vec![None, Some(0)]), "mono overlap no-carrier: REF censored, ALT zero-filled (CLI [., 0])");
    }

    // ==================================================================
    // Task 3: `cfg.liftover` gates ALL AD computation. Off (the production
    // default) must yield `ad: None` on branches that WOULD otherwise produce
    // `Some(..)` -- and must do so via the early-return in `gated_ad`/the `if
    // cfg.liftover` guard in `translate_monoallelic`, never by computing AD
    // then discarding it. gt/rnc/dp/gq/half_call are asserted unchanged so the
    // gate is provably AD-only.
    // ==================================================================

    #[test]
    fn translate_genotypes_liftover_off_ad_none_normal_call() {
        // Same fixture as `translate_genotypes_normal_call_ad_uncensored`, which
        // asserts `ad == Some(vec![Some(5), Some(3)])` with liftover on.
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let records = vec![
            rv((0, 0), vec![0, -1], vec![false, false], Some(4), vec![None], Some(40), false, (98, 101)),
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 101)),
        ];
        let cov = FixedCoverage(Some(3));
        let cfg = TranslateConfig { liftover: false, ..cfg_default() };
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg, None);
        assert_eq!(call.gt, (Some(0), Some(1)), "gt unaffected by the AD gate");
        assert_eq!(call.rnc, ['.', '.'], "rnc unaffected by the AD gate");
        assert_eq!(call.ad, None, "liftover=false must yield ad:None, not the computed AD");
    }

    #[test]
    fn translate_genotypes_liftover_off_ad_none_halfcall() {
        // Same fixture as `translate_genotypes_one_usable_halfcall_ad_ref_only`,
        // which asserts `ad == Some(vec![None, Some(3)])` with liftover on.
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec()]);
        let records = vec![
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 102)),
            rv((0, 1), vec![0, -1], vec![false, false], Some(4), vec![None], Some(30), false, (100, 102)),
        ];
        let cov = FixedCoverage(Some(3));
        let cfg = TranslateConfig { liftover: false, ..cfg_default() };
        let call = translate_genotypes(&records, &site, &cov, 0, &cfg, None);
        assert_eq!(call.gt, (None, Some(1)), "gt unaffected by the AD gate");
        assert_eq!(call.rnc, ['O', '.'], "rnc unaffected by the AD gate");
        assert!(call.half_call, "half_call unaffected by the AD gate");
        assert_eq!(call.ad, None, "liftover=false must yield ad:None, not the computed AD");
    }

    #[test]
    fn mono_carrier_liftover_off_ad_none() {
        // Same fixture as `mono_carrier_ad_ref_only`, which asserts
        // `ad == Some(vec![None, Some(5)])` with liftover on.
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let rec = rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(5)], Some(50), false, (100, 101));
        let cov = FixedCoverage(None);
        let cfg = TranslateConfig { liftover: false, ..cfg_default() };
        let call = translate_monoallelic(&[rec], &site, &cov, 0, &cfg, None);
        assert_eq!(call.gt, (None, Some(1)), "gt unaffected by the AD gate");
        assert_eq!(call.rnc, ['1', '.'], "rnc unaffected by the AD gate");
        assert_eq!(call.ad, None, "liftover=false must yield ad:None, not the computed AD");
    }

    // ==================================================================
    // Task 1 (Stage 2b): PL unified-G remap + combine + censor. `push_record_pl`,
    // `resolve_pl_combine`, `combine_pl`, `gated_pl` are pure functions -- these
    // tests pin them directly, independent of the translate_genotypes/finalize_call
    // wiring exercised elsewhere in this file.
    // ==================================================================

    /// Minimal `RecordView` for `push_record_pl` tests: a record with `pl_full` set
    /// (the multiallelic PL source) and everything else defaulted/irrelevant.
    fn make_record_view(allele_map: Vec<i32>, pl_full: Vec<i32>) -> RecordView {
        let n = allele_map.len();
        RecordView {
            gt: (0, 1),
            allele_map,
            lost: vec![false; n],
            is_deletion: vec![false; n],
            pl_full,
            pl: None,
            ad: AlleleDepths { reference: None, alt: Vec::new() },
            primary_alt_ad: None,
            dp: None,
            gq: None,
            qual: None,
            calls_star: false,
            sb: None,
            range: (0, 1),
        }
    }

    /// Minimal biallelic `RecordView` (empty `pl_full`, so `push_record_pl` must fall
    /// back to the 3-value `pl`).
    fn make_record_view_biallelic(allele_map: Vec<i32>, pl: Vec<i32>) -> RecordView {
        let n = allele_map.len();
        RecordView {
            gt: (0, 1),
            allele_map,
            lost: vec![false; n],
            is_deletion: vec![false; n],
            pl_full: Vec::new(),
            pl: Some(pl),
            ad: AlleleDepths { reference: None, alt: Vec::new() },
            primary_alt_ad: None,
            dp: None,
            gq: None,
            qual: None,
            calls_star: false,
            sb: None,
            range: (0, 1),
        }
    }

    fn translate_config_liftover(liftover: bool) -> TranslateConfig {
        TranslateConfig { liftover, ..cfg_default() }
    }

    #[test]
    fn push_record_pl_remaps_record_g_order_to_unified() {
        // Record with alleles [REF, ALTa, ALTb] where allele_map = [0, 2, 1] (record ALTa->unified2,
        // ALTb->unified1). Record pl_full is record-G-order over 3 alleles (6 values):
        // g0=(0,0),g1=(0,1),g2=(1,1),g3=(0,2),g4=(1,2),g5=(2,2).
        // Expect each pushed onto unified slot gt_index(map[a],map[b]).
        let rec = make_record_view(/*allele_map=*/vec![0, 2, 1], /*pl_full=*/vec![0, 10, 20, 30, 40, 50]);
        let mut acc = vec![Vec::<i32>::new(); crate::types::diploid::num_genotypes(3)];
        push_record_pl(&rec, 3, &mut acc);
        // g1 rec (0,1) -> unified (0,2) -> slot gt_index(0,2)=3 gets 10; etc. Assert the mapping.
        assert_eq!(acc[crate::types::diploid::gt_index(0, 0)], vec![0]); // g0 (0,0)->(0,0)
        assert_eq!(acc[crate::types::diploid::gt_index(0, 2)], vec![10]); // g1 (0,1)->(0,2)
        assert_eq!(acc[crate::types::diploid::gt_index(2, 2)], vec![20]); // g2 (1,1)->(2,2)
        assert_eq!(acc[crate::types::diploid::gt_index(0, 1)], vec![30]); // g3 (0,2)->(0,1)
        assert_eq!(acc[crate::types::diploid::gt_index(1, 2)], vec![40]); // g4 (1,2)->(2,1)=(1,2)
        assert_eq!(acc[crate::types::diploid::gt_index(1, 1)], vec![50]); // g5 (2,2)->(1,1)
    }

    #[test]
    fn push_record_pl_drops_lost_alleles() {
        // allele_map = [0, -1, 1]: record ALT1 is lost (-1). Any genotype touching record-allele 1 drops.
        let rec = make_record_view(vec![0, -1, 1], vec![0, 10, 20, 30, 40, 50]);
        let mut acc = vec![Vec::<i32>::new(); crate::types::diploid::num_genotypes(2)];
        push_record_pl(&rec, 2, &mut acc);
        // g0(0,0)->slot0=0; g3(0,2)->(0,1) slot1=30; g5(2,2)->(1,1) slot2=50. g1/g2/g4 touch lost -> dropped.
        assert_eq!(acc[0], vec![0]);
        assert_eq!(acc[1], vec![30]);
        assert_eq!(acc[2], vec![50]);
    }

    #[test]
    fn push_record_pl_uses_biallelic_pl_when_pl_full_empty() {
        // Biallelic record: allele_map.len()==2, pl_full empty -> use rec.pl (3 values).
        let rec = make_record_view_biallelic(/*allele_map=*/vec![0, 1], /*pl=*/vec![100, 0, 255]);
        let mut acc = vec![Vec::<i32>::new(); 3];
        push_record_pl(&rec, 2, &mut acc);
        assert_eq!(acc[0], vec![100]);
        assert_eq!(acc[1], vec![0]);
        assert_eq!(acc[2], vec![255]);
    }

    #[test]
    fn resolve_pl_combine_whole_sample_gate() {
        // clean single-record: one zero slot, others nonzero -> all survive as their single push.
        let acc = vec![vec![0], vec![20], vec![40]];
        assert_eq!(resolve_pl_combine(acc), Some(vec![Some(0), Some(20), Some(40)]));
        // ambiguous (a slot with 2 pushes) -> whole array missing.
        assert_eq!(resolve_pl_combine(vec![vec![0], vec![20, 21], vec![40]]), None);
        // no zero anchor -> whole array missing.
        assert_eq!(resolve_pl_combine(vec![vec![5], vec![20], vec![40]]), None);
        // only-the-zero (zeroes==1, nonzeroes==0) -> missing.
        assert_eq!(resolve_pl_combine(vec![vec![0], vec![], vec![]]), None);
        // a slot with zero pushes but array otherwise informative -> that slot missing, others survive.
        assert_eq!(
            resolve_pl_combine(vec![vec![0], vec![], vec![40]]),
            Some(vec![Some(0), None, Some(40)])
        );
    }

    #[test]
    fn combine_pl_over_records_and_liftover_off() {
        let rec = make_record_view_biallelic(vec![0, 1], vec![100, 0, 255]);
        let cfg_on = translate_config_liftover(true);
        let cfg_off = translate_config_liftover(false);
        assert_eq!(combine_pl(&cfg_on, &[&rec], 2, false), Some(vec![Some(100), Some(0), Some(255)]));
        assert_eq!(combine_pl(&cfg_off, &[&rec], 2, false), None); // off -> no work
    }

    #[test]
    fn combine_pl_ref_band_slot0_forces_multi_censor() {
        let cfg = translate_config_liftover(true);
        // A hom-ref record: PL[0/0]=0 pushes to unified slot 0; [het]=5, [hom-alt]=15.
        // Without the ref band -> single slot-0 push -> zeroes=1,nonzeroes=2 -> survives.
        let rec = make_record_view_biallelic(vec![0, 1], vec![0, 5, 15]);
        assert_eq!(
            combine_pl(&cfg, &[&rec], 2, false),
            Some(vec![Some(0), Some(5), Some(15)]),
            "no ref band: single slot-0 contributor -> PL survives"
        );
        // With the ref band -> its PL[0]=0 is injected onto slot 0 -> slot 0 has {0,0} ->
        // multi -> whole PL censored (matches C++ [PLDBG] slot0={0,0} decision=CENSOR).
        assert_eq!(
            combine_pl(&cfg, &[&rec], 2, true),
            None,
            "ref band injects a 2nd slot-0 contributor -> multi -> censor"
        );
        // Off-path is None regardless of the flag.
        let off = translate_config_liftover(false);
        assert_eq!(combine_pl(&off, &[&rec], 2, true), None);
    }

    #[test]
    fn gated_pl_censor_only_over_precomputed() {
        let cfg_on = translate_config_liftover(true);
        let pl = vec![Some(100), Some(0), Some(255)];
        // normal call -> passes through the precomputed combine.
        assert_eq!(gated_pl(&cfg_on, Some(&pl), ['.', '.'], false), Some(pl.clone()));
        // P/M/U/O or half_call -> None (always full censor; never REF-only).
        assert_eq!(gated_pl(&cfg_on, Some(&pl), ['P', 'P'], false), None);
        assert_eq!(gated_pl(&cfg_on, Some(&pl), ['O', '.'], false), None);
        assert_eq!(gated_pl(&cfg_on, Some(&pl), ['.', '.'], true), None);
        // None precomputed -> None.
        assert_eq!(gated_pl(&cfg_on, None, ['.', '.'], false), None);
    }

    // ==================================================================
    // Task 3 (Stage 2c): SB combine + censor. `combine_sb`/`gated_sb` are pure
    // functions mirroring `combine_pl`/`gated_pl` exactly (SB is on no DP/GQ/FT
    // whitelist, so it is ALWAYS fully censored, never REF-only).
    // ==================================================================

    /// Minimal `RecordView` with the given SB, built off the shared `rv` helper
    /// (structural fields irrelevant to SB combine/gate are the helper's defaults).
    fn rv_with_sb(sb: Option<[i32; 4]>) -> RecordView {
        let mut r = rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(5)], Some(50), false, (100, 101));
        r.sb = sb;
        r
    }

    #[test]
    fn combine_sb_passthrough_single_censor_on_overlap() {
        let cfg = TranslateConfig { liftover: true, ..cfg_default() };

        // Exactly one contributing record -> passthrough its 4 ints.
        let r0 = rv_with_sb(Some([1, 5, 1, 4]));
        assert_eq!(combine_sb(&cfg, &[&r0]), Some(vec![1, 5, 1, 4]));

        // Zero contributing records -> None.
        let rnone = rv_with_sb(None);
        assert_eq!(combine_sb(&cfg, &[&rnone]), None);

        // Two contributing records (overlap) -> None (can't merge soundly).
        let r1 = rv_with_sb(Some([2, 2, 2, 2]));
        assert_eq!(combine_sb(&cfg, &[&r0, &r1]), None);

        // liftover off -> None, no work.
        let off = TranslateConfig { liftover: false, ..cfg_default() };
        assert_eq!(combine_sb(&off, &[&r0]), None);
    }

    #[test]
    fn gated_sb_censors_like_pl() {
        let cfg = TranslateConfig { liftover: true, ..cfg_default() };
        let sb = Some(vec![1, 5, 1, 4]);

        // Clean call -> full 4-wide, all Some.
        assert_eq!(
            gated_sb(&cfg, sb.as_ref(), ['.', '.'], false),
            Some(vec![Some(1), Some(5), Some(1), Some(4)])
        );
        // Overlap / unphased -> censored.
        assert_eq!(gated_sb(&cfg, sb.as_ref(), ['O', '.'], false), None);
        assert_eq!(gated_sb(&cfg, sb.as_ref(), ['U', 'U'], false), None);
        // No-call P/M -> censored.
        assert_eq!(gated_sb(&cfg, sb.as_ref(), ['P', 'P'], false), None);
        assert_eq!(gated_sb(&cfg, sb.as_ref(), ['M', 'M'], false), None);
        // Half-call -> censored.
        assert_eq!(gated_sb(&cfg, sb.as_ref(), ['.', '.'], true), None);
        // Plain D/L (not half-call) -> NOT censored.
        assert_eq!(
            gated_sb(&cfg, sb.as_ref(), ['D', 'D'], false),
            Some(vec![Some(1), Some(5), Some(1), Some(4)])
        );
        // liftover off -> None.
        let off = TranslateConfig { liftover: false, ..cfg_default() };
        assert_eq!(gated_sb(&off, sb.as_ref(), ['.', '.'], false), None);
    }

    // ==================================================================
    // Revise over the RAW vs POST-DROP allele space. `<NON_REF>` is dropped at parse
    // (glnexus-vcf record.rs:83), so `allele_map` is sized 1+post-drop n_alts while
    // `pl_full` is stored verbatim. C++ revises over the RAW count (genotyper.cc:171).
    // ==================================================================

    #[test]
    fn raw_allele_count_inverts_num_genotypes() {
        // num_genotypes(n) = n(n+1)/2 is strictly increasing => the inverse is unique.
        assert_eq!(raw_allele_count(3), Some(2)); // biallelic:      0/0,0/1,1/1
        assert_eq!(raw_allele_count(6), Some(3)); // 3 alleles:      + 0/2,1/2,2/2
        assert_eq!(raw_allele_count(10), Some(4)); // REF,*,ALT,<NON_REF>
        assert_eq!(raw_allele_count(4), None); // not a triangular number => malformed PL
        assert_eq!(raw_allele_count(0), None);
    }

    #[test]
    fn padded_mapping_keeps_a_confident_non_ref_call_that_truncation_would_lose() {
        // Sample A @346871: `G -> *,GAAAAAA,<NON_REF>` GT=3/3 DP=0, PL[0]=180.
        // C++ evaluates all 10 genotypes and KEEPS 3/3: 0 + ln(1e-4) = -9.21 beats 0/0 at
        // -41.45. The CLI confirms it -- that sample gets RNC=OO with AD censored, which
        // only happens if the record stayed non-0/0 and tripped the multi-ALT bail.
        let raw_pl = vec![180, 72, 907, 255, 982, 32767, 12, 60, 75, 0];
        let post_drop_map = vec![0, -1, -1]; // REF, '*', GAAAAAA  (<NON_REF> dropped)
        let padded_map = vec![0, -1, -1, -1]; // ... + <NON_REF> at index 3, mapping -1

        let truncated = crate::revise::revise_lost_allele_full_pl(
            &raw_pl,
            &post_drop_map,
            1e-4,
            0.0,
            &[0.0, 0.0],
            false,
            false,
        );
        let padded = crate::revise::revise_lost_allele_full_pl(
            &raw_pl,
            &padded_map,
            1e-4,
            0.0,
            &[0.0, 0.0, 0.0],
            false,
            false,
        );

        // Truncation evaluates 6 of 10 PLs and cannot see 3/3, so it reports a
        // REF-containing record_gt -- which would kill the multi-ALT bail and overcall.
        let t_record_gt = truncated.expect("truncated revise returned None").1;
        // With the dropped allele visible, the MAP is 3/3 -- the record keeps its call.
        let p_record_gt = padded.expect("padded revise returned None").1;
        assert_eq!(
            p_record_gt, (3, 3),
            "a confident <NON_REF> call must NOT be revised away (truncated gave {:?})",
            t_record_gt
        );
        // Truncation picks 0/1 (-16.58 - 9.21 = -25.79), beating 0/0 (-41.45): a
        // REF-containing record_gt, so `al0_is_alt && al1_is_alt` goes false and the
        // multi-ALT bail never fires -> half-call where C++ bails OO ('OO'->'O.').
        assert_eq!(
            t_record_gt, (0, 1),
            "truncation is expected to LOSE the 3/3 call -- if it does not, the model is wrong"
        );
    }

    #[test]
    fn padded_mapping_still_rounds_down_a_low_confidence_non_ref_call() {
        // Sample B @346871: same shape, PL[0]=37 (< 40) => 0/0 (-8.52) beats
        // 3/3 (-9.21) and 0/3 (-9.90), so C++ DOES revise here -- the CLI shows DD with AD
        // emitted. Padding must not over-correct into keeping every <NON_REF> call.
        let raw_pl = vec![37, 36, 489, 79, 532, 32767, 3, 33, 42, 0];
        let padded_map = vec![0, -1, -1, -1];
        let (working_gt, record_gt, _gq) = crate::revise::revise_lost_allele_full_pl(
            &raw_pl,
            &padded_map,
            1e-4,
            0.0,
            &[0.0, 0.0, 0.0],
            false,
            false,
        )
        .expect("padded revise returned None");
        assert_eq!(record_gt, (0, 0), "0/0 must beat 3/3 by 0.69 nats");
        assert_eq!(working_gt, gt::HOM_REF);
    }

    #[test]
    fn revise_does_not_fire_for_an_in_range_no_obs_allele() {
        // GUARD (the reverted attempt: GT 0->3, AD RUST_ONLY 0->42). An allele that IS in
        // allele_map but maps to -1 is lost-or-no-obs, NOT "not a unification key": C++ maps a
        // no-obs DNA ALT to >= 0 and does not revise on it. Only an OUT-OF-RANGE index may fire.
        // GT (0,2) CALLS the in-range unmapped allele; `lost` is decoupled to all-false so the
        // existing `lost_count` disjunct cannot fire and this isolates the new predicate. The
        // real (out-of-range) predicate leaves it alone; widening to `allele_map[a] < 0` would
        // fire on allele 2's -1 and break this assertion.
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec(), b"G".to_vec()]);
        let mut rec = rv(
            (0, 2),          // calls REF + an in-range allele that maps to -1 (no obs)
            vec![0, 1, -1],  // allele 2 is in range but unmapped
            vec![false, false, false],
            Some(5),
            vec![Some(5), None],
            Some(50),
            false,
            (100, 101),
        );
        // Decouple lost from allele_map: allele 2 is NO-OBS, not LOST (the exact case C++ maps
        // to >= 0). `rv` derives lost = (map < 0), which would make allele 2 lost and fire the
        // pre-existing `lost_count` disjunct, masking the predicate under test.
        rec.lost = vec![false, false, false];
        rec.pl_full = vec![50, 0, 60, 40, 55, 70]; // 6 => n_raw = 3 => no padding
        let out = revise_record_working(&rec, &site, &cfg_default(), None);
        assert_eq!(out.record_gt, (0, 2), "an in-range no-obs allele must not trigger revision");
        assert_eq!(out.revised_gq, None, "no revision => no revised GQ");
    }

    #[test]
    fn confident_non_ref_call_survives_revision_end_to_end() {
        // Sample A @346871 (PL[0]=180). Trigger fires (index 3 is past allele_map's end),
        // the padded revision selects 3/3, so record_gt stays (3,3) and the multi-ALT bail lives.
        // CLI ground truth for this sample: RNC=OO, AD censored.
        let site = UnifiedSite::test_site(346867, 346871, b"AGTG", &[b"A".to_vec()]);
        let mut rec = rv(
            (3, 3),
            vec![0, -1, -1],
            vec![false, false, false],
            Some(0),
            vec![None, None],
            Some(12),
            false,
            (346870, 346871),
        );
        rec.pl_full = vec![180, 72, 907, 255, 982, 32767, 12, 60, 75, 0];
        let out = revise_record_working(&rec, &site, &cfg_default(), None);
        assert_eq!(out.record_gt, (3, 3), "must keep the call C++ keeps -- else the OO bail is lost");
    }

    #[test]
    fn low_confidence_non_ref_call_rounds_down_end_to_end() {
        // Sample B @346871 (PL[0]=37). CLI ground truth: RNC=DD, AD emitted.
        let site = UnifiedSite::test_site(346867, 346871, b"AGTG", &[b"A".to_vec()]);
        let mut rec = rv(
            (3, 3),
            vec![0, -1, -1],
            vec![false, false, false],
            Some(0),
            vec![None, None],
            Some(3),
            false,
            (346870, 346871),
        );
        rec.pl_full = vec![37, 36, 489, 79, 532, 32767, 3, 33, 42, 0];
        let out = revise_record_working(&rec, &site, &cfg_default(), None);
        assert_eq!(out.working_gt, gt::HOM_REF, "leaves records_non00 -> no bail -> depth-gated DD");
    }

    #[test]
    fn revise_declines_dropped_allele_call_without_raw_pl() {
        // A sample @613602: `T -> TCC,<NON_REF>` GT=2/2, post-drop 1 ALT => pl_full ABSENT
        // (n_alts<=1, streaming_pipeline.rs:869). The GT calls index 2 (dropped <NON_REF>), so the
        // out-of-range trigger fires -- but without the raw PL the padded full-PL path cannot run,
        // and the biallelic fallback would revise on TCC's PL [80,89,MAX], rounding 2/2 -> 0/0 and
        // over-calling at wide STR sites (25k regression). The `!pl_full.is_empty()` guard makes
        // (B) DECLINE: the record keeps its (2,2) call and no revision fires. Without the guard
        // this asserts (0,0) and fails.
        let site = UnifiedSite::test_site(613601, 613620, b"T", &[b"TCC".to_vec()]);
        let mut rec = rv((2, 2), vec![0, 1], vec![false, false], Some(6),
                         vec![Some(0)], Some(6), false, (613601, 613602));
        rec.pl = Some(vec![80, 89, i32::MAX]); // biallelic PL for TCC; pl_full stays EMPTY
        let out = revise_record_working(&rec, &site, &cfg_default(), None);
        assert_eq!(out.record_gt, (2, 2), "no raw PL => (B) must decline, not revise on allele-1 PL");
        assert_eq!(out.revised_gq, None, "declined revision => no revised GQ");
    }

    // ==================================================================
    // FORMAT DP/GQ: C++ update_format_fields (genotyper_utils.h:932-975) takes the MIN over
    // the records the call used, else over every record overlapping the site, ref bands
    // included. A record without the field adds nothing; revised GQ replaces the record's.
    // ==================================================================

    /// Coverage mock: one band of fixed depth and GQ overlapping every query.
    struct BandCoverage {
        dp: u32,
        gq: u32,
    }
    impl CoverageQuery for BandCoverage {
        fn min_ref_dp_gq(&self, _sample_idx: u32, _start: u64, _end: u64) -> Option<(u32, u32)> {
            Some((self.dp, self.gq))
        }
        fn covers_range(&self, _sample_idx: u32, _start: u64, _end: u64) -> bool {
            true
        }
    }

    fn with_dp(mut rec: RecordView, dp: Option<u32>) -> RecordView {
        rec.dp = dp;
        rec
    }

    // 5k chr19:269963 s2119: GLnexus 0/0 GQ 0 DP 40 (the ref band's MIN_DP/GQ); we wrote the
    // first record's GQ 47 DP 49.
    #[test]
    fn format_hom_ref_is_min_over_records_and_ref_band() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let records = vec![
            with_dp(rv((0, 0), vec![0, -1], vec![false, false], Some(20), vec![None], Some(47), false, (90, 105)), Some(49)),
            with_dp(rv((0, 0), vec![0, -1], vec![false, false], Some(25), vec![None], Some(60), false, (100, 101)), Some(30)),
        ];
        let call = translate_genotypes(&records, &site, &BandCoverage { dp: 40, gq: 0 }, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(0), Some(0)));
        assert_eq!((call.dp, call.gq), (Some(30), Some(0)));
    }

    // A lost record that revise rounds to 0/0 contributes its revised GQ, not the gVCF's
    // (5k chr19:272619 s3011: GLnexus 37 from a raw GQ of 3).
    #[test]
    fn format_hom_ref_takes_the_revised_gq_of_a_rounded_record() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let mut lost = rv((0, 1), vec![0, -1], vec![false, false], Some(10), vec![Some(1)], Some(3), false, (100, 101));
        lost.pl = Some(vec![12, 0, 40]);
        let call = translate_genotypes(&[lost], &site, &BandCoverage { dp: 30, gq: 50 }, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(0), Some(0)));
        assert_eq!((call.dp, call.gq), (Some(8), Some(28)));
    }

    // Revision that keeps the GT still rewrites GQ (genotyper.cc:248-251); 5k chr19:324361
    // s2753: GLnexus `./0` GQ 7, we kept the raw 42.
    #[test]
    fn format_gq_is_revised_when_revision_keeps_the_gt() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let mut lost = rv((0, 1), vec![0, -1], vec![false, false], Some(5), vec![Some(4)], Some(60), false, (100, 101));
        lost.pl = Some(vec![60, 0, 200]);
        let call = translate_genotypes(&[lost], &site, &FixedCoverage(Some(5)), 0, &cfg_default(), None);
        assert_eq!(call.rnc, ['L', '.']);
        assert_eq!((call.dp, call.gq), (Some(8), Some(20)));
    }

    #[test]
    fn format_compound_het_is_min_over_both_used_records() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec(), b"G".to_vec()]);
        let records = vec![
            with_dp(rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 101)), Some(12)),
            with_dp(rv((0, 1), vec![0, 2], vec![false, false], Some(5), vec![Some(3)], Some(30), false, (100, 101)), Some(7)),
        ];
        let call = translate_genotypes(&records, &site, &BandCoverage { dp: 2, gq: 1 }, 0, &cfg_default(), None);
        assert_eq!(call.gt, (Some(1), Some(2)));
        assert_eq!((call.dp, call.gq), (Some(7), Some(30)));
    }

    // OverlappingVariants uses no record, so DP is the MIN over all of them and the band.
    #[test]
    fn format_overlapping_bail_is_min_over_all_records() {
        let site = UnifiedSite::test_site(100, 102, b"AT", &[b"C".to_vec(), b"G".to_vec()]);
        let records = vec![
            with_dp(rv((1, 2), vec![0, 1, 2], vec![false, false, false], Some(5), vec![Some(3), Some(2)], Some(50), false, (100, 102)), Some(9)),
            with_dp(rv((0, 1), vec![0, 1, -1], vec![false, false, false], Some(5), vec![Some(3), None], Some(40), false, (100, 102)), Some(6)),
        ];
        let call = translate_genotypes(&records, &site, &BandCoverage { dp: 4, gq: 99 }, 0, &cfg_default(), None);
        assert_eq!(call.rnc, ['O', 'O']);
        assert_eq!((call.dp, call.gq), (Some(4), Some(40)));
    }

    // 5k chr19:300038 s2526: the only record is `.|.` with no DP or GQ field, so GLnexus has
    // no value to take; we wrote DP 0.
    #[test]
    fn format_is_missing_when_the_used_record_has_no_dp_or_gq() {
        let site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        let bare = with_dp(rv((0xFF, 0xFF), vec![0, 1], vec![false, false], None, vec![None], None, false, (99, 101)), None);
        let call = translate_genotypes(&[bare], &site, &BandCoverage { dp: 9, gq: 12 }, 0, &cfg_default(), None);
        assert_eq!(call.gt, (None, None));
        assert_eq!((call.dp, call.gq), (None, None));
    }

    // MonoallelicSite with no carrier uses no record: GLnexus reports the MIN over all of
    // them and the band (5k: 847k cells we left blank).
    #[test]
    fn format_mono_no_carrier_is_min_over_all_records() {
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let other = rv((0, 1), vec![0, -1], vec![false, false], Some(5), vec![Some(3)], Some(15), false, (100, 101));
        let call = translate_monoallelic(&[other], &site, &BandCoverage { dp: 3, gq: 30 }, 0, &cfg_default(), None);
        assert_eq!(call.rnc, ['1', '1']);
        assert_eq!((call.dp, call.gq), (Some(3), Some(15)));
    }

    // C++ never revises for a lost allele at a monoallelic site (genotyper.cc:146-152), so a
    // non-carrier keeps its gVCF GQ (5k chr19:182944 s4410: `ATAT>A` GQ 18, we revised it to 22).
    #[test]
    fn format_mono_keeps_the_gq_of_a_lost_allele_record() {
        let mut site = UnifiedSite::test_site(100, 131, &[b'T'; 31], &[b"T".to_vec()]);
        site.monoallelic = true;
        let mut other = with_dp(rv((0, 1), vec![0, -1], vec![false, true], Some(26), vec![Some(3)], Some(18), false, (126, 130)), Some(29));
        other.pl = Some(vec![18, 0, 1082]);
        let call = translate_monoallelic(&[other], &site, &BandCoverage { dp: 46, gq: 99 }, 0, &cfg_default(), None);
        assert_eq!(call.rnc, ['1', '1']);
        assert_eq!((call.dp, call.gq), (Some(29), Some(18)));
    }

    // Two carriers: C++ leaves the first in variant_records_used before bailing (genotyper.cc:617-620).
    #[test]
    fn format_mono_two_carriers_uses_the_first() {
        let mut site = UnifiedSite::test_site(100, 101, b"A", &[b"C".to_vec()]);
        site.monoallelic = true;
        let records = vec![
            rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(50), false, (100, 101)),
            with_dp(rv((0, 1), vec![0, 1], vec![false, false], Some(5), vec![Some(3)], Some(10), false, (100, 101)), Some(4)),
        ];
        let call = translate_monoallelic(&records, &site, &BandCoverage { dp: 1, gq: 1 }, 0, &cfg_default(), None);
        assert_eq!(call.rnc, ['O', 'O']);
        assert_eq!((call.dp, call.gq), (Some(8), Some(50)));
    }
}
