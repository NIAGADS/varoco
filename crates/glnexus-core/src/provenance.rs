//! Debug-only per-sample provenance: which branch of the columnar genotyper
//! produced a sample's call. RNC records the *reason* a haplotype was no-called,
//! but for an emitted call RNC is just N_A and carries no branch information;
//! provenance fills that gap for debugging algorithm divergences. Only emitted
//! when provenance is explicitly enabled (it is not part of production output).

/// No branch taken — the sample stayed at the default missing genotype
/// (no observation and no usable reference coverage).
pub const MISSING: u8 = 0;
/// PartialData: observation didn't span the site and coverage left gaps.
pub const PARTIAL_DATA: u8 = 1;
/// Lost alleles on both haplotypes (original hom-alt) -> missing.
pub const LOST_HOMALT: u8 = 2;
/// One lost allele (spanning or same-position), resolved by Bayesian revision.
/// No branch emits this any more (revision now folds into the half-call paths), but the
/// code stays reserved so the numeric ladder keeps matching `PROV_NAME` in
/// `scripts/compare_concordance.py`, which decodes provenance dumps by integer.
pub const LOST_REVISED: u8 = 3;
/// One lost allele, resolved as a half-call.
pub const LOST_HALFCALL: u8 = 4;
/// Overlapping-variant half-call branch.
pub const OVERLAP_HALFCALL: u8 = 5;
/// Whole-sample no-call from the total-DP gate.
pub const TOTAL_DP_GATE: u8 = 6;
/// Main observation path (includes the per-allele depth filter).
pub const MAIN_CALL: u8 = 7;
/// Main observation path at a monoallelic site.
pub const MAIN_MONOALLELIC: u8 = 8;
/// Reference-coverage fill: input reference record was itself non-called.
pub const HOMREF_INPUT_NON_CALLED: u8 = 9;
/// Reference-coverage fill: hom-ref called.
pub const HOMREF_CALLED: u8 = 10;
/// Reference-coverage fill: depth below required_dp -> no-call.
pub const HOMREF_INSUFFICIENT_DEPTH: u8 = 11;
/// Reference-coverage fill at a monoallelic site: no-observation sample with
/// spanning ref coverage (covered, called-0/0) -> MonoallelicSite RNC (`1,1`),
/// DP/GQ from coverage, GT stays MISSING. Mono's counterpart to
/// `HOMREF_CALLED`, which has no depth gate (unlike the non-mono branch) and
/// never asserts HOM_REF (mono is het-only; ref presence can't be asserted).
pub const HOMREF_MONOALLELIC: u8 = 12;
