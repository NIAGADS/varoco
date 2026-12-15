#!/usr/bin/env python3
"""
Proper CLI<->Rust genotype concordance harness.

WHY THIS EXISTS (replaces the (pos,ref)-only scripts):
  At complex multiallelic positions the CLI (and the Rust unifier) emit MULTIPLE
  records sharing the same (POS, REF) -- one NORMAL multiallelic record plus
  several per-lost-allele MONOALLELIC records, differing only by ALT. The old
  harness keyed sites by (pos,ref) -> ONE Rust site, so all CLI records at a
  position collapsed onto a single Rust site (often the wrong one), manufacturing
  spurious mismatches. It also used `startswith` sample matching, which silently
  mis-mapped 108 samples whose names are prefixes of others.

WHAT THIS DOES INSTEAD (all facts verified against data/code):
  * Sample map: strip Rust name at '_vcpa' == CLI name, exact 1:1 bijection.
  * Rust sites: row i of unified_sites.parquet == row i of genotypes_columnar
    (verified: start/end arrays identical row-for-row). (start,end) is NOT unique
    at mono sites, so we rely on row index, never a join.
  * GT encoding (columnar_genotyper.rs:74): u16 = a1 | (a2<<8); 0xFF=missing; 0=ref.
  * RNC: per-haplotype 2-char ASCII (low byte = first allele's reason).
  * Pairing: per (pos0, ref) bucket, pair CLI PRIMARY (max-ALT record) with the
    Rust NORMAL site (monoallelic=False), and pair each CLI MONO record with the
    Rust MONO site carrying the SAME single ALT string. Unpaired records on either
    side are compared against an implicit all-no-call (they are real divergences:
    a site one tool emitted and the other did not).
  * GT comparison is by ALLELE STRING (ref/alt sequence), not allele index, so it
    is robust to ALT-order differences and to allele-set differences between paired
    records. Genotypes are canonicalised to a sorted (id_lo, id_hi) pair in a shared
    per-pair allele-id space; missing slot = -1.

OUTPUT: overall concordance, called-cell concordance, mismatch breakdown by
category x record-kind, and RNC buckets for under/over-calls and structural
pairing stats.
"""
import sys, subprocess, gc, os, math
from collections import Counter, defaultdict
import numpy as np
import polars as pl
from cyvcf2 import VCF

pos_args = [a for a in sys.argv[1:] if not a.startswith("--")]
RUST = pos_args[0] if len(pos_args) > 0 else "test_chr19_small_streaming_5k_realign"
CLI  = pos_args[1] if len(pos_args) > 1 else "glnexus_cli_small_output_5k/result_5k.bcf"

# Serializer-oracle mode: with --rust-vcf=<our exported .vcf.gz|.bcf>, the Rust genotype cells
# (REF/ALT/GT/RNC) are read from that SERIALIZED varoco-export file instead of the columnar
# parquet, so the comparison validates build_record's serialization against the CLI reference, not
# just the store. `monos`/`starts` still come from the store dir (structural pairing metadata,
# row-aligned; the loader verifies every VCF POS against the store row-for-row so a reordered or
# truncated file errors out rather than being silently realigned). RNC never affects the
# match/mismatch floor (GT-only), so a best-effort RNC parse suffices for the descriptive buckets.
RUST_VCF = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--rust-vcf=")), None)

def dec(x):
    return x.decode() if isinstance(x, (bytes, bytearray)) else x

def _rnc_u16_from_rec(rec, n, default_u16):
    """Best-effort per-sample RNC -> u16 (low byte = hap0 char, high byte = hap1 char). Falls back
    to '..' on any parse miss; RNC only labels descriptive buckets, never the concordance floor."""
    try:
        raw = rec.format("RNC")
    except Exception:
        raw = None
    out = np.full(n, default_u16, dtype=np.uint16)
    if raw is None:
        return out
    for i in range(n):
        try:
            v = raw[i]
            v = v.decode() if isinstance(v, (bytes, bytearray)) else str(v)
            v = v.replace(",", "").strip()
            c0 = v[0] if len(v) >= 1 and v[0] != "." else "."
            c1 = v[1] if len(v) >= 2 and v[1] != "." else "."
            out[i] = ord(c0) | (ord(c1) << 8)
        except Exception:
            pass
    return out

# ---------- Rust side ----------
print(f"[load] Rust dir: {RUST}", file=sys.stderr)
sites = pl.read_parquet(f"{RUST}/unified_sites.parquet",
                        columns=["start", "end", "ref_allele", "alt_alleles", "monoallelic"])
n_sites = sites.height
starts = sites["start"].to_list()
refs   = [dec(r) for r in sites["ref_allele"].to_list()]
altss  = [[dec(a) for a in row] for row in sites["alt_alleles"].to_list()]
monos  = sites["monoallelic"].to_list()

# ---------- AD sidecar (Task 9): format_fields.parquet, --liftover-fields ----------
# Optional, row-aligned with unified_sites/genotypes_columnar (Task 4/aefe135). Reported as a
# SEPARATE count from the GT floor -- never folded into total_cells/match_cells above. Absent
# in most runs (opt-in `--liftover-fields`), in which case AD comparison is skipped entirely.
_AD_PATH = f"{RUST}/format_fields.parquet"
HAVE_AD = os.path.exists(_AD_PATH)
# PL (Task 5, PL slice): SAME sidecar file, a `pl` column added alongside `ad` (Task 2 of this
# slice). Older sidecars written before that change have `ad` but no `pl` -- HAVE_PL requires
# both the file AND the column, so those runs degrade gracefully to "PL: skipped" rather than
# erroring. Reported as its OWN separate count, never folded into the GT floor or AD counters.
HAVE_PL = False
# SB (Stage 2c, Task 4/SB slice): SAME sidecar file again, an `sb` column added alongside
# `ad`/`pl`. Same graceful-degrade rule as HAVE_PL: older sidecars without `sb` fall back to
# "SB: skipped" rather than erroring. Reported as its OWN separate count, never folded into the
# GT floor or the AD/PL counters.
HAVE_SB = False
_ad_columns = ["start", "end", "ad"]
if HAVE_AD:
    import pyarrow.parquet as pq
    _ad_meta_pf = pq.ParquetFile(_AD_PATH)
    _ad_sidecar_rows = _ad_meta_pf.metadata.num_rows
    if _ad_sidecar_rows != n_sites:
        raise SystemExit(f"[ad] format_fields.parquet has {_ad_sidecar_rows} rows but store "
                          f"has {n_sites} sites (stale/mismatched sidecar)")
    HAVE_PL = "pl" in _ad_meta_pf.schema_arrow.names
    if HAVE_PL:
        _ad_columns.append("pl")
    HAVE_SB = "sb" in _ad_meta_pf.schema_arrow.names
    if HAVE_SB:
        _ad_columns.append("sb")
    _ad_row_group_rows = [_ad_meta_pf.metadata.row_group(i).num_rows
                           for i in range(_ad_meta_pf.num_row_groups)]
    _ad_row_group_cum = np.concatenate(([0], np.cumsum(_ad_row_group_rows)))
    del _ad_meta_pf
    ends = sites["end"].to_list()
    print(f"[load] AD sidecar: {_AD_PATH} ({_ad_sidecar_rows} rows, "
          f"{len(_ad_row_group_rows)} row groups)", file=sys.stderr)
    if HAVE_PL:
        print(f"[load] PL sidecar: {_AD_PATH} ('pl' column present)", file=sys.stderr)
    else:
        print("PL: sidecar present but no 'pl' column, skipped", file=sys.stderr)
    if HAVE_SB:
        print(f"[load] SB sidecar: {_AD_PATH} ('sb' column present)", file=sys.stderr)
    else:
        print("SB: sidecar present but no 'sb' column, skipped", file=sys.stderr)
else:
    print("AD: sidecar not present, skipped", file=sys.stderr)
    print("PL: sidecar not present, skipped", file=sys.stderr)
    print("SB: sidecar not present, skipped", file=sys.stderr)

# Per-process lazy pyarrow.ParquetFile handle + a sliding BATCH cache. `_ad_pf` is opened lazily
# (on first get_ad_row() call), NEVER before the sharded driver forks, so each forked worker
# opens its own file descriptor -- sharing one open handle's seek position across forked
# processes would race on concurrent reads. Access is by global site row index, mirroring
# Rust's own PairedReader (decode.rs).
#
# The cache holds ONE BATCH, never a whole row group: `read_row_group` decompresses an entire
# row group into Arrow memory, which for this sidecar's nested list<list<int>> columns is ~8x
# its encoded parquet size (a 0.58 GB row group -> 4.58 GB resident, 7.49 GB transient peak).
# Every forked worker held its own copy, so 36 workers alone cost ~165 GB and filled swap.
# `iter_batches` streams instead: the same row group costs 0.62 GB peak at 64 rows/batch.
# Values are identical either way -- this is purely how much is resident at once.
#
# Row groups are scanned monotonically per shard (CLI records ascend by coordinate; the
# Rust-only `buckets` pass is built in ascending row order), so a forward-only iterator hits
# almost always. A backward seek (once per shard, when the Rust-only pass rewinds to the range
# start) just reopens the iterator on the containing row group -- correct, only not free.
_AD_BATCH_ROWS = 64
_ad_pf = None
_ad_cache_rg = -1
_ad_cache_tbl = None   # the current RecordBatch, covering global rows [_ad_cache_lo, _ad_cache_hi)
_ad_cache_lo = 0
_ad_cache_hi = 0
_ad_batch_iter = None

def _load_ad_cache_row(row):
    """Shared batch-cache fetch for the format_fields.parquet sidecar, used by get_ad_row,
    get_pl_row and get_sb_row (same file, same batches) -- a cache miss reads `ad`/`pl`/`sb`
    (whichever are present, via `_ad_columns`) in one call, so once a caller has touched this
    batch for AD, the PL/SB lookups for the same row are cache hits with no extra I/O.
    Returns the row's offset WITHIN `_ad_cache_tbl`, not within the row group."""
    global _ad_pf, _ad_cache_rg, _ad_cache_tbl, _ad_cache_lo, _ad_cache_hi, _ad_batch_iter
    if _ad_pf is None:
        import pyarrow.parquet as pq
        _ad_pf = pq.ParquetFile(_AD_PATH)
    if not (_ad_cache_lo <= row < _ad_cache_hi):
        rg = int(np.searchsorted(_ad_row_group_cum, row, side="right") - 1)
        rg_lo = int(_ad_row_group_cum[rg])
        if rg != _ad_cache_rg or row < _ad_cache_lo:
            _ad_batch_iter = _ad_pf.iter_batches(batch_size=_AD_BATCH_ROWS,
                                                 columns=_ad_columns, row_groups=[rg])
            _ad_cache_rg = rg
            _ad_cache_lo = _ad_cache_hi = rg_lo
            _ad_cache_tbl = None
        while not (_ad_cache_lo <= row < _ad_cache_hi and _ad_cache_tbl is not None):
            try:
                batch = next(_ad_batch_iter)
            except StopIteration:
                raise SystemExit(f"[ad/pl] row {row}: ran off the end of row group "
                                 f"{_ad_cache_rg} (sidecar row-group index is inconsistent)")
            _ad_cache_lo = _ad_cache_hi
            _ad_cache_hi = _ad_cache_lo + batch.num_rows
            _ad_cache_tbl = batch if _ad_cache_lo <= row < _ad_cache_hi else None
    local = row - _ad_cache_lo
    st = _ad_cache_tbl.column("start")[local].as_py()
    en = _ad_cache_tbl.column("end")[local].as_py()
    if st != starts[row] or en != ends[row]:
        raise SystemExit(f"[ad/pl] row {row}: sidecar (start,end)=({st},{en}) != "
                          f"store ({starts[row]},{ends[row]})")
    return local

def get_ad_row(row):
    """Decode format_fields.parquet's `ad` column for site row `row`: a python list of length
    n_samples (Rust sample order, same indexing as GT/RNC), each entry None (that sample has no
    AD data at all) or list[Optional[int]] (that sample's per-slot AD, unified-allele-indexed --
    slot 0 = REF, slot k = alt_alleles[k-1]; None slot = BCF missing `.`). Returns None if AD is
    unavailable altogether (HAVE_AD is False)."""
    if not HAVE_AD:
        return None
    local = _load_ad_cache_row(row)
    return _ad_cache_tbl.column("ad")[local].as_py()

def get_pl_row(row):
    """Decode format_fields.parquet's `pl` column for site row `row`: a python list of length
    n_samples (Rust sample order, same indexing as GT/RNC), each entry None (that sample has no
    PL data at all) or list[Optional[int]] (that sample's per-genotype PL, UNIFIED-site
    genotype-indexed -- slot g decodes to allele pair gt_alleles(g) over this site's unified
    alleles [ref_allele]+alt_alleles; None slot = BCF missing `.`). Returns None if PL is
    unavailable altogether (HAVE_PL is False)."""
    if not HAVE_PL:
        return None
    local = _load_ad_cache_row(row)
    return _ad_cache_tbl.column("pl")[local].as_py()

def get_sb_row(row):
    """Decode format_fields.parquet's `sb` column for site row `row`: a python list of length
    n_samples (Rust sample order, same indexing as GT/RNC), each entry None (that sample has no
    SB data at all) or list[Optional[int]] of length 4 (that sample's POSITIONAL strand-bias
    tuple -- not allele/genotype-indexed like AD/PL, just the raw 4 ints copied through from
    `combine_sb`/`gated_sb`; None slot = BCF missing `.`, though in practice SB is all-or-nothing
    so either all 4 slots are present or the whole sample entry is None). Returns None if SB is
    unavailable altogether (HAVE_SB is False)."""
    if not HAVE_SB:
        return None
    local = _load_ad_cache_row(row)
    return _ad_cache_tbl.column("sb")[local].as_py()

# In serializer-oracle mode, replace the store's REF/ALT (and later GT/RNC) with values parsed from
# our exported VCF, row-aligned to the store (POS verified per row). monos/starts stay from the
# store so bucket structure is identical; only the serialized cell values are under test.
if RUST_VCF:
    print(f"[load] Rust cells from SERIALIZED file: {RUST_VCF}", file=sys.stderr)
    _rv = VCF(RUST_VCF)
    refs, altss = [], []
    _gt_rows, _rnc_rows = [], []
    _rnc_default = (ord('.') | (ord('.') << 8))
    _row = -1
    for _row, _rec in enumerate(_rv):
        if _row >= n_sites or _rec.POS - 1 != starts[_row]:
            raise SystemExit(f"[rust-vcf] row {_row}: VCF POS0 {_rec.POS - 1} != store start "
                             f"{starts[_row] if _row < n_sites else 'OOB'} (serialized file not "
                             "row-aligned with the store)")
        refs.append(dec(_rec.REF))
        altss.append([dec(a) for a in _rec.ALT])
        _g = np.asarray(_rec.genotypes, dtype=np.int32)  # (n_samples, 3): a1, a2, phased
        _a1 = np.where(_g[:, 0] < 0, 0xFF, _g[:, 0]).astype(np.uint16)
        _a2 = np.where(_g[:, 1] < 0, 0xFF, _g[:, 1]).astype(np.uint16)
        _gt_rows.append(_a1 | (_a2 << 8))
        _rnc_rows.append(_rnc_u16_from_rec(_rec, _g.shape[0], _rnc_default))
    _rv.close()
    if _row + 1 != n_sites:
        raise SystemExit(f"[rust-vcf] VCF has {_row + 1} records but store has {n_sites} sites")
    GT = np.vstack(_gt_rows).astype(np.uint16)
    RNC = np.vstack(_rnc_rows).astype(np.uint16)
    PROV = None
    n_samples = GT.shape[1]
    del _gt_rows, _rnc_rows
    print(f"[load] Rust (serialized): {n_sites} sites, {n_samples} samples", file=sys.stderr)

# bucket index: (pos0, ref) -> {"normals":[(row,[alts])], "monos":{alt:row}}
buckets = defaultdict(lambda: {"normals": [], "monos": {}})
for row in range(n_sites):
    key = (starts[row], refs[row])
    if monos[row]:
        alt = altss[row][0] if altss[row] else ""
        buckets[key]["monos"][alt] = row
    else:
        buckets[key]["normals"].append((row, altss[row]))

# genotype + rnc matrices, row-aligned with `sites`
# Memory-bounded load: the full genotypes DataFrame (~86 GB decompressed at 25k x 692k) must
# never coexist with the extracted GT/RNC/PROV matrices (~86 GB) — that peaks ~190 GB and
# swap-thrashes. Read each matrix's block-columns on their own and free the source frame before
# the next, so peak stays ~(held matrices + one block-frame) (~110 GB < RAM). Arrays are
# byte-identical to a single read: same columns, same sort, same np.stack(.to_list()).
_gpath = f"{RUST}/genotypes_columnar.parquet"
_all_cols = pl.read_parquet(_gpath, n_rows=1).columns
def _block_cols(prefix):
    return sorted([c for c in _all_cols if c.startswith(prefix)],
                  key=lambda c: int(c.rsplit("_", 1)[1]))
gt_cols, rnc_cols, prov_cols = _block_cols("gt_block_"), _block_cols("rnc_block_"), _block_cols("prov_block_")
def _load_blocks(cols, dtype):
    if not cols:
        return None
    # Vectorized per-column build: explode each List(block) column to a flat Arrow buffer and
    # reshape — no Python-object materialization. (`.to_list()` creates ~billions of int objects
    # across the block-columns and is the real bottleneck at 25k+ samples, far slower than the
    # memory cost.) One block-column is resident at a time; arrays are identical to np.stack.
    parts = []
    for c in cols:
        s = pl.read_parquet(_gpath, columns=[c])[c]
        n = s.len()
        flat = s.explode().to_numpy()
        parts.append(flat.reshape(n, flat.size // n).astype(dtype, copy=False))
        del s, flat
        gc.collect()
    mat = np.concatenate(parts, axis=1)
    del parts
    gc.collect()
    return mat
if not RUST_VCF:
    GT   = _load_blocks(gt_cols,  np.uint16)
    RNC  = _load_blocks(rnc_cols, np.uint16)
    PROV = _load_blocks(prov_cols, np.uint8)
PROV_NAME = {0:"MISSING",1:"PARTIAL_DATA",2:"LOST_HOMALT",3:"LOST_REVISED",4:"LOST_HALFCALL",
             5:"OVERLAP_HALFCALL",6:"TOTAL_DP_GATE",7:"MAIN_CALL",8:"MAIN_MONOALLELIC",
             9:"HOMREF_INPUT_NON_CALLED",10:"HOMREF_CALLED",11:"HOMREF_INSUFF_DEPTH"}
n_samples = GT.shape[1]
print(f"[load] Rust: {n_sites} sites, {n_samples} samples", file=sys.stderr)

# ---------- sample map (exact 1:1, strip at _vcpa) ----------
rust_names = pl.read_parquet(f"{RUST}/sample_map.parquet").sort("sample_idx")["sample_name"].to_list()
def strip(r):
    i = r.find("_vcpa")
    return r[:i] if i >= 0 else r
rust_key = {strip(r): i for i, r in enumerate(rust_names)}
assert len(rust_key) == len(rust_names), "rust sample keys not unique after strip"
cli_samples = subprocess.run(["bcftools", "query", "-l", CLI],
                             capture_output=True, text=True).stdout.split()
cli2rust = np.empty(len(cli_samples), dtype=np.int64)
miss = 0
for ci, name in enumerate(cli_samples):
    j = rust_key.get(name, -1)
    if j < 0:
        miss += 1
    cli2rust[ci] = j
assert miss == 0, f"{miss} CLI samples unmapped"
assert len(set(cli2rust.tolist())) == len(cli_samples), "sample map not bijective"
print(f"[load] sample map: {len(cli_samples)} CLI <-> Rust, exact 1:1", file=sys.stderr)
# reverse map: rust sample_idx -> bare name (used by --dump-mismatches)
rust_idx_to_name = {i: strip(r) for i, r in enumerate(rust_names)}

def rnc_pair_from_u16(v):  # (low_char, high_char)
    return chr(v & 0xFF) + chr((v >> 8) & 0xFF)

def _rnc2_sorted(s):
    """Normalize an RNC string to a canonical sorted 2-char form for value-level comparison:
    strip noodles' render comma-join, pad/truncate to two per-haplotype chars, then sort so
    haplotype order (hap0/hap1) can't manufacture a spurious mismatch. '.' == no-reason."""
    s = (s or "").replace(",", "")
    s = (s + "..")[:2]
    return "".join(sorted(s))

def _rust_gt_context(rust_row, i):
    """Rust-side (gt_idx, gt_str, rnc, prov) for site row `rust_row`, sample `i` -- shared by the
    PL/SB mismatch dumps so a censoring divergence can be bucketed by the genotype pattern, the
    per-haplotype RNC, and the provenance that drove it."""
    rust_alleles = [refs[rust_row]] + altss[rust_row]
    g = int(GT[rust_row, i]); a1 = g & 0xFF; a2 = (g >> 8) & 0xFF
    def idx(x):
        return "." if x == 0xFF else str(x)
    def al(x):
        if x == 0xFF:
            return "."
        return rust_alleles[x] if x < len(rust_alleles) else f"?{x}"
    gt_idx = f"{idx(a1)}/{idx(a2)}"
    gt_str = f"{al(a1)}/{al(a2)}"
    rnc = rnc_pair_from_u16(int(RNC[rust_row, i]))
    prov = PROV_NAME.get(int(PROV[rust_row, i]), str(int(PROV[rust_row, i]))) if PROV is not None else ""
    return gt_idx, gt_str, rnc, prov

# ---------- comparison ----------
# counters
total_cells = 0          # every paired-record sample cell
match_cells = 0
called_cells = 0         # cells where >=1 side makes a call
called_match = 0
cat = Counter()                          # (category, kind) -> count
ad_total_cells = 0       # AD comparison (Task 9): SEPARATE from the GT floor above, never folded in
ad_match_cells = 0       # matches include equal-missing (Rust None <-> CLI '.')
ad_cat = Counter()       # (category, kind) -> count; category in {CLI_ONLY, RUST_ONLY, VALUE_DIFFER}
pl_total_cells = 0       # PL comparison (Task 5, PL slice): SEPARATE from the GT floor AND from AD,
pl_match_cells = 0       # never folded into either. Genotype-pair-aligned (see _compare_pl_cell).
pl_cat = Counter()       # (category, kind) -> count; category in {CLI_ONLY, RUST_ONLY, VALUE_DIFFER}
sb_total_cells = 0       # SB comparison (Stage 2c, Task 4/SB slice): SEPARATE from the GT floor,
sb_match_cells = 0       # AD, and PL, never folded into any of them. One cell = one sample's
sb_cat = Counter()       # whole positional 4-int vector (see _compare_sb_cell), not a per-slot cell.
rnc_total_cells = 0      # RNC comparison: SEPARATE from the GT floor (reason metadata, never folded
rnc_match_cells = 0      # in). VALUE-level (render-normalized: strip noodles' comma-join) and compared
rnc_cat = Counter()      # as a SORTED 2-char pair so haplotype order can't manufacture mismatches.
rnc_pairs = Counter()    # (cli_rnc, rust_rnc) -> count for the mismatching cells (exact order, sorted-str)
DUMP = "--examples" in sys.argv
examples = defaultdict(list)             # (category,kind) -> [(row, scol, ...)]
DUMP_CELLS = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--dump-cells=")), None)
cell_rows = []                           # list of dicts when DUMP_CELLS set
DUMP_MISMATCHES = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--dump-mismatches=")), None)
mismatch_rows = []                       # list of dicts when DUMP_MISMATCHES set
# AD-cell mismatch dump (this diagnostic): every mismatching AD SLOT (site x sample x allele)
# with full context. Rows sum to the AD mismatch total (ad_cat over CLI_ONLY/RUST_ONLY/VALUE_DIFFER).
DUMP_AD = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--dump-ad-mismatches=")), None)
ad_mismatch_rows = []
# PL/SB-cell mismatch dumps (this diagnostic, symmetric to DUMP_AD): every mismatching PL genotype
# slot / SB sample vector with full Rust-side context (GT, RNC, provenance). Rows sum to the
# respective pl_cat/sb_cat totals. RUST_ONLY rows are the censoring-divergence population.
DUMP_PL = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--dump-pl-mismatches=")), None)
pl_mismatch_rows = []
DUMP_SB = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--dump-sb-mismatches=")), None)
sb_mismatch_rows = []
# RNC-cell mismatch dump: every cell whose value-level RNC pair differs, with Rust-side context
# (GT, provenance). For root-causing the reason-code divergence (e.g. II->DD, -L->--).
DUMP_RNC = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--dump-rnc-mismatches=")), None)
rnc_mismatch_rows = []
# Re-diagnosis (2026-06-09): capture MATCHED both-no-call cells whose RNC involves
# overlap/unphased on either side. The Phase-1 blind spot was that matching-OO cells
# (CLI OO == Rust OO) are MATCHES, so the mismatch dump never saw them. This lets us
# compare the should-be-0/0 (the 466 undercalls) against the matching-OO majority.
DUMP_MATCHED_NOCALL = next((a.split("=", 1)[1] for a in sys.argv
                            if a.startswith("--dump-matched-nocall=")), None)
matched_nocall_rows = []
under_rnc = Counter()                    # (kind, cli_rnc, rust_rnc) -> count  (Rust no-call, CLI calls)
over_rnc  = Counter()                    # (kind, cli_rnc, rust_rnc) -> count  (Rust calls, CLI no-call)
differ_rnc = Counter()                   # (kind, cli_rnc, rust_rnc) -> count  (both call, differ)
prov_bucket = Counter()                  # (category, kind, cli_rnc, rust_rnc, prov_name) -> count
pairstats = Counter()

MISSING = -1
AD_MISSING = -1  # internal sentinel for "no AD value" (whole-sample-missing and per-slot-missing
                 # both collapse to this on the Rust side); real depths are always >= 0.

def _rust_ad_matrix(rust_ad_row, n_samples, r_width, rust_row):
    """Decode one site's sidecar AD row (list of length n_samples; each entry None -- that
    sample has no AD data at all -- or list[Optional[int]] of length r_width in `rust_alleles`
    order, None slot = BCF missing `.`) into a dense (n_samples, r_width) int64 array using
    AD_MISSING for any absent value. Both flavors of "absent" collapse to one sentinel because,
    for cell comparison, a whole-sample miss and a per-slot miss are equally "no value here"."""
    arr = np.full((n_samples, r_width), AD_MISSING, dtype=np.int64)
    for i, sample_ad in enumerate(rust_ad_row):
        if sample_ad is None:
            continue
        if len(sample_ad) != r_width:
            raise SystemExit(f"[ad] row {rust_row} sample {i}: AD slot count "
                              f"{len(sample_ad)} != site allele count {r_width}")
        for j, v in enumerate(sample_ad):
            if v is not None:
                arr[i, j] = v
    return arr

def _dump_ad_cells(mism_idx, aid, id2allele, rust_slot, is_ref, cli_col, rust_col,
                   cli_missing, rust_missing, rust_row, kind):
    """Append one row per mismatching AD slot cell (only called when DUMP_AD is set)."""
    rust_alleles = [refs[rust_row]] + altss[rust_row]
    n_alt = len(altss[rust_row])
    def gt_idx(i):
        g = int(GT[rust_row, i]); a1 = g & 0xFF; a2 = (g >> 8) & 0xFF
        s = lambda x: "." if x == 0xFF else str(x)
        return f"{s(a1)}/{s(a2)}"
    def gt_str(i):
        g = int(GT[rust_row, i]); a1 = g & 0xFF; a2 = (g >> 8) & 0xFF
        def a(x):
            if x == 0xFF: return "."
            return rust_alleles[x] if x < len(rust_alleles) else f"?{x}"
        return f"{a(a1)}/{a(a2)}"
    allele = id2allele.get(int(aid), "?")
    for i in mism_idx:
        i = int(i)
        if rust_missing[i] and not cli_missing[i]:
            category = "CLI_ONLY"
        elif cli_missing[i] and not rust_missing[i]:
            category = "RUST_ONLY"
        else:
            category = "VALUE_DIFFER"
        ad_mismatch_rows.append({
            "pos": int(starts[rust_row]),
            "ref": refs[rust_row],
            "n_alt": n_alt,
            "monoallelic": bool(monos[rust_row]),
            "alt_alleles": ",".join(altss[rust_row]),
            "sample_name": rust_idx_to_name.get(i, ""),
            "sample_idx": i,
            "allele": allele,
            "rust_slot": int(rust_slot),
            "is_ref_slot": bool(is_ref),
            "rust_depth": int(rust_col[i]),  # -1 == missing
            "cli_depth": int(cli_col[i]),    # -1 == missing
            "category": category,
            "kind": kind,
            "rust_gt_idx": gt_idx(i),
            "rust_gt": gt_str(i),
            "rust_rnc": rnc_pair_from_u16(int(RNC[rust_row, i])),
            "rust_prov": PROV_NAME.get(int(PROV[rust_row, i]), str(int(PROV[rust_row, i]))) if PROV is not None else "",
        })

def _compare_ad_cell(cli_ad, rust_ad_row, cli_idx2id, rust_idx2id, n_samples, rust_row, kind, idmap=None):
    """Align CLI and Rust AD by shared allele id (the same per-record `idmap` used for GT, via
    its cli_idx2id/rust_idx2id index->id arrays) and vector-compare every shared-allele slot
    across all samples. Alleles present on only one side have no id in the other's map and
    contribute no comparable AD slot (skipped entirely, not counted as any kind of match or
    mismatch). Updates the module-level ad_total_cells/ad_match_cells/ad_cat counters -- this is
    a SEPARATE tally from the GT floor (total_cells/match_cells), never folded into it."""
    global ad_total_cells, ad_match_cells
    id_to_cli_idx = {int(aid): idx for idx, aid in enumerate(cli_idx2id)}
    id_to_rust_idx = {int(aid): idx for idx, aid in enumerate(rust_idx2id)}
    shared_ids = set(id_to_cli_idx) & set(id_to_rust_idx)
    if not shared_ids:
        return
    rust_arr = _rust_ad_matrix(rust_ad_row, n_samples, len(rust_idx2id), rust_row)
    id2allele = {v: k for k, v in idmap.items()} if idmap is not None else {}
    for aid in shared_ids:
        cli_col = cli_ad[:, id_to_cli_idx[aid]]
        rust_col = rust_arr[:, id_to_rust_idx[aid]]
        cli_missing = cli_col < 0
        rust_missing = rust_col < 0
        # Rust None (per-slot or whole-sample) and CLI '.' (either missing sentinel) are
        # EQUAL-missing: not a mismatch. Only a one-sided miss or a differing present value counts.
        mismatch = (cli_missing != rust_missing) | ((~cli_missing) & (~rust_missing) & (cli_col != rust_col))
        n_mismatch = int(mismatch.sum())
        ad_total_cells += n_samples
        ad_match_cells += n_samples - n_mismatch
        if n_mismatch:
            cli_only = int((rust_missing & ~cli_missing).sum())   # CLI has a value, Rust doesn't
            rust_only = int((cli_missing & ~rust_missing).sum())  # Rust has a value, CLI doesn't
            differ = n_mismatch - cli_only - rust_only            # both present, values differ
            if cli_only:
                ad_cat[("CLI_ONLY", kind)] += cli_only
            if rust_only:
                ad_cat[("RUST_ONLY", kind)] += rust_only
            if differ:
                ad_cat[("VALUE_DIFFER", kind)] += differ
            if DUMP_AD is not None and rust_row is not None:
                _dump_ad_cells(np.where(mismatch)[0], aid, id2allele,
                               id_to_rust_idx[aid], id_to_rust_idx[aid] == 0,
                               cli_col, rust_col, cli_missing, rust_missing, rust_row, kind)

PL_MISSING = -1  # internal sentinel for "no PL value" (whole-sample-missing and per-genotype-slot
                 # missing both collapse to this on the Rust side); real Phred-scaled likelihoods
                 # are always >= 0, matching cyvcf2's CLI missing-sentinel convention for AD/PL alike.

def gt_alleles(idx):
    """Decode a VCF Number=G slot index into its unordered allele pair (a, b), a <= b, using the
    standard triangular/colex ordering idx = b*(b+1)/2 + a -- the same convention the Rust
    columnar GT packing and BCF PL encoding both use. Uses integer isqrt (not float sqrt) so it
    stays exact at large idx (many-allele sites)."""
    b = (math.isqrt(8 * idx + 1) - 1) // 2
    while b * (b + 1) // 2 > idx:
        b -= 1
    while (b + 1) * (b + 2) // 2 <= idx:
        b += 1
    a = idx - b * (b + 1) // 2
    return a, b

def _rust_pl_matrix(rust_pl_row, n_samples, g_width, rust_row):
    """Decode one site's sidecar PL row (list of length n_samples; each entry None -- that
    sample has no PL data at all -- or list[Optional[int]] of length g_width, UNIFIED-site
    genotype-indexed, None slot = BCF missing `.`) into a dense (n_samples, g_width) int64 array
    using PL_MISSING for any absent value."""
    arr = np.full((n_samples, g_width), PL_MISSING, dtype=np.int64)
    for i, sample_pl in enumerate(rust_pl_row):
        if sample_pl is None:
            continue
        if len(sample_pl) != g_width:
            raise SystemExit(f"[pl] row {rust_row} sample {i}: PL slot count "
                              f"{len(sample_pl)} != site genotype count {g_width}")
        for j, v in enumerate(sample_pl):
            if v is not None:
                arr[i, j] = v
    return arr

def _compare_pl_cell(cli_pl, rust_pl_row, cli_idx2id, rust_idx2id, n_samples, rust_row, kind):
    """Align CLI and Rust PL by GENOTYPE-PAIR identity, NOT slot position -- PL is Number=G, and
    the CLI's and Rust's G-orderings differ whenever their allele sets differ (the top divergence
    risk for this field). For each unified genotype slot g (0..g_width-1): decode its allele pair
    (a,b)=gt_alleles(g) over `rust_alleles`; map a,b to shared allele ids via rust_idx2id; if BOTH
    ids also have a CLI allele index (id_to_cli_idx, built from the same per-record `idmap` used
    for GT/AD), compute the CLI genotype slot for that SAME allele-id pair via the identical
    triangular formula -- no reverse-index scan needed, since both CLI and Rust follow the
    standard VCF Number=G colex order over their own allele lists. A genotype whose allele pair
    exists on only one side has no comparable slot and is skipped entirely (not counted as any
    kind of match or mismatch). Updates the module-level pl_total_cells/pl_match_cells/pl_cat
    counters -- a SEPARATE tally from both the GT floor and the AD counters, never folded into
    either."""
    global pl_total_cells, pl_match_cells
    id_to_cli_idx = {int(aid): idx for idx, aid in enumerate(cli_idx2id)}
    n_rust_alleles = len(rust_idx2id)
    g_width = n_rust_alleles * (n_rust_alleles + 1) // 2
    if g_width == 0:
        return
    shared_ids = set(id_to_cli_idx) & set(int(x) for x in rust_idx2id)
    if not shared_ids:
        return
    rust_arr = _rust_pl_matrix(rust_pl_row, n_samples, g_width, rust_row)
    g_cli_width = cli_pl.shape[1]
    for g in range(g_width):
        a, b = gt_alleles(g)
        if a >= n_rust_alleles or b >= n_rust_alleles:
            continue
        ida, idb = int(rust_idx2id[a]), int(rust_idx2id[b])
        if ida not in shared_ids or idb not in shared_ids:
            continue
        ca, cb = id_to_cli_idx[ida], id_to_cli_idx[idb]
        lo, hi = (ca, cb) if ca <= cb else (cb, ca)
        g_cli = hi * (hi + 1) // 2 + lo
        if g_cli >= g_cli_width:
            continue
        cli_col = cli_pl[:, g_cli]
        rust_col = rust_arr[:, g]
        cli_missing = cli_col < 0
        rust_missing = rust_col < 0
        # Rust None (per-genotype-slot or whole-sample) and CLI '.' (either missing sentinel) are
        # EQUAL-missing: not a mismatch. Only a one-sided miss or a differing present value counts.
        mismatch = (cli_missing != rust_missing) | ((~cli_missing) & (~rust_missing) & (cli_col != rust_col))
        n_mismatch = int(mismatch.sum())
        pl_total_cells += n_samples
        pl_match_cells += n_samples - n_mismatch
        if n_mismatch:
            cli_only = int((rust_missing & ~cli_missing).sum())   # CLI has a value, Rust doesn't
            rust_only = int((cli_missing & ~rust_missing).sum())  # Rust has a value, CLI doesn't
            differ = n_mismatch - cli_only - rust_only            # both present, values differ
            if cli_only:
                pl_cat[("CLI_ONLY", kind)] += cli_only
            if rust_only:
                pl_cat[("RUST_ONLY", kind)] += rust_only
            if differ:
                pl_cat[("VALUE_DIFFER", kind)] += differ
            if DUMP_PL is not None and rust_row is not None:
                for i in np.where(mismatch)[0]:
                    i = int(i)
                    if rust_missing[i] and not cli_missing[i]:
                        category = "CLI_ONLY"
                    elif cli_missing[i] and not rust_missing[i]:
                        category = "RUST_ONLY"
                    else:
                        category = "VALUE_DIFFER"
                    gt_idx, gt_str, rnc, prov = _rust_gt_context(rust_row, i)
                    pl_mismatch_rows.append({
                        "pos": int(starts[rust_row]), "ref": refs[rust_row],
                        "n_alt": len(altss[rust_row]), "monoallelic": bool(monos[rust_row]),
                        "sample_idx": i, "sample_name": rust_idx_to_name.get(i, ""),
                        "gt_slot": int(g), "gt_pair": f"{a}/{b}",
                        "rust_pl": int(rust_col[i]), "cli_pl": int(cli_col[i]),
                        "category": category, "kind": kind,
                        "rust_gt_idx": gt_idx, "rust_gt": gt_str,
                        "rust_rnc": rnc, "rust_prov": prov})

SB_MISSING = -1  # internal sentinel for "no SB value" (whole-sample-missing and per-slot-missing
                 # both collapse to this on the Rust side); real strand-bias counts are always
                 # >= 0, matching cyvcf2's CLI missing-sentinel convention for AD/PL/SB alike.
SB_WIDTH = 4     # SB is Number=4, fixed and positional -- unlike AD (Number=R) / PL (Number=G)
                 # its width never varies with allele or genotype count.

def _rust_sb_matrix(rust_sb_row, n_samples, rust_row):
    """Decode one site's sidecar SB row (list of length n_samples; each entry None -- that
    sample has no SB data at all -- or list[Optional[int]] of length SB_WIDTH=4, POSITIONAL,
    None slot = BCF missing `.`) into a dense (n_samples, 4) int64 array using SB_MISSING for
    any absent value."""
    arr = np.full((n_samples, SB_WIDTH), SB_MISSING, dtype=np.int64)
    for i, sample_sb in enumerate(rust_sb_row):
        if sample_sb is None:
            continue
        if len(sample_sb) != SB_WIDTH:
            raise SystemExit(f"[sb] row {rust_row} sample {i}: SB slot count "
                              f"{len(sample_sb)} != {SB_WIDTH}")
        for j, v in enumerate(sample_sb):
            if v is not None:
                arr[i, j] = v
    return arr

def _compare_sb_cell(cli_sb, rust_sb_row, n_samples, rust_row, kind):
    """Compare SB directly slot-for-slot, position by position -- SB is Number=4 and POSITIONAL
    (not allele/genotype-indexed like AD/PL), so unlike _compare_ad_cell/_compare_pl_cell there
    is no idmap/shared-allele-id alignment step: slot j means the same thing on both sides
    already. SB is all-or-nothing per sample (mirrors C++ combine_sb/gated_sb: a sample either
    carries a full 4-int tuple or none at all), so the comparison UNIT is the whole 4-int vector
    per sample, not each of the 4 ints separately -- a sample MATCHES iff both sides are missing,
    or both are present with all 4 ints equal. Updates the module-level
    sb_total_cells/sb_match_cells/sb_cat counters -- a SEPARATE tally from the GT floor, AD, and
    PL, never folded into any of them."""
    global sb_total_cells, sb_match_cells
    rust_arr = _rust_sb_matrix(rust_sb_row, n_samples, rust_row)
    cli_missing = (cli_sb < 0).any(axis=1)
    rust_missing = (rust_arr < 0).any(axis=1)
    both_present = (~cli_missing) & (~rust_missing)
    # Rust whole-sample-None and CLI whole-sample-missing are EQUAL-missing: not a mismatch.
    # Only a one-sided miss or a differing present 4-vector counts.
    value_differs = both_present & (cli_sb != rust_arr).any(axis=1)
    mismatch = (cli_missing != rust_missing) | value_differs
    n_mismatch = int(mismatch.sum())
    sb_total_cells += n_samples
    sb_match_cells += n_samples - n_mismatch
    if n_mismatch:
        cli_only = int((rust_missing & ~cli_missing).sum())   # CLI has a value, Rust doesn't
        rust_only = int((cli_missing & ~rust_missing).sum())  # Rust has a value, CLI doesn't
        differ = n_mismatch - cli_only - rust_only            # both present, values differ
        if cli_only:
            sb_cat[("CLI_ONLY", kind)] += cli_only
        if rust_only:
            sb_cat[("RUST_ONLY", kind)] += rust_only
        if differ:
            sb_cat[("VALUE_DIFFER", kind)] += differ
        if DUMP_SB is not None and rust_row is not None:
            for i in np.where(mismatch)[0]:
                i = int(i)
                if rust_missing[i] and not cli_missing[i]:
                    category = "CLI_ONLY"
                elif cli_missing[i] and not rust_missing[i]:
                    category = "RUST_ONLY"
                else:
                    category = "VALUE_DIFFER"
                gt_idx, gt_str, rnc, prov = _rust_gt_context(rust_row, i)
                sb_mismatch_rows.append({
                    "pos": int(starts[rust_row]), "ref": refs[rust_row],
                    "n_alt": len(altss[rust_row]), "monoallelic": bool(monos[rust_row]),
                    "sample_idx": i, "sample_name": rust_idx_to_name.get(i, ""),
                    "rust_sb": ",".join(str(int(x)) for x in rust_arr[i]),
                    "cli_sb": ",".join(str(int(x)) for x in cli_sb[i]),
                    "category": category, "kind": kind,
                    "rust_gt_idx": gt_idx, "rust_gt": gt_str,
                    "rust_rnc": rnc, "rust_prov": prov})

def compare(cli_alleles, cli_a1, cli_a2, cli_rncv, rust_row, kind, cli_ad=None, cli_pl=None, cli_sb=None):
    """Compare one paired record. cli_* are in RUST sample order (already reindexed),
    or None to denote 'CLI did not emit this record' (implicit all-no-call).
    rust_row is the genotypes row index, or None for 'Rust did not emit'.
    cli_ad (optional): CLI AD in RUST sample order, shape (n_samples, len(cli_alleles)); AD
    is only compared when BOTH sides genuinely paired a record (have_cli_record and
    have_rust_site below) -- unlike GT, an unpaired record has no comparable AD, so it is
    skipped rather than synthesizing an implicit divergence.
    cli_pl (optional): CLI PL in RUST sample order, shape (n_samples, G_cli); compared under
    the same both-sides-paired condition as cli_ad, genotype-pair-aligned (see
    _compare_pl_cell), never positionally.
    cli_sb (optional): CLI SB in RUST sample order, shape (n_samples, 4); compared under the
    same both-sides-paired condition as cli_ad/cli_pl, but POSITIONALLY (see _compare_sb_cell)
    since SB has no allele/genotype indexing to align."""
    global total_cells, match_cells, called_cells, called_match

    have_cli_record = cli_alleles is not None
    have_rust_site = rust_row is not None

    # Rust allele strings for this site
    if rust_row is not None:
        rust_alleles = [refs[rust_row]] + altss[rust_row]
        gtr = GT[rust_row]
        r_a1 = (gtr & 0xFF).astype(np.int32)
        r_a2 = ((gtr >> 8) & 0xFF).astype(np.int32)
        r_rncv = RNC[rust_row]
    else:
        rust_alleles = [cli_alleles[0]] if cli_alleles else []  # ref only
        r_a1 = np.full(n_samples, 0xFF, dtype=np.int32)
        r_a2 = np.full(n_samples, 0xFF, dtype=np.int32)
        r_rncv = None

    if cli_alleles is None:
        cli_alleles = [rust_alleles[0]] if rust_alleles else []
        cli_a1 = np.full(n_samples, MISSING, dtype=np.int32)
        cli_a2 = np.full(n_samples, MISSING, dtype=np.int32)
        cli_rncv = None

    # shared allele-string -> id
    idmap = {}
    for a in cli_alleles:
        idmap.setdefault(a, len(idmap))
    for a in rust_alleles:
        idmap.setdefault(a, len(idmap))
    cli_idx2id  = np.array([idmap[a] for a in cli_alleles],  dtype=np.int32) if cli_alleles else np.array([], np.int32)
    rust_idx2id = np.array([idmap[a] for a in rust_alleles], dtype=np.int32) if rust_alleles else np.array([], np.int32)

    if HAVE_AD and have_cli_record and have_rust_site and cli_ad is not None:
        rust_ad_row = get_ad_row(rust_row)
        if rust_ad_row is not None:
            _compare_ad_cell(cli_ad, rust_ad_row, cli_idx2id, rust_idx2id, n_samples, rust_row, kind, idmap)

    if HAVE_PL and have_cli_record and have_rust_site and cli_pl is not None:
        rust_pl_row = get_pl_row(rust_row)
        if rust_pl_row is not None:
            _compare_pl_cell(cli_pl, rust_pl_row, cli_idx2id, rust_idx2id, n_samples, rust_row, kind)

    if HAVE_SB and have_cli_record and have_rust_site and cli_sb is not None:
        rust_sb_row = get_sb_row(rust_row)
        if rust_sb_row is not None:
            _compare_sb_cell(cli_sb, rust_sb_row, n_samples, rust_row, kind)

    def map_ids(a1, a2, idx2id, missing_val):
        id1 = np.where(a1 == missing_val, -1, idx2id[np.clip(a1, 0, max(len(idx2id) - 1, 0))])
        id2 = np.where(a2 == missing_val, -1, idx2id[np.clip(a2, 0, max(len(idx2id) - 1, 0))])
        return id1.astype(np.int32), id2.astype(np.int32)

    c_id1, c_id2 = map_ids(cli_a1, cli_a2, cli_idx2id, MISSING)
    r_id1, r_id2 = map_ids(r_a1,  r_a2,  rust_idx2id, 0xFF)

    c_lo = np.minimum(c_id1, c_id2); c_hi = np.maximum(c_id1, c_id2)
    r_lo = np.minimum(r_id1, r_id2); r_hi = np.maximum(r_id1, r_id2)

    match = (c_lo == r_lo) & (c_hi == r_hi)
    c_ncall = (c_id1 >= 0).astype(np.int8) + (c_id2 >= 0).astype(np.int8)
    r_ncall = (r_id1 >= 0).astype(np.int8) + (r_id2 >= 0).astype(np.int8)
    any_call = (c_ncall > 0) | (r_ncall > 0)

    total_cells += n_samples
    match_cells += int(match.sum())
    called_cells += int(any_call.sum())
    called_match += int((match & any_call).sum())

    # RNC value-level concordance (SEPARATE from the GT floor -- reason metadata, never folded
    # in). Only when both sides paired a record (both RNC arrays present), mirroring AD/PL/SB.
    # Render-normalized (comma-stripped) and compared as a SORTED per-cell pair.
    global rnc_total_cells, rnc_match_cells
    if r_rncv is not None and cli_rncv is not None:
        r_low = (r_rncv & 0xFF).astype(np.int32)
        r_high = ((r_rncv >> 8) & 0xFF).astype(np.int32)
        r_lo = np.minimum(r_low, r_high); r_hi = np.maximum(r_low, r_high)
        # CLI RNC is a numpy str array (cyvcf2 returns <U2), object-boxed by extract(). Vectorized:
        # strip noodles' render comma-join, pad/truncate to a fixed 2 chars, then view the two UCS4
        # code points directly ('U2' == 2x uint32) -- no per-cell Python loop.
        cli_u = np.char.ljust(np.char.replace(cli_rncv.astype("U8"), ",", ""), 2, ".").astype("U2")
        c_ord = cli_u.view(np.uint32).reshape(-1, 2).astype(np.int32)
        c_lo = np.minimum(c_ord[:, 0], c_ord[:, 1]); c_hi = np.maximum(c_ord[:, 0], c_ord[:, 1])
        rnc_eq = (c_lo == r_lo) & (c_hi == r_hi)
        rnc_total_cells += n_samples
        rnc_match_cells += int(rnc_eq.sum())
        for i in np.where(~rnc_eq)[0]:
            i = int(i)
            rnc_cat[("MISMATCH", kind)] += 1
            rnc_pairs[(chr(c_lo[i]) + chr(c_hi[i]), chr(r_lo[i]) + chr(r_hi[i]))] += 1
            if DUMP_RNC is not None and rust_row is not None:
                gt_idx, gt_str, _rnc, prov = _rust_gt_context(rust_row, i)
                rnc_mismatch_rows.append({
                    "pos": int(starts[rust_row]), "ref": refs[rust_row],
                    "n_alt": len(altss[rust_row]), "monoallelic": bool(monos[rust_row]),
                    "sample_idx": i, "sample_name": rust_idx_to_name.get(i, ""),
                    "cli_rnc": chr(c_lo[i]) + chr(c_hi[i]),
                    "rust_rnc": chr(r_lo[i]) + chr(r_hi[i]),
                    "rust_gt_idx": gt_idx, "rust_gt": gt_str, "rust_prov": prov, "kind": kind})

    # Capture MATCHED both-no-call cells where overlap/unphased is involved (Population B).
    if (DUMP_MATCHED_NOCALL is not None and rust_row is not None
            and r_rncv is not None and cli_rncv is not None):
        both_nocall = (c_ncall == 0) & (r_ncall == 0) & match
        for i in np.where(both_nocall)[0]:
            crnc = dec(cli_rncv[i]); rrnc = rnc_pair_from_u16(int(r_rncv[i]))
            if ("O" in crnc) or ("U" in crnc) or ("O" in rrnc) or ("U" in rrnc):
                matched_nocall_rows.append({
                    "row": int(rust_row), "sample_idx": int(i), "kind": kind,
                    "cli_rnc": crnc, "rust_rnc": rrnc,
                    "prov": (PROV_NAME.get(int(PROV[rust_row, i]), str(int(PROV[rust_row, i])))
                             if PROV is not None else ""),
                    "start": starts[rust_row], "ref": refs[rust_row]})

    mism = np.where(~match)[0]
    if mism.size == 0:
        return
    # classify mismatches (small set) with RNC bucketing
    def cli_rnc(i):
        return cli_rncv[i] if cli_rncv is not None else "__"
    def rust_rnc(i):
        return rnc_pair_from_u16(int(r_rncv[i])) if r_rncv is not None else "__"
    id2allele = {v: k for k, v in idmap.items()}
    def gtstr(id1, id2):
        def a(x): return "." if x < 0 else id2allele[x]
        return f"{a(id1)}/{a(id2)}"
    for i in mism:
        cn = c_ncall[i]; rn = r_ncall[i]
        if rn == 0 and cn > 0:
            category = "UNDERCALL"; under_rnc[(kind, cli_rnc(i), rust_rnc(i))] += 1
        elif cn == 0 and rn > 0:
            category = "OVERCALL"; over_rnc[(kind, cli_rnc(i), rust_rnc(i))] += 1
        else:
            cli_set = frozenset(x for x in (c_id1[i], c_id2[i]) if x >= 0)
            rust_set = frozenset(x for x in (r_id1[i], r_id2[i]) if x >= 0)
            category = "PARTIAL" if cli_set == rust_set else "ALLELE_DIFFER"
            differ_rnc[(kind, cli_rnc(i), rust_rnc(i))] += 1
        cat[(category, kind)] += 1
        if PROV is not None and rust_row is not None:
            prov_bucket[(category, kind, cli_rnc(i), rust_rnc(i),
                         PROV_NAME.get(int(PROV[rust_row, i]), str(int(PROV[rust_row, i]))))] += 1
        if DUMP and len(examples[(category, kind)]) < 4:
            examples[(category, kind)].append((
                rust_row, int(i),
                gtstr(int(c_id1[i]), int(c_id2[i])), cli_rnc(i),
                gtstr(int(r_id1[i]), int(r_id2[i])), rust_rnc(i)))
        if DUMP_CELLS is not None and rust_row is not None:
            cell_rows.append({
                "row": int(rust_row), "sample_idx": int(i),
                "category": category, "kind": kind,
                "cli_rnc": cli_rnc(i), "rust_rnc": rust_rnc(i),
                "prov": PROV_NAME.get(int(PROV[rust_row, i]), str(int(PROV[rust_row, i]))) if PROV is not None else "",
                "cli_gt": gtstr(int(c_id1[i]), int(c_id2[i])),
                "rust_gt": gtstr(int(r_id1[i]), int(r_id2[i])),
                "start": starts[rust_row], "ref": refs[rust_row]})
        if DUMP_MISMATCHES is not None and rust_row is not None:
            prov_int = int(PROV[rust_row, i]) if PROV is not None else -1
            mismatch_rows.append({
                "pos": starts[rust_row],
                "ref": refs[rust_row],
                "sample_name": rust_idx_to_name.get(int(i), ""),
                "sample_idx": int(i),
                "category": category,
                "kind": kind,
                "cli_gt": gtstr(int(c_id1[i]), int(c_id2[i])),
                "rust_gt": gtstr(int(r_id1[i]), int(r_id2[i])),
                "cli_rnc": cli_rnc(i),
                "rust_rnc": rust_rnc(i),
                "rust_prov": prov_int})

def reindex(arr_cli_order):
    out = np.empty_like(arr_cli_order)
    out[cli2rust] = arr_cli_order
    return out

def extract(rec):
    """Pull all needed data out of a cyvcf2 record IMMEDIATELY (cyvcf2 may reuse
    the Variant object across iterations). Returns dict in RUST sample order."""
    gg = rec.genotypes
    a1 = np.fromiter((x[0] for x in gg), count=len(gg), dtype=np.int32)
    a2 = np.fromiter((x[1] for x in gg), count=len(gg), dtype=np.int32)
    rncv = np.array(rec.format("RNC"), dtype=object)
    # AD (Number=R, int32) only pulled when the Rust sidecar exists (Task 9) -- otherwise this
    # is dead work on every CLI record. cyvcf2's missing sentinels (bcf_int32_missing
    # -2147483648, bcf_int32_vector_end -2147483647) are both < 0; real depths are always >= 0,
    # so `< 0` is a sufficient and empirically-verified missing test (see task-9-report.md).
    ad = None
    if HAVE_AD:
        raw_ad = rec.format("AD")
        if raw_ad is not None:
            ad = reindex(np.asarray(raw_ad))
    # PL (Number=G, int32; Task 5, PL slice) -- same missing-sentinel convention as AD above
    # (cyvcf2's bcf_int32_missing/bcf_int32_vector_end are both < 0; real Phred-scaled
    # likelihoods are always >= 0). Only pulled when the Rust sidecar has a `pl` column.
    pl_arr = None
    if HAVE_PL:
        raw_pl = rec.format("PL")
        if raw_pl is not None:
            pl_arr = reindex(np.asarray(raw_pl))
    # SB (Number=4, int32; Stage 2c, Task 4/SB slice) -- same missing-sentinel convention as
    # AD/PL above (cyvcf2's bcf_int32_missing/bcf_int32_vector_end are both < 0; real strand-bias
    # counts are always >= 0). Only pulled when the Rust sidecar has an `sb` column.
    sb_arr = None
    if HAVE_SB:
        raw_sb = rec.format("SB")
        if raw_sb is not None:
            sb_arr = reindex(np.asarray(raw_sb))
    return {"ref": rec.REF, "alt": list(rec.ALT),
            "a1": reindex(a1), "a2": reindex(a2), "rnc": reindex(rncv),
            "ad": ad, "pl": pl_arr, "sb": sb_arr}

def pair_normal(crec, rust_normal_row):
    c_alleles = [crec["ref"]] + crec["alt"] if crec else None
    compare(c_alleles,
            crec["a1"] if crec else None, crec["a2"] if crec else None,
            crec["rnc"] if crec else None, rust_normal_row, "normal",
            crec["ad"] if crec else None, crec["pl"] if crec else None,
            crec["sb"] if crec else None)

def pair_mono(crec, rrow):
    c_alleles = [crec["ref"]] + crec["alt"] if crec else None
    compare(c_alleles,
            crec["a1"] if crec else None, crec["a2"] if crec else None,
            crec["rnc"] if crec else None, rrow, "mono",
            crec["ad"] if crec else None, crec["pl"] if crec else None,
            crec["sb"] if crec else None)

def process_pos_group(pos, recs):
    """recs: list of extracted-record dicts all at the same POS."""
    pos0 = pos - 1
    by_ref = defaultdict(list)
    for rec in recs:
        by_ref[rec["ref"]].append(rec)
    for ref, group in by_ref.items():
        bucket = buckets.get((pos0, ref), {"normals": [], "monos": {}})
        rust_normals = bucket["normals"]
        rust_monos = dict(bucket["monos"])  # consume copy

        # 1) MONO PAIRING FIRST: any CLI record whose single ALT matches a Rust
        #    mono site's ALT is a mono record, regardless of bucket position.
        remaining = []
        for rec in group:
            if len(rec["alt"]) == 1 and rec["alt"][0] in rust_monos:
                rrow = rust_monos.pop(rec["alt"][0])
                pairstats["mono_pairs"] += 1
                pair_mono(rec, rrow)
            else:
                remaining.append(rec)

        # 2) NORMAL PAIRING: remaining CLI primary (max ALT) <-> Rust normal site.
        rust_normal_row = rust_normals[0][0] if rust_normals else None
        cli_primary = max(remaining, key=lambda r: len(r["alt"])) if remaining else None
        if cli_primary is not None:
            remaining.remove(cli_primary)
        if cli_primary is not None and rust_normal_row is not None:
            pairstats["normal_pairs"] += 1
            pair_normal(cli_primary, rust_normal_row)
        elif cli_primary is not None and rust_normal_row is None:
            pairstats["cli_normal_no_rust"] += 1
            pair_normal(cli_primary, None)
        elif cli_primary is None and rust_normal_row is not None:
            pairstats["rust_normal_no_cli"] += 1
            pair_normal(None, rust_normal_row)

        # 3) leftover unmatched CLI records (rare)
        for rec in remaining:
            kind = "mono" if len(rec["alt"]) == 1 else "normal"
            pairstats["cli_extra_unmatched"] += 1
            compare([rec["ref"]] + rec["alt"], rec["a1"], rec["a2"], rec["rnc"], None, kind,
                    rec["ad"], rec["pl"], rec["sb"])

        # 4) leftover Rust mono sites (no CLI counterpart)
        for alt, rrow in rust_monos.items():
            pairstats["rust_mono_only"] += 1
            pair_mono(None, rrow)

        # extra Rust normal sites (>1 at a bucket; unusual)
        for (row, _alts) in rust_normals[1:]:
            pairstats["extra_rust_normal_unmatched"] += 1
            pair_normal(None, row)

# ---------- sharded driver (parallel over genomic coordinate) ----------
# Matching is exact (pos0, ref) and the Rust-only pass is keyed per-position, so a
# partition of pos0-space into contiguous ranges has NO boundary effects: every
# (CLI record, site) pair and every Rust-only site belongs to exactly one shard.
# Workers are FORKED (Linux COW), so the ~86 GB GT/RNC/PROV arrays are shared
# read-only (numpy data buffers aren't refcount-touched on read) — only the BCF parse
# (the single-thread bottleneck) is parallelized. Counters are merged across shards.
import multiprocessing as _mp

_CNT_KEYS = ("cat", "under_rnc", "over_rnc", "differ_rnc", "prov_bucket", "pairstats",
             "ad_cat", "pl_cat", "sb_cat", "rnc_cat", "rnc_pairs")
_LIST_KEYS = ("cell_rows", "mismatch_rows", "matched_nocall_rows", "ad_mismatch_rows",
              "pl_mismatch_rows", "sb_mismatch_rows", "rnc_mismatch_rows")

def _snapshot(nrec):
    g = globals()
    snap = {"total_cells": total_cells, "match_cells": match_cells,
            "called_cells": called_cells, "called_match": called_match, "nrec": nrec,
            "ad_total_cells": ad_total_cells, "ad_match_cells": ad_match_cells,
            "pl_total_cells": pl_total_cells, "pl_match_cells": pl_match_cells,
            "sb_total_cells": sb_total_cells, "sb_match_cells": sb_match_cells,
            "rnc_total_cells": rnc_total_cells, "rnc_match_cells": rnc_match_cells}
    snap.update({k: dict(g[k]) for k in _CNT_KEYS})
    snap.update({k: list(g[k]) for k in _LIST_KEYS})
    return snap

def run_shard(rng):
    """Process CLI records and Rust-only sites whose pos0 is in [lo, hi). In a forked
    worker the mutated counters are this process's private (COW) copies; returns a snapshot."""
    global total_cells, match_cells, called_cells, called_match
    lo, hi = rng
    seen_keys = set()
    cur_pos = None
    cur_recs = []
    nrec = 0
    for rec in VCF(CLI)(f"{CHROM}:{lo + 1}-{hi}"):
        p0 = rec.POS - 1
        if not (lo <= p0 < hi):          # spanning record from an adjacent shard
            continue
        nrec += 1
        if rec.POS != cur_pos:
            if cur_recs:
                process_pos_group(cur_pos, cur_recs)
            cur_pos = rec.POS
            cur_recs = []
        cur_recs.append(extract(rec))
        seen_keys.add((p0, rec.REF))
    if cur_recs:
        process_pos_group(cur_pos, cur_recs)
    for key in buckets:                  # Rust buckets never present in CLI, this range only
        if key not in seen_keys and lo <= key[0] < hi:
            b = buckets[key]
            for (row, _alts) in b["normals"]:
                pairstats["rust_normal_only_bucket"] += 1
                compare(None, None, None, None, row, "normal")
            for alt, row in b["monos"].items():
                pairstats["rust_mono_only_bucket"] += 1
                compare(None, None, None, None, row, "mono")
    return _snapshot(nrec)

# chromosome name for region fetch (single-contig run)
_v0 = VCF(CLI)
CHROM = _v0.seqnames[0] if _v0.seqnames else "chr19"
for _r in _v0:
    CHROM = _r.CHROM
    break
_v0.close()

JOBS = next((int(a.split("=", 1)[1]) for a in sys.argv if a.startswith("--jobs=")), os.cpu_count() or 1)
# contiguous pos0 ranges balanced by site count; never split sites that share a start.
_starts = sites["start"].to_numpy()
_n = len(_starts)
_bounds = [0]
for _g in range(1, JOBS):
    _idx = _g * _n // JOBS
    while 0 < _idx < _n and _starts[_idx] == _starts[_idx - 1]:
        _idx += 1
    if _idx > _bounds[-1]:
        _bounds.append(_idx)
_bounds.append(_n)
_ranges = []
for _i in range(len(_bounds) - 1):
    _rlo, _rhi = _bounds[_i], _bounds[_i + 1]
    if _rlo >= _rhi:
        continue
    _lo = 0 if _i == 0 else int(_starts[_rlo])
    _hi = ((1 << 31) - 1) if _rhi >= _n else int(_starts[_rhi])
    _ranges.append((_lo, _hi))

if JOBS > 1 and len(_ranges) > 1:
    _mp.set_start_method("fork", force=True)
    with _mp.Pool(min(JOBS, len(_ranges))) as _pool:
        _snaps = _pool.map(run_shard, _ranges)
else:
    _snaps = [run_shard((0, (1 << 31) - 1))]

# merge shard snapshots into module globals for the report
total_cells = match_cells = called_cells = called_match = 0
ad_total_cells = ad_match_cells = 0
pl_total_cells = pl_match_cells = 0
sb_total_cells = sb_match_cells = 0
rnc_total_cells = rnc_match_cells = 0
for _k in _CNT_KEYS:
    globals()[_k].clear()
for _k in _LIST_KEYS:
    globals()[_k].clear()
_nrec_total = 0
for _s in _snaps:
    total_cells += _s["total_cells"]
    match_cells += _s["match_cells"]
    called_cells += _s["called_cells"]
    called_match += _s["called_match"]
    ad_total_cells += _s["ad_total_cells"]
    ad_match_cells += _s["ad_match_cells"]
    pl_total_cells += _s["pl_total_cells"]
    pl_match_cells += _s["pl_match_cells"]
    sb_total_cells += _s["sb_total_cells"]
    sb_match_cells += _s["sb_match_cells"]
    rnc_total_cells += _s["rnc_total_cells"]
    rnc_match_cells += _s["rnc_match_cells"]
    _nrec_total += _s["nrec"]
    for _k in _CNT_KEYS:
        globals()[_k].update(_s[_k])
    for _k in _LIST_KEYS:
        globals()[_k].extend(_s[_k])
print(f"[stream] processed {_nrec_total} CLI records over {len(_ranges)} shard(s) x {JOBS} jobs", file=sys.stderr)

# ---------- report ----------
mismatch_cells = total_cells - match_cells
print("\n" + "=" * 72)
print("CONCORDANCE (allele-string aware, record-paired)")
if RUST_VCF:
    print(f"Rust cells from SERIALIZED file: {RUST_VCF}  (build_record serializer oracle)")
else:
    print(f"Rust cells from columnar store: {RUST}")
print(f"CLI reference: {CLI}")
print("=" * 72)
print(f"Total paired-record cells : {total_cells:,}")
print(f"  matches                 : {match_cells:,}  ({100*match_cells/total_cells:.4f}%)")
print(f"  mismatches              : {mismatch_cells:,}  ({100*mismatch_cells/total_cells:.4f}%)")
print(f"Called cells (>=1 side calls): {called_cells:,}")
print(f"  matches                 : {called_match:,}  ({100*called_match/max(called_cells,1):.4f}%)")
print(f"  mismatches              : {called_cells-called_match:,}  ({100*(called_cells-called_match)/max(called_cells,1):.4f}%)")

print("\nMismatch breakdown by category x record-kind:")
for (c, k), v in sorted(cat.items(), key=lambda x: -x[1]):
    print(f"  {c:14s} {k:7s} {v:,}")

print("\n" + "=" * 72)
print("AD (per-allele depth) CELL COMPARISON -- SEPARATE from the GT floor above,")
print("never folded into total_cells/match_cells/mismatch_cells.")
if HAVE_AD:
    ad_mismatches = ad_total_cells - ad_match_cells
    print(f"AD sidecar: {RUST}/format_fields.parquet")
    print(f"AD cells compared (shared-allele slots): {ad_total_cells:,}")
    if ad_total_cells:
        print(f"  matches (incl. equal-missing)         : {ad_match_cells:,}  "
              f"({100*ad_match_cells/ad_total_cells:.4f}%)")
    print(f"AD mismatches: {ad_mismatches:,}"
          + (f"  ({100*ad_mismatches/ad_total_cells:.4f}%)" if ad_total_cells else ""))
    print("AD mismatch breakdown by category x record-kind:")
    for (c, k), v in sorted(ad_cat.items(), key=lambda x: -x[1]):
        print(f"  {c:14s} {k:7s} {v:,}")
else:
    print("AD: sidecar not present, skipped")
print("=" * 72)

print("\n" + "=" * 72)
print("PL (genotype likelihood) CELL COMPARISON -- SEPARATE from the GT floor and AD above,")
print("never folded into total_cells/match_cells/mismatch_cells or ad_total_cells/ad_match_cells.")
print("Aligned by GENOTYPE-PAIR identity (Number=G reordering-safe), not slot position.")
if HAVE_PL:
    pl_mismatches = pl_total_cells - pl_match_cells
    print(f"PL sidecar: {RUST}/format_fields.parquet ('pl' column)")
    print(f"PL cells compared (shared-genotype slots): {pl_total_cells:,}")
    if pl_total_cells:
        print(f"  matches (incl. equal-missing)         : {pl_match_cells:,}  "
              f"({100*pl_match_cells/pl_total_cells:.4f}%)")
    print(f"PL mismatches: {pl_mismatches:,}"
          + (f"  ({100*pl_mismatches/pl_total_cells:.4f}%)" if pl_total_cells else ""))
    print("PL mismatch breakdown by category x record-kind:")
    for (c, k), v in sorted(pl_cat.items(), key=lambda x: -x[1]):
        print(f"  {c:14s} {k:7s} {v:,}")
elif HAVE_AD:
    print("PL: sidecar present but no 'pl' column, skipped")
else:
    print("PL: sidecar not present, skipped")
print("=" * 72)

print("\n" + "=" * 72)
print("SB (strand bias) CELL COMPARISON -- SEPARATE from the GT floor, AD, and PL above,")
print("never folded into total_cells/match_cells/mismatch_cells or ad_*/pl_* counters.")
print("Number=4, POSITIONAL (not allele/genotype-indexed): one cell = one sample's whole")
print("4-int vector, all-or-nothing (mirrors C++ combine_sb/gated_sb).")
if HAVE_SB:
    sb_mismatches = sb_total_cells - sb_match_cells
    print(f"SB sidecar: {RUST}/format_fields.parquet ('sb' column)")
    print(f"SB cells compared (site x sample): {sb_total_cells:,}")
    if sb_total_cells:
        print(f"  matches (incl. equal-missing)         : {sb_match_cells:,}  "
              f"({100*sb_match_cells/sb_total_cells:.4f}%)")
    print(f"SB mismatches: {sb_mismatches:,}"
          + (f"  ({100*sb_mismatches/sb_total_cells:.4f}%)" if sb_total_cells else ""))
    print("SB mismatch breakdown by category x record-kind:")
    for (c, k), v in sorted(sb_cat.items(), key=lambda x: -x[1]):
        print(f"  {c:14s} {k:7s} {v:,}")
elif HAVE_AD or HAVE_PL:
    print("SB: sidecar present but no 'sb' column, skipped")
else:
    print("SB: sidecar not present, skipped")
print("=" * 72)

print("\n" + "=" * 72)
print("RNC (reason for no-call) CELL COMPARISON -- SEPARATE from the GT floor and the AD/PL/SB")
print("comparisons; never folded into any of them. VALUE-level (render-normalized: noodles'")
print("comma-join stripped) and compared as a SORTED per-cell 2-char pair (haplotype-order-safe).")
rnc_mismatches = rnc_total_cells - rnc_match_cells
print(f"RNC cells compared (both sides paired a record): {rnc_total_cells:,}")
if rnc_total_cells:
    print(f"  matches (value-level)                 : {rnc_match_cells:,}  "
          f"({100*rnc_match_cells/rnc_total_cells:.4f}%)")
print(f"RNC mismatches: {rnc_mismatches:,}"
      + (f"  ({100*rnc_mismatches/rnc_total_cells:.4f}%)" if rnc_total_cells else ""))
if rnc_mismatches:
    print("RNC mismatch by record-kind:")
    for (c, k), v in sorted(rnc_cat.items(), key=lambda x: -x[1]):
        print(f"  {c:9s} {k:7s} {v:,}")
    print("RNC mismatch (cli_rnc -> rust_rnc) top 20:")
    for (crnc, rrnc), v in rnc_pairs.most_common(20):
        print(f"  cli={crnc!r:6} rust={rrnc!r:6} {v:,}")
print("=" * 72)

print("\nStructural pairing stats:")
for k, v in sorted(pairstats.items(), key=lambda x: -x[1]):
    print(f"  {k:26s} {v:,}")

def dump(title, counter, topn=25):
    print(f"\n{title} (top {topn}, fmt: kind cliRNC rustRNC count):")
    for (kind, crnc, rrnc), v in counter.most_common(topn):
        print(f"  {kind:7s} cli={crnc!r:6} rust={rrnc!r:6} {v:,}")

dump("UNDERCALL RNC buckets (Rust no-call, CLI calls)", under_rnc)
dump("OVERCALL RNC buckets (Rust calls, CLI no-call)", over_rnc)
dump("CALL-DIFFER RNC buckets (both call, differ)", differ_rnc)

if DUMP_CELLS is not None:
    pl.DataFrame(cell_rows).write_parquet(DUMP_CELLS)
    print(f"\n[dump] wrote {len(cell_rows):,} mismatch cells -> {DUMP_CELLS}", file=sys.stderr)

if DUMP_MISMATCHES is not None:
    pl.DataFrame(mismatch_rows).write_parquet(DUMP_MISMATCHES)
    print(f"[dump] wrote {len(mismatch_rows)} mismatch rows -> {DUMP_MISMATCHES}")

if DUMP_AD is not None:
    pl.DataFrame(ad_mismatch_rows).write_parquet(DUMP_AD)
    print(f"[dump] wrote {len(ad_mismatch_rows):,} AD mismatch cells -> {DUMP_AD}")
    _adc = Counter((r["category"], r["kind"]) for r in ad_mismatch_rows)
    print("[dump] AD mismatch dump category x kind census:")
    for (c, k), v in _adc.most_common():
        print(f"    {c:13s} {k:7s} {v:,}")

def _census_field_dump(rows, field_name):
    """Print a RUST_ONLY-focused census of a PL/SB mismatch dump: per-sample (deduped over
    genotype slots) counts by category, and for RUST_ONLY, by (gt_idx, rnc, prov)."""
    by_cat = Counter(r["category"] for r in rows)
    print(f"[dump] {field_name} mismatch dump category x kind census:")
    for (c, k), v in Counter((r["category"], r["kind"]) for r in rows).most_common():
        print(f"    {c:13s} {k:7s} {v:,}")
    rust_only = [r for r in rows if r["category"] == "RUST_ONLY"]
    per_sample = {(r["pos"], r["sample_idx"]) for r in rust_only}
    print(f"[dump] {field_name} RUST_ONLY: {len(rust_only):,} slot-rows over "
          f"{len(per_sample):,} distinct (pos,sample) cells")
    seen = set()
    by_gt = Counter()
    by_prov = Counter()
    for r in rust_only:
        key = (r["pos"], r["sample_idx"])
        if key in seen:
            continue
        seen.add(key)
        by_gt[(r["rust_gt_idx"], r["rust_rnc"])] += 1
        by_prov[r["rust_prov"]] += 1
    print(f"[dump] {field_name} RUST_ONLY per-sample by (gt_idx, rnc) top 15:")
    for (gt, rnc), v in by_gt.most_common(15):
        print(f"    gt={gt:5s} rnc={rnc!r:6} {v:,}")
    print(f"[dump] {field_name} RUST_ONLY per-sample by provenance:")
    for prov, v in by_prov.most_common():
        print(f"    {prov:24s} {v:,}")

if DUMP_PL is not None:
    pl.DataFrame(pl_mismatch_rows).write_parquet(DUMP_PL)
    print(f"\n[dump] wrote {len(pl_mismatch_rows):,} PL mismatch slot-rows -> {DUMP_PL}")
    _census_field_dump(pl_mismatch_rows, "PL")

if DUMP_SB is not None:
    pl.DataFrame(sb_mismatch_rows).write_parquet(DUMP_SB)
    print(f"\n[dump] wrote {len(sb_mismatch_rows):,} SB mismatch rows -> {DUMP_SB}")
    _census_field_dump(sb_mismatch_rows, "SB")

if DUMP_RNC is not None:
    pl.DataFrame(rnc_mismatch_rows).write_parquet(DUMP_RNC)
    print(f"\n[dump] wrote {len(rnc_mismatch_rows):,} RNC mismatch rows -> {DUMP_RNC}")
    _pairs = Counter((r["cli_rnc"], r["rust_rnc"], r["rust_prov"]) for r in rnc_mismatch_rows)
    print("[dump] RNC mismatch (cli, rust, rust_prov) top 15:")
    for (crnc, rrnc, prov), v in _pairs.most_common(15):
        print(f"    cli={crnc!r:5} rust={rrnc!r:5} prov={prov:22s} {v:,}")

if DUMP_MATCHED_NOCALL is not None:
    pl.DataFrame(matched_nocall_rows).write_parquet(DUMP_MATCHED_NOCALL)
    print(f"\n[dump] wrote {len(matched_nocall_rows):,} matched no-call (overlap/unphased) "
          f"cells -> {DUMP_MATCHED_NOCALL}", file=sys.stderr)
    # quick RNC-pair census of the matched no-call population
    _census = Counter((r["cli_rnc"], r["rust_rnc"]) for r in matched_nocall_rows)
    print("  matched-no-call RNC pairs (cli,rust) top 15:", file=sys.stderr)
    for (crnc, rrnc), v in _census.most_common(15):
        print(f"    cli={crnc!r:6} rust={rrnc!r:6} {v:,}", file=sys.stderr)

if PROV is not None:
    print("\nROOT-CAUSE: Rust provenance per top mismatch bucket "
          "(category kind cliRNC->rustRNC : provCode count):")
    for (category, kind, crnc, rrnc, prov), v in prov_bucket.most_common(30):
        print(f"  {category:13s} {kind:6s} {crnc!r:5}->{rrnc!r:5} {prov:22s} {v:,}")

if DUMP:
    rust2cli = {int(rc): cli_samples[ci] for ci, rc in enumerate(cli2rust.tolist())}
    print("\nRAW EXAMPLES (verify vs bcftools/parquet):")
    for (category, kind), exs in sorted(examples.items()):
        print(f"\n[{category} {kind}]")
        for (row, scol, cgt, crnc, rgt, rrnc) in exs:
            pos1 = starts[row] + 1
            print(f"  POS={pos1} (row {row}) REF={refs[row][:12]} sample={rust2cli[scol]}")
            print(f"     CLI gt={cgt} rnc={crnc!r}   RUST gt={rgt} rnc={rrnc!r}")
