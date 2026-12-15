# GLnexus Genotype Calling Algorithm

This document details how GLnexus performs joint genotype calling across multiple samples.

> **Document status (verified against source).** This document has been cross-checked
> against the C++ implementation. Corrections to earlier inaccuracies are marked inline
> with ⚠️. For the constants, htslib encodings, exact numeric formulas, and ordering
> rules required to port this algorithm to another language, see the
> [Re-implementation Notes](#appendix-re-implementation-notes-cross-language-port) appendix.

## Overview

GLnexus uses a three-stage joint calling pipeline:

1. **Allele Discovery** (`src/discovery.cc`) - Extract alleles from all gVCFs
2. **Allele Unification** (`src/unifier.cc`) - Merge and normalize alleles across samples
3. **Genotype Calling** (`src/genotyper.cc`) - Translate input genotypes to unified output

---

## Required VCF FORMAT Fields

| Field | Required? | Purpose |
|-------|-----------|---------|
| **PL** | **CRITICAL** | Phred-scaled genotype likelihoods - used to compute Allele Quality (AQ) |
| **GT** | **CRITICAL** | Genotype call - determines which alleles are present |
| **GQ** | Important | Genotype quality - filters genotypes for copy number estimation |
| **AD** | Optional | Allele depths - lifted over to output |
| **MIN_DP** | Optional | Reference depth in gVCF ref blocks |
| **DP** | Optional | Total depth (fallback) |

---

## Stage 1: Allele Discovery

**Source:** `src/discovery.cc`, `src/diploid.cc`

For each variant record in all input gVCFs, GLnexus computes two key statistics:

### Allele Quality (AQ)

Computed via `diploid::bcf_alleles_topAQ()` in `src/diploid.cc`, which delegates to the helper function `alleles_topAQ()`:

```
AQ = 10 * (maxLogL_with_allele - maxLogL_without_allele) / log(10)
```

Where `maxLogL_with` and `maxLogL_without` are natural log-likelihoods (converted from PL).

This is a Phred-scaled likelihood ratio derived from the PL field:
- For each allele, finds the maximum likelihood of any genotype containing that allele
- Compares against maximum likelihood of genotypes NOT containing that allele
- Higher AQ = stronger evidence for the allele
- Range: 0-9999 (MAX_AQ constant defined in `types.h`)

**Edge cases:**
- If no genotype contains the allele (`maxLogL_with == -∞`): AQ = 0
- If no genotype excludes the allele (`maxLogL_without == -∞`): AQ = MAX_AQ (9999)
- If PL field is missing: Returns AQ = 0 for all alleles (silent fallback)

**Code path** (`diploid.cc:143-188`, `alleles_topAQ`):
```cpp
// Loop nest is per SAMPLE -> per genotype -> per allele.
// Each (sample, allele) yields ONE AQ observation collected into obs[al];
// per allele, the observations are then merged into a top-10 accumulator (top_AQ).
vector<vector<int>> obs(n_allele);
for (unsigned i : samples) {                          // <-- per sample
    const double *gll_i = gll.data() + i*nGT;
    vector<double> maxLL_with(n_allele, LOG0), maxLL_without(n_allele, LOG0);
    for (unsigned k = 0; k < nGT; k++) {              // for each genotype
        auto p = gt_alleles(k);
        for (unsigned al = 0; al < n_allele; al++) {
            if (al == p.first || al == p.second)
                maxLL_with[al]    = max(maxLL_with[al],    gll_i[k]);
            else
                maxLL_without[al] = max(maxLL_without[al], gll_i[k]);
        }
    }
    for (unsigned al = 0; al < n_allele; al++) {
        if      (maxLL_with[al]    == LOG0) obs[al].push_back(0);       // allele in NO genotype    -> 0
        else if (maxLL_without[al] == LOG0) obs[al].push_back(MAX_AQ);  // allele in EVERY genotype -> MAX_AQ
        else {
            double AQLLR = max(0.0, maxLL_with[al] - maxLL_without[al]);
            obs[al].push_back(min(MAX_AQ, (int)round(10.0*AQLLR/log(10.0))));
        }
    }
}
ans.resize(n_allele);
for (unsigned al = 0; al < n_allele; al++) { ans[al].clear(); ans[al] += obs[al]; }  // merge -> top-10
```

> **Aggregation matters for a port.** AQ is **not** a single scalar per allele: every sample
> contributes one AQ per allele, all observations are collected, and `top_AQ::operator+=` keeps
> the **top 10 (descending, `-1`-padded)** — see
> [Appendix E](#e-ordering--tiebreak-rules-determinism-critical). Downstream `topAQ.V[0]` /
> `topAQ.V[1]` (used by `check_AQ` and the site `qual`) come from this top-10 merge. Note the
> **edge-case precedence**: `maxLL_with == -∞` (allele in no genotype → AQ 0) is tested
> **before** `maxLL_without == -∞` (allele in every genotype → MAX_AQ).

### Zygosity-by-GQ Matrix

Computed in `diploid::bcf_zygosity_by_GQ()` in `src/diploid.cc`:

- Tracks heterozygous vs homozygous calls across 10 GQ bands (0-10, 10-20, ..., 90+)
- Used to estimate allele copy number in the cohort
- Copy number formula: `sum(M[i][j] * (j + 1))` for GQ bands i >= min_GQ/10

**Matrix structure:**
```
zygosity_by_GQ[10][2]:
  - First dimension [i]: GQ band (0-9 for GQ 0-10, 10-20, ..., 90+)
  - Second dimension [j]: zygosity index (0=heterozygous/1 copy, 1=homozygous/2 copies)
  - M[i][j] = count of calls with that zygosity in that GQ band
```

**GQ handling:**
- GQ band calculation: `min(max(GQ, 0) / 10, 9)` - negative GQ treated as 0, GQ ≥ 100 clamped to band 9
- If GQ field is missing or malformed: Defaults to GQ = 0 (silent fallback)
- Genotypes with one missing allele (e.g., `./0`): The present allele contributes 1 copy (heterozygous-like treatment)

### Discovery Process

The main discovery function `discover_alleles_from_iterator()` in `src/discovery.cc`:

**Parameters:**
- `include_zero_copies`: If false (default), only includes alleles with at least one copy called (copy_number > 0)

**Process:**
1. Iterates through all gVCF records in a genomic region
2. Skips reference confidence blocks (only symbolic ALT alleles)
3. For each variant record:
   - Extracts genotype likelihoods via `bcf_get_genotype_log_likelihoods()`
   - Computes topAQ for each allele
   - Computes zygosity_by_GQ for each allele
   - Creates `discovered_allele_info` entry
4. Merges statistics across samples for identical alleles
5. Validates reference allele consistency via `discovered_alleles_refcheck()`

### Variant Caller Special Handling

**xAtlas:** When a gVCF record has an INFO field named "P" (probability), exactly 2 alleles, and 1 sample:
- AQ is computed as: `AQ = -10 * log10(1 - P)`
- P=1.0 is special-cased to AQ 9999; **this path has no `MAX_AQ` clamp** — for P just below 1.0, `(int)(-10 * log10f(1 - P))` can exceed 9999 (unlike the standard PL-based path, which clamps to MAX_AQ). See Appendix B.
- This overrides the standard PL-based AQ calculation

**Strelka2/DeepVariant:** Some records emit haploid genotypes (GT=0, GT=1, GT=.):
- Detected when record has 1 sample and 1 GT integer
- Internally rewritten to diploid form: GT=./0, GT=./1, GT=./.

> ⚠️ **Correction.** During *discovery*, this haploid→diploid rewrite happens inside
> `bcf_zygosity_by_GQ()` (`diploid.cc:56-66`) purely for copy-number counting, and it
> sets **no** persistent flag. The `was_haploid=true` flag does **not** exist in the
> discovery/diploid layer — it is a separate Stage 3 concept on `bcf1_t_plus`, set in
> the genotyper (`genotyper.cc:54`). See [Haploid Record Handling](#haploid-record-handling).

### Allele Validation Rules

| Allele Type | Validation | Allowed Characters |
|-------------|------------|-------------------|
| ALT | Strict DNA | `[ACGT]+` only |
| REF | IUPAC nucleotides | `[ACGTURYSWKMBDHVN]+` |

- Symbolic alleles (`<NON_REF>`, `<*>`) are excluded from discovery
- Case-insensitive (converted to uppercase)

### Reference Allele Creation Policy

Reference alleles are only created when at least one ALT allele exists at that position:
- Sites with only reference genotypes (0/0) produce no discovered alleles
- This is intentional to avoid creating entries for non-variant positions

### Allele Merging (`merge_discovered_alleles`)

Function: `merge_discovered_alleles()` in `src/types.cc` (lines 77-104)

When merging alleles from multiple datasets, the behavior depends on whether the two
observations carry the **same** `in_target` range. **Two different comparisons are used —
do not conflate them:**

- **Same `in_target`** (the common path; `types.cc:83-93`): merge statistics —
  `all_filtered` via AND, `topAQ +=`, `zGQ +=`. The `in_target` is expected to be
  identical, but "just in case" it differs, the one **larger by `range::size()`** is kept
  (`types.cc:91`: `if (ai.in_target.size() > p->second.in_target.size())`). The
  **REF/ALT conflict** rejection lives **only inside this branch** (`types.cc:84-86`),
  so it is not detected across differing-target observations.
- **Different `in_target`** (`types.cc:94-99`): the entire entry is **replaced** (not
  merged) when `p->second.in_target < ai.in_target` — i.e. the observation in the
  lexicographically **greater** target range wins, to avoid double-counting. This uses
  `range::operator<` (rid, then beg, then end).

**Range comparison semantics** (`types.h:165-167`):
```cpp
bool operator<(const range& r) const noexcept {
    return rid < r.rid || (rid == r.rid && (beg < r.beg || (beg == r.beg && end < r.end)));
}
```

> ⚠️ **Two distinct rules — earlier drafts conflated them.** The *same-target* JIC
> tiebreaker uses `range::size()` (`end - beg`), while the *different-target* replacement
> uses lexicographic `operator<`. They can disagree: for `chr1:50-300` (size 250) vs
> `chr1:100-200` (size 100), the **size** rule keeps `chr1:50-300`, whereas `operator<`
> ranks `chr1:50-300` as *smaller* (because `50 < 100`). A re-implementation must apply
> the size rule on the same-target path and `operator<` only on the different-target path.

### FILTER Field Handling

- Records marked with non-PASS FILTER set `all_filtered=true` in `discovered_allele_info`
- Used by `drop_filtered` config option to exclude alleles where all observations failed FILTER
- When merging alleles: `all_filtered` uses AND logic - only true if ALL observations were filtered

### Reference Allele Consistency Validation

Function: `discovered_alleles_refcheck()` in `src/discovery.cc`

Validates reference allele consistency across datasets:
- **Error**: Same position has multiple different REF allele sequences
- **Error**: Position has ALT alleles but no REF allele
- Multiple ALT alleles at same position is allowed

---

## Stage 2: Allele Unification

**Source:** `src/unifier.cc`, `include/unifier.h`

The unification process transforms discovered alleles into unified multiallelic sites.

### Step 1: Minimize Alleles

Function: `minimize_allele()` in `src/unifier.cc`

Strips reference padding to get canonical allele representation:
- Right-trim: Remove matching bases from right end (preserves left-alignment)
- Left-trim: Remove matching bases from left end
- Maintains mapping from original to minimized representation
- **Constraint**: At least 1 base always preserved in ALT allele (prevents empty alleles)
- **Assumption**: Indels are already left-aligned; function does not validate or correct alignment

**Example:**
```
Original: POS=100, REF=ACGT, ALT=ACGA
Minimized: POS=103, REF=T, ALT=A
```

**Allele merging during minimization:**
- When different original alleles become identical after minimization, they are merged
- `topAQ` observations are combined additively
- `copy_number` values are summed
- If `in_target` ranges differ, the entry with the lexicographically **greater** `in_target` (by `range::operator<` — rid, then beg, then end) is kept and the other's statistics discarded. This is **not** necessarily the size-larger range — e.g. `chr1:100-200` wins over `chr1:50-300` despite being smaller (the same size-vs-`operator<` distinction flagged in *Allele Merging* above)

**Detailed merging rules** (`minimized_allele_info::operator+=` in `unifier.cc:39-51`):
```cpp
if (in_target == rhs.in_target) {
    // Same target: merge statistics
    all_filtered = all_filtered && rhs.all_filtered;
    topAQ += rhs.topAQ;
    copy_number += rhs.copy_number;
} else if (in_target < rhs.in_target) {
    // Different targets: REPLACE with rhs — fires when (this < rhs) by operator<, so the
    // lexicographically GREATER in_target wins (NOT necessarily the size-larger range)
    all_filtered = rhs.all_filtered;
    topAQ = rhs.topAQ;
    copy_number = rhs.copy_number;
    in_target = rhs.in_target;
}
// Note: originals set is ALWAYS merged regardless of in_target
```

**Important**: When targets differ and `this->in_target >= rhs.in_target`, the RHS's statistics are **discarded** (not merged). However, the `originals` set always accumulates all original allele representations.

### Step 1b: Filter by Target Region

After minimization, alleles are filtered by their `in_target` range (if specified):
- Alleles whose minimized position no longer overlaps their `in_target` range are excluded
- This is important for targeted sequencing where alleles may extend beyond the target

### Step 2: Partition into Active Regions

Function: `partition()` in `src/unifier.cc` (lines 204-235)

Groups alleles that overlap or are adjacent into active regions using a single-pass linear scan:

**Algorithm:**
```cpp
for each allele in sorted order:
    if (new_chromosome OR gap_before_allele):
        save current region and start new one
    else:
        extend current region: rng.end = max(rng.end, allele.pos.end)
    add allele to current region
```

**Key behaviors:**
- **Transitive grouping**: If A overlaps B and B overlaps C, all three end up in the same region. This emerges from the region extension logic - as each allele is processed, the region's end extends to encompass it, potentially bridging to later alleles.
- **Gap detection**: A new region starts when `rng.end < allele.pos.beg` (strict gap between regions)
- **Adjacency**: Ranges are adjacent if `rng.end == allele.pos.beg` (touching). Adjacent alleles are grouped into the SAME region.
- **Chromosome boundaries**: A new region always starts when `rng.rid != allele.pos.rid`
- **Important caveat**: Individual pairs of alleles within an active region might NOT overlap each other - they are only transitively connected through intermediate alleles.

**Example:**
```
Allele A: [100, 150)
Allele B: [140, 200)
Allele C: [190, 250)
Allele D: [300, 350)

Result:
  Active Region 1: [100, 250) contains {A, B, C}
    - A overlaps B, B overlaps C, but A does NOT overlap C
  Active Region 2: [300, 350) contains {D}
    - Gap between 250 and 300 starts new region
```

**Implementation details:**
- **Side effect**: Input allele map is cleared during processing via iterator-erase pattern (memory optimization)
- **Assumption**: Input alleles must be sorted by position (enforced by `assert(rng <= it.first.pos)`)
- **Output**: Returns `map<range, alleles>` where the range is the extended bounding box of all alleles in the region

### Unification Orchestration

Function: `delineate_sites()` in `src/unifier.cc` (lines 427-514)

The complete unification pipeline executes in this order:

```
1. partition(alleles) → active_regions
   [Side effect: input alleles map is cleared]

2. For each active_region:
   a. minimize_alleles(active_region)
      → refs_by_range (reference alleles by position)
      → alts (minimized ALT alleles)

   b. Target range filtering (post-minimization)
      - Exclude ALTs whose minimized position no longer overlaps their in_target range

   c. unify_ref(active_region.range, refs)
      → active_region_ref (reconstructed reference for full region)

   d. unify_nonaligned_alts(active_region_ref, alts)
      → aligned_alts (equivalent indels collapsed)

   e. prune_alleles(aligned_alts)
      → sites (map of site ranges to their ALT alleles)
      → pruned (alleles that didn't make it into sites)

   f. For each site: collect overlapping refs, alts, and pruned alleles

3. Collect all_pruned_alleles paired with shortest containing reference
   [Used for monoallelic site creation if configured]
```

**Memory optimization**: Each intermediate structure is cleared or moved after use to minimize peak memory consumption during large cohort processing.

### Step 3: Prune Alleles by Quality

Function: `prune_alleles()` in `src/unifier.cc`

For each active region:

1. **Quality filtering:**
   - `check_AQ()`: Keep if `topAQ.V[0] >= min_AQ1` OR `topAQ.V[1] >= min_AQ2`
   - `check_filtered()`: Drop if `drop_filtered=true` AND all observations filtered

2. **Copy number filtering:**
   - `check_copy_number()`: Keep if estimated copies >= `min_allele_copy_number`
   - Copy number computed from zygosity_by_GQ matrix (see below)
   - **Fix-up** (gated on `min_allele_copy_number > 0`, `unifier.cc:261`): alleles with `topAQ.V[0] >= min_AQ1` are given copy_number >= 1; alleles with `topAQ.V[1] >= min_AQ2` are given copy_number >= 2 (prevents rare homozygous-alt cases from being filtered). **If `min_allele_copy_number == 0` the entire fix-up is skipped** — the AQ-based copy-number bumps do not happen at all.

3. **Site assignment (greedy algorithm):**
   - Sort alleles by preference criteria
   - For each allele in sorted order:
     - If overlaps 0 existing sites: create new site
     - If overlaps 1 site: merge if `max_alleles_per_site` not exceeded
     - If overlaps 2+ sites: reject (add to lost alleles)
   - When preference=Small: allele must overlap ALL existing alleles in site
   - **Note:** The REF allele counts toward `max_alleles_per_site` (`unifier.cc:325`: `related_site->second.size()+1 >= cfg.max_alleles_per_site`)

**Site range expansion during merging** (`unifier.cc:330-336`):
```cpp
range urng(mal.first.pos.rid,
           min(mal.first.pos.beg, related_site->first.beg),
           max(mal.first.pos.end, related_site->first.end));
```
When an allele merges into an existing site, the site's range **expands** to encompass both. This can cascade as more alleles are added, potentially creating large multiallelic sites.

4. **Lost alleles:**
   - Alleles passing quality but pruned due to overlap
   - Optionally create monoallelic sites for these

### Lost Allele Sorting

> ⚠️ **Correction.** The sort at `src/unifier.cc:282` orders the **kept** candidate
> alleles (`valleles`), **not** the lost/pruned ones. Lost alleles do **not** end up in
> preference order — see "Actual lost-allele order" below.

```cpp
sort(valleles.begin(), valleles.end(), minimized_allele_lt(cfg.preference));  // sorts KEPT candidates
```

The preference comparator (`minimized_allele_lt`) determines **which alleles survive
pruning and the order in which they are *considered* for site assignment**:

**UnifierPreference::Common** (default):
1. copy_number (descending) - higher frequency alleles first
2. topAQ[0] (descending) - higher quality evidence first
3. delta = |dna.size() - pos.size()| (ascending) - SNPs before indels

**UnifierPreference::Small**:
1. reference span pos.size() (ascending) - smaller edits first
2. copy_number (descending)
3. topAQ[0] (descending)

**Actual lost-allele order.** Alleles that fail site assignment are inserted into
`pruned`, which is a `std::map<allele, minimized_allele_info>` (`using minimized_alleles
= map<allele,...>` at `unifier.cc:53`; the `pruned` out-parameter at `unifier.cc:254`).
A `std::map` is ordered by its key, so lost alleles are held in **`allele::operator<`
order — genomic position, then DNA**, **not** preference order. They are appended to
`all_pruned_alleles` in that map order (`unifier.cc:495-511`).

**Final output order.** The `std::inplace_merge()` in `unified_sites()`
(`unifier.cc:647`) merges the monoallelic (lost-allele) sites into the regular sites
using `unified_site::operator<` (`types.h:487-492`): by `pos`, then a monoallelic
tiebreak (a non-monoallelic site sorts first at an equal position), then `alleles`, then
`unification`.

```cpp
// Merge monoallelic sites into position order with existing sites
std::inplace_merge(ans.begin(), ans.begin()+k, ans.end());
```

Net effect:
- Lost/pruned alleles within an active region are in **genomic-position order** (map-key order), not preference order.
- Across the genome, monoallelic sites are interleaved with regular sites in `unified_site::operator<` order (position, with the monoallelic tiebreak).

### Monoallelic Site Creation for Lost Alleles

Function: `unified_sites()` in `src/unifier.cc` (lines 630-648)

When `monoallelic_sites_for_lost_alleles=true`, pruned alleles that pass quality filters get their own single-allele sites:

```cpp
for (const auto& pa : all_pruned_alleles) {
    // Must pass ALL THREE quality checks
    if (check_filtered(cfg, pa.first) && check_AQ(cfg, pa.first) && check_copy_number(cfg, pa.first)) {
        if (cfg.monoallelic_sites_for_lost_alleles) {
            unified_site ms(pa.first.first.pos);
            // Create site with just this one ALT allele
            S(unify_alleles(cfg, N, pa.first.first.pos, discovered_alleles{pa.second},
                            minimized_alleles{pa.first}, minimized_alleles(), ms));
            ms.monoallelic = true;
            ms.in_target = pa.first.second.in_target;
            ans.push_back(ms);
        }
        stats.lost_alleles++;  // Counted even if monoallelic sites disabled
    } else {
        stats.filtered_alleles++;
    }
}
// Merge monoallelic sites into position order with existing sites
std::inplace_merge(ans.begin(), ans.begin()+k, ans.end());
```

**Key points:**
- Only **quality-passing** pruned alleles get monoallelic sites (must pass `check_filtered`, `check_AQ`, AND `check_copy_number`)
- Each pruned allele is paired with its **shortest containing reference allele** (lines 500-510)
- Uses `std::inplace_merge()` to maintain genomic position order in output
- The `monoallelic` flag is set explicitly on these sites
- `stats.lost_alleles` counts quality-passing pruned alleles regardless of whether monoallelic sites are created

### Copy Number Computation

Copy number is computed from the `zygosity_by_GQ` matrix:

```
copy_number(min_GQ) = sum over GQ bands i >= floor(min_GQ/10):
    M[i][0] * 1 +    // heterozygous calls contribute 1 copy
    M[i][1] * 2      // homozygous calls contribute 2 copies
```

**Band-floored, not an exact cutoff.** The lower band index is `floor(max(min_GQ,0)/10)`
clamped to `[0, GQ_BANDS-1]` (`types.h:373`), so the **entire** GQ band containing `min_GQ` is
included — this is *not* a true `GQ >= min_GQ` test. E.g. with `min_GQ=15` the lower index is
`1`, so a genotype with `GQ=12` (band `[10,20)`) **still counts** even though `12 < 15`.
(Appendix B states this clamp correctly.)

### UnifierPreference Sorting

**UnifierPreference::Common** (default) (`unifier.cc:77-85`):
1. copy_number (descending)
2. topAQ[0] (descending)
3. delta = |dna.size() - pos.size()| (ascending) - prefers SNPs over indels

**UnifierPreference::Small** (`unifier.cc:65-74`):
1. reference span pos.size() (ascending) - prefer smaller edits
2. copy_number (descending)
3. topAQ[0] (descending)

**Tiebreaker behavior**: If all criteria are equal, the comparison function returns `false` (elements compare as "not less than"), making the final order dependent on `std::sort`'s implementation. In practice, this is rare since copy_number, topAQ, and size are unlikely to all match.

**Important**: The preference setting only affects **which alleles survive pruning**. The **final output ALT order** in unified sites is ALWAYS sorted by `Common` preference (`unifier.cc:532`), regardless of configuration. This ensures consistent output ordering.

### Non-Left-Aligned Indel Collapse

Function: `unify_nonaligned_alts()` in `src/unifier.cc`

Detects equivalent indel representations at different positions within an active region:
- Pads all ALTs to match the full reference span
- Collapses representations with identical padded forms
- Merges statistics of equivalent alleles

**Limitation:** Only works within the same active region; cross-region indel equivalences not handled.

### Lost Allele Frequency

For alleles pruned during site assignment:
```
lost_allele_frequency = ceil(sum_of_copy_numbers / (N * 2) * 1e6) / 1e6
```
- Rounded up (conservative estimate)
- Capped at 1.0
- Stored in `unified_site.lost_allele_frequency`

### QUAL Score

The site's QUAL score is the maximum AQ across all ALT alleles:
```
site.qual = max(topAQ[0] for all ALTs)
```
Evidence from multiple samples doesn't stack (max, not sum).

### Step 4: Unify Reference Alleles

Function: `unify_ref()` in `src/unifier.cc`

For each site:
- Construct unified REF from discovered reference alleles
- Validate consistency (same REF sequence at same position)
- Pad to cover all ALT alleles in the site
- **Critical requirement**: Complete REF coverage required at every position - gaps cause error "Incomplete REF allele coverage"

### Step 5: Unify ALT Alleles

Function: `unify_alleles()` in `src/unifier.cc`

Creates the final `unified_site` structure:
- Pad ALT alleles to match REF length
- Compute allele frequency: `frequency = copy_number / (N * 2)`, rounded to 6 decimal places
- Build unification map: original representation -> unified index
- Track lost allele frequency for quality reporting

**Unification Map Construction**

The `unification` map contains **three representations** for each allele, built in two phases:

1. **Explicit mapping** (`unify_alleles()` line 556):
   ```cpp
   for (const auto& original : alt_info.originals) {
       us.unification[original] = i;  // Original discovered representation
   }
   ```

2. **Implicit mapping** (`fill_implicit_unification()` in `types.cc:402-407`):

   Called at the end of `unify_alleles()` (`unifier.cc:559`) to populate "obvious" unification entries that don't need to be serialized. These are reconstructed automatically when a unified_site is deserialized.

   ```cpp
   void unified_site::fill_implicit_unification() {
       for (int i = 0; i < alleles.size(); i++) {
           unification[allele(pos, alleles[i].dna)] = i;  // Padded form (site.pos + padded dna)
           unification[alleles[i].normalized] = i;         // Normalized/minimized form
       }
   }
   ```

   **Note**: When serializing to YAML, implicit entries are filtered out (`types.cc:364-370`) to reduce output size. They're restored on deserialization (`types.cc:460`).

This allows the genotyper to look up alleles by ANY of these representations:
- **Original**: As discovered from gVCF (may have reference padding)
- **Padded**: Fully padded to match the unified site range
- **Normalized**: Minimized canonical form

**Example**: An insertion `chr1:100 T>TAC` might have these unification entries:
```
allele(chr1:100-101, "TAC")  → 1  (original, from gVCF with padding)
allele(chr1:100-105, "TACGG") → 1  (padded to site range)
allele(chr1:100-101, "TAC")  → 1  (normalized, same as original here)
```

**Unifier statistics** (returned in `unifier_stats`):
- `unified_alleles`: Count of ALT alleles in unified sites (REF not counted)
- `lost_alleles`: Count of pruned alleles that passed quality filters
- `filtered_alleles`: Count of pruned alleles that failed quality filters
- **Note**: Sum of these three does NOT equal original allele count (in_target filtered alleles not counted)

### Output Structure

```cpp
struct unified_site {
    range pos;                          // Genomic range
    range in_target;                    // Optional sequencing-target range (e.g. exon); (-1,-1,-1) if none
    vector<unified_allele> alleles;     // REF + ALTs
    allele_unification unification;     // Mapping from original -> unified
    float lost_allele_frequency = 0.0f; // Freq of pruned quality-pass alleles
    int qual = 0;                       // Quality score
    bool monoallelic = false;           // Single ALT, no REF assertion
};

struct unified_allele {
    string dna;                         // DNA sequence
    allele normalized;                  // Canonical position/sequence
    int quality = 0;                    // AQ score
    float frequency = NAN;              // Allele frequency (0-1); the REF allele is left NAN (no AF emitted for REF)
};
```

**Notes for a port** (omitted from earlier drafts):
- `in_target` is real and load-bearing for targeted sequencing: it is the **max** over the site's
  contributing alleles' `in_target` ranges (`unifier.cc:584-588`), and for monoallelic sites it is
  taken from the lost allele (`unifier.cc:637`). The constructor initializes it to `(-1,-1,-1)`
  (`types.h:494`).
- `unified_allele.frequency` defaults to `NAN`; only ALT alleles get a computed frequency. The REF
  (index 0) keeps `NAN`, which is why the AF INFO loop starts at index 1 and why a stray `NAN` in any
  **ALT** suppresses the whole AF field (see [AF NaN Handling](#info-fields)).

---

## Stage 3: Genotype Calling

**Source:** `src/genotyper.cc`, `include/genotyper.h`, `src/genotyper_utils.h`

The genotyper translates input gVCF genotypes to unified output genotypes.

### Main Function: genotype_site()

Location: `src/genotyper.cc`

Complete workflow:
1. Initialize genotypes vector (2 × sample_count) with all calls as missing
2. Setup FORMAT field helpers for field liftover
3. Build query range from union of all allele positions in `site.unification` (not just `site.pos`)
4. For each dataset:
   - Index shared samples between sampleset and dataset
   - Call `prepare_dataset_records()` to filter, validate, and optionally revise records
   - Translate genotypes via `translate_genotypes()` or `translate_monoallelic()`
   - Update FORMAT fields with liftover helpers
   - Apply field censoring based on call quality/RNC
5. Standardize genotype allele ordering (smaller allele first)
6. Construct output BCF record with alleles, AF, AQ, GT, FORMAT fields, RNC
7. Apply MONOALLELIC filter if applicable
8. Trim uncalled alleles if `trim_uncalled_alleles=true`
9. Generate residuals record if any lost calls

### prepare_dataset_records()

Filters and preprocesses gVCF records for a unified site:

1. **Record selection:** Keep records that either:
   - Overlap `site.pos`, OR
   - Contain an ALT allele present in `site.unification` (for non-overlapping indels)
2. **Coverage validation:** Check records span entire site via merged ranges
3. **Preprocess each record:** Compute allele_mapping, detect haploid records
4. **Genotype revision (if enabled):** Call `revise_genotypes()` on each non-ref record
5. **Separate ref vs variant records**
6. **Validate ref records:** GT must be 0/0 (or ./. for haploid)
7. **Update min_ref_depth** from ref record depths

### MissingData vs PartialData

These two no-call reasons handle different coverage scenarios (`genotyper.cc:304-310`):

| RNC | Condition | Meaning |
|-----|-----------|---------|
| `MissingData` | `record_rngs.empty()` | No gVCF records at all for this sample at this site |
| `PartialData` | `!site.pos.spanned_by(record_rngs)` | Records exist but don't fully cover the site |

**Code flow:**
```cpp
if (record_rngs.empty()) {
    return Status::OK(); // rnc remains MissingData (default)
}
if (!cfg.allow_partial_data && !site.pos.spanned_by(record_rngs)) {
    rnc = NoCallReason::PartialData;
    return Status::OK();
}
```

**Key distinction:**
- `MissingData`: The sample has zero records overlapping the unified site - complete absence of data
- `PartialData`: The sample has some records, but they have gaps that don't cover the entire site range

**Propagation to output** (`genotyper.cc:772-778`):
When `rnc != N_A` (including MissingData and PartialData), both diploid alleles for ALL samples in the dataset receive the same RNC:
```cpp
if (rnc != NoCallReason::N_A) {
    for (const auto& p : sample_mapping) {
        genotypes[p.second*2].RNC =
            genotypes[p.second*2+1].RNC = rnc;  // Both alleles get same RNC
    }
}
```
This means the entire sample is marked as no-call; partial genotypes (one allele called, one PartialData) are not produced at the dataset level.

### Coverage Validation: spanned_by()

Function: `range::spanned_by()` in `include/types.h` (lines 174-197)

Determines if a collection of record ranges fully covers the site (verbatim):

```cpp
bool spanned_by(const std::vector<range>& record_rngs) const noexcept {
    // Return false trivially when empty range given
    if (record_rngs.empty()) return false;

    std::vector<range> ranges(record_rngs);
    std::vector<range> merged_ranges;

    std::sort(ranges.begin(), ranges.end());
    range curr = ranges[0];
    for (auto& rng : ranges) {
        // Discontinuous region, start as a new range
        if (!curr.merge_contiguous(rng)) {
            merged_ranges.push_back(curr);
            curr = rng;
        }
    }
    merged_ranges.push_back(curr);   // <-- LOAD-BEARING: flush the final accumulated range

    for (auto& rng : merged_ranges) {
        if (rng.contains(*this)) return true;
    }
    return false;
}
```

> ⚠️ Earlier drafts dropped the post-loop `merged_ranges.push_back(curr)` (`types.h:190`).
> Without it the last accumulated range is never tested, so a site covered by a **single**
> merged range (the common case — e.g. Scenario 1 below) would wrongly return `PartialData`.
> The line is essential.

**Contiguous merging** (`merge_contiguous()`, `types.h:207-215`; predicate `contiguous()`
at `types.h:199`):
```cpp
bool contiguous(const range& r) const noexcept { return rid == r.rid && (r.beg == end || r.end == beg); }
bool merge_contiguous(const range& r) {            // mutates *this on success
    if (!contigous_or_overlap(r)) return false;
    beg = std::min(beg, r.beg);
    end = std::max(end, r.end);
    return true;
}
```
- Two ranges merge only if on the **same `rid`** AND (they overlap OR are adjacent on **either** side: `r.beg == end || r.end == beg`).
- Adjacent example: `[10,20)` and `[20,30)` merge to `[10,30)`.
- `merge_contiguous` **mutates the accumulator** in place (expanding it to the union) and returns `false` when the new range is disjoint.
- This lets multiple gVCF records collectively span a site even with no pairwise overlap.

**Example scenarios:**
```
Site range: [100, 200)

Scenario 1 - PASS (fully spanned):
  Records: [90, 150), [150, 210)
  Merged:  [90, 210) contains [100, 200) ✓

Scenario 2 - FAIL (gap in coverage):
  Records: [90, 140), [160, 210)
  Merged:  [90, 140), [160, 210)
  Neither contains [100, 200) → PartialData

Scenario 3 - FAIL (partial coverage):
  Records: [90, 150)
  [90, 150) does not contain [100, 200) → PartialData
```

### allow_partial_data Effects

When `allow_partial_data=true`, the genotyper relaxes coverage requirements:

**1. Skip PartialData check** (`genotyper.cc:307`):
```cpp
if (!cfg.allow_partial_data && !site.pos.spanned_by(record_rngs)) {
    // This block is skipped when allow_partial_data=true
}
```
Calls proceed even with incomplete coverage.

**2. FORMAT field extraction uses only variant records** (`genotyper_utils.h:952-958`):
```cpp
if ((cfg.allow_partial_data || format_helper->field_info.ignore_non_variants) && !variant_records.empty()) {
    records_to_use = &variant_records;  // Ignore ref confidence records
} else {
    records_to_use = &all_records;      // Use both ref and variant records
}
```
When `allow_partial_data=true` and variant records exist, reference confidence records are NOT used for FORMAT field extraction. This prevents potentially misleading depth values from partial ref coverage.

**3. InputNonCalled validation is conditional** (`genotyper.cc:336`):
```cpp
if (variant_records.empty() || !cfg.allow_partial_data) {
    // Validate ref records have GT=0/0
}
```
With `allow_partial_data=true` and variant records present, non-called reference bands (GT=./.) don't trigger `InputNonCalled`.

**Use case:** `allow_partial_data=true` is useful when:
- Processing targeted sequencing data where reference bands may not fully cover unified sites
- Accepting calls based on available variant evidence even without complete ref coverage
- Trading off strict coverage validation for more permissive calling

**Important timing note:** Genotype revision happens *inside* `prepare_dataset_records()`, immediately after preprocessing each non-ref record (`genotyper.cc:319-321`). This means revised GT/GQ values are already present in the `bcf1_t_plus` struct when `translate_genotypes()` processes them. The revision effectively "pre-corrects" the input data rather than post-processing the output.

### Allele Mapping Computation

For each input record, `allele_mapping[]` maps input allele indices to unified site indices:

```
allele_mapping[0] = 0  (REF always maps to REF)
For each ALT allele i:
  1. Extract DNA sequence, validate as [ACGT]+
  2. Look up allele(range, dna) in site.unification
  3. If found: allele_mapping[i] = unified_index
  4. If not found: allele_mapping[i] = -1 (LOST ALLELE)
  5. Track if it's a deletion via is_deletion(ref, alt), but ONLY when
     al.size() < record_range.size() AND record_range.size() == ref_al.size()
     (genotyper.cc:74); otherwise deletion_allele[i] stays false
```

**DNA Validation Gating** (`genotyper.cc:68,289`):
```cpp
if (is_dna(al)) {
    auto p = site.unification.find(allele(rng, al));
    if (p != site.unification.end()) {
        ans.allele_mapping[i] = p->second;
    }
}
```
Only DNA-valid alleles (`[ACGT]+`) are looked up in unification. Symbolic alleles (e.g., `<*>`, `<NON_REF>`) and non-DNA sequences are **silently skipped** - they remain unmapped (-1) and become `LostAllele` or `LostDeletion`.

**is_deletion() helper function** (`genotyper.cc:17-32`):
```cpp
static inline bool is_deletion(const string& ref, const string& alt) {
    if (alt.size() >= ref.size()) return false;  // Must be strictly shorter
    for (int j = 0; j < alt.size(); j++) {
        if (alt[j] != ref[j]) return false;      // Must match prefix exactly
    }
    return true;
}
```

Deletion detection requires:
1. ALT strictly shorter than REF
2. ALT matches REF prefix **exactly** (byte-for-byte)

**Edge cases:**
| REF | ALT | is_deletion? | Result if unmapped |
|-----|-----|--------------|-------------------|
| ACGT | A | true | `LostDeletion` |
| ACGT | AC | true | `LostDeletion` |
| ACGT | ACG | true | `LostDeletion` |
| ACGT | AAAA | false | `LostAllele` (longer or equal) |
| ACGT | AX | false | `LostAllele` (mismatch at position 1) |
| ACGT | XC | false | `LostAllele` (mismatch at position 0) |

Complex edits where the prefix doesn't match are classified as `LostAllele`, not `LostDeletion`.

> ⚠️ **Gating precondition (`genotyper.cc:74`).** `is_deletion()` is only *consulted* when
> `al.size() < rng.size() && rng.size() == ref_al.size()` — the input ALT is shorter than the
> record's range AND the record's range length equals its REF allele length. If that guard
> fails, `deletion_allele[i]` stays `false` and an unmapped allele becomes `LostAllele` —
> **never** `LostDeletion` — regardless of whether its sequence would otherwise satisfy
> `is_deletion`. A port that calls `is_deletion` unconditionally will mis-split the
> `LostDeletion` vs `LostAllele` RNCs.

### Reference Confidence Block Handling

Reference confidence blocks are identified by `is_gvcf_ref_record()`:

```cpp
bool is_gvcf_ref_record(const bcf1_t* record) {
    return record->n_allele == 1 ||
           (record->n_allele == 2 && is_symbolic_allele(record->d.allele[1]));
}
```

Characteristics:
- No specific ALT alleles (only `<NON_REF>` or similar symbolic)
- Range specified by END INFO field or reference allele length
- Should have 0/0 or ./0 genotype
- MIN_DP field provides reference depth

Processing in `prepare_dataset_records()`:
1. Separated from variant records
2. Used to validate coverage spans entire unified site
3. Contribute to `min_ref_depth` tracking
4. NOT included in allele discovery (no variant alleles)

### min_ref_depth Tracking

Function: `update_min_ref_depth()` in `src/genotyper_utils.h`

Tracks minimum reference depth per sample across reference bands:
- Initialized to -1 (no reference records seen)
- First ref record: Sets to that record's depth
- Subsequent records: Takes minimum with current value
- **Called twice**: Once for ref confidence records, once for variant records with 0/0 GT
- **Per-dataset scope:** `min_ref_depth` is a vector re-created and reset to `-1` at the top of *each* dataset iteration (`genotyper.cc:765`); it does **not** carry across datasets. The output `genotypes` vector, by contrast, is allocated once and persists across all datasets at the site — a port must not hoist `min_ref_depth` out of the dataset loop.

**Critical: The -1 value has different semantics depending on context:**

| Call Type | `min_ref_depth = -1` Behavior |
|-----------|------------------------------|
| Variant calls (1+ ALT) | Treated as **PASS** - no ref depth requirement |
| Homozygous-REF (0/0) | Treated as **FAIL** - requires ref records |
| Monoallelic sites | **Not checked** - only allele depth matters |

This asymmetry exists because:
- Variant calls have evidence from the variant record itself
- Homozygous-REF calls have no variant evidence, so ref depth is the only validation
- Monoallelic sites make no assertion about reference presence

**Implementation detail** (`genotyper.cc:538-540`):
```cpp
// For variant calls: -1 always passes the ref depth check
if (depth.get(ij.first, al) >= cfg.required_dp
    && (rd < 0 || rd >= cfg.required_dp)) {  // rd < 0 passes!
```

**Depth source by record type:**
- Reference confidence records: Read from `ref_dp_format` field (default: MIN_DP)
- Variant records with 0/0 GT: Read from `allele_dp_format` field, allele index 0 (default: AD[0])

### Translating Genotypes

Function: `translate_genotypes()` in `src/genotyper.cc`

Uses "call modes" to determine how to extract alleles from input records:

| call_mode | Meaning |
|-----------|---------|
| -1 | No call (record is null) |
| 0 | Use left allele only from record |
| 1 | Use right allele only from record |
| 2 | Full diploid call (both alleles) |

**Case: 0 variant records (0/0 only)**
- Variant records with 0/0 GT are separated and contribute to `min_ref_depth`
- If `min_ref_depth >= required_dp`: call 0/0 (hom-REF)
- Otherwise: no-call with `InsufficientDepth`
- **Note:** Unlike variant calls, `min_ref_depth = -1` is treated as FAIL here (no ref evidence = no hom-ref call)

**Case: 1 variant record**
- `call_mode = 2` (full diploid call)
- Direct translation via allele_mapping
- **Two-level depth check** for each allele:
  1. Allele depth from input record >= `required_dp`
  2. Reference depth from ref records >= `required_dp` (or -1 if no ref records)
- Both must pass, otherwise `InsufficientDepth` no-call

**Case: 2+ variant records (Half-Call Logic)**

This is the most complex case, creating half-calls when possible.

1. **Compute intersection range** of all records
2. **If intersection empty:** `UnphasedVariants` no-call (records don't overlap at all)
3. **Collect usable half-calls:**
   - For each record, extract left allele (al0) and right allele (al1)
   - A record is "usable" if exactly ONE allele is mappable (al > 0 and maps to unified site)
   - **Critical:** If ANY record has BOTH al0 > 0 AND al1 > 0 (multi-ALT call), the entire list is cleared and results in `OverlappingVariants`
4. **Sort by QUAL** (descending) - note: sorted by record QUAL, not GQ or AQ
5. **Create call based on count:**
   - 0 usable: `OverlappingVariants` for both alleles
   - 1 usable: Half-call from best record, second allele `OverlappingVariants`
   - 2 usable: Create heterozygous call from top 2 by quality
   - \>2 usable AND `top_two_half_calls=true`: Create het from best 2
   - \>2 usable AND `top_two_half_calls=false`: Half-call from best record, second allele `OverlappingVariants`

**Multi-ALT "Kill Switch"** (`genotyper.cc:474-478`):
```cpp
if (al0 > 0 && al1 > 0) {
    // Record calls multiple ALT alleles; bail with OverlappingVariants
    usable_half_calls.clear();  // CLEARS ALL previously collected half-calls
    break;
}
```
This is aggressive behavior: a single multi-ALT record (e.g., 1/2 genotype) causes ALL usable half-calls from OTHER records to be discarded. Even if other records had valid single-ALT calls, the presence of one multi-ALT record triggers `OverlappingVariants` for the entire sample.

**QUAL-based sorting with insertion order tiebreaker** (`genotyper.cc:464,484,488,503`):
```cpp
vector<tuple<float, size_t, shared_ptr<bcf1_t_plus>, bool>> usable_half_calls;
// ...
usable_half_calls.push_back(make_tuple(-1.0f * a_record->p->qual, usable_half_calls.size(), a_record, is_right));
// ...
sort(usable_half_calls.begin(), usable_half_calls.end());
```
Half-calls are sorted using tuple lexicographic comparison:
1. **Primary**: Record QUAL score (descending, via negation)
2. **Tiebreaker**: Insertion order (ascending) - earlier records win on equal QUAL

This tiebreaker ensures deterministic behavior when multiple records have identical QUAL scores. The insertion order corresponds to the iteration order over `records_non00`.

**Half-call flag:** The `one_call` struct has a `half_call` boolean field (`genotyper.h:45`) that is set to `true` when a half-call is created. This flag affects FORMAT field censoring.

**Call mode selection:**
```cpp
call_mode = usable_allele_is_right ? 1 : 0;  // 0=left allele, 1=right allele
```

**Depth validation for half-calls:** Same two-level check as regular variant calls:
- Allele depth >= `required_dp`
- Reference depth >= `required_dp` (or -1 passes)
- If first allele passes but second fails: first allele called, second becomes `InsufficientDepth`

### Monoallelic Site Handling

Function: `translate_monoallelic()` in `src/genotyper.cc`

Monoallelic sites make no assertion about reference presence - they only assert ALT presence/absence.

**Key differences from regular genotyping:**
- Does NOT use half-call logic (cannot create half-calls)
- Does NOT check reference depth - only checks allele depth >= `required_dp`
- A **successful** ALT call gets RNC `N_A` (like any other call); `MonoallelicSite` is
  the RNC for the *non-applicable* outcomes (unmapped allele, or no record carrying the
  site's ALT). See ⚠️ correction below.
- MONOALLELIC FILTER applied to output record

> ⚠️ **Correction.** Earlier drafts stated "RNC is `MonoallelicSite` for successful calls
> (not `N_A`)." That is **backwards.** A successful monoallelic ALT call is written with
> `NoCallReason::N_A` (`genotyper.cc:662-664`). `MonoallelicSite` is assigned only when the
> allele is unmapped (`allele_mapping[al] <= 0`, `genotyper.cc:670-671`) or when no record
> carries the site's ALT — i.e. it means "call not applicable on this monoallelic site,"
> not "successfully called."

**Depth check** (`genotyper.cc:661-664`):
```cpp
// Monoallelic: only check allele depth, NOT reference depth
if (depth.get(ij.first, al) >= cfg.required_dp) {
    genotypes[2*ij.second+(ofs)] =
        one_call(bcf_gt_unphased(record->allele_mapping[al]), NoCallReason::N_A);  // success → N_A
} else {
    genotypes[2*ij.second+(ofs)].RNC = NoCallReason::InsufficientDepth;
}
```

This is intentional: monoallelic sites represent rare alleles that may lack reference coverage data.

**RNC Override for Unmapped Alleles** (`genotyper.cc:670-672`):
```cpp
} else {
    genotypes[2*ij.second+(ofs)].RNC = NoCallReason::MonoallelicSite;
}
```
When `allele_mapping[al] <= 0` (unmapped allele) in monoallelic context, RNC becomes `MonoallelicSite` instead of `LostAllele`/`LostDeletion`. This RNC is reused to mean "call not applicable on monoallelic site."

**Multiple Variant Records with Same Allele** (`genotyper.cc:611-631`):
```cpp
// scan the (potentially) multiple overlapping records to find the one with
// the desired allele
for (auto& a_record : variant_records) {
    for (unsigned al = 1; al < a_record->allele_mapping.size(); al++) {
        if (a_record->allele_mapping[al] == 1) {
            if (record == nullptr) {
                record = a_record.get();
                variant_records_used.push_back(a_record);
            } else {
                // uh, overlapping records with the same allele!?
                for (int i = 0; i < bcf_nsamples; i++) {
                    genotypes[sample_mapping.at(i)*2].RNC =
                        genotypes[sample_mapping.at(i)*2+1].RNC =
                            NoCallReason::OverlappingVariants;
                }
                return Status::OK();
            }
        }
    }
}
```
Unlike regular genotyping which attempts half-call logic, monoallelic sites trigger `OverlappingVariants` only when **two or more records both contain the unified site's ALT allele** (i.e., `allele_mapping[al] == 1` for multiple records). Multiple overlapping records with *different* alleles are tolerated - only the first record containing the monoallelic site's specific ALT allele is used. There is no attempt to combine records.

**Code comment warning:**
```cpp
// streamlined version of translate_genotypes for monoallelic sites
// FIXME: not coded to deal with multi-sample gVCFs properly.
```

### Haploid Record Handling

Some callers (Strelka2, DeepVariant) emit haploid GT records:
- **Detection:** 1 sample AND 1 GT integer (instead of 2)
- **Rewrite:** GT=0 → GT=./0, GT=1 → GT=./1, GT=. → GT=./.
- **Flag:** `was_haploid=true` is set on the record

**Haploid rewriting code** (`genotyper.cc:44-54`):
```cpp
if (record->n_sample == 1 && nGT == 1 && !ans.gt.empty()) {
    ans.gt.v = (int*) realloc(ans.gt.v, 2*sizeof(int));
    ans.gt.capacity = 2;
    swap(ans.gt[0], ans.gt[1]);   // Move single value to second position
    ans.gt[0] = bcf_gt_missing;   // Fill first with missing
    ans.was_haploid = true;
}
```

**Haploid detection locations:**
- `genotyper.cc:44-54` in `preprocess_record()` - for genotyping
- `diploid.cc:56-66` in `bcf_zygosity_by_GQ()` - for copy number estimation

**Haploid exemption for InputNonCalled** (`genotyper.cc:338`):
```cpp
if (rp->is_ref && !rp->was_haploid) {  // EXEMPTION: skip if was_haploid
    for (unsigned i = 0; i < 2*rp->p->n_sample; i++) {
        if (bcf_gt_is_missing(rp->gt[i]) || bcf_gt_allele(rp->gt[i]) != 0) {
            rnc = NoCallReason::InputNonCalled;
            ...
        }
    }
}
```
Reference confidence records with non-0/0 genotypes normally trigger `InputNonCalled`. However, haploid records (marked `was_haploid=true`) are **exempted** from this validation. This prevents the rewritten `./0` genotypes from incorrectly flagging as "input non-called."

**Rationale:** Strelka2 and DeepVariant intentionally emit haploid reference bands with GT=0 (rewritten to ./0), and these should not be treated as errors.

**Haploid exemptions:**
1. **InputNonCalled validation:** Haploid ref records skip the GT=0/0 validation check (`genotyper.cc:338`). Without this exemption, ./0 genotypes would incorrectly trigger `InputNonCalled`.
2. **Zygosity counting:** Haploid calls contribute 1 copy to zygosity_by_GQ (treated as heterozygous observation)

### InputNonCalled Detection

Reference confidence records with GT != 0/0 generate `InputNonCalled` no-calls:
- Common cause: gVCF caller emitted `./.` genotype in reference band
- **Second source — `fill_allele` default (`genotyper.cc:531-533`):** each output allele slot's RNC is initialized to `InputNonCalled` *before* the input GT is read; the value is only overwritten if the chosen input allele is neither `bcf_int32_vector_end` nor missing. So a **variant** record that is present but whose called allele slot is missing/vector-end yields `InputNonCalled` for that slot — **not** `MissingData`. (`MissingData` means no record at all for the sample; see [MissingData vs PartialData](#missingdata-vs-partialdata).)

**Gating condition** (`genotyper.cc:331-346`):
```cpp
if (variant_records.empty() || !cfg.allow_partial_data) {
    // Validate all ref records have GT=0/0
}
```

This check is **skipped** when:
- `variant_records` is non-empty AND `allow_partial_data=true`
- The record has `was_haploid=true` (haploid exemption)

**Implication:** With `allow_partial_data=true`, a non-called reference band can be "masked" by an overlapping variant record, and no `InputNonCalled` will be generated.

### Genotype Likelihood Extraction

Function: `bcf_get_genotype_log_likelihoods()` in `src/diploid.cc` (lines 107-140)

**⚠️ PL-only (corrected).** Likelihoods come exclusively from the **PL** field. The source contains a
GL fallback, but it is **commented-out dead code** (`diploid.cc:128-138`); if PL is
absent the function returns `Status::NotFound()` and AQ ends up 0. There is no live
GL path.

```cpp
const double LOG0 = log(0.0);                 // -inf sentinel
const double LOG10_E = log10(exp(1.0));
// count = n_sample * genotypes(n_allele); for each PL entry x:
if (x == bcf_int32_missing || x == bcf_int32_vector_end) gll = LOG0;   // missing -> -inf
else if (x >= 0)  gll = double(x) / (-10.0 * LOG10_E);                 // Phred -> natural log
else              return Status::Invalid(...);                         // negative PL -> hard error
```

The conversion factor `-10 * log10(e)` (equivalently `ln L = -PL * ln(10) / 10`) is
load-bearing for reproducing AQ — see the
[Re-implementation Notes](#appendix-re-implementation-notes-cross-language-port).

### Genotype Index Functions

Functions in `src/diploid.cc` for mapping between genotypes and indices:

**alleles_gt(i, j)** - Compute genotype index from two allele indices:
```
gt_index = j*(j+1)/2 + i  (where i <= j)
```
If i > j, they are swapped first. Implements upper-triangular matrix indexing.

**gt_alleles(gt)** - Extract allele indices from genotype index:
```
j = floor((sqrt(8*gt+1) - 1) / 2)
i = gt - j*(j+1)/2
```

**genotypes(n_allele)** - Count of diploid genotypes for n alleles:
```
count = n_allele * (n_allele + 1) / 2
```

### Genotype Revision (Optional)

Function: `revise_genotypes()` in `src/genotyper.cc`

When `revise_genotypes=true`:
1. Uses input PL/GL from gVCF
2. Applies population priors from unified allele frequencies
3. Calibrates priors by SNV vs indel type
4. Prevents rare homozygous inflation from priors
5. Outputs revised GT and GQ

**Early-Exit Optimization** (`genotyper.cc:110-128`):
The algorithm checks if revision is needed before expensive PL extraction:
```cpp
bool needs_revision = false;
// Checks for:
// 1. Lost ALT alleles in genotype (allele_mapping == -1)
// 2. Homozygous ALT calls (both alleles same ALT)
// 3. <NON_REF> symbolic alleles (also considered lost)
if (!needs_revision) return Status::OK();  // Skip if no interesting cases
```
This optimization reduces memory allocations and PL parsing for simple cases.

**Prior Construction:**
```
For each genotype gt:
  if (allele unmapped AND !monoallelic):
    prior = log(max(lost_allele_frequency, min_assumed_allele_frequency))
  else if (homozygous ALT):
    prior = log(max(allele_frequency, min_assumed_allele_frequency))

  Calibration:
    calibration = indel ? indel_prior_calibration : snv_prior_calibration
    gt_log_prior[gt] = min(0, calibration * prior)  // cap penalty magnitude
```

**Indel Detection for Calibration** (`genotyper.cc:167-174`):
```cpp
// Only MAPPED alleles count, and length is measured against the UNIFIED ref (not the input ref):
bool gt_has_indel =
    (allele_mapping[als.first]  > 0 && us.alleles[allele_mapping[als.first]].dna.size()  != us.alleles[0].dna.size()) ||
    (allele_mapping[als.second] > 0 && us.alleles[allele_mapping[als.second]].dna.size() != us.alleles[0].dna.size());
float prior_calibration = gt_has_indel ? cfg.indel_prior_calibration : cfg.snv_prior_calibration;
gt_log_prior[gt] = std::min(0.0, prior_calibration * gt_log_prior[gt]);
```
If any **mapped** allele in the genotype is an indel, the ENTIRE genotype's prior uses
`indel_prior_calibration`. Two refinements the simplified `allele1_length != ref_length` form
hides: (1) an allele only counts when `allele_mapping > 0` — an **unmapped** allele (lost, or
REF at index 0) does **not** make the genotype "indel"; and (2) length is compared on the
**unified** alleles (`us.alleles[i].dna.size()` vs the unified REF `us.alleles[0].dna.size()`),
not on the raw input allele/REF lengths. The `std::min(0.0, ...)` ensures the prior never
increases likelihood (only penalizes).

**Homozygous-ALT Protection** (`genotyper.cc:203-206`):
```cpp
if (homalt && map_gt == 0) {
    // Prevent revision of 1/1 (or 2/2) to 0/0
    map_gt = silver_gt;  // Use second-best genotype instead
}
```
When revising a homozygous-ALT call, if the MAP genotype would revert to 0/0 (homozygous-REF), the code forces selection of the silver (2nd-best) genotype. This prevents rare homozygous calls from completely flipping to reference due to strong population priors. **Note:** The original GLL values are retained, so GQ reflects the actual likelihood difference.

**GQ Recalculation:**
```
GQ = min(99, round(10.0 * (map_gll - silver_gll) / log(10)))
```
Where `map_gll` is log-likelihood of MAP genotype and `silver_gll` is 2nd best.

**Timing Note:** Genotype revision occurs inside `prepare_dataset_records()` (`genotyper.cc:319-321`), immediately after record preprocessing and BEFORE records are categorized as ref/variant. This means downstream code (including `translate_genotypes()`) sees already-revised GT/GQ values.

### Squeeze Optimization

**Activation condition** (`genotyper.cc:791`):
```cpp
if (cfg.squeeze && variant_records.empty() && !all_records.empty())
```

All THREE conditions must be true:
1. `cfg.squeeze = true`
2. `variant_records.empty()` - no non-0/0 variant records
3. `!all_records.empty()` - at least one reference record exists

When activated:
1. Skip full FORMAT field processing
2. Update only DP field with power-of-2 rounding:
   ```
   if (dp > 2): dp = largest_power_of_2 <= dp
   ```
3. Set all genotypes to 0/0 (hom-REF)
4. Set all RNC to N_A (successful call)

**Rationale:** When no variants detected, only depth is informative. Rounding reduces file size and improves compressibility.

**Warning: RNC Override** (`genotyper.cc:828-829`):
```cpp
for (const auto& p : sample_mapping) {
    genotypes[p.second*2].RNC = NoCallReason::N_A;
    genotypes[p.second*2+1].RNC = NoCallReason::N_A;
}
```
The squeeze path **overwrites RNC to N_A regardless of previous state**. If `rnc` was set to something else (e.g., due to coverage issues detected earlier in `prepare_dataset_records()`), the squeeze path silently clears it. This can mask coverage problems when squeeze is enabled.

**Important interaction:** When `squeeze=true`, `more_PL` is silently disabled (`genotyper_utils.h:906`):
```cpp
if (cfg.more_PL && !cfg.squeeze) {
    format_helpers.push_back(unique_ptr<FormatFieldHelper>(new PLFieldHelper2(...)));
} else {
    format_helpers.push_back(unique_ptr<FormatFieldHelper>(new PLFieldHelper(...)));
}
```
PLFieldHelper2 is not used even if explicitly configured; standard PLFieldHelper is used instead.

### Genotype Emission Order

Before outputting, genotype alleles are reordered (`genotyper.cc:861-866`):

```cpp
if ((genotypes[2*i].allele != bcf_gt_missing && genotypes[2*i+1].allele == bcf_gt_missing) ||
    genotypes[2*i].allele > genotypes[2*i+1].allele) {
    swap(genotypes[2*i], genotypes[2*i+1]);
}
```

Since `bcf_gt_missing = 0` is smaller than any called allele (`bcf_gt_unphased(0) = 1`, etc.):
- **Missing calls (`.`) placed first** (smaller BCF-encoded value)
- Called alleles ordered so first ≤ second (canonical diploid ordering)
- Examples: `1/0` → `0/1`, `0/.` → `./0`

### Record Serialization Optimization

After constructing the output BCF record (`genotyper.cc:995-1003`):
```cpp
// Overwrite the output BCF record with a duplicate. Why? This forces htslib to
// perform some internal serialization of the data (see the static bcf1_sync
// function in vcf.c, which we can't call directly, but is called by bcf_dup).
auto ans2 = shared_ptr<bcf1_t>(bcf_dup(ans.get()), &bcf_destroy);
ans = move(ans2);
```

- `bcf_dup()` is called to force htslib serialization (`bcf1_sync`)
- This moves serialization work from worker threads instead of single write thread
- Improves parallelization of output generation
- Without this, all serialization would happen in the single writer thread, creating a bottleneck

### Residuals Output

When `output_residuals=true` and there are lost calls:
- Generates YAML-formatted record with original input records
- **Residual RNCs**: LostDeletion, LostAllele, UnphasedVariants, OverlappingVariants, InputNonCalled
- **Non-residual RNCs**: N_A, MissingData, PartialData, InsufficientDepth, MonoallelicSite

### NoCall Reasons (RNC)

Enum: `NoCallReason` in `include/genotyper.h`

| Code | Enum | Meaning |
|------|------|---------|
| `.` | `N_A` | Successfully called |
| `M` | `MissingData` | No gVCF coverage at all |
| `P` | `PartialData` | Incomplete coverage (some positions uncovered) |
| `D` | `InsufficientDepth` | Below `required_dp` threshold |
| `-` | `LostDeletion` | Deletion allele not representable in unified site |
| `L` | `LostAllele` | Other non-representable allele |
| `U` | `UnphasedVariants` | Multiple non-overlapping variants in same sample |
| `O` | `OverlappingVariants` | Conflicting overlapping variants |
| `1` | `MonoallelicSite` | No assertion about ref/alt presence |
| `I` | `InputNonCalled` | Input gVCF was already non-called |

**Implementation note (`genotyper.cc:930-947`).** In the emitting `switch`,
`MissingData` has **no explicit `case`** — `"M"` is the initial value and `MissingData`
falls through to `default:` (which only `assert`s). Every other reason has an explicit
`case`. A re-implementation that builds an exhaustive switch must make `MissingData`/`"M"`
the **default** branch, or an unexpected RNC will silently serialize as `M`.

---

## FORMAT Field Handling

**Source:** `src/genotyper_utils.h`

### Helper Classes

**AlleleDepthHelper** - Extracts depth from gVCF records:
- `allele_dp_format`: Field name for allele depths (default: "AD")
- `ref_dp_format`: Field name for reference depth (default: "MIN_DP")
- Factory function `NewAlleleDepthHelper()` creates appropriate variant based on format

**xAtlasAlleleDepthHelper** - Specialized subclass for xAtlas-format gVCFs (`genotyper_utils.h:1066-1113`):

| Configuration | Field Used | Purpose |
|---------------|-----------|---------|
| `ref_dp_format="RR"` | RR | Reference reads for ref allele depth |
| `allele_dp_format="VR"` | VR | Variant reads for ALT allele depth |

**Automatic activation** (`genotyper_utils.h:1119`):
```cpp
if (cfg.ref_dp_format == "RR" && cfg.allele_dp_format == "VR") {
    return xAtlasAlleleDepthHelper::Make(cfg);
}
```
When BOTH `ref_dp_format="RR"` AND `allele_dp_format="VR"` are set, the factory function automatically selects `xAtlasAlleleDepthHelper` instead of the standard helper. No explicit configuration flag needed - detection is automatic based on field names.

**Implementation differences:**
- For gVCF ref records: Reads single value from RR field (not MIN_DP)
- For variant records: Constructs AD-like array with RR for index 0, VR for index 1

**VR field behavior** (`genotyper_utils.h:1105-1113`):
```cpp
unsigned get(unsigned sample, unsigned allele) override {
    if (sample >= n_sample_ || allele >= n_allele_) return 0;
    if (allele == 0) {
        return rr_[sample];   // REF allele depth from the RR field
    } else if (!is_g_) {      // is_g_ == is_gvcf_ref_record(record)
        return v_[sample];    // VR field (stored in base member v_) - SINGLE value reused for ALL ALT alleles
    }
    return 0;
}
```
**Important:** The VR field provides a single value that is reused for ALL ALT alleles in the genotype. This differs from standard AD field behavior where each allele has its own depth. For multi-allelic sites, all ALT alleles report the same depth.

**ADFieldHelper** - Lifts AD field to output:
- Handles reference confidence records via MIN_DP/DP fallback when AD missing
- Skips fields for trimmed alleles (allele_mapping = -1)
- If AD field completely absent (e.g., some HaplotypeCaller records): Fills with zeros

**Half-call censoring asymmetry** (`genotyper_utils.h:443-458`):
```cpp
Status perform_censor(vector<int32_t>& values) override {
    Status s;
    if (!censored_samples.empty()) {
        int32_t missing_value;
        S(get_missing_value(missing_value));
        for (auto& cs : censored_samples) {
            // if a half-call (cs.second), censor only the reference allele
            // depth, which can be misleading when there are overlapping or
            // unphased records.
            for (int j = 0; j < (cs.second ? 1 : count); j++) {
                values[cs.first*count+j] = missing_value;
            }
        }
    }
    return Status::OK();
}
```
- **Half-calls (`cs.second=true`)**: Only AD[0] (reference depth) is censored; AD[1+] (ALT depths) are **preserved**
- **Other no-calls (`cs.second=false`)**: ALL AD values are censored

This asymmetry exists because half-calls have valid ALT evidence (the called allele) even though the second allele is uncertain.

**PLFieldHelper** - Standard PL lifting:
- Censors if no zero PL value projects over (max-likelihood genotype lost)
- Censors if multiple variant records (can't combine PLs soundly)
- Censors if only zero projects (uninformative)
- PLs from reference bands generally not lifted over

**PLFieldHelper2** - Aggressive PL filling (enabled via `more_PL=true`):
- Uses gVCF `<*>` symbolic allele PL values for unknown output alleles
- Maps unknown alleles to symbolic allele only if ALL input alleles mapped
- Fills missing PL entries with 990 (uninformative placeholder)
- Fills censored samples with all zeros (instead of missing)
- Useful for Beagle compatibility which requires 100% PL coverage

**DPFieldHelper** - Lifts DP field:
- Applies squeeze optimization (power-of-2 rounding) if configured

**FilterFormatFieldHelper** - Moves FILTER to FT FORMAT field:
- Transfers input gVCF FILTER column into FT FORMAT field of output pVCF

> ⚠️ **Port trap — string FORMAT liftover is not generic.** The base
> `StringFormatFieldHelper::add_record_data()` is **unimplemented** — it returns
> `Status::NotImplemented()` (`genotyper_utils.h:737`; the real body is commented out). The
> only working string-field path is `FilterFormatFieldHelper` (FT). Wiring up an arbitrary
> string-typed `liftover_field` through the base class will fail at runtime, not silently
> pass through. Numeric (INT/FLOAT) fields are the supported general case.

### Multi-Record Field Combination

Lifted-over FORMAT fields (DP, AD, GQ, PL, SB, FT, and any custom `liftover_fields`) are **not**
copied verbatim. Each is described by a `retained_format_field` config
(`include/types.h:658-704`), and when several input gVCF records cover one sample at a site their
analogous values must be **combined** into a single output value. A from-scratch port must
reproduce this combine layer (`src/genotyper_utils.h:225-248`); the per-field helper classes
above sit on top of it. (This is the engine that turns *N* input records into one output value —
it is easy to miss because the preset tables only list the `combi_method` *setting*, not what it
does.)

**Field descriptor (`retained_format_field`, `types.h:658-704`):**

| Member | Meaning |
|--------|---------|
| `orig_names` | Input field name(s) to read; aliases tried in order (e.g. DP from `[MIN_DP, DP]`) |
| `name` | Output field name |
| `from` | Source column: `FORMAT` (default) or **`INFO`** (e.g. xAtlas `P`, weCall `SBPV`) |
| `type` | `INT` / `FLOAT` / `STRING` |
| `number` | `BASIC` (Number=`count`), `ALT` (Number=A), `GENOTYPE` (Number=G, permuted via the genotype-index functions), `ALLELES` (Number=. → REF+ALT, e.g. AD) |
| `count` | Values per sample when `number == BASIC` |
| `combi_method` | How to reduce values from multiple records (below) |
| `default_type` | How to fill absent values (below) |
| `ignore_non_variants` | If true, reference-confidence records are **not** used as value sources |

**Combination flow** (`combine_format_data`, `genotyper_utils.h:225-248`): for every output slot
(one per `sample × value-index`), `add_record_data` pushes **0 or 1 value per input record** into
a per-slot vector. Each slot is then reduced:

1. **Empty slot → default.** If no record contributed, the `default_type` value is substituted
   first (`:234-238`).
2. **`combi_method` selects the reducer** (`:266-278`; enum `types.h:623-628`):
   - **`MIN`** → element-wise `min` across records (used by DP, AD, GQ).
   - **`MAX`** → element-wise `max`.
   - **`MISSING`** → "combination not allowed": emit the value **only if exactly one record
     contributed**; if ≥2 records contributed, emit the missing sentinel (`missing_element_wrapper`,
     `:162-164`). Used by PL and SB — values from multiple records can't be merged soundly.
   - **`SEMICOLON`** → ordered semicolon-join (string fields, e.g. FT). **Caveat for a port:** in
     the *numeric* helper the `switch` only special-cases `MIN`/`MAX`, so `SEMICOLON` falls
     through to the `MISSING` reducer (`:275-277`); the actual join only happens in the string
     path.

**Default filling** (`DefaultValueFiller`, `types.h:646-656`; `get_default_value` `:214-224`):

- **`ZERO`** → absent values become `0` (AD uses this — hence all-zero AD for records lacking the field).
- **`MISSING`** → absent values become the missing sentinel.
- **`NONE`** → do **not** fill; the entire FORMAT field is **dropped** from the record when ≥1
  sample lacks values (per VCF spec). Note `get_default_value` itself implements only
  `ZERO`/`MISSING` (it errors otherwise), so `NONE` is enforced by the field-drop path, not the filler.

**Two combine-layer quirks** to copy exactly (`genotyper_utils.h:368-379`): (1) when an INT field
with `count > 1` and `number != BASIC` is **all-missing** for a sample, index 1 is set to
`bcf_int32_vector_end` so the field serializes as a single `.` instead of `.,.,…`; (2) AD's
all-zero fill comes from `default_type = ZERO` in *this* layer, not from `ADFieldHelper` itself.

### Field Censoring Rules

Censoring is applied based on RNC (Reason for No Call) and half-call status (`genotyper.cc:794-821`).

**The `half_call` decision** (`genotyper.cc:799`):
```cpp
bool half_call = site.monoallelic
              || genotypes[p.second*2].half_call
              || genotypes[p.second*2+1].half_call;
```
> ⚠️ **Important.** `half_call` is true not only for genuine half-calls but for **every
> monoallelic site** (`site.monoallelic`). So all output at a monoallelic site goes through
> the half-call whitelist `{DP, GQ, FT}` — AD is REF-only and PL is censored — regardless of
> the per-call RNC. The matrix below distinguishes the standalone `MonoallelicSite` *RNC*
> (which by itself triggers no censoring) from the monoallelic *site* path that actually
> governs real output.

**Detailed censoring matrix:**

| Condition | RNC | AD | PL | DP | GQ | FT |
|-----------|-----|----|----|----|----|-----|
| Successful call | N_A | ✓ | ✓ | ✓ | ✓ | ✓ |
| Half-call | N_A | REF only* | ✗ | ✓ | ✓ | ✓ |
| Missing data | MissingData | ✗ | ✗ | ✗ | ✗ | ✗ |
| Partial data | PartialData | ✗ | ✗ | ✗ | ✗ | ✗ |
| Unphased variants | UnphasedVariants | ✗† | ✗ | ✓ | ✗ | ✓ |
| Overlapping variants | OverlappingVariants | ✗† | ✗ | ✓ | ✗ | ✓ |
| Insufficient depth | InsufficientDepth | ✓ | ✓ | ✓ | ✓ | ✓ |
| Lost allele | LostAllele/LostDeletion | ✓ | ✓ | ✓ | ✓ | ✓ |
| Input non-called | InputNonCalled | ✓ | ✓ | ✓ | ✓ | ✓ |
| **Monoallelic *site*** (`site.monoallelic=true`) | (any) | REF only* | ✗ | ✓ | ✓ | ✓ |
| `MonoallelicSite` *RNC* alone (non-monoallelic site) | MonoallelicSite | ✓ | ✓ | ✓ | ✓ | ✓ |

*AD "REF only": AD[0] (reference depth) is censored, but AD[1+] (ALT depths) are preserved.

†The `UnphasedVariants`/`OverlappingVariants` AD = ✗ assumes a sample that is *not also* a half-call. Because that branch passes the sample's own `half_call` flag through (see the note below the whitelist code), a sample that is simultaneously a half-call has its AD censored **REF-only** instead of fully — the matrix row shows only the categorical (non-half-call) case.

> ⚠️ **Correction.** Earlier drafts listed a single "Monoallelic site → ✓✓✓✓✓ (censor
> nothing)" row. That is misleading: because `site.monoallelic` forces `half_call=true`
> (`genotyper.cc:799`), real monoallelic-site output is censored via the half-call whitelist
> `{DP, GQ, FT}`. The "censor nothing" behavior only describes the standalone `MonoallelicSite`
> RNC at a *non-monoallelic* site, which does not occur in practice.

**Whitelist implementation** (`genotyper.cc:806-819`) — censoring is expressed as an
*exclusion* test, not a literal whitelist set:
```cpp
// UnphasedVariants / OverlappingVariants: censor everything except DP, FT
if (name != "DP" && name != "FT")        censor(sample, half_call);

// Half-call (incl. any monoallelic site): censor everything except DP, GQ, FT
if (name != "DP" && name != "GQ" && name != "FT") censor(sample, /*half_call=*/true);
```
Note the UnphasedVariants/OverlappingVariants branch passes the sample's own `half_call`
flag through, so if that sample is *also* a half-call its AD is censored REF-only rather
than fully.

**Note:** The `half_call` flag in `one_call` struct (OR'd with `site.monoallelic`)
determines whether the half-call censoring rules apply, even when RNC is `N_A`.

---

## Configuration Parameters

### unifier_config

| Parameter | Default | Purpose |
|-----------|---------|---------|
| `drop_filtered` | false | Drop alleles where all observations fail FILTER |
| `min_AQ1` | 0 | Min AQ for single observation to keep allele |
| `min_AQ2` | 0 | Min AQ for multiple observations to keep allele |
| `min_GQ` | 0 | Min GQ for genotype to count towards copy number |
| `min_allele_copy_number` | 1 | Minimum estimated copies to keep allele. **Preset override:** the experimental `GxS` preset sets this to `0` (`cli_utils.cc:1125`) — the only preset that admits zero-copy alleles |
| `max_alleles_per_site` | 0 | Max ALT alleles per site (0=unlimited) |
| `preference` | Common | Prefer Common (high copy) vs Small (shorter) alleles when pruning |
| `monoallelic_sites_for_lost_alleles` | false | Create separate sites for lost quality-pass alleles |

### genotyper_config

| Parameter | Default | Purpose |
|-----------|---------|---------|
| `revise_genotypes` | false | Refine calls using population frequency priors |
| `min_assumed_allele_frequency` | 0.0001 | Floor for rare allele frequency in revision. Source comment suggests a runtime value of `max(1/(2N), 0.0001)` (`types.h:713`) |
| `snv_prior_calibration` | 1.0 | SNV prior adjustment factor for genotype revision |
| `indel_prior_calibration` | 1.0 | Indel prior adjustment factor for genotype revision |
| `required_dp` | 0 | Min depth for calls (0=no filter) |
| `allow_partial_data` | false | Allow calls without full site coverage |
| `allele_dp_format` | "AD" | FORMAT field name for allele depths |
| `ref_dp_format` | "MIN_DP" | FORMAT field name for reference depth |
| `output_residuals` | false | Output residual values for debugging |
| `output_format` | BCF | Output format: BCF (compressed), VCF (uncompressed), SAV (Savvy 2.1), VCZ (VCF-Zarr) |
| `liftover_fields` | [] | Custom FORMAT fields to lift over to output |
| `more_PL` | false | Use aggressive PL filling (PLFieldHelper2) for better Beagle compatibility |
| `trim_uncalled_alleles` | false | Remove alleles not called in any sample |
| `squeeze` | false | Compact DP values; omit AD if no ALT reads |
| `top_two_half_calls` | false | Create het from two non-overlapping variants |

### Configuration Interactions

Some configuration options have non-obvious interactions:

| Option A | Option B | Interaction |
|----------|----------|-------------|
| `squeeze=true` | `more_PL=true` | `more_PL` is **silently disabled**; PLFieldHelper2 not used |
| `allow_partial_data=true` | InputNonCalled validation | Validation **skipped** if variant records exist |
| `trim_uncalled_alleles=true` | Monoallelic sites | Can delete entire monoallelic record if ALT trimmed |
| `top_two_half_calls=true` | >2 overlapping variants | Allows het call from best 2 (otherwise OverlappingVariants) |
| `required_dp` | `min_ref_depth=-1` | Variant calls pass; hom-ref calls fail |

**allow_partial_data side effects:**
See detailed section [allow_partial_data Effects](#allow_partial_data-effects) for full explanation with code examples.
- When `true`: Skips `PartialData` no-call generation
- When `true`: Only variant records used for FORMAT field extraction (not ref records)
- When `true`: InputNonCalled validation gated by `variant_records.empty()`
- When `false` (default): Full site coverage required; all records used for FORMAT fields

---

## Important Constants

Defined in `include/types.h`:

| Constant | Value | Purpose |
|----------|-------|---------|
| `MAX_AQ` | 9999 | Maximum Allele Quality score |
| `GQ_BANDS` | 10 | Number of GQ bands (0-10, 10-20, ..., 90+) |
| `PLOIDY` | 2 | Diploid organism assumption |
| `top_AQ::COUNT` | 10 | Maximum AQ observations stored per allele |

**PLOIDY=2 Enforcement**: The algorithm assumes diploid organisms throughout. This is enforced at compile time via `static_assert` in `types.cc:17`:
```cpp
static_assert(zygosity_by_GQ::PLOIDY == 2, "PLOIDY needs to be two");
```
Haploid or polyploid genomes are not supported.

**Frequency precision**: Allele frequencies rounded to 6 decimal places (`roundf(freq*1e6f)/1e6f`)

**PL sentinel values**:
- `990`: Uninformative PL value (used by PLFieldHelper2)
- `bcf_int32_missing`: Standard BCF missing value

---

## Key Data Structures

### discovered_allele_info

Location: `include/types.h`

```cpp
struct discovered_allele_info {
    bool is_ref;              // Is this the reference allele?
    bool all_filtered;        // All observations failed FILTER?
    top_AQ topAQ;             // Top 10 AQ observations
    zygosity_by_GQ zGQ;       // GQ-band zygosity matrix
    range in_target;          // Optional target region overlap
};
```

### top_AQ

```cpp
struct top_AQ {
    array<int, 10> V;         // Top 10 AQ values (sorted descending)
    // V[0] = highest AQ observation
    // V[1] = second highest, etc.
    // Initialized to -1 (distinguishes no observation from AQ=0)

    void operator+=(const top_AQ& rhs);  // Merges observations, keeps top 10
};
```

### zygosity_by_GQ

```cpp
struct zygosity_by_GQ {
    unsigned M[GQ_BANDS][PLOIDY];  // GQ_BANDS=10, PLOIDY=2
    // M[gq_band][zygosity_index]
    // gq_band: 0-9 for GQ ranges 0-10, 10-20, ..., 90+
    // zygosity_index: 0=heterozygous (1 copy), 1=homozygous (2 copies)

    unsigned copy_number(int minGQ) const;  // returns sum of M[i][j]*(j+1) for i >= minGQ/10
};
```

### one_call

Location: `include/genotyper.h`

```cpp
struct one_call {
    int32_t allele = bcf_gt_missing;  // Allele index or bcf_gt_missing
    NoCallReason RNC = NoCallReason::MissingData;  // Reason if no-call
    bool half_call = false;           // Is this a half-call?
};
```

**half_call flag usage:**
- Set to `true` in `translate_genotypes()` when a half-call is created from overlapping records
- Affects FORMAT field censoring: AD[0] censored but AD[1+] preserved, PL censored, GQ kept
- Can be `true` even when `RNC = N_A` (successful call)
- Used by `ADFieldHelper::perform_censor()` to apply half-call-specific censoring rules

### bcf1_t_plus

Location: `include/genotyper.h`

```cpp
struct bcf1_t_plus {
    shared_ptr<bcf1_t> p;     // BCF record pointer
    bool is_ref;              // Is reference confidence record?
    vector<int> gt;           // Genotype values
    vector<int> allele_mapping;  // Input -> unified allele mapping
    vector<bool> deletion_allele; // Which alleles are deletions
    bool was_haploid;         // Original record was haploid?
};
```

---

## Output VCF Record Structure

### Standard Fields

| Field | Source |
|-------|--------|
| CHROM, POS | From unified site |
| REF | Unified reference allele |
| ALT | Unified ALT alleles (quality-sorted) |
| QUAL | From unified site quality score |
| ID | Normalized: `chr_pos_ref_alt` for each ALT |
| FILTER | MONOALLELIC if applicable |

**ID Generation** (`genotyper.cc:969-993`):
IDs use the **normalized (minimized)** allele representation, not the padded unified site form:
```cpp
const auto& norm = site.alleles[j].normalized;
anr << bcf_seqname(hdr, ans.get()) << "_" << (norm.pos.beg+1)
    << "_" << site.alleles[0].dna.substr(norm.pos.beg - site.pos.beg, norm.pos.size())
    << "_" << norm.dna;
```
This means the position in the ID may differ significantly from the unified site position for padded alleles.

**Example:**
- Unified site: chr1:100-105
- Normalized ALT: chr1:103-104 T>A
- ID generated: `chr1_104_T_A` (uses normalized position 103, 1-based = 104)

When `trim_uncalled_alleles=true`, the loop must search for matching alleles in the site.alleles array since trimmed alleles create gaps.

### INFO Fields

| Field | Type | Description |
|-------|------|-------------|
| AF | Float[] | Allele frequency per ALT (copies / (N*2)) |
| AQ | Integer[] | Allele quality per ALT (max AQ from discovery) |

**AF NaN Handling** (`genotyper.cc:886-898`):
```cpp
bool output_af = true;
for (int i = 1; i < site.alleles.size(); i++) {
    auto f = site.alleles[i].frequency;
    if (f == f) {  // NaN check: NaN != NaN
        af.push_back(f);
    } else {
        output_af = false;
        break;
    }
}
```
If ANY allele has `frequency=NaN`, the AF INFO field is **completely omitted** from output. There is no partial AF output - it's all-or-nothing. This can occur if frequency computation failed during unification.

### FORMAT Fields

> ⚠️ **Correction.** Only **GT** and **RNC** are emitted unconditionally by the genotyper
> core (`genotyper.cc`). **DP, AD, GQ, PL** (and **SB**) are **not intrinsic** — they are
> `liftover_fields` populated by `FormatFieldHelper`s, and their presence/semantics come
> from configuration. The standard CLI presets (`DeepVariant`, `gatk_unfiltered`, … in
> `src/cli_utils.cc:482-521`) define the defaults shown below.

| Field | Type | Emitted by | Notes |
|-------|------|-----------|-------|
| GT | String | core | Diploid genotype (e.g., `0/1`) |
| RNC | String | core | Reason for No Call (one char per call → 2 chars/diploid) |
| DP | Integer | liftover (preset default) | `orig_names: [MIN_DP, DP]`, `combi_method: min`, `ignore_non_variants`. **Not universal** — `DeepVariantWES_MED_DP` uses `ref_dp_format: MED_DP` with `orig_names: [MED_DP, DP]` (`cli_utils.cc:992,994`); `Strelka2` uses `[MIN_DP, DP, DPI]` (`cli_utils.cc:1084`); `xAtlas` reads ref depth from `RR` (`cli_utils.cc:583`) |
| AD | Integer[] | liftover (preset default) | `orig_names: [AD]`, `number: alleles`, `combi_method: min`, `default_type: zero` |
| GQ | Integer | liftover (preset default) | `orig_names: [GQ]`, `combi_method: min`, `ignore_non_variants`. **Not** globally capped at 99 — the `min(99,…)` cap applies only when `revise_genotypes` recomputes GQ (`genotyper.cc:213`); lifted-over GQ is passed through unchanged |
| PL | Integer[] | liftover (preset default) | `orig_names: [PL]`, `number: genotype`, `combi_method: missing`, `ignore_non_variants` |
| SB | Integer[4] | liftover (**gatk-family presets only**) | `orig_names: [SB]`, `combi_method: missing`, strand-bias components. Defined **only** in the `gatk`/`gatk_unfiltered` presets (`cli_utils.cc:499-505`); the `DeepVariant*`/`Strelka2` presets **omit SB entirely**, so it is *not* a universal default. (The `weCall`/`weCall_unfiltered` presets instead carry a different strand-bias field, `SBPV` — `Number=A` float, FORMAT-sourced — at `cli_utils.cc:735,796`; the `xAtlas` presets carry **neither** SB nor SBPV, instead lifting an INFO-sourced `P` p-value plus `FT`.) |

INFO `AF`/`AQ` are emitted by the core, but conditionally: `AF` is omitted entirely if
**any** ALT frequency is NaN (`genotyper.cc:886-895`), and `AQ` is emitted only when at
least one ALT has non-zero quality (`genotyper.cc:900-912`).

---

## Source Files Summary

| File | Purpose |
|------|---------|
| `src/unifier.cc` | Allele unification algorithm core |
| `src/genotyper.cc` | Genotype calling logic |
| `src/genotyper_utils.h` | Helper classes for FORMAT field processing |
| `src/discovery.cc` | Allele discovery from gVCFs |
| `src/diploid.cc` | Diploid genotype math & PL/GL handling |
| `include/types.h` | Core data structures and config definitions |
| `include/unifier.h` | Unifier interface |
| `include/genotyper.h` | Genotyper interface, NoCallReason enum, one_call/bcf1_t_plus structs |

---

## Algorithm Summary

GLnexus implements a sophisticated joint-calling algorithm that:

1. **Discovers** alleles from all input gVCFs using PL-derived Allele Quality (AQ) and genotype-derived copy number estimates

2. **Unifies** alleles by:
   - Minimizing to canonical representation
   - Partitioning into non-overlapping active regions
   - Pruning based on quality thresholds (AQ) and frequency (copy number)
   - Creating unified multiallelic sites

3. **Genotypes** by:
   - Translating input calls through allele mapping
   - Combining overlapping variants intelligently
   - Optionally revising using population frequency priors
   - Tracking detailed no-call reasons

4. **Outputs** unified VCF with:
   - Rich quality annotations (AQ, AF per allele)
   - Lifted-over FORMAT fields (AD, DP, PL)
   - Detailed no-call reason codes (RNC)

The key innovation is computing **Allele Quality (AQ)** from genotype likelihoods (PL) and **allele copy number** from zygosity-by-GQ statistics, enabling principled filtering and frequency estimation without external population databases.

---

## Appendix: Re-implementation Notes (cross-language port)

The main body above describes the algorithm's *behavior*. This appendix collects the
low-level details a from-scratch implementation in another language needs to reproduce
GLnexus's **exact** output — constants, htslib encodings, numeric formulas, and
determinism-critical ordering rules that the prose omits. Line citations are to the
state of the source at the time of verification and may drift; treat the described
*behavior* as authoritative and re-locate by symbol name.

### A. Coordinate system

- Ranges are **0-based, half-open** `[beg, end)` internally. `range::size() == end - beg`.
- `range(bcf record)` sets `beg = POS` (0-based), `end = beg + rlen` (`types.h`).
- VCF/display output is **1-based**: `range::str()` prints `beg + 1`.
- All `overlaps` / `contains` / `within` / `contiguous` math assumes half-open semantics.

### B. Numeric conventions & exact formulas

| Quantity | Formula | Source | Notes |
|---|---|---|---|
| PL → ln-likelihood | `ln L = PL / (-10 · log10(e))` = `-PL · ln(10) / 10` | `diploid.cc:108,121` | `LOG10_E = log10(exp(1.0))`. **PL-only** (GL path is dead). |
| PL missing | `ln L = log(0) = -inf` | `diploid.cc:118-119` | for `bcf_int32_missing` or `bcf_int32_vector_end` |
| PL negative | hard error | `diploid.cc:122-123` | |
| AQ (standard) | `min(MAX_AQ, (int) round(10 · max(0, maxLL_with − maxLL_without) / ln(10)))` | `diploid.cc:174-175` | natural-log inputs; `round` = half-away-from-zero. `with==-inf → 0`; `without==-inf → MAX_AQ`. |
| AQ (xAtlas) | `p == 1.0 ? 9999 : (int)(-10 · log10f(1 − p))` | `discovery.cc:62` | **different rounding**: truncation (no `round`), single-precision `log10f`; `p` validated in `[0,1]`. **No `MAX_AQ` clamp** — unlike the standard path there is no `min(MAX_AQ, …)`; it relies solely on the `p == 1.0 → 9999` special case, so a `p` extremely close to (but ≠) 1.0 can in principle yield AQ > 9999. |
| GQ (revision only) | `min(99, (int) round(10 · (map_gll − silver_gll) / ln(10)))` | `genotyper.cc:213` | non-revised GQ is lifted through unchanged. |
| Allele frequency | `roundf(copy_number / (N·PLOIDY) · 1e6f) / 1e6f` | `unifier.cc:551-552` | 6 dp, single precision. |
| Lost-allele frequency | `min(1.0f, ceilf(Σcopy_number / (N·PLOIDY) · 1e6f) / 1e6f)` | `unifier.cc:566-573` | rounds **up**, capped at 1. |
| Copy number | `Σ_{i ≥ clamp(minGQ/10)} M[i][0]·1 + M[i][1]·2` | `types.h:371-382` | het→×1, hom→×2. |
| GQ band index | `min(max(GQ,0)/10, GQ_BANDS−1)` | `types.h:354` | clamp to `[0,9]`. |

### C. htslib VCF/BCF encodings (reproduce when reading/writing VCF directly)

- **GT encoding**: missing = `bcf_gt_missing` (0). For 0-based allele index `a`:
  unphased = `(a+1) << 1`; phased = `((a+1) << 1) | 1`. Decode: `allele = (x >> 1) - 1`;
  missing iff `(x >> 1) == 0`. The diploid GT array is per sample: `gt[2*s]`, `gt[2*s+1]`.
- **Emission order** (`genotyper.cc:863-866`) relies on this: since `bcf_gt_missing = 0`
  sorts below any called allele, the swap places missing first and orders called alleles
  ascending (`1/0 → 0/1`, `0/. → ./0`).
- **Missing sentinels**: int `bcf_int32_missing`; float `bcf_float_missing` (a specific
  NaN bit pattern set via a union, **not** produced arithmetically); vector terminator
  `bcf_int32_vector_end`.
- **All-missing vector collapse** (`genotyper_utils.h:374-379`): when every entry of a
  multi-valued INT field for a sample is missing and `count > 1`, the writer sets index 1
  to `bcf_int32_vector_end` so the field serializes as a single `.` instead of `.,.,…`.
- **QUAL** is a `float`; missing = `bcf_float_missing` (NaN). The half-call selection
  negates QUAL for sorting, so NaN ordering is undefined — real records carry finite QUAL.
- **Haploid detection**: `bcf_get_genotypes` returns one GT integer per sample
  (`nGT/n_sample == 1`). Rewrite (`genotyper.cc:44-54`): move the value to slot 1, set
  slot 0 = `bcf_gt_missing`, set `was_haploid` (**Stage 3 only**).
- **Symbolic allele**: `len > 1 && allele[0]=='<' && allele[len-1]=='>'`. **Ref-confidence
  record** (`is_gvcf_ref_record`): `n_allele == 1` OR (`n_allele == 2` and ALT is symbolic).

### D. Allele alphabet checks

- `is_dna` (`types.cc:26-43`): non-empty, **uppercase `A/C/G/T` only**. Lowercase and IUPAC
  ambiguity codes return false. Used for ALT alleles and for the unification lookup key.
- `is_iupac_nucleotides` (`types.cc:44-73`): non-empty, uppercase `A C G T U R Y S W K M B
  D H V N`. Used for REF alleles (looser than ALT).
- Inputs are uppercased during discovery (`discovery.cc:79,94`) **before** these checks; a
  port must uppercase first or otherwise replicate this case sensitivity.
- The `allele` **constructor itself** validates against `is_iupac_nucleotides` and **throws**
  `std::invalid_argument` on a non-IUPAC sequence (`types.h:246-249`). So every `allele`
  object — including the unification lookup keys — permits ambiguity codes / `N`, even though
  ALT *lookups* are separately gated by the stricter `is_dna`. A port must reproduce this
  construct-time check (a hard throw, distinct from the `is_dna` silent-skip filter) to match
  both the accepted alphabet and the failure mode.

### E. Ordering / tiebreak rules (determinism-critical)

- `range::operator<` (`types.h:165-167`): lexicographic `(rid, beg, end)`.
- `allele::operator<`: `(pos, dna)` — **this keys the `pruned` map, hence lost-allele order**.
- `unified_site::operator<` (`types.h:487-492`): `pos`, then **non-monoallelic sorts first**
  at equal pos, then `alleles`, then `unification` — governs final site interleaving after
  `inplace_merge`.
- `unified_allele::operator<` (`types.h:449-451`) is **not lexicographic** — it is a chained
  `||` of independent `<` comparisons: `dna < rhs.dna || normalized < rhs.normalized ||
  quality < rhs.quality || frequency < rhs.frequency`. This is **not** a strict weak ordering
  in the usual sense, yet it is load-bearing: it is invoked transitively by
  `unified_site::operator<` (when the `pos`/`monoallelic` keys tie and the `alleles` vectors
  are compared) and it orders any `std::map`/`set` keyed on `unified_allele`. A faithful port
  must replicate this exact malformed form — **do not "fix" it** to a tuple/lexicographic
  compare, or site ordering and dedup will diverge. (The primary ALT *output* order is
  unaffected — that is always `minimized_allele_common_lt`, below.)
- `top_AQ` (`types.h`): keeps the top `COUNT = 10` observations, **descending**, unused slots
  initialized to `-1`; merge = `partial_sort` of the union truncated to 10. `V[0]` = max AQ.
  **`V[1] == -1` when only one observation exists**, so `check_AQ`'s `V[1] >= min_AQ2` clause
  can never be met by a singleton — even if `min_AQ2 == 0`.
- Final ALT order in a unified site is **always** `minimized_allele_common_lt`, regardless of
  `cfg.preference` (`unifier.cc:532`); `preference` only affects *which* alleles survive.
- Half-call selection (`genotyper.cc`): sort tuples `(-QUAL, insertion_index, …)` ascending ⇒
  QUAL descending, ties broken by earlier insertion (iteration order over records).

### F. Minimization & padding (exact)

- `minimize_allele` (`unifier.cc`): **right-trim** matching trailing bases first, then
  **left-trim** matching leading bases; always keep **≥1 base** in the ALT. Assumes inputs
  are already left-aligned (performs no realignment).
- `pad_alt_allele` (`unifier.cc:378-385`): given a REF spanning the site and an ALT inside it,
  `l = alt.beg − ref.beg`, `r = ref.end − alt.end`, then
  `alt.dna ← ref.dna[0:l] + alt.dna + ref.dna[len−r : len]`, `alt.pos ← ref.pos`.
- **Three unification keys per allele** (explicit `originals` + `fill_implicit_unification`,
  `types.cc:402-407`): *original* (as discovered), *padded* (`site.pos` + padded dna),
  *normalized* (minimized). The implicit (padded + normalized) entries are dropped on YAML
  serialize and rebuilt on load.

### G. Config defaults & behavior gotchas

- **`required_dp` default is `0` in the struct**, making every `>= required_dp` depth check a
  no-op. The CLI presets are **split**: the `gatk`/`xAtlas`/`weCall` families set
  `required_dp: 1` (`cli_utils.cc:480,530`), while the `DeepVariant*` and `Strelka2` presets
  leave it at `0` (e.g. `cli_utils.cc:838`). State which preset/value you intend — porting
  "the GLnexus default" is ambiguous because it depends on the caller preset.
- **Other preset-overridden defaults (don't assume the struct default runs):** the experimental
  `GxS` preset sets `min_allele_copy_number: 0` (`cli_utils.cc:1125`) — uniquely admitting
  zero-copy alleles; and the DP liftover's `orig_names`/`ref_dp_format` vary by preset
  (`[MIN_DP, DP]` default; `MED_DP`+`[MED_DP, DP]` for `DeepVariantWES_MED_DP` at
  `cli_utils.cc:992,994`; `[MIN_DP, DP, DPI]` for `Strelka2` at `cli_utils.cc:1084`; `RR` for
  `xAtlas` at `cli_utils.cc:583`).
- **`min_ref_depth` is per-dataset**, re-initialized to `-1` each dataset iteration
  (`genotyper.cc:765`) — it does not persist across datasets, though the output `genotypes` vector
  does.
- **`fill_allele` defaults each called slot's RNC to `InputNonCalled`** before reading the input GT
  (`genotyper.cc:533`); a present variant record whose chosen allele slot is `vector_end`/missing
  retains `InputNonCalled`, not `MissingData`.
- **`min_ref_depth == -1` asymmetry**: variant calls treat `-1` as **PASS** (`rd < 0`
  short-circuits, `genotyper.cc:538-540`); hom-ref `0/0` calls treat `-1` as **FAIL** (no ref
  evidence); monoallelic sites don't check ref depth at all.
- **`max_alleles_per_site`**: `0` = unlimited; the cap check fires only when value `> 1`; the
  **REF allele counts** toward the cap (`unifier.cc:325`).
- **`squeeze`**: active only when `cfg.squeeze && variant_records.empty() &&
  !all_records.empty()` (`genotyper.cc:791`). Rounds DP down to a power of two via
  `for (dp=2; dp*2 <= odp; dp*=2)` and only for `dp > 2` (so 0,1,2 unchanged; 3→2, 4→4, 5→4);
  force-sets GT to `0/0`; **overwrites RNC to `N_A`** (can mask earlier coverage RNCs); and
  silently disables `more_PL`.
- **Discovery does not skip ref-confidence blocks itself** — it `assert`s they are absent
  (`discovery.cc:37`). Filtering is the caller's responsibility, via the iterator predicate
  `is_gvcf_ref_record` in `service.cc`.

### H. Constants (`types.h`)

`MAX_AQ = 9999`, `GQ_BANDS = 10`, `PLOIDY = 2` (compile-time `static_assert(... == 2)` at
`types.cc:17`), `top_AQ::COUNT = 10`. PL "uninformative" placeholder = `990` (PLFieldHelper2).

### I. Pipeline-stage cheat-sheet for a port

1. **Discovery** (per input record): uppercase alleles → validate (`is_dna`/`is_iupac`) →
   PL→ln → `topAQ` (per allele, top-10) + `zygosity_by_GQ` (10×2 matrix). xAtlas/haploid
   special cases. Ref blocks pre-filtered by the caller.
2. **Merge** discovered alleles across datasets (Section B/§Allele Merging — mind the
   size-vs-`operator<` split).
3. **Unify**: minimize → `partition` into active regions → per region: `unify_ref` →
   `unify_nonaligned_alts` → `prune_alleles` (AQ/copy-number/greedy site assignment) →
   `unify_alleles` (build 3-key unification map, frequencies). Lost alleles → optional
   monoallelic sites (position-ordered).
4. **Genotype** (per site, per dataset): select/validate records → optional `revise_genotypes`
   → `translate_genotypes` (call modes, half-call logic) or `translate_monoallelic` →
   liftover FORMAT fields with censoring → emit BCF (GT/RNC core; DP/AD/GQ/PL/SB via liftover).

### J. Fatal errors vs. silent fallbacks

The prose above frames several malformed-input situations as "silent fallback to 0 / skip,"
but a number of validations are **fatal** — they return a non-OK `Status` that aborts the
operation rather than degrading gracefully. A faithful port must reproduce *which* is which,
because the distinction changes whether a bad record drops a value or kills the run.

**Silent fallbacks** (degrade, do not abort):

- **Missing/malformed GQ** → treated as `GQ = 0` (`diploid.cc:71-72,81`); affects only the
  zygosity-by-GQ band.
- **Missing PL** → `bcf_get_genotype_log_likelihoods` returns `NotFound`, and the caller
  treats AQ as `0` for all alleles (`diploid.cc:139`, handled in `bcf_alleles_topAQ`). No abort.
- **Per-entry missing/vector-end PL** → that genotype's ln-likelihood is `-inf` (`diploid.cc:118-119`).
- **Non-DNA / symbolic ALT in genotyping** → silently unmapped (`allele_mapping = -1`),
  becomes a `LostAllele`/`LostDeletion` no-call, not an error (`genotyper.cc:68,289`).

**Fatal errors** (return non-OK `Status`, abort the call):

- **Missing or wrong-arity GT** after the haploid rewrite — `gt.empty() || nGT != 2*n_sample`
  → `Status::Failure("bcf_get_genotypes")` (`diploid.cc:67`; genotyper side `genotyper.cc:55-57`).
  GT is *mandatory*; only GQ is optional.
- **GLL size mismatch** — `gll.size() != n_sample*nGT` → `Status::Invalid("alleles_topAQ")`
  (`diploid.cc:146`).
- **Negative PL** → `Status::Invalid` (`diploid.cc:122-123`).
- **Invalid REF allele alphabet** (fails `is_iupac_nucleotides`) → `Status::Invalid("invalid
  reference allele")` aborting discovery (`discovery.cc:105-108`) — this fires **regardless**
  of whether any ALT was produced at the site.
- **xAtlas `P` out of range** (`p != p || p < 0 || p > 1`) → `Status::Invalid` (`discovery.cc:57`);
  and a `P`-tagged record without exactly 2 alleles / 1 sample → `Status::Invalid` (`discovery.cc:48`).
- **Inconsistent REF alleles** at one position (same pos, differing REF DNA) →
  `Status::Invalid` in both discovery refcheck and unification (`unifier.cc:130-131`).
- **Incomplete REF coverage** during `unify_ref` → error "Incomplete REF allele coverage…"
  (`unifier.cc:369`).

### K. Other porter gotchas surfaced during verification

- **xAtlas AQ overrides only the ALT.** The xAtlas path replaces `topAQ[1]` (the single ALT's
  AQ) but leaves `topAQ[0]` (REF) from the PL path intact (`discovery.cc:65-66`) — it is not a
  whole-record override.
- **Discovery merge granularity.** Discovery builds a per-dataset allele map and calls
  `merge_discovered_alleles` **once per dataset** (`discovery.cc:111`). Within a single dataset,
  re-inserting an identical allele key is a `std::map::insert` **no-op** (stats are *not*
  summed); the same-/different-`in_target` merge logic only runs *across* datasets. Summing
  topAQ/copy-number at the wrong granularity is a common porting bug.
- **ID REF substring** comes from the *site* REF (`site.alleles[0].dna`), not the per-allele
  normalized REF (`genotyper.cc`), even though the ID position is the normalized position.
- **AD zero-fill and all-missing INT collapse** live in the combine layer, driven by
  `default_type = ZERO` and a `count > 1` INT-only collapse to a single `.`
  (`genotyper_utils.h:368-379`), not in the per-field helper.
