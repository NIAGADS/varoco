//! `SiteMeta`/`Call` fixtures shared by the BCF and VCF encoder identity gates.
//!
//! Both encoders are gated by rendering each fixture through `writer::build_record` and through
//! the direct encoder and asserting byte equality, so a case added here tightens both gates at
//! once. Changing a value here weakens both, so treat these as frozen unless a real defect
//! motivates the edit.
//!
//! CEILING: no fixture may carry an allele index >= 63. The BCF oracle goes through
//! `build_record` -> noodles, which computes `(i + 1) << 1` in `i8` and then `u8::try_from`s it,
//! so it ERRORS from index 63 up. The VCF oracle has no such limit and simply inherits the
//! ceiling. `Call.gt` is `Option<u8>`, the default `--max-alleles-per-site` is 32, and the
//! measured maximum on the 80k chr21 store is 31 ALTs, so this costs no realistic coverage.

use crate::decode::{SidecarFixtureRow, SidecarRow, sidecar_row_from};
use crate::{Call, SiteMeta};

/// A fixture's `Call`s together with the AD/PL/SB that belong beside them.
///
/// Those three fields left `Call` when the reader moved to one flat per-row buffer, so genotypes
/// and liftover values are now two values that must stay aligned; carrying them in one fixture is
/// what stops a call site pairing one fixture's calls with another's sidecar.
pub(crate) struct CallFixture {
    pub(crate) calls: Vec<Call>,
    samples: Vec<SidecarFixtureRow>,
}

impl CallFixture {
    pub(crate) fn sidecar(&self) -> SidecarRow {
        sidecar_row_from(&self.samples)
    }
}

pub(crate) fn biallelic_site() -> SiteMeta {
    SiteMeta {
        start: 1000,
        end: 1001,
        ref_allele: b"A".to_vec(),
        alt_alleles: vec![b"T".to_vec()],
        ac: vec![3],
        af: vec![0.375],
        an: 8,
        monoallelic: false,
        qual: Some(30),
    }
}

/// ALT length grows with the index, so the 16-ALT fixture also carries ALT strings of 15+ bytes
/// -- the shared section's own crossing of the type-descriptor length nibble, which a matrix of
/// single-base ALTs would never reach.
pub(crate) fn multiallelic_site(alt_count: usize) -> SiteMeta {
    let alt_alleles: Vec<Vec<u8>> = (0..alt_count)
        .map(|i| std::iter::once(b'T').chain(std::iter::repeat_n(b'A', i)).collect())
        .collect();
    SiteMeta {
        start: 20_000,
        end: 20_001,
        ref_allele: b"C".to_vec(),
        alt_alleles,
        ac: (0..alt_count).map(|i| i as u32 + 1).collect(),
        af: (0..alt_count).map(|i| (i as f64 + 1.0) / 64.0).collect(),
        an: 6,
        monoallelic: false,
        qual: Some(97),
    }
}

/// A deletion whose REF length differs from the site span, so `rlen` and `end - start` disagree.
pub(crate) fn monoallelic_site() -> SiteMeta {
    SiteMeta {
        start: 33_000,
        end: 33_010,
        ref_allele: b"CAG".to_vec(),
        alt_alleles: vec![b"C".to_vec()],
        ac: vec![0],
        af: vec![0.0],
        an: 0,
        monoallelic: true,
        qual: Some(0),
    }
}

pub(crate) fn legacy_site_without_qual() -> SiteMeta {
    SiteMeta { qual: None, ..biallelic_site() }
}

fn present(values: &[i32]) -> Option<Vec<Option<i32>>> {
    Some(values.iter().copied().map(Some).collect())
}

/// The AD/PL/SB every `full_call` sample carries.
fn full_slots() -> SidecarFixtureRow {
    (present(&[7, 5]), present(&[0, 3, 9]), present(&[1, 2, 3, 4]))
}

pub(crate) fn full_call(gt: (Option<u8>, Option<u8>)) -> Call {
    Call {
        gt,
        dp: Some(12),
        gq: Some(40),
        rnc: ('.', '.'),
    }
}

pub(crate) fn typical_calls() -> CallFixture {
    let mut calls = vec![
        full_call((Some(0), Some(0))),
        full_call((Some(0), Some(1))),
        full_call((Some(1), Some(1))),
    ];
    calls[1].dp = Some(31);
    calls[1].gq = Some(99);
    let mut samples = vec![full_slots(), full_slots(), full_slots()];
    samples[2].0 = present(&[0, 22]);
    samples[2].1 = present(&[255, 66, 0]);
    CallFixture { calls, samples }
}

pub(crate) fn calls_for_alts(alt_count: usize) -> CallFixture {
    let allele_count = alt_count + 1;
    let genotype_count = allele_count * (allele_count + 1) / 2;
    let calls = (0..3usize)
        .map(|sample| Call {
            gt: (Some(0), Some(((sample % alt_count) + 1) as u8)),
            dp: Some(20 + sample as u16),
            gq: Some(50),
            rnc: ('.', '.'),
        })
        .collect();
    let samples = (0..3usize)
        .map(|sample| {
            (
                Some((0..allele_count).map(|i| Some((i + sample) as i32)).collect()),
                Some((0..genotype_count).map(|i| Some((i * 3) as i32)).collect()),
                present(&[1, 2, 3, 4]),
            )
        })
        .collect();
    CallFixture { calls, samples }
}

pub(crate) fn all_no_call_calls() -> CallFixture {
    let mut fixture = typical_calls();
    for call in &mut fixture.calls {
        call.gt = (None, None);
        call.rnc = ('M', 'M');
    }
    fixture
}

pub(crate) fn all_ad_missing_calls() -> CallFixture {
    let mut fixture = typical_calls();
    for sample in &mut fixture.samples {
        sample.0 = None;
    }
    fixture
}

pub(crate) fn all_pl_missing_calls() -> CallFixture {
    let mut fixture = typical_calls();
    for sample in &mut fixture.samples {
        sample.1 = None;
    }
    fixture
}

pub(crate) fn mixed_ad_missing_calls() -> CallFixture {
    let mut fixture = typical_calls();
    for (index, sample) in fixture.samples.iter_mut().enumerate() {
        if index % 2 == 1 {
            sample.0 = None;
        }
    }
    fixture
}

pub(crate) fn mixed_pl_missing_calls() -> CallFixture {
    let mut fixture = typical_calls();
    for (index, sample) in fixture.samples.iter_mut().enumerate() {
        if index % 2 == 1 {
            sample.1 = None;
        }
    }
    fixture
}

pub(crate) fn half_call_calls() -> CallFixture {
    CallFixture {
        calls: vec![
            full_call((Some(0), None)),
            full_call((None, Some(1))),
            full_call((Some(1), None)),
        ],
        samples: vec![full_slots(), full_slots(), full_slots()],
    }
}

pub(crate) fn int16_width_calls() -> CallFixture {
    let mut fixture = typical_calls();
    fixture.calls[0].dp = Some(300);
    fixture.calls[1].dp = None;
    fixture
}

pub(crate) fn int32_width_calls() -> CallFixture {
    let mut fixture = typical_calls();
    fixture.samples[0].1 = present(&[0, 70_000, 1]);
    fixture.calls[1].dp = Some(65_535);
    fixture
}

pub(crate) fn negative_one_calls() -> CallFixture {
    let mut fixture = typical_calls();
    fixture.samples[0].0 = present(&[-1, 5]);
    fixture.samples[0].1 = present(&[-1, 0, -1]);
    // -121 sits inside the BCF reserved low-8 range of Int8, so SB alone must widen to Int16
    // while AD and PL stay Int8 -- width is a per-column decision, not a per-record one.
    fixture.samples[1].2 = present(&[-1, -121, 0, 4]);
    fixture
}

pub(crate) fn no_observation_calls() -> CallFixture {
    CallFixture {
        calls: (0..3)
            .map(|_| Call {
                gt: (None, None),
                dp: None,
                gq: None,
                rnc: ('M', 'M'),
            })
            .collect(),
        samples: (0..3).map(|_| (None, None, None)).collect(),
    }
}

pub(crate) fn mixed_rnc_calls() -> CallFixture {
    // Every NoCallReason code GLnexus emits (C++ `types.h` NoCallReason): N_A '.', MissingData
    // 'M', PartialData 'P', InsufficientDepth 'D', LostAllele 'L', UnrepresentableAllele 'U',
    // OverlappingVariants 'O'.
    const CODES: [(char, char); 6] =
        [('.', '.'), ('M', 'M'), ('.', 'L'), ('D', 'D'), ('P', 'U'), ('O', '.')];
    CallFixture {
        calls: CODES
            .into_iter()
            .map(|rnc| Call { rnc, ..full_call((Some(0), Some(1))) })
            .collect(),
        samples: CODES.iter().map(|_| full_slots()).collect(),
    }
}

/// A cohort of zero samples: the record has no FORMAT column at all.
pub(crate) fn empty_fixture() -> CallFixture {
    CallFixture { calls: Vec::new(), samples: Vec::new() }
}

pub(crate) fn sb_absent_calls() -> CallFixture {
    let mut fixture = typical_calls();
    for sample in &mut fixture.samples {
        sample.2 = None;
    }
    fixture
}
