//! Direct VCF text record serialisation from `SiteMeta` + `[Call]`.
//!
//! Mirrors noodles-vcf 0.83's `io::writer::record`, which is `pub(super)` and so cannot be called.
//! Going through `RecordBuf` instead costs ~8 heap allocations per sample on `GT:DP:GQ:RNC` and
//! ~14 with liftover -- a row `Vec`, a `Genotype` `Vec`, a `Box<dyn Iterator>` from `Sample::iter`,
//! a `Box` per genotype and per array value plus another per `Values::iter` -- and routes every
//! integer through `core::fmt`. Every function here is gated on byte-identity with that path; see
//! the tests below.

use anyhow::{Context, Result};
use noodles::vcf::Header;

use crate::decode::SidecarRow;
use crate::{Call, CallFields, SiteMeta};

const MISSING: u8 = b'.';
const TAB: u8 = b'\t';
const COLON: u8 = b':';
const COMMA: u8 = b',';

fn write_integer<N: itoa::Integer>(out: &mut Vec<u8>, value: N) {
    let mut buffer = itoa::Buffer::new();
    out.extend_from_slice(buffer.format(value).as_bytes());
}

/// Rust's `Display for f32` is exactly what the noodles reference path emits, so this must not be
/// swapped for `ryu`, which renders `142.0` where `Display` renders `142`. Fallible only because
/// `write!` returns `io::Result`; writing into a `Vec` cannot actually fail, and propagating beats
/// discarding the result.
fn write_f32(out: &mut Vec<u8>, value: f32) -> Result<()> {
    use std::io::Write as _;
    write!(out, "{value}")?;
    Ok(())
}

/// noodles rejects `n <= i32::MIN + 7` in VCF text as well as BCF
/// (`io/writer/record/samples/sample/value/integer.rs`). Unreachable for `DP: u16` and `GQ: u8`;
/// reachable in principle for sidecar-sourced AD, SB and PL.
fn write_checked_integer(out: &mut Vec<u8>, value: i32) -> Result<()> {
    anyhow::ensure!(
        value > i32::MIN + 7,
        "integer {value} lies in the reserved range VCF disallows"
    );
    write_integer(out, value);
    Ok(())
}

/// noodles' §1.4.7 contig rule (`io/writer/record/reference_sequence_name.rs`), checked once per
/// export rather than per record: the contig is constant for the whole file.
fn is_valid_contig(name: &str) -> bool {
    fn is_valid_char(c: char) -> bool {
        ('!'..='~').contains(&c)
            && !matches!(
                c,
                '\\' | ',' | '"' | '`' | '\'' | '(' | ')' | '[' | ']' | '{' | '}' | '<' | '>',
            )
    }

    let stripped = name.strip_prefix('<').and_then(|s| s.strip_suffix('>')).unwrap_or(name);
    let mut chars = stripped.chars();
    chars.next().is_some_and(|c| c != '*' && c != '=' && is_valid_char(c))
        && chars.all(is_valid_char)
}

/// noodles' §1.6.1.5 ALT rule, reused as REF's only delimiter check too (see `write_site`):
/// dropping REF's `resolve_base` call also dropped its out-of-alphabet rejection, so this guard
/// stands in for it there. Byte-wise `is_ascii_whitespace` plus an explicit `0x0b` check reproduces
/// noodles' `char::is_whitespace` (Unicode `White_Space`, U+0009..U+000D) exactly for ASCII: the
/// two differ only on U+000B (vertical tab), which `is_ascii_whitespace` excludes and
/// `char::is_whitespace` includes. The one remaining gap is non-ASCII Unicode whitespace (e.g.
/// U+0085 NEL), which is unreachable here since a `Vec<u8>` allele is UTF-8 and continuation bytes
/// are always >= 0x80.
fn ensure_no_delimiters(allele: &[u8]) -> Result<()> {
    anyhow::ensure!(
        !allele.iter().any(|b| b.is_ascii_whitespace() || *b == 0x0b || *b == COMMA),
        "invalid allele bytes: {}",
        String::from_utf8_lossy(allele),
    );
    Ok(())
}

fn write_allele(out: &mut Vec<u8>, allele: Option<u8>) {
    match allele {
        Some(index) => write_integer(out, index),
        None => out.push(MISSING),
    }
}

/// The '.' code renders as the VCF missing value, not the literal character: noodles
/// percent-encodes a literal '.' in a Character value to `%2E`, while GLnexus's own VCF has a bare
/// '.' there. Every other code reproduces noodles' escape rule
/// (`io/writer/record/samples/sample/value/character.rs`), so identity holds for any alphabet
/// rather than only for the codes GLnexus emits today ('.', 'M', 'P', 'D', 'L', 'U', 'O').
fn write_rnc_char(out: &mut Vec<u8>, code: char) {
    if code == '.' {
        out.push(MISSING);
    } else if code.is_ascii_control() || matches!(code, ':' | '%' | ',' | '\r' | '\n' | '\t') {
        // `percent_encoding::percent_encode_byte` is `%{:02X}`, uppercase.
        const HEX: &[u8; 16] = b"0123456789ABCDEF";
        let byte = code as u8;
        out.extend_from_slice(&[b'%', HEX[usize::from(byte >> 4)], HEX[usize::from(byte & 0x0f)]]);
    } else {
        let mut buffer = [0u8; 4];
        out.extend_from_slice(code.encode_utf8(&mut buffer).as_bytes());
    }
}

/// CHROM through INFO. `contig` is pre-validated by `VcfEncodeState::new`.
fn write_site(out: &mut Vec<u8>, contig: &[u8], site: &SiteMeta) -> Result<()> {
    out.extend_from_slice(contig);
    out.push(TAB);

    let position = site.start.checked_add(1).context("variant start + 1 overflowed")?;
    write_integer(out, position);
    out.push(TAB);

    out.push(MISSING); // ID: the record carries none
    out.push(TAB);

    // Approved divergence: noodles' `resolve_base` rewrites IUPAC codes and errors out of
    // alphabet. The BCF path copies bytes as-is (bcf_encoder.rs:429) and so does this, which is
    // what makes the two formats agree. See the 2026-07-29 design doc. Dropping `resolve_base`
    // also dropped its rejection of out-of-alphabet bytes, though, so keep a delimiter guard: a
    // TAB or NEWLINE in REF would silently shift every later column and split the CSI chunk
    // recorded for this record (writer.rs's chunk_start/chunk_end straddle write_calls).
    ensure_no_delimiters(&site.ref_allele)?;
    out.extend_from_slice(&site.ref_allele);
    out.push(TAB);

    if site.alt_alleles.is_empty() {
        out.push(MISSING);
    } else {
        for (i, alt) in site.alt_alleles.iter().enumerate() {
            if i > 0 {
                out.push(COMMA);
            }
            ensure_no_delimiters(alt)?;
            out.extend_from_slice(alt);
        }
    }
    out.push(TAB);

    match site.qual {
        // A literal QUAL of 0 must render present as `0`, not missing.
        Some(qual) => write_f32(out, qual as f32)?,
        None => out.push(MISSING),
    }
    out.push(TAB);

    // FILTER: MONOALLELIC on an unresolvable-overlap site, otherwise none. GLnexus writes '.'
    // rather than PASS for ordinary sites, so the empty case stays missing.
    if site.monoallelic {
        out.extend_from_slice(crate::writer::FILTER_MONOALLELIC.as_bytes());
    } else {
        out.push(MISSING);
    }
    out.push(TAB);

    // AN, AC, AF in build_record's insertion order into its IndexMap-backed Info.
    out.extend_from_slice(b"AN=");
    write_integer(out, i32::try_from(site.an)?);
    out.extend_from_slice(b";AC=");
    for (i, &count) in site.ac.iter().enumerate() {
        if i > 0 {
            out.push(COMMA);
        }
        write_integer(out, i32::try_from(count)?);
    }
    out.extend_from_slice(b";AF=");
    for (i, &frequency) in site.af.iter().enumerate() {
        if i > 0 {
            out.push(COMMA);
        }
        // NaN is recompute_allele_stats' marker for an AN == 0 site, where AF is undefined; it
        // renders as the missing value rather than as the literal text "NaN".
        if frequency.is_nan() {
            out.push(MISSING);
        } else {
            // BCF AF is IEEE-754 32-bit; this f64 -> f32 narrowing is the same deliberate one
            // build_record performs, not a precision bug.
            write_f32(out, frequency as f32)?;
        }
    }
    Ok(())
}

/// AD (`Number=R`), SB (`Number=4`) and PL (`Number=G`). A whole-`None` field renders as one
/// missing value; a present row comma-joins its slots, each `None` slot rendering `.`.
///
/// The reference path reaches the same bytes by two different routes, which is why both must
/// collapse here: when EVERY sample's field is `None`, `widen_all_missing_int_array_column`
/// rewrites each row to a one-element missing array; when only some are, the absent rows stay
/// whole-`None` and noodles' `write_sample` emits `.` for them directly.
fn write_integer_array(out: &mut Vec<u8>, values: Option<&[Option<i32>]>) -> Result<()> {
    match values {
        None => out.push(MISSING),
        Some(values) => {
            for (i, value) in values.iter().enumerate() {
                if i > 0 {
                    out.push(COMMA);
                }
                match value {
                    Some(n) => write_checked_integer(out, *n)?,
                    None => out.push(MISSING),
                }
            }
        }
    }
    Ok(())
}

pub(crate) fn write_genotype(out: &mut Vec<u8>, genotype: (Option<u8>, Option<u8>)) {
    write_allele(out, genotype.0);
    // Always diploid, never phased, so the separator is always '/'.
    out.push(b'/');
    write_allele(out, genotype.1);
}

fn write_call(
    out: &mut Vec<u8>,
    call: &Call,
    sample_index: usize,
    sidecar: &SidecarRow,
    emit_liftover: bool,
) -> Result<()> {
    write_genotype(out, call.gt);

    out.push(COLON);
    match call.dp {
        Some(dp) => write_integer(out, dp),
        None => out.push(MISSING),
    }

    if emit_liftover {
        out.push(COLON);
        write_integer_array(out, sidecar.ad.get(sample_index))?;

        out.push(COLON);
        // A censored or absent SB renders full-width `.,.,.,.`, not a single `.`: GLnexus skips
        // the all-missing collapse for BASIC fields (genotyper_utils.h:374). The outer `Some` is
        // what carries that: dropping it would render one `.` instead of four.
        const ABSENT_SB: [Option<i32>; 4] = [None; 4];
        write_integer_array(out, Some(sidecar.sb.get(sample_index).unwrap_or(&ABSENT_SB)))?;
    }

    out.push(COLON);
    match call.gq {
        Some(gq) => write_integer(out, gq),
        None => out.push(MISSING),
    }

    if emit_liftover {
        out.push(COLON);
        write_integer_array(out, sidecar.pl.get(sample_index))?;
    }

    out.push(COLON);
    write_rnc_char(out, call.rnc.0);
    out.push(COMMA);
    write_rnc_char(out, call.rnc.1);
    Ok(())
}

/// Everything constant across an entire export: the validated contig bytes, the FORMAT keys
/// string, the header's declared sample count (guarding against a mismatched `calls` slice), and
/// the line buffer `encode` reuses. `writer::write_indexed` builds one before its record loop and
/// threads `&mut` into each call, so the validation and the allocation happen once per export
/// rather than once per record.
pub(crate) struct VcfEncodeState {
    contig: Vec<u8>,
    format_keys: &'static [u8],
    fields: CallFields,
    sample_count: usize,
    line: Vec<u8>,
}

impl VcfEncodeState {
    pub(crate) fn new(header: &Header, contig: &str, emit_liftover: bool) -> Result<Self> {
        let fields = if emit_liftover { CallFields::Liftover } else { CallFields::Standard };
        Self::with_fields(header, contig, fields)
    }

    /// The `--format vcf-compact` encoder: every sample column is the bare `GT`.
    pub(crate) fn genotype_only(header: &Header, contig: &str) -> Result<Self> {
        Self::with_fields(header, contig, CallFields::GenotypeOnly)
    }

    fn with_fields(header: &Header, contig: &str, fields: CallFields) -> Result<Self> {
        anyhow::ensure!(is_valid_contig(contig), "contig {contig} is not a valid VCF CHROM value");
        let format_keys: &'static [u8] = match fields {
            CallFields::GenotypeOnly => b"GT",
            CallFields::Standard => b"GT:DP:GQ:RNC",
            CallFields::Liftover => b"GT:DP:AD:SB:GQ:PL:RNC",
        };
        Ok(Self {
            contig: contig.as_bytes().to_vec(),
            format_keys,
            fields,
            sample_count: header.sample_names().len(),
            line: Vec::new(),
        })
    }

    /// Encodes one record into the reused line buffer and returns it. The borrow ties the buffer's
    /// lifetime to `&mut self`, so callers must consume or copy the bytes before the next `encode`
    /// call clears and overwrites it.
    pub(crate) fn encode(
        &mut self,
        site: &SiteMeta,
        calls: &[Call],
        sidecar: &SidecarRow,
    ) -> Result<&[u8]> {
        // A record whose sample count disagrees with its own header is internally self-consistent
        // yet silently wrong, and no downstream reader will catch it the way htslib catches a
        // header/data length clash. Catch it here, the only place both counts are in scope.
        anyhow::ensure!(
            calls.len() == self.sample_count,
            "record has {} calls but the header declares {} samples",
            calls.len(),
            self.sample_count,
        );
        // Where the calls and the sidecar MEET: `write_call` below indexes `sidecar` by the
        // position of each call, so a short or foreign row would silently render MISSING.
        sidecar.ensure_aligned(calls.len(), "VCF record")?;
        self.line.clear();
        write_site(&mut self.line, &self.contig, site)?;
        // noodles omits the FORMAT column AND its leading tab when a record has no samples
        // (`io/writer/record.rs`, `if !samples.is_empty()`).
        if !calls.is_empty() {
            self.line.push(TAB);
            self.line.extend_from_slice(self.format_keys);
            for (sample_index, call) in calls.iter().enumerate() {
                self.line.push(TAB);
                match self.fields {
                    CallFields::GenotypeOnly => write_genotype(&mut self.line, call.gt),
                    CallFields::Standard => write_call(&mut self.line, call, sample_index, sidecar, false)?,
                    CallFields::Liftover => write_call(&mut self.line, call, sample_index, sidecar, true)?,
                }
            }
        }
        self.line.push(b'\n');
        Ok(&self.line)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::decode::{SidecarRow, absent_sidecar_row, sidecar_row_from};
    use crate::encoder_fixtures::*;
    use crate::{Call, SiteMeta};
    use anyhow::Result;

    /// Render `(site, calls)` both ways and return the two byte streams.
    ///
    /// An AN == 0 site (every sample no-called) must render `AF=.`, never `AF=0` and never the
    /// literal `NaN` that `write!("{value}")` would produce for the in-band marker. Number=A shape
    /// is preserved, so a 2-ALT site emits two missing slots.
    ///
    /// Deliberately NOT routed through `encode_both_ways`: the reference arm's `build_record` puts
    /// the raw f64 into a noodles Info map, which renders NaN as text rather than as missing. That
    /// path is test-only scaffolding, so the divergence is not a product concern -- but it does
    /// mean this case has to be asserted against the direct encoder alone.
    #[test]
    fn an_zero_renders_af_as_missing_not_zero() {
        let site = SiteMeta {
            start: 1000, end: 1001, ref_allele: b"T".to_vec(),
            alt_alleles: vec![b"A".to_vec(), b"G".to_vec()],
            ac: vec![0, 0], af: vec![f64::NAN, f64::NAN], an: 0, monoallelic: false, qual: Some(182),
        };
        let mut out = Vec::new();
        write_site(&mut out, b"chr21", &site).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert!(text.ends_with("AN=0;AC=0,0;AF=.,."), "got {text}");
        assert!(!text.contains("NaN"), "NaN must never reach the text: {text}");
    }

    /// The reference arm MUST build its own `vcf::io::Writer` over a `Vec` and call
    /// `write_variant_record` with a `build_record` result. It must NOT call `write_vcf_indexed`:
    /// Task 5 rewires that function to the direct encoder, so routing arm A through it would make
    /// both arms the SAME code and every case in the matrix would pass vacuously, forever.
    ///
    /// Unlike the BCF harness this compares RECORD bytes only, with no header written on either
    /// arm. noodles' `write_record` takes `&Header` per call and holds no writer state for text
    /// VCF (unlike BCF, where `write_variant_header` populates the string maps), so the header
    /// would be identical padding on both sides and would only blur the first-difference offset.
    fn encode_both_ways(
        site: &SiteMeta,
        calls: &[Call],
        sidecar: &SidecarRow,
        emit_liftover: bool,
    ) -> Result<(Vec<u8>, Vec<u8>)> {
        use noodles::vcf;
        use noodles::vcf::variant::io::Write as _;

        let names: Vec<String> = (0..calls.len()).map(|i| format!("s{i}")).collect();
        let header = crate::writer::build_header("chr21", 1_000_000, &names, emit_liftover, false);

        let mut reference = Vec::new();
        let record = crate::writer::build_record(
            "chr21", site, calls.to_vec(), sidecar, true, emit_liftover,
        )?;
        {
            let mut writer = vcf::io::Writer::new(&mut reference);
            writer.write_variant_record(&header, &record)?;
        }

        let mut state = VcfEncodeState::new(&header, "chr21", emit_liftover)?;
        let direct = state.encode(site, calls, sidecar)?.to_vec();

        Ok((reference, direct))
    }

    fn assert_encoders_agree(
        site: &SiteMeta,
        fixture: &crate::encoder_fixtures::CallFixture,
        emit_liftover: bool,
        label: &str,
    ) {
        let (reference, direct) =
            encode_both_ways(site, &fixture.calls, &fixture.sidecar(), emit_liftover).unwrap();
        if reference != direct {
            let at = reference
                .iter()
                .zip(&direct)
                .position(|(a, b)| a != b)
                .unwrap_or_else(|| reference.len().min(direct.len()));
            panic!(
                "direct VCF encoder diverged from RecordBuf on {label} (liftover={emit_liftover})\n\
                 first difference at byte {at}\n\
                 reference len {} vs direct len {}\n\
                 reference[{at}..]: {}\n\
                 direct   [{at}..]: {}",
                reference.len(),
                direct.len(),
                String::from_utf8_lossy(&reference[at..reference.len().min(at + 60)]),
                String::from_utf8_lossy(&direct[at..direct.len().min(at + 60)]),
            );
        }
    }

    #[test]
    fn direct_vcf_encoder_matches_recordbuf_across_the_fixture_matrix() {
        for emit_liftover in [false, true] {
            assert_encoders_agree(&biallelic_site(), &typical_calls(), emit_liftover, "biallelic");
            assert_encoders_agree(&multiallelic_site(3), &calls_for_alts(3), emit_liftover, "3 alts");
            assert_encoders_agree(&multiallelic_site(4), &calls_for_alts(4), emit_liftover, "PL width 15");
            assert_encoders_agree(&multiallelic_site(10), &calls_for_alts(10), emit_liftover, "10 alts");
            assert_encoders_agree(&multiallelic_site(16), &calls_for_alts(16), emit_liftover, "16 alts");
            assert_encoders_agree(&biallelic_site(), &all_no_call_calls(), emit_liftover, "all no-call");
            assert_encoders_agree(&biallelic_site(), &all_ad_missing_calls(), emit_liftover, "all-AD-missing");
            assert_encoders_agree(&biallelic_site(), &all_pl_missing_calls(), emit_liftover, "all-PL-missing");
            // MIXED is the more dangerous shape: with any present row,
            // widen_all_missing_int_array_column does NOT fire on the reference arm, so the
            // absent rows take noodles' whole-row-None path instead of the widened one.
            assert_encoders_agree(&biallelic_site(), &mixed_ad_missing_calls(), emit_liftover, "mixed-AD-missing");
            assert_encoders_agree(&biallelic_site(), &mixed_pl_missing_calls(), emit_liftover, "mixed-PL-missing");
            assert_encoders_agree(&biallelic_site(), &half_call_calls(), emit_liftover, "half-calls");
            assert_encoders_agree(&biallelic_site(), &int16_width_calls(), emit_liftover, "DP > i8::MAX");
            assert_encoders_agree(&biallelic_site(), &int32_width_calls(), emit_liftover, "PL > i16::MAX");
            assert_encoders_agree(&biallelic_site(), &negative_one_calls(), emit_liftover, "-1 values");
            assert_encoders_agree(&monoallelic_site(), &no_observation_calls(), emit_liftover, "monoallelic");
            assert_encoders_agree(&legacy_site_without_qual(), &typical_calls(), emit_liftover, "QUAL None");
            assert_encoders_agree(&biallelic_site(), &mixed_rnc_calls(), emit_liftover, "RNC codes");
            assert_encoders_agree(&biallelic_site(), &sb_absent_calls(), emit_liftover, "SB absent");
        }
        // Zero calls renders identically regardless of emit_liftover (no sample column at all to
        // gate), so one flag value is enough; this is what `no_samples_emits_no_format_column`
        // asserts as a literal, now cross-checked against the oracle too.
        assert_encoders_agree(&biallelic_site(), &empty_fixture(), false, "no samples");
    }

    #[test]
    fn absent_sb_renders_full_width_and_absent_ad_renders_one_dot() {
        // These two absent-field shapes render DIFFERENTLY, and swapping them is the kind of bug
        // the identity matrix would catch only through a confusing byte offset. SB is a BASIC
        // field (Number=4), so GLnexus skips the all-missing collapse (genotyper_utils.h:374) and
        // it renders `.,.,.,.`; AD collapses to a single `.`.
        let header = crate::writer::build_header("chr21", 1_000_000, &["s0".into()], true, false);
        let mut state = VcfEncodeState::new(&header, "chr21", true).unwrap();
        let calls = vec![Call {
            gt: (Some(0), Some(1)), dp: Some(9), gq: Some(20), rnc: ('.', '.'),
        }];
        let sidecar = sidecar_row_from(&[(None, None, None)]);
        let line = state.encode(&biallelic_site(), &calls, &sidecar).unwrap();
        let text = std::str::from_utf8(line).unwrap();
        let sample_column = text.trim_end().rsplit('\t').next().unwrap();
        assert_eq!(sample_column, "0/1:9:.:.,.,.,.:20:.:.,.");
    }

    #[test]
    fn write_rnc_char_percent_encodes_reserved_bytes() {
        // write_rnc_char's escape branch (ASCII control chars plus `: % , \r \n \t`) is otherwise
        // unreachable from any other test: no NoCallReason code GLnexus emits needs escaping.
        // noodles' rule is uppercase `%{:02X}` (samples/sample/value/character.rs), so `:` -> `%3A`
        // and `%` -> `%25`.
        let header = crate::writer::build_header("chr21", 1_000_000, &["s0".into()], false, false);
        let mut state = VcfEncodeState::new(&header, "chr21", false).unwrap();
        let calls = vec![Call { rnc: (':', '%'), ..full_call((Some(0), Some(1))) }];
        let line = state.encode(&biallelic_site(), &calls, &absent_sidecar_row()).unwrap();
        let text = std::str::from_utf8(line).unwrap();
        let sample_column = text.trim_end().rsplit('\t').next().unwrap();
        assert_eq!(sample_column, "0/1:12:40:%3A,%25");
    }

    #[test]
    fn encode_rejects_a_call_count_that_disagrees_with_the_header() {
        let header = crate::writer::build_header("chr21", 1_000_000, &["s0".into(), "s1".into()], false, false);
        let mut state = VcfEncodeState::new(&header, "chr21", false).unwrap();
        let error = state
            .encode(&biallelic_site(), &typical_calls().calls, &absent_sidecar_row())
            .unwrap_err();
        assert!(
            error.to_string().contains("3 calls") && error.to_string().contains("2 samples"),
            "unexpected error: {error}"
        );
    }

    #[test]
    fn encode_rejects_a_sidecar_that_is_short_of_the_calls() {
        // Companion to the header/call-count check above: `write_call` indexes the sidecar by each
        // call's position, so a short row renders MISSING for the samples past its end rather than
        // failing. Sharded Pass 2 gives each worker its own `SidecarRow`, so this also catches one
        // worker's calls being paired with another's.
        let header = crate::writer::build_header(
            "chr21", 1_000_000, &["s0".into(), "s1".into()], true, false,
        );
        let mut state = VcfEncodeState::new(&header, "chr21", true).unwrap();
        let calls = vec![full_call((Some(0), Some(1))), full_call((Some(1), Some(1)))];
        let short = sidecar_row_from(&[(Some(vec![Some(7), Some(5)]), None, None)]);
        let error = state.encode(&biallelic_site(), &calls, &short).unwrap_err();
        assert!(
            error.to_string().contains("AD") && error.to_string().contains("2 calls"),
            "the message must name the field and both counts: {error}"
        );

        // A wholly absent row is not a misalignment -- it is what liftover-off exports carry.
        state
            .encode(&biallelic_site(), &calls, &absent_sidecar_row())
            .expect("an absent sidecar is not a misalignment");
    }

    #[test]
    fn no_samples_emits_no_format_column() {
        // noodles skips the FORMAT column and its leading tab entirely when a record has no
        // samples (`io/writer/record.rs`, `if !samples.is_empty()`), so an empty cohort must not
        // leave a dangling tab.
        let header = crate::writer::build_header("chr21", 1_000_000, &[], false, false);
        let mut state = VcfEncodeState::new(&header, "chr21", false).unwrap();
        let line = state.encode(&biallelic_site(), &[], &absent_sidecar_row()).unwrap();
        assert_eq!(
            std::str::from_utf8(line).unwrap(),
            "chr21\t1001\t.\tA\tT\t30\t.\tAN=8;AC=3;AF=0.375\n",
        );
    }

    #[test]
    fn genotype_only_encoder_writes_gt_and_nothing_else() {
        // DP and GQ are set on every call and the no-call carries RNC codes, so a sample column
        // that leaked any of them would be longer than its genotype.
        let names: Vec<String> = vec!["s0".into(), "s1".into(), "s2".into()];
        let header = crate::writer::build_genotype_only_header("chr21", 1_000_000, &names, false);
        let mut state = VcfEncodeState::genotype_only(&header, "chr21").unwrap();
        let calls = vec![
            full_call((Some(0), Some(1))),
            Call { rnc: ('M', 'M'), ..full_call((None, None)) },
            full_call((None, Some(1))),
        ];
        let line = state.encode(&biallelic_site(), &calls, &absent_sidecar_row()).unwrap();
        assert_eq!(
            std::str::from_utf8(line).unwrap(),
            "chr21\t1001\t.\tA\tT\t30\t.\tAN=8;AC=3;AF=0.375\tGT\t0/1\t./.\t./1\n",
        );
    }

    /// The standard `GT:DP:GQ:RNC` line with FORMAT replaced by `GT` and each sample column cut
    /// at its first `:`. That standard line is itself gated byte-for-byte against noodles above.
    fn cut_back_to_genotype(standard_line: &[u8]) -> Vec<u8> {
        let text = std::str::from_utf8(standard_line).unwrap();
        let body = text.strip_suffix('\n').unwrap();
        let columns: Vec<&str> = body
            .split('\t')
            .enumerate()
            .map(|(index, column)| match index {
                0..=7 => column,
                8 => "GT",
                _ => column.split(':').next().unwrap(),
            })
            .collect();
        format!("{}\n", columns.join("\t")).into_bytes()
    }

    #[test]
    fn genotype_only_line_is_the_standard_line_cut_back_to_gt() {
        let cases = [
            (biallelic_site(), typical_calls(), "biallelic"),
            (multiallelic_site(16), calls_for_alts(16), "16 alts"),
            (biallelic_site(), all_no_call_calls(), "all no-call"),
            (biallelic_site(), half_call_calls(), "half-calls"),
            (monoallelic_site(), no_observation_calls(), "monoallelic"),
            (biallelic_site(), mixed_rnc_calls(), "RNC codes"),
            (legacy_site_without_qual(), typical_calls(), "QUAL None"),
            (biallelic_site(), empty_fixture(), "no samples"),
        ];
        for (site, fixture, label) in cases {
            let names: Vec<String> = (0..fixture.calls.len()).map(|i| format!("s{i}")).collect();
            let sidecar = fixture.sidecar();

            let standard_header = crate::writer::build_header("chr21", 1_000_000, &names, false, false);
            let mut standard = VcfEncodeState::new(&standard_header, "chr21", false).unwrap();
            let expected = cut_back_to_genotype(standard.encode(&site, &fixture.calls, &sidecar).unwrap());

            let header = crate::writer::build_genotype_only_header("chr21", 1_000_000, &names, false);
            let mut genotype_only = VcfEncodeState::genotype_only(&header, "chr21").unwrap();
            let actual = genotype_only.encode(&site, &fixture.calls, &sidecar).unwrap();
            assert_eq!(
                String::from_utf8_lossy(actual),
                String::from_utf8_lossy(&expected),
                "{label}",
            );
        }
    }

    #[test]
    fn iupac_ref_is_copied_verbatim_unlike_the_recordbuf_path() {
        // APPROVED DIVERGENCE, deliberately outside the identity matrix. noodles'
        // `write_reference_bases` runs a `resolve_base` table that rewrites IUPAC ambiguity codes
        // to the first-alphabetical concrete base, so the RecordBuf path turns REF `R` into `A`.
        // The BCF encoder copies REF bytes as-is (bcf_encoder.rs:429), so before this change the
        // two formats disagreed for such a site. The direct VCF encoder matches BCF instead.
        use noodles::vcf;
        use noodles::vcf::variant::io::Write as _;

        let site = SiteMeta { ref_allele: b"R".to_vec(), ..biallelic_site() };
        let fixture = typical_calls();
        let calls = &fixture.calls;
        let sidecar = fixture.sidecar();
        let names: Vec<String> = (0..calls.len()).map(|i| format!("s{i}")).collect();
        let header = crate::writer::build_header("chr21", 1_000_000, &names, false, false);

        let mut reference = Vec::new();
        let record =
            crate::writer::build_record("chr21", &site, calls.clone(), &sidecar, true, false)
                .unwrap();
        {
            let mut writer = vcf::io::Writer::new(&mut reference);
            writer.write_variant_record(&header, &record).unwrap();
        }
        let reference_ref = String::from_utf8_lossy(&reference).split('\t').nth(3).unwrap().to_string();
        assert_eq!(reference_ref, "A", "the RecordBuf oracle normalises R to A");

        let mut state = VcfEncodeState::new(&header, "chr21", false).unwrap();
        let direct = state.encode(&site, calls, &sidecar).unwrap().to_vec();
        let direct_ref = String::from_utf8_lossy(&direct).split('\t').nth(3).unwrap().to_string();
        assert_eq!(direct_ref, "R", "the direct encoder copies REF verbatim");

        // And the BCF encoder agrees with the direct VCF encoder: the raw REF bytes appear in its
        // shared section as a typed string (0x17 == String type, length 1).
        let mut bcf_state = crate::bcf_encoder::BcfEncodeState::new(&header, "chr21", false).unwrap();
        let bcf_bytes = bcf_state
            .encode(crate::bcf_encoder::RecordData { site: &site, calls, sidecar: &sidecar })
            .unwrap();
        assert!(
            bcf_bytes.windows(2).any(|w| w == [0x17, b'R']),
            "the BCF encoder must carry the verbatim R too",
        );
    }
}
