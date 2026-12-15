//! Decision-replay trace for the genotyper, emitted only for `--trace-positions`
//! target sites. Off-path (no trace allocated) is zero-overhead and byte-identical.

use serde::Serialize;

#[derive(Debug, Clone, Serialize)]
#[serde(tag = "stage")]
pub enum TraceStage {
    Inputs { n_records: usize, obs_alts: Vec<String>, ref_ad: Vec<i32>, alt_ad: Vec<i32>, dp: Vec<i32>, pl: Vec<Vec<i32>> },
    Revise { applied: bool, pre_gt: String, post_gt: String, reason: String },
    DepthGate { allele: u32, depth: i32, required: i32, passed: bool },
    LostAllele { allele: u32, kind: String },
    HalfCallSelect { top2: Vec<u32>, scores: Vec<Option<f32>> },
    Final { gt: String, rnc: String, provenance: u8 },
}

#[derive(Debug, Clone, Serialize)]
pub struct GenotypeTrace {
    pub pos: u64,
    pub sample_idx: u32,
    pub stages: Vec<TraceStage>,
}

impl GenotypeTrace {
    pub fn new(pos: u64, sample_idx: u32) -> Self {
        Self { pos, sample_idx, stages: Vec::new() }
    }
    pub fn push(&mut self, stage: TraceStage) {
        self.stages.push(stage);
    }
    pub fn to_json_line(&self) -> String {
        serde_json::to_string(self).unwrap_or_else(|_| String::from("{}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trace_serializes_to_one_json_line() {
        let mut t = GenotypeTrace::new(310556, 42);
        t.push(TraceStage::Revise { applied: true, pre_gt: "0/1".into(), post_gt: "0/0".into(), reason: "pl_tie".into() });
        t.push(TraceStage::Final { gt: "0/0".into(), rnc: "..".into(), provenance: 10 });
        let line = t.to_json_line();
        assert!(line.starts_with('{') && line.ends_with('}') && !line.contains('\n'));
        assert!(line.contains("\"pos\":310556") && line.contains("\"sample_idx\":42"));
        assert!(line.contains("\"stage\":\"Revise\"") && line.contains("\"stage\":\"Final\""));
    }
}
