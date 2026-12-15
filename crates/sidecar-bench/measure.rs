use anyhow::{anyhow, Result};
use serde::{Deserialize, Serialize};

pub fn parse_vmhwm(status_text: &str) -> Option<u64> {
    for line in status_text.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            let kb: u64 = rest.trim().trim_end_matches("kB").trim().parse().ok()?;
            return Some(kb);
        }
    }
    None
}

pub fn peak_rss_kb() -> Result<u64> {
    let status = std::fs::read_to_string("/proc/self/status")?;
    parse_vmhwm(&status).ok_or_else(|| anyhow!("VmHWM not found in /proc/self/status"))
}

#[derive(Serialize, Deserialize)]
pub struct WritePhaseOut {
    pub canonical_checksum: u64,
    pub write_wall_ms: u128,
    pub write_peak_rss_kb: u64,
    pub cells: usize,
}

#[derive(Serialize)]
pub struct Scorecard {
    pub layout: String,
    pub read: String,
    pub samples: usize,
    pub sites: usize,
    pub cells: usize,
    pub write_wall_ms: u128,
    pub write_peak_rss_kb: u64,
    pub read_wall_ms: u128,
    pub read_peak_rss_kb: u64,
    pub throughput_cells_per_s: f64,
    pub checksum_ok: bool,
}

impl WritePhaseOut {
    pub fn to_json_line(&self) -> Result<String> { Ok(serde_json::to_string(self)?) }
}
impl Scorecard {
    pub fn to_json_line(&self) -> Result<String> { Ok(serde_json::to_string(self)?) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_vmhwm() {
        let text = "Name:\tsidecar\nVmHWM:\t  123456 kB\nVmRSS:\t  100000 kB\n";
        assert_eq!(parse_vmhwm(text), Some(123456));
    }

    #[test]
    fn write_phase_round_trips_json() {
        let out = WritePhaseOut { canonical_checksum: 7, write_wall_ms: 10, write_peak_rss_kb: 42, cells: 500 };
        let line = out.to_json_line().unwrap();
        let back: WritePhaseOut = serde_json::from_str(&line).unwrap();
        assert_eq!(back.canonical_checksum, 7);
        assert!(!line.contains('\n'));
    }

    #[test]
    fn scorecard_is_one_json_line() {
        let card = Scorecard {
            layout: "hybrid".into(), read: "hand".into(), samples: 5000, sites: 100, cells: 500000,
            write_wall_ms: 5, write_peak_rss_kb: 10, read_wall_ms: 20, read_peak_rss_kb: 12,
            throughput_cells_per_s: 25000.0, checksum_ok: true,
        };
        let line = card.to_json_line().unwrap();
        assert!(!line.contains('\n'));
        assert!(line.contains("\"layout\":\"hybrid\""));
    }

    #[test]
    fn peak_rss_is_positive() { assert!(peak_rss_kb().unwrap() > 0); }
}
