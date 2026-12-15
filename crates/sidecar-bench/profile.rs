use anyhow::{Context, Result};
use serde::Deserialize;
use std::path::Path;

#[derive(Debug, Clone, Deserialize)]
pub struct FieldProfile {
    pub n_alleles_dist: Vec<(u8, f64)>,
    pub variant_genotype_rate: f64,
    pub max_alleles_cap: u8,
    pub mean_ref_depth: u32,
    pub pl_max: i32,
}

impl FieldProfile {
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .with_context(|| format!("reading profile {}", path.display()))?;
        let profile: FieldProfile = serde_json::from_str(&text)
            .with_context(|| format!("parsing profile {}", path.display()))?;
        Ok(profile)
    }

    #[cfg_attr(not(test), allow(dead_code))] // asserts the committed profile sums to 1.0; test-only
    pub fn probability_mass(&self) -> f64 {
        self.n_alleles_dist.iter().map(|(_, p)| p).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loads_committed_profile() {
        // CARGO_MANIFEST_DIR is already .../crates/sidecar-bench — profile.json sits beside Cargo.toml.
        let path = Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/profile.json"));
        let profile = FieldProfile::load(path).unwrap();
        assert!((profile.probability_mass() - 1.0).abs() < 1e-3, "mass={}", profile.probability_mass());
        assert_eq!(profile.n_alleles_dist[0].0, 2, "biallelic should be the mode");
        assert!(profile.variant_genotype_rate > 0.0);
    }
}
