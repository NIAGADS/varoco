use crate::profile::FieldProfile;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

pub struct RowGroup {
    pub starts: Vec<u64>,
    pub ends: Vec<u64>,
    pub n_alleles: Vec<u8>,
    pub ad: Vec<Vec<u32>>,
    pub pl: Vec<Option<Vec<i32>>>,
    pub sb: Vec<Option<[i32; 4]>>,
}

pub struct GenParams {
    pub n_sites: usize,
    pub n_samples: usize,
    pub sites_per_row_group: usize,
    pub seed: u64,
}

pub fn n_genotypes(kind: u8) -> usize {
    let allele_count = kind as usize;
    allele_count * (allele_count + 1) / 2
}

pub fn num_row_groups(params: &GenParams) -> usize {
    if params.sites_per_row_group == 0 { return 0; }
    params.n_sites.div_ceil(params.sites_per_row_group)
}

pub fn fold_canonical(sum: &mut u64, group: &RowGroup) {
    for ad in &group.ad {
        for &v in ad { *sum = sum.wrapping_add(v as u64); }
    }
    for pl in group.pl.iter().flatten() {
        for &v in pl { *sum = sum.wrapping_add(v as u64); }
    }
    for sb in group.sb.iter().flatten() {
        for &v in sb { *sum = sum.wrapping_add(v as u64); }
    }
}

fn draw_n_alleles(profile: &FieldProfile, rng: &mut StdRng) -> u8 {
    let roll: f64 = rng.random();
    let mut cumulative = 0.0;
    for (kind, probability) in &profile.n_alleles_dist {
        cumulative += *probability;
        if roll <= cumulative { return *kind; }
    }
    profile.n_alleles_dist.last().map(|(k, _)| *k).unwrap_or(2)
}

/// Deterministic per-group generation; None when group_index is past the end.
pub fn generate_row_group(profile: &FieldProfile, params: &GenParams, group_index: usize) -> Option<RowGroup> {
    let first_site = group_index.checked_mul(params.sites_per_row_group)?;
    if first_site >= params.n_sites { return None; }
    let group_sites = params.sites_per_row_group.min(params.n_sites - first_site);

    // Independent per-group seed → deterministic without threading a stream RNG.
    let group_seed = params.seed ^ (group_index as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    let mut rng = StdRng::seed_from_u64(group_seed);

    let mut group = RowGroup {
        starts: Vec::with_capacity(group_sites),
        ends: Vec::with_capacity(group_sites),
        n_alleles: Vec::with_capacity(group_sites),
        ad: Vec::with_capacity(group_sites * params.n_samples),
        pl: Vec::with_capacity(group_sites * params.n_samples),
        sb: Vec::with_capacity(group_sites * params.n_samples),
    };

    for local in 0..group_sites {
        let site_global = (first_site + local) as u64;
        let kind = draw_n_alleles(profile, &mut rng);
        group.starts.push(site_global * 10);
        group.ends.push(site_global * 10 + 1);
        group.n_alleles.push(kind);
        for _ in 0..params.n_samples {
            let ref_depth = rng.random_range(0..=(profile.mean_ref_depth * 2 + 1));
            let is_variant = rng.random::<f64>() < profile.variant_genotype_rate;
            let mut ad = vec![ref_depth];
            for _ in 1..kind {
                // hom-ref cells carry zero alt depth ([ref_depth, 0, ...]); variant cells carry real alt depth.
                ad.push(if is_variant { rng.random_range(0..=profile.mean_ref_depth + 1) } else { 0 });
            }
            group.ad.push(ad);
            if is_variant {
                let genotype_count = n_genotypes(kind);
                let pl: Vec<i32> = (0..genotype_count).map(|_| rng.random_range(0..=profile.pl_max)).collect();
                let depth = profile.mean_ref_depth as i32;
                let sb = [
                    rng.random_range(0..=depth), rng.random_range(0..=depth),
                    rng.random_range(0..=depth), rng.random_range(0..=depth),
                ];
                group.pl.push(Some(pl));
                group.sb.push(Some(sb));
            } else {
                group.pl.push(None);
                group.sb.push(None);
            }
        }
    }
    Some(group)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_profile() -> FieldProfile {
        FieldProfile {
            n_alleles_dist: vec![(2, 0.9), (3, 0.08), (4, 0.02)],
            variant_genotype_rate: 0.1,
            max_alleles_cap: 4,
            mean_ref_depth: 7,
            pl_max: 255,
        }
    }

    #[test]
    fn shapes_and_sparsity_are_representative() {
        let profile = test_profile();
        let params = GenParams { n_sites: 500, n_samples: 200, sites_per_row_group: 100, seed: 1 };
        assert_eq!(num_row_groups(&params), 5);
        let mut populated = 0usize;
        let mut total = 0usize;
        for gi in 0..num_row_groups(&params) {
            let group = generate_row_group(&profile, &params, gi).unwrap();
            for (site_idx, &kind) in group.n_alleles.iter().enumerate() {
                for sample in 0..params.n_samples {
                    let cell = site_idx * params.n_samples + sample;
                    assert_eq!(group.ad[cell].len(), kind as usize, "AD dense, length R");
                    total += 1;
                    if let Some(pl) = &group.pl[cell] {
                        assert_eq!(pl.len(), n_genotypes(kind), "PL length is G");
                        assert!(group.sb[cell].is_some(), "SB populated iff PL populated");
                        populated += 1;
                    } else {
                        assert!(group.sb[cell].is_none());
                        for &alt_depth in &group.ad[cell][1..] {
                            assert_eq!(alt_depth, 0, "hom-ref cell must carry zero alt-AD");
                        }
                    }
                }
            }
        }
        assert!(generate_row_group(&profile, &params, 5).is_none(), "past the end");
        assert!(populated > 0, "some variant cells must exist");
        let rate = populated as f64 / total as f64;
        assert!((rate - 0.1).abs() < 0.03, "variant rate ~0.1, got {rate}");
    }

    #[test]
    fn generation_is_deterministic_per_group() {
        let profile = test_profile();
        let params = GenParams { n_sites: 60, n_samples: 30, sites_per_row_group: 25, seed: 42 };
        let a = generate_row_group(&profile, &params, 1).unwrap();
        let b = generate_row_group(&profile, &params, 1).unwrap();
        assert_eq!(a.ad, b.ad);
        assert_eq!(a.pl, b.pl);
        assert_eq!(a.starts, b.starts);
    }
}
