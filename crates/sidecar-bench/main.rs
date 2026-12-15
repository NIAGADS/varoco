mod datafusion_read;
mod generate;
mod layouts;
mod measure;
mod profile;

use anyhow::{anyhow, Result};
use clap::Parser;
use layouts::{DensePadded, Hybrid, SidecarLayout, SparseList};
use std::path::PathBuf;
use std::time::Instant;

#[derive(Parser)]
struct Args {
    #[arg(long)] phase: String,
    #[arg(long)] layout: String,
    #[arg(long)] parquet: PathBuf,
    #[arg(long)] samples: usize,
    #[arg(long)] sites: usize,
    #[arg(long)] sites_per_row_group: usize,
    #[arg(long, default_value_t = 20260710)] seed: u64,
    #[arg(long, default_value = "crates/sidecar-bench/profile.json")] profile: PathBuf,
    // read-phase only:
    #[arg(long, default_value = "hand")] read: String,
    #[arg(long, default_value_t = 512)] mem_limit_mb: usize,
    #[arg(long, default_value_t = 0)] canonical_checksum: u64,
    #[arg(long, default_value_t = 0)] write_wall_ms: u128,
    #[arg(long, default_value_t = 0)] write_peak_rss_kb: u64,
    #[arg(long, default_value_t = 0)] cells: usize,
}

fn pick_layout(name: &str) -> Result<Box<dyn SidecarLayout>> {
    match name {
        "dense_padded" => Ok(Box::new(DensePadded)),
        "sparse_list" => Ok(Box::new(SparseList)),
        "hybrid" => Ok(Box::new(Hybrid)),
        other => Err(anyhow!("unknown layout {other}")),
    }
}

fn main() -> Result<()> {
    let args = Args::parse();
    let profile = profile::FieldProfile::load(&args.profile)?;
    let layout = pick_layout(&args.layout)?;
    let params = generate::GenParams {
        n_sites: args.sites, n_samples: args.samples,
        sites_per_row_group: args.sites_per_row_group.max(1), seed: args.seed,
    };

    match args.phase.as_str() {
        "write" => {
            let started = Instant::now();
            let (canonical, cells) = layouts::write_parquet(&*layout, &profile, &params, &args.parquet)?;
            let out = measure::WritePhaseOut {
                canonical_checksum: canonical,
                write_wall_ms: started.elapsed().as_millis(),
                write_peak_rss_kb: measure::peak_rss_kb()?,
                cells,
            };
            println!("{}", out.to_json_line()?);
        }
        "read" => {
            let started = Instant::now();
            let checksum = match args.read.as_str() {
                "hand" => layouts::read_parquet_hand(&*layout, &args.parquet)?,
                "datafusion" => {
                    let (sum, _dur) = datafusion_read::read_checksum_datafusion(
                        &args.parquet, args.mem_limit_mb * 1024 * 1024)?;
                    sum
                }
                other => return Err(anyhow!("unknown read mechanism {other}")),
            };
            let read_wall = started.elapsed();
            let card = measure::Scorecard {
                layout: args.layout,
                read: args.read,
                samples: args.samples,
                sites: args.sites,
                cells: args.cells,
                write_wall_ms: args.write_wall_ms,
                write_peak_rss_kb: args.write_peak_rss_kb,
                read_wall_ms: read_wall.as_millis(),
                read_peak_rss_kb: measure::peak_rss_kb()?,
                throughput_cells_per_s: args.cells as f64 / read_wall.as_secs_f64().max(1e-9),
                checksum_ok: checksum == args.canonical_checksum,
            };
            println!("{}", card.to_json_line()?);
        }
        other => return Err(anyhow!("unknown phase {other}")),
    }
    Ok(())
}
