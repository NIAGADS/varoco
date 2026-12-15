//! BED file parsing and genomic region handling.

use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::Arc;

/// A parsed region with chromosome name
#[derive(Debug, Clone)]
pub struct Region {
    /// Chromosome name (e.g., "chr19")
    pub chrom: String,
    /// Start position (0-based)
    pub start: u64,
    /// End position (exclusive)
    pub end: u64,
}

impl Region {
    pub fn new(chrom: String, start: u64, end: u64) -> Self {
        Self { chrom, start, end }
    }

    /// Format as region string for VCF query (e.g., "chr19:60384-158200")
    pub fn to_region_string(&self) -> String {
        format!("{}:{}-{}", self.chrom, self.start + 1, self.end)
    }

    /// Length of the region
    pub fn len(&self) -> u64 {
        self.end.saturating_sub(self.start)
    }

    pub fn is_empty(&self) -> bool {
        self.end <= self.start
    }
}

/// Collection of regions to process
#[derive(Debug, Clone)]
pub struct RegionSet {
    /// List of regions
    pub regions: Vec<Region>,
    /// Map of chromosome name to ID
    pub chrom_to_id: HashMap<String, u32>,
    /// Map of chromosome ID to name
    pub id_to_chrom: HashMap<u32, String>,
}

impl RegionSet {
    pub fn new() -> Self {
        Self {
            regions: Vec::new(),
            chrom_to_id: HashMap::new(),
            id_to_chrom: HashMap::new(),
        }
    }

    /// Parse regions from a BED file
    pub fn from_bed<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path = path.as_ref();
        let file = File::open(path)
            .with_context(|| format!("Failed to open BED file: {}", path.display()))?;
        let reader = BufReader::new(file);

        let mut set = Self::new();
        let mut next_chrom_id = 0u32;

        for (line_num, line_result) in reader.lines().enumerate() {
            let line = line_result
                .with_context(|| format!("Failed to read line {} in BED file", line_num + 1))?;

            // Skip empty lines and comments
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') || line.starts_with("track") || line.starts_with("browser") {
                continue;
            }

            let region = parse_bed_line(line, line_num + 1)?;

            // Assign chromosome ID if not seen before
            if !set.chrom_to_id.contains_key(&region.chrom) {
                set.chrom_to_id.insert(region.chrom.clone(), next_chrom_id);
                set.id_to_chrom.insert(next_chrom_id, region.chrom.clone());
                next_chrom_id += 1;
            }

            set.regions.push(region);
        }

        if set.regions.is_empty() {
            bail!("No valid regions found in BED file: {}", path.display());
        }

        Ok(set)
    }

    /// Get total base pairs covered
    pub fn total_bp(&self) -> u64 {
        self.regions.iter().map(|r| r.len()).sum()
    }

    /// Get chromosome ID for a name, or insert new
    pub fn get_or_insert_chrom_id(&mut self, chrom: &str) -> u32 {
        if let Some(&id) = self.chrom_to_id.get(chrom) {
            id
        } else {
            let id = self.chrom_to_id.len() as u32;
            self.chrom_to_id.insert(chrom.to_string(), id);
            self.id_to_chrom.insert(id, chrom.to_string());
            id
        }
    }
}

impl Default for RegionSet {
    fn default() -> Self {
        Self::new()
    }
}

/// Parse a single BED line into a Region
fn parse_bed_line(line: &str, line_num: usize) -> Result<Region> {
    let fields: Vec<&str> = line.split('\t').collect();

    if fields.len() < 3 {
        // Try space-separated as fallback
        let fields: Vec<&str> = line.split_whitespace().collect();
        if fields.len() < 3 {
            bail!(
                "BED line {} has fewer than 3 fields: '{}'",
                line_num,
                line
            );
        }
        return parse_bed_fields(&fields, line_num);
    }

    parse_bed_fields(&fields, line_num)
}

fn parse_bed_fields(fields: &[&str], line_num: usize) -> Result<Region> {
    let chrom = fields[0].to_string();

    let start: u64 = fields[1]
        .parse()
        .with_context(|| format!("Invalid start position on line {}: '{}'", line_num, fields[1]))?;

    let end: u64 = fields[2]
        .parse()
        .with_context(|| format!("Invalid end position on line {}: '{}'", line_num, fields[2]))?;

    if end < start {
        bail!(
            "BED line {} has end ({}) < start ({})",
            line_num,
            end,
            start
        );
    }

    Ok(Region::new(chrom, start, end))
}

/// Load gVCF paths from a list file
pub fn load_gvcf_list<P: AsRef<Path>>(path: P) -> Result<Vec<String>> {
    let path = path.as_ref();
    let file = File::open(path)
        .with_context(|| format!("Failed to open gVCF list: {}", path.display()))?;
    let reader = BufReader::new(file);

    let mut paths = Vec::new();
    for (line_num, line_result) in reader.lines().enumerate() {
        let line = line_result
            .with_context(|| format!("Failed to read line {} in gVCF list", line_num + 1))?;

        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }

        paths.push(line.to_string());
    }

    if paths.is_empty() {
        bail!("No gVCF paths found in list: {}", path.display());
    }

    Ok(paths)
}

/// Derive the per-sample id (file stem of each gVCF path) in the same order and with the
/// same line-filtering as [`load_gvcf_list`]. Discovery assigns sample indices from
/// `load_gvcf_list`, so the sample-id space must be produced from the same source: deriving
/// it independently (e.g. a raw `read_to_string().lines()` that does not skip `#`-comment
/// lines) injects a bogus column and shifts every later sample name off its data.
pub fn load_sample_ids<P: AsRef<Path>>(path: P) -> Result<Vec<Arc<str>>> {
    let paths = load_gvcf_list(path)?;
    Ok(paths
        .iter()
        .map(|p| {
            // Never drop an entry: a path with no valid UTF-8 file stem falls back to the
            // full string so the id count stays equal to load_gvcf_list's path count.
            let stem = Path::new(p).file_stem().and_then(|s| s.to_str()).unwrap_or(p);
            Arc::from(stem)
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_bed_line() {
        let region = parse_bed_line("chr19\t60384\t158200", 1).unwrap();
        assert_eq!(region.chrom, "chr19");
        assert_eq!(region.start, 60384);
        assert_eq!(region.end, 158200);
    }

    #[test]
    fn test_region_string() {
        let region = Region::new("chr19".to_string(), 60384, 158200);
        // Region string uses 1-based coordinates
        assert_eq!(region.to_region_string(), "chr19:60385-158200");
    }

    #[test]
    fn load_sample_ids_skips_comments_and_matches_gvcf_list() {
        use std::io::Write;
        let path = std::env::temp_dir().join(format!(
            "varoco_gvcf_list_{}.txt",
            std::process::id()
        ));
        {
            let mut f = File::create(&path).unwrap();
            writeln!(f, "/data/a.g.vcf.gz").unwrap();
            writeln!(f, "#/data/b.g.vcf.gz").unwrap();
            writeln!(f).unwrap();
            writeln!(f, "/data/c.g.vcf.gz").unwrap();
        }

        let paths = load_gvcf_list(&path).unwrap();
        let ids = load_sample_ids(&path).unwrap();

        // The sample-id space must be 1:1 with the path space discovery indexes by; a
        // commented-out entry must not inject a bogus column or shift later names.
        assert_eq!(
            ids.len(),
            paths.len(),
            "sample id count must equal gvcf path count"
        );
        assert_eq!(ids.len(), 2);
        assert!(ids.iter().all(|id| !id.starts_with('#')));

        std::fs::remove_file(&path).ok();
    }
}
