//! Indexed VCF reader using noodles.

use anyhow::{bail, Context, Result};
use glnexus_core::region::Region;
use noodles::core::Region as NoodlesRegion;
use noodles::vcf::{self as vcf, Header};
use rayon::prelude::*;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use tracing::{debug, info, warn};

/// Result of reading records from a region
pub struct RegionRecords {
    pub sample_path: PathBuf,
    pub sample_name: String,
    pub header: Arc<Header>,
    pub records: Vec<vcf::Record>,
}

enum Backend {
    Local,
    Remote {
        bucket: String,
        key: String,
        content_length: u64,
        index: Box<crate::remote::RemoteIndex>,
    },
}

/// Indexed VCF reader over a local file or an `s3://` object.
pub struct IndexedVcfReader {
    /// Local path or original `s3://...` URL (for display and `RegionRecords`).
    source: PathBuf,
    header: Arc<Header>,
    sample_name: String,
    backend: Backend,
}

impl IndexedVcfReader {
    /// Open a VCF file with index verification.
    /// Errors immediately if the index is not found.
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path = path.as_ref();
        let as_str = path.to_string_lossy();
        if let Some((bucket, key)) = crate::remote::parse_s3_url(&as_str) {
            return Self::open_remote(path.to_path_buf(), bucket, key);
        }

        // ---- existing local logic, unchanged except for the returned struct ----
        if !path.exists() {
            bail!("VCF file not found: {}", path.display());
        }
        let tbi_path = PathBuf::from(format!("{}.tbi", path.display()));
        let csi_path = PathBuf::from(format!("{}.csi", path.display()));
        if !tbi_path.exists() && !csi_path.exists() {
            bail!(
                "VCF index not found for: {}\nExpected: {} or {}",
                path.display(),
                tbi_path.display(),
                csi_path.display()
            );
        }
        let mut reader = vcf::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .with_context(|| format!("Failed to open indexed VCF: {}", path.display()))?;
        let header = reader
            .read_header()
            .with_context(|| format!("Failed to read VCF header: {}", path.display()))?;
        let sample_name = header
            .sample_names()
            .iter()
            .next()
            .map(|s| s.to_string())
            .unwrap_or_else(|| {
                path.file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("unknown")
                    .to_string()
            });
        debug!("Opened VCF: {} (sample: {})", path.display(), sample_name);
        Ok(Self {
            source: path.to_path_buf(),
            header: Arc::new(header),
            sample_name,
            backend: Backend::Local,
        })
    }

    fn open_remote(source: PathBuf, bucket: String, key: String) -> Result<Self> {
        let fetcher = crate::remote::S3RangeFetcher::open(bucket.clone(), key.clone())?;
        let content_length = fetcher.length();
        let index = crate::remote::fetch_remote_index(&bucket, &key)?;
        let header = crate::remote::read_remote_header(
            crate::remote::S3RangeFetcher::for_query(bucket.clone(), key.clone(), content_length),
            &index,
        )?;
        let sample_name = header
            .sample_names()
            .iter()
            .next()
            .map(|s| s.to_string())
            .unwrap_or_else(|| {
                std::path::Path::new(&key)
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("unknown")
                    .to_string()
            });
        debug!("Opened remote VCF: {source:?} (sample: {sample_name})");
        Ok(Self {
            source,
            header: Arc::new(header),
            sample_name,
            backend: Backend::Remote { bucket, key, content_length, index: Box::new(index) },
        })
    }

    /// Get the sample name
    pub fn sample_name(&self) -> &str {
        &self.sample_name
    }

    /// Get the header
    pub fn header(&self) -> &Arc<Header> {
        &self.header
    }

    /// Get the file path or `s3://` URL
    pub fn path(&self) -> &Path {
        &self.source
    }

    /// Query records in a region
    pub fn query_region(&self, region: &Region) -> Result<Vec<vcf::Record>> {
        match &self.backend {
            Backend::Local => {
                let mut reader = vcf::io::indexed_reader::Builder::default()
                    .build_from_path(&self.source)
                    .with_context(|| format!("Failed to re-open VCF: {}", self.source.display()))?;
                let _ = reader.read_header()?;
                let region_str = region.to_region_string();
                let noodles_region: NoodlesRegion = region_str
                    .parse()
                    .with_context(|| format!("Invalid region string: {}", region_str))?;
                let mut query = reader
                    .query(&self.header, &noodles_region)
                    .with_context(|| {
                        format!("Failed to query region {} in {}", region_str, self.source.display())
                    })?;
                let mut records = Vec::new();
                let mut record = vcf::Record::default();
                loop {
                    match query.read_record(&mut record) {
                        Ok(0) => break,
                        Ok(_) => records.push(std::mem::take(&mut record)),
                        Err(e) => {
                            return Err(anyhow::anyhow!(
                                "Failed to parse record in region {} from {}: {}",
                                region_str,
                                self.source.display(),
                                e
                            ));
                        }
                    }
                }
                Ok(records)
            }
            Backend::Remote { bucket, key, content_length, index } => {
                let fetcher = crate::remote::S3RangeFetcher::for_query(
                    bucket.clone(),
                    key.clone(),
                    *content_length,
                );
                let label = self.source.display().to_string();
                crate::remote::query_remote_region(fetcher, index.as_ref(), &self.header, region, &label)
            }
        }
    }

    /// Consume self and return all region records
    pub fn into_region_records(self, region: &Region) -> Result<RegionRecords> {
        let records = self.query_region(region)?;
        Ok(RegionRecords {
            sample_path: self.source,
            sample_name: self.sample_name,
            header: self.header,
            records,
        })
    }

    /// Open a local file and read a region in a SINGLE reader lifetime.
    ///
    /// `open()` followed by `query_region()` each independently `build_from_path` +
    /// `read_header`, so the streaming path paid two index loads and two (large gVCF)
    /// header parses per sample. This builds the indexed reader once, reads the header
    /// once, and queries. The remote backend already reads its header once in
    /// `open_remote` and queries via the stored index, so it just delegates.
    pub fn open_and_read_region<P: AsRef<Path>>(path: P, region: &Region) -> Result<RegionRecords> {
        let path = path.as_ref();
        let as_str = path.to_string_lossy();
        if crate::remote::parse_s3_url(&as_str).is_some() {
            return Self::open(path)?.into_region_records(region);
        }

        if !path.exists() {
            bail!("VCF file not found: {}", path.display());
        }
        let tbi_path = PathBuf::from(format!("{}.tbi", path.display()));
        let csi_path = PathBuf::from(format!("{}.csi", path.display()));
        if !tbi_path.exists() && !csi_path.exists() {
            bail!(
                "VCF index not found for: {}\nExpected: {} or {}",
                path.display(),
                tbi_path.display(),
                csi_path.display()
            );
        }

        let mut reader = vcf::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .with_context(|| format!("Failed to open indexed VCF: {}", path.display()))?;
        let header = reader
            .read_header()
            .with_context(|| format!("Failed to read VCF header: {}", path.display()))?;
        let sample_name = header
            .sample_names()
            .iter()
            .next()
            .map(|s| s.to_string())
            .unwrap_or_else(|| {
                path.file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("unknown")
                    .to_string()
            });

        let region_str = region.to_region_string();
        let noodles_region: NoodlesRegion = region_str
            .parse()
            .with_context(|| format!("Invalid region string: {}", region_str))?;
        let mut records = Vec::new();
        {
            let mut query = reader.query(&header, &noodles_region).with_context(|| {
                format!("Failed to query region {} in {}", region_str, path.display())
            })?;
            let mut record = vcf::Record::default();
            loop {
                match query.read_record(&mut record) {
                    Ok(0) => break,
                    Ok(_) => records.push(std::mem::take(&mut record)),
                    Err(e) => {
                        return Err(anyhow::anyhow!(
                            "Failed to parse record in region {} from {}: {}",
                            region_str,
                            path.display(),
                            e
                        ));
                    }
                }
            }
        }

        Ok(RegionRecords {
            sample_path: path.to_path_buf(),
            sample_name,
            header: Arc::new(header),
            records,
        })
    }
}

/// One input the pre-flight rejected.
enum InputBlocker {
    Remote(crate::remote::SampleBlocker),
    Local(String),
}

impl InputBlocker {
    fn is_archived(&self) -> bool {
        matches!(self, InputBlocker::Remote(blocker) if blocker.is_archived())
    }

    fn is_refused(&self) -> bool {
        matches!(self, InputBlocker::Remote(blocker) if blocker.is_refused())
    }
}

impl std::fmt::Display for InputBlocker {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            InputBlocker::Remote(blocker) => blocker.fmt(formatter),
            InputBlocker::Local(message) => formatter.write_str(message),
        }
    }
}

/// Pool of VCF readers for parallel processing
pub struct VcfReaderPool {
    /// Paths to all gVCF files
    paths: Vec<PathBuf>,
}

impl VcfReaderPool {
    /// Create a new pool from a list of paths
    pub fn new(paths: Vec<String>) -> Self {
        Self {
            paths: paths.into_iter().map(PathBuf::from).collect(),
        }
    }

    /// Total number of samples
    pub fn sample_count(&self) -> usize {
        self.paths.len()
    }

    /// Verify every input is present AND directly readable before processing.
    ///
    /// Presence alone is not enough for remote inputs: `HeadObject` SUCCEEDS on
    /// an object in Glacier/Deep Archive, so probing only for existence logged
    /// `All 1093 VCF indexes verified` on the 2026-09-10 production run and the
    /// job then aborted 8 seconds later, once per archived sample, with the S3
    /// code discarded. The pre-flight now asks the question the read path will
    /// ask, and fails here — in seconds, naming the samples and the remedy.
    pub fn verify_indexes(&self) -> Result<()> {
        info!("Verifying VCF inputs for {} files...", self.paths.len());

        let deferred = AtomicUsize::new(0);
        let blockers: Vec<InputBlocker> = self
            .paths
            .par_iter()
            .filter_map(|path| {
                let as_str = path.to_string_lossy();
                if let Some((bucket, key)) = crate::remote::parse_s3_url(&as_str) {
                    // An indeterminate probe (a transient failure surviving
                    // retries) is NOT fatal here: warn and defer to the read
                    // path, whose own retry + strict-abort handle a sample that
                    // truly cannot be read. Otherwise connection churn during
                    // pre-flight could sink an otherwise-fine run.
                    return match crate::remote::remote_sample_readiness(&bucket, &key) {
                        Ok(None) => None,
                        Ok(Some(blocker)) => Some(InputBlocker::Remote(blocker)),
                        Err(e) => {
                            warn!(
                                "Could not verify remote input {} (deferring to read): {:#}",
                                path.display(),
                                e
                            );
                            deferred.fetch_add(1, Ordering::Relaxed);
                            None
                        }
                    };
                }
                let tbi_path = PathBuf::from(format!("{}.tbi", path.display()));
                let csi_path = PathBuf::from(format!("{}.csi", path.display()));

                if !path.exists() {
                    Some(InputBlocker::Local(format!("VCF not found: {}", path.display())))
                } else if !tbi_path.exists() && !csi_path.exists() {
                    Some(InputBlocker::Local(format!("Index not found for: {}", path.display())))
                } else {
                    None
                }
            })
            .collect();

        if !blockers.is_empty() {
            let archived = blockers.iter().filter(|blocker| blocker.is_archived()).count();
            let refused = blockers.iter().filter(|blocker| blocker.is_refused()).count();
            let error_sample = blockers
                .iter()
                .take(10)
                .map(|blocker| blocker.to_string())
                .collect::<Vec<_>>()
                .join("\n");
            let remaining = blockers.len().saturating_sub(10);
            let elided = if remaining > 0 {
                format!("\n...and {remaining} more")
            } else {
                String::new()
            };
            // Restoring is the operator's move, not something the run can wait
            // out: Deep Archive takes hours. Say so once, with the command.
            let restore_hint = if archived > 0 {
                format!(
                    "\n\n{archived} of {} inputs are in an archived S3 storage class and cannot be \
                     read until restored (Deep Archive restores take hours). Thaw them first, e.g.:\n  \
                     aws s3api restore-object --bucket BUCKET --key KEY \
                     --restore-request Days=14,GlacierJobParameters={{Tier=Standard}}\n  \
                     A completed restore also EXPIRES — re-check before a long run.",
                    self.paths.len()
                )
            } else {
                String::new()
            };
            // A HEAD 403 carries no S3 error code, and without s3:ListBucket S3
            // answers 403 for a missing key as well, so name both causes.
            let refused_hint = if refused > 0 {
                format!(
                    "\n\n{refused} of {} inputs were refused by S3. The credentials this run uses \
                     (on AWS Batch, the job role) need s3:GetObject and s3:ListBucket on each input \
                     bucket; without s3:ListBucket, S3 also answers 403 for an object that does not exist.",
                    self.paths.len()
                )
            } else {
                String::new()
            };
            bail!(
                "Input verification failed ({} of {} inputs unusable):\n{}{}{}{}",
                blockers.len(),
                self.paths.len(),
                error_sample,
                elided,
                restore_hint,
                refused_hint
            );
        }

        let deferred = deferred.into_inner();
        if deferred > 0 {
            warn!(
                "{} of {} VCF inputs verified readable; {} could not be verified (see warnings above) \
                 and will be checked when first read",
                self.paths.len().saturating_sub(deferred),
                self.paths.len(),
                deferred
            );
        } else {
            info!("All {} VCF inputs verified readable", self.paths.len());
        }
        Ok(())
    }

    /// Get all paths
    pub fn paths(&self) -> &[PathBuf] {
        &self.paths
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_missing_index_error() {
        // This should error because there's no index
        let result = IndexedVcfReader::open("/nonexistent/file.vcf.gz");
        assert!(result.is_err());
    }

    #[test]
    fn open_dispatch_offline_routing() {
        // Non-existent local path errors via the local branch (unchanged behavior).
        let local_err = IndexedVcfReader::open("/nonexistent/file.vcf.gz")
            .err()
            .map(|e| format!("{e:#}"))
            .unwrap_or_default();
        assert!(local_err.contains("VCF file not found"), "local missing: {local_err}");

        // A malformed s3:// URL (no key) is NOT a valid remote URL, so it must fall
        // back to the local branch rather than attempt a remote open / network call.
        let malformed_err = IndexedVcfReader::open("s3://bucket-only")
            .err()
            .map(|e| format!("{e:#}"))
            .unwrap_or_default();
        assert!(malformed_err.contains("VCF file not found"), "malformed s3 falls local: {malformed_err}");
    }
}
