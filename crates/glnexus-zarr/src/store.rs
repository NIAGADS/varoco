//! Store backends. A `Store` is a flat key-to-bytes map; Zarr's hierarchy lives in the keys.

use anyhow::{Context, Result};
use std::path::{Path, PathBuf};

pub trait Store: Send + Sync {
    fn put(&self, key: &str, bytes: &[u8]) -> Result<()>;
    fn exists(&self, key: &str) -> Result<bool>;
    fn list(&self, prefix: &str) -> Result<Vec<String>>;
}

pub struct LocalStore {
    root: PathBuf,
}

impl LocalStore {
    pub fn new(root: PathBuf) -> Self {
        Self { root }
    }

    fn path_for(&self, key: &str) -> PathBuf {
        let mut path = self.root.clone();
        for segment in key.split('/') {
            path.push(segment);
        }
        path
    }
}

impl Store for LocalStore {
    fn put(&self, key: &str, bytes: &[u8]) -> Result<()> {
        let path = self.path_for(key);
        let parent = path
            .parent()
            .with_context(|| format!("key {key} has no parent directory"))?;
        std::fs::create_dir_all(parent)
            .with_context(|| format!("creating {}", parent.display()))?;
        // Write-then-rename so a killed run never leaves a half-written chunk that a reader
        // would decompress into garbage.
        let mut temp = tempfile::NamedTempFile::new_in(parent)
            .with_context(|| format!("creating a temporary file in {}", parent.display()))?;
        std::io::Write::write_all(&mut temp, bytes)
            .with_context(|| format!("writing {}", path.display()))?;
        temp.persist(&path)
            .with_context(|| format!("renaming into place: {}", path.display()))?;
        Ok(())
    }

    fn exists(&self, key: &str) -> Result<bool> {
        Ok(self.path_for(key).exists())
    }

    fn list(&self, prefix: &str) -> Result<Vec<String>> {
        let root = if prefix.is_empty() { self.root.clone() } else { self.path_for(prefix) };
        let mut keys = Vec::new();
        if root.exists() {
            collect_keys(&root, &self.root, &mut keys)?;
        }
        keys.sort();
        Ok(keys)
    }
}

fn collect_keys(directory: &Path, root: &Path, keys: &mut Vec<String>) -> Result<()> {
    for entry in std::fs::read_dir(directory)
        .with_context(|| format!("listing {}", directory.display()))?
    {
        let entry = entry.with_context(|| format!("reading an entry of {}", directory.display()))?;
        let path = entry.path();
        if path.is_dir() {
            collect_keys(&path, root, keys)?;
        } else {
            let relative = path
                .strip_prefix(root)
                .with_context(|| format!("{} is not under {}", path.display(), root.display()))?;
            keys.push(relative.to_string_lossy().replace('\\', "/"));
        }
    }
    Ok(())
}

/// Split `s3://bucket/key` into its bucket and key. `None` for anything that is not an s3 URL,
/// which is how the CLI decides between a local directory and an object store. The key is
/// trimmed of any trailing `/` here, at the one place every caller (including `S3Store::new`)
/// already funnels through, rather than each constructor re-trimming its own copy.
pub fn parse_s3_url(url: &str) -> Option<(String, String)> {
    let rest = url.strip_prefix("s3://")?;
    let (bucket, key) = match rest.split_once('/') {
        Some((bucket, key)) => (bucket, key),
        None => (rest, ""),
    };
    if bucket.is_empty() {
        return None;
    }
    Some((bucket.to_string(), key.trim_end_matches('/').to_string()))
}

/// Join a store-relative key onto a (pre-trimmed, no trailing slash) prefix. A free function
/// so the join logic is unit-testable without an `S3Store`, which needs live AWS credentials to
/// construct.
fn join_key(prefix: &str, key: &str) -> String {
    if prefix.is_empty() { key.to_string() } else { format!("{prefix}/{key}") }
}

/// Undo [`join_key`]: turn a fully-qualified S3 key back into the store-relative key `list`
/// promises callers, by stripping the prefix and its joining `/`. `unwrap_or` falls back to the
/// whole key rather than panicking if `full_key` is ever shorter than the prefix, which should
/// not happen given `list` only ever queries under its own prefix but costs nothing to guard.
fn strip_prefix(prefix: &str, full_key: &str) -> String {
    let skip = if prefix.is_empty() { 0 } else { prefix.len() + 1 };
    full_key.get(skip..).unwrap_or(full_key).to_string()
}

/// Per-attempt ceilings handed to the AWS SDK, mirroring `glnexus-vcf/src/remote.rs`'s
/// `SDK_READ_TIMEOUT`/`SDK_ATTEMPT_TIMEOUT`. The SDK's own default `TimeoutConfig` sets ONLY a
/// connect timeout -- a request that connects and then goes quiet has nothing to break it, which
/// is exactly what once deadlocked an 80k-sample AWS run on the read path (see remote.rs's
/// `block_on_remote` doc comment). `with_retry`'s backoff can only engage once an attempt
/// actually *returns*, so the attempt timeout is the half that matters here: it turns a stall
/// into an ordinary retryable error.
///
/// Unlike `remote.rs`, there is no channel-based outer ceiling on top of this. `remote.rs`
/// spawns onto a runtime it is not itself blocking on (rayon work-stealing can call in from a
/// tokio worker thread), so a stuck future can keep running after the caller gives up on it, and
/// the channel bound exists to detach from that. `S3Store` calls `self.runtime.block_on`
/// directly on its own dedicated runtime -- the calling thread IS the one driving the future, so
/// a `TimeoutConfig` failure is the end of the story, not a race against an orphaned task.
const SDK_READ_TIMEOUT: std::time::Duration = std::time::Duration::from_secs(30);
const SDK_ATTEMPT_TIMEOUT: std::time::Duration = std::time::Duration::from_secs(60);

pub struct S3Store {
    client: aws_sdk_s3::Client,
    runtime: tokio::runtime::Runtime,
    bucket: String,
    prefix: String,
    permits: std::sync::Arc<tokio::sync::Semaphore>,
}

impl S3Store {
    /// Credentials, region and endpoint come from the standard AWS chain, exactly as `s3://`
    /// gVCF inputs do. There are no new flags.
    pub fn new(bucket: String, prefix: String, io_concurrency: usize) -> Result<Self> {
        let runtime = tokio::runtime::Builder::new_multi_thread()
            .enable_all()
            .build()
            .context("building the S3 runtime")?;
        let config = runtime.block_on(
            aws_config::defaults(aws_config::BehaviorVersion::latest()).load(),
        );
        let timeouts = aws_sdk_s3::config::timeout::TimeoutConfig::builder()
            .read_timeout(SDK_READ_TIMEOUT)
            .operation_attempt_timeout(SDK_ATTEMPT_TIMEOUT)
            .build();
        let client = aws_sdk_s3::Client::from_conf(
            aws_sdk_s3::config::Builder::from(&config).timeout_config(timeouts).build(),
        );
        Ok(Self {
            client,
            runtime,
            bucket,
            // Trailing-slash trimming lives in `parse_s3_url`, the one place every caller
            // (including this one) already passes the prefix through.
            prefix,
            permits: std::sync::Arc::new(tokio::sync::Semaphore::new(io_concurrency.max(1))),
        })
    }

    fn key_for(&self, key: &str) -> String {
        join_key(&self.prefix, key)
    }
}

/// Retry a transient S3 failure with exponential backoff. Chunk writes are idempotent, so a
/// retried PUT is always safe. Logs each failing attempt that is about to be retried (not the
/// final one, which the caller's own bail! already reports) so a struggling export shows
/// progress instead of silence until exhaustion.
fn with_retry<T>(what: &str, mut attempt_op: impl FnMut() -> std::result::Result<T, String>) -> Result<T> {
    const ATTEMPTS: u32 = 5;
    let mut last = String::new();
    for round in 0..ATTEMPTS {
        match attempt_op() {
            Ok(value) => return Ok(value),
            Err(error) => {
                last = error;
                let attempt = round + 1;
                if attempt < ATTEMPTS {
                    tracing::warn!("{what}: attempt {attempt}/{ATTEMPTS} failed: {last}; retrying");
                    std::thread::sleep(std::time::Duration::from_millis(100 << round));
                }
            }
        }
    }
    anyhow::bail!("{what} failed after {ATTEMPTS} attempts: {last}")
}

impl Store for S3Store {
    fn put(&self, key: &str, bytes: &[u8]) -> Result<()> {
        let full = self.key_for(key);
        with_retry(&format!("PUT s3://{}/{full}", self.bucket), || {
            self.runtime.block_on(async {
                let _permit = self
                    .permits
                    .acquire()
                    .await
                    .map_err(|error| error.to_string())?;
                self.client
                    .put_object()
                    .bucket(&self.bucket)
                    .key(&full)
                    .body(aws_sdk_s3::primitives::ByteStream::from(bytes.to_vec()))
                    .send()
                    .await
                    .map(|_| ())
                    .map_err(|error| error.to_string())
            })
        })
    }

    fn exists(&self, key: &str) -> Result<bool> {
        let full = self.key_for(key);
        with_retry(&format!("HEAD s3://{}/{full}", self.bucket), || {
            self.runtime.block_on(async {
                match self.client.head_object().bucket(&self.bucket).key(&full).send().await {
                    Ok(_) => Ok(true),
                    // A missing object is the common case here (the emptiness check), not an
                    // error, so it must never enter the retry loop as one.
                    Err(error) => match error.into_service_error() {
                        aws_sdk_s3::operation::head_object::HeadObjectError::NotFound(_) => Ok(false),
                        other => Err(format!("HEAD s3://{}/{full}: {other}", self.bucket)),
                    },
                }
            })
        })
    }

    fn list(&self, prefix: &str) -> Result<Vec<String>> {
        let full = self.key_for(prefix);
        with_retry(&format!("LIST s3://{}/{full}", self.bucket), || {
            self.runtime.block_on(async {
                let mut keys = Vec::new();
                let mut pages = self
                    .client
                    .list_objects_v2()
                    .bucket(&self.bucket)
                    .prefix(&full)
                    .into_paginator()
                    .send();
                while let Some(page) = pages.next().await {
                    let page = page
                        .map_err(|error| format!("LIST s3://{}/{full}: {error}", self.bucket))?;
                    for object in page.contents() {
                        if let Some(key) = object.key() {
                            keys.push(strip_prefix(&self.prefix, key));
                        }
                    }
                }
                keys.sort();
                Ok(keys)
            })
        })
    }
}

#[cfg(test)]
mod s3_key_tests {
    use super::*;

    // `S3Store` itself needs live AWS credentials to construct (`aws_config::defaults(...).load()`
    // inside `new`), so the join/strip logic is tested here as free functions instead -- this is
    // the only coverage of that arithmetic in an environment where the `#[ignore]`d live test
    // (crates/glnexus-zarr/tests/s3_live.rs) cannot run.

    #[test]
    fn join_key_with_an_empty_prefix_is_the_key_unchanged() {
        assert_eq!(join_key("", "call_genotype/0.0.0"), "call_genotype/0.0.0");
    }

    #[test]
    fn join_key_with_a_prefix_inserts_exactly_one_slash() {
        assert_eq!(
            join_key("path/to/store.vcz", "call_genotype/0.0.0"),
            "path/to/store.vcz/call_genotype/0.0.0"
        );
    }

    #[test]
    fn strip_prefix_with_an_empty_prefix_is_a_no_op() {
        assert_eq!(strip_prefix("", "call_genotype/0.0.0"), "call_genotype/0.0.0");
    }

    #[test]
    fn strip_prefix_removes_the_prefix_and_its_joining_slash() {
        assert_eq!(
            strip_prefix("path/to/store.vcz", "path/to/store.vcz/call_genotype/0.0.0"),
            "call_genotype/0.0.0"
        );
    }

    #[test]
    fn strip_prefix_undoes_join_key_for_representative_fully_qualified_keys() {
        for (prefix, key) in [
            ("", "call_genotype/0.0.0"),
            ("vcz-test", ".zgroup"),
            ("path/to/store.vcz", "call_genotype/0.0.0"),
            ("a/b/c", "d/e/f/0.0.0"),
        ] {
            assert_eq!(strip_prefix(prefix, &join_key(prefix, key)), key);
        }
    }
}
