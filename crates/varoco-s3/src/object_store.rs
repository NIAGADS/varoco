use anyhow::{anyhow, bail, Context, Result};
use aws_sdk_s3::primitives::ByteStream;
use aws_sdk_s3::types::{CompletedMultipartUpload, CompletedPart};
use bytes::Bytes;
use std::ops::Range;
use std::sync::Arc;
use std::time::Duration;
use tracing::warn;

pub const MIB: u64 = 1024 * 1024;
pub const GIB: u64 = 1024 * MIB;

/// An S3 object, or a prefix when used as a directory.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct ObjectRef {
    pub bucket: String,
    pub key: String,
}

impl ObjectRef {
    pub fn parse(url: &str) -> Result<Self> {
        let rest = url
            .trim()
            .strip_prefix("s3://")
            .with_context(|| format!("{url} is not an s3:// URL"))?;
        let (bucket, key) = rest.split_once('/').unwrap_or((rest, ""));
        if bucket.is_empty() {
            bail!("{url} names no bucket");
        }
        Ok(Self { bucket: bucket.to_string(), key: key.trim_end_matches('/').to_string() })
    }

    /// The object `name` under this prefix.
    pub fn child(&self, name: &str) -> Self {
        let key = if self.key.is_empty() { name.to_string() } else { format!("{}/{}", self.key, name) };
        Self { bucket: self.bucket.clone(), key }
    }

    /// The key's last path component.
    pub fn name(&self) -> &str {
        self.key.rsplit('/').next().unwrap_or(&self.key)
    }

    pub fn url(&self) -> String {
        format!("s3://{}/{}", self.bucket, self.key)
    }
}

/// What a HEAD reports about an object. `etag` is bare: S3's surrounding double quotes are stripped.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ObjectMetadata {
    pub length: u64,
    pub etag: String,
    pub storage_class: Option<String>,
    pub archive_status: Option<String>,
    pub restore: Option<String>,
}

impl ObjectMetadata {
    /// Errors when a GET would fail or stall because the object sits in an archive tier.
    pub fn ensure_readable(&self, object: &ObjectRef) -> Result<()> {
        let class = self.storage_class.as_deref().unwrap_or("STANDARD");
        if let Some(status) = &self.archive_status {
            bail!("{} is in {status} (storage class {class}); it must be restored before it can be read", object.url());
        }
        let archived = matches!(class, "GLACIER" | "DEEP_ARCHIVE");
        let restored = self.restore.as_deref().is_some_and(|restore| restore.contains(r#"ongoing-request="false""#));
        if archived && !restored {
            bail!("{} is in storage class {class} and is not restored; it must be restored before it can be read", object.url());
        }
        Ok(())
    }
}

/// The S3 operations the splice needs. Blocking: concurrency comes from the uploader's threads.
pub trait ObjectStore: Send + Sync + 'static {
    /// The object's length, or `None` if it does not exist.
    fn head(&self, object: &ObjectRef) -> Result<Option<u64>>;
    fn head_metadata(&self, object: &ObjectRef) -> Result<Option<ObjectMetadata>>;
    fn get_range(&self, object: &ObjectRef, range: Range<u64>) -> Result<Bytes>;
    /// Like `get_range`, but fails (without retrying) if the object's bare ETag is no longer `etag`.
    fn get_range_matching(&self, object: &ObjectRef, range: Range<u64>, etag: &str) -> Result<Bytes>;
    fn create_upload(&self, object: &ObjectRef) -> Result<String>;
    fn upload_part(&self, object: &ObjectRef, upload_id: &str, part_number: i32, body: Bytes) -> Result<String>;
    fn upload_part_copy(
        &self,
        object: &ObjectRef,
        upload_id: &str,
        part_number: i32,
        source: &ObjectRef,
        range: Range<u64>,
    ) -> Result<String>;
    fn complete_upload(&self, object: &ObjectRef, upload_id: &str, parts: &[(i32, String)]) -> Result<()>;
    fn abort_upload(&self, object: &ObjectRef, upload_id: &str) -> Result<()>;
    /// Open multipart uploads as `(object, upload id)`, for every key in `prefix.bucket` starting with `prefix.key`.
    fn list_uploads(&self, prefix: &ObjectRef) -> Result<Vec<(ObjectRef, String)>>;
    fn copy_object(&self, source: &ObjectRef, destination: &ObjectRef) -> Result<()>;
    fn delete(&self, object: &ObjectRef) -> Result<()>;
}

/// A store handle that can only read, so an export cannot write to the store it reads.
#[derive(Clone)]
pub struct ReadOnlyStore(Arc<dyn ObjectStore>);

impl ReadOnlyStore {
    pub fn new(store: Arc<dyn ObjectStore>) -> Self {
        Self(store)
    }

    pub fn head_metadata(&self, object: &ObjectRef) -> Result<Option<ObjectMetadata>> {
        self.0.head_metadata(object)
    }

    pub fn get_range_matching(&self, object: &ObjectRef, range: Range<u64>, etag: &str) -> Result<Bytes> {
        self.0.get_range_matching(object, range, etag)
    }
}

/// aws-sdk-s3 on a private runtime. Every method blocks, so it must not be called from inside
/// another tokio runtime.
pub struct AwsStore {
    runtime: tokio::runtime::Runtime,
    client: aws_sdk_s3::Client,
}

impl AwsStore {
    pub fn new() -> Result<Self> {
        let runtime = tokio::runtime::Builder::new_multi_thread()
            .enable_all()
            .build()
            .context("building the S3 runtime")?;
        let config = runtime.block_on(aws_config::defaults(aws_config::BehaviorVersion::latest()).load());
        let s3_config = aws_sdk_s3::config::Builder::from(&config)
            // Measured: 3-8 retryable S3 errors per ~250 parts at 128 in flight.
            .retry_config(aws_sdk_s3::config::retry::RetryConfig::standard().with_max_attempts(10))
            .timeout_config(
                aws_sdk_s3::config::timeout::TimeoutConfig::builder()
                    .connect_timeout(Duration::from_secs(10))
                    .operation_attempt_timeout(Duration::from_secs(600))
                    .build(),
            )
            // S3 holds an UploadPartCopy response open while it copies; the attempt timeout bounds it instead.
            .stalled_stream_protection(aws_sdk_s3::config::StalledStreamProtectionConfig::disabled())
            .build();
        Ok(Self { runtime, client: aws_sdk_s3::Client::from_conf(s3_config) })
    }

    fn get_range_if_match(&self, object: &ObjectRef, range: Range<u64>, etag: Option<&str>) -> Result<Bytes> {
        if range.is_empty() {
            return Ok(Bytes::new());
        }
        let bytes = retry_attempts(GET_ATTEMPTS, get_backoff, |_| {
            let attempt = async {
                let output = self
                    .client
                    .get_object()
                    .bucket(&object.bucket)
                    .key(&object.key)
                    .range(byte_range_header(&range))
                    .set_if_match(etag.map(|etag| format!("\"{etag}\"")))
                    .send()
                    .await
                    .map_err(|error| {
                        let status = error.raw_response().map(|response| response.status().as_u16());
                        if status == Some(412) {
                            let message = format!("precondition failed: {} no longer has the ETag it was read with", object.url());
                            return AttemptError::new(false, anyhow::Error::from(error).context(message));
                        }
                        let retryable = sdk_error_is_retryable(&error);
                        AttemptError::new(retryable, anyhow::Error::from(error))
                    })?;
                let collected = output.body.collect().await.map_err(|error| AttemptError::retryable(anyhow::Error::from(error)))?;
                Ok(collected.into_bytes())
            };
            // The SDK's attempt timeout ends once the headers arrive, so the body read needs its own bound.
            block_on_within(&self.runtime, GET_ATTEMPT_TIMEOUT, attempt)
        })
        .with_context(|| format!("GET {} {:?}", object.url(), range))?;
        if bytes.len() as u64 != range.end - range.start {
            bail!("GET {} {:?} returned {} bytes", object.url(), range, bytes.len());
        }
        Ok(bytes)
    }
}

const GET_ATTEMPTS: u32 = 5;
// A whole-output unified_sites read can be ~1.3 GB.
const GET_ATTEMPT_TIMEOUT: Duration = Duration::from_secs(600);

fn get_backoff(failed_attempts: u32) -> Duration {
    Duration::from_millis(250u64 << failed_attempts.saturating_sub(1).min(4))
}

pub struct AttemptError {
    retryable: bool,
    error: anyhow::Error,
}

impl AttemptError {
    fn new(retryable: bool, error: anyhow::Error) -> Self {
        Self { retryable, error }
    }

    fn retryable(error: anyhow::Error) -> Self {
        Self::new(true, error)
    }
}

/// Runs `attempt` (given its 1-based number) until it succeeds, fails fatally, or `attempts` is spent.
pub fn retry_attempts<T>(
    attempts: u32,
    backoff: impl Fn(u32) -> Duration,
    mut attempt: impl FnMut(u32) -> std::result::Result<T, AttemptError>,
) -> Result<T> {
    let mut number = 1;
    loop {
        match attempt(number) {
            Ok(value) => return Ok(value),
            Err(failure) if !failure.retryable => return Err(failure.error),
            Err(failure) if number >= attempts => {
                return Err(failure.error.context(format!("gave up after {number} attempts")));
            }
            Err(failure) => {
                warn!("attempt {number} of {attempts} failed: {:#}; retrying", failure.error);
                std::thread::sleep(backoff(number));
                number += 1;
            }
        }
    }
}

/// The timer is created inside the runtime: `tokio::time::timeout` panics when built outside one.
fn block_on_within<T>(
    runtime: &tokio::runtime::Runtime,
    limit: Duration,
    attempt: impl std::future::Future<Output = std::result::Result<T, AttemptError>>,
) -> std::result::Result<T, AttemptError> {
    runtime.block_on(async {
        tokio::time::timeout(limit, attempt)
            .await
            .unwrap_or_else(|_| Err(AttemptError::retryable(anyhow!("no complete response after {}s", limit.as_secs()))))
    })
}

fn status_is_retryable(status: u16) -> bool {
    status == 408 || status == 429 || status >= 500
}

/// Whether sending the same request again could succeed, after the SDK's own retries.
fn sdk_error_is_retryable<E>(error: &aws_sdk_s3::error::SdkError<E, aws_sdk_s3::config::http::HttpResponse>) -> bool {
    use aws_sdk_s3::error::SdkError;
    match error {
        SdkError::ConstructionFailure(_) => false,
        SdkError::TimeoutError(_) | SdkError::DispatchFailure(_) | SdkError::ResponseError(_) => true,
        SdkError::ServiceError(context) => status_is_retryable(context.raw().status().as_u16()),
        _ => false,
    }
}

/// `bucket/key` with the key percent-encoded, as `x-amz-copy-source` requires.
pub fn copy_source(object: &ObjectRef) -> String {
    let mut encoded = String::with_capacity(object.key.len());
    for byte in object.key.bytes() {
        match byte {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'_' | b'.' | b'~' | b'/' => encoded.push(byte as char),
            _ => encoded.push_str(&format!("%{byte:02X}")),
        }
    }
    format!("{}/{}", object.bucket, encoded)
}

fn byte_range_header(range: &Range<u64>) -> String {
    format!("bytes={}-{}", range.start, range.end - 1)
}

impl ObjectStore for AwsStore {
    fn head(&self, object: &ObjectRef) -> Result<Option<u64>> {
        let request = self.client.head_object().bucket(&object.bucket).key(&object.key).send();
        match self.runtime.block_on(request) {
            Ok(output) => {
                let length = output.content_length().with_context(|| format!("HEAD {} gave no length", object.url()))?;
                Ok(Some(u64::try_from(length).context("negative content length")?))
            }
            Err(error) if error.as_service_error().is_some_and(|service| service.is_not_found()) => Ok(None),
            Err(error) => Err(anyhow::Error::from(error).context(format!("HEAD {}", object.url()))),
        }
    }

    fn head_metadata(&self, object: &ObjectRef) -> Result<Option<ObjectMetadata>> {
        let request = self.client.head_object().bucket(&object.bucket).key(&object.key).send();
        let output = match self.runtime.block_on(request) {
            Ok(output) => output,
            Err(error) if error.as_service_error().is_some_and(|service| service.is_not_found()) => return Ok(None),
            Err(error) => return Err(anyhow::Error::from(error).context(format!("HEAD {}", object.url()))),
        };
        let length = output.content_length().with_context(|| format!("HEAD {} gave no length", object.url()))?;
        let etag = output.e_tag().with_context(|| format!("HEAD {} gave no ETag", object.url()))?;
        Ok(Some(ObjectMetadata {
            length: u64::try_from(length).context("negative content length")?,
            etag: etag.trim_matches('"').to_string(),
            storage_class: output.storage_class().map(|class| class.as_str().to_string()),
            archive_status: output.archive_status().map(|status| status.as_str().to_string()),
            restore: output.restore().map(str::to_string),
        }))
    }

    fn get_range(&self, object: &ObjectRef, range: Range<u64>) -> Result<Bytes> {
        self.get_range_if_match(object, range, None)
    }

    fn get_range_matching(&self, object: &ObjectRef, range: Range<u64>, etag: &str) -> Result<Bytes> {
        self.get_range_if_match(object, range, Some(etag))
    }

    fn create_upload(&self, object: &ObjectRef) -> Result<String> {
        let output = self
            .runtime
            .block_on(self.client.create_multipart_upload().bucket(&object.bucket).key(&object.key).send())
            .with_context(|| format!("starting an upload of {}", object.url()))?;
        output.upload_id().map(str::to_string).with_context(|| format!("no upload id for {}", object.url()))
    }

    fn upload_part(&self, object: &ObjectRef, upload_id: &str, part_number: i32, body: Bytes) -> Result<String> {
        let output = self
            .runtime
            .block_on(
                self.client
                    .upload_part()
                    .bucket(&object.bucket)
                    .key(&object.key)
                    .upload_id(upload_id)
                    .part_number(part_number)
                    .body(ByteStream::from(body))
                    .send(),
            )
            .with_context(|| format!("uploading part {part_number} of {}", object.url()))?;
        output.e_tag().map(str::to_string).with_context(|| format!("part {part_number} of {} has no ETag", object.url()))
    }

    fn upload_part_copy(
        &self,
        object: &ObjectRef,
        upload_id: &str,
        part_number: i32,
        source: &ObjectRef,
        range: Range<u64>,
    ) -> Result<String> {
        let output = self
            .runtime
            .block_on(
                self.client
                    .upload_part_copy()
                    .bucket(&object.bucket)
                    .key(&object.key)
                    .upload_id(upload_id)
                    .part_number(part_number)
                    .copy_source(copy_source(source))
                    .copy_source_range(byte_range_header(&range))
                    .send(),
            )
            .with_context(|| format!("copying {} {:?} into part {part_number} of {}", source.url(), range, object.url()))?;
        // A copy that fails after S3 has already sent 200 comes back with no result.
        output
            .copy_part_result()
            .and_then(|result| result.e_tag())
            .map(str::to_string)
            .with_context(|| format!("part {part_number} of {} returned no copy result", object.url()))
    }

    fn complete_upload(&self, object: &ObjectRef, upload_id: &str, parts: &[(i32, String)]) -> Result<()> {
        let completed = parts
            .iter()
            .map(|(number, etag)| CompletedPart::builder().part_number(*number).e_tag(etag).build())
            .collect();
        let output = self
            .runtime
            .block_on(
                self.client
                    .complete_multipart_upload()
                    .bucket(&object.bucket)
                    .key(&object.key)
                    .upload_id(upload_id)
                    .multipart_upload(CompletedMultipartUpload::builder().set_parts(Some(completed)).build())
                    .send(),
            )
            .with_context(|| format!("completing {}", object.url()))?;
        output.e_tag().with_context(|| format!("completing {} returned no ETag", object.url()))?;
        Ok(())
    }

    fn abort_upload(&self, object: &ObjectRef, upload_id: &str) -> Result<()> {
        self.runtime
            .block_on(
                self.client
                    .abort_multipart_upload()
                    .bucket(&object.bucket)
                    .key(&object.key)
                    .upload_id(upload_id)
                    .send(),
            )
            .with_context(|| format!("aborting the upload of {}", object.url()))?;
        Ok(())
    }

    fn list_uploads(&self, prefix: &ObjectRef) -> Result<Vec<(ObjectRef, String)>> {
        let mut uploads = Vec::new();
        let (mut key_marker, mut upload_id_marker) = (None, None);
        loop {
            let output = self
                .runtime
                .block_on(
                    self.client
                        .list_multipart_uploads()
                        .bucket(&prefix.bucket)
                        .prefix(&prefix.key)
                        .set_key_marker(key_marker.take())
                        .set_upload_id_marker(upload_id_marker.take())
                        .send(),
                )
                .with_context(|| format!("listing the open uploads under {}", prefix.url()))?;
            for upload in output.uploads() {
                if let (Some(key), Some(upload_id)) = (upload.key(), upload.upload_id()) {
                    let object = ObjectRef { bucket: prefix.bucket.clone(), key: key.to_string() };
                    uploads.push((object, upload_id.to_string()));
                }
            }
            if !output.is_truncated().unwrap_or(false) {
                return Ok(uploads);
            }
            key_marker = output.next_key_marker().map(str::to_string);
            upload_id_marker = output.next_upload_id_marker().map(str::to_string);
            if key_marker.is_none() {
                bail!("listing the open uploads under {} was truncated without a next marker", prefix.url());
            }
        }
    }

    fn copy_object(&self, source: &ObjectRef, destination: &ObjectRef) -> Result<()> {
        let output = self
            .runtime
            .block_on(
                self.client
                    .copy_object()
                    .bucket(&destination.bucket)
                    .key(&destination.key)
                    .copy_source(copy_source(source))
                    .send(),
            )
            .with_context(|| format!("copying {} to {}", source.url(), destination.url()))?;
        output
            .copy_object_result()
            .and_then(|result| result.e_tag())
            .with_context(|| format!("copying {} returned no result", source.url()))?;
        Ok(())
    }

    fn delete(&self, object: &ObjectRef) -> Result<()> {
        self.runtime
            .block_on(self.client.delete_object().bucket(&object.bucket).key(&object.key).send())
            .with_context(|| format!("deleting {}", object.url()))?;
        Ok(())
    }
}

#[cfg(test)]
mod object_ref_tests {
    use super::*;

    #[test]
    fn parse_strips_trailing_slashes_and_joins_children() {
        let prefix = ObjectRef::parse("s3://bucket/region-stores/chr1/").expect("parse");
        assert_eq!(prefix.bucket, "bucket");
        assert_eq!(prefix.key, "region-stores/chr1");
        let child = prefix.child("win_000000000100");
        assert_eq!(child.url(), "s3://bucket/region-stores/chr1/win_000000000100");
        assert_eq!(child.name(), "win_000000000100");
        assert_eq!(ObjectRef::parse("s3://bucket").expect("bare").child("a").key, "a");
        assert!(ObjectRef::parse("/local/path").is_err());
        assert!(ObjectRef::parse("s3:///key").is_err());
    }
}

#[cfg(test)]
mod aws_tests {
    use super::*;
    use crate::multipart::{OpenUploads, PartAssembler, PartLimits, PartSpec, PartUploader};
    use std::sync::Arc;

    #[test]
    fn a_stalled_attempt_times_out_as_retryable_and_a_ready_one_passes() {
        let runtime = tokio::runtime::Builder::new_multi_thread().enable_all().build().expect("runtime");
        let stalled = block_on_within::<()>(&runtime, Duration::from_millis(50), std::future::pending());
        let failure = stalled.expect_err("timed out");
        assert!(failure.retryable && failure.error.to_string().contains("no complete response"));
        let ready = block_on_within(&runtime, Duration::from_secs(5), async { Ok(7) });
        assert_eq!(ready.ok(), Some(7));
    }

    #[test]
    fn retries_succeed_after_two_retryable_failures() {
        let mut calls = 0;
        let value = retry_attempts(5, |_| Duration::ZERO, |number| {
            calls += 1;
            if number < 3 { Err(AttemptError::retryable(anyhow!("stalled"))) } else { Ok(number) }
        })
        .expect("third attempt succeeds");
        assert_eq!((value, calls), (3, 3));
    }

    #[test]
    fn a_fatal_error_stops_at_once() {
        let mut calls = 0;
        let error = retry_attempts::<()>(5, |_| Duration::ZERO, |_| {
            calls += 1;
            Err(AttemptError::new(false, anyhow!("NoSuchKey")))
        })
        .expect_err("fatal");
        assert_eq!(calls, 1);
        assert!(format!("{error:#}").contains("NoSuchKey"));
    }

    #[test]
    fn retries_give_up_after_the_attempt_limit_naming_it() {
        let mut calls = 0;
        let error = retry_attempts::<()>(5, |_| Duration::ZERO, |_| {
            calls += 1;
            Err(AttemptError::retryable(anyhow!("connection reset")))
        })
        .expect_err("exhausted");
        assert_eq!(calls, 5);
        let message = format!("{error:#}");
        assert!(message.contains("gave up after 5 attempts") && message.contains("connection reset"), "{message}");
    }

    #[test]
    fn only_throttling_timeouts_and_server_errors_are_retried_by_status() {
        for status in [408, 429, 500, 503] {
            assert!(status_is_retryable(status), "{status}");
        }
        for status in [400, 403, 404, 416] {
            assert!(!status_is_retryable(status), "{status}");
        }
    }

    #[test]
    fn copy_source_percent_encodes_the_key_but_not_its_slashes() {
        let object = ObjectRef { bucket: "bucket".into(), key: "region-stores/run 1+x/win_000000000000/a.parquet".into() };
        assert_eq!(copy_source(&object), "bucket/region-stores/run%201%2Bx/win_000000000000/a.parquet");
    }

    /// Needs AWS credentials. Writes and deletes a few objects under the prefix.
    #[test]
    #[ignore = "real S3: S3_SPLICE_TEST_PREFIX=s3://bucket/prefix cargo test -p varoco-s3 live_ -- --ignored"]
    fn live_upload_part_copy_round_trip() {
        let prefix = ObjectRef::parse(&std::env::var("S3_SPLICE_TEST_PREFIX").expect("S3_SPLICE_TEST_PREFIX"))
            .expect("prefix");
        let store = Arc::new(AwsStore::new().expect("aws store"));
        let source = prefix.child("source.bin");
        let destination = prefix.child("spliced.bin");
        let source_bytes: Vec<u8> = (0..12 * MIB).map(|i| (i.wrapping_mul(2_654_435_761) >> 13) as u8).collect();
        let open = OpenUploads::default();
        let id = store.create_upload(&source).expect("create");
        let etag = store.upload_part(&source, &id, 1, Bytes::from(source_bytes.clone())).expect("part");
        store.complete_upload(&source, &id, &[(1, etag)]).expect("complete source");
        assert_eq!(store.head(&source).expect("head"), Some(12 * MIB));
        assert_eq!(store.head(&prefix.child("absent")).expect("head absent"), None);

        let mut assembler = PartAssembler::new(PartLimits::S3).expect("limits");
        let mut parts = Vec::new();
        assembler.push_bytes(Bytes::from_static(b"PAR1"), &mut parts);
        assembler.push_copy(0, 0..12 * MIB, &mut parts);
        assembler.push_bytes(Bytes::from(vec![7u8; 100]), &mut parts);
        assembler.finish(&mut parts);
        assert!(parts.iter().any(|part| matches!(part, PartSpec::Copy { .. })));
        let mut uploader = PartUploader::start(
            Arc::clone(&store),
            destination.clone(),
            Arc::new(vec![source.clone()]),
            PartLimits::S3,
            4,
            64 * MIB,
            &open,
        )
        .expect("start");
        for part in parts {
            uploader.submit(part).expect("submit");
        }
        let pending = uploader.finish().expect("finish");
        open.complete(store.as_ref(), &pending).expect("complete");

        let mut expected = b"PAR1".to_vec();
        expected.extend_from_slice(&source_bytes);
        expected.extend_from_slice(&[7u8; 100]);
        let actual = store.get_range(&destination, 0..expected.len() as u64).expect("get");
        let matches = actual.as_ref() == expected.as_slice();
        store.delete(&source).expect("delete source");
        store.delete(&destination).expect("delete destination");
        assert!(matches, "the spliced object differs");
        let leftover = store
            .runtime
            .block_on(store.client.list_multipart_uploads().bucket(&prefix.bucket).prefix(&prefix.key).send())
            .expect("list uploads");
        assert!(leftover.uploads().is_empty(), "multipart uploads left behind");
    }
}
