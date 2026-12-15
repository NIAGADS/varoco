use crate::object_store::{ObjectMetadata, ObjectRef, ObjectStore, GIB};
use anyhow::{bail, Context, Result};
use bytes::Bytes;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::ops::Range;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Mutex, PoisonError};

type OpenUpload = (ObjectRef, BTreeMap<i32, Bytes>);

struct StoredObject {
    bytes: Bytes,
    etag: String,
    storage_class: Option<String>,
    archive_status: Option<String>,
    restore: Option<String>,
}

/// An S3 stand-in that enforces the multipart rules the real one does.
pub struct MemoryStore {
    min_part: u64,
    objects: Mutex<HashMap<ObjectRef, StoredObject>>,
    uploads: Mutex<HashMap<String, OpenUpload>>,
    next_upload: AtomicU64,
    failing_parts: Mutex<HashSet<i32>>,
    truncated: Mutex<Option<ObjectRef>>,
    uploads_created: AtomicU64,
    copy_parts: AtomicU64,
    range_gets: AtomicU64,
    write_calls: AtomicU64,
    next_etag: AtomicU64,
    failing_gets: Mutex<HashSet<ObjectRef>>,
    failing_deletes: Mutex<HashSet<ObjectRef>>,
    failing_upload_listing: AtomicBool,
}

impl MemoryStore {
    pub fn new(min_part: u64) -> Self {
        Self {
            min_part,
            objects: Mutex::default(),
            uploads: Mutex::default(),
            next_upload: AtomicU64::new(0),
            failing_parts: Mutex::default(),
            truncated: Mutex::default(),
            uploads_created: AtomicU64::new(0),
            copy_parts: AtomicU64::new(0),
            range_gets: AtomicU64::new(0),
            write_calls: AtomicU64::new(0),
            next_etag: AtomicU64::new(0),
            failing_gets: Mutex::default(),
            failing_deletes: Mutex::default(),
            failing_upload_listing: AtomicBool::new(false),
        }
    }
    pub fn put(&self, object: ObjectRef, bytes: Bytes) {
        self.write_calls.fetch_add(1, Ordering::Relaxed);
        self.store_object(object, bytes);
    }
    // Every replacement gets a new ETag even when the bytes are identical, as S3 does for multipart uploads.
    fn store_object(&self, object: ObjectRef, bytes: Bytes) {
        let etag = format!("etag-{}", self.next_etag.fetch_add(1, Ordering::Relaxed));
        let stored = StoredObject { bytes, etag, storage_class: None, archive_status: None, restore: None };
        self.objects.lock().unwrap_or_else(PoisonError::into_inner).insert(object, stored);
    }
    pub fn object(&self, object: &ObjectRef) -> Option<Bytes> {
        self.objects.lock().unwrap_or_else(PoisonError::into_inner).get(object).map(|stored| stored.bytes.clone())
    }
    pub fn set_archive(
        &self,
        object: &ObjectRef,
        storage_class: Option<&str>,
        archive_status: Option<&str>,
        restore: Option<&str>,
    ) {
        if let Some(stored) = self.objects.lock().unwrap_or_else(PoisonError::into_inner).get_mut(object) {
            stored.storage_class = storage_class.map(str::to_string);
            stored.archive_status = archive_status.map(str::to_string);
            stored.restore = restore.map(str::to_string);
        }
    }
    /// Every later GET of `object` errors.
    pub fn fail_gets_for(&self, object: &ObjectRef) {
        self.failing_gets.lock().unwrap_or_else(PoisonError::into_inner).insert(object.clone());
    }
    pub fn reset_counters(&self) {
        for counter in [&self.uploads_created, &self.copy_parts, &self.range_gets, &self.write_calls] {
            counter.store(0, Ordering::Relaxed);
        }
    }
    /// Upload, copy, complete, abort, copy_object, delete and put calls since the last `reset_counters`.
    pub fn writes(&self) -> u64 {
        self.write_calls.load(Ordering::Relaxed)
    }
    pub fn keys_under(&self, prefix: &ObjectRef) -> Vec<String> {
        let mut keys: Vec<String> = self
            .objects
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .keys()
            .filter(|object| object.bucket == prefix.bucket && object.key.starts_with(&format!("{}/", prefix.key)))
            .map(|object| object.key.clone())
            .collect();
        keys.sort();
        keys
    }
    pub fn open_uploads(&self) -> usize {
        self.uploads.lock().unwrap_or_else(PoisonError::into_inner).len()
    }
    pub fn uploads_created(&self) -> u64 {
        self.uploads_created.load(Ordering::Relaxed)
    }
    pub fn copy_parts(&self) -> u64 {
        self.copy_parts.load(Ordering::Relaxed)
    }
    pub fn range_gets(&self) -> u64 {
        self.range_gets.load(Ordering::Relaxed)
    }
    pub fn fail_part(&self, part_number: i32) {
        self.failing_parts.lock().unwrap_or_else(PoisonError::into_inner).insert(part_number);
    }
    pub fn clear_failed_parts(&self) {
        self.failing_parts.lock().unwrap_or_else(PoisonError::into_inner).clear();
    }
    /// Every later delete of `object` errors and leaves it in place.
    pub fn fail_deletes_for(&self, object: &ObjectRef) {
        self.failing_deletes.lock().unwrap_or_else(PoisonError::into_inner).insert(object.clone());
    }
    /// Every later `list_uploads` errors, as it does for a role without s3:ListBucketMultipartUploads.
    pub fn fail_upload_listing(&self) {
        self.failing_upload_listing.store(true, Ordering::Relaxed);
    }
    /// Completing `object` stores it one byte short, as a corrupted upload would.
    pub fn truncate_on_complete(&self, object: ObjectRef) {
        *self.truncated.lock().unwrap_or_else(PoisonError::into_inner) = Some(object);
    }
    fn count_get(&self, object: &ObjectRef) -> Result<()> {
        self.range_gets.fetch_add(1, Ordering::Relaxed);
        if self.failing_gets.lock().unwrap_or_else(PoisonError::into_inner).contains(object) {
            bail!("injected GET failure for {}", object.url());
        }
        Ok(())
    }
    fn read_range(&self, object: &ObjectRef, range: Range<u64>) -> Result<Bytes> {
        let bytes = self.object(object).with_context(|| format!("NoSuchKey {}", object.url()))?;
        if range.end > bytes.len() as u64 || range.start > range.end {
            bail!("range {range:?} outside {} ({} bytes)", object.url(), bytes.len());
        }
        Ok(bytes.slice(range.start as usize..range.end as usize))
    }
    fn store_part(&self, upload_id: &str, part_number: i32, bytes: Bytes) -> Result<String> {
        if self.failing_parts.lock().unwrap_or_else(PoisonError::into_inner).contains(&part_number) {
            bail!("injected failure");
        }
        if !(1..=10_000).contains(&part_number) || bytes.len() as u64 > 5 * GIB {
            bail!("part {part_number} of {} bytes breaks S3's limits", bytes.len());
        }
        let etag = format!("\"{part_number}-{}\"", bytes.len());
        let mut uploads = self.uploads.lock().unwrap_or_else(PoisonError::into_inner);
        let (_, parts) = uploads.get_mut(upload_id).context("NoSuchUpload")?;
        parts.insert(part_number, bytes);
        Ok(etag)
    }
}

impl ObjectStore for MemoryStore {
    fn head(&self, object: &ObjectRef) -> Result<Option<u64>> {
        Ok(self.object(object).map(|bytes| bytes.len() as u64))
    }
    fn head_metadata(&self, object: &ObjectRef) -> Result<Option<ObjectMetadata>> {
        Ok(self.objects.lock().unwrap_or_else(PoisonError::into_inner).get(object).map(|stored| ObjectMetadata {
            length: stored.bytes.len() as u64,
            etag: stored.etag.clone(),
            storage_class: stored.storage_class.clone(),
            archive_status: stored.archive_status.clone(),
            restore: stored.restore.clone(),
        }))
    }
    fn get_range(&self, object: &ObjectRef, range: Range<u64>) -> Result<Bytes> {
        self.count_get(object)?;
        self.read_range(object, range)
    }
    fn get_range_matching(&self, object: &ObjectRef, range: Range<u64>, etag: &str) -> Result<Bytes> {
        self.count_get(object)?;
        let current = self.head_metadata(object)?.with_context(|| format!("NoSuchKey {}", object.url()))?.etag;
        if current != etag {
            bail!("precondition failed: {} no longer has ETag {etag}", object.url());
        }
        self.read_range(object, range)
    }
    fn create_upload(&self, object: &ObjectRef) -> Result<String> {
        self.write_calls.fetch_add(1, Ordering::Relaxed);
        self.uploads_created.fetch_add(1, Ordering::Relaxed);
        let id = format!("upload-{}", self.next_upload.fetch_add(1, Ordering::Relaxed));
        self.uploads.lock().unwrap_or_else(PoisonError::into_inner).insert(id.clone(), (object.clone(), BTreeMap::new()));
        Ok(id)
    }
    fn upload_part(&self, _object: &ObjectRef, upload_id: &str, part_number: i32, body: Bytes) -> Result<String> {
        self.write_calls.fetch_add(1, Ordering::Relaxed);
        self.store_part(upload_id, part_number, body)
    }
    fn upload_part_copy(
        &self,
        _object: &ObjectRef,
        upload_id: &str,
        part_number: i32,
        source: &ObjectRef,
        range: Range<u64>,
    ) -> Result<String> {
        self.write_calls.fetch_add(1, Ordering::Relaxed);
        self.copy_parts.fetch_add(1, Ordering::Relaxed);
        let bytes = self.read_range(source, range)?;
        self.store_part(upload_id, part_number, bytes)
    }
    fn complete_upload(&self, object: &ObjectRef, upload_id: &str, parts: &[(i32, String)]) -> Result<()> {
        self.write_calls.fetch_add(1, Ordering::Relaxed);
        let (target, stored) = self
            .uploads
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .remove(upload_id)
            .context("NoSuchUpload")?;
        if target != *object || parts.len() != stored.len() || parts.len() > 10_000 {
            bail!("parts listed do not match the upload");
        }
        let mut body = Vec::new();
        for (index, ((number, etag), (stored_number, bytes))) in parts.iter().zip(&stored).enumerate() {
            if number != stored_number || *etag != format!("\"{number}-{}\"", bytes.len()) {
                bail!("part {number} does not match what was uploaded");
            }
            if index + 1 < parts.len() && (bytes.len() as u64) < self.min_part {
                bail!("EntityTooSmall: part {number} is {} bytes", bytes.len());
            }
            body.extend_from_slice(bytes);
        }
        if self.truncated.lock().unwrap_or_else(PoisonError::into_inner).as_ref() == Some(object) {
            body.pop();
        }
        self.store_object(object.clone(), Bytes::from(body));
        Ok(())
    }
    fn abort_upload(&self, _object: &ObjectRef, upload_id: &str) -> Result<()> {
        self.write_calls.fetch_add(1, Ordering::Relaxed);
        self.uploads.lock().unwrap_or_else(PoisonError::into_inner).remove(upload_id);
        Ok(())
    }
    fn list_uploads(&self, prefix: &ObjectRef) -> Result<Vec<(ObjectRef, String)>> {
        if self.failing_upload_listing.load(Ordering::Relaxed) {
            bail!("AccessDenied: injected listing failure for {}", prefix.url());
        }
        let mut open: Vec<(ObjectRef, String)> = self
            .uploads
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .iter()
            .filter(|(_, (object, _))| object.bucket == prefix.bucket && object.key.starts_with(&prefix.key))
            .map(|(upload_id, (object, _))| (object.clone(), upload_id.clone()))
            .collect();
        open.sort_by(|left, right| (&left.0.key, &left.1).cmp(&(&right.0.key, &right.1)));
        Ok(open)
    }
    fn copy_object(&self, source: &ObjectRef, destination: &ObjectRef) -> Result<()> {
        self.write_calls.fetch_add(1, Ordering::Relaxed);
        let bytes = self.object(source).with_context(|| format!("NoSuchKey {}", source.url()))?;
        self.store_object(destination.clone(), bytes);
        Ok(())
    }
    fn delete(&self, object: &ObjectRef) -> Result<()> {
        self.write_calls.fetch_add(1, Ordering::Relaxed);
        if self.failing_deletes.lock().unwrap_or_else(PoisonError::into_inner).contains(object) {
            bail!("injected delete failure for {}", object.url());
        }
        self.objects.lock().unwrap_or_else(PoisonError::into_inner).remove(object);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn object() -> ObjectRef {
        ObjectRef { bucket: "bucket".into(), key: "store/a.parquet".into() }
    }

    fn metadata(storage_class: Option<&str>, archive_status: Option<&str>, restore: Option<&str>) -> ObjectMetadata {
        ObjectMetadata {
            length: 1,
            etag: "etag".into(),
            storage_class: storage_class.map(str::to_string),
            archive_status: archive_status.map(str::to_string),
            restore: restore.map(str::to_string),
        }
    }

    #[test]
    fn etag_changes_when_an_object_is_replaced() {
        let store = MemoryStore::new(100);
        store.put(object(), Bytes::from_static(b"same"));
        let first = store.head_metadata(&object()).expect("head").expect("present").etag;
        store.put(object(), Bytes::from_static(b"same"));
        let second = store.head_metadata(&object()).expect("head").expect("present").etag;
        assert_ne!(first, second);
    }

    #[test]
    fn a_get_with_a_stale_etag_fails() {
        let store = MemoryStore::new(100);
        store.put(object(), Bytes::from_static(b"abcdef"));
        let stale = store.head_metadata(&object()).expect("head").expect("present").etag;
        assert_eq!(store.get_range_matching(&object(), 1..3, &stale).expect("fresh").as_ref(), b"bc");
        store.put(object(), Bytes::from_static(b"uvwxyz"));
        let error = store.get_range_matching(&object(), 1..3, &stale).expect_err("stale");
        let message = format!("{error:#}");
        assert!(message.contains("precondition") && message.contains(&object().url()), "{message}");
    }

    #[test]
    fn archived_objects_are_not_readable() {
        let source = object();
        assert!(metadata(Some("DEEP_ARCHIVE"), None, None).ensure_readable(&source).is_err());
        assert!(metadata(Some("INTELLIGENT_TIERING"), Some("ARCHIVE_ACCESS"), None).ensure_readable(&source).is_err());
        let restored = r#"ongoing-request="false", expiry-date="Fri, 21 Dec 2012 00:00:00 GMT""#;
        assert!(metadata(Some("DEEP_ARCHIVE"), None, Some(restored)).ensure_readable(&source).is_ok());
        assert!(metadata(Some("DEEP_ARCHIVE"), None, Some(r#"ongoing-request="true""#)).ensure_readable(&source).is_err());
        assert!(metadata(None, None, None).ensure_readable(&source).is_ok());
        let message = format!("{:#}", metadata(Some("GLACIER"), None, None).ensure_readable(&source).expect_err("glacier"));
        assert!(message.contains(&source.url()) && message.contains("GLACIER"), "{message}");
    }

    #[test]
    fn archive_state_set_on_the_store_reaches_head_metadata() {
        let store = MemoryStore::new(100);
        store.put(object(), Bytes::from_static(b"x"));
        store.set_archive(&object(), Some("DEEP_ARCHIVE"), None, None);
        let found = store.head_metadata(&object()).expect("head").expect("present");
        assert_eq!(found.storage_class.as_deref(), Some("DEEP_ARCHIVE"));
        assert!(found.ensure_readable(&object()).is_err());
    }

    #[test]
    fn head_metadata_of_a_missing_object_is_none() {
        let store = MemoryStore::new(100);
        assert!(store.head_metadata(&object()).expect("head").is_none());
    }

    #[test]
    fn open_uploads_are_listed_by_key_prefix_until_completed_or_aborted() {
        let store = MemoryStore::new(1);
        let output = ObjectRef { bucket: "bucket".into(), key: "run/chr21.vcf.gz".into() };
        let index = ObjectRef { bucket: "bucket".into(), key: "run/chr21.vcf.gz.csi".into() };
        let elsewhere = ObjectRef { bucket: "other".into(), key: "run/chr21.vcf.gz".into() };
        let sibling = ObjectRef { bucket: "bucket".into(), key: "run/chr22.vcf.gz".into() };
        let output_id = store.create_upload(&output).expect("create");
        let index_id = store.create_upload(&index).expect("create");
        store.create_upload(&elsewhere).expect("create");
        store.create_upload(&sibling).expect("create");
        let listed = store.list_uploads(&output).expect("list");
        assert_eq!(listed, vec![(output.clone(), output_id.clone()), (index.clone(), index_id.clone())]);

        store.abort_upload(&index, &index_id).expect("abort");
        let etag = store.upload_part(&output, &output_id, 1, Bytes::from_static(b"x")).expect("part");
        store.complete_upload(&output, &output_id, &[(1, etag)]).expect("complete");
        assert!(store.list_uploads(&output).expect("list").is_empty());
        assert_eq!(store.writes(), 7, "listing is not a write");

        store.fail_upload_listing();
        let error = format!("{:#}", store.list_uploads(&output).expect_err("listing fails"));
        assert!(error.contains("AccessDenied"), "{error}");
    }

    #[test]
    fn writes_count_every_mutation_until_reset_and_gets_can_be_failed() {
        let store = MemoryStore::new(100);
        let other = ObjectRef { bucket: "bucket".into(), key: "store/b.parquet".into() };
        store.put(object(), Bytes::from_static(b"x"));
        store.copy_object(&object(), &other).expect("copy");
        store.delete(&other).expect("delete");
        assert_eq!(store.writes(), 3);
        let id = store.create_upload(&other).expect("create");
        store.abort_upload(&other, &id).expect("abort");
        assert_eq!(store.writes(), 5);
        store.get_range(&object(), 0..1).expect("get");
        assert_eq!(store.writes(), 5);
        store.reset_counters();
        assert_eq!((store.writes(), store.range_gets()), (0, 0));
        store.fail_gets_for(&object());
        assert!(store.get_range(&object(), 0..1).is_err());
        let etag = store.head_metadata(&object()).expect("head").expect("present").etag;
        assert!(store.get_range_matching(&object(), 0..1, &etag).is_err());
        assert!(store.head_metadata(&object()).is_ok());
    }
}
