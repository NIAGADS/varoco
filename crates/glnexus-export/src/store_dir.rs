//! The store an export reads: a local run directory, or an `s3://` prefix holding the same files.

use anyhow::{bail, Context, Result};
use bytes::Bytes;
use parquet::file::reader::{ChunkReader, Length};
use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};
use varoco_s3::{AwsStore, ObjectRef, ObjectStore, ReadOnlyStore, S3ParquetFile};

/// Every store file an S3 export opens, so `--store-etags` can name only these.
pub const S3_STORE_FILES: [&str; 4] =
    ["genotypes_columnar.parquet", "unified_sites.parquet", "sample_map.parquet", "format_fields.parquet"];

/// Whether an `--input-dir` value names an S3 prefix rather than a local directory.
pub fn is_s3_url(input: &str) -> bool {
    input.starts_with("s3://")
}

/// Where the store files live. An S3 store is read through a handle with no write method, and
/// every object is pinned to one ETag for the whole process.
pub enum StoreDir {
    Local(PathBuf),
    S3 {
        store: ReadOnlyStore,
        prefix: ObjectRef,
        /// `--store-etags`: the ETag a named object must have, so every shard of a run reads one version.
        expected_etags: HashMap<String, String>,
        /// The ETag each object had when this process first opened it.
        pinned_etags: Mutex<HashMap<String, String>>,
    },
}

fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

impl StoreDir {
    /// `s3://bucket/prefix` reads through the standard AWS credential chain; anything else is a local path.
    pub fn parse(input: &str) -> Result<StoreDir> {
        if !is_s3_url(input) {
            return Ok(StoreDir::local(input));
        }
        let prefix = ObjectRef::parse(input)?;
        let store = AwsStore::new().with_context(|| format!("connecting to S3 for {input}"))?;
        Ok(StoreDir::s3(Arc::new(store), prefix))
    }

    pub fn local(path: impl Into<PathBuf>) -> StoreDir {
        StoreDir::Local(path.into())
    }

    pub fn s3(store: Arc<dyn ObjectStore>, prefix: ObjectRef) -> StoreDir {
        StoreDir::S3 {
            store: ReadOnlyStore::new(store),
            prefix,
            expected_etags: HashMap::new(),
            pinned_etags: Mutex::default(),
        }
    }

    /// A local store has no ETags and is returned unchanged; `main` rejects `--store-etags` for one.
    pub fn with_expected_etags(self, etags: HashMap<String, String>) -> StoreDir {
        match self {
            StoreDir::S3 { store, prefix, pinned_etags, .. } => {
                StoreDir::S3 { store, prefix, expected_etags: etags, pinned_etags }
            }
            local @ StoreDir::Local(_) => local,
        }
    }

    /// A fresh handle on every call: an S3 file prefetches for one sequential reader, so two
    /// readers must never share one.
    pub fn open(&self, name: &str) -> Result<StoreFile> {
        match self {
            StoreDir::Local(dir) => {
                let path = dir.join(name);
                let file = std::fs::File::open(&path).with_context(|| format!("opening {}", path.display()))?;
                Ok(StoreFile::Local(file))
            }
            StoreDir::S3 { store, prefix, expected_etags, pinned_etags } => {
                let object = prefix.child(name);
                let expected = match expected_etags.get(name) {
                    Some(etag) => Some(etag.clone()),
                    None => lock(pinned_etags).get(name).cloned(),
                };
                let file = S3ParquetFile::open(store.clone(), object.clone(), expected.as_deref())
                    .with_context(|| format!("opening {}", object.url()))?;
                // Two first opens can race; both must still have read the same version.
                let mut pinned = lock(pinned_etags);
                let first = pinned.entry(name.to_string()).or_insert_with(|| file.etag().to_string());
                if first.as_str() != file.etag() {
                    bail!(
                        "{} has ETag {} but this export first read it at ETag {first}: the object was replaced",
                        object.url(),
                        file.etag()
                    );
                }
                Ok(StoreFile::S3(file))
            }
        }
    }

    pub fn exists(&self, name: &str) -> Result<bool> {
        match self {
            StoreDir::Local(dir) => {
                let path = dir.join(name);
                path.try_exists().with_context(|| format!("checking for {}", path.display()))
            }
            StoreDir::S3 { store, prefix, .. } => {
                let object = prefix.child(name);
                let metadata = store.head_metadata(&object).with_context(|| format!("HEAD {}", object.url()))?;
                Ok(metadata.is_some())
            }
        }
    }

    pub fn is_remote(&self) -> bool {
        matches!(self, StoreDir::S3 { .. })
    }

    pub fn local_path(&self) -> Result<&Path> {
        match self {
            StoreDir::Local(dir) => Ok(dir),
            StoreDir::S3 { prefix, .. } => {
                bail!("{} is an S3 prefix, but this export reads only a local store directory", prefix.url())
            }
        }
    }

    /// The directory or `s3://` URL, for messages.
    pub fn describe(&self) -> String {
        match self {
            StoreDir::Local(dir) => dir.display().to_string(),
            StoreDir::S3 { prefix, .. } => prefix.url(),
        }
    }
}

/// One opened store file, readable by the Parquet reader whichever store it came from.
pub enum StoreFile {
    Local(std::fs::File),
    S3(S3ParquetFile),
}

impl Length for StoreFile {
    fn len(&self) -> u64 {
        match self {
            StoreFile::Local(file) => Length::len(file),
            StoreFile::S3(file) => Length::len(file),
        }
    }
}

impl ChunkReader for StoreFile {
    type T = Box<dyn Read + Send>;

    fn get_read(&self, start: u64) -> parquet::errors::Result<Self::T> {
        Ok(match self {
            StoreFile::Local(file) => Box::new(file.get_read(start)?),
            StoreFile::S3(file) => Box::new(file.get_read(start)?),
        })
    }

    fn get_bytes(&self, start: u64, length: usize) -> parquet::errors::Result<Bytes> {
        match self {
            StoreFile::Local(file) => file.get_bytes(start, length),
            StoreFile::S3(file) => file.get_bytes(start, length),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrow::array::{Int32Array, RecordBatch};
    use arrow::datatypes::{DataType, Field, Schema};
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
    use parquet::arrow::ArrowWriter;
    use varoco_s3::{MemoryStore, MIB};

    fn parquet_bytes(values: &[i32]) -> Bytes {
        let schema = Arc::new(Schema::new(vec![Field::new("value", DataType::Int32, false)]));
        let batch = RecordBatch::try_new(schema.clone(), vec![Arc::new(Int32Array::from(values.to_vec()))]).unwrap();
        let mut buffer = Vec::new();
        let mut writer = ArrowWriter::try_new(&mut buffer, schema, None).unwrap();
        writer.write(&batch).unwrap();
        writer.close().unwrap();
        Bytes::from(buffer)
    }

    fn read_values(file: StoreFile) -> Vec<i32> {
        ParquetRecordBatchReaderBuilder::try_new(file)
            .unwrap()
            .build()
            .unwrap()
            .flat_map(|batch| {
                let batch = batch.unwrap();
                batch.column(0).as_any().downcast_ref::<Int32Array>().unwrap().values().to_vec()
            })
            .collect()
    }

    fn open_error(store: &StoreDir, name: &str) -> String {
        match store.open(name) {
            Ok(_) => panic!("{name} opened"),
            Err(error) => format!("{error:#}"),
        }
    }

    fn memory_store() -> (Arc<MemoryStore>, ObjectRef) {
        (Arc::new(MemoryStore::new(5 * MIB)), ObjectRef::parse("s3://bucket/run/chr21/").unwrap())
    }

    #[test]
    fn local_store_opens_reads_and_checks_files() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("values.parquet"), parquet_bytes(&[1, 2, 3])).unwrap();
        let store = StoreDir::local(dir.path());
        assert!(!store.is_remote());
        assert_eq!(store.local_path().unwrap(), dir.path());
        assert_eq!(store.describe(), dir.path().display().to_string());
        assert!(store.exists("values.parquet").unwrap());
        assert!(!store.exists("missing.parquet").unwrap());
        assert_eq!(read_values(store.open("values.parquet").unwrap()), vec![1, 2, 3]);
        let error = open_error(&store, "missing.parquet");
        assert!(error.contains(&dir.path().join("missing.parquet").display().to_string()), "{error}");
    }

    #[test]
    fn parse_keeps_a_local_path_local() {
        let store = StoreDir::parse("run_out/chr21").unwrap();
        assert_eq!(store.local_path().unwrap(), Path::new("run_out/chr21"));
        assert!(is_s3_url("s3://bucket/prefix"));
        assert!(!is_s3_url("run_out/s3://bucket"));
    }

    #[test]
    fn s3_store_reads_under_its_prefix_and_has_no_local_path() {
        let (memory, prefix) = memory_store();
        memory.put(prefix.child("values.parquet"), parquet_bytes(&[4, 5]));
        let store = StoreDir::s3(memory.clone(), prefix);
        assert!(store.is_remote());
        assert_eq!(store.describe(), "s3://bucket/run/chr21");
        let error = format!("{:#}", store.local_path().unwrap_err());
        assert!(error.contains("s3://bucket/run/chr21"), "{error}");
        assert!(store.exists("values.parquet").unwrap());
        assert!(!store.exists("missing.parquet").unwrap());
        assert_eq!(read_values(store.open("values.parquet").unwrap()), vec![4, 5]);
        let error = open_error(&store, "missing.parquet");
        assert!(error.contains("s3://bucket/run/chr21/missing.parquet"), "{error}");
        assert_eq!(memory.writes(), 1, "only the fixture's put");
    }

    #[test]
    fn s3_store_pins_each_object_to_its_first_etag() {
        let (memory, prefix) = memory_store();
        let object = prefix.child("values.parquet");
        memory.put(object.clone(), parquet_bytes(&[1]));
        let store = StoreDir::s3(memory.clone(), prefix);
        assert_eq!(read_values(store.open("values.parquet").unwrap()), vec![1]);
        // Identical bytes under a new ETag: a later open must still refuse the new version.
        memory.put(object, parquet_bytes(&[1]));
        let error = open_error(&store, "values.parquet");
        assert!(error.contains("values.parquet") && error.contains("replaced"), "{error}");
    }

    #[test]
    fn s3_expected_etags_are_checked_on_the_first_open() {
        let (memory, prefix) = memory_store();
        let object = prefix.child("values.parquet");
        memory.put(object.clone(), parquet_bytes(&[7]));
        let current = memory.head_metadata(&object).unwrap().unwrap().etag;

        let stale = StoreDir::s3(memory.clone(), prefix.clone())
            .with_expected_etags(HashMap::from([("values.parquet".to_string(), "etag-old".to_string())]));
        let error = open_error(&stale, "values.parquet");
        assert!(error.contains("etag-old") && error.contains(&current), "{error}");

        let pinned = StoreDir::s3(memory.clone(), prefix)
            .with_expected_etags(HashMap::from([("values.parquet".to_string(), current)]));
        assert_eq!(read_values(pinned.open("values.parquet").unwrap()), vec![7]);
    }
}
