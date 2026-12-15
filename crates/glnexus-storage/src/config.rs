//! Storage configuration and instrumentation.

use parquet::basic::Compression;
use std::fmt;
use std::time::{Duration, Instant};

/// Compression codec for Parquet files.
#[derive(Debug, Clone, Copy, Default)]
pub enum CompressionCodec {
    /// No compression (fastest write, largest files)
    Uncompressed,
    /// Snappy compression (fast, moderate compression)
    Snappy,
    /// LZ4 compression (very fast decompression, moderate compression)
    Lz4,
    /// ZSTD compression (best compression, slower)
    #[default]
    Zstd,
    /// ZSTD with custom compression level (1-22, default 3)
    ZstdLevel(i32),
}

impl CompressionCodec {
    /// Convert to parquet Compression type
    pub fn to_parquet(&self) -> Compression {
        match self {
            Self::Uncompressed => Compression::UNCOMPRESSED,
            Self::Snappy => Compression::SNAPPY,
            Self::Lz4 => Compression::LZ4,
            Self::Zstd => Compression::ZSTD(Default::default()),
            Self::ZstdLevel(level) => {
                use parquet::basic::ZstdLevel;
                Compression::ZSTD(ZstdLevel::try_new(*level).unwrap_or_default())
            }
        }
    }

    /// Codec name for display
    pub fn name(&self) -> &'static str {
        match self {
            Self::Uncompressed => "uncompressed",
            Self::Snappy => "snappy",
            Self::Lz4 => "lz4",
            Self::Zstd | Self::ZstdLevel(_) => "zstd",
        }
    }
}

impl fmt::Display for CompressionCodec {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ZstdLevel(level) => write!(f, "zstd(level={})", level),
            other => write!(f, "{}", other.name()),
        }
    }
}

/// Storage configuration options.
#[derive(Debug, Clone)]
pub struct StorageConfig {
    /// Compression codec to use for Parquet files
    pub compression: CompressionCodec,
    /// Row group size (number of rows per row group)
    pub row_group_size: usize,
    /// Enable dictionary encoding for string columns
    pub dictionary_enabled: bool,
    /// Data page size in bytes
    pub data_page_size: usize,
}

impl Default for StorageConfig {
    fn default() -> Self {
        Self {
            compression: CompressionCodec::Zstd,
            row_group_size: 1_000_000, // 1M rows per row group
            dictionary_enabled: true,
            data_page_size: 1024 * 1024, // 1MB pages
        }
    }
}

/// Instrumentation metrics for storage operations.
#[derive(Debug, Clone, Default)]
pub struct StorageMetrics {
    /// Number of write operations
    pub writes: u64,
    /// Number of read operations
    pub reads: u64,
    /// Total bytes written (uncompressed)
    pub bytes_written_uncompressed: u64,
    /// Total bytes written (compressed, on disk)
    pub bytes_written_compressed: u64,
    /// Total bytes read
    pub bytes_read: u64,
    /// Total write duration
    pub write_duration: Duration,
    /// Total read duration
    pub read_duration: Duration,
    /// Number of rows written
    pub rows_written: u64,
    /// Number of rows read
    pub rows_read: u64,
}

impl StorageMetrics {
    /// Create new empty metrics
    pub fn new() -> Self {
        Self::default()
    }

    /// Record a write operation
    pub fn record_write(
        &mut self,
        rows: u64,
        uncompressed_bytes: u64,
        compressed_bytes: u64,
        duration: Duration,
    ) {
        self.writes += 1;
        self.rows_written += rows;
        self.bytes_written_uncompressed += uncompressed_bytes;
        self.bytes_written_compressed += compressed_bytes;
        self.write_duration += duration;
    }

    /// Calculate compression ratio (uncompressed / compressed)
    pub fn compression_ratio(&self) -> f64 {
        if self.bytes_written_compressed == 0 {
            1.0
        } else {
            self.bytes_written_uncompressed as f64 / self.bytes_written_compressed as f64
        }
    }

    /// Calculate average write throughput in MB/s
    pub fn write_throughput_mbps(&self) -> f64 {
        let secs = self.write_duration.as_secs_f64();
        if secs == 0.0 {
            0.0
        } else {
            (self.bytes_written_uncompressed as f64 / (1024.0 * 1024.0)) / secs
        }
    }

    /// Calculate average read throughput in MB/s
    pub fn read_throughput_mbps(&self) -> f64 {
        let secs = self.read_duration.as_secs_f64();
        if secs == 0.0 {
            0.0
        } else {
            (self.bytes_read as f64 / (1024.0 * 1024.0)) / secs
        }
    }

    /// Merge metrics from another instance
    pub fn merge(&mut self, other: &Self) {
        self.writes += other.writes;
        self.reads += other.reads;
        self.bytes_written_uncompressed += other.bytes_written_uncompressed;
        self.bytes_written_compressed += other.bytes_written_compressed;
        self.bytes_read += other.bytes_read;
        self.write_duration += other.write_duration;
        self.read_duration += other.read_duration;
        self.rows_written += other.rows_written;
        self.rows_read += other.rows_read;
    }
}

impl fmt::Display for StorageMetrics {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "Storage Metrics:")?;
        writeln!(f, "  Writes: {} ({} rows)", self.writes, self.rows_written)?;
        writeln!(f, "  Reads: {} ({} rows)", self.reads, self.rows_read)?;
        writeln!(
            f,
            "  Bytes written: {} -> {} (ratio: {:.2}x)",
            human_bytes(self.bytes_written_uncompressed),
            human_bytes(self.bytes_written_compressed),
            self.compression_ratio()
        )?;
        writeln!(f, "  Bytes read: {}", human_bytes(self.bytes_read))?;
        writeln!(
            f,
            "  Write throughput: {:.1} MB/s",
            self.write_throughput_mbps()
        )?;
        writeln!(
            f,
            "  Read throughput: {:.1} MB/s",
            self.read_throughput_mbps()
        )
    }
}

/// Timer for measuring operation duration
pub struct Timer {
    start: Instant,
}

impl Timer {
    pub fn start() -> Self {
        Self {
            start: Instant::now(),
        }
    }

    pub fn elapsed(&self) -> Duration {
        self.start.elapsed()
    }
}

/// Format bytes as human-readable string
fn human_bytes(bytes: u64) -> String {
    const KB: u64 = 1024;
    const MB: u64 = KB * 1024;
    const GB: u64 = MB * 1024;

    if bytes >= GB {
        format!("{:.2} GB", bytes as f64 / GB as f64)
    } else if bytes >= MB {
        format!("{:.2} MB", bytes as f64 / MB as f64)
    } else if bytes >= KB {
        format!("{:.2} KB", bytes as f64 / KB as f64)
    } else {
        format!("{} B", bytes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_compression_codec_display() {
        assert_eq!(CompressionCodec::Zstd.to_string(), "zstd");
        assert_eq!(CompressionCodec::Lz4.to_string(), "lz4");
        assert_eq!(CompressionCodec::ZstdLevel(19).to_string(), "zstd(level=19)");
    }

    #[test]
    fn test_metrics_compression_ratio() {
        let mut metrics = StorageMetrics::new();
        metrics.bytes_written_uncompressed = 1000;
        metrics.bytes_written_compressed = 250;
        assert!((metrics.compression_ratio() - 4.0).abs() < 0.001);
    }

    #[test]
    fn test_human_bytes() {
        assert_eq!(human_bytes(500), "500 B");
        assert_eq!(human_bytes(1536), "1.50 KB");
        assert_eq!(human_bytes(1_500_000), "1.43 MB");
        assert_eq!(human_bytes(2_500_000_000), "2.33 GB");
    }
}
