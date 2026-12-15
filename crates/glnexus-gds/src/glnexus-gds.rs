//! Pure-Rust writer for the CoreArray GDS format (SeqArray v1.0).

mod corearray;
mod lz4ra;
pub mod seqarray;

pub use corearray::{GdsFile, FolderNode, LeafNode, Child, Storage, Attr, AttrValue, Codec, LeafData,
    PreEncodedStats, StreamedWriter, int32_data, str8_data, uint8_data, int16_data, float32_data,
    bit2_data, bit1_data};
pub use seqarray::{FormatFieldSource, FormatOutputs, FormatSpill, GdsCall, GdsSiteMeta,
    GenotypePass, GenotypeSource, encode_genotype_layers, write_seqarray};
