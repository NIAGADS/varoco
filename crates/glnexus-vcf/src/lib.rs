//! VCF/gVCF reading with indexed region queries.

mod reader;
mod record;
mod remote;

pub use reader::{IndexedVcfReader, RegionRecords, VcfReaderPool};
pub use record::{
    calculate_aq, determine_zygosity, extract_allele_info, extract_allele_info_filtered,
    extract_ref_block_info,
    genotype_count_to_allele_count, genotype_to_index, index_to_genotype, is_hom_ref,
    is_reference_block, GenotypeData, RefBlockInfo, VcfRecord,
};
