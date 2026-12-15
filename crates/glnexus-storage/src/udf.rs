//! DataFusion User-Defined Functions for genotype analysis.
//!
//! These UDFs operate on the columnar genotype format (FixedSizeList<u16>)
//! and enable efficient vectorized queries.
//!
//! # Example Usage with DataFusion SQL
//!
//! ```sql
//! -- Count heterozygous samples per site
//! SELECT chrom_id, start, count_het(gt) as het_count
//! FROM genotypes;
//!
//! -- Calculate allele frequency for ALT allele 1
//! SELECT chrom_id, start, allele_frequency(gt, 1) as af
//! FROM genotypes;
//!
//! -- Find sites where sample 42 is heterozygous
//! SELECT * FROM genotypes
//! WHERE is_het_at(gt, 42);
//! ```

use arrow::array::{
    Array, AsArray, BooleanArray, FixedSizeListArray, Float64Array, UInt16Array, UInt32Array,
};
use arrow::datatypes::DataType;
use datafusion::common::Result as DFResult;
use datafusion::logical_expr::{
    ColumnarValue, ScalarFunctionArgs, ScalarUDF, ScalarUDFImpl, Signature, Volatility,
};
use std::sync::Arc;

use crate::schema::{gt_packed};

// =============================================================================
// SCALAR UDFs - Operate on individual values or arrays
// =============================================================================

/// Count heterozygous genotypes in a GT array
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct CountHetUDF {
    signature: Signature,
}

impl CountHetUDF {
    pub fn new() -> Self {
        Self {
            signature: Signature::any(1, Volatility::Immutable),
        }
    }

    pub fn udf() -> ScalarUDF {
        ScalarUDF::from(Self::new())
    }
}

impl Default for CountHetUDF {
    fn default() -> Self {
        Self::new()
    }
}

impl ScalarUDFImpl for CountHetUDF {
    fn name(&self) -> &str {
        "count_het"
    }

    fn signature(&self) -> &Signature {
        &self.signature
    }

    fn return_type(&self, _arg_types: &[DataType]) -> DFResult<DataType> {
        Ok(DataType::UInt32)
    }

    fn invoke_with_args(&self, args: ScalarFunctionArgs) -> DFResult<ColumnarValue> {
        let array = match &args.args[0] {
            ColumnarValue::Array(arr) => arr.clone(),
            ColumnarValue::Scalar(s) => s.to_array()?,
        };

        let list_array = array
            .as_any()
            .downcast_ref::<FixedSizeListArray>()
            .expect("Expected FixedSizeListArray");

        let mut counts = Vec::with_capacity(list_array.len());

        for i in 0..list_array.len() {
            if list_array.is_null(i) {
                counts.push(0u32);
                continue;
            }

            let gt_array = list_array.value(i);
            let gt_values = gt_array
                .as_any()
                .downcast_ref::<UInt16Array>()
                .expect("Expected UInt16Array for GT values");

            let het_count: u32 = gt_values
                .iter()
                .filter(|gt| gt.map(gt_packed::is_het).unwrap_or(false))
                .count() as u32;

            counts.push(het_count);
        }

        Ok(ColumnarValue::Array(Arc::new(UInt32Array::from(counts))))
    }
}

/// Count homozygous alt genotypes in a GT array
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct CountHomAltUDF {
    signature: Signature,
}

impl CountHomAltUDF {
    pub fn new() -> Self {
        Self {
            signature: Signature::any(1, Volatility::Immutable),
        }
    }

    pub fn udf() -> ScalarUDF {
        ScalarUDF::from(Self::new())
    }
}

impl Default for CountHomAltUDF {
    fn default() -> Self {
        Self::new()
    }
}

impl ScalarUDFImpl for CountHomAltUDF {
    fn name(&self) -> &str {
        "count_hom_alt"
    }

    fn signature(&self) -> &Signature {
        &self.signature
    }

    fn return_type(&self, _arg_types: &[DataType]) -> DFResult<DataType> {
        Ok(DataType::UInt32)
    }

    fn invoke_with_args(&self, args: ScalarFunctionArgs) -> DFResult<ColumnarValue> {
        let array = match &args.args[0] {
            ColumnarValue::Array(arr) => arr.clone(),
            ColumnarValue::Scalar(s) => s.to_array()?,
        };

        let list_array = array
            .as_any()
            .downcast_ref::<FixedSizeListArray>()
            .expect("Expected FixedSizeListArray");

        let mut counts = Vec::with_capacity(list_array.len());

        for i in 0..list_array.len() {
            if list_array.is_null(i) {
                counts.push(0u32);
                continue;
            }

            let gt_array = list_array.value(i);
            let gt_values = gt_array
                .as_any()
                .downcast_ref::<UInt16Array>()
                .expect("Expected UInt16Array for GT values");

            let count: u32 = gt_values
                .iter()
                .filter(|gt| gt.map(gt_packed::is_hom_alt).unwrap_or(false))
                .count() as u32;

            counts.push(count);
        }

        Ok(ColumnarValue::Array(Arc::new(UInt32Array::from(counts))))
    }
}

/// Count missing genotypes (./.) in a GT array
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct CountMissingUDF {
    signature: Signature,
}

impl CountMissingUDF {
    pub fn new() -> Self {
        Self {
            signature: Signature::any(1, Volatility::Immutable),
        }
    }

    pub fn udf() -> ScalarUDF {
        ScalarUDF::from(Self::new())
    }
}

impl Default for CountMissingUDF {
    fn default() -> Self {
        Self::new()
    }
}

impl ScalarUDFImpl for CountMissingUDF {
    fn name(&self) -> &str {
        "count_missing"
    }

    fn signature(&self) -> &Signature {
        &self.signature
    }

    fn return_type(&self, _arg_types: &[DataType]) -> DFResult<DataType> {
        Ok(DataType::UInt32)
    }

    fn invoke_with_args(&self, args: ScalarFunctionArgs) -> DFResult<ColumnarValue> {
        let array = match &args.args[0] {
            ColumnarValue::Array(arr) => arr.clone(),
            ColumnarValue::Scalar(s) => s.to_array()?,
        };

        let list_array = array
            .as_any()
            .downcast_ref::<FixedSizeListArray>()
            .expect("Expected FixedSizeListArray");

        let mut counts = Vec::with_capacity(list_array.len());

        for i in 0..list_array.len() {
            if list_array.is_null(i) {
                counts.push(0u32);
                continue;
            }

            let gt_array = list_array.value(i);
            let gt_values = gt_array
                .as_any()
                .downcast_ref::<UInt16Array>()
                .expect("Expected UInt16Array for GT values");

            let count: u32 = gt_values
                .iter()
                .filter(|gt| gt.map(gt_packed::has_missing).unwrap_or(true))
                .count() as u32;

            counts.push(count);
        }

        Ok(ColumnarValue::Array(Arc::new(UInt32Array::from(counts))))
    }
}

/// Calculate allele frequency for a specific allele
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct AlleleFrequencyUDF {
    signature: Signature,
}

impl AlleleFrequencyUDF {
    pub fn new() -> Self {
        Self {
            // Takes (gt_array, allele_index)
            signature: Signature::any(2, Volatility::Immutable),
        }
    }

    pub fn udf() -> ScalarUDF {
        ScalarUDF::from(Self::new())
    }
}

impl Default for AlleleFrequencyUDF {
    fn default() -> Self {
        Self::new()
    }
}

impl ScalarUDFImpl for AlleleFrequencyUDF {
    fn name(&self) -> &str {
        "allele_frequency"
    }

    fn signature(&self) -> &Signature {
        &self.signature
    }

    fn return_type(&self, _arg_types: &[DataType]) -> DFResult<DataType> {
        Ok(DataType::Float64)
    }

    fn invoke_with_args(&self, args: ScalarFunctionArgs) -> DFResult<ColumnarValue> {
        let gt_array = match &args.args[0] {
            ColumnarValue::Array(arr) => arr.clone(),
            ColumnarValue::Scalar(s) => s.to_array()?,
        };

        // Get allele index from second argument (default to 1 for first ALT)
        let allele_idx: u8 = match &args.args[1] {
            ColumnarValue::Scalar(s) => {
                let arr = s.to_array()?;
                arr.as_primitive::<arrow::datatypes::UInt8Type>().value(0)
            }
            ColumnarValue::Array(arr) => {
                arr.as_primitive::<arrow::datatypes::UInt8Type>().value(0)
            }
        };

        let list_array = gt_array
            .as_any()
            .downcast_ref::<FixedSizeListArray>()
            .expect("Expected FixedSizeListArray");

        let mut frequencies = Vec::with_capacity(list_array.len());

        for i in 0..list_array.len() {
            if list_array.is_null(i) {
                frequencies.push(0.0f64);
                continue;
            }

            let gt_arr = list_array.value(i);
            let gt_values = gt_arr
                .as_any()
                .downcast_ref::<UInt16Array>()
                .expect("Expected UInt16Array for GT values");

            let mut allele_count = 0u64;
            let mut total_alleles = 0u64;

            for gt in gt_values.iter() {
                if let Some(g) = gt
                    && !gt_packed::has_missing(g) {
                        total_alleles += 2;
                        allele_count += gt_packed::allele_dosage(g, allele_idx) as u64;
                    }
            }

            let freq = if total_alleles > 0 {
                allele_count as f64 / total_alleles as f64
            } else {
                0.0
            };
            frequencies.push(freq);
        }

        Ok(ColumnarValue::Array(Arc::new(Float64Array::from(frequencies))))
    }
}

/// Check if a specific sample (by index) is heterozygous at each site
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct IsHetAtUDF {
    signature: Signature,
}

impl IsHetAtUDF {
    pub fn new() -> Self {
        Self {
            // Takes (gt_array, sample_index)
            signature: Signature::any(2, Volatility::Immutable),
        }
    }

    pub fn udf() -> ScalarUDF {
        ScalarUDF::from(Self::new())
    }
}

impl Default for IsHetAtUDF {
    fn default() -> Self {
        Self::new()
    }
}

impl ScalarUDFImpl for IsHetAtUDF {
    fn name(&self) -> &str {
        "is_het_at"
    }

    fn signature(&self) -> &Signature {
        &self.signature
    }

    fn return_type(&self, _arg_types: &[DataType]) -> DFResult<DataType> {
        Ok(DataType::Boolean)
    }

    fn invoke_with_args(&self, args: ScalarFunctionArgs) -> DFResult<ColumnarValue> {
        let gt_array = match &args.args[0] {
            ColumnarValue::Array(arr) => arr.clone(),
            ColumnarValue::Scalar(s) => s.to_array()?,
        };

        let sample_idx: usize = match &args.args[1] {
            ColumnarValue::Scalar(s) => {
                let arr = s.to_array()?;
                arr.as_primitive::<arrow::datatypes::UInt32Type>().value(0) as usize
            }
            ColumnarValue::Array(arr) => {
                arr.as_primitive::<arrow::datatypes::UInt32Type>().value(0) as usize
            }
        };

        let list_array = gt_array
            .as_any()
            .downcast_ref::<FixedSizeListArray>()
            .expect("Expected FixedSizeListArray");

        let mut results = Vec::with_capacity(list_array.len());

        for i in 0..list_array.len() {
            if list_array.is_null(i) {
                results.push(Some(false));
                continue;
            }

            let gt_arr = list_array.value(i);
            let gt_values = gt_arr
                .as_any()
                .downcast_ref::<UInt16Array>()
                .expect("Expected UInt16Array for GT values");

            let is_het = if sample_idx < gt_values.len() {
                gt_packed::is_het(gt_values.value(sample_idx))
            } else {
                false
            };
            results.push(Some(is_het));
        }

        Ok(ColumnarValue::Array(Arc::new(BooleanArray::from(results))))
    }
}

/// Get the genotype of a specific sample (by index) at each site
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct GetGenotypeAtUDF {
    signature: Signature,
}

impl GetGenotypeAtUDF {
    pub fn new() -> Self {
        Self {
            signature: Signature::any(2, Volatility::Immutable),
        }
    }

    pub fn udf() -> ScalarUDF {
        ScalarUDF::from(Self::new())
    }
}

impl Default for GetGenotypeAtUDF {
    fn default() -> Self {
        Self::new()
    }
}

impl ScalarUDFImpl for GetGenotypeAtUDF {
    fn name(&self) -> &str {
        "get_gt_at"
    }

    fn signature(&self) -> &Signature {
        &self.signature
    }

    fn return_type(&self, _arg_types: &[DataType]) -> DFResult<DataType> {
        Ok(DataType::UInt16)
    }

    fn invoke_with_args(&self, args: ScalarFunctionArgs) -> DFResult<ColumnarValue> {
        let gt_array = match &args.args[0] {
            ColumnarValue::Array(arr) => arr.clone(),
            ColumnarValue::Scalar(s) => s.to_array()?,
        };

        let sample_idx: usize = match &args.args[1] {
            ColumnarValue::Scalar(s) => {
                let arr = s.to_array()?;
                arr.as_primitive::<arrow::datatypes::UInt32Type>().value(0) as usize
            }
            ColumnarValue::Array(arr) => {
                arr.as_primitive::<arrow::datatypes::UInt32Type>().value(0) as usize
            }
        };

        let list_array = gt_array
            .as_any()
            .downcast_ref::<FixedSizeListArray>()
            .expect("Expected FixedSizeListArray");

        let mut results = Vec::with_capacity(list_array.len());

        for i in 0..list_array.len() {
            if list_array.is_null(i) {
                results.push(gt_packed::MISSING_GT);
                continue;
            }

            let gt_arr = list_array.value(i);
            let gt_values = gt_arr
                .as_any()
                .downcast_ref::<UInt16Array>()
                .expect("Expected UInt16Array for GT values");

            let gt = if sample_idx < gt_values.len() {
                gt_values.value(sample_idx)
            } else {
                gt_packed::MISSING_GT
            };
            results.push(gt);
        }

        Ok(ColumnarValue::Array(Arc::new(UInt16Array::from(results))))
    }
}

// =============================================================================
// UDF REGISTRATION
// =============================================================================

/// Register all genotype UDFs with a DataFusion SessionContext
pub fn register_genotype_udfs(ctx: &datafusion::execution::context::SessionContext) {
    ctx.register_udf(CountHetUDF::udf());
    ctx.register_udf(CountHomAltUDF::udf());
    ctx.register_udf(CountMissingUDF::udf());
    ctx.register_udf(AlleleFrequencyUDF::udf());
    ctx.register_udf(IsHetAtUDF::udf());
    ctx.register_udf(GetGenotypeAtUDF::udf());
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::schema::dp_gq_packed;

    #[test]
    fn test_gt_packed_helpers() {
        // 0/0 = 0x0000
        assert!(gt_packed::is_hom_ref(0x0000));
        assert!(!gt_packed::is_het(0x0000));
        assert!(!gt_packed::is_hom_alt(0x0000));

        // 0/1 = 0x0100
        assert!(gt_packed::is_het(0x0100));
        assert!(!gt_packed::is_hom_ref(0x0100));
        assert!(!gt_packed::is_hom_alt(0x0100));

        // 1/1 = 0x0101
        assert!(gt_packed::is_hom_alt(0x0101));
        assert!(!gt_packed::is_het(0x0101));
        assert!(!gt_packed::is_hom_ref(0x0101));

        // ./. = 0xFFFF
        assert!(gt_packed::has_missing(0xFFFF));
        assert!(!gt_packed::is_het(0xFFFF));

        // Allele dosage
        assert_eq!(gt_packed::allele_dosage(0x0000, 0), 2); // 0/0 has 2 copies of REF
        assert_eq!(gt_packed::allele_dosage(0x0100, 1), 1); // 0/1 has 1 copy of ALT1
        assert_eq!(gt_packed::allele_dosage(0x0101, 1), 2); // 1/1 has 2 copies of ALT1
    }

    #[test]
    fn test_dp_gq_packed() {
        // Test packing
        let packed = dp_gq_packed::pack(Some(30), Some(45));
        assert_eq!(dp_gq_packed::unpack_dp(packed), Some(30));
        assert_eq!(dp_gq_packed::unpack_gq(packed), Some(45));

        // Test unpacking
        let (dp, gq) = dp_gq_packed::unpack(packed);
        assert_eq!(dp, Some(30));
        assert_eq!(gq, Some(45));

        // Test missing values
        let missing = dp_gq_packed::pack(None, None);
        assert_eq!(missing, dp_gq_packed::MISSING);
        assert!(dp_gq_packed::has_missing_dp(missing));
        assert!(dp_gq_packed::has_missing_gq(missing));
        assert_eq!(dp_gq_packed::unpack_dp(missing), None);
        assert_eq!(dp_gq_packed::unpack_gq(missing), None);

        // Test partial missing
        let dp_only = dp_gq_packed::pack(Some(100), None);
        assert_eq!(dp_gq_packed::unpack_dp(dp_only), Some(100));
        assert_eq!(dp_gq_packed::unpack_gq(dp_only), None);
        assert!(!dp_gq_packed::has_missing_dp(dp_only));
        assert!(dp_gq_packed::has_missing_gq(dp_only));

        let gq_only = dp_gq_packed::pack(None, Some(60));
        assert_eq!(dp_gq_packed::unpack_dp(gq_only), None);
        assert_eq!(dp_gq_packed::unpack_gq(gq_only), Some(60));

        // Test capping
        let high_dp = dp_gq_packed::pack(Some(1000), Some(50)); // DP capped at 510
        assert_eq!(dp_gq_packed::unpack_dp(high_dp), Some(510));

        let high_gq = dp_gq_packed::pack(Some(50), Some(150)); // GQ capped at 99
        assert_eq!(dp_gq_packed::unpack_gq(high_gq), Some(99));

        // Test edge cases
        let max_dp = dp_gq_packed::pack(Some(510), Some(0));
        assert_eq!(dp_gq_packed::unpack_dp(max_dp), Some(510));
        assert_eq!(dp_gq_packed::unpack_gq(max_dp), Some(0));

        let max_gq = dp_gq_packed::pack(Some(0), Some(99));
        assert_eq!(dp_gq_packed::unpack_dp(max_gq), Some(0));
        assert_eq!(dp_gq_packed::unpack_gq(max_gq), Some(99));
    }

    #[test]
    fn test_dp_gq_bit_layout() {
        // Verify bit layout: DP in bits 7-15, GQ in bits 0-6
        // GQ=45 (0b0101101) in bits 0-6
        // DP=30 (0b0011110) in bits 7-15
        // Expected: 0b0001111_0_0101101 = (30 << 7) | 45 = 3885
        let packed = dp_gq_packed::pack(Some(30), Some(45));
        assert_eq!(packed, (30 << 7) | 45);
        assert_eq!(packed, 3885);
    }
}
