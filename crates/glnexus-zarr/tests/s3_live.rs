//! Live S3 round trip, matching the shape of glnexus-vcf's remote live test.
//!
//!   AWS_PROFILE=homelab S3_TEST_PREFIX=s3://bucket/vcz-test \
//!     cargo test -p glnexus-zarr --test s3_live -- --ignored
use glnexus_zarr::store::{S3Store, Store, parse_s3_url};

#[test]
#[ignore]
fn round_trips_a_key_through_s3() {
    let Ok(url) = std::env::var("S3_TEST_PREFIX") else {
        eprintln!("set S3_TEST_PREFIX to run");
        return;
    };
    let (bucket, prefix) = parse_s3_url(&url).expect("an s3:// URL");
    let store = S3Store::new(bucket, prefix, 8).unwrap();
    let key = format!("live/{}.chunk", std::process::id());
    assert!(!store.exists(&key).unwrap());
    store.put(&key, b"payload").unwrap();
    assert!(store.exists(&key).unwrap());
    assert!(store.list("live").unwrap().iter().any(|listed| listed == &key));
}
