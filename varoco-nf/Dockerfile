# syntax=docker/dockerfile:1
# rust-version in Cargo.toml is 1.90, but the locked aws-smithy deps (S3 reads) need rustc
# >=1.94.1; pin to 1.96 to match the host toolchain that builds the workspace cleanly.
FROM rust:1.96-bookworm AS builder
WORKDIR /src
COPY . .
# .git is not in the build context, so `--version` gets its commit from these (build_and_push.sh).
ARG VAROCO_GIT_COMMIT
ARG VAROCO_GIT_DATE
ARG VAROCO_GIT_MODIFIED
# The plain release build omits the export bin (separate crate); build both explicitly.
RUN cargo build --release --bin varoco \
 && cargo build --release -p glnexus-export

FROM debian:bookworm-slim AS runtime
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
      bcftools tabix ca-certificates curl unzip python3 python3-pip procps \
 && rm -rf /var/lib/apt/lists/*
# AWS CLI v2 (Nextflow awsbatch stages .command.* via `aws s3`)
RUN curl -sSL "https://awscli.amazonaws.com/awscli-exe-linux-$(uname -m).zip" -o /tmp/aws.zip \
 && unzip -q /tmp/aws.zip -d /tmp && /tmp/aws/install && rm -rf /tmp/aws /tmp/aws.zip
# Python deps for the region-sharding scripts, baked so tasks need no network/uv.
RUN pip3 install --no-cache-dir --break-system-packages polars pyarrow
COPY --from=builder /src/target/release/varoco        /usr/local/bin/varoco
COPY --from=builder /src/target/release/varoco-export /usr/local/bin/varoco-export
# awsbatch requires a shell + coreutils in the image; debian-slim already provides them.
