#!/usr/bin/env bash
set -euo pipefail
# Usage: build_and_push.sh <account_id> <region> [tag]
ACCOUNT="${1:?account id required}"; REGION="${2:?region required}"; TAG="${3:-latest}"
REPO="varoco"
REGISTRY="${ACCOUNT}.dkr.ecr.${REGION}.amazonaws.com"
IMAGE="${REGISTRY}/${REPO}:${TAG}"
REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"

COMMIT="$(git -C "${REPO_ROOT}" rev-parse --short HEAD)"
COMMIT_DATE="$(git -C "${REPO_ROOT}" log -1 --format=%cs)"
# Same paths as build_support/version.rs: only changes that compile into the binaries count.
MODIFIED=false
if [ -n "$(git -C "${REPO_ROOT}" status --porcelain -- src crates build_support build.rs Cargo.toml Cargo.lock)" ]; then
  MODIFIED=true
fi

aws ecr get-login-password --region "${REGION}" \
  | docker login --username AWS --password-stdin "${REGISTRY}"
DOCKER_BUILDKIT=1 docker build -f "${REPO_ROOT}/varoco-nf/Dockerfile" -t "${IMAGE}" \
  --build-arg VAROCO_GIT_COMMIT="${COMMIT}" --build-arg VAROCO_GIT_DATE="${COMMIT_DATE}" \
  --build-arg VAROCO_GIT_MODIFIED="${MODIFIED}" "${REPO_ROOT}"
docker push "${IMAGE}"
echo "pushed ${IMAGE}"
