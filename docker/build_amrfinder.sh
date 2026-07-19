#!/usr/bin/env bash
# Build the AMRFinderPlus Docker image used by the Genome Firewall.
#
# Usage:
#   bash docker/build_amrfinder.sh [AMRFINDER_VERSION]
#
# On Apple Silicon this builds a linux/amd64 image that runs under emulation.
set -euo pipefail

IMAGE="${GENOME_FIREWALL_AMRFINDER_IMAGE:-genome-firewall/amrfinderplus:local}"
VERSION="${1:-4.0.19}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "Building ${IMAGE} (AMRFinderPlus ${VERSION}, platform linux/amd64)..."
docker build \
    --platform linux/amd64 \
    --build-arg "AMRFINDER_VERSION=${VERSION}" \
    -t "${IMAGE}" \
    -f "${SCRIPT_DIR}/Dockerfile.amrfinder" \
    "${SCRIPT_DIR}"

echo "Done. Verify with:"
echo "  docker run --rm --platform linux/amd64 ${IMAGE} amrfinder --version"
