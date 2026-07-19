#!/usr/bin/env bash
# Make an AMRFinderPlus image available as genome-firewall/amrfinderplus:local.
#
# Primary path (reliable on Apple Silicon): pull the verified, prebuilt StaPH-B
# AMRFinderPlus image and tag it. StaPH-B (State Public Health Bioinformatics)
# maintains widely used, versioned bioinformatics Docker images.
#
# Fallback path: build from docker/Dockerfile.amrfinder (Bioconda/micromamba).
# The from-source build is fully reproducible but can be slow/flaky under QEMU
# emulation on Apple Silicon.
set -euo pipefail

IMAGE="${GENOME_FIREWALL_AMRFINDER_IMAGE:-genome-firewall/amrfinderplus:local}"
STAPHB_IMAGE="staphb/ncbi-amrfinderplus:${AMRFINDER_STAPHB_TAG:-latest}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "Attempting to pull the verified StaPH-B AMRFinderPlus image..."
if docker pull --platform linux/amd64 "${STAPHB_IMAGE}"; then
    docker tag "${STAPHB_IMAGE}" "${IMAGE}"
    echo "Tagged ${STAPHB_IMAGE} -> ${IMAGE}"
else
    echo "Pull failed; falling back to building from the Dockerfile..."
    bash "${SCRIPT_DIR}/build_amrfinder.sh"
fi

echo "Verifying:"
docker run --rm --platform linux/amd64 "${IMAGE}" amrfinder --version
echo "AMRFinderPlus image ready as ${IMAGE}."
