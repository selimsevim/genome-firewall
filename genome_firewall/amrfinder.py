"""AMRFinderPlus execution with local / Docker / failure backends (Phase 4).

Backends are tried in priority order:

1. ``local``  - an ``amrfinder`` executable already on ``PATH`` (or pointed at by
   ``GENOME_FIREWALL_AMRFINDER_BIN``).
2. ``docker`` - the locally built image ``genome-firewall/amrfinderplus:local``.
3. ``none``   - a clear failure state with setup instructions.

Mock TSV output is NEVER substituted for a real FASTA: if no backend is
available the caller receives ``success=False`` and an actionable error, which
the inference layer turns into an ``AMRFINDER_FAILED`` no-call.

Uploaded genomes are copied into an isolated temporary directory, processed with
``subprocess.run`` (never ``shell=True``), and deleted afterwards. Nothing is
stored permanently.
"""

from __future__ import annotations

import hashlib
import logging
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from . import config
from .schemas import AMRFinderResult

logger = logging.getLogger(__name__)

# Safe, fixed names used inside the isolated work directory.
_INPUT_NAME = "input.fna"
_OUTPUT_NAME = "output.tsv"

# Default emulation platform for Docker on Apple Silicon (bioconda is linux).
_DOCKER_PLATFORM = os.environ.get("GENOME_FIREWALL_DOCKER_PLATFORM", "linux/amd64")


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _run(cmd: list[str], timeout: int) -> subprocess.CompletedProcess:
    """Run a command list without a shell, capturing output as text."""
    logger.debug("Running: %s", " ".join(cmd))
    return subprocess.run(  # noqa: S603 - fixed arg list, no shell
        cmd,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


# --------------------------------------------------------------------------- #
# Backend discovery
# --------------------------------------------------------------------------- #
def _local_binary() -> str | None:
    if config.AMRFINDER_BINARY and Path(config.AMRFINDER_BINARY).exists():
        return config.AMRFINDER_BINARY
    return shutil.which("amrfinder")


def _docker_available() -> bool:
    if shutil.which("docker") is None:
        return False
    try:
        result = _run(["docker", "image", "inspect", config.AMRFINDER_DOCKER_IMAGE], timeout=30)
        return result.returncode == 0
    except (subprocess.TimeoutExpired, OSError):
        return False


def detect_backend() -> str:
    """Return the highest-priority available backend: local, docker, or none."""
    if _local_binary() is not None:
        return "local"
    if _docker_available():
        return "docker"
    return "none"


def backend_status() -> dict:
    """Return a diagnostic summary of backend availability and setup hints."""
    local = _local_binary()
    docker_cli = shutil.which("docker") is not None
    image = _docker_available()
    return {
        "selected": detect_backend(),
        "local_binary": local,
        "docker_cli": docker_cli,
        "docker_image_present": image,
        "docker_image": config.AMRFINDER_DOCKER_IMAGE,
        "setup_instructions": SETUP_INSTRUCTIONS,
    }


SETUP_INSTRUCTIONS = (
    "AMRFinderPlus is not available. Choose one:\n"
    "  (A) Install locally via Bioconda:\n"
    "      conda create -n amrfinder -c conda-forge -c bioconda ncbi-amrfinderplus\n"
    "      conda activate amrfinder && amrfinder -u   # download the database\n"
    "  (B) Build the Docker image (recommended on Apple Silicon):\n"
    "      docker build -t genome-firewall/amrfinderplus:local "
    "-f docker/Dockerfile.amrfinder docker/\n"
    "Then re-run the analysis."
)


# --------------------------------------------------------------------------- #
# Version / database metadata
# --------------------------------------------------------------------------- #
def _parse_versions(text: str) -> tuple[str | None, str | None]:
    """Extract (software_version, database_version) from AMRFinderPlus output."""
    software = None
    database = None
    sw = re.search(r"Software version:\s*([0-9][\w.\-]*)", text)
    if sw:
        software = sw.group(1)
    if software is None:
        m = re.search(r"\b(\d+\.\d+\.\d+)\b", text)
        if m:
            software = m.group(1)
    db = re.search(r"Database version:\s*([0-9][\w.\-]*)", text)
    if db:
        database = db.group(1)
    return software, database


def _version_command(backend: str, work_dir: Path) -> list[str]:
    if backend == "local":
        return [_local_binary(), "--version"]  # type: ignore[list-item]
    return _docker_prefix(work_dir) + ["amrfinder", "--version"]


def _amrfinder_versions(backend: str, work_dir: Path) -> tuple[str | None, str | None]:
    try:
        result = _run(_version_command(backend, work_dir), timeout=120)
    except (subprocess.TimeoutExpired, OSError) as exc:
        logger.warning("Could not query AMRFinderPlus version: %s", exc)
        return None, None
    combined = f"{result.stdout}\n{result.stderr}"
    return _parse_versions(combined)


# --------------------------------------------------------------------------- #
# Command construction
# --------------------------------------------------------------------------- #
def _docker_prefix(work_dir: Path) -> list[str]:
    return [
        "docker",
        "run",
        "--rm",
        "--platform",
        _DOCKER_PLATFORM,
        "-v",
        f"{work_dir}:/data",
        config.AMRFINDER_DOCKER_IMAGE,
    ]


def _analysis_command(backend: str, work_dir: Path) -> list[str]:
    """Build the AMRFinderPlus analysis command for the given backend.

    Equivalent to:
        amrfinder -n input.fna --organism Escherichia --plus -o output.tsv
    """
    if backend == "local":
        binary = _local_binary()
        return [
            binary,  # type: ignore[list-item]
            "-n",
            str(work_dir / _INPUT_NAME),
            "--organism",
            config.AMRFINDER_ORGANISM,
            "--plus",
            "-o",
            str(work_dir / _OUTPUT_NAME),
        ]
    return _docker_prefix(work_dir) + [
        "amrfinder",
        "-n",
        f"/data/{_INPUT_NAME}",
        "--organism",
        config.AMRFINDER_ORGANISM,
        "--plus",
        "-o",
        f"/data/{_OUTPUT_NAME}",
    ]


# --------------------------------------------------------------------------- #
# Public API
# --------------------------------------------------------------------------- #
def run_amrfinder(
    fasta_path: str | Path,
    *,
    backend: str | None = None,
    timeout: int | None = None,
) -> AMRFinderResult:
    """Run AMRFinderPlus on a FASTA file and return a structured result.

    Args:
        fasta_path: Path to a validated FASTA file.
        backend: Force a backend ("local" or "docker"); auto-detected if None.
        timeout: Override the configured timeout in seconds.

    Returns:
        An :class:`AMRFinderResult`. On failure ``success`` is ``False`` and
        ``error`` explains why; the raw TSV is empty. No mock data is returned.
    """
    from datetime import datetime, timezone

    fasta_path = Path(fasta_path)
    timeout = timeout or config.AMRFINDER_TIMEOUT_SECONDS
    backend = backend or detect_backend()
    timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    checksum = _sha256_file(fasta_path) if fasta_path.exists() else None

    if backend == "none":
        return AMRFinderResult(
            success=False,
            backend="none",
            error=SETUP_INSTRUCTIONS,
            input_checksum=checksum,
            timestamp=timestamp,
        )

    # Isolated, auto-cleaned working directory; nothing persists.
    with tempfile.TemporaryDirectory(prefix="genome_firewall_amr_") as tmp:
        work_dir = Path(tmp)
        shutil.copyfile(fasta_path, work_dir / _INPUT_NAME)

        software_version, database_version = _amrfinder_versions(backend, work_dir)

        try:
            result = _run(_analysis_command(backend, work_dir), timeout=timeout)
            # AMRFinderPlus prints database/software details to stderr on a run;
            # use them to fill in anything --version did not report.
            run_sw, run_db = _parse_versions(f"{result.stdout}\n{result.stderr}")
            software_version = software_version or run_sw
            database_version = database_version or run_db
        except subprocess.TimeoutExpired:
            return AMRFinderResult(
                success=False,
                backend=backend,
                error=f"AMRFinderPlus timed out after {timeout}s.",
                amrfinder_version=software_version,
                database_version=database_version,
                input_checksum=checksum,
                timestamp=timestamp,
            )
        except OSError as exc:
            return AMRFinderResult(
                success=False,
                backend=backend,
                error=f"Failed to launch AMRFinderPlus: {exc}",
                input_checksum=checksum,
                timestamp=timestamp,
            )

        output_file = work_dir / _OUTPUT_NAME
        tsv_text = output_file.read_text(encoding="utf-8") if output_file.exists() else ""

        if result.returncode != 0 or not tsv_text.strip():
            return AMRFinderResult(
                success=False,
                backend=backend,
                stdout=result.stdout,
                stderr=result.stderr,
                error=(
                    f"AMRFinderPlus exited with code {result.returncode}. "
                    f"{result.stderr.strip()[:500]}"
                ),
                amrfinder_version=software_version,
                database_version=database_version,
                input_checksum=checksum,
                timestamp=timestamp,
            )

        return AMRFinderResult(
            success=True,
            backend=backend,
            tsv_text=tsv_text,
            stdout=result.stdout,
            stderr=result.stderr,
            amrfinder_version=software_version,
            database_version=database_version,
            input_checksum=checksum,
            timestamp=timestamp,
        )
