#!/bin/bash
#SBATCH --job-name=pull_spipe
#SBATCH --output=logs/pull_spipe_%j.out
#SBATCH --error=logs/pull_spipe_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --partition=standard
#SBATCH --account=sbsandme_lab
#SBATCH --time=02:00:00

# Pull the private split-pipe image from GHCR into the .sif used by
# config.yaml `parse_container`. The image is built from
# https://github.com/whtns/containers/tree/main/spipe.
#
# Credentials: a GitHub token with read:packages, read from $CR_PAT
# (taken from ~/.dotfiles/local.sh if present). Without it, falls back to
# a saved `apptainer registry login docker://ghcr.io`.
#
# Usage: sbatch scripts/pull_spipe_image.sh [SIF_PATH] [IMAGE]

set -euo pipefail

SIF=${1:-/dfs9/ucightf-lab/kstachel/containers/spipe-1.6.4.sif}
IMAGE=${2:-docker://ghcr.io/whtns/spipe:latest}

module load apptainer/1.4.5

# Prefer the dotfile over any CR_PAT inherited from the submitting shell,
# which may hold an expired token (sbatch exports the caller's environment).
if [[ -f "$HOME/.dotfiles/local.sh" ]]; then
    # shellcheck disable=SC1091
    source "$HOME/.dotfiles/local.sh"
fi
if [[ -n "${CR_PAT:-}" ]]; then
    export APPTAINER_DOCKER_USERNAME=${GHCR_USER:-whtns}
    export APPTAINER_DOCKER_PASSWORD=${CR_PAT}
fi

# Keep the layer cache off the small home quota.
export APPTAINER_CACHEDIR=${APPTAINER_CACHEDIR:-/dfs9/ucightf-lab/kstachel/.apptainer_cache}
export APPTAINER_TMPDIR=${TMPDIR:-/tmp}

apptainer pull --force "${SIF}" "${IMAGE}"
apptainer exec "${SIF}" split-pipe --version
