#!/usr/bin/env bash
# Build the biocorecrg/exorthist_* images that nextflow.config uses and that are not on Docker Hub yet.
# nextflow.config is the only list: image biocorecrg/exorthist_<name>:<tag> is built from docker/<name>.
# Published images are never rebuilt; that includes the base images (docker/aligners, docker/Rscript),
# which rebuilt today would not reproduce the published ones (current CRAN packages, archived Debian
# release).
#
# usage: docker/build-images.sh [config]   (from any directory; config defaults to the repository's
#        nextflow.config)
# Also run by the CI (.github/workflows/test.yml and images.yml): in GitHub Actions it writes
# built=<space-separated images built> to $GITHUB_OUTPUT.
set -euo pipefail
config=$(realpath "${1:-$(dirname "$0")/../nextflow.config}")
cd "$(dirname "$0")/.."   # repository root: the docker/<name> folders are relative to it

images=$(grep -o "biocorecrg/exorthist_[A-Za-z0-9_]*:[A-Za-z0-9._-]*" "$config" | sort -u || true)
if [ -z "$images" ]; then
    echo "::error::no biocorecrg/exorthist_* image found in $config"
    exit 1
fi

built=""
for image in $images; do
    if docker manifest inspect "$image" > /dev/null 2>&1; then
        echo "$image is published"
        continue
    fi
    name=${image#biocorecrg/exorthist_}
    dir=docker/${name%%:*}
    if [ ! -f "$dir/Dockerfile" ]; then
        echo "::error::$image is not on Docker Hub and $dir/Dockerfile does not exist"
        exit 1
    fi
    echo "::group::$image is not published: building it from $dir"
    docker build -t "$image" "$dir"
    echo "::endgroup::"
    built="$built $image"
done

echo "built=${built# }" >> "${GITHUB_OUTPUT:-/dev/null}"
