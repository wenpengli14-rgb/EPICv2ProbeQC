#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
CACHE="$SCRIPT_DIR/cache"
mkdir -p "$CACHE"

fetch() {
  local url="$1"
  local dst="$2"
  if [[ -s "$dst" ]]; then
    echo "Already exists: $dst"
    return 0
  fi
  echo "Downloading $dst ..."
  curl -fL --retry 3 --connect-timeout 20 "$url" -o "$dst"
}

fetch "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz" "$CACHE/hg19ToHg38.over.chain.gz"
fetch "https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/HM450/HM450.hg38.mask.tsv.gz" "$CACHE/HM450.hg38.mask.tsv.gz"
fetch "https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/EPIC/EPIC.hg38.mask.tsv.gz" "$CACHE/EPIC.hg38.mask.tsv.gz"
fetch "https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/HM450/HM450.hg38.manifest.tsv.gz" "$CACHE/HM450.hg38.manifest.tsv.gz"
fetch "https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/EPIC/EPIC.hg38.manifest.tsv.gz" "$CACHE/EPIC.hg38.manifest.tsv.gz"

ls -lh "$CACHE"
