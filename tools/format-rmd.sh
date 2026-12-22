#!/usr/bin/env bash
set -euo pipefail

usage() {
  printf 'Usage: %s [--check|--write]\n' "${0##*/}"
}

if (( $# > 1 )); then
  usage >&2
  exit 2
fi
mode=${1:---check}
case "$mode" in
  --check|--write) ;;
  -h|--help) usage; exit 0 ;;
  *) usage >&2; exit 2 ;;
esac

cd -- "$(dirname -- "$0")/.."
scratch=$(mktemp -d "${TMPDIR:-/tmp}/flotsam-rmd.XXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
git ls-files -z -- '*.[Rr][Mm][Dd]' > "$scratch/paths"
files=()
while IFS= read -r -d '' file; do
  files+=("$file")
done < "$scratch/paths"
if (( ${#files[@]} == 0 )); then
  exit 0
fi

revision=fed18a49d881a09851e9852aec1ef79a317d282b
checksum=3fee3412a5d81d7d391bdce9228148e856f3532ee6b227e07396d8501ffe4fe1
formatter="$scratch/format-rmd.py"
curl --fail --location --silent --show-error \
  "https://raw.githubusercontent.com/jlmelville/codex-workflows/$revision/skills/r-docs-pkgdown/scripts/format-rmd.py" \
  --output "$formatter"
printf '%s  %s\n' "$checksum" "$formatter" | shasum -a 256 --check --quiet
air --version
python3 "$formatter" "$mode" -- "${files[@]}"
