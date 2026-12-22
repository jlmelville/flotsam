#!/usr/bin/env bash

set -euo pipefail

usage() {
  printf 'Usage: %s\n' "${0##*/}"
}

case "${1-}" in
  "")
    ;;
  -h|--help)
    usage
    exit 0
    ;;
  *)
    printf '%s: unexpected argument: %s\n' "${0##*/}" "$1" >&2
    usage >&2
    exit 2
    ;;
esac

script_dir=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
repo_root=$(CDPATH='' cd -- "$script_dir/.." && pwd)
cd "$repo_root"

required_commands=(Rscript g++ clang++ clang-format)
for required_command in "${required_commands[@]}"; do
  if ! command -v "$required_command" >/dev/null 2>&1; then
    printf '%s: required command not found: %s\n' \
      "${0##*/}" "$required_command" >&2
    exit 1
  fi
done

required_formatter_version=21.1.8
formatter_version_output=$(clang-format --version)
if [[ $formatter_version_output =~ clang-format\ version\ ([0-9]+\.[0-9]+\.[0-9]+) ]]; then
  formatter_version=${BASH_REMATCH[1]}
else
  printf '%s: unable to determine clang-format version from: %s\n' \
    "${0##*/}" "$formatter_version_output" >&2
  exit 1
fi
if [[ $formatter_version != "$required_formatter_version" ]]; then
  printf '%s: clang-format %s is required, found %s\n' \
    "${0##*/}" "$required_formatter_version" "$formatter_version" >&2
  exit 1
fi

r_include=$(Rscript --vanilla -e 'cat(R.home("include"))')
cpp11_include=$(Rscript --vanilla -e 'cat(system.file("include", package = "cpp11", mustWork = TRUE))')
rnndescent_include=$(Rscript --vanilla -e 'cat(system.file("include", package = "rnndescent", mustWork = TRUE))')
if [[ ! -d "$r_include" ]]; then
  printf '%s: R include directory not found: %s\n' \
    "${0##*/}" "$r_include" >&2
  exit 1
fi

maintained_sources=(
  src/effective_components.cpp
  src/ltsa_assembly_common.cpp
  src/ltsa_local_weights.cpp
  src/ltsa_parallel_assembly.cpp
  src/ltsa_serial_assembly.cpp
  src/ltsa_sparse_normalization.cpp
  src/ltsa_triplet_builder.cpp
)

format_sources=(
  "${maintained_sources[@]}"
  src/ltsa_internal.h
  src/ltsa_parallel_reduce.h
  tools/tsan-ltsa.cpp
)

compiler_flags=(
  -std=gnu++17
  -pthread
  -fPIC
  -Isrc
  -isystem "$r_include"
  -isystem "$cpp11_include"
  -isystem "$rnndescent_include"
  -Wall
  -Wextra
  -Wpedantic
  -Wformat=2
  -Wnull-dereference
  -Werror
  -fsyntax-only
)

compilers=(g++ clang++)
for compiler in "${compilers[@]}"; do
  for source_file in "${maintained_sources[@]}"; do
    "$compiler" "${compiler_flags[@]}" "$source_file"
  done
done

clang-format --dry-run --Werror "${format_sources[@]}"

printf 'native-quality: PASS (GCC, Clang, clang-format)\n'
