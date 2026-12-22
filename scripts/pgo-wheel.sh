#!/usr/bin/env bash
# Opt-in PGO build for the Python wheel: profile-guided optimisation on the
# baseline x86-64 target.
#
# This is the wheel counterpart of scripts/pgo-v3.sh. It reuses the same PGO
# reference recipe — cargo-pgo trained on the normal Rust test suite, never on
# benches — but unlike pgo-v3.sh it adds no `-C target-cpu`: the wheel keeps the
# baseline CPU target, so it runs on every CPU the default wheel supports.
#
# Measured in the Phase I review (docs/plan-2026-12.md, "I1: build settings"):
# PGO alone gives +5 to +22 % on any x86-64. That is the reference for this
# recipe; the script itself makes no performance claim. Re-measure a wheel
# built this way before quoting a gain.
#
# Nothing here publishes, uploads or touches credentials. The default wheel
# build is unchanged; this script is the opt-in path.
#
# Usage (Git Bash; from PowerShell: `bash scripts/pgo-wheel.sh ...`):
#
#   scripts/pgo-wheel.sh train              collect profiles from the normal test suite
#   scripts/pgo-wheel.sh prepare            print the merged profile path (trains if stale)
#   scripts/pgo-wheel.sh build [MATURIN_ARGS...]
#                                           build dist/*.whl with PGO (trains first if stale)
#   scripts/pgo-wheel.sh clean              delete the profiles and the build directory
#
# `build` passes any extra arguments to `maturin build`. The output directory
# defaults to `dist`, or `$WHEEL_OUT` when set.
#
# Needs: cargo-pgo (`cargo install cargo-pgo --locked`), the LLVM tools
# (`rustup component add llvm-tools-preview`) and maturin.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

# Inside `target/`, which git already ignores.
export CARGO_TARGET_DIR="$ROOT/target/pgo-wheel"
PROFILES="$CARGO_TARGET_DIR/profiles"
STAMP="$PROFILES/trained-at.txt"
WHEEL_OUT="${WHEEL_OUT:-dist}"

die() { echo "pgo-wheel: $*" >&2; exit 1; }

check_pgo_tools() {
  cargo pgo --version > /dev/null 2>&1 \
    || die "cargo-pgo is missing: cargo install cargo-pgo --locked"
  rustup component list --installed 2>/dev/null | grep -q '^llvm-tools' \
    || die "the LLVM tools are missing: rustup component add llvm-tools-preview"
}

check_maturin() {
  command -v maturin > /dev/null 2>&1 \
    || die "maturin is missing: install it in the Python environment used for the wheel"
}

# `llvm-profdata` beside the active toolchain's LLVM tools, as cargo-pgo finds it.
find_llvm_profdata() {
  local libdir candidate
  libdir="$(rustc --print target-libdir)"
  if command -v cygpath > /dev/null 2>&1; then
    libdir="$(cygpath -u "$libdir")"
  fi
  candidate="$(dirname "$libdir")/bin/llvm-profdata"
  if [ -x "$candidate" ]; then
    echo "$candidate"
    return 0
  fi
  if [ -x "$candidate.exe" ]; then
    echo "$candidate.exe"
    return 0
  fi
  if command -v llvm-profdata > /dev/null 2>&1; then
    command -v llvm-profdata
    return 0
  fi
  if command -v llvm-profdata.exe > /dev/null 2>&1; then
    command -v llvm-profdata.exe
    return 0
  fi
  die "llvm-profdata is missing: rustup component add llvm-tools-preview"
}

# The commit the profiles describe, with a marker for a dirty tree.
source_state() {
  local head
  head="$(git rev-parse HEAD 2>/dev/null || echo unknown)"
  if [ -n "$(git status --porcelain --untracked-files=no 2>/dev/null)" ]; then
    echo "$head+dirty"
  else
    echo "$head"
  fi
}

train() {
  check_pgo_tools
  echo "pgo-wheel: training on the normal test suite (instrumented build)..."
  rm -rf "$PROFILES"
  mkdir -p "$PROFILES"
  cargo pgo test --profiles-dir "$PROFILES" -- --workspace
  source_state > "$STAMP"
  echo "pgo-wheel: profiles in $PROFILES ($(cat "$STAMP"))"
}

ensure_trained() {
  if [ ! -f "$STAMP" ]; then
    train
  elif [ "$(cat "$STAMP")" != "$(source_state)" ]; then
    echo "pgo-wheel: the profiles come from $(cat "$STAMP"), the tree is at $(source_state); retraining."
    train
  fi
}

# Merge the collected profiles into a content-named file. Reusing the name
# when the profiles are unchanged lets cargo reuse the optimized build, while a
# new profile gets a new name so rustc does not use a stale cached compilation.
merge_profiles() {
  local profdata merged tmp hash file
  local files=()
  local old=()
  while IFS= read -r -d '' file; do
    files+=("$file")
  done < <(find "$PROFILES" -type f -name '*.profraw' -print0)
  [ "${#files[@]}" -gt 0 ] \
    || die "no profile files were found in $PROFILES; run 'scripts/pgo-wheel.sh train' first"
  profdata="$(find_llvm_profdata)"
  tmp="$PROFILES/merged.tmp.$$"
  echo "pgo-wheel: merging ${#files[@]} profile files..." >&2
  "$profdata" merge -o "$tmp" "${files[@]}"
  if command -v sha256sum > /dev/null 2>&1; then
    hash="$(sha256sum "$tmp" | awk '{print $1}')"
  elif command -v shasum > /dev/null 2>&1; then
    hash="$(shasum -a 256 "$tmp" | awk '{print $1}')"
  else
    hash="$(date +%Y%m%d%H%M%S)-$$"
  fi
  merged="$PROFILES/merged-$hash.profdata"
  if [ -f "$merged" ]; then
    rm -f "$tmp"
  else
    shopt -s nullglob
    old=("$PROFILES"/merged-*.profdata)
    shopt -u nullglob
    if [ "${#old[@]}" -gt 0 ]; then
      rm -f "${old[@]}"
    fi
    mv "$tmp" "$merged"
  fi
  echo "$merged"
}

prepare() {
  check_pgo_tools
  ensure_trained >&2
  merge_profiles
}

build() {
  check_maturin
  local merged
  merged="$(prepare)"
  [ -f "$merged" ] || die "profile merge did not produce $merged"
  # The same profile-use flag cargo-pgo's optimize step uses, with no
  # target-cpu override.
  export RUSTFLAGS="${RUSTFLAGS:+$RUSTFLAGS }-Cprofile-use=$merged"
  echo "pgo-wheel: building the wheel (baseline CPU target, profile $merged)..."
  maturin build --release -m crates/taffeta-py/Cargo.toml --out "$WHEEL_OUT" "$@"
}

case "${1:-}" in
  train) train ;;
  prepare) prepare ;;
  build)
    shift
    build "$@"
    ;;
  clean) rm -rf "$CARGO_TARGET_DIR" && echo "pgo-wheel: removed $CARGO_TARGET_DIR" ;;
  *)
    sed -n '2,29p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    [ -z "${1:-}" ] || exit 2
    ;;
esac
