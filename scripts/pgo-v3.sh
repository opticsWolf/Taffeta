#!/usr/bin/env bash
# Local fast build: profile-guided optimisation (PGO) plus `x86-64-v3`
# (AVX2 + FMA).
#
# Measured in the Phase I review (docs/plan-2026-12.md, "I1: build settings"):
# about +18 to +34 % on waveguide and facet-array tracing and +4 to +9 % on
# sequential traces. The analyses do not move.
#
# For local and bench builds only. The binaries need an AVX2/FMA CPU (Haswell
# or Zen and newer). The default `cargo build --release` and the Python wheel
# are not touched.
#
# Usage (Git Bash; from PowerShell: `bash scripts/pgo-v3.sh ...`):
#
#   scripts/pgo-v3.sh train              collect profiles from the normal test suite
#   scripts/pgo-v3.sh test               the normal test suite, optimised
#   scripts/pgo-v3.sh bench              the ignored bench suite, optimised
#   scripts/pgo-v3.sh cargo CMD [ARGS]   any `cargo CMD ARGS` (test, run, bench, build), optimised
#   scripts/pgo-v3.sh clean              delete the profiles and the build directory
#
#   e.g. scripts/pgo-v3.sh cargo test -p taffeta-waveguide --release --test facet_array -- --ignored --nocapture
#
# `test`, `bench` and `cargo` train first when there are no profiles, or when
# the profiles come from another commit or a dirty tree (they go stale as the
# code changes; a stale profile is still correct, only less effective).
#
# Training uses the normal test suite on purpose, never the benches, so a
# measured speed-up is not one the training was fitted to.
#
# Needs: cargo-pgo (`cargo install cargo-pgo --locked`) and the LLVM tools
# (`rustup component add llvm-tools-preview`).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

# Inside `target/`, which git already ignores.
export CARGO_TARGET_DIR="$ROOT/target/pgo-v3"
export RUSTFLAGS="${RUSTFLAGS:+$RUSTFLAGS }-C target-cpu=x86-64-v3"
PROFILES="$CARGO_TARGET_DIR/profiles"
STAMP="$PROFILES/trained-at.txt"

die() { echo "pgo-v3: $*" >&2; exit 1; }

check_tools() {
  cargo pgo --version > /dev/null 2>&1 \
    || die "cargo-pgo is missing: cargo install cargo-pgo --locked"
  rustup component list --installed 2>/dev/null | grep -q '^llvm-tools' \
    || die "the LLVM tools are missing: rustup component add llvm-tools-preview"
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
  check_tools
  echo "pgo-v3: training on the normal test suite (instrumented build)..."
  rm -rf "$PROFILES"
  mkdir -p "$PROFILES"
  cargo pgo test --profiles-dir "$PROFILES" -- --workspace
  source_state > "$STAMP"
  echo "pgo-v3: profiles in $PROFILES ($(cat "$STAMP"))"
}

ensure_trained() {
  if [ ! -f "$STAMP" ]; then
    train
  elif [ "$(cat "$STAMP")" != "$(source_state)" ]; then
    echo "pgo-v3: the profiles come from $(cat "$STAMP"), the tree is at $(source_state); retraining."
    train
  fi
}

optimized() {
  # $1 is the cargo command (test, run, bench, build); the rest go to cargo.
  local command=$1
  shift
  check_tools
  ensure_trained
  cargo pgo optimize "$command" --profiles-dir "$PROFILES" -- "$@"
}

case "${1:-}" in
  train) train ;;
  test) optimized test --workspace --release ;;
  bench) optimized test --workspace --release --no-fail-fast -- --ignored --nocapture --test-threads=1 ;;
  cargo)
    shift
    [ $# -ge 1 ] || die "usage: scripts/pgo-v3.sh cargo CMD [ARGS...]"
    optimized "$@"
    ;;
  clean) rm -rf "$CARGO_TARGET_DIR" && echo "pgo-v3: removed $CARGO_TARGET_DIR" ;;
  *)
    sed -n '2,32p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    [ -z "${1:-}" ] || exit 2
    ;;
esac
