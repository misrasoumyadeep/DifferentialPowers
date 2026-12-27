#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
case "${1:-native}" in
native)
    command -v M2 >/dev/null || { echo 'M2 not installed'; exit 127; }
    M2 --version
    M2 --script tests/native.m2 ;;
reference)
    "${PYTHON:-python3}" -u tests/test_reference.py
    "${PYTHON:-python3}" -u tests/finite_oracle.py ;;
*) echo 'Usage: bash scripts/run-tests.sh [native|reference]'; exit 2 ;;
esac
