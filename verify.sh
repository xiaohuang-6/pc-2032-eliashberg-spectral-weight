#!/usr/bin/env bash
set -euo pipefail

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

echo "=== [1/7] Runtime guard refusal checks (-O, -OO, PYTHONOPTIMIZE=1) ==="
for flag in "-O" "-OO"; do
  set +e
  python3 "$flag" scripts/prove_theorem_1.py >/dev/null 2>&1
  rc=$?
  set -e
  if [ "$rc" -ne 2 ]; then
    echo "FAIL: python3 $flag exited $rc (expected 2)" >&2
    exit 1
  fi
done
set +e
PYTHONOPTIMIZE=1 python3 scripts/prove_theorem_1.py >/dev/null 2>&1
rc=$?
set -e
if [ "$rc" -ne 2 ]; then
  echo "FAIL: PYTHONOPTIMIZE=1 exited $rc (expected 2)" >&2
  exit 1
fi
echo "Guard refusal OK (all exit 2)"

echo "=== [2/7] Compile ISO C++17 solver (-Werror) ==="
mkdir -p build
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o build/eliashberg_2d src/eliashberg_2d.cpp

echo "=== [3/7] Theorems 1, 2, 3 (SymPy + 80-dps Arb + FS & flat-DOS Eliashberg) ==="
python3 -B scripts/prove_theorem_1.py &
p1=$!
python3 -B scripts/prove_theorem_2.py &
p2=$!
python3 -B scripts/prove_theorem_3.py &
p3=$!
wait "$p1"
wait "$p2"
wait "$p3"

echo "=== [4/7] Theorem 4 (2D square-lattice Eliashberg + C++17 cross-check) ==="
python3 -B scripts/run_theorem_4.py

echo "=== [5/7] Dynamic primary-source literature audit ==="
python3 -B scripts/audit_literature.py

echo "=== [6/7] Generate figures & run 35 tamper tests ==="
python3 -B scripts/make_figures.py
python3 -B scripts/tamper_tests.py

echo "=== [7/7] Manifest SHA-256 & hygiene checks ==="
python3 -B scripts/manifest_tool.py verify
python3 -B scripts/check_md_hygiene.py
echo "VERIFY_SH=PASS"
