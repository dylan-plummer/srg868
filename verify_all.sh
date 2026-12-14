#!/usr/bin/env bash
# Verification for srg(868,300,110,100). Needs Python 3.10+ with numpy, python-igraph and ortools.
# Usage: ./verify_all.sh (a few minutes). KOVAL=path/to/srg217_66_15_22_8c81bbd8e812ace3.g6 also compares the base with
# Kovaľ's published graph file up to isomorphism. FULL=1 adds construct/audit.py (networkx, pynauty).
# PG=1 adds Proposition 4.5 and the random members after it (verify/pg.py, verify/pg_random.py; CP-SAT with
# 8 workers; about 30 minutes in all).
# Every check exits nonzero on failure, so the script stops at the first failed check.
set -euo pipefail
PY=${PY:-python3}
ROOT=$(cd "$(dirname "$0")" && pwd)
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
export MPLCONFIGDIR="$TMP/mpl"          # igraph may import matplotlib; keep its cache out of $HOME
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-4} OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
$PY -I -c "import sys, numpy, igraph, ortools; print('python', sys.version.split()[0], 'numpy', numpy.__version__, 'igraph', igraph.__version__, 'ortools', ortools.__version__)"
echo "== original generator, pair-by-pair check and proof checker (standard library)"
cd "$ROOT/construct"
$PY -I construct.py "$TMP" >/dev/null
for f in srg868_300_A.g6 srg868_300_B.g6 srg868_567_A.g6 srg868_567_B.g6; do
  cmp "$TMP/$f" "../graphs/$f" || { echo "FAIL: construct.py does not reproduce graphs/$f"; exit 1; }
done
echo "construct.py reproduces all four graph files byte for byte"
$PY -I verify.py
$PY -I proof_check.py
if [ "${FULL:-0}" = 1 ]; then $PY -I audit.py ${KOVAL:-}; fi
echo "== independent rebuild from the note (Table 1, Lemma 2.1, Proposition 3.1)"
cd "$ROOT/verify"
$PY -I rebuild.py
echo "== the base graph (Section 3)"
$PY -I koval.py ${KOVAL:-}
echo "== Section 4"
$PY -I structure.py
$PY -I cliques.py
echo "== facts (a)-(f) of Section 5"
$PY -I count.py
if [ "${PG:-0}" = 1 ]; then
  echo "== Proposition 4.5 (no pg(27,20,18))"
  $PY -I pg.py A
  $PY -I pg.py B
  $PY -I pg_random.py
fi
echo "ALL DONE"
