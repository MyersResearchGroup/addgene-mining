#!/bin/bash
# Annotate the flagged MoClo parts (make_problem_part_fasta.py) with SYNBICT 2, using the SYNBICT jet libraries
# and the MoClo libraries together as the feature library. Parts are linear, so no -cir.
#
# Usage: run_problem_parts_synbict.sh <synbict_repo> <python_with_synbict_deps> <work_dir> <moclo_libs_dir> <problem_parts_dir>
# The SYNBICT run shim (run_s2f.py) is written into work_dir; it adds packaging.version.NegativeInfinity
# back for sbol2 1.4.1 and does not modify SYNBICT or the environment.
set -euo pipefail

SYNBICT=$1
PY=$2
WORK=$3
MOCLO=$4
PARTS=$5

mkdir -p "$WORK/out"
cat > "$WORK/run_s2f.py" <<'EOF'
import runpy
import sys

import packaging.version as pv


class _NegativeInfinity:
    def __lt__(self, other):
        return self is not other

    def __le__(self, other):
        return True

    def __gt__(self, other):
        return False

    def __ge__(self, other):
        return self is other

    def __eq__(self, other):
        return self is other

    def __repr__(self):
        return "-Infinity"


if not hasattr(pv, "NegativeInfinity"):
    pv.NegativeInfinity = _NegativeInfinity()

sys.argv[0] = "sequences_to_features"
runpy.run_module("sequences_to_features", run_name="__main__", alter_sys=True)
EOF

cd "$WORK"
export PYTHONPATH="$SYNBICT"

# Library: SYNBICT jet libraries + MoClo libraries
LIBS=("$SYNBICT"/example/jet_libs/*.xml "$MOCLO"/*.xml)

# One index build for the combined library
"$PY" run_s2f.py -n http://mynamespace.org -f "${LIBS[@]}" -blastn -bi -ni > "$WORK/index.log" 2>&1

# Annotate all flagged parts in one run (library loaded once)
TARGETS=("$PARTS"/fasta/*.fa)
"$PY" run_s2f.py -n http://mynamespace.org -f "${LIBS[@]}" -t "${TARGETS[@]}" \
    -blastn -np -ni -m 1 -o out/ > "$WORK/annotate.log" 2>&1

echo "annotated: $(ls out/*.xml 2>/dev/null | wc -l) of ${#TARGETS[@]} parts"
