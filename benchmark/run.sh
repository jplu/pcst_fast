#!/usr/bin/env bash
# Benchmark of the current version against the original package (25ab31a), end to end in C++
# and through the Python API, on grids (see e2e.cc and py_bench.py). Builds everything in $WORK,
# runs the measurements one at a time (results in $WORK/results.txt) and prints the tables of
# NOTES.md (tables.py).
#
# Usage: benchmark/run.sh   (from anywhere; ~25 min with the defaults on a 2-vCPU VM, the
#                            original package taking ~30 s per call on the 1M-node grid)
#
# Environment variables:
#   PYTHON          interpreter with numpy and pybind11 >= 3.0 (default: .venv/bin/python)
#   CXX             C++23 compiler (default: g++)
#   SIZES           grid widths (default: "400 1000": 160k and 1M nodes)
#   REPS_CURRENT    runs per measurement of the current version (default: 5)
#   REPS_ORIGINAL   runs per measurement of the original package (default: 3)
#   SKIP_ORIGINAL=1 only measure the current version
#   SKIP_PYTHON=1   only measure the C++ API
#   WORK            build and results directory (default: benchmark/work, ignored by git)
#   APPEND=1        add to the existing results instead of starting over (tables.py then takes
#                   the median of all the runs of each case: useful to re-measure noisy cases)
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/.." && pwd)
WORK=${WORK:-$HERE/work}
PYTHON=${PYTHON:-$REPO/.venv/bin/python}
CXX=${CXX:-g++}
SIZES=${SIZES:-"400 1000"}
REPS_CURRENT=${REPS_CURRENT:-5}
REPS_ORIGINAL=${REPS_ORIGINAL:-3}
SKIP_ORIGINAL=${SKIP_ORIGINAL:-0}
SKIP_PYTHON=${SKIP_PYTHON:-0}
APPEND=${APPEND:-0}
ORIGINAL_COMMIT=25ab31a

# The flags of setup.py (no -march=native), for both versions.
FLAGS=(-std=c++23 -O3 -DNDEBUG -fomit-frame-pointer -flto -ffp-contract=off -pthread)
CASES=("unrooted none" "unrooted gw" "unrooted strong" "rooted gw" "rooted strong")

mkdir -p "$WORK"
LOG="$WORK/build.log"
: > "$LOG"
trap 'echo "Error (line $LINENO); end of $LOG:" >&2; tail -n 20 "$LOG" >&2' ERR
RESULTS="$WORK/results.txt"
[ "$APPEND" = 1 ] || : > "$RESULTS"

IMPLS=(current)
[ "$SKIP_ORIGINAL" = 1 ] || IMPLS+=(original)

if [ "$SKIP_PYTHON" != 1 ] && ! "$PYTHON" -c "import numpy, pybind11" 2>/dev/null; then
    echo "Error: $PYTHON cannot import numpy and pybind11 (set PYTHON, or SKIP_PYTHON=1)." >&2
    exit 1
fi

echo "--- Building in $WORK (log: $LOG)"
"$CXX" "${FLAGS[@]}" -I"$REPO/include" "$HERE/e2e.cc" "$REPO"/src/*.cc "$REPO"/src/pruning/*.cc \
    -o "$WORK/e2e_current" >> "$LOG" 2>&1
"$CXX" "${FLAGS[@]}" -I"$REPO/include" "$HERE/core_split.cc" "$REPO"/src/*.cc "$REPO"/src/pruning/*.cc \
    -o "$WORK/core_split" >> "$LOG" 2>&1

if [ "$SKIP_PYTHON" != 1 ]; then
    rm -rf "$WORK/py_current" "$WORK/build_current"
    (cd "$REPO" && "$PYTHON" setup.py build_ext --build-lib "$WORK/py_current" \
        --build-temp "$WORK/build_current") >> "$LOG" 2>&1
fi

if [ "$SKIP_ORIGINAL" != 1 ]; then
    if ! git -C "$REPO" cat-file -e "$ORIGINAL_COMMIT^{commit}" 2>/dev/null; then
        echo "Error: commit $ORIGINAL_COMMIT (original package) not found (or SKIP_ORIGINAL=1)." >&2
        exit 1
    fi
    rm -rf "$WORK/original"
    mkdir -p "$WORK/original"
    git -C "$REPO" archive "$ORIGINAL_COMMIT" src | tar -x -C "$WORK/original"
    ORIG="$WORK/original/src"
    "$CXX" "${FLAGS[@]}" -DORIGINAL -I"$ORIG" "$HERE/e2e.cc" "$ORIG/pcst_fast.cc" \
        -o "$WORK/e2e_original" >> "$LOG" 2>&1
    if [ "$SKIP_PYTHON" != 1 ]; then
        # The original binding uses PYBIND11_PLUGIN, removed in pybind11 3.0 (its bundled
        # pybind11 predates Python 3.13): only that block is replaced.
        "$PYTHON" - "$ORIG/pcst_fast_pybind.cc" <<'EOF'
import re, sys
path = sys.argv[1]
source = open(path).read()
source, count = re.subn(r"PYBIND11_PLUGIN\(pcst_fast\) \{.*?return m\.ptr\(\);\s*\}",
                        'PYBIND11_MODULE(pcst_fast, m) {\n'
                        '  m.doc() = "A fast algorithm for the PCSF problem.";\n'
                        '  m.def("pcst_fast", &pcst_fast, "Runs the pcst_fast algorithm.");\n}',
                        source, flags=re.S)
if count != 1:
    sys.exit("PYBIND11_PLUGIN block not found in " + path)
open(path, "w").write(source)
EOF
        mkdir -p "$WORK/py_original"
        read -r -a PY_INCLUDES <<< "$("$PYTHON" -c "import pybind11, sysconfig; print('-I' + pybind11.get_include(), '-I' + sysconfig.get_paths()['include'])")"
        EXT_SUFFIX=$("$PYTHON" -c "import sysconfig; print(sysconfig.get_config_var('EXT_SUFFIX'))")
        "$CXX" "${FLAGS[@]}" -fPIC -shared "${PY_INCLUDES[@]}" "$ORIG/pcst_fast_pybind.cc" "$ORIG/pcst_fast.cc" \
            -o "$WORK/py_original/pcst_fast$EXT_SUFFIX" >> "$LOG" 2>&1
    fi
fi

trap - ERR

# One measurement at a time (timings and memory in separate processes), current and original
# alternating case by case.
echo "--- Measuring (results: $RESULTS)"
for width in $SIZES; do
    for case in "${CASES[@]}"; do
        read -r mode pruning <<< "$case"
        for impl in "${IMPLS[@]}"; do
            reps=$REPS_CURRENT
            [ "$impl" = original ] && reps=$REPS_ORIGINAL
            line="cpp $width $mode $pruning $impl"
            echo "$line time $("$WORK/e2e_$impl" "$width" "$mode" "$pruning" "$reps")" | tee -a "$RESULTS"
            echo "$line rss $("$WORK/e2e_$impl" "$width" "$mode" "$pruning" 1)" | tee -a "$RESULTS"
            if [ "$SKIP_PYTHON" != 1 ]; then
                line="py $width $mode $pruning $impl"
                echo "$line time $("$PYTHON" -I "$HERE/py_bench.py" "$WORK/py_$impl" "$width" "$mode" "$pruning" "$reps")" | tee -a "$RESULTS"
                echo "$line rss $("$PYTHON" -I "$HERE/py_bench.py" "$WORK/py_$impl" "$width" "$mode" "$pruning" 1)" | tee -a "$RESULTS"
            fi
        done
    done
    if [ "$SKIP_PYTHON" != 1 ]; then
        echo "py $width - - current baseline $("$PYTHON" -I "$HERE/py_bench.py" "$WORK/py_current" "$width" unrooted none 0)" | tee -a "$RESULTS"
    fi
    echo "split $width unrooted - current time $("$WORK/core_split" "$width" unrooted 7)" | tee -a "$RESULTS"
done

echo
python3 "$HERE/tables.py" "$RESULTS"
