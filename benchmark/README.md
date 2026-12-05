# Benchmark

Compares the current version with the original package (commit `25ab31a`, before the
refactoring), end to end (core and pruning), through the C++ API and through the Python API, on
grids with random prizes (30% terminals) and costs and shuffled edge order. The tables of the
Benchmark section of `NOTES.md` come from here.

## Running

```sh
python3.13 -m venv .venv && .venv/bin/pip install numpy "pybind11>=3.0" setuptools wheel  # once
benchmark/run.sh
```

`run.sh` builds both versions in `benchmark/work/` (ignored by git), runs the measurements one
at a time, and prints the tables (`tables.py`). It takes about 25 minutes with the defaults on a
2-vCPU VM: the original package needs ~30 s per call on the 1M-node grid. Nothing else should run
on the machine meanwhile.

Settings (environment variables, see the header of `run.sh`):

| Variable | Default | |
| :-- | :-- | :-- |
| `PYTHON` | `.venv/bin/python` | needs numpy and pybind11 >= 3.0 |
| `CXX` | `g++` | C++23 compiler |
| `SIZES` | `400 1000` | grid widths (160k and 1M nodes) |
| `REPS_CURRENT` / `REPS_ORIGINAL` | `5` / `3` | runs per measurement (the median is kept) |
| `SKIP_ORIGINAL=1` | | only the current version (a few minutes) |
| `SKIP_PYTHON=1` | | only the C++ API |
| `APPEND=1` | | add to the previous results instead of starting over |
| `WORK` | `benchmark/work` | build and results directory |

Short runs on the 160k-node grid are noisy. To re-measure them, add runs to the existing results;
the tables then take the median of the runs of each case:

```sh
for i in 1 2 3; do APPEND=1 SIZES=400 SKIP_ORIGINAL=1 REPS_CURRENT=7 benchmark/run.sh; done
```

`python3 benchmark/tables.py benchmark/work/results.txt` prints the tables again without
measuring anything.

## What is measured

*   `e2e.cc`: one process per measurement, built with the flags of `setup.py` (no
    `-march=native`) for both versions (`-DORIGINAL` for the original). It prints the median time,
    a hash of the sorted result nodes and edges, and the peak resident memory (`ru_maxrss`). The
    memory comes from a separate process running a single call, so it is the memory of one call,
    input graph included.
*   `py_bench.py`: the same through `pcst_fast.pcst_fast(edges, prizes, costs, root, 1, pruning)`,
    with an int64 edge array generated with numpy. The current module is built by `setup.py`. The
    original binding is built against the installed pybind11: its bundled pybind11 predates Python
    3.13, and its `PYBIND11_PLUGIN` block, removed in pybind11 3.0, is replaced by
    `PYBIND11_MODULE` (nothing else changes). The memory includes the interpreter, numpy and the
    input (`baseline` line: the process before the first call).
*   `core_split.cc`: time of the core, GW pruning and strong pruning of the current version,
    measured separately (unrooted).

`tables.py` exits with an error if the two versions return different subgraphs on a case (the
hashes differ).
