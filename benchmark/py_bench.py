"""Benchmark of the Python API on grids, for the module found in a given directory.

usage: py_bench.py <module dir> <width> <unrooted|rooted> <none|gw|strong> <calls>

Same kind of grids as e2e.cc, generated with numpy (fixed seed): 30% terminals with prizes uniform
in [0, 100), costs uniform in [1, 50), shuffled int64 edge array; rooted runs use the node n // 2
as root. Prints the median time of `calls` calls in seconds, the size of the result, a hash of the
sorted result nodes and edges, and the peak resident memory of the process (run with calls = 1
for the memory of one call). With calls = 0, only prints the memory before the first call
(interpreter, numpy and input graph).
"""
import hashlib
import resource
import sys
import time

sys.path.insert(0, sys.argv[1])

import numpy as np  # noqa: E402
import pcst_fast  # noqa: E402


def max_rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024


def main():
    width, mode, pruning, calls = int(sys.argv[2]), sys.argv[3], sys.argv[4], int(sys.argv[5])
    rng = np.random.default_rng(42)
    n = width * width
    prizes = np.where(rng.random(n) < 0.3, rng.uniform(0.0, 100.0, n), 0.0)
    ids = np.arange(n).reshape(width, width)
    edges = np.concatenate([
        np.stack([ids[:, :-1].ravel(), ids[:, 1:].ravel()], axis=1),
        np.stack([ids[:-1, :].ravel(), ids[1:, :].ravel()], axis=1),
    ]).astype(np.int64)
    edges = edges[rng.permutation(len(edges))]
    costs = rng.uniform(1.0, 50.0, len(edges))
    root = n // 2 if mode == "rooted" else -1

    if calls == 0:
        print(f"maxrss_mb {max_rss_mb()}")
        return

    times = []
    for _ in range(calls):
        start = time.perf_counter()
        nodes, result_edges = pcst_fast.pcst_fast(edges, prizes, costs, root, 1, pruning, 0)
        times.append(time.perf_counter() - start)
    digest = hashlib.sha1(np.sort(nodes).astype(np.int64).tobytes() + b"|" +
                          np.sort(result_edges).astype(np.int64).tobytes()).hexdigest()[:16]
    print(f"median {sorted(times)[len(times) // 2]:.3f} nodes {len(nodes)} edges {len(result_edges)} "
          f"hash {digest} maxrss_mb {max_rss_mb()}")


if __name__ == "__main__":
    main()
