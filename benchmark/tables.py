"""Prints the benchmark tables of NOTES.md from the results of run.sh (standard library only).

usage: tables.py <results.txt>

When a case was measured several times (run.sh with APPEND=1), its time is the median of the
medians and its memory the median of the measurements. Checks that both versions return the same
subgraph on every case (same hash).
"""
import collections
import statistics
import sys

CASES = [("unrooted", "none"), ("unrooted", "gw"), ("unrooted", "strong"),
         ("rooted", "gw"), ("rooted", "strong")]


def size_label(value):
    """2 significant digits: 319200 -> 320k, 1998000 -> 2M."""
    for unit, scale in (("M", 1_000_000), ("k", 1_000)):
        if value >= scale:
            scaled = float(f"{value / scale:.2g}")
            return f"{scaled:g}{unit}"
    return str(value)


def graph_label(width):
    nodes = width * width
    edges = 2 * width * (width - 1)
    return f"{size_label(nodes)} nodes / {size_label(edges)} edges"


def seconds(value):
    return f"{value:.2f} s" if value < 10 else f"{value:.1f} s"


def main():
    times = collections.defaultdict(list)
    rss = collections.defaultdict(list)
    hashes = collections.defaultdict(set)
    baseline = {}
    split = {}
    for line in open(sys.argv[1]):
        fields = line.split()
        if len(fields) < 6:
            continue
        lang, width, mode, pruning, impl, kind = fields[:6]
        values = dict(zip(fields[6::2], fields[7::2]))
        width = int(width)
        if kind == "baseline":
            baseline[width] = int(values["maxrss_mb"])
        elif lang == "split":
            split[width] = {k: float(v) for k, v in values.items()}
        else:
            key = (lang, width, mode, pruning, impl)
            if kind == "time":
                times[key].append(float(values["median"]))
            else:
                rss[key].append(int(values["maxrss_mb"]))
            hashes[(lang, width, mode, pruning)].add(values["hash"])

    widths = sorted({key[1] for key in times})
    for lang, title in (("cpp", "C++ API"), ("py", "Python API")):
        if not any(key[0] == lang for key in times):
            continue
        print(f"{title}:\n")
        print("| Graph | Mode | Original | Current | Speed-up | RAM original | RAM current |")
        print("| :-- | :-- | --: | --: | --: | --: | --: |")
        for width in widths:
            for mode, pruning in CASES:
                key = (lang, width, mode, pruning)
                current = times.get(key + ("current",))
                if not current:
                    continue
                original = times.get(key + ("original",))
                current_time = statistics.median(current)
                original_time = statistics.median(original) if original else None
                rss_current = rss.get(key + ("current",))
                rss_original = rss.get(key + ("original",))
                print(f"| {graph_label(width)} | {mode}, {pruning} | "
                      f"{seconds(original_time) if original_time else '-'} | {seconds(current_time)} | "
                      f"{f'x{original_time / current_time:.1f}' if original_time else '-'} | "
                      f"{f'{statistics.median(rss_original):g} MB' if rss_original else '-'} | "
                      f"{f'{statistics.median(rss_current):g} MB' if rss_current else '-'} |")
        print()

    for width in sorted(baseline):
        print(f"Python process before the call ({graph_label(width)}): {baseline[width]} MB")
    for width in sorted(split):
        parts = split[width]
        print(f"Current version, unrooted, {graph_label(width)}: core {parts['core']:.2f} s, "
              f"GW pruning {parts['gw']:.2f} s, strong pruning {parts['strong']:.2f} s")

    different = sorted(key for key, values in hashes.items() if len(values) > 1)
    if different:
        print("\nDIFFERENT SUBGRAPHS (current vs original):")
        for key in different:
            print("  ", *key)
        sys.exit(1)
    print("\nBoth versions return the same subgraphs on every case measured for both.")


if __name__ == "__main__":
    main()
