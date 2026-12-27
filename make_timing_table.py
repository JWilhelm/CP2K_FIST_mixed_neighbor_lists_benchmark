#!/usr/bin/env python3
"""median run time (s) of five runs and memory per MPI rank before and after the change. usage: make_timing_table.py <timing folder>"""
import glob, os, re, statistics as st, sys
print("| run (4 MPI ranks) | version | run time, median (min - max) (s) | neighbor lists, median (s) | largest memory of a rank, median (MB) | last energy (Ha) |\n|---|---|---|---|---|---|")
for d in sorted(glob.glob(sys.argv[1] + "/*")):
    for v in ("before", "after"):
        T, L, M, E = [], [], [], set()
        for r in sorted(glob.glob(f"{d}/{v}_*")):
            t = open(r + "/run.out").read(); T.append(float(re.search(r"^ CP2K  .*?(\S+)$", t, re.M).group(1)))
            L.append(float(re.search(r"^ build_fist_neighbor_lists .*?(\S+)$", t, re.M).group(1)))
            M.append(max(int(x) for x in re.findall(r"^(\d+) kB$", open(r + "/run.err").read(), re.M)) / 1000)
            E.add('%.9f' % float(re.findall(r"(?:ENERGY\| Total FORCE_EVAL.*?|MD\| Potential energy \[hartree\]\s+)(-\d\.\d+(?:E[-+]\d+)?)", t)[-1]))
        print(f"| {os.path.basename(d)} | {v} | {st.median(T):.2f} ({min(T):.2f} - {max(T):.2f}) | {st.median(L):.3f} | {st.median(M):.0f} | {', '.join(sorted(E))} |")
