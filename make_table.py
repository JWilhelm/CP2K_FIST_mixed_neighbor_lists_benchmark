#!/usr/bin/env python3
"""E(both) against E(manybody) + E(pair) and an independent direct sum. usage: make_table.py <folder with the attachments of the report or -> <runs folder> <tag> [<tag> ...]"""
import sys, os, re, math
user, runs, tags = sys.argv[1], sys.argv[2], sys.argv[3:]
Ha = 27211.386245988                                            # meV
def read(d):
    try: t = open(d + "/run.out").read()
    except OSError: return None
    e = re.findall(r"ENERGY\| Total FORCE_EVAL.*?(-?\d+\.\d+(?:E[-+]\d+)?)\s*$", t, re.M)
    f = [list(map(float, m)) for m in re.findall(r"FORCES\|\s+\d+\s+(\S+)\s+(\S+)\s+(\S+)\s+\S+\s*$", t, re.M)]
    s = [list(map(float, m)) for m in re.findall(r"STRESS\|\s+[xyz]\s+(\S+)\s+(\S+)\s+(\S+)\s*$", t, re.M)][:3]
    return (float(e[-1]), f, s) if e else None
def direct_sum(name, d):
    """Lennard-Jones (+ Williams) energy by a plain double loop over atoms and cells, shifted to zero at the cutoff"""
    kcal, A = 1 / 627.5094740631, 1 / 0.529177210903; Ke = 3.166811563e-6
    if name.startswith("1") and (user == "-" or not os.path.exists(d + "/coord.inc")): return None   # coordinates of the report are not copied here
    at = [l.split() for l in open(d + "/coord.inc") if l.strip()]
    if name.startswith("1"):
        wa, wb, wc = (math.prod(map(float, re.search(rf"&WILLIAMS.*?^\s*{k}\s+(\S+)", open(user + "/md.inp").read(), re.S | re.M).group(1).split("*"))) for k in "ABC")
        a, b, c = 75.0, 33.6, 33.6; h = [(a, 0, 0), (0, b, 0), (0, c * math.cos(math.radians(120)), c * math.sin(math.radians(120)))]
        P = {("O", "O"): [("lj", 0.102 * kcal, 3.188), ("w", None, None)]}
    elif name.startswith("5"):
        h = [(5.431, 0, 0), (0, 5.431, 0), (0, 0, 30.0)]
        P = {("Ar", "Ar"): [("lj", 119.8 * Ke, 3.405)], ("Ar", "Si"): [("lj", 150.0 * Ke, 3.6)]}
    else: return None
    def v(p, r):
        if p[0] == "lj": x = (p[2] / r) ** 6; return 4 * p[1] * (x * x - x)
        return wa * Ke * math.exp(-wb * r) - wc * Ke / r ** 6
    e = 0.0; n = range(-3, 4)
    use = [x for x in at if any(x[0] in k for k in P)]
    for i, x in enumerate(use):
        for y in use:
            p = P.get(tuple(sorted((x[0], y[0]))))
            if not p: continue
            for i1 in n:
                for i2 in n:
                    for i3 in n:
                        r = [float(y[k + 1]) - float(x[k + 1]) + i1 * h[0][k] + i2 * h[1][k] + i3 * h[2][k] for k in range(3)]
                        r = math.sqrt(sum(q * q for q in r))
                        if 1e-6 < r < 10.0: e += 0.5 * sum(v(q, r) - v(q, 10.0) for q in p)
    return e
print("| System | skin (Å) | reference E (meV) | " + " | ".join(f"{t}: E - reference (meV) | largest force error (meV/Å) | largest stress error (bar)" for t in tags) + " | direct sum - E(pair) (meV) |\n" + "|---" * (4 + 3 * len(tags)) + "|")
for name in sorted(os.listdir(runs)):
    ds = None
    for skin in ("skin0", "skin1", "skin2"):
        row = []; ref = None
        for t in tags:
            r = {p: read(f"{runs}/{name}/{skin}_{p}/{t}") for p in ("both", "manybody", "pair")}
            if any(x is None for x in r.values()): row.append(f"failed {[p for p in r if r[p] is None]} | | "); continue
            ref = r["manybody"][0] + r["pair"][0]
            F = max(abs(a - b - c) for x, y, z in zip(*(r[p][1] for p in ("both", "manybody", "pair"))) for a, b, c in zip(x, y, z)) * Ha / 0.529177210903
            S = max(abs(a - b - c) for x, y, z in zip(*(r[p][2] for p in ("both", "manybody", "pair"))) for a, b, c in zip(x, y, z)) if r['both'][2] else float('nan')
            row.append(f"{(r['both'][0] - ref) * Ha:.4f} | {F:.4f} | {S:.4f}")
            pr = r["pair"][0]
        if ref is not None and ds is None: ds = direct_sum(name, f"{runs}/{name}/{skin}_pair")
        print(f"| {name} | {skin[4:]} | {ref * Ha if ref is not None else float('nan'):.4f} | " + " | ".join(row) + f" | {'' if ds is None or ref is None else f'{(ds - pr) * Ha:.4f}'} |")
