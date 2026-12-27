#!/usr/bin/env python3
"""Energy of the input of the report (two pairs of water molecules and a Pt slab) for three values of VERLET_SKIN, from the outputs in runs/."""
import os
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
MEV = 27211.386245988  # meV per hartree
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial"], "font.size": 10})


def energy(folder):
    text = open(f"{HERE}/runs/1_user_water_pairs_Pt/{folder}/run.out", encoding="utf-8").read()
    return MEV * float(re.findall(r"ENERGY\| Total FORCE_EVAL.*?(-?\d+\.\d+)\s*$", text, re.M)[-1])


skins = [0, 1, 2]
before = [energy(f"skin{s}_both/before") for s in skins]
after = [energy(f"skin{s}_both/after") for s in skins]
reference = [energy(f"skin{s}_manybody/after") + energy(f"skin{s}_pair/after") for s in skins]
print(before, after, reference)
fig, ax = plt.subplots(figsize=(4.6, 3.2), constrained_layout=True)
ax.plot(skins, reference, color="black", lw=4, alpha=0.35, label="Tersoff and pair potentials in separate runs")
ax.plot(skins, before, "s--", color="tab:red", label="one run, before the fix")
ax.plot(skins, after, "o-", color="tab:blue", lw=1.2, label="one run, with the fix")
ax.set(xlabel="VERLET_SKIN (Å)", ylabel="energy (meV)", xlim=(-0.2, 2.2), ylim=(0, 2500))
ax.xaxis.set_major_locator(plt.MultipleLocator(1))
ax.yaxis.set_major_locator(plt.MultipleLocator(500))
ax.grid(True, color="0.85", linewidth=0.5)
ax.set_axisbelow(True)
ax.legend(loc="upper right", frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1)
fig.savefig(f"{HERE}/input_of_the_report_energy.png", dpi=200)
