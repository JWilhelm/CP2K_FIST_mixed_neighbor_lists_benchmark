#!/usr/bin/env python3
"""Inputs for the neighbour-list test: many-body potential for some pairs of elements + pair potential for others.
usage: make_inputs.py <CP2K source tree> <folder with md.inp, bonded.inc, coord2.inc and LJ.inc, the attachments of the report in the mailing list> <output folder>
Every system is written three times: 'both' (one run with both potentials), 'manybody' (many-body potential only) and
'pair' (pair potentials and charges only, no full neighbour list anywhere). E(manybody) + E(pair) is the reference for 'both'."""
import os, sys, re
src, user, out = [os.path.abspath(p) for p in sys.argv[1:4]]
SKINS = {"skin0": 0.0, "skin1": 1.0, "skin2": 2.0}
GCN = open(f"{src}/tests/Fist/regtest-16/gcn.inc").read()

def write(name, ff, cell, coord, poisson, topo="", spline="", stress="ANALYTICAL"):
    for skin, s in SKINS.items():
        for part in ("both", "manybody", "pair"):
            body = ff(part)
            d = f"{out}/{name}/{skin}_{part}"; os.makedirs(d, exist_ok=True)
            open(f"{d}/coord.inc", "w").write(coord)
            open(f"{d}/run.inp", "w").write(f"""&GLOBAL
  PROJECT run
  RUN_TYPE ENERGY_FORCE
&END GLOBAL
&FORCE_EVAL
  METHOD FIST
  STRESS_TENSOR {stress}
  &PRINT
    &FORCES
      NDIGITS 12
    &END FORCES
    &STRESS_TENSOR
      COMPONENTS
    &END STRESS_TENSOR
  &END PRINT
  &MM
    &NEIGHBOR_LISTS
      VERLET_SKIN {s}
    &END NEIGHBOR_LISTS
    &FORCEFIELD
{body}
{spline}
    &END FORCEFIELD
{poisson}
  &END MM
  &SUBSYS
{cell}
    &COORD
      @INCLUDE 'coord.inc'
    &END COORD
{topo}
  &END SUBSYS
&END FORCE_EVAL
""")

def charges(q):
    return "".join(f"      &CHARGE\n        ATOM {a}\n        CHARGE {c}\n      &END CHARGE\n" for a, c in q.items())
def lj(a, b, eps, sig, rcut=10):
    return f"        &LENNARD-JONES\n          ATOMS {a} {b}\n          EPSILON {eps}\n          SIGMA [angstrom] {sig}\n          RCUT {rcut}\n        &END LENNARD-JONES\n"
def nonbonded(t): return "      &NONBONDED\n" + t + "      &END NONBONDED\n"
def cell(a, b, c, ang=(90, 90, 90)):
    return f"    &CELL\n      ABC {a} {b} {c}\n      ALPHA_BETA_GAMMA {ang[0]} {ang[1]} {ang[2]}\n    &END CELL"
def spme(gmax): return f"    &POISSON\n      &EWALD\n        EWALD_TYPE SPME\n        GMAX {gmax}\n      &END EWALD\n    &END POISSON"
NOEWALD = "    &POISSON\n      &EWALD\n        EWALD_TYPE NONE\n      &END EWALD\n    &END POISSON"
IGN = "      IGNORE_MISSING_CRITICAL_PARAMS T\n"

# 1. the input of the user (https://lists.cp2k.org/archives/cp2k-user/2019-February/011292.html), only RUN_TYPE and the skin changed
bonded = open(f"{user}/bonded.inc").read(); ljinc = open(f"{user}/LJ.inc").read()
def ff_user(part):
    t = "      MULTIPLE_POTENTIAL .TRUE.\n" + bonded + "\n" + charges({"O": 0, "Pt": 0, "H": 0})
    md = open(f"{user}/md.inp").read()
    ters, will = (re.search(rf" *&{s}.*?&END {s}\n", md, re.S).group(0) for s in ("TERSOFF", "WILLIAMS"))
    pair = ljinc + "\n" + will
    # epsilon = 0 everywhere in LJ.inc except O O: without it the pair part is zero
    zero = ljinc.replace("EPSILON [kcalmol] 0.102", "EPSILON [kcalmol] 0")
    return t + nonbonded({"both": pair + ters, "manybody": zero + ters, "pair": pair}[part])
write("1_user_water_pairs_Pt", ff_user, cell(75, 33.6, 33.6, (120, 90, 90)), open(f"{user}/coord2.inc").read(), spme("75 35 35"))

# 2., 3. 226 water molecules on Pt(111), GAL21 and GAL19 + TIP3P, regtest-16 in one force evaluation instead of two
r16 = f"{src}/tests/Fist/regtest-16"
def section(fn, name):
    t = open(f"{r16}/{fn}").read(); a = re.search(rf"^ *&{name}\s*$", t, re.M).start()
    e = re.search(rf"^ *&END {name}.*$", t[a:], re.M).end()
    return re.sub(r"@INCLUDE .*", lambda m: GCN, t[a:a + e]) + "\n"
topo = "    &TOPOLOGY\n      &GENERATE\n        BONDPARM_FACTOR 0.95\n      &END GENERATE\n    &END TOPOLOGY"
water = charges({"O": -0.830, "Pt": 0.0, "H": 0.415}); OO = lj("O", "O", "[kcalmol] 0.102", 3.188)
sp = "      &SPLINE\n        EMAX_SPLINE 10\n      &END SPLINE"
def ff_gal(fn, name, pairs=()):
    mb = section(fn, name); pp = OO + "".join(section(fn, n) for n in pairs)
    def f(part):
        q = water if part != "manybody" else charges({"O": 0, "Pt": 0, "H": 0})
        return IGN + "      MULTIPLE_POTENTIAL .TRUE.\n" + q + nonbonded({"both": pp + mb, "manybody": mb, "pair": pp}[part])
    return f
c16 = cell(16.8721334845359721, 19.4822616182002832, 75)
write("2_water_Pt111_GAL21", ff_gal("test_gal21.inp", "GAL21"), c16, open(f"{r16}/coord-gal21.coord").read(), spme("17 20 75"), topo, sp)
write("3_water_Pt111_GAL19", ff_gal("test_gal19.inp", "GAL19", ["WILLIAMS"]), c16, open(f"{r16}/coord-gal19.coord").read(), spme("17 20 75"), topo, sp, "NONE")  # GAL19 has no stress tensor in CP2K

# 4. water film (64 molecules) on graphene: Tersoff for C-C, Lennard-Jones for C-O and O-O, charges on water
def tersoff(fn, a):
    t = open(f"{src}/tests/Fist/regtest-6/{fn}").read()
    for m in re.finditer(r"^ *&TERSOFF.*?&END TERSOFF *$", t, re.M | re.S):
        if re.search(rf"ATOMS {a} {a}\b", m.group(0), re.I): return m.group(0) + "\n"
    raise SystemExit("no Tersoff parameters for " + a)
TC = tersoff("C_tersoff.inp", "C"); TSi = tersoff("SiH_tersoff.inp", "Si")
nx, ny, a = 5, 3, 2.46; bx, by = a, a * 3 ** 0.5
co = "".join(f"C {(i + x) * bx:.6f} {(j + y) * by:.6f} 0.0\n" for i in range(nx) for j in range(ny)
             for x, y in ((0, 0), (0.5, 1 / 6), (0.5, 0.5), (0, 2 / 3)))
def w64():
    for r, _, fs in os.walk(f"{src}/tests/QS"):
        for f in sorted(fs):
            if f == "H2O-64.inp":
                xyz = re.findall(r"^\s*([OH])\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)", open(f"{r}/{f}").read(), re.M)
                if len(xyz) == 192: return [(e, float(x), float(y), float(z)) for e, x, y, z in xyz]
    t = open(f"{src}/benchmarks/QS/H2O-64.inp").read()
    xyz = re.findall(r"^\s*([OH])\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)", t, re.M); assert len(xyz) == 192
    return [(e, float(x), float(y), float(z)) for e, x, y, z in xyz]
W = w64(); L = 12.42; mol = []
Os = [w for w in W if w[0] == "O"]; Hs = [w for w in W if w[0] == "H"]
for o in Os:
    d = sorted((sum(((h[k] - o[k]) - L * round((h[k] - o[k]) / L)) ** 2 for k in (1, 2, 3)), h) for h in Hs)[:2]
    zo = o[3] - L * (o[3] // L)
    mol.append(("O", o[1], o[2], zo))
    for _, h in d: mol.append(("H",) + tuple([o[1], o[2], zo][k - 1] + (h[k] - o[k]) - L * round((h[k] - o[k]) / L) for k in (1, 2, 3)))
co += "".join(f"{e} {x * nx * bx / L if e == 'O' else x + (nx * bx / L - 1) * ox:.6f} {y * ny * by / L if e == 'O' else y + (ny * by / L - 1) * oy:.6f} {z + 3.2:.6f} WAT\n"
              for (e, x, y, z), (ox, oy) in zip(mol, [(mol[3 * (i // 3)][1], mol[3 * (i // 3)][2]) for i in range(len(mol))]))
def ff_graphene(part):
    q = charges({"O": -0.830 if part != "manybody" else 0, "C": 0.0, "H": 0.415 if part != "manybody" else 0})
    pair = lj("O", "O", "[kcalmol] 0.1521", 3.1507) + lj("C", "O", "[kJmol] 0.392", 3.19)
    return IGN + "      MULTIPLE_POTENTIAL .TRUE.\n" + q + nonbonded({"both": pair + TC, "manybody": TC, "pair": pair}[part])
tg = "    &TOPOLOGY\n      CONNECTIVITY OFF\n    &END TOPOLOGY"
write("4_water_graphene_Tersoff", ff_graphene, cell(nx * bx, ny * by, 40), co, spme("13 13 40"), topo, "")

# 5. argon layer on a thin Si slab, cell edge (5.43 Angstrom) shorter than the cutoff (10 Angstrom): atoms see their own images
s = 5.431; co = "".join(f"Si {s * x:.6f} {s * y:.6f} {s * z:.6f}\n" for x, y, z in
    ((0, 0, 0), (.5, .5, 0), (.25, .25, .25), (.75, .75, .25), (.5, 0, .5), (0, .5, .5), (.75, .25, .75), (.25, .75, .75)))
co += f"Ar {s * .25:.6f} {s * .25:.6f} {s * .75 + 3.6:.6f}\nAr {s * .75:.6f} {s * .72:.6f} {s * .75 + 3.8:.6f}\n"
def ff_ar(part):
    pair = lj("Ar", "Ar", "[K_e] 119.8", 3.405) + lj("Si", "Ar", "[K_e] 150.0", 3.6)
    return IGN + "      MULTIPLE_POTENTIAL .TRUE.\n" + charges({"Si": 0, "Ar": 0}) + nonbonded({"both": pair + TSi, "manybody": TSi, "pair": pair}[part])
write("5_argon_Si_small_cell", ff_ar, cell(s, s, 30), co, NOEWALD, tg)
