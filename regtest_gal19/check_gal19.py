#!/usr/bin/env python3
"""Pt-H Williams energy of the regtest test_gal19.inp from a direct sum over all pairs of atoms and all periodic images, written independently of CP2K.
usage: check_gal19.py <coord-gal19.coord>"""
import sys, numpy as np
bohr, kcal = 0.529177210903, 627.5094740631        # Angstrom, kcal/mol per Hartree
A, B = 3010.3280558906 / kcal, 1 / 0.347004
s1, s2 = 3.0, 4.0                                   # cutoff of the real-space Ewald sum, used by CP2K for all pairs: exp(-s^2)/s^2 = 1E-6, s = alpha*rc, alpha = 0.35 1/Angstrom
for _ in range(60):
    s = (s1 + s2) / 2
    if np.exp(-s**2) / s**2 > 1e-6: s1 = s
    else: s2 = s
rc = max(8.0, s / 0.35)
L = np.array([16.8721334845359721, 19.4822616182002832, 75.0])
at = [l.split() for l in open(sys.argv[1]) if len(l.split()) >= 4]
X = {e: np.array([[float(x) for x in a[1:4]] for a in at if a[0].upper() == e]) for e in ("PT", "H")}
V = lambda r: A * np.exp(-B * r)
d = (X["PT"][:, None] - X["H"][None]).reshape(-1, 3); r = []
for i in range(-2, 3):
    for j in range(-2, 3):
        for k in range(-1, 2): r.append(np.linalg.norm(d + L * [i, j, k], axis=1))
r = np.concatenate(r); r = np.sort(r[r < rc])
print(len(X["PT"]), "Pt,", len(X["H"]), "H,", len(r), "pairs within", rc, "Angstrom, shortest", r[0])
print("energy without / with the shift V(rcut) = 0 (Ha): %.15f %.15f" % (V(r).sum(), (V(r) - V(rc)).sum()))
