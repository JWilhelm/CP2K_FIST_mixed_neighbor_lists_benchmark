# CP2K FIST: lost neighbor pairs when a many-body potential is combined with pair potentials

Benchmark for the CP2K pull request that changes two conditions in `src/fist_neighbor_lists.F` (`change.patch`). The problem was reported in the CP2K mailing list: https://lists.cp2k.org/archives/cp2k-user/2019-February/011292.html

FIST builds one neighbor list for all potentials. Tersoff, Siepmann, GAL19, GAL21 and other many-body potentials need each pair of atoms twice (a-b and b-a), pair potentials and the real-space part of the Ewald sum need it once. If one pair of elements uses a many-body potential, part of the atom pairs that need only one entry was lost, and in a cell shorter than the cutoff the pair of an atom with its own periodic image was counted once instead of twice.

![Energy of the input of the report for three values of VERLET_SKIN](input_of_the_report_energy.png)

Energy of the input of the report (two pairs of H₂O molecules and a Pt slab), `plot_input_of_the_report.py`.

## Test set (`runs`)

| system | many-body potential | pair potentials |
|---|---|---|
| 1 input of the report: 4 H₂O and a Pt slab | Tersoff O-Pt | Lennard-Jones and Williams O-O |
| 2 226 H₂O on Pt(111) | GAL21 O-Pt | Lennard-Jones O-O, point charges |
| 3 226 H₂O on Pt(111) | GAL19 O-Pt | Lennard-Jones O-O, Williams Pt-H, point charges |
| 4 64 H₂O on graphene | Tersoff C-C | Lennard-Jones O-O and C-O, point charges |
| 5 Ar on Si, cell edge 5.43 Å, cutoff 10 Å | Tersoff Si-Si | Lennard-Jones Ar-Ar and Si-Ar |

Each system runs with `VERLET_SKIN` 0, 1 and 2 Å, and each of these three times: `both` (all potentials), `manybody` (only the many-body potential) and `pair` (only the pair potentials and charges; here the error cannot occur). E(manybody) + E(pair) is the reference for `both`. For systems 1 and 5 a direct sum over all pairs of atoms, written independently of CP2K in `make_table.py`, gives the same pair energy within 0.02 meV (CP2K interpolates the potentials with splines).

The numbers test the code, not the physics of the interfaces: the force-field parameters come from the CP2K regtests or are simple plausible values.

## Result

- [table_all_cases.md](table_all_cases.md): current CP2K master (`before`) wrong in 15 of 15 runs, with the change (`after`) right in 15 of 15: energy, forces and stress. (GAL19 has no stress tensor in CP2K.)
- `after1` in the run folders: only the first of the two conditions changed. The Ar on Si cell is then still wrong by 5 meV, so both changes are needed. (The new CP2K regtest `Si_Ar_tersoff_lj.inp` is a simpler system with two atoms, `regtest_two_atoms`: its energy is wrong when either change is missing.)
- The CP2K regtests `Fist/regtest-16/test_gal19.inp` and `test_gal21.inp` have the force field of water in a `FORCE_EVAL` of its own. The energy of `test_gal19.inp` changes in the eighth digit, because some Pt-H pairs (Williams potential, in the same `FORCE_EVAL` as GAL19) were missing: without the Williams potential the energy is the same before and after the change. `test_gal21.inp` has no pair potential next to GAL21 and does not change.
- `regtest_gal19`: check of the new reference value of `test_gal19.inp` in two ways. (1) Pt-H energy in Ha from E(both) - E(only GAL19), and from E(only Williams) - E(neither), where the error cannot occur; `EPS_SPLINE` 1E-7 is the default. (2) `check_gal19.py`: direct sum over all Pt-H pairs and images without CP2K, without splines; the cutoff is that of the real-space Ewald sum (9.64 Å), which CP2K uses for all pairs when it is larger than `RCUT` (8 Å).

  | `EPS_SPLINE` | both, before | both, after | only Williams | direct sum |
  |---|---|---|---|---|
  | 1E-7 | 0.029655791994 | 0.029655875897 | 0.029655875897 | |
  | 1E-11 | 0.029673130601 | 0.029673387935 | 0.029673387935 | 0.029673391038 |

- `user_as_uploaded_before`, `user_as_uploaded_after`: outputs of the unchanged input of the report (`RUN_TYPE DEBUG`: forces of all 588 atoms compared with -dE/dx). The numerical and analytical forces agree in both versions, because the lost pairs are missing in the energy as well; but without the change atoms 7-12 (the second pair of molecules) feel no force.
- `debug`: forces and stress against numerical derivatives with the change (systems 4 and 5).
- [table_run_times.md](table_run_times.md): five runs before and after. `plain_large` has 31,320 atoms, 10 MD steps and only pair potentials; energies, time and memory do not change there.

## Run it again

The attachments of the report (`md.inp`, `bonded.inc`, `coord2.inc`, `LJ.inc`) are in `input_of_the_report` (posted by P. Clabaut in the CP2K mailing list, link above).

    python3 make_inputs.py <CP2K source tree> input_of_the_report runs
    export CP2K_DATA_DIR=<CP2K source tree>/data
    ./run_all.sh <folder with cp2k.psmp> after runs/*/*
    python3 make_table.py input_of_the_report runs before after        # "-" instead of the folder: without the direct sum for system 1

`before`: CP2K master of 27 December 2026, commit bd889df7c8; `after`: the CP2K master a few commits later (d4d3697573) with the final change (the revision printed in the outputs is a local commit). The runs in `timing`, `debug` and `user_as_uploaded_after` were made with the first version of the change on bd889df7c8; afterwards only comments and the order of two conditions in one `IF` changed. GCC 14.3, AMD EPYC (Zen 3), 2 MPI ranks (run times: 4), 1 thread. Account name, host names and cluster paths in the outputs were replaced with `neutral_paths.py`.

Inputs that stopped with an input error or did not converge in a first attempt were corrected and run again; the outputs show the last attempt.

Run time of the CP2K regtests (slowest of ten runs, 2 MPI ranks x 2 threads, wall time of the whole command): `Si_Ar_tersoff_lj.inp` 0.7 s, `test_gal19.inp` 0.9 s before and after.
