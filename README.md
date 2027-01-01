# WienX

A Rust electronic-structure platform with the scientific scope of WIEN2k (LAPW/APW+lo) as its goal, and
WienX Studio as its interface. The permanent instructions for the project are in [MASTER_PROMPT.md](MASTER_PROMPT.md).

**Status: v0.1 in progress.** WienX runs a self-consistent calculation, without spin polarization or with it (collinear; ferromagnetic or antiferromagnetic start, fixed spin moment), from the
structure of a project or a WIEN2k struct file, on the command line (`wienx init`, `wienx scf`) and from the application (Job Manager), and
reproduces WIEN2k 24.1 on the cases it was compared on. Around that cycle it optimizes the volume of a cell (a series of
volumes with the Birch-Murnaghan equation of state, as `x optimize` and `eosfit`), the ratio c/a of hexagonal, rhombohedral and tetragonal cells at constant volume (a series of ratios with a polynomial fit), volume and c/a together (a grid with the harmonic surface of `parabolfit_lapw`) and the atomic positions (total
forces as WIEN2k computes them, steps by BFGS, L-BFGS or conjugate gradients of its own); it runs calculations with Hubbard U on d and f shells (LDA+U as `runsp_lapw -orb`, spin-polarized, with forces and position optimization); with Phonopy installed beside it, it calculates phonons by finite displacements (dispersion, density of states, thermal properties, modes at the zone centre by symmetry; Born effective charges from Berry phases, with them the infrared intensities at the zone centre, and the LO-TO splitting and the static dielectric constant if the dielectric constant of the electrons is given or calculated from the bands; on request the Raman activities of the modes at the zone centre, far from resonance, from the dielectric tensor of displaced cells); it calculates optical properties as `optic`, `joint` and `kram` do (momentum matrix elements, dielectric function, conductivity, absorption, loss function, reflectivity), and the application plots these spectra for a calculation that has converged (independent particles; for a metal with the calculated plasma frequency, summed on a finer k-mesh of its own by k·p, and with the Drude term if its damping is given; on request the transitions between the bands are summed on a finer k-mesh by k·p as well); it has no
forces with spin-orbit coupling, and spin-orbit coupling only as single programs (`wienx lapwso`, `wienx lapw2 -so`), not in the cycle; band structures, densities of states and optical spectra follow a converged cycle. What exists:

- the application layer: projects, structure editing and validation, CIF and WIEN2k struct import, a symmetry
  search, hardware detection, a numerical verification run, calculations as jobs, one API for desktop and server;
- the engine programs of the cycle and of its initialisation, each compared with its original on the same
  inputs: `nn`, `symmetry`, `kgen`, `lstart`, `lcore`, `dstart`, `lapw0`, `lapw1`, `lapw2`, `mixer` (straight
  mixing and MSR1), `init` (`init_lapw -b`), `scf` (`run_lapw`).

[STATUS.md](STATUS.md) says what is done and how it was checked; [FEATURE_MATRIX.md](FEATURE_MATRIX.md) lists
every capability with its status.

This code derives in part from WIEN2k under permission from its authors, as stated by the project owner. Keep
it private: no public repository, no distribution, until written permission covers that
([DECISIONS.md](DECISIONS.md), D-002).

## Run the application

```
cargo build --release
(cd frontend && npm install && npm run build)
target/release/wienx-desktop                             # the desktop window
target/release/wienx-server --frontend frontend/dist     # or: a browser at http://127.0.0.1:7878
tools/package.sh                                         # Debian package in target/release/bundle/deb: the
                                                         # application and the command-line programs (wienx)
# install on a test system: sudo apt install "./WienX Studio_0.1.0_amd64.deb"   (apt fetches libwebkit2gtk-4.1-0
# and libgtk-3-0 if they are missing); start "WienX Studio" from the menu or wienx-desktop; remove: sudo apt remove wien-x-studio
tools/check.sh                                           # every quality gate
```

The desktop window opens no network port. The server listens on the loopback interface only. Data goes to
`$WIENX_HOME`, by default `~/.local/share/wienx`. Building needs the packages listed in DECISIONS.md, D-013.

## Layout

| Folder | Content |
|---|---|
| `apps/` | `wienx-desktop` (Tauri window), `wienx-server` (local HTTP service), `wienx-cli` (engine programs) |
| `crates/core`, `crates/numerical` | constants, Fortran-compatible I/O, special functions, radial meshes; linear-algebra contract |
| `crates/scientific` | structure model, symmetry, k-meshes, atomic solvers, exchange-correlation, potential, LAPW eigenproblem, densities, mixing, initialisation, cycle |
| `crates/runtime`, `crates/application`, `crates/interfaces` | hardware, project storage, engine commands (`wienx-workflow`), jobs, the application API |
| `frontend/` | WienX Studio (React, TypeScript) |
| `validation/` | comparisons with the original WIEN2k programs |
| `.reference/` | the original WIEN2k built with gfortran, for comparisons (not in git) |

## Build and test

```
cargo test --workspace
cargo run --bin wienx -- struct check FILE.struct
```

## Engine programs

Each command reads and writes the files of a case, like the program it replaces. Options are given on the command line instead of being asked for. Run `wienx` without arguments for the full list.

```
wienx nn CASE                    # x nn
wienx spheres CASE [-setrmt] [-rmt 1:Si:2.10,2:O:1.60] [-nn F]   # radii by hand, checked by nn; one line of JSON
wienx sgroup CASE                # x sgroup
wienx sgroup CASE -tol 0.0002 -exact   # not in WIEN2k: positions rounded to 4 decimals made exact for their symmetry
wienx symmetry CASE              # x symmetry
wienx kgen CASE -n 1000 -shift   # x kgen
wienx lstart CASE -xc PBE -ecut -6   # x lstart
wienx lcore CASE [-up|-dn]       # x lcore
wienx dstart CASE [-up|-dn] [-fft] [-super] [-lcore]   # x dstart
wienx lapw0 CASE                                       # x lapw0 (LDA, PBE, PBEsol); spin-polarized if CASE.clmup/clmdn exist
# spin-polarized: wienx init CASE -sp [-moments ud...], then wienx scf CASE (as init_lapw -sp and runsp_lapw);
# fixed spin moment: wienx scf CASE -fsm M (as runfsm_lapw -m M)
# forces: wienx scf CASE -fc 1 (as run_lapw -fc 1: total forces in CASE.scf, lines :FOR and :FGL, mRy/bohr)
# atomic positions: wienx calculate CASE -positions bfgs -fmax 2 [-fix 1,3] [-fixz 0,0.25] -init ... -scf ...
#   (not a program of WIEN2k: an optimizer of WienX around the cycle; CASE.outputmin, CASE_start.struct)
# antiferromagnet with the symmetry between the spins: wienx afminput CASE -find looks for the operation between
#   the spins (or it is given: -shift 0.5,0.5,0.5, -op "R R R T; R R R T; R R R T", or CASE.struct_supergroup)
#   and writes the rules CASE.inclmcopy, then wienx scf CASE -afm (as
#   afminput and runafm_lapw); wienx clmcopy CASE [-sum] and wienx struct_afm_check CASE are its two programs
# wienx instgen CASE [-up|-dn|-nm|-ask LETTERS]: atomic configurations with a moment for each atom (instgen_lapw)
# single programs: wienx lapw1 CASE -up, -dn; wienx lapw2 CASE -up, -dn; wienx lcore CASE -up, -dn; wienx mixer CASE
# band structure of a converged calculation: wienx bands CASE [-points N] [-corners 'GAMMA 0 0 0, X 1/2 0 0 | ...']
# (path, case.insp, lapw1 -band, spaghetti; writes CASE.spaghetti_ene, CASE.bands.agr, CASE.bands.json);
# single steps: wienx kpath CASE, wienx lapw1 CASE -band, wienx spaghetti CASE [-up|-dn]
# (the path is that of the lattice and, for a crystal of lower symmetry, the lines it needs besides; -lattice: the first alone)
# irreducible representations of the states (also part of wienx bands): wienx irrep CASE [-up|-dn]
# (writes CASE.irrep and CASE.outputir; wienx spaghetti then also writes CASE.spaghetti_links)
# weighted by a partial charge ("fat bands"): wienx bands CASE -atom 1 -part p (also runs wienx lapw2 CASE -band)
# densities of states of a converged calculation: wienx dos CASE [-emin E] [-emax E] [-step E] [-smooth E] [-int]
# (case.int, lapw2 -qtl, tetra; writes CASE.qtl, CASE.dos1, CASE.dos1ev, ..., CASE.dos.json;
# -numk N: on a k-mesh of its own, the files of the mesh of the cycle stay as they are; lapw1 is then asked
# for more eigenvalues than case.in1 says where the curves would end below -emax, or for those of -de E);
# single steps: wienx lapw2 CASE -qtl [-up|-dn], wienx tetra CASE [-up|-dn]
# both for a calculation that has converged, with a record of events (what a job runs when it is asked later):
# wienx calculate CASE [-events FILE] -post [-bands OPTIONS...] [-dos OPTIONS...]
wienx coulomb CASE                                     # only the Coulomb part of lapw0: writes CASE.vcoul
wienx lapw1 CASE [-c] [-nohns]                         # x lapw1 [-c] without spin polarization: energy, vector, scf1, nsh
wienx lapw2 CASE -fermi [-c]                           # x lapw2 -fermi (TETRA, TEMP, TEMPS): weight, first part of scf2
```

The exit code is 0 if all is well, 1 if the result needs attention (atoms regrouped, inconsistent symmetry) and 2 for unusable input. The `x` and `init_lapw` scripts do not call these commands yet.

## Validation scripts

| Script | Purpose |
|---|---|
| `validation/make_golden.sh` | Recomputes test values from the original Fortran routines |
| `validation/check_struct_interop.sh` | Checks that the original `nn` and `symmetry` treat Rust-written struct files the same |
| `validation/compare_nn.sh`, `compare_symmetry.py`, `compare_kgen.py` | Compare the Rust programs with the originals on every bundled structure. Add a folder to include more |
| `validation/compare_atoms.py WORKDIR` | Compares `lstart` and `lcore` with the originals for all elements, in about 30 seconds |
| `validation/compare_dstart.py WORKDIR` | Compares `dstart` with the original (rebuilt in WORKDIR with one variable initialised and scalar math) on real and synthetic crystals of every lattice type |
| `validation/make_structs.py DIR` | Writes about 500 test structures covering all point groups and lattice types |
| `validation/run_reference_case.sh` | Runs a full SCF with the original programs |
| `validation/compare_atpar.py`, `compare_coors.py`, `compare_hs.py`, `compare_lapw1.py WORKDIR [FILTER]` | Compare `lapw1` with the original step by step: atomic part, plane-wave lists, overlap and Hamiltonian matrices, and the files of complete runs. They build an instrumented copy of the original in WORKDIR |
| `validation/compare_fermi.py WORKDIR [FILTER]` | Compares the Fermi energy and the weights of `wienx lapw2 -fermi` with the original lapw2 in its mode FERMI, byte for byte, over many structures and variants of the input |
| `validation/compare_threads.sh CASEDIR WORKDIR [THREADS...]` | Runs `wienx lapw1` and `wienx lapw2` on the files of a calculation with one thread and with several, and compares every file they write byte for byte |
| `validation/scf_with_wienx.sh FILE.struct WORKDIR lapw0,lapw1` | Runs a full SCF of the original twice, once with the named programs replaced by WienX commands, and compares every iteration |
| `validation/compare_spin.py WORKDIR` | `wienx lapw2 -up/-dn` against the original on spin-polarized cases (potentials and eigenvectors from WienX) |
| `validation/compare_tetra.py WORKDIR CASEDIR...` | `wienx lapw2 -qtl` and `wienx tetra` against `x lapw2 -qtl` and `x tetra` on converged calculations of the original, with every `ISPLIT` and eight versions of `case.int` |
| `validation/compare_fatbands.py WORKDIR CASEDIR...` | `wienx lapw2 -band`, `wienx spaghetti` with atoms in `case.insp` and `wienx bands -atom` against `x lapw2 -band -qtl` and `x spaghetti` on converged calculations of the original |
| `validation/compare_bands.py WORKDIR [CASEDIR...]` | `wienx lapw1 -band`, `wienx spaghetti` and `wienx bands` against `x lapw1 -band` and `x spaghetti` on crystals of all lattice types and on converged calculations |
| `validation/compare_kpath.py WORKDIR [SEED]` | the usual paths of `wienx kpath` on about 400 cells drawn at random: every corner in the first Brillouin zone of its lattice, and names and lines as the tables of the Atomic Simulation Environment (needs the Python packages `ase` and `numpy`, which are no part of WienX) |
| `validation/compare_irrep.py WORKDIR [CASEDIR ...]` | `wienx irrep` against `x irrep` on the same eigenvectors (files identical but for the date), after `wienx lapw1`, and the lines that `wienx spaghetti` draws with `case.irrep` against a copy of the original that reports its lines (`.reference/SRC_spaghetti_links`) |
| `validation/validate_kpath_symmetry.py WORKDIR` | the lines `wienx kpath` adds for a crystal of lower symmetry than its lattice, by eigenvalues of `wienx lapw1` on all images of every line of the lattice's path: every kind of line must be on the path, no added line may equal another |
| `validation/compare_instgen.py WORKDIR` | `wienx instgen` against `instgen_lapw` for every element with `-up`, `-dn`, `-nm` and `-ask` |
| `validation/compare_clmcopy.sh WORKDIR [-golden]` | `wienx clmcopy` against the original on the test cases of `afminput` (NiO, CuO, Cr) and on a small case with a record of `lapw2` and forces; the original is also built with double-precision phases for it |
| `validation/compare_forces.py WORKDIR [CASES] [-keep]` | Forces: `wienx lapw2` in mode `FOR` (`:FVA`, `:FSU`) and the total-force lines of `wienx mixer` against the original on 14 cases, on the original's eigenvectors and on WienX's own |
| `validation/compare_relax.py WORKDIR [cycle\|difference\|methods]` | `wienx scf -fc` against `run_lapw -fc`; the force against the energy difference of displaced cells; `wienx calculate -positions` with the three methods on a cell with six free coordinates (about 8 minutes) |
| `validation/compare_orb.py WORKDIR [prepare\|orb\|lapw1\|lapw2\|mixer\|cycle] [-cases a,b]` | Hubbard U: `wienx orb`, `lapw1 -orb`, `lapw2 -orb`, `mixer -orb` on the files of four iterations of `runsp_lapw -orb` of the original, and `wienx scf -orb` as a whole, on six cases (`prepare` runs the original; `JOBS` bounds the cases at a time) |
| `validation/compare_phonons.py WORKDIR [si] [mg] [gete]` | Phonons (needs Phonopy, `WIENX_PHONOPY_PYTHON`): `wienx calculate -phonons` on silicon, its displaced cell in the original (`init_lapw`, `run_lapw -fc`), the forces file against the one of Phonopy's own WIEN2k interface; the forces in Phonopy's axes against a cycle without symmetry for a hexagonal lattice, and the sum of the forces carried to equivalent atoms for a rhombohedral one |
| `validation/compare_spheres.py WORKDIR` | Sphere radii given by hand (`wienx spheres -rmt`) and nn with the factors 1.5, 2 and 3 against `nn` of WIEN2k on struct files with the same radii written independently: output file and every number of the answer. |
| `validation/compare_phonopy_versions.py WORKDIR PYTHON [PYTHON ...]` | The Phonopy helper with several versions of Phonopy and spglib (one interpreter each; `tools/phonopy-requirements.txt` names the validated environment and the others tested): the same answers from the same requests of finished calculations. |
| `validation/compare_raman.py WORKDIR [si] [flow] [zno]` | Raman activities: the element of the dielectric tensor that a displacement makes against `optic`, `joint`, `kram` of WIEN2k; its convergence; the workflow on silicon and ZnO (needs Phonopy). |
| `validation/compare_afminput.sh WORKDIR [-golden]` | `wienx afminput` against the original (unchanged, and with its defect D-33 mended) on its three test cases and on Cr, FeF2 in two cells and MnTe; the rules of both are also tested on the densities of `dstart` (`afminput_density.py`) |
| `validation/compare_spin_mixer.py WORKDIR` | `wienx mixer` with two spins against the comparison build of the original: `PRATT`, first `MSR1` step, superposed core, equal spins |
| `validation/scf_with_lapw0.sh FILE.struct WORKDIR` | Runs a full SCF of the original twice, once with `wienx lapw0` in place of its `lapw0`, and compares the energies of every iteration |
| `validation/compare_init.py WORKDIR` | Compares `wienx init` with `init_lapw -b` in all files it writes, over 162 structures and eleven sets of options (two with `-sp`); with `PREC=1` at the precisions 2 and 3; with `SETRMT=1` after `setrmt`, with `SGROUP=1` after writing each structure atom by atom and running `sgroup` and `setrmt` (the way of a calculation from the structure of a project) |
| `validation/build_sgroup_reference.sh`, `validation/compare_sgroup.py WORKDIR [FILTER]` | Builds the original `sgroup` without optimisation and compares `wienx sgroup` with it on about 5400 struct files, among them three for each of the 230 space groups; `TOL=0.001` in the environment sets another tolerance on both sides |
| `validation/validate_continue.py STRUCT WORKDIR [OPTIONS]` | Runs a calculation to its end, then again with the engine killed at nine different moments and continued with `-continue`; each must converge to the energy of the uninterrupted one, and after a kill in the initialisation give the same `case.scf` |
| `validation/validate_memory.py WORKDIR [FILTER]` | Compares `wienx estimate` with the measured memory of calculations on the example struct files of WIEN2k (three settings each). Keeps within `JOBS` x `CAP_MIB` of memory (3 x 2048 MiB by default): what is estimated above the cap is not started, and a process above it is ended |
| `validation/validate_exact.py WORKDIR [FILTER]` | Checks the step that makes rounded positions exact: about 1500 structures with a known exact form are spoiled in three ways and must come back with their space group, be left unchanged by the original `sgroup`, pass `setrmt` and `init`, and keep their neighbour distances |

They need `../wien2k-src` (unpacked source) and all but the first and `make_structs.py` need `../wienx/.reference` (original programs built with gfortran by `build_reference.sh`).
