# Development tasks

State: `done` (with evidence in STATUS.md), `doing`, `todo`, `blocked`.

## Sprint 1 (MASTER_PROMPT.md, part 19)

| No. | Task | State | Where |
|---|---|---|---|
| 1 | Git repository | done | local, no remote |
| 2 | Cargo workspace | done | `Cargo.toml`, `crates/*/*`, `apps/*` |
| 3 | Rust toolchain | done | stable 1.100; `rustfmt.toml` |
| 4 | Core types | done | `wienx-structure::model`, `wienx-core` |
| 5 | Structured errors | done | `thiserror` enums per crate; contract error codes in `wienx-api` |
| 6 | Logging | done | `tracing`; console and `logs/wienx.jsonl` in `wienx-server` |
| 7 | TOML configuration | done | `wienx-project::Settings` |
| 8 | Project metadata | done | `project.toml`, `wienx-project::Store` |
| 9 | SQLite | done | `wienx.sqlite`, schema-versioned |
| 10 | HDF5 abstraction | todo | postponed, DECISIONS D-008 |
| 11 | Structure data model | done | `wienx-structure` |
| 12 | Structure validation | done | `wienx-structure::validation` |
| 13 | Tauri application | done | `apps/wienx-desktop`; `.deb` built by `tools/package.sh` |
| 14 | React frontend | done | `frontend/` |
| 15 | Navigation shell | done | `frontend/` |
| 16 | Dashboard | done | `frontend/` |
| 17 | Project workspace | done | `frontend/` |
| 18 | 3D structure viewer | done | `frontend/` |
| 19 | CIF import | done | `wienx-structure::cif` |
| 20 | Hardware discovery | done | `wienx-resource` |
| 21 | Numerical backend interface | done | `wienx-linear-algebra` |
| 22 | Unit and integration tests | done | `cargo test --workspace`; `npm test`; `tools/e2e` |
| 23 | CI builds | todo | `tools/check.sh` runs every gate locally; no CI service is connected because the repository is local only |
| 24 | Documentation | doing | top-level documents and `docs/` |

## Backlog after v0.1

| Task | Depends on |
|---|---|
| AppImage and RPM packages; test on Debian and Rocky Linux; try on a physical display | – |
| Space-group tables: names for found groups, expansion of CIFs that list only a name | – |
| Struct export from the structure model (sphere radii as `setrmt`, lattice-type detection) | space-group tables |
| Niggli reduction before the symmetry search | – |
| Antiferromagnets, next: the translation between the spins with more than five decimals in `case.inclmcopy` (the format of the original; a translation of a third is written as 0.33333, and `clmcopy` forms its phases from that); `clmcopy` that uses a rule from the first atom to the second and its transpose back (then the refused rules of D-052 (4) can be written); density matrices in `clmcopy` with the orbital potentials (the Cartesian matrix of the rules file must then be made anew: for hexagonal lattices the original's is no rotation); cubic atoms with turned local axes (the table of the original is used for them); a whole calculation with an operation of order three or six | the operation between the spins found by the program (done, D-053); `afminput` (done, D-052: identical to the original where it is right, FeF2 against the plain spin-polarized cycle); cycle as `runafm_lapw` with `clmcopy` and `struct_afm_check` (done, D-051: Cr and NiO in the iterations of the original); the setting in the API and the application (done); fixed spin moment (done, D-050) |
| `dstart`: last-digit differences from the original in the starting densities of rhombohedral NiO with moments up, down, none (at most 1e-15 in up to 179 of 23,658 numbers; every other case so far is byte-identical) | – |
| Spin polarization, next: more whole calculations against `runsp_lapw` | mixer with two spins, cycle as `runsp_lapw`, `init -sp`, memory estimate for two spins (done: byte-identical mixer on 10 magnetic cases, bcc Fe to convergence in the iterations of the original); setting in the API and the application with the moment on the page of a job (done, end-to-end step 16); memory of `lapw0` with two spins 64 → 56 bytes a mesh point (done); starting moments of single atoms (`instgen`, `init -moments`, API and dialog; done); `lapw0`, `lapw1 -up/-dn`, `lapw2 -up/-dn` with spin polarization (done, validated program by program) |
| `lapw0`: Wu-Cohen, `case.output0`, external magnetic field | – |
| `lapw1` speed: k-points in parallel (the diagonalization itself is as fast as the original on one thread since the `faer` kernels, D-022) | done (D-041): files byte-identical for every number of threads; YBa2Cu3O7 85, 50, 31 s with 1, 2, 4 threads |
| `lapw1` speed within a k-point: setting up the matrices takes two thirds of the time on YBa2Cu3O7 (3.0 s spherical part, 3.6 s non-spherical, 3.0 s eigenproblem per k-point, one thread); the original needs 5.6 s of processor time for all three | – |
| `lapw1`: spin polarization, `-band`, iterative diagonalization, orbital potentials, meta-GGA, `NVEC` doubling, timing lines of `case.output1` | – |
| `lapw2` speed: the inequivalent atoms of a k-point side by side | done (D-041): files byte-identical for every number of threads; YBa2Cu3O7 10.6 s with one thread, 3.4 s with eight |
| `lapw2` speed: the sums over plane waves use complex arithmetic also in the real version; one FFT plan per run; a cell with one inequivalent atom gains nothing from threads | – |
| `lapw2`: the methods `TEMP` and `TEMPS` (Fermi function), with the broadening as a setting of a calculation in the application | done: 83 cases × 19 variants byte-identical to the original; three whole cycles (bcc Fe, hcp Mg) within 1e-8 Ry of `run_lapw` |
| `lapw2`: the other integration methods (`GAUSS`, `ROOT`, `ALL`), spin polarization, modes `EFG`, `case.output2`, `ISPLIT` 88/99, `OCTAH`/`TRIGO`, density matrices | – |
| `mixer` stage 2: multisecant scheme `MSR1` with the template settings (`qmix9.f` and its helpers, GPL, see D-024): first step, steps with history, rejection and step back, restart from a converged density, state files in the binary layout of the original | Done and compared (D-026): first step byte-identical on 100 cases; 62 recorded calls and 156 stress calls on Si, GaAs, MoS2, Te; Si and GaAs cycles by WienX alone take the same iterations as unmodified WIEN2k |
| Initialisation: `wienx init` (`init_lapw -b` with `instgen_lapw`; crate `wienx-init`; `case.struct_nn` and `case.struct_st` written as the originals do) | done: 139 of 162 cases byte-identical to `init_lapw -b` (`validation/compare_init.py`); Si and GaAs run from the struct file alone |
| Initialisation: `-nodstart`, day file | `-sp`, `-moments`, `-prec 2`/`3`, `-red` done |
| `mixer`: `MSR1` with other factors, option lines of `case.inm` and the steering files; `MSEC3` and the other schemes; `MSR1a` (atoms) | – |
| Core densities superposed in every iteration (file `.lcore`): `dstart -lcore` as a step of the cycle, `case.clmsc` in the mixer | done: mixer byte-identical on 100 cases; Fe4N and YBCO7 to convergence against `run_lapw` with the `dstart` whose `tau_mode` is defined |
| `mixer`: changing lists of plane waves and harmonics, spin flips | spin done |
| Calculations as jobs: `wienx-workflow` (engine commands as a library, `calculate` with a record of events), `wienx-jobs` (directory and process per job, queue, cancel, interruption), job endpoints of the API, Job Manager in the interface | done: Si run from the browser through the real engine in the end-to-end test (7 iterations, −1159.95529945 Ry) |
| Struct file from the structure of a project (lattice type, equivalent atoms, sphere radii as `setrmt_lapw`), so that a calculation starts from the project itself | done (D-031), see the row below |
| Sphere radii: `wienx setrmt` (`setrmt_lapw`), as an option of a calculation in engine, API and interface; struct-file writer for a structure of the application (`write_struct`, `wienx struct expand`) | done: 647 of 647 calls identical to `setrmt_lapw`; writer tested by reading back |
| `sgroup`: primitive cell, lattice type and equivalent atoms of any structure (`wienx sgroup`, crate `wienx-sgroup`) | done: 5103 of 5435 cases identical, 331 refused by both, 1 refused on purpose (D-032), 0 different; also at tolerances 0.0001, 0.001, 0.01 |
| Calculations from the structure of a project: `write_struct` (one sort per element), `sgroup`, `setrmt`, `init` (`wienx calculate -sgroup -setrmt`, `find_symmetry` in the API, source and symmetry in the dialog) | done: chain identical to `sgroup`, `setrmt_lapw`, `init_lapw -b` in 146 of 162 cases, 15 stopped by both, 1 recorded defect, 0 different; silicon from 8 atoms in the end-to-end test |
| Symmetry tolerance: `wienx sgroup -tol` validated against `sgroup -set-TOL` at 0.0001, 0.001, 0.01 | done; not a setting of a calculation, because a struct file found at a larger tolerance keeps its inexact positions and does not pass `symmetry` |
| Structures with rounded positions (1/3 as 0.3333): positions and cell made exact for the group found (`wienx sgroup -tol T -exact`, `wienx calculate -exact T`, setting `symmetry_tolerance`, two choices in the dialog; not a WIEN2k step, D-034) | done: 4452 spoiled structures with known exact form (`validation/validate_exact.py`): 4222 recovered, 77 as a subgroup, 153 refused, none wrong |
| Rounded positions: try a ladder of tolerances and report which one gives the highest symmetry that passes the checks; exact positions for structures refused today | – |
| Jobs: a calculation that ended before its time is continued (`wienx calculate -continue`, `POST /jobs/{id}/continue`, button on the page of the job; D-035) | done: as `run_lapw` started again on Si and GaAs, and the uninterrupted energy after kills at nine moments (`validate_continue.py`) |
| Jobs: stop after the running iteration (`.stop`, `POST /jobs/{id}/stop`), continued with the history of the mixer; several jobs at the same time with shared-out threads (setting `concurrent_jobs`); D-036 | done: as `run_lapw -NI` on Si and GaAs; a stopped and continued calculation takes the iterations of the uninterrupted one |
| Jobs: resource use per job (processor time, memory now and largest, threads; added up over continued runs), shown on the page of the job | done: within 0.1 % (time) and 1.1 % (memory) of `/usr/bin/time -v` on a GaAs calculation |
| Jobs: memory check from measured figures: a job waits until it fits beside the running ones (memory limit of the settings, memory of the machine), the job started last is put back in the queue if the memory runs out, a job over the limit alone is ended (D-037) | done: rules and manager with a stand-in engine, waiting and the limit with the real engine end to end; displacement only with the stand-in |
| Jobs: estimate of the memory of a calculation before its cycle runs (`wienx estimate`; Fourier mesh, matrix size, eigenvectors), used by the memory check and shown on the page of the job (D-038) | done: see STATUS.md for the comparison with measured calculations (`validation/validate_memory.py`) |
| Jobs: an estimate before the initialisation (from the structure and the settings alone), so that a job that never ran is not started beside others on a guess | – |
| Jobs: priorities, continuing with changed settings | – |
| Engine: memory of the cycle about halved with the arithmetic unchanged: `lapw0` 42 instead of 80 bytes per mesh point, `lapw1` three instead of five matrices and the eigenvectors written k-point by k-point, `lapw2` reads the vector file k-point by k-point (D-039) | done: density after one iteration bit for bit that of the engine before, on 9 calculations; see STATUS.md |
| Engine: further memory: `lapw0` holds the step function (16 bytes a point) through the integrals; `lapw1` two matrices could do with the solver working in the array it is given; `lapw1` collects the text of `case.energy` and `case.output1` for all k-points | – |
| Engine: `lapw2` with a mesh of one k-point refuses CoS2 and Fe4N ("the tetrahedron integration gives 53.0 states instead of 54.0") | no defect: the original `lapw2` stops on the same files with the same numbers (states 54 and 55 are degenerate at the only k-point); the message now says so and asks for more k-points. Fe4N with one k-point the same: 29.0 states instead of 30.5 in both programs |
| Engine: the example `al2o3.struct` (old format without the labels `ATOM`, `RMT=`) is refused by the initialisation | no defect: `init_lapw -b` of WIEN2k stops on the same file with the same message ("no atoms found ... you need RMT= lines") |
| Engine: a file that cannot be read or written is reported with its name and what was tried (`wienx_core::files`, 45 places in the workflow and the cycle) | done |
| Band structure: `lapw1 -band`, `spaghetti` (data files), k-paths (`wienx kpath`), the whole after a converged cycle (`wienx bands`, `wienx calculate -bands`, setting `band_structure`, plot on the page of a job; D-044) | done: 232 files byte-identical to `x lapw1 -band` and `x spaghetti` on 16 cases of all lattice types |
| Band structure: bands weighted by partial charges (`lapw2 -band`, atoms in `case.insp`, `wienx bands -atom`, settings `band_weight_atom`/`band_weight_part`, dots in the plot) | done: 12 `case.qtl` of a path and 330 files of `spaghetti` byte-identical to WIEN2k on 8 cases |
| Band structure: usual path of simple orthorhombic lattices (GAMMA X S Y GAMMA Z U R T Z, then Y T, U X, S R) | done; `compare_bands.py` rerun on 2026-12-26 with such a crystal: 17 cases, 132 of 132 files identical, 132 of 132 after `wienx lapw1`, 16 of 16 in one step |
| Band structure: usual paths for the other lattices (B and F that are not cubic, CXY, CXZ, CYZ, R, monoclinic P and CXZ, triclinic; D-054) | done: corners and lines as the tables of ASE on 400 cells drawn at random (`compare_kpath.py`); every corner in the first Brillouin zone; on 12 crystals of these lattices the corners that are one point have the same energies in `lapw1`, and the files of `spaghetti` are those of WIEN2k (`compare_bands.py`) |
| Band structure: irreducible representations (`wienx irrep`, lines by symmetry in `wienx spaghetti`, `wienx bands` and the plot; D-055) | done without spin-orbit coupling: `compare_irrep.py`, 33 cases, 144 files identical, 40555 lines as the original; two defects of the original corrected (D-37, D-38) |
| Band structure: irreducible representations with spin-orbit coupling (double groups; needs `lapwso` in the cycle) | – |
| Spin-orbit coupling, step 1: `wienx lapwso` (D-057) | done: 186 of 186 runs on 36 cases as `x lapwso`, eigenvalues to 1.1e-13 Ry (`compare_lapwso.py`) |
| Spin-orbit coupling, step 2: `wienx lapw2 -so` (D-057) | done: 164 of 164 runs as `x lapw2 -c -so`, `case.scf2` and `case.weight` byte for byte (`compare_lapw2so.py`) |
| Spin-orbit coupling, step 3: the cycle (`wienx scf -so`: `lapwso` after `lapw1`, `case.scfso` in the record), the initialisation (`case.inso`, `case.in2c`, higher `emax` in `case.in1`; `symmetso` for spin-polarized cases), setting in the API and the application; compared with `run_lapw -so` and `runsp_lapw -so` | – (set aside on 2026-12-28 for the tasks of the owner on structure tools, optimizations, DFT+U and phonons) |
| Enhancement stage A (docs/ENHANCEMENT_PLAN.md): Structure Studio with vacuum, selection of several atoms and layers, bulk operations (D-058) | done |
| Enhancement stage B: k-mesh by divisions with the numbers of k-points shown (D-059) | done; the mesh of the densities of states is still a number of k-points only |
| Enhancement stage C: volume optimization with the Birch-Murnaghan fit (D-060) | done for the volume at constant a:b:c, and for c/a at constant volume (D-079; hexagonal, rhombohedral and tetragonal lattices). Volume and c/a together as a grid with the harmonic surface of `parabolfit_lapw` (D-081), with positions optimized at every point (D-082). Open: b/a and the other choices of several parameters of `x optimize`; a surface beyond the harmonic one; the density extrapolated from the volume before (`clmextrapol_lapw`); a whole series compared with the original for a metal and a spin-polarized case; the series for antiferromagnets |
| Enhancement stage D: valence forces (`lapw2` FOR), total force, `scf -fc`, optimization of atomic positions, combined with the volume series (D-061) | done (`compare_forces.py`, `compare_relax.py`). Open: forces with spin-orbit coupling, fixed moment and `-afm`; a second and a magnetic material optimized as a whole; density extrapolated between geometries; start a volume from the positions of the volume before; relaxation of the cell shape; removal of the drift of the whole crystal |
| Enhancement stage E: orbital potentials (`orb`, `lapw1 -orb`, `lapw2 -orb`, `mixer -orb`, `scf -orb`) and Hubbard U in a calculation (D-062) | done (`compare_orb.py`, six cases; forces with U and position optimization with U: D-064, three more cases). Phonons with U for shells named by element: D-065 (`compare_phonons.py nio`). Open: forces with U on a shell with an LO (no reference: the original ends in ghost bands), U with spin-orbit coupling (`lapwdm`, `orb -ud`), with a fixed spin moment or an operation between the spins, without spin polarization; a case with an LO on the U shell; `nmod` 2, 3 |
| Enhancement stage F: phonons with Phonopy by finite displacements (D-063) | done (`compare_phonons.py`). Born effective charges and the LO-TO splitting with a given dielectric constant: done (D-066, row below). Infrared intensities at the zone centre: done (D-067). Raman activities at the zone centre, far from resonance, from the dielectric tensor of displaced cells: done (D-073, `compare_raman.py`). Open: Raman scattering with local fields or at resonance, the electro-optic part of longitudinal modes, line widths and drawn spectra, phonons with Hubbard U or with magnetic order between the spins, non-diagonal supercells, displaced cells in parallel, the quasi-harmonic approximation, Grüneisen parameters; a polar and a magnetic material compared with measured frequencies |
| Born effective charges from Berry phases (`wienx w2w`, `wienx berry`, `-phonons … -born`; D-066) | done (`compare_berry.py`). The dielectric tensor of the electrons: done from the optics chain (D-068, row below). Open: spin-orbit coupling, a magnetic insulator and a rhombohedral lattice compared, the projections `case.amn` for Wannier functions, the unexplained 1e-6 in single overlaps against `w2w` |
| Optics chain `optic`, `joint` (switch 4), `kram`, and the static dielectric tensor (`wienx epsilon`, `-phonons … -epsilon calculated`; D-068) | done (`compare_optic.py`). Spectra in the application (`wienx optics`, the tab Optical spectra; D-069): done. Plasma frequency and Drude term of a metal (`joint` switches 6, 7, `kram`, `-drude`; D-070): done, cubic metals and hcp Mg compared. A finer mesh of the plasma frequency by k·p (D-071): done. k·p for the transitions between the bands too (`-finer M`, setting `optics_finer`; D-072): done, check (l) of `compare_optic.py`. Open: a factor of the finer mesh of the transitions chosen from the result; a fit of the states left out with a direction (d metals are within one per cent, each spin within 2 to 4); the finer mesh timed on a large cell; the other switches of `joint`, XMCD and core levels, spin-orbit coupling, a scissors operator in `wienx epsilon`, local fields; a spin-polarized insulator, Hubbard U and monoclinic or rhombohedral cells compared; report D-40 to D-43 to the authors |
| Spin-orbit coupling: relativistic p 1/2 local orbitals, `-orb`, partial charges and densities of states of spin-orbit states (`lapw2 -so -qtl`, `tetra`) | – |
| Band structure: the usual path with the lines a crystal of lower symmetry than its lattice needs (D-056) | done: `validate_kpath_symmetry.py`, 18 crystals, every kind of line found by eigenvalues is on the path, 10 lines added, none superfluous; the hexagonal path extended by A L H A, L M and K H, so that trigonal crystals get K - H' |
| Bands and densities of states for a calculation that has already converged (`wienx calculate -post`, `POST /jobs/{id}/postprocess`, dialog on the page of a job; files of the k-mesh left aside by an ended run are brought back; D-048) | done: command, job manager, API, dialog, end to end on iron with the real engine |
| Densities of states up to the energy asked for: `tetra` ends a curve at the minimum of the highest band common to all k-points (bcc iron, majority spin: 1 eV below the Fermi energy with the `case.in1` of the initialisation); on a mesh of its own `wienx dos` raises the limit of the eigenvalues of `lapw1` as far as needed (`-de`, D-049), and the plot says where and why a curve ends | done: 78 of 78 files identical to WIEN2k with the same limit in `case.in1`, 61 of 61 with a forced limit on 5 cases |
| Densities of states: `lapw2 -qtl`, `tetra`, the whole after a converged cycle (`wienx dos`, `wienx calculate -dos`, setting `density_of_states`, plot on the page of a job; D-045) | done: 68 `case.qtl` and 244 files of `tetra` byte-identical to WIEN2k on 8 cases, 24 more but for defect D-30 |
| Densities of states on a k-mesh of their own (`wienx dos -numk`, `wienx tetra -mesh`, setting `dos_kpoints`) | done: 78 of 78 files identical to the original's chain on the same mesh, 8 cases |
| Densities of states: several columns in one plot, sums of columns from the application, `ISPLIT` 15/88/99 and cross terms | – |
| SCF cycle: restart of the mixer, k-points in parallel | spin done; forces and the `FOR` switch done (D-061) |
| Repeat the backend comparison on real LAPW matrices and partial spectra (matrices are available through `dump_hs`) | – |
| Report the `dstart` defects, D-20 (`sphbes` in `lapw0`) and D-21 (Bessel reuse in `hamilt.F`) to the WIEN2k authors (DECISIONS open questions 3, 4) | – |
| Job manager, checkpoints, HDF5 results | SCF driver |
| Check element table against IUPAC and Cordero (D-010) | – |
| Core stress tensor in `lcore` | – |

## Notes for `lapw0`

Found while preparing the reference (2026-12-24). Stage 1 (Coulomb) is done: `wienx-potential`.

- `SRC_lapw0` has 38,000 lines in 173 files; the main program alone has 2,500 lines without the MPI branches.
  Most of the rest are functionals that the first version does not need.
- The original runs on the `dstart` density of silicon in 5.4 s on one thread and writes `vsp`, `vns` and `scf0`.
  Its definition file must contain unit 91 (`case.vtau`), or it stops at the very end after writing them.
- `COUL` in `case.in0` stops after the Coulomb part without writing a potential file, so stage 1 cannot be
  compared through files. Use a copy of the reference that prints the Coulomb potential, as was done for
  the intermediate values of `dstart`.
- Stage 1 reference: `validation/compare_coulomb.py` builds the instrumented copy. For later stages extend its
  dump rather than making a second copy. `charge.f` must stay compiled without OpenMP there (D-017).
- Still to do from the Coulomb part of the main program: the density continuity test printed to `output0`.
- All stages are done for calculations without spin polarization (mesh, step function, potential files,
  energy, field gradients, force term, `scf0`). The reference copy now also
  prints after `xcpot3` (unit 779) and after `ENERGY` (unit 780).
- The original writes `case.r2v`, `case.vtotal` and `case.vcoul` only with `R2V` in `case.in0`; `wienx lapw0`
  always writes them.
- `lapw0` and `lapw1` are built with OpenMP; compare with `OMP_NUM_THREADS=1` first. `lapw1` calls vector
  math functions (DECISIONS D-015), `lapw0` does not.
