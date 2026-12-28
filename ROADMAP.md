# Roadmap

Phases follow MASTER_PROMPT.md, part 18. A phase is closed only when its acceptance criteria are met and the
evidence is in [STATUS.md](STATUS.md).

| Phase | Content | Acceptance criteria | State |
|---|---|---|---|
| 0 | Audit and architecture | Source inventory, dependency map, algorithm inventory, licensing assessment, feature matrix, reference build | **Done** (docs/, FEATURE_MATRIX.md) |
| 1 | Foundation and Structure Studio (v0.1) | Builds on Linux; projects create/save/reopen; CIF import; real structures in 3D; edit positions and lattice; validation; hardware; diagnostics; numerical verification; all checks of part 20 clean; desktop package installs and launches | **Done on Ubuntu 24.04** except HDF5 and a CI service (STATUS.md); package installation itself not performed |
| 2 | Numerical foundation | LAPACK-class backend passing `verify::run` and agreeing with the reference backend; FFT backend with round-trip and Parseval checks; quadrature and interpolation used by lapw0 | Backends chosen and tested (faer, rustfft; LAPACK for cross-checks; DECISIONS D-014); quadrature and interpolation come with `lapw0` |
| 3 | Structure, symmetry, basis | Space-group tables; struct export with sphere radii (setrmt); plane-wave lists and K-vectors as in lapw1 | Started: `nn`, `symmetry`, `kgen` validated; plane-wave lists identical to lapw1 |
| 4 | Core engine | `dstart`, `lapw0`, `lapw1`, `lapw2` each identical or within documented tolerance of WIEN2k 24.1 on Si, NaCl, Cu, Fe, GaAs, MgO | Started: `lstart`, `lcore`, `dstart` validated; `lapw0` also spin-polarized (starting densities); `lapw0` and `lapw1` without spin polarization validated, also in place of the originals inside the SCF cycle; `lapw2` (Fermi energy, weights, valence density) validated without spin polarization, also inside the cycle |
| 5 | SCF | `mixer`; converged total energies within 1e-6 Ry of the reference on the six materials; restart from checkpoint gives the same iterations | Started: `mixer` with straight mixing identical to the original (100 cases) and, with the other four programs, inside `run_lapw` on Si and GaAs; the cycle itself (`wienx scf`) reproduces Si and GaAs of unmodified WIEN2k with straight mixing and with the default multisecant mixing MSR1 (same number of iterations, final energies within 1e-8 Ry); the other four materials (Fe needs spin) and restart from checkpoint next |
| 6 | Single-node product | Calculation Studio, job manager, results and plots driven by real runs; HDF5 results | Started: job manager with real SCF runs from a struct file or the structure of a project (start, follow, stop, cancel, continue, files, memory check); band structure and densities of states of a converged calculation as plots, also asked for after it has ended; the rest (HDF5) not started |
| 7 | Advanced physics | Spin polarisation, spin-orbit, forces and optimisation, optics, EFG; each with its own reference comparison | Started: collinear spin polarization from the command line (`wienx init -sp`, `wienx scf`), every program compared with the original for both spins, bcc Fe to convergence in the iterations of `runsp_lapw`; fixed spin moment as `runfsm_lapw` and the antiferromagnetic cycle as `runafm_lapw` with `clmcopy` (Cr, NiO in the iterations of the original), its rules by `wienx afminput` and the setting in the application; spin-orbit coupling: the programs `wienx lapwso` and `wienx lapw2 -so` as the original's on 36 cases, the cycle with it open; the rest not started |
| 8 | Production release | Packages, documentation, acceptance suite, performance report; distribution terms settled (DECISIONS D-002) | Not started |
| 9 | Distributed HPC | MPI, Slurm | Not started |

## Next steps, in order

1. Install the package on a machine with a display and go through the interface by hand.
2. `lapw0`: Coulomb potential first (compared through `case.vcoul`), then exchange-correlation in the spheres and on the FFT mesh, then the potential files, the energy terms, field gradients and `case.scf0` (all done without spin polarization); spin polarization later.
3. `lapw2`: Fermi energy and weights (done, identical to the original); valence density (done without spin polarization: 100 cases against the original, and inside the SCF cycle on Si and GaAs).
4. `lapw1` works on several k-points at the same time (D-041); next for speed: the set-up of its matrices within a k-point, and `lapw2` with k-points in parallel.
5. `mixer` (straight mixing and MSR1 done) and the SCF driver (done: silicon and GaAs run by WienX alone, compared iteration by iteration with the reference), and the initialisation from a struct file (`wienx init`, done for batch mode without spin).
