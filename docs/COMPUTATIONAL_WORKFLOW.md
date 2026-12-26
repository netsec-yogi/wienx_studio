# Computational workflow

## 1. Build and configuration

1. `expand_lapw` unpacks the packages, copies scripts to the top level and creates links.
2. `siteconfig_lapw` (4,669 lines) selects compiler, BLAS/LAPACK, FFTW, and optionally MPI, ScaLAPACK, ELPA and Libxc. It writes `WIEN2k_OPTIONS`, edits the Makefiles and compiles.
3. `userconfig_lapw` sets `WIENROOT`, `SCRATCH` and `PATH` **[lit]**.

A `linuxgfortran` configuration is provided (`SRC/siteconfig_lapw:4628`).

## 2. Initialization

| Step | Program | What it does |
|---|---|---|
| 1 | `nn` | Compares neighbour shells (distance tolerance 1e-5) and rewrites the structure if atoms are wrongly marked equivalent |
| 2 | `sgroup` | Finds the space group (migrated: `wienx sgroup`) |
| 3 | `symmetry` | Finds operations (tolerance 1e-4), site groups, local rotations and LM lists up to l = 6 |
| 4 | `lstart` | Solves each free atom and writes default `in0`, `in1`, `in2`, `inc`, `inm` files |
| 5 | `kgen` | Builds the k-mesh and tetrahedra |
| 6 | `dstart` | Superposes atomic densities |

`lstart` defaults: PBE, RKmax 7, lmax 10, tetrahedron integration, MSR1 mixing with factor 0.2.

## 3. SCF cycle (`SRC/run_lapw`, `SRC/runsp_lapw`)

| Step | Program | Condition |
|---|---|---|
| 1 | `nlvdw` | van der Waals functionals |
| 2 | `lapw0` | Always; an extra call with `-grr` for mBJ or hybrids |
| 3 | `dftd3` or `dftd4` | External programs, if requested |
| 4 | `orb` | DFT+U and similar; `runsp_lapw` only |
| 5 | `lapw1` | Always; full or iterative diagonalization |
| 6 | `lapwso` | Spin-orbit coupling |
| 7 | `lapw2` | Always |
| 8 | `lapwdm` | When a density matrix is needed; `runsp_lapw` only |
| 9 | `lapw1 -sc`, `lapw2 -sc` | Separate semicore window, if used |
| 10 | `lcore`, `hf`, `lapw2 -hf` | Hybrid functionals: orbitals are corrected, then the density is recomputed |
| 11 | `lcore` | Always |
| 12 | `mixer` | Always; extra `mixer_tau` and `mixer_vresp` runs for some functionals |

`runsp_lapw`, `runafm_lapw` and `runfsm_lapw` are variants for spin-polarized, antiferromagnetic and fixed-moment runs.
In WienX they are one command: `wienx scf` runs the spin-polarized cycle when the densities of two spins are there,
with `-fsm M` the cycle with a fixed spin moment, and with `-afm` the antiferromagnetic one (`lapw1` and `lapw2` for
spin up only, `clmcopy` for spin down). The rules of `clmcopy`, `case.inclmcopy`, come from `wienx afminput` (the
operation between the spins is found by the program, given, or taken from `case.struct_supergroup`); `wienx calculate -afm OPERATION`
does both after the initialisation.

### Convergence

| Quantity | Test (`SRC/testconv_lapw:25-52`) | Default |
|---|---|---|
| Energy | Mean of the last two differences from the current value is below the limit | 1e-4 Ry, active |
| Charge distance | Latest value is below the limit | off |
| Forces | Tested per atom | off |

The default limit is 40 iterations. With MSR1a, positions and density converge together, then the run switches to MSR1 to finish.

### Behaviour that is easy to miss

- If iterative diagonalization fails in the Cholesky step, `run_lapw` repeats `lapw1` with full diagonalization.
- `run_lapw` removes old `broyd*` files at the start unless told not to.
- `mixer` edits the first line of `case.in1`.
- `run_lapw` switches `TOT` to `FOR` in `case.in2` when forces are needed.

## 4. Properties

| Task | Programs |
|---|---|
| DOS | `lapw2` or `qtl`, then `tetra` |
| Bands | `lapw1` on a k-path, optionally `lapw2` or `irrep`, then `spaghetti` |
| Density | `lapw5`, `3ddens`, `aim` |
| Optics | `optic`, `joint`, `kram` |
| Spectra | `txspec` or `telnes3`, then broadening |
| Relaxation | `mixer` in MSR1a mode, or `min_lapw` with `mini` and `pairhess` |
| Wannier functions | `w2w` with external Wannier90 |

## 5. Parallel execution

`.machines` lists hosts and thread counts, including per-program entries such as `omp_lapw1:`. The `*para_lapw` scripts split the k-list, start remote jobs and wait. `sumpara` adds the partial densities.

## 6. Reference build and runs

`wienx/.reference/build_reference.sh` builds 17 packages, giving 20 programs, with gfortran. `validation/run_reference_case.sh` then runs a case from `init_lapw` to a converged SCF. Results are in the [roadmap](RUST_MIGRATION_ROADMAP.md).

What was needed beyond the supplied configuration:

- `SRC_nn/Makefile` omits `angles` and `convert_to_cart`, and `SRC_dstart/Makefile` omits `pot_start` and `pot_diff`. The sources are present; they were added in the copy.
- OpenMP flags must be limited to the programs that use them. Applied to `kgen`, they move a 600 MB array to the stack and it crashes.
- `-march=native` was left out so results do not depend on the CPU.

The `lstart` built this way printed the same Si orbital energies as the official Intel-built binary.
