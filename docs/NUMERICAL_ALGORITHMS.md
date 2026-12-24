# Numerical algorithms

What the 24.1 source does in the SCF core. File references are relative to `wien2k-src/`. Most of it comes from reading the code. Only the routines in the roadmap's migration record have also been tested numerically. Selected claims, including every suspected defect below, were checked twice.

Energies are in Ry unless noted. `R` is the sphere radius.

## Radial mesh and integration

- Mesh: `r_j = r0 * exp((j-1) dx)`, with `dx` recomputed from `R` and `r0` (`SRC_lapw0/readstruct.f:67`).
- Integration: end weights 17/48, 59/48, 43/48, 49/48 on `f*r`, unit weights inside (`SRC_lapw0/charge.f:56-173`).
- Derivatives: cubic spline on a mesh mirrored to `-r` (`dergl.f`).

## Free atoms and core states (`lstart`, `lcore`)

- Dirac equation with a point nucleus, power series at the origin (up to 20 terms), then a 5-point predictor-corrector.
- Outward to the turning point with node counting, inward from the tail, energy corrected from the small-component mismatch. Starting energy `-Z^2/(4n^2)`.
- `lcore` solves once in the fixed potential, to 1e-13 relative energy. Beyond `R` the potential is extended as `a/r + b/r^2`.
- `lstart` iterates to self-consistency from a Thomas-Fermi start, up to 350 steps, with energy tolerance 5e-7.

## Starting density (`dstart`)

- Spheres: neighbouring atomic densities are interpolated and projected by angular quadrature.
- Interstitial: each atomic density gets a smooth cap inside `R` and is Fourier transformed analytically outside it. The result is rescaled for charge neutrality. There is no least-squares fit.

## k-points (`kgen`)

- Divisions are proportional to reciprocal vector lengths. The shifted mesh is offered only when compatible with symmetry.
- Points map to the lowest image index. Each cell splits into 6 tetrahedra around its shortest diagonal; equivalent tetrahedra are merged with multiplicities.

## Potential (`lapw0`)

**Coulomb.** Weinert's pseudocharge method. Pseudocharge order is `NCON = 9` by default, clamped to 3-19 (`inputpars.F:883-884`). Sphere and plane-wave multipoles are matched, then `V(K) = 8 pi rho(K) / K^2` with `V(0) = 0`. Inside spheres the radial Green function is used with the interstitial boundary value.

**Exchange-correlation in spheres.** Evaluated on a Lebedev grid of about `2(l+1)^2` points, 350 by default, and projected by weighted quadrature after removing the mean.

**Exchange-correlation in the interstitial.** Evaluated on an FFT grid. Gradients come from a 10-term least-squares stencil over neighbouring grid points, not from reciprocal space (`pwxad4.F:55-134`). This is unusual and must be reproduced to match the original. Points of very low density receive an averaged potential (`xcpot3.F`).

**Functional selection.** The first line of `case.in0` holds a legacy number (5 LDA, 13 PBE, 19 PBEsol, 11 Wu-Cohen, 28 mBJ, 40 SCAN, 59 r2SCAN) or names such as `XC_PBE` or `EX_... EC_... VX_... VC_...`. Libxc names go to that library when it is compiled in.

**Also computed.** Electric field gradients, Hellmann-Feynman forces and stress.

## Basis and matrices (`lapw1`)

**Radial functions.** Scalar-relativistic equation for large and small components, integrated outward with an implicit Adams-Moulton method (`outwinb.f`). The energy derivative is a central difference with step 2e-3 Ha, then orthogonalized to `u`.

**Matching at the sphere boundary.**

| Type | Condition |
|---|---|
| LAPW | Value and slope, using `u` and its energy derivative |
| APW | Value only, using `u` |
| APW local orbital (`lo`) | `u` and its energy derivative, zero value at `R` |
| Local orbital (`LO`) | Adds `u` at a second energy |
| `HDLO` | Uses the second energy derivative. Requires APW, must come last, incompatible with `orb` potentials |

**Matrix elements.** The interstitial overlap is the step function transform; the kinetic term is `k.k'` times the overlap. The warped potential is added by star. Non-spherical sphere terms use radial integrals times Gaunt coefficients, applied as rank-2k-type updates.

**Storage.** In serial runs H and S share one square array, S in the upper triangle and H in the lower. MPI runs use two block-cyclic matrices.

## Eigenproblem (`lapw1`)

| Path | Method |
|---|---|
| Serial, energy window | Cholesky, reduction to standard form, tridiagonal or two-stage band reduction depending on size, selected eigenpairs |
| Serial, all states | LAPACK `SYEVR`/`HEEVR`, or `SYEVD`/`HEEVD` with the `divide` keyword |
| MPI | ScaLAPACK Cholesky, then ELPA two-stage (default if compiled in) or `PDSYEVR`/`PZHEEVR` |
| Iterative | One block-Davidson-type step from the previous eigenvectors, preconditioned by an approximate `(H - sigma S)^-1` stored in single precision |

The iterative path has no inner convergence loop. It relies on the SCF cycle to converge. If old vectors are missing it falls back to full diagonalization.

**Linearization energies.** `select.f` finds the energies where `u` and `u'` vanish at `R` and uses their midpoint. The input value 0.30 is a sentinel replaced by a value relative to the Fermi energy.

## Spin-orbit coupling (`lapwso`)

Second variation in the basis of scalar-relativistic eigenstates, optionally with Dirac p1/2 local orbitals. Solved with `ZHEEVR`, or ScaLAPACK under MPI.

## Occupation and density (`lapw2`)

| `case.in2` keyword | Method |
|---|---|
| `TETRA` | Linear tetrahedra with Bloechl correction, on by default |
| `GAUSS` | Gaussian broadening |
| `TEMP`, `TEMPS` | Fermi-Dirac by bisection. `TEMPS` adds the full entropy term, `TEMP` half of it |
| `ROOT` | Fills lowest states, sharing the last among degenerate ones |
| `ALL` | Occupies all states below a given energy |

- Interstitial density: FFT each band, add weighted squares, transform back, project onto stars.
- Sphere density: sums of matching coefficients times products of radial functions.
- Forces: core, valence, kinetic surface and interstitial terms (`fomai1`-`fomai3`, `fsumai1`).
- For `TETRA` and `GAUSS`, energies are shifted internally by 0.5 Ry and shifted back on output.

## Mixing (`mixer`)

- Unknowns: plane-wave coefficients, sphere densities and, optionally, atom positions, density matrices and orbital potentials, each scaled to a common metric (`PackValues9.f`).
- MSR1, the default, is a multisecant quasi-Newton method. It combines two secant conditions with a weight estimated each step. MSEC3 is the simpler variant. PRATT is linear mixing.
- Regularization filters small singular values with a relative cutoff of 2e-4.
- History is 8 steps by default, 20 at most.
- Step control: a trust region, backtracking when the residual grows by more than 5/3, rejection above 3, and automatic choice of mixing factor.
- MSR1a treats force times 1e-3 as the residual for atom positions.
- The control files contain on the order of 160 numeric constants chosen by experience.

A Rust mixer should reach the same converged result. It should not be expected to follow the same iteration path.

## Total energy

Assembled in `SRC_mixer/scfana.f` from labels in `case.scf`: the `:SUM` eigenvalue sum, the `:DEN` density integral, core eigenvalues times occupations, and optional orbital, van der Waals and dispersion terms. Hybrids and meta-GGAs add further terms.

## Conventions a port must reproduce

- `clmsum` stores `r^2 rho`, with an extra `sqrt(4 pi)` on the first LM component.
- `vsp` stores `r V / sqrt(4 pi)`; `vns` stores `V` without `r^2`.
- Cubic sites combine LM pairs with fixed coefficients.
- Complex `lapw1` conjugates H and S before solving and conjugates the vectors when writing.
- In `case.vector`, energies above 150 encode an APW flag (value + 200). In `lapwso`, spin 1 is down.
- Kahan summation ends with a correction of half the compensation. Results depend slightly on thread count.

## Physical constants

| Constant | Values found | Note |
|---|---|---|
| 1/alpha | 137.0359895 throughout the SCF core; 137.037, 137.0373 and 137.0359991 elsewhere | `lstart/insld.f:58,115` writes it as a single-precision literal |
| Bohr radius (angstrom) | 0.529177, 0.52918, 0.529177249, 0.5291772083, 0.529177210903 and others | Mostly output and converters |
| Rydberg (eV) | 13.605698, 13.606 | |

Rust should have one constants module with a `legacy` set for validation and a current CODATA set. Changing 1/alpha shifts total energies of heavy atoms, so the choice must be explicit.

## Suspected defects in the original

Found by reading, confirmed present in the text, effects not measured. **Ask the authors before deciding whether to reproduce or fix them.**

| Location | Observation | Affects |
|---|---|---|
| `SRC_lapw0/xcpot1.f:618,658-667` | `d2tau_dr2_*` is computed but `d2tau_d2r_*` is passed on | Functionals using second derivatives of the kinetic energy density |
| `SRC_lapw0/xcpot3.F:627` | Spin-down average uses spin-up `tauup` | Local mBJ, spin-polarized |
| `SRC_lapw0/xcpot3.F:1043` | Spin-2 term subtracts the spin-1 potential | Stress, spin-polarized |
| `SRC_lapw0/vxclm2.F:551` | `a .and. b .or. c .or. d` lacks parentheses | Two Libxc potentials |
| `SRC_lapw1/jacdavblock.F:280-281` | Duplicate `read(200)` skips every second record | Probably speed only: the inverse is recomputed |
| `SRC_mixer/qmix9.f:339,1263` | `PW_ave` and `DM_ave` are written and read in different orders | Mixer step control |
| `SRC_mixer/modules.f:55` | `FullOld=-1,D0` declares a variable `D0` instead of using `-1.D0` | Probably none |
| `SRC_lcore/hfsd.f:49`, `insld.f:82` | COMMON arrays hold 30 orbitals, the check allows 60 | Out-of-bounds writes above 30 core orbitals |

Found while migrating programs. These were **reproduced by running the original**:

| Location | Observation | Effect |
|---|---|---|
| `SRC_symmetry/dirdef.f`, operation 30 | Same direction as operation 31 | Local axes contradict the lattice harmonics for sites with -3 or -3m along [1 -1 -1] |
| `SRC_symmetry/class.f`, group 622 | Looks for a mirror plane, which 622 does not have | Program stops |
| `SRC_symmetry/latsym.f`, scaling of `br2` | Wrong lattice constants for `P` cells with angles other than 90° | Symmetry can be missed |
| `SRC_nn/bvan.f`, pair H-O | Softness 0.29 for H seen from O, 0.28 for O seen from H | Bond-valence sums of O and H use different values. Copied as is |
| `SRC_kgen/main.f` | No check that divisions fit the symmetry | Wrong k-point weights for unsuitable input |
| `SRC_kgen/main.f`, `iz(3,3,48)` | No check of the number of operations | Crash for struct files with more than 48 |
| `SRC_lcore/insld.f`, loop `DO 31 I=2,NRAD+41` | Radii are set up to point 922, but 140 points are added to the mesh | More than 782 mesh points: wrong core energies (up to 3e-4 Ry for Si in an invented potential, 881 points) or a stop (Au). The compiled limit is 881 (`NRAD`) |
| `SRC_lcore/resld.f:139`, `SRC_lstart/resld.f:139` | `DEP(I)/DR(I)` should be `DEP(I)/DR(J)` | Kinetic energy density wrong at the five outermost points of each orbital |
| `SRC_lstart/insld.f:139` | Misplaced quotes in a format | Crash instead of a warning for `R0` above 0.00011 |
| `SRC_lstart/lstart.f`, end of the SCF loop | The change of the wave functions is compared with its sign | A large negative change counts as converged. The energy criterion still applies. Copied as is |
| `SRC_lstart/vxclm2.f` | No exchange-correlation where one spin density is below 1e-10 | None at all for the hydrogen atom with a gradient functional. Copied as is |
| `SRC_lcore/readstruct_stress.f:113` | Stops without a message if the structure has no symmetry operations | `lcore` needs the output of `symmetry` |

Limits measured while testing:

- `sphbes.f` stops the whole program for arguments near 20 (l = 12), because its recurrence is capped at 100 terms.
- For arguments up to 0.1 it is accurate to about 2e-10, not to rounding.

## Not yet studied

Individual functional files, stress terms, `sgroup`, `lapwdm`, `orb`, `hf`, `nlvdw`, `nmr`, and all property programs.
