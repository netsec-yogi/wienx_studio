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

The crystal density is the sum of free-atom densities `4π r² ρ(r)` from `lstart`, tabulated on the logarithmic mesh of each atom continued beyond its sphere (up to 1000 points). Values below 1e-15 are raised to that.

- **Spheres.** For each atom the neighbours whose density reaches it are listed once. At every radial point the sum of their densities is evaluated on a product rule: `LUSE+1` Gauss-Legendre polar angles times `2(LUSE+1)` azimuths, `LUSE` = 7 or the largest `L` of the LM list (at most 20), carried over from atom to atom. Between mesh points the density is interpolated linearly in the mesh index. The values are projected on the real lattice harmonics of the LM list after rotation into the local axes; the mean is removed first and the sum is compensated (Kahan). For cubic sites the harmonics are combined to cubic harmonics before the projection and the coefficient is stored in the first member of each group. `CLM = ρ_LM r²`, the `L = 0` term times `√4π` (not for `-lcore`).
- **Plane waves.** All reciprocal lattice vectors up to `GMAX` (12 unless `case.in2` gives a value above 6) are sorted by length with a single-precision key and reduced to one representative per star. Coefficients are calculated up to and including the first star beyond `2 RKMAX / min(RMT)`; the rest are written as zero. With `-lcore` all are calculated.
- **Interstitial.** Inside its sphere each atomic density is replaced by a smooth cap `b / (1 + ε e^{a r})` that matches value and slope at `R`; `a` follows from a fixed-point iteration (tolerance 1e-5 in single precision). The cap is Fourier transformed by Simpson's rule (40 points per period, at least 100), the tail analytically, taking the density as exponential between mesh points. Atoms with the same tabulated density (to 1e-10) share one transform. Structure factors and the star multiplicity complete the coefficient.
- **Normalisation.** The interstitial charge is the compensated sum of the coefficients times those of the step function. The plane waves are scaled so that the cell is neutral; if the integrated atomic charge differs from `Z` by more than 0.001, the integrated value is taken as nuclear charge (ions).
- **FFT mesh.** `case.in0_std` gets the smallest mesh with factors 2, 3 and 5 not below `2 (k_max + 1)` in each direction, `k_max` being the largest component of any star member.
- Smoothing modes 1 to 3 of `case.indstart`, the `LDM_L1/L2/L3` variants, `-half` and `-tau` are not migrated; the Rust command refuses them.
- The result does not depend on the number of threads: radial points and plane waves are independent.

## k-points (`kgen`)

- Divisions are proportional to reciprocal vector lengths. The shifted mesh is offered only when compatible with symmetry.
- Points map to the lowest image index. Each cell splits into 6 tetrahedra around its shortest diagonal; equivalent tetrahedra are merged with multiplicities.

## Potential (`lapw0`)

**Coulomb** (migrated: `wienx-potential`, `wienx coulomb`). Weinert's pseudocharge method (J. Math. Phys. 22, 2433). Units are Rydberg: the potential energy of an electron, so `∇²V = -8πρ`.

- **Sphere moments.** `q_LM = -∫ ρ_LM r^L r² dr` with the radial rule of `charge.f`; the nucleus adds `Z/√4π` to `L = 0`. A charged cell (`case.inm`) is compensated by a uniform background. The real lattice harmonics are turned into complex spherical harmonics (`multfc`, `multsu`; cubic harmonics with the coefficients `c_kub`), and `(L, M)` pairs that occur twice are merged.
- **Plane waves continued into the sphere.** Their moments, `4π R^{L+2} i^L Σ_K ρ(K)/K · j_{L+1}(KR) · Y*`, are subtracted. The sum runs from the longest vector down with a compensated (Kahan) sum; `Y*` is the star-averaged harmonic in the local frame of the atom (`ykav`, `stern`).
- **Pseudo-charge.** Its Fourier coefficients are `Σ_atoms Σ_LM (-i/R)^L (2N+3)!!/(2L+1)!! · mult · q_LM · j_{N+1}(KR)/(KR)^{N-L+1} · Y*` with `N = NCON` (9 unless `case.in0` says otherwise, limited to 3…19). Then `V(K) = 8π (ρ(K) - 4π/Ω · pseudo(K) · star size) / K²` (the moments `q_LM` count electrons as negative), and `V(0) = 0`. `:VKCOUL` is the mean magnitude of the last ten coefficients.
- **Inside the spheres.** `V_LM(r) = 8π/(2L+1) · [r^{-L-1}(1-(r/R)^{2L+1}) ∫_0^r ρ r'^L + r^L ∫_r^R ρ r'^{-L-1}(1-(r'/R)^{2L+1})]` plus `(r/R)^L` times the interstitial potential on the sphere surface, expanded in the lattice harmonics, and for `L = 0` the nucleus `-2Z/r + 2Z/R`. The running integrals are trapezoidal sums with Euler-Maclaurin end corrections from a spline in the mesh index (`coulint.f`).
- The spherical Bessel functions are those of `sphbes.f` (for arguments up to 0.1 a series cut after two corrections, good to about 2e-10); the spherical harmonics those of `YLM_3`, which forms the direction cosines with reciprocals and therefore rounds differently from `ylm.f`.
- Mixed complex-real arithmetic is done as compiled Fortran does it: the real number becomes a complex one first. The values are the same as multiplying both parts, but zeros can get the other sign, which shows in `case.vcoul` (`-0.000000000000E+00`).
- Not migrated: `EECE` and `HYBR` (a different Coulomb calculation), the `LDMTest` switches.
- The result does not depend on the number of threads. That of the original does: see the limits below.

**Exchange-correlation in spheres** (migrated: `wienx-potential::xc`; LDA, PBE, PBEsol; no spin polarization yet). `xcpot1.f`.

- **Angular grid.** A Lebedev-Laikov grid: the largest tabulated one with at most `2(l+1)²` points, `l` being the larger of `LUSE` (first number on line 2 of `case.in0`, default 13) and the highest harmonic of the atom, and never fewer than 266 points. The default gives 350 directions. Weights are scaled to sum to 4π.
- **Density at a direction.** `ρ = Σ_LM ρ_LM(r) K_LM / r²`, the constant harmonic first with `1/√4π`; half of it per spin. On cubic sites the entries of the LM list are combined into cubic harmonics with `c_kub` first.
- **Gradients.** Radial derivatives of `ρ_LM/r²` come from a spline through the function continued to negative `r` as an even or odd function according to `L` (`dergl`); the first three points of the first derivative and the first five of the second are polynomial extrapolations from the next ones (`dfundr`). Angular derivatives of the harmonics are analytic (`dylm`). From the nine first and second derivatives in spherical coordinates `grans` forms `|∇ρ|`, `∇²ρ` and `∇ρ·∇|∇ρ|` in the local frame (radial, θ, φ). On the z axis the azimuth is undefined: there only the second θ derivative of the zonal harmonics is kept.
- **Functional.** `vxclm2.F` with lapw0's own routines (`pbex`, `pbec`, `corlsd`, `xcener`, `xcpot`), in Rydberg. Low densities: both spins at or below 1e-15 give zero; where both are at or below 1e-8 the gradient corrections are dropped; one spin below 2e-9 gets local values. PBE exchange also falls back to the local value where its potential is more than 40 % off the local one at densities below 1e-6, and correlation then keeps half of its gradient energy or none. The local exchange routines raise a density below 1e-12 to that value and the raised value is used by what follows.
- **Projection.** The mean is taken out with the constant harmonic, the rest is projected on each harmonic by a compensated dot product with `weight × K_LM`, and the mean is put back into `L = 0`. Because the grid does not integrate the products exactly, this is a fit; `sigma` is the weighted root mean square of what it leaves at the sphere surface (`:FIT` in `case.scf0`). On cubic sites the coefficient of a cubic harmonic is stored in the first of its LM entries, divided by its `c_kub`, and the other entries are zero.
- Each radius is independent; they are computed on all cores and the result does not depend on the thread count.
- Not migrated: spin polarization, other functionals (Wu-Cohen is next to nothing, the meta-GGAs need the kinetic energy density), `EECE`/`HYBR`, the Gauss-Legendre product grid that the test switch `NLEB` selects, the alternative routine chosen by a file `.xcpot1q`, stress.

**Exchange-correlation in the interstitial** (migrated: `wienx-potential::mesh`; LDA, PBE, PBEsol; no spin polarization yet). `xcpot3.F`.

- **Mesh.** Along each axis twice the largest index of any plane wave plus one, or the size on line 3 of `case.in0` if positive, times the enhancement factor there, raised to the next product of 2, 3 and 5. The mesh divides the vectors `AVEC`: those of the cell the plane-wave indices refer to, which for centred lattices is the conventional cell.
- **To real space.** Every member of a star gets `ρ(star)·phase/size of the star`, half of it per spin, and one unnormalised transform with `exp(−i…)` gives the density on the mesh. (With coefficients defined by `ρ(r) = Σ ρ(K) exp(+iK·r)` that is the density at `−r`; the scalars below do not notice.) Negative values are set to zero.
- **Gradients.** At each point a quadratic `c·(1, x, y, z, x², y², z², yz, xz, xy)` is fitted by least squares to the density differences at the surrounding points: the 27 points of the 3×3×3 block, for the hexagonal lattice 21 points (the 7 nearest in the plane, in three planes). The inverse of the 10×10 normal matrix is computed once. From `c`: `∇ρ = (c₂,c₃,c₄)`, `∇²ρ = 2(c₅+c₆+c₇)`, and `∇ρ·∇|∇ρ| = g·H·g/|g|` with the Hessian of the quadratic.
- **Functional.** As in the spheres, with gradient corrections dropped at densities up to 1e-9.
- **Very low densities.** If any point has a spin density between 1e-9 and 2e-8, the potential at every point below 2e-8 is replaced by the mean potential of the points in that window. (A file `.rho_min` changes the two limits in the original; not supported.)
- **Back.** The potential and the energy density are transformed with `exp(+i…)`, divided by the number of points, and the coefficient of a star is the value at its first vector times the size of the star; stars whose index reaches half the mesh size get zero.
- **Agreement with the original is to rounding, not bit for bit** (DECISIONS D-019): FFTW and the LAPACK inverse of the original round differently from the transforms and the Cholesky inverse used here. Measured: see SCIENTIFIC_VALIDATION.md.

**Step function and the files for `lapw1`** (migrated: `wienx-potential::step`, `files::vsp`, `files::vns`). `rean0.F`, `rean4.F`.

- **Step function.** Its Fourier coefficients times the cell volume are known in closed form: `U(0) = Ω − Σ V_sphere` and `U(K) = 3 Σ_atoms V_sphere (q cos q − sin q)/q³ · exp(iK·r_atom)` with `q = |K|R`. They are evaluated for every vector of the FFT mesh, not only for the stars of the density.
- **Product.** The total potential `V_C + V_xc` is put on the mesh from its star coefficients, both it and the conjugated step function are transformed with `exp(−i…)`, the real parts are multiplied, and the product is transformed back. The coefficient of a star is the average over its members with the conjugate phases; divided by the cell volume it is what `case.vns` lists. As in the original, a star with a member at or beyond half the mesh size keeps the partial sum collected before that member.
- **Files.** `case.vsp` holds `r·V_00(r)/√4π` for each atom, `case.vns` the other harmonics as they are and the plane-wave list above. With `R2V` the original also writes `case.vcoul`, `case.r2v` (exchange-correlation) and `case.vtotal` with `r²·V_LM` and the plane-wave coefficients without the step function.
- The sphere parts involve no transform and are identical to the original to the last printed digit; the plane-wave list agrees to rounding (D-019).

**Energy integral** (migrated: `wienx-potential::energy`, `step::integrals`). `energy.F`, `rean3.F`, the end of `xcpot3.F`.

- `:DEN` in `case.scf0` is, in Rydberg, `−∫ρ (V_xc − ε_xc + V_C/2) − Σ_atoms (Z/R)(Z + R·V_C(R)/2 − Q)·mult`, where `Q` is the electron charge in the sphere and `V_C(R)` the spherical average of the Coulomb potential on the sphere. `mixer` adds the eigenvalue sums to obtain the total energy.
- **Spheres.** One radial integral per lattice harmonic with the rule of `charge.f`. For `L = 0` the Coulomb part is `VCOUL2`: half of the electronic potential plus `√4π Z/R`. On cubic sites the members of a cubic harmonic are combined with `c_kub` before the product. The loop over the two (equal) spins is kept, so each integral is added twice.
- **Interstitial.** Half the density per spin and the potential `V_xc − ε_xc + V_C/2` are multiplied on the mesh, transformed back, and summed against the step function: `∫_I f = Σ_K f(K) U(K)`.
- **`KXC`.** Two further integrals in the same way: `:INTRV`, `−∫ρ V_eff` (in the spheres with the full `−2Z/r`), and `:EXC`.
- **Charged cell.** `:EBG` adds `ρ_background/2 · ∫V_C` over spheres and interstitial. The original cannot combine it with `KXC` (it then reuses an array it has overwritten); `wienx` refuses that combination.
- Possible defect of the original, copied as is and to be reported: the sphere part of `:EBG` is divided by the multiplicity in the integrand and multiplied by it in the sum, so of each set of equivalent atoms only one sphere is counted. Only charged cells are affected.
- Possible defect of the original, copied as is and to be reported: on cubic sites the sum over harmonics skips every entry with `M = 4`, so for `L = 9` the cubic harmonic that starts at `(9,4)` is integrated but not added. It needs harmonics up to `L = 9` in the density, which the default `LM` lists (up to `L = 6`) do not have.

**Field gradient, force term and `case.scf0`** (`wienx-potential::{efg, scf}`). `efg.f`, `workf1.f`, the output part of the main program.

- **Electric field gradient.** For every atom that is not on a cubic site and has more than one harmonic, the five `L = 2` components of the Coulomb potential at the nuclear radius (`2.2677e-5 A^{1/3}` bohr, the first mesh point at or beyond it; the masses `A` are single-precision constants in the original and are kept so) are scaled by `½ r⁻² √(15/4π) · 324.13909 · 0.02997925` to 10²¹ V/m² and put into the traceless tensor `V_xx = V22 − V20/√3`, `V_yy = −V22 − V20/√3`, `V_zz = 2V20/√3`, `V_xy = V22M`, `V_xz = V21`, `V_yz = V21M`. Both the total and the part that comes from the interstitial potential (`SRF`) are reported.
- **Diagonalization.** The original uses a general (unsymmetric) eigenvalue routine: balancing with isolation of eigenvalues, elimination to Hessenberg form, QR iteration, back substitution, eigenvectors scaled to a largest component of one. It is reproduced step by step, including the branches for complex pairs, because the order of the eigenvalues and the scaling of the vectors are printed. `:EFG` is the eigenvalue of largest magnitude, `:ETA = (V_xx − V_yy)/V_zz` with the smallest magnitude as `V_xx`. `:ANG` is `acos` of the x component of the first vector divided by the norm of the x components of all three vectors. With vectors of unit length that would be the angle between the x axis and the first principal axis; the vectors are scaled to a largest component of one instead, so the printed angle is that angle only approximately. Copied as is; to be asked of the authors.
- **Force term.** `:FHF` is `Z √(3/4π) V_1M(r₁)/r₁` at the first mesh point for the three `L = 1` harmonics, in mRy/bohr and in the local frame; printed for all atoms as soon as one atom has an `L = 1` harmonic. It is only the Hellmann-Feynman part of the force; `lapw2` and `mixer` add the rest.
- **`:VZERO`, `:VZERY`, `:VZERX`.** Sums of the real parts of the plane-wave coefficients with two zero indices: the potential (total, Coulomb, exchange-correlation) averaged over the plane across an axis, at the origin and at half a lattice vector. Used for work functions of slabs.
- **`case.scf0`** is written line by line as the original does, for the default test switches of `W2kinit.F`.

**Functional selection.** The first line of `case.in0` holds a legacy number (5 LDA, 13 PBE, 19 PBEsol, 11 Wu-Cohen, 28 mBJ, 40 SCAN, 59 r2SCAN) or names such as `XC_PBE` or `EX_... EC_... VX_... VC_...`. Libxc names go to that library when it is compiled in.

**Also computed by the original, not migrated yet.** Stress, the density continuity test printed to `output0`, an external electric field.

## Basis and matrices (`lapw1`)

**Radial functions.** Scalar-relativistic equation for large and small components, integrated outward with an implicit Adams-Moulton method (`outwinb.f`). The energy derivative is a central difference with step 2e-3 Ha, then orthogonalized to `u`.

**Details of the atomic part that a port must copy** (all confirmed by the comparison):

- The first three mesh points come from the power series `r^s`, the fourth from a three-step and the others from a four-step Adams-Moulton formula. `u` is normalised with the weights 1 and `1/c²` for large and small component (non-relativistic: `c = 1e10` in the equation and a weight of 1e-22).
- The search for a linearization energy (`select`) steps away from the starting energy in both directions until value and slope at the boundary have changed sign, then refines each energy in up to 20 passes with halved steps down to 1e-8 Ha. Its inner loops run over a real variable: the number of passes is fixed first and the energy advanced by repeated addition, which decides the last digits of the result. The upper limit of the search is 0.5 Ha, or half the Fermi energy plus 0.25 (0.5 for `l > 1`) if the Fermi energy exceeds the single-precision constant 0.8.
- An energy of 0.30 in `case.in1` stands for an energy relative to the Fermi energy of the first line: 0.2 Ry below it, or above it for the second line of the same `l`; five rules are applied in sequence, each to the result of the one before.
- If `|u(R)| < 1e-4` the energy of that `l` is lowered once by the single-precision constant 0.01.
- The node counts printed with each function are those of the last three integrations, also where only one of them is new (local orbitals).
- A second-derivative local orbital uses the five energies `E`, `E ± 4e-3`, `E ± 8e-3` Ha with the weights -30, 16, -1 over 12 h².
- Harmonics of the potential with `l > 2 LNSMAX` are dropped; for cubic sites the remaining functions are combined into cubic harmonics in place, each line of `cbcomb` using the value the line before has just stored.
- The sign of `m` of a harmonic is not stored with the Gaunt coefficient: every pair `(m, m')` with `m - m' = ±M` gets its own entry.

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

**Details of the plane-wave lists and matrices that a port must copy** (all confirmed by the comparisons; migrated: `wienx-electronic-structure::lapw::{lattice, waves, warp, hamiltonian}`):

- The sphere radius used everywhere is not `RMT` of `case.struct` but `R0 exp(DX (N-1))` with `DX = ln(RMT/R0)/(N-1)`, which differs from it in the last digits.
- `COORS` builds the list of plane waves in a box of `NVEC` vectors, sorts by length, and if more than `NMATMAX` remain keeps the shortest and cuts at the last change of length above 1e-5 (`:WARN` in `case.scf1`). On ties at the end of the full list the last entry is replaced. `LOPW` then picks for every local orbital of every set of equivalent atoms the first `multiplicity × (2l+1)` plane waves whose structure factors times spherical harmonics are linearly independent, and stops with "Plane waves exhausted" if the list does not contain enough.
- `INILPW` marks the linearization energies of APW+lo by adding 200 Ry before it writes the file headers and subtracts the 200 again in place. The energies with which the matrices are built have therefore lost their last digits (about 1e-14 Ry).
- `HAMILT` sets up the matrices in blocks of columns (192 in the real version, 96 in the complex one, or the width given with `BL` in `case.in1`). The Bessel functions of the plane-wave part are computed again only if the sphere radius differs from that of the atom before by more than 1e-10; the functions for the columns also when the block changes. Two atoms with the same `RMT` but different `R0` have radii that differ in the last digits, and the second is then treated with the Bessel functions of the first (defect D-21 below, effect about 1e-15).
- The factor `i^l` in the local-orbital part of `HAMILT` is set to one for every atom and turned only after all `l`; it drops out of every product, but the values must be the same to get the same rounding.
- Interstitial overlap: `3 V_sphere (x cos x - sin x) / x³` per atom with the sum of the phase factors of its equivalent positions; the warped potential is added from a table over all differences of plane-wave indices, built by star (`RDSWAR`, `WARPIN`).
- `HNS` sorts the combinations `(l, l', L M)` as `LMSORT` does and adds each group with a rank-2k update (`DSYR2M`/`ZHER2M`, own routines built on `DGEMM`/`ZGEMM`). These sums are left to BLAS, so the Hamiltonian is reproducible only to rounding (decision D-021).
- Complex times real is compiled as a full complex product with the real number promoted, and `-g*i` is read as `-(g*i)`: both decide the sign of zeros, which reach `case.nsh`.
- `case.nsh` (unit 71): a header record of 120 characters; per atom its number, then for every combination with `L > 0` one record of six integers and four complex numbers (`uVu`, `dVd`, `uVd`, `dVu` times the Gaunt factor), followed by five records with the local-orbital terms if `l` or `l'` is at most `LOMAX`; a record of zeros ends the atom.

## Eigenproblem (`lapw1`)

| Path | Method |
|---|---|
| Serial, energy window | Cholesky, reduction to standard form, tridiagonal or two-stage band reduction depending on size, selected eigenpairs |
| Serial, all states | LAPACK `SYEVR`/`HEEVR`, or `SYEVD`/`HEEVD` with the `divide` keyword |
| MPI | ScaLAPACK Cholesky, then ELPA two-stage (default if compiled in) or `PDSYEVR`/`PZHEEVR` |
| Iterative | One block-Davidson-type step from the previous eigenvectors, preconditioned by an approximate `(H - sigma S)^-1` stored in single precision |

**Convention of the complex version** (confirmed with the vectors the original writes for GaAs). `HAMILT` computes the elements of row `j` and column `i >= j` of both matrices and stores S there and H mirrored below the diagonal without conjugation. `SECLR4` conjugates the whole array, factorizes the overlap from the upper triangle, and its own reduction (`ZHCGST`) uses the plain transpose of the factor as the lower one; the vectors are conjugated when they are written. A vector `z` of `case.vector` therefore satisfies `conj(H) conj(z) = e S conj(z)`, where `H` is the Hermitian matrix of the stored lower triangle and `S` that of the upper one. A structure with inversion symmetry has real matrices also in the complex version and cannot show a wrong convention.

**Migrated solver** (`wienx-linear-algebra::interval`, decision D-022): Cholesky factorization, reduction to standard form, Householder tridiagonalization, eigenvalues in `(EL, EU]` by bisection, eigenvectors by inverse iteration with reorthogonalization inside clusters, back-transformation; real and complex. The window is that of `case.in1` (`emin`, and `emax` above the Fermi energy of the first line); at most `NUME` (6000) eigenvalues. Eigenvalues agree with LAPACK's to rounding; eigenvectors of degenerate eigenvalues are a different basis of the same space. This reference is plain Rust without blocked kernels and at about 900 basis functions takes about six times as long as the original with OpenBLAS on one thread. `lapw1` calls `wienx-faer::interval`, which keeps bisection and inverse iteration and does the steps that cost n³ operations with `faer`: Cholesky factorization `S = L Lᴴ`, `C = L⁻¹ H L⁻ᴴ` by two triangular solves, tridiagonalization, application of the reflections, `x = L⁻ᴴ y`; a diagonal matrix of phases makes the complex tridiagonal matrix real. On one thread it is as fast as the original. Two things had to be right for the eigenvalues to agree with the reference to rounding: the two solves leave an imaginary part on the diagonal of `C` that grows with the condition of the overlap (1e-10 for an overlap with a Cholesky diagonal down to 6e-4), and the tridiagonalization of `faer` does not ignore it, so it is set to zero (without that, eigenvalues were off by 2e-11 Ry in one of 105 cases); and only the lower triangle of `C` is used.

The iterative path has no inner convergence loop. It relies on the SCF cycle to converge. If old vectors are missing it falls back to full diagonalization.

**Linearization energies.** `select.f` finds the energies where `u` and `u'` vanish at `R` and uses their midpoint. The input value 0.30 is a sentinel replaced by a value relative to the Fermi energy.

## Spin-orbit coupling (`lapwso`)

Second variation in the basis of scalar-relativistic eigenstates, optionally with Dirac p1/2 local orbitals. Solved with `ZHEEVR`, or ScaLAPACK under MPI.

As migrated (`wienx-electronic-structure::spin_orbit`, DECISIONS D-057):

- **Basis.** The eigenstates of `lapw1` of spin down and spin up at a k-point (the same states twice without spin polarization), N = n_dn + n_up. The matrix is diagonal in the eigenvalues plus the spin-orbit term of every atom that is not switched off in `case.inso`.
- **Radial part.** For every atom and spin the radial functions u, its energy derivative and the local orbitals are computed again from `case.vsp` (the solver of `lapw1`, scalar-relativistic); the integrals of (1/(2 M c)^2) (1/r) dV/dr between all pairs of functions of the two spins, with the potential of the spin pair averaged (`kpot` = 1: averaged for all pairs), use the Simpson rule of `lapwso` itself (`rint13` there is not the one of the other programs) and a derivative of the potential by Lagrange interpolation.
- **Angular part.** Matrix elements of l·s between the spherical harmonics of one l, in the frame of the magnetization: the spin axis is turned to the direction of `case.inso` (given in lattice vectors) and from there into the local axes of every atom, with the rotation matrices of the struct file as printed and, for the equivalent atoms, the first symmetry operation that fits.
- **Matching.** A_lm, B_lm and the coefficients of the local orbitals of every eigenstate of `lapw1` in every sphere, for l up to `llmax` of `case.inso`.
- **Eigenproblem.** Hermitian, complex; eigenvalues in (emin, emax] of `case.inso`, all of them for emax above 9.99. The eigenvectors are turned back into plane-wave coefficients and written as two files, one for each spin component; the share of each spin in every state goes to `case.normsoup` and `case.normsodn`.
- **Density (`lapw2 -so`).** See D-057 (4): one electron per state; without spin polarization only the up component is read and counts twice, which is right because the two states of a Kramers pair have the spin densities of each other.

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

**Tetrahedron method as migrated** (`wienx-electronic-structure::valence`, identical to the original in every digit of `case.weight`). Details a port must keep:

- The number of electrons is lowered by 1e-10 before use; the search is for half of it (one spin).
- `EFERMI` accumulates the number of states on a mesh of 1000 energies between the lowest and highest eigenvalue (widened by one step); a band a k-point does not have counts as 3000 Ry. `EFI` takes prefix sums, bisects on the mesh index and interpolates linearly. If the numbers of states at the two ends of that mesh cell differ by more than 1e-7, the cell becomes the new mesh, up to five times; the search also ends with the lower or upper end of the cell if that already holds the electrons within 1e-7, and with the middle of the cell once the step falls below 1e-8 Ry.
- `TOTNOS` converts energies to mesh indices with `INT`. On the refined meshes an eigenvalue far above the cell gives a number beyond the range of an integer; the compiled original then gets the most negative integer, the loops over the mesh stay empty and the tetrahedron is counted as full from the first point. The port reproduces the conversion (`truncate`).
- The energy on the mesh runs by repeated addition of the step, not by multiplication, and the differences between the corner energies are raised to 1e-10 only inside the branches that use them.
- Volume of a tetrahedron: `case.kgen` gives it with twelve digits; the original replaces it by one over the nearest whole number.
- The number after `TETRA` holds two switches. An absolute value of 100 or more turns Blöchl's correction off. The rest is the tolerance within which states of a k-point count as degenerate and get the mean of their weights (if these differ by 1e-6, a single-precision constant): the number itself if its magnitude is at most 0.01, otherwise 1e-6. Contrary to the comment in `fermi.F` and the user's guide, this equalization is always on, also for positive numbers and for zero.
- A gap exists if the lowest state that is not fully occupied lies more than 1e-3 Ry above the highest occupied one; the Fermi energy is then moved to the highest occupied state if it differs from it by more than 1e-4 Ry ("EF-inconsistency corrected").
- The Fermi energy is carried as `EF + 0.5` and printed as that minus 0.5, which need not be the same number in the last digit; `case.weight` and `:FER` hold the result of the two operations.
- The semicore check stops the program for a band below -2 Ry that is wider than 0.3 Ry unless `iqtlsave` is not 1.

**Valence density as migrated** (`wienx-electronic-structure::valence`, `case.scf2` identical to the original, `case.clmval` within the tolerances of DECISIONS D-023). Details a port must keep:

- `lapw2` has its own `LATGEN` and `ROTDEF`: the test for right angles is 1e-12 here, and of several symmetry operations that map an atom on the first of its kind the last one found is used.
- The radial functions are recomputed from `case.vsp` with the energies stored in the head of `case.vector`, not read from `case.in1`; `case.in1` only tells which functions are APW+lo, local orbitals or second derivatives (`HDLO`).
- Its `SPHBES` differs from the one of `lapw1`: the start order of the downward recurrence has no upper limit.
- Bands are summed from the first one above `EMIN` to the last one with a weight; the band range of the interstitial part is counted again from `case.energy` (states up to `EF + 0.5` Ry, less those inside the window whose weight is below 1e-13) and its bands are added in descending order.
- The matching coefficients carry `i^l 4π R² / √V` and the phase of the atom's position; the sums over plane waves are DGEMM/ZGEMM in the original, so their last digits are not defined.
- Partial charges: the l-like charge is split by the symmetry given with `ISPLIT`; the `p` split in `P3SPLT` takes for one of its cross terms only `u` and its energy derivative, without the local-orbital terms; the `f` split has no local-orbital terms at all. Copied.
- `:EPL` and `:EPH` are mean energies weighted with the partial charges below and above the separation energy; an energy without charge is printed as 10.0, and values are clamped to the width of the field.
- The total charge of a sphere is the integral of the `L = 0` density by `charge.f`; densities of harmonics with `M ≠ 0` carry a factor √2.
- Interstitial density: the Fourier mesh is found from the largest plane-wave index of the first k-point only (`kmax + 1`, then the next size with factors 2, 3, 5 that holds twice the range); every band is transformed, its squared modulus weighted and added, the sum transformed back and divided by the number of mesh points and the cell volume; the coefficient of a star is the mean over its members with their phases (real part only in the real version).
- With exactly 17 lattice harmonics the format of the `LM=` line of `case.scf2` writes one more empty line.


## Mixing (`mixer`)

- Unknowns: plane-wave coefficients, sphere densities and, optionally, atom positions, density matrices and orbital potentials, each scaled to a common metric (`PackValues9.f`).
- MSR1, the default, is a multisecant quasi-Newton method. It combines two secant conditions with a weight estimated each step. MSEC3 is the simpler variant. PRATT is linear mixing.
- Regularization filters small singular values with a relative cutoff of 2e-4.
- History is 8 steps by default, 20 at most.
- Step control: a trust region, backtracking when the residual grows by more than 5/3, rejection above 3, and automatic choice of mixing factor.
- MSR1a treats force times 1e-3 as the residual for atom positions.
- The control files contain on the order of 160 numeric constants chosen by experience.

A Rust mixer should reach the same converged result. It should not be expected to follow the same iteration path.

### The bookkeeping of `mixer` as migrated (stage 1, crate `wienx-mixing`)

Everything around the mixing scheme is reproduced to the byte, with straight mixing (PRATT) as the scheme:

- **Positions.** `case.struct` gives positions with eight decimals. The original symmetrizes them (each atom of a set is the average of the images of the first one under all operations, taken modulo the lattice, if the image is within 0.01 bohr), snaps coordinates that the local rotation shows to be special, and appends a block `Precise positions` (`3F20.15`) to `case.struct`. A block that agrees with the rounded positions within 1.5e-8 is used as it is and the file is not written again.
- **Total density.** `case.clmval` (its L = 0 parts times sqrt(4π)) plus `case.clmcor`; the plane-wave list of the new density is cut after the last star whose coefficient exceeds 1e-15 (`:K-LIST`). Without inversion the coefficients of G and −G are made conjugate.
- **Charges.** Sphere charges by the radial rule of `charge.f`; the interstitial charge from the plane waves times the step function (`setn.f`: analytic transform of the spheres, summed over each star). Sums over plane waves use a compensated (Kahan) sum.
- **Normalization.** The plane waves of the new density are scaled so that the cell holds the valence and core electrons (`:NEC01`); a leak above 0.005 electrons per atom gives a warning, above 0.1 an error. The old and the mixed density are scaled as a whole by Z/Q if that differs from one by more than 1e-14 (`YES` in `case.inm`; lines `:VSOld`, `:VSNew`).
- **Mixing.** new·f + (1 − f)·old, element by element, without fused multiply-add (D-025). Without an old density (first iteration) the factor is 1. The charge distance `:DIS` is the square root of the integrated squared difference in the spheres, per atom.
- **Total energy.** Read from the printed lines of the current iteration in `case.scf`: `:SUM` + `:DEN` + core eigenvalues (lines `:1S 001:` and so on) times the occupations of `case.inc` times the multiplicity. The precision of `:ENE` is therefore the precision of those printed lines.
- **Output.** `case.clmsum` with the residue and the change of each plane wave in two more columns, and the lines of `case.scfm` (`:CINT`, `:RTO`, `:K-LIST`, `:NEC`, the charges of the new, old and mixed density `:NTO`/`:NPC`, `:OTO`/`:OPC`, `:CTO`/`:CPC`, `:DTO`, `:DIS`, `:MIX`, `:PTO`, `:ENE`).

Not there yet: a change of the lists of harmonics or plane waves between iterations, spin, density matrices and orbital potentials, moving atoms inside the mixer (MSR1a). The total force is printed since 2026-12-28 (next section).

### The multisecant scheme MSR1 (`qmix9.f` and its helpers; `wienx-mixing::multisecant`)

Migrated for the settings of the template `case.inm` (`MSR1`, factor 0.2, 8 memories, no option lines) and connected to `wienx mixer` and `wienx scf`. Validation grades in DECISIONS D-026.

- **Vector of unknowns** (`PackValues9`, `pack`). Plane waves first (real parts only with inversion), each times `sqrt(V_cell) sqrt(4π)` and divided by the square root of the size of its star (first one: 1); then per atom and harmonic the radial values times `sqrt(mult) sqrt(dx/r0) exp(−dx (j−1)/2)`, with the square roots of the end weights 17/48, 59/48, 43/48, 49/48 on the first and last four points, and `sqrt(4π)` on harmonics above the first. `P` is the old density, `F` the new minus the old. `:PLANE:` and `:CHARG:` print the norms of `P` and `F` per atom for the two parts. `:FULLRMS/Atom` is the compensated norm of `F` divided by the square root of the number of atoms in the cell.
- **Bounds** (`GetOpts`, `WhatTrust`, `StepOK`, `PostTrust`, `trust`). Start: plane-wave bound `max(0.2, 0.115 + 0.0115 N)`, total sphere charge `max(0.2, 0.0375 N)` (N atoms in the cell), one sphere 0.0325, step length `BLim` 0.125 (0.1 with d or f elements, Z 21–29, 39–47, above 56). The plane-wave change counts the first plane waves with |G|² below 0.196534634 (at most 64). In the standard mode only the step length is tested: `|step| · factor ≤ BLim · |F|`.
- **State between iterations.** `case.broyd1` (unit 31, Fortran unformatted): record 1 `DMIX, NITER, nq3, VERSION ('MUL9' without atoms and density matrices), BetaS, XTrust`; 2 `RedPred, QTLB, Reject, WasBack, DidPC`; 3 `Chg, CTO, PW, CTO_ave, PW_ave, DM_ave, Chg_ave, scl_constr, scl_con2` (read back in the order `…CTO_ave, DM_ave, PW_ave…`, as in the source); 4 `Dmix_Pred, Beta_Pred, BLim_Pred, Atom_Pred, CTO_Pred, Chg_Pred, PW_Pred`; 5 `RawPratt, NLast`; 6 `YUnPred`; 7 `SPred`. `case.broyd2` (unit 32): the histories `HistDMIX, HistDMIXT, HistRed, HistPred, HistBLim, HistSL, HistMag, HistBetaS`, one record each, one more entry per iteration. `case.broyd2NNN` (one file per iteration, number `iskip+memory+1`): the position `P` and `−F`. Files older than 21 iterations are removed. The exchange of two entries of record 3 is defect D-24.
- **First step** (no history, or after a restart; label 119/1000 of the source). `:INFO: Pratt in use`; factor from `stepbound8` (`trust::first_factor`): `max(q_in, 0.05) · (R + exp(−2.25 · max(:DIS, qelmax))) · 0.5`, R = 0.1 (with d/f: limit × 1.1, R = 0.05, × 0.25), not below `dmixbase` (0.001), not above `q_in` and 0.05; then not above 0.035 (0.025 with d/f); divided by 3 after a QTL-B warning; if the two `:NEC` values differ from the number of electrons by more than 0.5 in sum, a third of it and at most 0.01. The step is shortened by factors 1.05 until `StepOK`. Then `PostTrust`, the line `:TRUST:`, the lines `:DIRP`, `:DIRQ`, `:DIRT` (`WriteMetrics`, `trust::metrics`).
- **Pseudo-charge correction** (`Radial2`, `pseudo`). On the first step only: if the charge that the plane waves put into the spheres differs between new and old density by more than 0.125 in sum, the difference is taken out of the plane-wave part of the residual and put into the spherical harmonic of each sphere. The sums over plane waves start from zero and the term of G = 0 is added last, as the OpenMP reduction of the original does even on one thread.
- **Restart from a converged density.** A history that starts with a charge distance below 0.05 (0.025 with d or f elements) begins in the restart mode (`:NOTE :  Forcing a restart`): greed `min(bound, 0.05)` (half of it with d/f), and the files `.BLim` (step bound 0.1) and `.Restart` are left for the next call, which reads and removes them: its header says `* Restart from converged density *`, the control of the potential jump is skipped and the step bound is the one of the file. `wienx mixer` writes and reads the two files as the original does. Not taken if the two `:NEC` values are off by more than 0.5.
- **Call from the main program** (`mixer.F`). The charge distance handed over is `max(:DIS, qbig/3, qrms)`, with `qbig` the largest distance of one atom and `qrms = sqrt(0.5 Σ q² mult / Σ mult)`. `MSR1` sets `MSEC_MODE = −1`, 8 memories unless the third line after the factor in `case.inm` gives another number; `MSR2`/`MSEC4` mix only the first harmonic this way and the others straight with `min(3 · greed, 0.6)`. After the step, without inversion, imaginary parts of the *new* plane waves below 1e-15 are set to zero. A first, straight step prints `:MIX  :  PRATT  REGULARIZATION: … GREED:…` followed by one blank and the limit word (16 characters); steps with history print the scheme (`MSR`, `MSE`, …), the trust mode, `XTrust` (F5.2), the relative step (F8.4) and the limit word. Without an old density the main program mixes nothing (factor 1) and empties `case.broyd1`.
- **Steps with history** (`later`). Memories: one more per iteration up to 8, files of 21 iterations kept. `ReNorm` scales the differences `S` (positions) and `Y` (residuals) to the current point; `GenMat` builds `S'S`, `Y'Y`, `S'Y`; `EstSLam` (`:INFOSL`) the scale between the two; `ModeSwitch` chooses among the secant forms (`MSR1`, `MSE1`, `MSD1` in the `:MIX` line) from running means (weight 0.5) of what each would have predicted; `SetDiag` sets the regularization (2e-4 of the largest singular value); `HistBound` (`:PREDicted`) bounds greed and step from the history; `LimitDMIX8n` prints the eigenvalue table and the `:SING`/`:RANK` lines and fixes the greed; `BLimTrust` (`:TRUST:`) moves the bounds by at most a factor 2 per step; `Prediction` and `MSEC8` form the step, `TrustStep` (`:DTRUS`) shortens it to the bound by a damped solution found with a golden-section bisection. `PotControl`/`StorePot` (`:INFOC`, `:INFOP`) read the potentials of the last iterations from `case.scf` (Coulomb potential at the nuclei, potential at zero) and halve the bounds, down to a quarter at most, if the potential at zero changed by 0.35 or more between the last two.
- **Residual that rises** (`:INFOF` with three flags). Above 5/3 of the last one: the "stiffer" setting for the bounds. Above 3 times, from the third iteration: the last step is rejected, the scheme returns to the position before and takes a shorter step (`BACK` in `:MIX`); if the residual is above 3 times again in the call after a rejection or a step back, a straight step from the position before (`PRATT`). Between 5/3 and 3 times, or above 3 in the second iteration: a step back, in which the scheme works from the position before with the last two entries exchanged, once; if the residual is still high after it the scheme goes on from where it is. All three ways are compared with the original by `compare_msr1.py --stress`.
- **Small matrices** (`dense`). Singular values by one-sided Jacobi rotations, eigenvalues by reduction to Hessenberg form and shifted QR; pseudo-inverses with the filter `s²/(s² + λ²)`. See D-026 for what this means for the comparison.
- **`case.in1`.** The mixer itself reads `EF` and the value after `Old` from the first line of `case.in1` and, from the second iteration of a history on, rewrites that line as `(a10, F19.15, ' Old ', F22.15)` with the value it found there (the old one after a step that made the residual grow by more than `TolError`). The script `x` then works the new Fermi energy in as described under the control of the cycle.
- **Refused** (the command says so): a factor other than 0.2 (`User` then changes the number of memories, `dmixbase` and the speed of the bounds), fewer than 4 memories, option lines in `case.inm`, a history written by another scheme or with another number of plane waves, a residual that rises much in the step right after a restart, the fallback of `TrustStep` to a straight step when no damped step fits the bound, and the files by which the user steers single steps (`.pratt`, `.msec`, `.pmsec`, `.fast`, `.restart`, `.push`, `.pull`, `.Climit`, `.CTOlimit`, `.PWlimit`, `.Beta`, `.Pseudo`, `.NoPseudo`). Not migrated at all: `MSEC3` and the other schemes, `MSR1a` (atoms), `MSR2`/`MSEC4`.

## Control of the cycle (`run_lapw`, `x`, `testconv`)

The cycle of WIEN2k is a shell script. What it does to the numbers, as migrated in `wienx-scf`:

- **Order.** `lapw0`, `lapw1`, `lapw2`, `lcore`, `mixer`. Before `lapw0` the potentials are copied to `case.vsp_old`, `vns_old`, `r2v_old`; before `mixer` the density is copied to `case.clmsum_old`, which `mixer` reads as the old density. After `lcore` the files `case.scf0`, `scf1`, `scf2`, `scfc` are added to `case.scf`, after `mixer` `case.scfm`. `mixer` reads the energies of the iteration from `case.scf`, so this order is part of the total energy.
- **Fermi energy in `case.in1`.** After every `lapw2` the script `x` rewrites the first line of `case.in1`: `EF` = 0.6666666666667 × the Fermi energy just printed + (1 − 0.6666666666667) × the value in the file, limited to ±0.6 Ry around the value in the file. `lapw1` places the linearization energies of the next iteration relative to it, so without this step the cycle converges to another energy (1e-4 Ry for silicon). The arithmetic is `bc -l`: decimal, 20 digits after the point, cut and not rounded; the value is written with 20 digits and read back from columns 11 to 27, that is with 16. `wienx-scf::in1` does the same with integers and writes the same text.
- **Convergence** (`testconv`). Energy: half the sum of the distances of the last `:ENE` value from the two before it, below the limit (`-ec`, default 0.0001 Ry). Charge: the last `:DIS` value (columns 33 to 43) below the limit (`-cc`). Both need three values in `case.scf`, which keeps the lines of earlier runs. With `-cc` alone the energy is not tested. Decimal arithmetic of `bc`; equal to the limit does not count as below.
- **End.** All tests that were asked for met, or the iterations used up (`-i`, default 40), or a file `.stop`.

Not migrated: everything else of `run_lapw` (spin, spin-orbit coupling, hybrid functionals, forces and the switch of `case.in2` to `FOR`, moving atoms, `-p`, iterative diagonalization, `-in1new`, restart of the mixer after `riter` iterations, removal of `case.broyd*`).

## Forces and the optimization of positions

**Forces as migrated** (`wienx-electronic-structure::valence::force`, `wienx-mixing`, `wienx-scf`). All in
mRy/bohr; per inequivalent atom in its local coordinates until the mixer turns them.

- Total force `F = F_HF + F_core + F_val`: `:FHF` from `lapw0` (the `L = 1` part of the Coulomb potential at
  the nucleus), `:FCO` from `lcore` (core density times the gradient of the potential), `:FVA` and `:FSU`
  from `lapw2` in mode `FOR`.
- `:FVA` (`fomai1`, `fomai2`, `fomai3`, `vdrho`): the integral of the valence density with the gradient of
  the potential (the `L = 1` components of the density against `dV/dr` and `V/r` of the spherical and
  non-spherical potential, radial derivative by spline), plus the incomplete-basis-set correction: the
  sums over states of matching coefficients and their derivatives with respect to the atom, `i(k+K)` times
  the coefficients, with the matrix elements of `lapw1` (`case.nsh`: radial integrals of the spherical and
  non-spherical Hamiltonian between `u`, `u̇` and the local orbitals), divided by the multiplicity.
  `K` enters as the integer vector, turned by `rotij`, `BR1` and the local rotation. Components that the
  site symmetry forbids are not computed: an atom has a force component only if the `LM` list of
  `case.in2` holds the `L = 1` harmonic for it.
- `:FSU` (`fsumai1`): the discontinuity of the kinetic energy at the sphere surface, a sum over stars of
  `Σ_w (|(k+K)ψ|² − ε|ψ|²)` in the interstitial against `j_1(|K|R)` with the phase of the atom.
- Mixer: sum of the parts; `:FOR` (F15.3 as "partial forces" while `lapw2` has not printed `:FVA`, F15.6 as
  "total forces" after), `:FGL` in the coordinates of the cell (inverse of the local rotation, transposed),
  `:FCHECK` the sum over all atoms of the cell with the operations that make the equivalent atoms.
  `lapw0` prints no `:FHF` when no atom has a free coordinate; then there are no force lines.
- `run_lapw -fc` (`wienx scf -fc`): after `lapw0`, if energy and charge had converged in the iteration
  before, the last three `:FOR` lines of every atom are compared, `(|F₃−F₁| + |F₂−F₁|)/2 < limit` for each
  component; then the first line of `case.in2` becomes `FOR`, and the run ends after the iterations that
  follow have converged again. With `-fc` and no `-ec` the energy is not tested.

**Optimization of positions** (`wienx-scf::relax`, `wienx-workflow::positions`; WienX's own, D-061).

- Variables: the Cartesian coordinates (bohr) of the first atom of every set of equivalent atoms, each
  scaled by `√mult`; gradient `−√mult · F/1000` (Ry/bohr), so that the scalar product is the change of the
  energy of the cell. Cartesian from the coordinates of the struct file: `r = 2π (BR1⁻¹)ᵀ x`. The equivalent
  atoms follow by `Δx(a) = R_a Δx(first)` with the rotations of `ROTDEF`. Because the forces have the
  symmetry of the site, so has every step: the space group is kept without projection.
- BFGS: inverse Hessian started at `1/k` with `k = 0.5 Ry/bohr²`, updated with every pair
  `s = x_{i+1} − x_i`, `y = g_{i+1} − g_i` for which `s·y > 0` (others are skipped), step `−H g`. L-BFGS: the
  two-loop recursion over the last 8 pairs with the scaling `s·y / y·y`. Conjugate gradients:
  Polak-Ribière with restart at negative `β`, step length from the secant of the last two gradients along
  the last direction, `1/k` at the start.
- No line search: every step is taken, shortened so that no atom moves farther than `-maxstep` (default
  0.2 bohr), and halved (up to 5 times) while `nn` finds overlapping spheres. Atoms held in place have
  zero gradient and zero step.
- A geometry is one cycle to total forces (`-fc` at half the threshold and at most 1 mRy/bohr, `-ec 1e-4`
  unless given); from the second geometry on the density starts from `dstart`. Converged when the largest
  `|F|` over the atoms that may move is below the threshold (default 2 mRy/bohr; 1 mRy/bohr =
  0.025711 eV/Å).

## Volume series and equation of state (`optimize`, `optimize.job`, `eosfit`)

- `optimize` (choice 1): the fourth line of the struct file is read with `6F10.6`, `a`, `b`, `c` are multiplied
  by `(1 + p/100)**(1./3.)` and all six numbers written with `6F10.6`; every other line is copied as `A79`
  (cut or padded to 79 columns). The exponent is a single-precision constant, 0.3333333432674408 once promoted,
  so the factor differs from the cube root in its eighth digit; WienX keeps it (`volume::scaled`) to write the
  same files. The names carry the change as `F7.2` with underscores for blanks (`case_vol___-5.00.struct`).
  `case_initial.struct` is the template and is reused by a later run unless removed.
- `optimize.job`: per struct file `cp` to `case.struct`, `clmextrapol_lapw` (the density extrapolated from the
  one before; alternative named in the script: `x dstart`), `run_lapw -ec 0.00001`, `save_lapw`. Nothing else
  of the initialisation is repeated: sphere radii, `case.in1` (RKmax), `case.in2` (GMAX), `case.in0` (Fourier
  mesh) and `case.klist` (in internal coordinates, so unchanged by a uniform scaling) stay. WienX does the
  same with `dstart` per volume.
- `eosfit` reads `case.vol` (volume, energy per line) and fits, by `lmdif` with `ftol = 1e-16` from the
  starting values V0 = the third volume, B = 100 GPa, B' = 5: EOS2, Murnaghan, Birch-Murnaghan (third order),
  Vinet-Rose and Poirier-Tarantola. Its Birch-Murnaghan energy is
  `E0 + 9/16 (B/14703.6) V0 [(η²-1)³ B' + (η²-1)² (6 - 4η²)]`, `η = (V0/V)^(1/3)`. With `x = V^(-2/3)` this is a
  cubic polynomial in `x` (a quadratic one for B' = 4), so the least-squares fit is linear: WienX
  (`wienx_scf::eos`) solves the normal equations in the variable `x/x_mid - 1` and energies from their mean,
  takes the stationary point with positive curvature, and gets `B0 = 4/9 E_yy / V0` and
  `B0' = 4 + 2/3 E_yyy / E_yy` from the derivatives with respect to `y = x/x0 - 1`.
- Constant: `eosfit` converts with 14703.6 GPa per Ry/bohr³; CODATA 2018 gives 14710.5076 (Ry =
  2.1798723611e-18 J, bohr = 0.529177210903e-10 m). WienX uses the latter; its B0 is larger by the factor
  1.00047.

## Orbital potential, LDA+U (`orb`, `lapw1 -orb`, `lapw2 -orb`, `mixer -orb`, `runsp_lapw -orb`)

- **Interaction** (`Vcalc.f`, `t3j.f`): `Vee(m,m2,m1,m3) = Σ_k a_k(m,m1,m2,m3) F_k`, k = 0, 2, .., 2l, with
  `a_k = 4π/(2k+1) Σ_q <lm|Y_kq|lm1><lm2|Y_kq*|lm3>` from 3j symbols. Slater integrals from U and J:
  `F0 = U`; d: `F4/F2 = 0.625`, `J = (F2+F4)/14`; f: `F4/F2 = 451/675`, `F6/F2 = 1001/2025` (single-precision
  quotients), `J = (286 F2 + 195 F4 + 250 F6)/6435`. No ratios for other l.
- **Potential and energy of one spin** (`vldau.f`), with the density matrices `n^σ` of the shell (complex,
  `n(m,m') = Σ conj(A_m) A_m'`): `V^σ(m,m') = Σ [Vee(m,m2,m',m3) (n^σ + n^-σ)(m2,m3) − Vee(m,m2,m3,m') n^σ(m2,m3)]`
  minus the double counting. Fully localized limit (`nsic` 1): `V_dc = U (N − 1/2) − J (N^σ − 1/2)`.
  Around the mean field (`nsic` 0): the density matrices are replaced by their deviation from the mean
  occupation `N^σ/(2l+1)` before the sums, no further term. Mean field Hubbard (`nsic` 2): the same with the mean
  occupation of both spins together, `(N^up + N^dn)/(2(2l+1))`.
  `:EORB` of a spin is `E_ldau − E_dc/2 − Tr(n^σ V^σ)` (each spin carries half of the double counting): the
  mixer adds both to the total energy with factor 1 (the sum of eigenvalues already holds `Tr(n V)`).
- **Hamiltonian** (`horb.F`): `<φ_i|V|φ_j> = Σ_mm' conj(a_i,lm) V(m,m') a_j,lm'` with the coefficients of u,
  u̇ and local orbitals and their radial overlaps; the real version keeps the real part.
- **Density matrix** (`lapw2`, `p3splt`/`d5splt`/`f7splt`, `symmetrization.f`): accumulated with the weights of
  the states for the first atom of each set, then averaged over the operations that leave that atom in
  place (Wigner D matrices from the Euler angles of the rotation in Cartesian axes; local rotation matrix
  before and after) and over time inversion.
- **Mixing**: the density matrices of both spins are appended to the vector of the multisecant method with
  the weight `sqrt(multiplicity)·sqrt(4π)`; with `PRATT` they are mixed with the factor of the density. A
  change of their set (the first iteration with them) forces `PRATT` with at most 0.05 and a new history.
- **Iteration** (`runsp_lapw -orb`): `lapw0`; density matrices kept as `_old`; `orb -up`, `orb -dn` (left out
  while there is no density matrix); `lapw1 -orb`; `lapw2 -orb`; `lcore`; `mixer -orb`. The potential itself
  is never mixed.

- **Force** (`SRC_lapw2/fomai1.f`, `fomai3.F`; active when the energy file carries the marker `-99.0` that
  `lapw1 -orb` writes, in WienX when `lapw2 -orb` runs in mode `FOR`): for the atom with the potential and every
  state with weight `w`, `F_i += 2 w Im Σ_{m,m'} V(m,m') [ A*_{lm} ∇_i A_{lm'} + B*_{lm} ∇_i B_{lm'} <u̇|u̇> ]`,
  where `∇_i A` are the coefficients summed with the factor `(k+K)_i`, as in the other valence terms; with local
  orbitals the pairs `C* ∇C` (no overlap factor, as written in the original) and the mixed pairs with `<u|u_lo>`
  and `<u̇|u_lo>`. The term is added to the valence force before symmetrization and printed by the original as
  "+ ORB". The part with local orbitals of the second kind has no reference run (see STATUS) and is refused.

## Phonons by finite displacements (`wienx calculate -phonons`, Phonopy)

Nothing of this is in WIEN2k itself; its users run Phonopy or PHONON beside it. What WienX computes and what Phonopy:

- **Phonopy** (helper `phonons.py`, Python API): the supercell `diag(n1, n2, n3)` of the unit cell, the
  displacements that the symmetry requires (one atom moved by a length, default 0.01 Å, each), the force constants
  from the forces by its least-squares fit, the dynamical matrix at any q by Fourier interpolation (exact at wave
  vectors commensurate with the supercell), frequencies along the path and on a Γ-centred mesh, the density of states
  by the tetrahedron method, free energy, entropy and heat capacity from the frequencies of the mesh in the harmonic
  approximation (per primitive cell), and the irreducible representations of the modes at the zone centre.
- **WienX**: the unit cell is the cell the fractional positions of the struct file refer to (all atoms of the
  conventional cell for F, B and C lattices; the rhombohedral cell for R), with its vectors in the Cartesian axes
  of WIEN2k (`latgen`). The primitive cell is given to Phonopy as the matrix of the primitive translations in that
  cell. A displaced supercell becomes a struct file: atoms are grouped by the equivalence spglib finds for the
  displaced cell, each atom keeps sphere radius and radial mesh of its site in the unit cell, and the initialisation
  (`nn`, `symmetry`, …) finds the operations again. The k-mesh is that of the unit cell divided by the number of
  cells along each axis (rounded up), or the number of k-points divided by the number of primitive cells.
- **Forces.** A cycle with `-fc` ends with total forces on the first atom of every inequivalent set, in mRy/bohr in
  the local coordinates of the atom (`case.scfm`). They are turned to the Cartesian axes and carried to the
  equivalent atoms by the rotations that generate them (as in the optimization of positions, stage D), then
  expressed in Phonopy's axes through their covariant components on the lattice vectors (`f·a_i` is the same in
  both frames, which differ by a rotation at most) and multiplied by 13.605693122994 / 0.529177210903 / 1000 to
  eV/Å. The mean force over all atoms, which vanishes for an exact calculation, is taken off before the fit and
  reported as drift.
- **Activity at the zone centre.** For each set of degenerate modes with a named representation: infrared-allowed
  if the representation is contained in that of a vector (x, y, z), Raman-allowed if in that of a symmetric tensor
  of rank two, both by the characters Phonopy gives for the point group. The three acoustic modes are left out. This
  is a selection rule, not an intensity.
- **Overlaps between k-points** (`overlap.rs`; the formulation of `w2w` of wien2wannier, GPL v3, mode MMN).
  `M_mn(k, b) = <u_mk | u_n,k+b>`. In a sphere the plane wave `exp(-i b·r)` is expanded in Bessel functions and
  spherical harmonics up to `LJMAX` (3 in BerryPI's `case.inwf`), the states in `u_l`, `du_l/dE` and local orbitals
  up to l = 5 (`Lmax2` of `w2w`), the radial integrals `<u|j_L|u'>` with large and small components, the angular
  ones Gaunt numbers; the phase `exp(-i b·R)` of the sphere. In the interstitial
  `Σ conj(c_m(G)) c_n(G') Θ(G + G0 - G')` with the step function of the spheres, `G0` the reciprocal lattice vector
  that closes a pair across the zone boundary. Differences from `w2w` by design: the speed of light of the rest of
  WienX (137.0359895, `w2w` has 137.0359991), all plane waves of both k-points in the interstitial sum.
- **Berry phase and polarization** (`berry.rs`; King-Smith and Vanderbilt; the procedure of BerryPI, GPL v3). On
  a mesh `n1 × n2 × n3` over the whole zone without shift, every k-point starts a string along each reciprocal
  vector `b_i` of the primitive cell; its phase is `Σ arg det M(k, k + b_i/n_i)` over the occupied bands, the
  arguments added, the last step closed with `G0 = b_i`. The phase of a direction is the mean over its strings,
  each on the branch nearest to the first. Occupied bands: the valence electrons of `case.in2` (halved without
  spin polarization; for two spins the split with a gap) must lie below a gap at every k-point, else the crystal
  is a metal on this mesh and the program stops. Ions: `2π Σ_atoms (Z - core electrons of case.inc) x_i` with the
  positions in the primitive lattice vectors. `P = (e/Ω) Σ_i (f φ_i + φ_ion,i)/2π a_i`, `f` = 2 without spin
  polarization, with the sign convention of BerryPI (`arg det M` enters with a plus sign). `P` is defined up to
  `e a_i/Ω`.
- **Born effective charges** (`calculate.rs`, D-066). `Z*_ij = (Ω/e) ∂P_i/∂u_j`. Phonopy names, for the cell of
  the struct file as a supercell of one cell, the independent atoms and directions, each forth and back
  (`is_plusminus`). Every displaced cell is initialised and converged like those of the phonons (charge convergence
  0.0001 unless given, no forces), then `kgen -fbz`, `lapw1` and the phases. Between a cell forth and its cell back
  every string is compared with itself, `wrap(φ_s(+u) - φ_s(-u))`, and the mean taken afterwards: no branch of a
  mean enters, and a change above 1 rad of any string stops the calculation. `Z* (2u) = Σ_i Δφ_i/2π a_i` with the
  lattice vectors in the axes of Phonopy (the cell of the cycle must have the same products `a_i·a_j`, which is
  tested). With the rotations `R` of the site (from Phonopy's symmetry) `Z* (R u) = R Z* u`: the tensor is the
  least-squares solution over all measured displacements and their images; the tensors of the other atoms are
  `R Z* R^T` with the operation that takes the independent atom there. Reported with the mean of the tensors over
  the atoms (acoustic sum rule).
- **LO-TO splitting.** Only with the dielectric tensor of the electrons, given by the user or calculated on request
  (the static tensor of the section on optics, in one more cell: the unit cell as it is): Phonopy's non-analytical
  term correction with the Born charges (their mean taken off) and that tensor, factor e²/4πε0 = 14.39965 eV Å. It
  enters dispersion, density of states and thermal properties; at the zone centre the frequencies are also given
  for the limit along each reciprocal vector and each Cartesian axis.
- **Infrared intensities** (`phonons.py`, D-067). With Born charges: at the zone centre, from the eigenvectors
  `e_m` of the dynamical matrix without the dipole-dipole term (the transverse modes that light drives), the dipole
  of mode `m` per unit of its normal coordinate `Z_m,a = Σ_κb Z*_κ,ab e_m(κb)/√M_κ` (e/√amu; charges after their
  mean over the atoms was taken off, masses of Phonopy). Strength tensor `S_m = Z_m Z_m^T`, intensity its trace
  (e²/amu); modes within 1e-4 THz are one line and only the sum over a line is reported as a result, since it alone
  does not depend on the choice of degenerate eigenvectors. No widths: a list of lines. With the dielectric tensor
  of the electrons given: `ε0 = ε∞ + (4π/Ω) (e²/4πε0) Σ_m S_m/ω_m²` over the optical modes (not if one is unstable).
- **Raman activities** (`calculate.rs` `raman_derivatives`, `dielectric::derivative_by_position`, `phonons.py`
  `raman`; D-073). Not in the original. In every displaced unit cell (an independent atom κ moved by `±u`, the
  directions `u` chosen by Phonopy for the symmetry of its site) the dielectric tensor of the electrons `ε(±u)`
  is made as `wienx epsilon` makes it, in the Cartesian axes of the vectors given to Phonopy. With
  `D(u) = ε(+u) − ε(−u)` and the rotations `R` that leave the site in place, the equations
  `Σ_c T_abc (2Ru)_c = (R D Rᵀ)_ab` are solved for `T_abc = dε_ab/du_κc` by least squares (refused if the
  displacements and their images do not span the three directions). `dα_ab/du_κc = (Ω/4π) T_abc` with the volume
  `Ω` of that cell (Å²). An atom that the operation `{R|t}` makes from κ has `R_ia R_jb R_kc T_abc`. The mean over
  the atoms is taken off. For mode `m` at the zone centre (eigenvectors without the dipole-dipole term, the phase
  of the largest component taken off) `A_m,ab = Σ_κc dα_ab/du_κc e_m(κc)/√M_κ`, symmetrized in `ab`;
  `a = tr A/3`, `γ² = ½[(A_xx − A_yy)² + (A_yy − A_zz)² + (A_zz − A_xx)²] + 3[A_xy² + A_xz² + A_yz²]`, activity
  `45 a² + 7 γ²`, depolarization `3γ²/(45 a² + 4γ²)`. Lines as for the infrared intensities.
- **Not computed.** Line widths. Raman scattering at resonance, with local fields or excitons, and the
  electro-optic part of longitudinal modes. Anharmonic effects.
  Thermal expansion.

## Optics: momentum matrix elements, dielectric function (`optic`, `joint`, `kram`; D-068)

- **Matrix elements** (`momentum.rs`). `<n1| -i∇ |n2>` for `n1 <= n2` at every k-point, in bohr⁻¹, Cartesian in the
  axes of `BR1`. In the spheres the gradient joins `l` with `l ± 1`; with the large components `P = r u` only and the
  derivative from the small component, the radial parts are `2∫P_{l+1} Q_l dr − l ∫P_{l+1} P_l / r dr` and
  `2∫P_l Q_{l+1} dr + (l+2) ∫P_l P_{l+1} / r dr` for every pair of radial functions (u, u̇, local orbitals) of the two
  angular momenta, integrated with optic's Simpson rule on the logarithmic mesh (`RINT13`), `l` up to 8. The angular
  factors are those of the spherical components of the gradient; the vector is formed in the local frame of the
  atom and turned back. In the interstitial `Σ conj(c1(G1)) c2(G2) (k+G2) Θ(G1−G2)` with the step function of the
  spheres. All pairs of radial functions are taken; `-as-wien2k` drops what the original drops (defect D-40).
- **Symmetrized products** (`case.symmat`). For every pair the nine numbers Re xx, yy, zz, xy, xz, yz and Im xy, xz,
  yz of `p_a conj(p_b)`, averaged over the operations of the struct file in Cartesian form (`BR1 · R · BR1⁻¹`).
- **Imaginary part** (`dielectric.rs`, switch 4 of `joint`). `Im ε_ab(ω) = (64π²/(Ω ω²)) (Σw/2) Σ_tetra Σ_{v<c}
  ∫ M_ab δ(E_c − E_v − ω)` in Ry, with `Σw` the sum of the weights of the lowest band (2 without spin polarization, 1
  for a spin). Matrix elements times `f_v (f_v − f_c)` and transition energies are linear in a tetrahedron of
  `case.kgen`. Pairs full below and empty above at all four corners: the three analytic pieces of Lehmann and Taut
  with linear matrix elements (`NOCULC`). Tetrahedra that the Fermi energy cuts: Mazin's formulas (`OPT0`, `INTA`,
  `INTB`): the section of constant transition energy is a triangle, of which the part between the two Fermi
  surfaces counts. Mesh `EMIN + (j−1) DE`; the first point is not divided by `ω²`. Columns of imaginary parts of the
  products become real parts of off-diagonal elements with the sign turned.
- **Real part** (`kram`). Without broadening: `Re ε(ω_i) = δ − (1/π)(P∫ ε2(ω')/(ω_i − ω') dω' + ∫ ε2(ω')/(−ω_i − ω') dω')`
  by Simpson panels of two steps away from the pole and `−4h ε2'(ω_i)` from a five-point formula across it (`green`,
  `green_reg`). With broadening γ (raised to the step of the mesh if smaller): kernels
  `(ω'−ω)/((ω'−ω)²+γ²) ± (ω'+ω)/((ω'+ω)²+γ²)` and the Lorentzian `γ/π/((ω−ω')²+γ²)` for the imaginary part, Simpson over
  the whole mesh. Output on every second point. A shift moves the columns by whole steps (scissors operator).
  Conductivity, absorption, loss function, refraction, reflectivity and the three sum rules follow point by
  point with the constants of `kram.f`.
- **Static tensor** (`optics.rs`, `wienx epsilon`). `ε_ab(0) = δ_ab + (2/π) ∫ Im ε_ab(ω)/ω dω`, Simpson on the mesh of
  1 mRy from zero to the widest transition, six columns, summed over the spins; the electrons counted by
  `Ω/(8π²) ∫ ω Im ε dω` are reported beside the valence electrons. Only full lower bands (an insulator).
  Independent particles: no local fields.
- **Plasma frequency and Drude term** (`dielectric::intraband`, `kram`; D-070). `joint` with switch 6 or 7: for every
  tetrahedron and band the routine of the full pairs (`NOCULC`) with the band energies at the corners and the
  products of `case.mat_diag`, on a mesh of 21 points, ten steps to either side of the Fermi energy (counted with
  the original's truncation); the value at the Fermi energy times `2Σw · 16π/Ω · EC²` is `ω_p²` in the unit of the
  output. `Σw` is 2 without spin polarization and 1 for one spin, whose squares add up. With 7 the bands that
  reach the Fermi energy are listed. `drude.f`: `Im ε = γ ω_p² / (ω (ω² + γ²))`, `Re ε = 1 − ω_p² / (ω² + γ²)`,
  `σ = 134.59 γ ω_p² / (ω² + γ²)` 1/(Ω cm) with energies in eV. `kram` adds `Re ε − 1` and `Im ε` to its columns
  after the transform and the broadening, and the sum rules then count the term too. In `wienx optics` the diagonal
  products are the pairs of a band with itself among the matrix elements of the transitions.
- **Finer mesh of the plasma frequency** (`kdotp.rs`, `optics.rs`; D-071). Not in the original. For a metal
  `wienx optics` sums the plasma frequency on a mesh `M` times finer along each reciprocal vector. A point of it
  at `k + q`, `k` the nearest point of the mesh of the transitions (rounded along each reciprocal vector; with an
  even `M` the points half-way go to the upper one), has the bands of the matrix
  `H_nm = (ε_n + (1 − α_n) q²) δ_nm + 2 q·p_nm` in the states of `k` up to 1 Ry above the Fermi energy, and the
  momenta `p'_ij = Σ c*_ni p_nm c_mj + q (δ_ij − Σ_n α_n c*_ni c_nj)`, so that the momentum of a band stays half
  its slope. The point `k` is known at its irreducible point `k₀ = R k`: the bands are taken at `k₀ + R q`, with
  `q` turned into the Cartesian axes of the matrix elements (`BR1` times the coordinates of `case.klist`). The
  products `p'_a p'_b` are averaged over the operations as `optic` does; degenerate states (closer than 1e-6 Ry)
  share the trace over their set. `α_n`, zero at first, is fitted to the eigenvalues at `k ± b_i/n_i`: for each
  neighbour the matrix is diagonalised, `(E_band − ε_neighbour)/q²` of the lowest bands (those with electrons and
  four more) is added to every state with the weight `|c_n,band|²`, and `α_n` is raised by the weighted mean;
  four rounds. Then the Fermi energy of the finer mesh (`EFERMI` with the number of states that the weights of
  the mesh of the transitions add up to) and `ω_p²` as above with the tetrahedra of the finer mesh. Default `M`:
  the smallest odd number with the widest step of the mesh over `M` at most 0.015 bohr⁻¹, at most 15, lowered
  while the finer mesh has more than 2 million points.
- **Finer mesh of the transitions** (`kdotp.rs` `Bands::pairs`, `optics.rs`; D-072; `-finer M`). Not in the
  original. The same matrix in *all* states of `k` that `lapw1` found, which goes 1 Ry above the limit asked for
  (the highest bands of k·p are wrong by tenths of a Ry; they are dropped: only the bands up to the limit asked
  for above the Fermi energy of the k-points are kept). `α_n` is fitted to all bands up to that limit at the
  neighbours. At `k + q` the rows of `case.symmat` are `Re p'_a(n1,n2) p'_b(n1,n2)*` averaged over the operations,
  for `n1` among the bands with electrons and four more and every `n2 ≥ n1`, with `p'` as above (the term with
  `α` between different bands is `−q Σ_n α_n c*_n,n1 c_n,n2`). The Fermi energy of the finer mesh is `EFERMI` for the
  number of states of the k-points, the weights are those of `lapw2` (`weights` of the tetrahedron method, with
  the correction of Blöchl if `case.in2` asks for it) times the weight sum of the lowest band, so that they read as
  `case.weight`. Then `joint`, the plasma frequency and `kram` as on any mesh. A k-point of the finer mesh with
  fewer bands than another counts the missing ones as empty.
- **`joint`, the same sums in less time** (D-072). In `noculc` the factors of each column that do not depend on
  the energy are worked out before the loop over the energies instead of inside it; `opt0` hands back the range of
  energies of its tetrahedron and only that range is added to the curve. The operations on every number and their
  order are unchanged: the files are the same to the last bit.
- **Spectra for the plots** (`optics.rs`, `wienx optics`; D-069). The same dense mesh and matrix elements; the lower
  band of a pair is any band with electrons at some k-point (for a metal the cut tetrahedra of `joint`, with the
  occupations of `case.weight`). `joint` per spin on a mesh of 1 mRy in eV, the columns of the spins added
  (`addjoint-updn_lapw`), then `kram` once with the broadening and the shift asked for. The energies are not
  rounded in between (through `case.joint` they would be, to 1e-5 eV: 5e-5 of ε at a broadening of 0.1 eV). Shown
  up to the limit of the states; the transitions above it still enter the Kramers-Kronig relation. For a metal the
  plasma frequency is always made; the Drude term enters only with a damping that the user gives.

## Total energy

Assembled in `SRC_mixer/scfana.f` from labels in `case.scf`: the `:SUM` eigenvalue sum, the `:DEN` density integral, core eigenvalues times occupations, and optional orbital, van der Waals and dispersion terms. Hybrids and meta-GGAs add further terms.

## Conventions a port must reproduce

- `symmetry` (`latsym.f`, `rstruc.f`, `symmetry.f`) takes a lattice angle closer than 0.00001° to 90° as 90°, in its analysis and in the lattice line of `case.struct_st`. `sgroup` writes cubic cells with angles such as 90.000003 (single-precision π in its conversion), so the two programs in a row depend on it. The migrated `symmetry` lacked this until the chain `sgroup`, `setrmt`, `init` was compared (CoO); no struct file of the earlier comparisons had such an angle.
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
| `SRC_lapw1/horb.F:503-526` (and 459-478) | The term between two local orbitals of the second kind is added once with weight 1 and once more times their radial overlap: weight `1 + <u_lo\|u_lo'>`, 2 for the same orbital | LDA+U on a shell that has an LO (not APW+lo). WienX follows it |
| `SRC_lapw2/d5splt.f:383`, `f7splt.f:61`, `p3splt.f:72` | The LO-LO term of the density matrix has no radial overlap; right only for one LO per l | Density matrices with two LOs on the shell; `lapwdm` uses the overlaps. WienX follows `lapw2` |
| `SRC_orb/Vcalc.f` | For l = 1 the Slater integral F2 is never set and is read all the same | U on a p shell depends on what the memory holds. WienX refuses p shells |
| `SRC_lapw2/symmetrization.f:51` against 88, 125 | The density matrix of l = 1 is averaged only over operations without translation, those of l = 2, 3 over all | p shells in non-symmorphic site groups |
| `SRC_mixer/PackValues9.f` (`WtMult(jatom)`) | The weight of a density matrix in the multisecant vector is taken with the running number of the atom with U, not with its number in the struct file | Only the conditioning of MSR1 when the atoms with U are not the first ones. WienX follows it |
| `SRC_mixer/PackValues9.f:170` | With the option `DMSYMM` the matrix is symmetrized with 0.6 where `write_denmat.f:32` has 0.5 | Only with `DMSYMM` (not available in WienX) |
| `SRC_mixer`, record 3 of `case.broyd1` | Two averages (plane waves, density matrices) are read back in the other order than they are written | The trust radius of the density matrices after a restart. WienX follows it |
| `SRC/runsp_lapw`, first iteration with `-orb` | `orb` is left out while `case.dmatup` is missing, but a `case.vorbup` left by an earlier run is still used by `lapw1 -orb` | A calculation started again in a directory with old files. WienX removes the stale potential |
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
| D-17 `SRC_dstart/sumfac.f:36` | The third term of the cubic harmonics with `L` = 8 and 10 takes `yy(ind,i+1)` where `yy(ind,i+2)` is meant | Wrong `L` = 8, 10 projection of the starting density at cubic sites whose LM list goes that far (not the default lists, which end at 6). Copied as is |
| D-18 `SRC_dstart/init.F`, `tau_mode` | Set to true for `-tau` but never to false | Undefined behaviour. Its value is whatever the memory holds: in the comparison build it was true in every run when the defect was found, and on 2026-12-28 in one of six runs of `x dstart` on the same files (the other five normalised). Where it is true: `dstart` then takes the potential branch (`pot_start`) and skips the normalisation. Silicon: interstitial charge 4.019 instead of 3.986 and plane waves that differ by tens of percent, with no message. Builds where the stack happens to hold zero are not affected. The value is not even stable from run to run: repeated runs of the reference `dstart` on the same silicon input give one of two densities (plane wave 000: 0.03619 or 0.02161), so two initialisations with the original cannot be compared with each other. The Rust code has no such branch; the reference for validation is built with the variable set to false. **With the file `.lcore` the defect acts in every iteration:** `run_lapw` then calls `dstart -lcore` after `lcore`. Fe4N (example of WIEN2k, 200 k-points): of twelve calls of the unchanged `dstart -lcore` on the same files, seven took the potential branch (plane wave 000 of the superposed core density 7.965e-4 instead of 1.995e-3, no normalisation, `:NEC01` of the mixer 111.0019 instead of 110.9990), whatever the number of threads and the stack limit. A cycle of the unchanged `run_lapw` (`-ec 0.000001 -cc 0.00001`) needed 106 iterations and ended at −10291.76841081 Ry; with `tau_mode` defined, 19 iterations and −10291.76841437 Ry (the two also started from different densities, since the `dstart` of the initialisation is the same program) |
| D-19 `SRC_dstart/make_spheres.F:55` | `c_kub(7,6)=.5d0*SQRT(11.d0/16.d0)`; all 16 other programs have `11.d0/6.d0` | The `L` = 7 cubic harmonic of `dstart` is not normalised (norm² 0.714) and not invariant. Affects only LM lists of cubic sites that contain `-7 2 -7 6`. Copied as is |
| `SRC_dstart/old_dstart.F`, `rhoatthesame` | Atoms count as the same if their tabulated densities agree; the meshes are not compared | None found: equal tables on different meshes would need different radii with the same step. Copied as is |
| D-20 `SRC_lapw0/sphbes.f`, called from `lapw0.F` with `ib_max+1` | For order 1 and an argument above 0.1 the downward recurrence runs one step too far: it writes one element in front of the array and counts `-j₋₁²` in the normalisation | `lapw0` needs order `L_max+1`, so this happens for a sphere whose LM list holds only `0 0`. Measured: `j₀(1.3)` = 0.7574 instead of 0.7412, and the gfortran build aborts with `free(): invalid size`. The Rust code refuses such a list |
| `SRC_lapw0/ykav.f`, `cart_2_kugel` | The second scaling takes the maximum of `1/max(|x|,|y|)` and `|z|` | None: only the scaling against overflow is affected. Copied as is |
| D-21 `SRC_lapw1/hamilt.F:413`, `make_alblH.F` | Bessel functions are reused if the sphere radius differs from the previous atom's by less than 1e-10, but the radii are `R0 exp(DX (N-1))` and differ in the last digits for equal `RMT` with different `R0` | Matching coefficients of the later atom are evaluated at the earlier atom's radius: elements of H and S change by about 1e-15 (CsCl with `R0` 1e-5 and 1e-4). With several threads the state is per thread, so the last digits depend on the schedule. Copied as is |
| D-22 `SRC_lapw2/getfft.F:25-27` | When a member of a star lies outside the Fourier mesh the loop over its members is left (`GOTO 22`) without counting the members that remain, so the values of all later stars are stored at places that are too low by that number, while `fourir` reads them at their proper places | Coefficients of stars after the first one that leaves the mesh are built from values of other stars or from what the array held before. It happens only when `GMAX` reaches beyond twice the plane-wave range of the first k-point, where the density built from the bands is zero up to rounding; the size of the effect was not measured separately. Copied as is, so that the files agree |
| D-23 `SRC/x_lapw`, after `lapw2` (`if(! (-e $file.inm && ! -z $file.inm))`) | The share of the new Fermi energy in `case.in1` is meant to be 0.5 for the mixing schemes that move atoms (`MSR1a`, `MSECa`), but the test asks for `case.inm` to be missing, so it is never applied (and `head` would fail if it were) | The share is always 0.6666666666667. Copied as is |
| D-24 `SRC_mixer/qmix9.f`, record 3 of `case.broyd1` | Written as `Chg, CTO, PW, CTO_ave, PW_ave, DM_ave, Chg_ave, …` and read back as `Chg, CTO, PW, CTO_ave, DM_ave, PW_ave, Chg_ave, …`: the running mean of the plane-wave bound and that of the density-matrix bound change places at every call. Without density matrices the second one is set from the plane-wave prediction, so the mean of the plane-wave bound that call n uses is the one of call n − 2 (two interleaved sequences). | The bounds `PW` follow a mean that is one call older than meant; the effect on the step is small (the bound is rarely active in the standard mode). | Reproduced as it is, to keep the steps comparable. To be reported. |
| D-25 `SRC/instgen_lapw`, seaborgium | Three lines of the configuration are written with `Echo1`, a command that does not exist; the 6d lines are missing from `case.inst` and `lstart` cannot read the file | `wienx-init` holds the lines that were meant. To be reported |
| D-26 `SRC_symmetry/latsym.f`, lattice `CXZ` with γ ≠ 90° | The translations of the operations written to `case.struct_st` are Cartesian components divided by the lattice constants, not fractions of the lattice vectors (0.19725712 = 0.2 sin γ in a test case) | Copied as is, so that the struct files agree; to be reported. The programs that read the file treat the numbers as fractions |
| `SRC/init_lapw`, choice of RKmax | `printf "%.2f"` of coreutils converts through a long double; on x86-64 a tie such as 6.045 becomes 6.05 and 6.015 becomes 6.01, on other platforms possibly not | Emulated as on x86-64 (D-027) |
| `SRC/init_lapw`, after `nn` | If `nn` warns and leaves no `case.struct_nn`, the batch mode repeats `nn` for ever | `wienx init` stops with a message |
| `SRC/init_lapw` with `instgen_lapw`, atom names such as `O1` | `instgen_lapw` needs the element symbol alone in the first two columns; otherwise it writes warnings into `case.inst`, `lstart` stops, the script ends with "Subscript out of range", status 0, "init_lapw finished" in the day file and an empty `case.clmsum` | `wienx init` refuses such names with a message |
| `SRC/init_lapw -b`, after `sgroup` | `grep ERROR case.outputsgroup` is tested in a way that cannot match in batch mode; `sgroup` has no effect on the files | Not run (D-027) |
| D-27 `SRC_sgroup` (`sgroup.c:96`, `673`, `986`, `math_sg.c:225`) | Matrices `double[3][3]` are run through as `T[0][i]` with `i` up to 8 (and `[4][3]` arrays up to 11). That is undefined in C; gcc 13.3 with the default optimisation of the WIEN2k build produces a program that ends with `Error lat==CUBIC in det_pgrp()` for every cubic structure (silicon, GaAs), so `x sgroup` of such a build leaves an empty report and no `case.struct_sgroup` | The reference is built with `-O0` (`validation/build_sgroup_reference.sh`); WienX has no such access |
| D-28 `SRC_sgroup/pgrp.c`, `det_pgrp()`, and `sgroup.c`, `find_space_group()` | If the operations found fit none of the point groups (with a tolerance too large for the structure a rotation is accepted and its square is not), `det_pgrp` returns 0, which is the number of the group C1. `find_space_group` then runs over all operations found with the table of C1, which has one row, and compares their translations with the memory behind it | Mostly `Error in find_space_group(), space group not found.`; if the memory behind the table fits (zeros, in the build without optimisation), a struct file with space group P1 and several operations. WienX refuses such a set with the same message and the reason |
| D-29 `SRC_mixer` (`mixer.F`, the list `PW CHANGE` in `case.scfm`, lines `:PUPnnn`) | The loop that prints the largest plane-wave coefficients and their change runs to 120 whatever the number of plane-wave stars; with fewer stars it reads past the arrays. In a spin-polarized run the coefficients of the other spin, or whatever lies behind, are printed under indices that are no stars | Wrong lines in `case.scfm` of small cells only; the density is not touched. WienX prints the stars that exist; the comparison leaves the surplus lines of the original out |
| D-30 `SRC_tetra/tetra.f:245-259`, `parsetext.f:13` | The list of columns of every atom is read from `case.qtl` into `text(1..NAT)`; the entry of the interstitial part, `text(NAT+1)`, is never set. For a column of the interstitial `parsetext` is called with it, finds that it does not begin with `tot` and makes the heading from its first three characters | The heading of the interstitial column in `case.dos1` and `case.dos1ev` is the atom number, a colon and three bytes of memory that was not set: zero bytes in the gfortran build used here, which makes the files binary for `grep` and some plotting scripts. The numbers are right. WienX writes blanks; `compare_tetra.py` counts these files apart |
| D-31 `SRC_clmcopy/clmcopy.f:258` and `STERN`, lines 602 and 611 | The phases of the plane waves are formed with `CMPLX(cos, sin)` without a kind. In Fortran that is a single-precision complex number, whatever the kind of its arguments, so the phase of the translation between the spins and the phases of the star are rounded to about 7 digits before they multiply the Fourier coefficient | A phase that is 1, -1, i or -i keeps its large part exactly and only the part that should be zero (about 1e-16) is changed: on the test cases of `afminput` the Fourier coefficients of spin down differ by at most 2e-24. A translation with a phase such as exp(2πi/3) (hexagonal and rhombohedral cells with a translation of a third) gives coefficients right to about 6e-8 only. WienX keeps double precision (DECISIONS D-051) |
| D-32 `SRC_clmcopy/clmcopy.f:300-400`, the record `case.scf2dn` | (1) Lines are written for the atoms that a pair of `case.inclmcopy` names; an atom that no pair names gets no lines. (2) After the last atom the program reads on for the line `:CHA  :`, from where it stopped; if the last atom took the lines of the atom that stands last in the file, it has read that line already, and the sums of the cell (`:CHA  :`, `:SUM  :`) and the forces are missing in `case.scf2dn`. With the rules of `afminput` for NiO (the oxygen atom is named with itself, and stands last) this is the usual case. (3) The fields of the lines written anew are cut to 79, 78 or 92 columns | `case.scf` lacks these lines for spin down; the mixer takes the sum of eigenvalues of spin down from `case.scf2dn`. Not followed up how the original mixer treats the missing sum; WienX writes the same record (D-051), and both programs reach the same energies with it |
| D-33 `SRC_afminput/afminput.f:245-258` | The identity is moved to the front of the symmetry operations of the struct file "for simplicity": the rotations before it move one place back, their translations stay where they were. An operation between the old place of the identity and the front is then paired with the translation of its neighbour | With translations that are all zero, or an identity that stands first already, nothing. Otherwise the operation that carries the image of an atom back to its first position can be a wrong one, and with it the rules. CuO, the test case that comes with the program (4 operations, the identity last): the file `cuoaf.inclmcopy_st` that the program writes makes a density of spin down of the two Cu atoms that is off by 0.1 of 20 (0.5 %) from the density of the test case itself; with the translations moved along it is right to 1e-11. WienX moves both (`validation/compare_afminput.sh` builds the original with that change and compares with it) |
| D-34 `SRC_afminput/afminput.f:155-160` | The local rotation matrices of the struct file are read into a dummy and set to the unit matrix (the lines that read them are commented out). The signs of the lattice harmonics are then worked out as if those of every atom were defined in the axes of the crystal | Right where the local axes are those of the crystal, or turned about an axis that the operation between the spins keeps (the Fe atoms of rutile, turned by 45° about c). Wrong otherwise: for the F atoms of antiferromagnetic FeF2 in the primitive tetragonal cell (local z axis in the plane) the program names 8 harmonics that change sign, (1,0) (2,2) (3,0) (4,2) (5,0) (5,4) (6,2) (6,6), where 6 do, (1,0) (3,0) (3,2) (5,0) (5,2) (5,4). With the file of the original the density of spin down of the F atoms that `clmcopy` makes from the starting density of `dstart` is off by 3.6e-2 of 4.9 (0.7 %); with the rules of WienX it agrees to 1e-12. `runafm_lapw` of the original therefore cannot serve as the reference for such a structure. WienX expands every harmonic, turned by the operation, in the local axes of both atoms (`spin_rules.rs`) |
| D-35 `SRC_clmcopy/struct_afm_check.f:50-67` | The three rows of the operation between the spins are read into the columns of `msym` (`READ (mSYM(J1,J2),J1=1,3)`, as `clmcopy` needs them for the plane waves), and the positions are multiplied with `msym`: the transposed rotation. The program also knows no centring of the lattice | For a rotation with a symmetric matrix (identity, twofold axes, mirror planes, inversion: all cases compared before) nothing. For a threefold, fourfold or sixfold axis the image of an atom is a wrong one; the positions of the second atom of a pair that were right are reported as "not strictly AFM" and overwritten, and `runafm_lapw` copies the result over `case.struct`. FeF2 in the primitive tetragonal cell with the fourfold screw axis: the two positions of the second F atom change places, so that its first position no longer is the one its local rotation matrix and the rules belong to. A cycle of WienX that did the same converged to −5890.53582884 Ry where the plain spin-polarized cycle gives −5890.52809018 Ry (7.7 mRy). The chain of the original itself on this structure (`afminput`, with D-34, then `runafm_lapw`, after the same initialisation, `-ec 1e-6 -cc 1e-5`): the two F positions exchanged at the start, convergence reported after 25 iterations at −5889.34289874 Ry, 1.185 Ry above the energy of the plain spin-polarized cycle, with no message. In a centred lattice a position that is the image shifted by the centring is replaced by that copy. WienX turns positions with the rotation as `afminput` takes it and accepts the centred copy (`spin_copy::check_positions`); for symmetric matrices the report and the file are those of the original |
| D-36 `SRC_spaghetti/cartco.f:58-69` against `SRC_lapw1/latgen.f:221-237` and `coors.f:60-62` | For the lattice CXZ with an oblique angle `lapw1` takes the k-points of `case.klist` in the reciprocal vectors of the primitive cell (`BR2` there has the columns a\*−c\*, b\*, a\*+c\*; measured: a k-point moved by 1 0 0 has the same energies to 1e-13 Ry in two such crystals, which it could not have in conventional units, where 1 0 0 is no vector of the reciprocal lattice of a centred cell). `spaghetti` reads the same three numbers from `case.output1` and turns them into Cartesian vectors with the reciprocal vectors of the conventional cell (the terms that would mix the first and the third coordinate were set to zero, "fix by PB, 1.6.11; adopt so convention"). The lengths of the lines of a path, and so the places of the k-points and of the corners along the axis of the plot, are therefore not the lengths in reciprocal space for this lattice; the energies are not touched. WienX keeps it: `wienx spaghetti` writes the files of the original byte for byte, and `wienx kpath` shares the k-points among the lines by the same measure, so that the steps are even in the plot. |
| D-37 `SRC_irrep/kptin.f:70-95` | The three coordinates of a k-point are turned into integers over a common denominator by multiplying the three denominators, in default (32-bit) integers, before the common factor is taken out | For a k-point whose coordinates have large denominators without common factor the product overflows: (0.123, 0.457, 0.789) has the product 10^9 of its denominators inside the range, but the numerators times it are not; the group of the k-point and the phases are then wrong, and the states get no name or a wrong one (`??`, or names with wrong characters), without a message. On a path with many steps between corners with coordinates such as 1/3 and 3/8 this happens (67 k-points of the usual paths of the 24 crystals compared). WienX uses 64-bit integers in the same steps and names these states (at a k-point without symmetry: every state G1 of C1) |
| D-38 `SRC_irrep/dprodci.f:12-19` and `pntgrp.f:353, 373` | (1) The product of a table with the inversion copies two characters too few of every row of the single group; with twelve classes (C6h = C6 × Ci) the last character of the last class, the `*` of `e*`, is lost, so that two pairs of rows have the same characters in the table as it is used and are no longer orthogonal to the others. (2) In the tables of C6 and C3h the sixth row bears the name `G5` like the fifth | States at k-points with the groups C6h, C6 and C3h (crystals with a sixfold axis and no vertical mirror planes or twofold axes, such as P6/m) are left without a name or with the name of the wrong one of two conjugate representations; in Al in a cell of P6/m 150 levels on the usual path. WienX corrects both: all 32 tables then pass the test of orthogonality (`the_tables_are_character_tables`). Seen but not corrected, because they concern only the double groups, which WienX does not use: entries `ie` damaged in the product with the inversion, the sign lost for names with two digits, the dimension looked up by number. A flaw of `spaghetti` kept as it is: `seppt.f` expects the marks `+` and `-` on the classes of C3, `irrep` writes a blank and `-`; for some pairs of k-points the original stops with `cannot find com.rel`, and `wienx spaghetti` stops there too |
| D-39 `SRC_lapwso/lapwso.F` and `hmsec.F` | When the first line of `case.inso` is not `WFFIL` (eigenvalues only), the number of plane waves is set to zero before the matrix of the second variation is built, where it is still needed for the matching of the eigenstates to the spheres | The spin-orbit matrix is built from coefficients without the plane waves; the eigenvalues printed are not those of the run with `WFFIL` (differences of mRy and more in 12 to 16 of the 36 cases compared, depending on the windows), without a message. WienX builds the matrix as with `WFFIL` and only leaves the eigenvectors out of the files; its eigenvalues are those of the original's run with `WFFIL` |
| D-40 `SRC_optic/mmatrix.f:141-150` | The factors `HL5` to `HL8` of the terms between a local orbital at `l+1` and the functions `u`, `u̇` at `l` are set inside `IF (lloor(l,k))`, the test whether `l` itself has a local orbital, and used at lines 191-225 under `IF (lloor(l+1,k))` | For an atom with a local orbital at `l+1` and none at `l` (3p semicore without an s orbital, 3d without a p one) the terms are zero or keep the value of an earlier `l`. Matrix elements with semicore character are wrong by up to 0.38 bohr⁻¹ (Ni 3p to valence, GaAs), the momentum is not Hermitian (imaginary parts of diagonal elements 3e-3 on GaAs; 1e-5 where no such pair exists), the dielectric function below 13.6 eV changes by 3e-3 (GaAs) and 1e-4 (Ni) of its largest value. WienX computes the terms; `wienx optic -as-wien2k` leaves them out for comparisons (D-068) |
| D-41 `SRC_optic/planew.F:95-150` | The table `Ust` of the step function is allocated with a margin of two beyond the differences of plane waves of the first k-point, filled without the margin, kept (`save`) and reused while the differences of a later k-point stay inside the margin | The margin is uninitialised memory: at later k-points the interstitial part misses or mistakes the terms with the largest differences. Elements off by up to 1e-5 at all k-points but the first (GaAs, Si, ZnO), 2.5e-5 for Mg, 1e-4 for Al; the result depends on which k-point comes first. Not emulated |
| D-42 `SRC_joint/joint.f` (`sigfac = 134.59 * RYDeV`, `sigma(i)=sigfac*EC*sig1(...)`) | The conductivity of the Drude term in `case.sigma_intra`. With energies in eV `EC` is the Rydberg in eV, so the factor is 134.59 · 13.6057², where 134.59 per eV is right (ε0/ħ in 1/(Ω cm eV)); in Ry the factor is right. `kram.f` (`sigfac=efactor*sigf`, `efactor` 1 for eV) gives the same Drude term 185 times less | WienX writes 134.59 per eV; `wienx joint -as-wien2k` writes the original's number |
| D-43 `SRC_kram/kram.f`, branch with broadening | `absk(i,j)` is computed from `eps(i,j)` before the loop that adds the Drude term to `eps`, `sig`, `cn`, `ck`, `reflect`, `eloss`, and is not computed again: `case.absorp` has the conductivity with the Drude term beside an absorption coefficient without it. The branch without broadening adds the term first | WienX computes the absorption from the dielectric function of `case.epsilon`; `wienx kram -as-wien2k` writes the original's column |
| D-44 `SRC_dstart/init.F:22-25` | `fftstop`, `lcore` and `potential` are set to `.false.` before the def file is read; `tau_mode`, which is set to `.true.` only for a file with "tau" in its name on unit 51, is not. `make_inter.F:64,77` then decides by `potential .or. tau_mode` between `old_dstart` (densities) and `pot_start` (potentials, kinetic energy densities) and whether the plane waves are normalised | With the logical true by chance, `dstart` and `dstart -lcore` Fourier-transform the density with the routine for potentials and skip the normalisation: the superposed core density `case.clmsc` has other plane-wave coefficients (ZnO: by up to 3e-3, the charge of the cell off by 2e-4 to 4e-2 electrons in the mixer), `case.outputd` lacks the lines of the cap. Which calls are hit depends on what lies on the stack, that is on the environment of the process: on one machine the same input gave the right file with `OMP_NUM_THREADS=4` and the wrong one with 1 and 8, later the other way round, and within one `run_lapw` the first iteration was wrong and the second right. A cycle with `.lcore` (core charge leaking out of a sphere) then mixes two different densities: for a strained wurtzite ZnO it did not converge in 60 iterations and stayed 5e-5 Ry from the converged energy. WienX has no such switch by chance: `wienx dstart -lcore` agrees with the original to 1e-15 whenever the original takes `old_dstart`, and with the original rebuilt with `tau_mode=.false.` in every environment (`compare_relax.py defect`) |
| `SRC_templates/case.inkram` | One plasma frequency and one damping, while the template of `case.injoint` has two columns: with the third line set to 1 the list-directed reads take the damping as the second plasma frequency and end at the end of the file | WienX asks for one number per column and says so |
| `SRC_joint/joint.f:29, 81` | `PARAMETER (RYDeV=13.605698)` and `DATA PI /3.141592654/` under `IMPLICIT REAL*8`: both are single precision numbers | π costs 5.6e-8 in the values of `case.joint`; the Rydberg is 13.6056976. WienX uses π and keeps this Rydberg (the energies of the file depend on it in the fifth decimal, D-068) |
| `SRC_kram/green.f` | For the second point of the mesh the five-point formula across the pole reads `de(0)`, the element before the array | Whatever precedes the column (the last value of the column before, or other memory). WienX takes zero there; no difference seen, the columns start with zeros |
| `SRC_optic`, first k-point of `case.inop` | With a first k-point other than 1 `opticc` of the gfortran build ends with an error in `mom_mat` | Not followed up |
| `SRC_optic/radint.f`, `mmatrix.f:234-`, terms between two local orbitals at `l` and `l+1` | Read, not tested: coefficients of the second orbital are taken with the index of the first, and the two tests on `lloor` look exchanged | Would matter only with local orbitals of different kinds at neighbouring `l` on one atom. WienX takes each orbital with its own index |
| `SRC_afminput/afminput.f:1053` (`shiftpos`) and lines 332-371, limits rather than defects | (1) The image of an atom is looked for through the centring translations of the lattices F and B only; for a base-centred lattice (CXY, CXZ, CYZ) whose operation puts an atom on the centred copy of a position the program stops with "atom not found" (antiferromagnetic FeF2 in the cell of the WIEN2k example). (2) The matrix of the operation in Cartesian coordinates, which `clmcopy` uses for density matrices, is formed with the reciprocal lattice vectors on both sides; for a hexagonal lattice the result is not a rotation (MnTe: rows `1.5 -1.443 0`, `0.866 -1.5 0`). (3) Harmonics with L above 8 are not examined | (1) WienX looks through the centring of the C lattices as well. (2) The matrix is written as the original writes it, so that the files agree; WienX `clmcopy` does not copy density matrices yet and must not take this matrix when it does. (3) WienX examines every harmonic of the list for atoms that are not cubic |
| `SRC_clmcopy/clmcopy.f`, use of a rule in both directions | One set of rules serves for both atoms of a pair. A rule that exchanges a cosine and a sine harmonic with opposite factors for the two (an operation that turns the local axes by a quarter of the period of the harmonic) holds in one direction only, and of the two lines that `afminput` writes for it `clmcopy` takes the first for both harmonics | Not met in any case tried. WienX `afminput` stops with a message when the rules it finds are of this kind, instead of writing a file that `clmcopy` would use wrongly |
| `SRC_sgroup` (`reduce()` in the output of positions) | A coordinate closer than the tolerance to a whole number is written as 0, also when it is the image of a coordinate that is written as it is: an atom at x = 0.5000007 gets an image at 0.0000000 under x + 1/2 | The two atoms of the set differ by up to the tolerance from an exact pair; `dstart` of WienX then finds no operation between them. Only for coordinates within 0.00001 of such a value, which exact input rarely has; the exact-position step of WienX removes it (D-034) |
| `SRC_sgroup`, applied to its own struct file | The file is not always written again as it is: another of the equivalent origins may be chosen (R-3m: shifted by 1/2 1/2 1/2) and the atoms of a set come in another order (rhombohedral lattices) | None for the calculation; a comparison of struct files must allow for it |
| `SRC_sgroup/sgroup.c`, `asgn_cell()` | The number of atoms per sort is assigned to itself instead of copied | None: the numbers are counted again before they are used |
| `SRC_sgroup/sgroup.c`, `find_space_group()` | The branch for the point group C3i is not chained with `else` to the next one | None |
| `SRC_sgroup/io.c`, `read_WIEN_data()` | Atoms whose names differ after the element symbol (`Si1`, `Si2`) are different sorts and are never found equivalent; a struct file written atom by atom with numbered names therefore keeps all its atoms, whatever its symmetry | Same rule; a structure whose symmetry is to be found is written with the element symbol alone |
| `SRC_sgroup/io.c`, `write_WIEN_struct()` | Of the nuclear charge only five characters are copied (`Z: 31.0`), so a file with `Z:  31.00000` comes back as `Z:  31.` ; the sphere radius and mesh of the first atom of a sort go to all sets it is divided into | Same output |
| `SRC_sgroup/io.c`, fixed columns | Lines shorter than the columns read are read past their end (contents of the line before) | WienX reads nothing there |
| `SRC/setrmt_lapw`, reading `case.outputnn` | The list of neighbours of an atom is read until a distance exceeds 3.3 radii; the line that ends it is consumed, and if that line is the header of the next atom (an atom with fewer near neighbours than the list holds) that atom is skipped and keeps its starting radius | Copied as is (the output of nn is read by the same columns). Not met in 647 calls |
| `SRC/setrmt_lapw`, writing `case.struct_setrmt` | The first four lines and all other lines are written with `printf` and the line as format, so a per cent sign in the title is taken as a conversion; the old radius is used as a regular expression | The lines are copied literally; a title with a per cent sign therefore differs from the original |
| `SRC_lapw1/inilpw.f:563,576` | 200 Ry is added to the energies of APW+lo for the file headers and subtracted again in place | The energies used afterwards differ from those of `ATPAR` by about 1e-14 Ry. Copied as is |
| `SRC_lapw1/hamilt.F:811,1166` | The factor `i^l` of the local-orbital part is reset for every atom and turned once after all `l` instead of per `l` | None: it cancels in every product. Copied as is |
| `SRC_lapw1/hns.F` | Arrays of the local-orbital part keep the values of the atom before | None found. Copied as is |
| `SRC_lapw1/modules.F`, `BL 999` | The search for the block width can end without a result for small matrices and leaves the width undefined | Not followed up; WienX uses the default width there |
| `SRC_dstart/recpr.f`, second sort | The last vector of the last shell is left out of the ordering by index | Order of two stars of the same length may differ from the intended one. Copied as is |

Limits measured while testing:

- gfortran at `-O2` vectorises loops that call `exp` and `sin` and then uses the vector versions of glibc (`_ZGVbN2v_exp`, `_ZGVbN2v_sin`), which round differently from the scalar functions. In `dstart` this changes the plane-wave coefficients in the 13th digit; `lapw1` is affected in the same way. Bit-for-bit references are therefore built with `-fno-tree-vectorize`.
- `lapw0` sums over plane waves in OpenMP reductions with a guided schedule (`lapw0.F:1361`, `1649`). With more than one thread the last digits depend on the number of threads and on scheduling: for silicon the Coulomb potential changes by 1e-12 relative between one and two threads. On one thread it is reproducible.
- `charge.f` marks its compensated sum with `!$omp simd reduction`. In programs built with OpenMP (`lapw0`, `lapw1`, `lapw2`, `mixer`) gfortran then adds in two interleaved lanes (a compiler with wider vectors in four or eight), in programs built without (`lstart`, `lcore`, `dstart`) one after the other. Integrals differ by one unit in the last place, which the pseudo-charge amplifies to 1e-11 in the potential. The reference for `lapw0` therefore has `charge.f` compiled without OpenMP (DECISIONS D-017).
- `hamilt.F` of `lapw1` marks the loops for its phase factors with `!$omp simd`; gfortran then calls the vector sine and cosine of glibc, which differ from the scalar functions in the last digits. The reference for the matrix comparison is built without these directives (decision D-021). Where a second-derivative local orbital makes the overlap nearly singular, the two builds of the original differ from each other by up to 6e-10 of the largest matrix element.
- `sphbes.f` stops the whole program for arguments near 20 (l = 12), because its recurrence is capped at 100 terms.
- For arguments up to 0.1 it is accurate to about 2e-10, not to rounding.

## Not yet studied

Individual functional files, stress terms, `lapwdm`, `orb` with `nmod` 2 and 3, `hf`, `nlvdw`, `nmr`, and all property programs.
