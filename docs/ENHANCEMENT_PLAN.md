# Plan: structure tools, optimizations, k-mesh, Hubbard U, phonons

Written on 2026-12-28 for the task "Enhance WIENX Studio with Advanced Structural Optimization, Hubbard U, and
Phonon Calculations". It states what each requested feature needs, what exists, the order of work and how each
part is validated. Statuses of features are kept in `crates/interfaces/wienx-api/src/features.rs`; this file is
the plan, not the record of what is done (that is STATUS.md).

## Rules that shape the plan

- The interface computes nothing scientific (ARCHITECTURE.md): every structure operation, fit and optimizer is
  Rust, reached through the API.
- No simulated results and no controls without a working backend (MASTER_PROMPT.md, and part 10 of the task).
  A feature whose engine part is missing is therefore not shown as a working control; it appears in the
  feature table with its true status until it works end to end.
- Every engine part is compared with WIEN2k 24.1 on the same inputs before it is called done.

## What exists (survey of 2026-12-28)

| Area | State |
|---|---|
| Structure editor | One Rust operation per edit (`wienx-structure::edit::Operation`: cell, add, remove, move, element, label, supercell, wrap), undo/redo of 100 steps, selection kept as a list but filled by single clicks only; no vacuum, no layers, no operation on several sites |
| New calculation | One kind of calculation with switches (bands, densities of states); k-mesh given as a total number only, although `wienx init -numk 0 N1 N2 N3` and `wienx kgen -div` exist |
| Jobs | One job = one directory = one process = one cycle; events `stage`, `cycle`, `program`, `iteration`, `end` |
| Forces | At the time of the plan: Hellmann-Feynman part (`lapw0`) and core part (`lcore`) existed; the valence part (`lapw2`, mode `FOR`) and the total force in the mixer did not. Done with stage D (2026-12-28) |
| Position minimisation, orbital potentials (`orb`, `lapwdm`, `lapw1 -orb`), equation of state, phonons, optics | Nothing |
| Phonopy, NumPy, pip | Not installed on the development machine |

## Dependencies between the requested features

```
structure tools ─┐
k-mesh Kx Ky Kz ─┼─ need nothing new in the engine
volume + EOS    ─┘  (total energies only)

valence forces (lapw2 FOR, mixer) ──► position optimization ──► combined optimization
                                  └─► phonons (displacements, force constants) ──► thermal properties
orbital potentials (orb, lapwdm, lapw1 -orb, mixer) ──► Hubbard U in a calculation
Born effective charges, dielectric tensor, Raman tensors ──► infrared and Raman intensities
```

## Stages

### Stage A — Structure Studio (no engine work)

- Rust, `wienx-structure::edit`: new operations `AddVacuum { x, y, z, centre }` (Å along the three lattice
  vectors: the vector is lengthened in its own direction by the thickness measured along the normal of the
  other two, Cartesian positions kept, fractional coordinates recomputed), `RemoveSites { indices }`,
  `DuplicateSites { indices, shift }`, `TranslateSites { indices, shift, cartesian }`, `SetElements { indices,
  element }`; new query `layers { axis, tolerance }` returning the groups of sites with the same height along
  a lattice direction. Each bulk edit is one operation and so one undo step.
- API: the operations through `POST /structures/edit`; `POST /structures/layers`.
- Frontend: Ctrl+click, Shift+click (range in the order of the tree), box selection in the viewport, select
  all, invert, clear; a layer list with multi-selection; a selection toolbar with counts; delete with a
  confirmation that names atoms and layers; hide/show (display only); vacuum panel with presets (slab along c,
  wire, molecule) and free values.
- "Group" is a named selection kept with the editing session.
- Tests: unit tests of each operation (cell lengths and angles, Cartesian positions unchanged to 1e-12 Å,
  indices after deletion), frontend tests of selection logic, end-to-end steps.

### Stage B — k-mesh by divisions

- Settings `kmesh: [n1, n2, n3]` and `kmesh_shift` beside `kpoints`; mapped to `-numk 0 N1 N2 N3` and
  `-nokshift`. `wienx dos` gets `-div`.
  (Done 2026-12-28, D-059, as `POST /jobs/kmesh` and `wienx kmesh`. Not done: `-div` for the mesh of the
  densities of states.)
- New query (`POST /structures/kmesh`): points in the whole zone and in the irreducible wedge for a structure
  and divisions, from `kmesh::generate` after the symmetry search, so the dialog shows both numbers.
- WIEN2k meshes contain Γ unless shifted; the dialog names the two choices as they are ("contains Γ" and
  "shifted, as WIEN2k"), which are the Γ-centred and the Monkhorst-Pack-like mesh. Presets by dimensionality
  set the division along a vacuum direction to 1.
- Validation: `case.klist` against `x kgen` with the same divisions (the existing comparison, extended to
  unequal divisions).

### Stage C — volume optimization

Done 2026-12-28 (DECISIONS D-060), with these changes to the plan below: the series is `wienx calculate
-volumes` in one directory, as `optimize.job` of WIEN2k runs it (one initialisation, then a starting density
and a cycle per volume), not a directory and an initialisation per volume; `wienx optimize` only writes the
struct files, as `x optimize`; the fit is linear least squares alone (the form is linear in its coefficients,
no refinement is needed); Murnaghan is not offered; refinement means the calculation at the fitted minimum;
the whole series was compared with the original for silicon only.

- Engine command `wienx optimize CASE -volume ...`: structures at scaled volumes (all lattice lengths scaled
  by the cube root, positions kept), each in its own subdirectory, a full initialisation and cycle each with
  the same sphere radii (chosen so that the smallest volume has no overlap), collection of the total energies.
- Crate part `eos`: Birch-Murnaghan fit of second and third order (and Murnaghan for comparison), by linear
  least squares in (V^-2/3) followed by the non-linear refinement; V0, E0, B0 (GPa), B0', the residual.
  Validated against `eosfit` of WIEN2k on the same energies and against analytic data.
- Refinement runs: after a fit, new volumes are placed around the estimated minimum when it lies outside or at
  the edge of the sampled range, or when the fit quality asks for it; volumes already computed are reused.
- Jobs: a job gets steps (one per volume); events `volume` (index, volume, energy) and `eos`; the job page
  shows energy against volume with the fitted curve and the table of results, with export of the data.
- Validation: a known material (Si, bcc Fe) against `x optimize` + `run_lapw` + `eosfit` of WIEN2k on the
  same volumes.

### Stage D — forces and position optimization (engine migration first)

1. `lapw2` mode `FOR` (the valence force: `fomai` and its helpers), `:FVA`; the mixer's total force `:FOR`,
   `:FGL`; `lapw0` and `lcore` parts checked against the original in the same run. Comparison with
   `run_lapw -fc` on cases with free coordinates.
2. Force convergence of the cycle (`-fc`).
3. Optimizer in Rust on the symmetry-allowed coordinates: BFGS, L-BFGS, conjugate gradient, with a largest
   step and fixed atoms or layers. (WIEN2k minimises positions inside the mixer with MSR1a; that is a
   different method. Both are legitimate; the task asks for the named methods.)
4. Calculation kind "Atomic position optimization": events `relaxation` with the largest force; plot of the
   largest force against the step; force limit in eV/Å in the dialog, mRy/bohr in the engine.
5. Combined workflow: volume, then positions, then a final cycle.

Done on 2026-12-28 (DECISIONS D-061, STATUS "Forces and optimization of atomic positions"). Differences from
the plan: the events are `geometry` (begin and end of every geometry) and `relaxation` (the summary); the
combined workflow optimizes the positions at every volume of the series, which is what the energy of a
volume means for a crystal with free coordinates, instead of one optimization after the series; a layer
is held by its range of z (`-fixz`), because the numbers of the atoms change with the symmetry search.

### Stage E — Hubbard U

1. `orb` (orbital potential from the density matrix; double-counting schemes SIC/FLL, AMF, HMF), `lapwdm`
   (density matrix), `lapw1 -orb`, `lapw2` with `case.indm`, the mixer with the density matrix and `:EORB`.
   Each compared with the original.
2. `case.inorb` and `case.indm` written from the settings (what `init_orb_lapw` asks for): atom, l, U, J,
   scheme. U and J are given in eV in the dialog and written in Ry.
3. The cycle `runsp_lapw -orb`. WIEN2k applies orbital potentials in spin-polarized calculations; the dialog
   says so and the engine refuses otherwise.
4. Dialog section "Hubbard U" inside the calculation settings, per inequivalent atom; no default values of U.

Done on 2026-12-28 (DECISIONS D-062, STATUS "Hubbard U (LDA+U)"). Differences from the plan: the density
matrices come from `lapw2 -orb`, as in `runsp_lapw -orb` without spin-orbit coupling, so `lapwdm` was not
needed and is not migrated (it is for U with spin-orbit coupling); a shell is named by an element or by an
inequivalent atom; d and f shells only. Forces and position optimization with U followed (D-064). Phonons with U (shells by
element) too (D-065). Open: U with spin-orbit coupling, a fixed spin moment, an
operation between the spins.

### Stage F — phonons

1. Needs stage D. Supercell and displacements: generated by Phonopy (finite displacements with the symmetry
   of the crystal), each displaced cell a force calculation of the engine, forces collected into
   `FORCE_SETS`.
2. Phonopy is an external Python package under its own licence; it is not part of the default installation
   (MASTER_PROMPT: the default installation is self-contained). The application detects it, shows its version
   or how to install it, and offers phonon calculations only when it is found. Recorded as a decision when
   the stage starts.
3. Dispersion on the usual path (the paths WienX already has), density of states, eigenvectors, thermal
   properties (free energy, entropy, heat capacity), imaginary frequencies marked as instabilities;
   frequencies in THz and cm^-1.
4. Infrared and Raman intensities need Born effective charges and the dielectric tensor (in WIEN2k: BerryPI,
   electric polarisation by the Berry phase) and Raman tensors (derivatives of the dielectric tensor: optics
   on displaced structures). None of this exists in WienX. Until it does, the application offers frequencies
   and the symmetry classification of the modes at Γ (which modes may be infrared or Raman active), and says
   that intensities are not available; it does not draw spectra.

Done on 2026-12-28 (DECISIONS D-063, STATUS "Phonons"). As planned, with these particulars: Phonopy is used
through its Python API by one helper script, not through its command line (version 4 moved the set-up to
`phonopy-init`, and the API gives the representations at the zone centre directly); the unit cell is the cell of
the struct file with its primitive cell named to Phonopy; a job that is continued keeps the finished displaced
cells. Born effective charges were added afterwards (D-066): Berry phases of WienX's own, in displaced unit cells
that Phonopy names; the LO-TO splitting only with a dielectric constant that the user gives. Infrared
intensities at the zone centre followed from charges and eigenvectors (D-067), and the dielectric tensor of
the electrons from the optics chain, as independent particles (D-068). Raman activities at the zone centre
followed from the derivative of that tensor by the positions of the atoms (D-073). Open: line widths and drawn
spectra, phonons with Hubbard U or magnetic order
between the spins, non-diagonal supercells, displaced cells in parallel, the quasi-harmonic approximation
(phonons at the volumes of stage C), Grüneisen parameters.

## Order and why

A, B, C first: they are complete features without new physics in the engine. D next, because position
optimization and phonons both rest on forces. E is independent of D and follows it. F last. The cycle with
spin-orbit coupling (`wienx scf -so`, DEVELOPMENT_TASKS.md) stays open beside these and is taken up between
stages when it does not delay them.

## Per-stage completion

A stage is closed when: the Rust tests and the comparison with the reference pass, the interface reaches the
backend end to end (an end-to-end step exists), existing gates pass, and STATUS.md, API_CONTRACTS.md,
DECISIONS.md and the feature table are updated. The navigation of "New calculation" lists a kind of
calculation only once its stage is closed.
