# Status

Last update: 2026-12-24. Milestone: **WienX v0.1 — Foundation and Structure Studio**.

WienX cannot run a DFT calculation. The interface says so wherever a calculation would appear.

## What works, and the evidence

| Deliverable (MASTER_PROMPT.md, part 19) | State | Evidence |
|---|---|---|
| Builds on Linux | yes, Ubuntu 24.04 | `tools/check.sh`: fmt, check, clippy with warnings as errors, all clean |
| Installs and launches | package built; launch tested; **installation not performed** | `tools/package.sh` gives `WienX Studio_0.1.0_amd64.deb` (5.4 MiB, depends on `libwebkit2gtk-4.1-0`, `libgtk-3-0`). The binary unpacked from the package was started on a virtual screen (Xvfb): the interface loaded and made 9 successful requests through the Tauri command. `dpkg -i` needs administrator rights and was not run. |
| Create, save, reopen projects | yes | store tests (reopen, update, duplicate, trash, checksum, newer schema refused); end-to-end step 2, 5, 7 |
| Import CIF files | yes, when the file lists its symmetry operations | quartz test (9 atoms, Si–O 1.61 Å, 2.65 g/cm³); end-to-end step 3 |
| Display actual atomic structures | yes | end-to-end step 3 checks that the 3D view is drawn; screenshots were inspected |
| Edit atomic positions and lattice parameters | yes | edit tests; contract tests; end-to-end step 6 (add, undo, redo) |
| Validate structures | yes | validation tests: 12 kinds of finding, each with an explanation |
| Detect system resources | yes | resource tests; end-to-end step 10 |
| Display diagnostics | yes | Validation and System Monitor pages; JSON-lines log in `$WIENX_HOME/logs` |
| Run numerical verification tests | yes | 12 tests, all pass; a deliberately wrong backend fails 5 (SCIENTIFIC_VALIDATION.md) |
| No fake results | yes | Calculation Studio, Job Manager, Visualization and Results show the feature list and no numbers; end-to-end step 9 |

## Test counts (run on 2026-12-24)

| Suite | Result |
|---|---|
| `cargo test --workspace` | 153 passed, 0 failed |
| `npm test` (frontend unit tests) | 54 passed, 0 failed |
| `tools/e2e/run.mjs` (headless Chromium against a real `wienx-server`) | 10 steps passed |
| `validation/compare_atoms.py` (after the reorganisation) | `lstart` 519 of 519 identical, `lcore` 517 of 517 identical |
| `validation/compare_dstart.py` | 110 of 110 cases identical (312 runs) |
| `validation/compare_coulomb.py` | 114 of 114 cases identical (28.3 million numbers, and the `vcoul` files) |
| `validation/compare_xc.py` | 90 of 90 cases identical (8.6 million numbers) |
| `validation/compare_mesh.py` | 62 of 62 dense cases within 1e-11 (largest relative difference 8.4e-13); 4 vacuum cases within 4e-13 |
| `validation/compare_potential.py` | 72 of 72 dense cases (4 of them on self-consistent densities) and 4 vacuum cases: `vcoul`, `vsp` byte-identical; spheres of `r2v`, `vtotal`, `vns` identical as printed, plane waves within 1e-11 (largest 9.7e-13); `scf0` identical up to a unit of the last digit in plane-wave sums, including 107 field gradients and 104 force lines |
| `validation/compare_energy.py` | 89 of 89 dense cases within 1e-11 (largest relative difference 8.7e-14); 4 vacuum cases within 3e-14 |

`nn`, `symmetry` and `kgen` were last compared with the originals before the folders were renamed; their unit
tests pass, their full comparisons were not rerun since.

## Not done in v0.1

- **HDF5 abstraction** (sprint task 10): postponed, DECISIONS D-008.
- **CI service** (task 23): the repository is local and private; `tools/check.sh` is the gate.
- **Debian and Rocky Linux**: nothing was built or tried there.
- **Physical display**: the window was only run under Xvfb, where it needs about 30 s to appear (software
  rendering). Behaviour and start-up time on a real screen are unknown.
- **AppImage / RPM, signing, updates**: not built; distribution terms are open (D-002).

## Known problems and limits

- CIFs that give only a space-group name are refused (no space-group tables yet).
- The symmetry search reports operations, not a space-group name; it is limited to 600 sites and can miss
  symmetries of strongly skewed cells (it says so in its notes).
- The 3D view rebuilds the scene on every selection and draws one mesh per atom; nothing larger than a few
  hundred atoms was tried. It has no keyboard rotation.
- Accessibility: labels, focus handling and non-colour status are implemented; no screen-reader or contrast
  audit was done.
- The desktop entry of the package has no menu category.
- Element masses and covalent radii are from memory (D-010).
- No structure export to WIEN2k struct yet, so a structure made in the Studio cannot be handed to the engine
  programs.
- The engine programs are command-line only and are not connected to the Studio.

## Since v0.1

- `dstart` migrated and validated: 110 cases (312 runs) give the same density files as the original
  (`validation/compare_dstart.py`). Three defects of the original were found on the way
  (docs/NUMERICAL_ALGORITHMS.md, D-17 to D-19).
- First stage of `lapw0`, the Coulomb potential, migrated and validated (`wienx-potential`, `wienx coulomb`):
  on 114 cases every multipole moment, plane-wave coefficient and radial value equals that of the original to
  the last bit, and `case.vcoul` is byte-identical (`validation/compare_coulomb.py`). Independently of the
  original, the solver reproduces the Madelung constant of CsCl to 1e-8 (`tests/madelung.rs`). The reference
  runs on one thread with sequential radial sums, because the original's last digits otherwise depend on the
  thread count and the compiler's vector width (DECISIONS D-017). One more defect of the original was found
  (D-20: spheres with only the `L = 0` harmonic). Exchange-correlation and the potential files are not done:
  `lapw0` as a whole is not migrated.
- Second stage of `lapw0`, first half: exchange and correlation inside the atomic spheres (`wienx-potential::xc`,
  functional code in `wienx-density-functional::crystal`), for LDA, PBE and PBEsol without spin polarization.
  On 90 cases (all lattice types, long LM lists, angular rules of order 7 to 30) the potential and the energy
  density of every harmonic at every radial point and the fit deviation equal those of the original to the last
  bit (`validation/compare_xc.py`).
- The rest of `lapw0` for calculations without spin polarization: exchange and correlation between the spheres
  on the FFT mesh (`wienx-potential::mesh`), the step function and the product with it (`step`), the density
  integral of the total energy with the `KXC` components and the background correction (`energy`), electric
  field gradients with the original's own eigenvalue routine (`efg`), the Hellmann-Feynman force term and the
  `:VZERO` lines (`scf`), and the files `case.vsp`, `case.vns`, `case.scf0`, `case.vcoul`, `case.r2v`,
  `case.vtotal`. New command `wienx lapw0 CASE`.
  Whatever passes through a Fourier transform agrees with the original to rounding, not bit for bit (DECISIONS
  D-019): the original uses FFTW and LAPACK there. Measured (table above): plane-wave coefficients within 1e-12
  of the largest one, energies within 1e-13 relative, everything in the spheres identical as printed, `vcoul`
  and `vsp` byte-identical, `scf0` identical except for a unit in the last digit of numbers summed from plane
  waves. The cases include the self-consistent densities of the silicon and GaAs reference runs.
  Two more probable defects of the original were found (docs/NUMERICAL_ALGORITHMS.md: the `M = 4` harmonics of
  `L = 9` on cubic sites in the energy, and the background energy of sets of equivalent atoms).
  **Not migrated:** spin polarization, functionals other than LDA, PBE and PBEsol, `EECE`/`HYBR`, electric
  fields, stress, the test switches of `LDMTest`, `case.output0`, MPI. `wienx lapw0` refuses these inputs.
  **Inside a complete SCF cycle** of the original programs, with `wienx lapw0` in place of the original `lapw0`
  (`validation/scf_with_lapw0.sh`, one thread): silicon reproduces every printed total energy, Fermi energy and
  density integral of all 11 iterations; GaAs (12 iterations) agrees within 2e-8 Ry in the total energy and
  1e-10 Ry in the Fermi energy.
- `lapw1`, first stage of four: the atomic part (`ATPAR` of the original) in `wienx-electronic-structure::lapw`.
  It reads `case.in1`, `case.vsp` and `case.vns` and gives the linearization energies (with the energy search and
  the rules for energies relative to the Fermi energy), the radial functions and their energy derivatives at the
  sphere boundary, the local orbitals (LAPW+LO, APW+lo, second-derivative `HDLO`) with their coefficients, the
  Gaunt coefficients and the radial integrals of the non-spherical potential. `validation/compare_atpar.py`:
  149 cases with 5.0 million numbers identical to the instrumented original, and identical lines of
  `case.output1` and `case.scf1`; 3 more cases are refused by both with the same energy-search error; in 11
  synthetic structures the original stops earlier because spheres overlap (that check is part of the next
  stage). **Not migrated in this part:** meta-GGA potentials (`case.vtau`), orbital potentials (`case.vorb`),
  the force file `case.nsh`. There is no `wienx lapw1` command yet and nothing a user can run.
- Numerical backends chosen and tested: `wienx-faer`, `wienx-fft`, and `wienx-lapack` for cross-checks
  (DECISIONS D-014). New dependencies: faer, rustfft; `wienx-lapack` links the system's OpenBLAS.

## Dependencies introduced in v0.1

Rust: serde, serde_json, toml, thiserror, tracing, tracing-subscriber, rusqlite (bundled SQLite), sha2, time,
uuid, rustix, axum, tokio, tower-http, tauri, tauri-build. Frontend: react, react-dom, three, lucide-react;
development tools vite, typescript, vitest, eslint. Test only: playwright-core.

## Next milestone

`lapw1`, second stage: lattice and rotations, the sphere-overlap check, the plane-wave list of each k-point and
the plane waves of the local orbitals (`latgen`, `rotdef`, `nn`, `coors`, `lopw`); then the matrices. Spin
polarization in `lapw0` can follow when `lapw1`/`lapw2` exist to use it.
