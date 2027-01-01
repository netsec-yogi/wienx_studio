# Status

Last update: 2026-12-29. Milestone: **WienX v0.1 — Foundation and Structure Studio**.

WienX runs a self-consistent calculation on its own from a struct file alone (`wienx init`, then `wienx scf`), without spin polarization and with it (`wienx init -sp`; collinear with a ferromagnetic start, as `init_lapw -sp` and `runsp_lapw`), with straight mixing or with the default multisecant mixer MSR1 of WIEN2k, in the same number of iterations as WIEN2k. The initialisation covers the batch mode of `init_lapw` at all four precisions. The application starts such calculations as jobs (Job Manager): from a WIEN2k struct file and a few settings, followed iteration by iteration. It cannot yet start from the structure of a project, and it computes nothing beyond the cycle (no bands, densities of states, forces, spin-orbit coupling). The interface says so wherever a calculation would appear. The command-line programs listed under "Since v0.1" replace single WIEN2k programs.

## What works, and the evidence

| Deliverable (MASTER_PROMPT.md, part 19) | State | Evidence |
|---|---|---|
| Builds on Linux | yes, Ubuntu 24.04 | `tools/check.sh`: fmt, check, clippy with warnings as errors, all clean |
| Installs and launches | package built; launch tested; **installation not performed** | `tools/package.sh` gives `WienX Studio_0.1.0_amd64.deb` (11.1 MiB, depends on `libwebkit2gtk-4.1-0`, `libgtk-3-0`): the application `/usr/bin/wienx-desktop` (the engine of its calculations is the same program), the command-line programs `/usr/bin/wienx`, a desktop entry and icons. Rebuilt on 2026-12-26 and unpacked without installing: the engine of the unpacked application ran silicon from the struct file to the converged energy with densities of states, `wienx` ran, and the application started on a virtual screen (Xvfb), created its data folder and stayed up; its window was not looked at. `dpkg -i` needs administrator rights and was not run. |
| Create, save, reopen projects | yes | store tests (reopen, update, duplicate, trash, checksum, newer schema refused); end-to-end step 2, 5, 7 |
| Import CIF files | yes, when the file lists its symmetry operations | quartz test (9 atoms, Si–O 1.61 Å, 2.65 g/cm³); end-to-end step 3 |
| Display actual atomic structures | yes | end-to-end step 3 checks that the 3D view is drawn; screenshots were inspected |
| Edit atomic positions and lattice parameters | yes | edit tests; contract tests; end-to-end step 6 (add, undo, redo) |
| Validate structures | yes | validation tests: 12 kinds of finding, each with an explanation |
| Detect system resources | yes | resource tests; end-to-end step 10 |
| Display diagnostics | yes | Validation and System Monitor pages; JSON-lines log in `$WIENX_HOME/logs` |
| Run numerical verification tests | yes | 12 tests, all pass; a deliberately wrong backend fails 5 (SCIENTIFIC_VALIDATION.md) |
| No fake results | yes | Calculation Studio, Job Manager, Visualization and Results show the feature list and no numbers; end-to-end step 9 |

## Test counts (run on 2026-12-24; Rust tests again on 2026-12-25)

| Suite | Result |
|---|---|
| `cargo test --workspace` | 376 passed, 0 failed (2026-12-28, with the fixed spin moment, the antiferromagnetic cycle, `clmcopy`, `afminput`, the search for the operation between the spins and the usual paths of all lattices, and the irreducible representations, and the lines of the path for crystals of lower symmetry) |
| `npm test` (frontend unit tests) | 69 passed, 0 failed (2026-12-26) |
| `tools/e2e/run.mjs` (headless Chromium against a real `wienx-server`) | 19 steps passed (2026-12-26; one spin-polarized calculation of bcc Fe, one antiferromagnetic of Cr and eight silicon calculations in the real engine, three of them under a memory limit, one cancelled and continued, two at the same time of which one stopped and continued; one from a struct file and one from the structure of a project) |
| `validation/compare_atoms.py` (after the reorganisation) | `lstart` 519 of 519 identical, `lcore` 517 of 517 identical |
| `validation/compare_dstart.py` | 110 of 110 cases identical (312 runs) |
| `validation/compare_coulomb.py` | 114 of 114 cases identical (28.3 million numbers, and the `vcoul` files) |
| `validation/compare_xc.py` | 90 of 90 cases identical (8.6 million numbers) |
| `validation/compare_mesh.py` | 62 of 62 dense cases within 1e-11 (largest relative difference 8.4e-13); 4 vacuum cases within 4e-13 |
| `validation/compare_potential.py` | 72 of 72 dense cases (4 of them on self-consistent densities) and 4 vacuum cases: `vcoul`, `vsp` byte-identical; spheres of `r2v`, `vtotal`, `vns` identical as printed, plane waves within 1e-11 (largest 9.7e-13); `scf0` identical up to a unit of the last digit in plane-wave sums, including 107 field gradients and 104 force lines |
| `validation/compare_energy.py` | 89 of 89 dense cases within 1e-11 (largest relative difference 8.7e-14); 4 vacuum cases within 3e-14 |

`nn`, `symmetry` and `kgen` were compared with the originals again on 2026-12-25, after `wienx nn` and
`wienx symmetry` began to write `case.struct_nn` and `case.struct_st` as the originals do: `compare_nn.sh` 87
same (`struct_nn` now byte for byte), 5 refused, 2 in which the original does not finish, 0 different;
`compare_symmetry.py` 83 same, 2 with equivalent translations, 3 explained, 4 refused by both, 1 refused by
WienX (lattice constants zero), 1 in which the original fails, 0 different; `compare_kgen.py` 609 same, 6
without symmetry, 7 in which the original fails.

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

- **Fixed: a calculation with densities of states and no band structure failed** with "unknown option -dos"
  (since the densities of states were added): `wienx calculate` knew `-dos` only after `-bands`. Found when the
  engine of the unpacked package was tried; the tests had always asked for both. A test now runs the cycle
  with `-dos` alone.
- **Densities of states that reach the energy asked for** (`wienx dos -numk N [-de E]`, `wienx lapw1 -de E`;
  D-049).
  - Found with bcc iron: `tetra`, as in WIEN2k, ends every curve at the lowest energy of the highest band
    that all k-points have. With the eigenvalues that `case.in1` asks for (1.5 Ry above the Fermi energy) some
    k-points of iron have nine bands, and the curve of the majority spin ended 1 eV below the Fermi energy.
  - On a mesh of its own `wienx dos` now reads the end of the curves from `case.energy` after `lapw1` and, if
    it is below the upper energy asked for, runs `lapw1` again with the limit 1.5 Ry higher (at most three
    times). `case.in1` is not changed. For iron one more run gives both curves up to 8 eV, and the states
    below the Fermi energy differ by 2.22 between the spins (moment of the cycle: 2.21 μB).
  - On the k-mesh of the cycle nothing is recomputed; the plot says where a curve ends, why, and that k-points
    of their own for the densities of states help.
  - Compared with WIEN2k 24.1 given the same limit in `case.in1` (`compare_tetra.py`, 8 cases): 78 of 78
    files identical, bcc iron with the raised limit; with the limit forced to 2.5 Ry on 5 cases (complex and
    spin-polarized among them) 61 of 61.
- **Bands and densities of states for a calculation that has already converged** (`wienx calculate -post`,
  `POST /jobs/{id}/postprocess`, button "Bands and densities of states" on the page of a job; D-048).
  - The same job goes through the queue once more; its engine makes only what is asked, with the choices of a
    new calculation (path, atom and part that weight the bands, k-points of a mesh for the densities of
    states). Neither the initialisation nor an iteration runs; energy, iterations and the end of the cycle in
    the record stay what they were.
  - The job is `completed` again in every case. What was not made (refused by the engine, cancelled, the
    application ended) is said in its message and shown on its page; plots of before stay.
  - Found and fixed on the way: a band structure or densities of states on a mesh of their own that were ended
    from outside (cancel, kill, end of the application) left the files of the k-mesh of the cycle under the
    names they wait with, with half-written files of the other run in their place; a second run would have
    renamed those over the waiting ones. Now every run of `bands`, `dos`, `scf` and `calculate` first brings
    back what waits (`*.of_the_mesh`).
  - Tests: the command on silicon after a converged cycle with a simulated ended run (eigenvectors and
    eigenvalues of the mesh byte for byte as before, one `end` in the record), the job manager with a
    stand-in engine (done, refused, cancelled, application ended, not converged), the API route, the dialog,
    and an end-to-end step in which the converged iron calculation gets bands weighted by its d charge and
    densities of states on 300 k-points from the real engine, then a path that cannot be made.
- **Densities of states** (`wienx lapw2 -qtl`, `wienx tetra`, `wienx dos`; setting `density_of_states` of the
  API, choice "Densities of states" of a new calculation, tab "Densities of states" of a job).
  `lapw2 -qtl` (mode `QTL`; `psplit`, `outp` of `SRC_lapw2`) writes the charge of every state in the spheres by
  angular momentum, split as `ISPLIT` of the struct file says, into `case.qtl`, and leaves the files of the
  density alone. `tetra` (crate `wienx-electronic-structure::dos`, from `SRC_tetra`: `tetra.f`, `arbdos`,
  `noculc`, `ados`, `parsetext`, the line shapes) reads `case.int`, `case.kgen` and `case.qtl` and writes
  `case.dos1`, `case.dos1ev`, … and `case.dossum`, `case.dossumev`; it computes in single precision operation
  for operation as the original does. `dos` does the whole for a converged calculation and each spin with a
  `case.int` of its own (total, and total, s, p, d of every atom; eV around the Fermi energy) and writes
  `case.dos.json` for the plot (DECISIONS D-045).
  - Against `x lapw2 -qtl` and `x tetra` of WIEN2k 24.1 (`validation/compare_tetra.py`; run on 2026-12-26):
    8 converged cases (Si, FeF2, Fe2P complex, bcc Fe, antiferromagnetic Cr, Fe4N with and without spin, hcp
    Mg; four of them spin-polarized). `case.qtl`: **68 of 68 files byte-identical** (each spin, and the first
    spin again with `ISPLIT` 0, 1, 3, 5, 6, 8 and -2 set for all atoms). `tetra` on the `case.qtl` of the
    original with eight versions of `case.int` (all columns with sums, coarse mesh, Gaussians, Lorentzians,
    both, one k-point selected, uneven step, a broken second line): **244 files byte-identical, 24 more
    identical but for three bytes** of a heading that the original takes from memory it has not set (defect
    D-30, docs/NUMERICAL_ALGORITHMS.md).
  - **A k-mesh of their own** (`wienx dos -numk N [-shift]`, setting `dos_kpoints`, field "k-points for the
    densities of states"): `kgen` and `lapw1` once more on a mesh for the densities of states alone, as users
    of WIEN2k do by hand. The files of the mesh of the cycle are set aside and brought back; those of the new
    mesh are kept as `case.klist_dos`, `case.kgen_dos`, `case.qtl_dos`, which `wienx tetra -mesh dos` reads.
    Against the original's chain `x kgen`, `x lapw1`, `x lapw2 -qtl`, `x tetra` on the same mesh of 300
    k-points with the `case.int` WienX wrote (same script, same 8 cases): **78 of 78 files identical**
    (`case.klist`, `case.kgen`, `case.qtl` and the files of `tetra`, but for the zero bytes of D-30), files of
    the mesh of the cycle unchanged.
  - Not taken over: `ISPLIT` 15, 88 and 99 (the original says of 15 "not installed yet" and writes past its
    array there), cross terms of the density matrix (`xdos`), `case.outputt`, `-enefile`, `-rxes`,
    spin-orbit coupling.
  - In the application the plot shows one column at a time (total, or a part of an atom), spin down
    downwards; an end-to-end step runs silicon with densities of states in the real engine and finds the
    eight valence electrons below the gap to within the sampling of the curve.
- **Band structure** (`wienx lapw1 -band`, `wienx spaghetti`, `wienx kpath`, `wienx bands`; setting
  `band_structure` of the API, choice "Band structure" of a new calculation, tab "Band structure" of a job).
  `lapw1 -band` takes the k-points of `case.klist_band`; `spaghetti` (crate `wienx-electronic-structure::bands`,
  from `SRC_spaghetti`: `spag.f`, `get_k`, `get_ei`, `cartco`, `bz_lin`, `inview`, `con_ev`) reads `case.insp`,
  `case.struct` and `case.output1`, brings the k-points to Cartesian coordinates, cuts the path into its lines
  and writes `case.spaghetti_ene` and the xmgrace file `case.bands.agr`. `kpath` writes `case.klist_band` for
  the usual path of the lattice (every lattice of WIEN2k has one: the templates of WIEN2k for cubic F, B, P and for H, the paths of Setyawan and Curtarolo with corners that follow the cell for the others, DECISIONS D-054) or for corners given as fractions,
  with `|` where the path jumps, the k-points shared among the lines by their length. `bands` does the whole
  for a converged calculation and each spin, writes `case.bands.json` for the plot, and sets the files of
  `lapw1` for the k-mesh aside and brings them back, so that the cycle can continue (DECISIONS D-044).
  - Against `x lapw1 -band` and `x spaghetti` of WIEN2k 24.1 (`validation/compare_bands.py`; run on
    2026-12-26, again after the usual paths of the remaining lattices were added): 29 cases — 24
    crystals with the potential of the starting density (the lattices H, B, F, P cubic, tetragonal,
    orthorhombic, monoclinic and triclinic, R below and above 90 degrees, CXY, CYZ, CXZ with right angles and
    with an oblique one; B and F also tetragonal and orthorhombic) and five converged calculations (Si;
    FeF2, Fe2P with the complex programs, antiferromagnetic Cr, all three spin-polarized; bcc Fe) — each on
    a path with a jump and on the template path of WIEN2k where it has one, else on the usual path of
    `wienx kpath`, with two versions of `case.insp` (eV relative to the Fermi energy; Ry with a range of
    bands, another length of the break and no title). `wienx spaghetti` on the `case.output1` of the
    original: **256 of 256 files byte-identical**. After `wienx lapw1 -band` as well: **256 of 256
    byte-identical** (the last digits in which the eigenvalues of the two `lapw1` differ do not reach the
    four or five decimals of these files). `wienx bands` with its own path and `case.insp`, then the
    original on these two files: **16 of 16 files identical**, and the files of the k-mesh unchanged.
    (Until this run the script read the cell of a struct file wrongly and therefore took the path of
    `wienx kpath` for the simple cubic crystal instead of the template of WIEN2k; it takes the template now.)
  - **The usual path of every lattice** (DECISIONS D-054; `wienx kpath`, `wienx bands`, the choice Band
    structure with an empty field of corners). Cubic F, B, P and H keep the paths of the templates of
    WIEN2k and the simple tetragonal and orthorhombic lattices theirs; B and F that are not cubic, CXY, CXZ,
    CYZ, R and monoclinic P and CXZ have the paths of Setyawan and Curtarolo (2010), whose corners follow
    the cell: they are computed for the cell of the struct file as it is (any order of the axes, an oblique
    angle above or below 90 degrees, F or B or C settings of a tetragonal lattice) and rounded to 1/1000 of
    a reciprocal vector; a triclinic cell gets the lines from GAMMA to the seven other points that are their
    own inverse. A k-point that the columns of `case.klist_band` cannot hold exactly is now the nearest
    that they can hold (at least four digits) instead of a refusal.
    - The cell of a monoclinic lattice is chosen by a geometric test — every corner of the path in the
      first Brillouin zone — because the order of axes of the paper does not settle it: for 89 of 200
      centred monoclinic lattices drawn at random no cell that keeps that order is right.
    - Checked three ways (2026-12-26). (1) Geometry, in the unit tests and in `validation/compare_kpath.py`:
      no corner of any path has a point of the reciprocal lattice nearer than the origin, the reciprocal
      lattice written down as `lapw1` uses it and without the tables. (2) `compare_kpath.py` against the
      Atomic Simulation Environment 3.30, which is no part of WienX: 377 cells per run, most drawn at
      random, two runs: names of the corners and every line agree for all of them (for the centred
      monoclinic lattice ASE itself finds a right cell in 74 of 156 cases only; for the other 82 the path
      is that of its table on a cell found by the geometric test). (3) In `lapw1`, `compare_bands.py`: on
      14 crystals the corners that are one point of the crystal (N and N1: the one is the other inverted
      and moved by a vector of the reciprocal lattice) have the same energies, **30 pairs to 4e-14 Ry**;
      and in all 29 cases a k-point moved by a vector of the reciprocal lattice, written in the units of
      `case.klist`, has the same energies to 1e-11 Ry, which is the test of those units (primitive for R
      and for CXZ with an oblique angle, conventional for the other centred lattices).
    - One calculation of a centred monoclinic crystal (one Al atom) from the struct file to
      `case.bands.json` in WienX alone: 84 k-points on 10 lines with 4 jumps.
    - Found on the way (docs/NUMERICAL_ALGORITHMS.md, D-36): for CXZ with an oblique angle `spaghetti` of
      WIEN2k measures the lengths of the lines with the reciprocal vectors of the conventional cell, though
      the k-points are in those of the primitive cell; the axis of its plot is therefore not true to
      length for this lattice. WienX writes the same files.
    - **Lines for a crystal of lower symmetry than its lattice** (DECISIONS D-056): after the path of the
      lattice `wienx kpath` and `wienx bands` add the lines that the lattice does not tell from lines of
      the path but that are other lines for the crystal (pyrite, cubic without fourfold axes: X - M'; the
      same in the face-centred lattice: X - W' - K; a cell whose lengths happen to be equal), found from the
      operations of the struct file and E(k) = E(-k); `-lattice` leaves them out. Tested by eigenvalues,
      without the reasoning of WienX (`validation/validate_kpath_symmetry.py`, run on 2026-12-28): 18
      crystals, 123 lines of the usual paths turned by every operation of their lattices, 2612 k-points
      by `wienx lapw1`. **Every kind of line that the eigenvalues tell apart is on the path of its crystal,
      and no added line has the eigenvalues of another** (10 lines added in all; lines taken for the
      same differ by at most 6.9e-9 Ry, others by at least 2.1e-2 Ry). Nothing is added for the 6
      crystals with the symmetry of their lattice, nor for 4/m, 6/m, -3m1, for -3 in the rhombohedral lattice and for
      Th in the body-centred lattice, where the eigenvalues confirm that no line of the path differs from
      its images.
    - The path of the hexagonal lattice is the template of WIEN2k and then the upper face of the zone and
      its two kinds of edges (GAMMA M K GAMMA A L H A, L M, K H): with the edge K - H a trigonal crystal of
      the classes -3 and -31m gets the line K - H' (measured: ten kinds of lines where a hexagonal crystal
      has nine); -3m1 and 6/m get none.
    - Not done: states with spin-orbit coupling.
  - **Irreducible representations** (DECISIONS D-055; `wienx irrep`, `wienx spaghetti` with `case.irrep`,
    `wienx bands`, the plot). `irrep` names the states of every k-point by the representations of its point
    group, as the program of WIEN2k; `spaghetti` joins the eigenvalues of neighbouring k-points by them
    (`case.spaghetti_links`); `bands` does both, and the plot draws bands of different symmetry through each
    other and lists the names at the corners of the path.
    - Against WIEN2k 24.1 (`validation/compare_irrep.py`, run on 2026-12-26): 33 cases — the 24 crystals of
      the band structures, ZnS, Al in a tetragonal, a hexagonal and a P6/m cell, converged Si, FeF2, Fe2P
      (complex), Cr and bcc Fe, three of them with both spins — on the usual path and on a list of the corners.
      **144 of 144 files `case.irrep` and `case.outputir` byte-identical but for date and time** on the same
      eigenvectors (1842 k-points, 23 point groups: C1 C2 C2h C2v C3 C3h C3v C4v C6 C6h C6v Ci Cs D2 D2d D2h D3d
      D3h D4h D6h Oh S4 Td; 59 k-points without names in both); after `wienx lapw1` in place of the original's
      72 of 72 files with the same groups, classes, degeneracies and representations, 70 identical, energies
      equal as printed. **40555 lines between eigenvalues are those the original draws** (a copy of
      its `spaghetti` that reports them), 7762 of them between eigenvalues of different number; at 23 lists
      of corners, which are no path, the original stops for want of a relation and WienX too.
    - Two defects of the original found (docs/NUMERICAL_ALGORITHMS.md, D-37 and D-38) and not taken over: an
      integer overflow that leaves states at k-points with large denominators without or with wrong names
      (67 k-points of the usual paths; left out of the comparison and tested apart), and wrong tables for
      C6h, C6 and C3h (150 levels of the P6/m cell without a name in the original, none in WienX).
    - Not done: states with spin-orbit coupling (double groups); the PostScript drawing. k-points on the
      surface of the zone of a crystal with screw axes or glide planes can stay without names, as in the
      original.
  - **Bands weighted by partial charges** ("fat bands"; `wienx lapw2 -band`, atoms in the last lines of
    `case.insp`, `wienx bands -atom N [-part p] [-size S]`, settings `band_weight_atom` and
    `band_weight_part`, fields of a new calculation, dots in the plot). `lapw2 -band` writes `case.qtl` for the
    k-points of the path as `x lapw2 -band -qtl` does (method `ROOT` for the Fermi energy in its head);
    `spaghetti` reads it, sums the column asked for over the atoms given, shares it among degenerate states
    as the original does and writes it as the size of every point into `case.bands.agr`. Against WIEN2k 24.1
    (`validation/compare_fatbands.py`; run on 2026-12-26; the 8 converged cases of the densities of states):
    **12 of 12 `case.qtl` on the path byte-identical; 306 of 306 files of `spaghetti` byte-identical** (every
    column of the first atom, so every heading of the title, two atoms together, an atom with the
    interstitial, a size with a power, energies in Ry with a range of bands); `wienx bands -atom 1 -part p`
    in one step: 24 of 24 files identical to those of the original run on its path and `case.insp`, files of
    the k-mesh unchanged (also `case.qtl` of the k-mesh, which is set aside; the one of the path is kept as
    `case.qtl_band`).
  - Not taken over: the charges of `case.qtlmstar` (a negative atom in `case.insp` is refused with a
    message), the PostScript drawing (`case.spaghetti_ps`) and the report `case.outputsp`.
  - In the application the plot draws only the eigenvalues, joined by the symmetry of the states where
    `irrep` found it and in the order of their energy otherwise, with the Fermi energy and the corners of
    the path; an end-to-end step runs silicon with bands in the real engine.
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
  **Spin polarization** (first program of the spin-polarized cycle): if `case.clmup` and `case.clmdn` are there
  and not empty, as the original decides it, `wienx lapw0` takes the Coulomb potential from `case.clmsum` and
  exchange and correlation from the two spin densities, and writes `case.vspup`, `case.vspdn`, `case.vnsup`,
  `case.vnsdn` (and `case.r2vdn`, `case.vtotaldn`) and the `scf0` of a spin-polarized run; the low-density
  average between the spheres is taken for each spin with its own density. Spin densities whose harmonics or
  plane waves differ from those of the total are refused (the original reads them without a check). Against the
  original on 24 spin-polarized cases (PBE, LDA, PBEsol, `KXC`, charged cells, vacuum; table in
  SCIENTIFIC_VALIDATION): `vspup`, `vspdn` byte-identical, the rest to rounding as without spin; the 76 cases
  without spin polarization unchanged. With two spins `lapw0` holds 56 bytes a mesh point (40 without): the largest part is
  the energy integral, which keeps the step function, the sum over the spins, one spin density and one
  product on the mesh. It held both spin densities there before (64 bytes; FeCl2 with a mesh of 240³ points:
  854 MiB then, 749 MiB now, all files unchanged byte for byte). The memory estimate counts 60 (42 without).
  **Not migrated:** functionals other than LDA, PBE and PBEsol, `EECE`/`HYBR`, electric and external magnetic
  fields (`case.vorbup` with mode 3), stress, the test switches of `LDMTest`, `case.output0`, MPI. `wienx lapw0`
  refuses these inputs.
- **`lapw1 -up/-dn` and `lapw2 -up/-dn`** (second and third program of the spin-polarized cycle). `lapw1` with
  `-up` or `-dn` reads the potential of that spin and names its files after it; nothing else changes, and on the
  same potential the files are the bytes of `lapw1` without the switch (bcc Fe; against `x lapw1 -up/-dn` of
  the original there: `scf1up`, `scf1dn` byte-identical, eigenvalues within 7e-14 Ry). `lapw2` with `-up` or
  `-dn` finds one Fermi energy from the eigenvalues of both spins (`fermi_tetra`/`eweigh` with the bands of the
  other spin behind those of this one; `fermi5` with the k-points of the other spin as further k-points and the
  entropy halved), writes the gap of all states and that of this spin, gives a state one electron, and sums
  the density of this spin (`scf2up`, `weightup`, `clmvalup`, or `dn`). Against the original
  (`validation/compare_spin.py`, the reference build of `compare_alm.py`) on 20 spin-polarized cases, 7 of them
  complex, with `TETRA`, `TEMP` and `TEMPS`, PBE and LDA: `scf2` and `weight` of both spins byte-identical,
  `clmval` within the tolerance used without spin polarization (plane waves at most 8.1e-15 of the largest
  coefficient). 9 of the cases have a spin moment above 0.01 (up to 2.41 in the cell); in the others the two
  spins are equal, which still passes through the two-spin code. 4 cases were not compared because `lapw1`
  refuses the prepared input (overlapping spheres, too few plane waves). The calculations without spin
  polarization are unchanged: `compare_fermi.py` (83 of 83 identical) and `compare_alm.py` (100 of 100) were
  run again. **Not validated:** inside a cycle,
  antiferromagnetic cells, the parallel k-point files of the original. `lcore -up/-dn` existed before.
  **Inside a complete SCF cycle** of the original programs, with `wienx lapw0` in place of the original `lapw0`
  (`validation/scf_with_lapw0.sh`, one thread): silicon reproduces every printed total energy, Fermi energy and
  density integral of all 11 iterations; GaAs (12 iterations) agrees within 2e-8 Ry in the total energy and
  1e-10 Ry in the Fermi energy.
- `lapw1` for calculations without spin polarization, real and complex version: `wienx lapw1 CASE [-c] [-nohns]`
  (`wienx-electronic-structure::lapw`). It reads `case.struct`, `case.in1` (`in1c`), `case.vsp`, `case.vns` and
  `case.klist` and writes `case.energy`, `case.vector`, `case.scf1`, `case.nsh` and `case.output1` (without the
  lines on memory and timing). Linearization energies with the energy search, radial functions, LAPW, APW+lo, LO
  and second-derivative local orbitals; lattice, sphere-overlap check, plane-wave lists with the `NMATMAX` cut
  and the plane waves of the local orbitals; overlap and Hamiltonian with the warped interstitial potential and
  the non-spherical potential in the spheres; eigenvalues in the energy window and their eigenvectors.
  Against WIEN2k 24.1 on real and synthetic crystals of every lattice type (one thread; details in
  SCIENTIFIC_VALIDATION.md):
  atomic part identical in 159 of 159 cases (5.2 million numbers); plane-wave lists identical in 179 of 179 cases
  (94 million numbers); overlap matrices identical bit for bit in 186 of 186 cases (187 million elements, 102
  cases complex), Hamiltonian within 1.1e-14 of its largest element (DECISIONS D-021); complete runs in 105 of
  105 comparable cases: 144,218 eigenvalues within 1.1e-11 Ry, eigenvectors of every degenerate group
  equivalent, `case.nsh` byte-identical, `case.scf1` equal as printed.
  **Inside a complete SCF cycle** of the original programs with `wienx lapw1` in place of `lapw1`/`lapw1c`
  (`validation/scf_with_wienx.sh`, one thread): silicon reproduces every printed total energy, Fermi energy,
  band-energy sum, gap and density integral of all 10 iterations; GaAs (complex version, 12 iterations) agrees
  within 2e-8 Ry in the total energy and has the same final Fermi energy. With `wienx lapw0` and `wienx lapw1`
  both in place, GaAs converges in the same 14 iterations to the same printed total and Fermi energy.
  **Not migrated:** spin polarization (`-up`/`-dn`), meta-GGA (`case.vtau`), orbital potentials (`case.vorb`),
  iterative diagonalization, `-band`/`-p` and k-points from other units, `WFPRI`, more than `NVEC` plane waves
  in the first box, MPI. The command refuses what it cannot do.
  **Speed:** the eigensolver runs its n³ steps on `faer` kernels (DECISIONS D-022). On one thread `wienx lapw1`
  takes about as long as the original with OpenBLAS: 2.8 s against 2.6 s for two k-points of GaAs with about 900
  basis functions (complex); the SCF cycles above take 96 s against 103 s (Si) and 163 s against 168 s (GaAs).
  **k-points at the same time:** matrices and eigenproblem of each k-point run on a thread of their own, as
  many as there are threads (`OMP_NUM_THREADS`, else the cores of the machine), k-points, and room for their
  matrices in half of the memory that is free (and half of the memory limit of the application, if one is
  set); the files are written in the order of the list (D-041). `case.vector`, `case.energy`, `case.scf1` and
  `case.output1` are byte-identical for every number of threads: YBa2Cu3O7 (11 k-points, matrix size 1948)
  with 1, 2 and 4 threads in 85, 50 and 31 s holding 159, 243 and 467 MiB; GaAs (47 k-points, complex) with 1,
  3 and 28 threads and with a limit that leaves room for five matrices; in the tests, silicon with five
  k-points in three settings. The original takes 31 s on YBa2Cu3O7 with two threads, which it uses inside
  one k-point: the engine needs four threads for that, and a calculation with one k-point gains nothing.
  **Found in the original:** it reuses the Bessel functions of the atom before if the sphere radii agree to
  1e-10, which they do for equal `RMT` even though the radii it uses differ in the last digits (defect D-21,
  effect 1e-15, copied). In the complex version the vectors on file belong to the conjugated problem
  (docs/NUMERICAL_ALGORITHMS.md); a case with inversion symmetry cannot show this, GaAs does.
- `wienx lapw2 CASE [-c] [-fermi]`: Fermi energy and valence density for calculations without spin polarization.
  - *Fermi energy and weights* (also alone, with `-fermi` or mode `FERMI`): the method `TETRA` (tetrahedron
    method with Blöchl's correction, equal weights for degenerate states) and the methods `TEMP` and `TEMPS`
    (occupation by a Fermi function: chemical potential by bisection, entropy, half of −TS added to the sum of
    eigenvalues with `TEMP` and all of it with `TEMPS`, states counted up to thirty widths above the chemical
    potential); gap, ranges and occupation of the bands, the energy that separates semicore from valence
    states; `case.weight` and the first lines of `case.scf2`. Against WIEN2k 24.1
    (`validation/compare_fermi.py`): **83 of 83 cases identical byte for byte**, each with 19 variants of the
    input (ten with `TETRA`, nine with `TEMP` or `TEMPS`): 6.77 million states with energy and weight at 17
    digits, 42,721 lines of `case.scf2`. One variant (bcc Fe with the high local orbitals, `TEMPS` 0.03 Ry) is
    refused by both programs with the same message: the eigenvalues on file end below the energy needed.
  - *Whole cycles with the broadening* against `run_lapw` (`INIT="-fermit 0.004" NUMK=300 SCHEME=MSR1
    validation/scf_alone.sh`, two threads, structures generated for the test, not spin-polarized): bcc Fe with
    `TEMP` 0.004 Ry, 12 iterations in both runs, `:ENE` −2545.55755437 and −2545.55755438 Ry (largest difference
    in any iteration 1e-8), `:FER` equal at the end; bcc Fe with `TEMPS` 0.002 Ry, 12 iterations in both,
    −2545.55788987 Ry in both, `:FER` within 1e-10; hcp Mg with `TEMP` 0.01 Ry and 200 k-points, 9 iterations in
    both, −801.33669197 Ry in both, all compared numbers within 1e-9. Three calculations, two structures: no
    slab (the case in which the initialisation chooses `TEMP` by itself) was run to the end.
  - *Valence density* (mode `TOT`): lattice and rotations, radial functions with their local orbitals, matching
    coefficients `A_lm`, `B_lm`, `C_lm` of every band, density of every lattice harmonic in the spheres, partial
    charges with their decomposition (`ISPLIT` 1 to 8 and 15, p, d and f), the mean energies below and above the
    separation energy, the field gradient of the valence density (`:VZZ`), the density between the spheres by
    Fourier transforms and its projection on stars; writes `case.scf2`, `case.weight` and `case.clmval`.
    Against WIEN2k 24.1 (`validation/compare_alm.py`, original with write statements added, on one thread),
    **100 of 100 cases** (66 without inversion symmetry; 23 more could not be prepared because `lapw1` refuses
    them at the small basis used): 273,110 numbers of the setup identical at 17 digits; 17.4 million matching
    coefficients within 1.2e-16 of the largest of their case; 5.0 million numbers of sphere density and partial
    charges within 1.1e-15 of the largest of their block; 12.9 million star coefficients of the interstitial
    density, same stars in the same order, within 4.9e-14 of the largest of their case; the files `case.scf2`
    and `case.weight` written by the command **byte-identical** to the original's in all 100 cases;
    `case.clmval` the same lines, its numbers within the tolerances of DECISIONS D-023.
  - *Inside the SCF cycle of the original* (`validation/scf_with_wienx.sh`, original `lcore`, `mixer` and
    scripts): with `wienx lapw2` alone on Si, and with `wienx lapw0`, `lapw1` and `lapw2` together on Si and
    GaAs, both runs take the same number of iterations (10 and 12) and reach the same total energy (Si equal as
    printed, GaAs within 2e-8 Ry; convergence criterion 1e-6 Ry). The cycles take 68 s instead of 108 s (Si) and
    120 s instead of 179 s (GaAs) on one thread.
  - **Found in the original:** when a member of a star lies outside the Fourier mesh, `getfft` leaves out the
    rest of that star and the values of the following stars move up; copied, it concerns the highest stars only
    (docs/NUMERICAL_ALGORITHMS.md). With exactly 17 lattice harmonics the format of the `LM=` line adds an empty
    line to `case.scf2`; copied.
  - **Not migrated:** the methods `GAUSS`, `ROOT`, `ALL`; spin polarization and spin-orbit
    coupling; modes `QTL`, `EFG`, `CLM` and the band-selection options (the mode `FOR` and the forces came
    on 2026-12-28, see "Forces and optimization of atomic positions" below); `ISPLIT` 88 and 99 and
    the rotated frames `OCTAH`/`TRIGO`; density matrices, `EECE`, `-almd`, `-qdmft`; `case.output2`, `case.qtl`,
    `case.help*`. The command refuses what it cannot do.
  - *Atoms side by side:* at each k-point the inequivalent atoms are worked on by one thread each (D-041);
    every atom keeps sums of its own, to which its k-points are added in their order. `case.clmval`,
    `case.scf2` and `case.weight` are byte-identical for every number of threads
    (`validation/compare_threads.sh`, with `lapw1`: YBa2Cu3O7 with 1, 2, 4, 8 threads, GaAs and Fe4N with 1, 2,
    5, 28). YBa2Cu3O7 (8 inequivalent atoms): 10.6 s with one thread, 3.4 s with eight, holding 38 and 68 MiB.
    A cell with one inequivalent atom gains nothing; the density between the spheres (0.8 s of the 10.6) is
    not parallel.
- **`mixer`** (`wienx mixer CASE`, crate `wienx-mixing`). Total density from `case.clmval`
  and `case.clmcor`, symmetrized positions with the block of precise positions in `case.struct`, charges and
  normalization, mixing with the old density, charge distance, total energy from the lines of `case.scf`; writes
  `case.clmsum` and `case.scfm`. Two schemes of `case.inm`:
  - **Straight mixing (`PRATT`).** Against WIEN2k 24.1 (`validation/compare_mixer.py`; original linked with
    WIEN2k's own BLAS, DECISIONS D-025): **100 of 100 cases, three runs each** (with an old density and factors
    0.05 to 1; first iteration without one; a second step without renormalization): `case.scfm`, `case.clmsum`
    and `case.struct` **byte-identical** (56.6 million lines with the fourth run below; 66 cases without
    inversion). 23 cases not compared because `lapw1` refuses them.
  - **Multisecant mixing (`MSR1`, the default of WIEN2k)** with the settings of the template (factor 0.2,
    8 memories, no option lines): first step with pseudo-charge compensation, steps with history, rejection of
    a step, step back, restart from a converged density, the state files `case.broyd1`, `case.broyd2`,
    `case.broyd2NNN` in the binary layout of the original, the Fermi energy line of `case.in1`. Validation
    grades in DECISIONS D-026:
    - first step on the **100 cases: all files byte-identical, state files included** (16 with pseudo-charge
      compensation; fourth run of `compare_mixer.py`);
    - **62 calls recorded from cycles of the original** (Si, GaAs twice, MoS2, Te, and a restart;
      `record_mixer.sh`, `compare_msr1.py`), each repeated from the original's own state: 0 refused, 0 problems;
      first and second call of every cycle byte-identical in all files; later calls: `case.scfm` within the
      differences that D-026 allows, density within 1.1e-10 of the largest number of its block, state within
      4e-11;
    - **156 chained calls under stress** (`compare_msr1.py --stress`, the four materials: rising residuals that
      make the scheme reject a step, step back or take a straight step; new histories from a nearly converged
      density): the rejected step (`BACK`) and the two first calls of a restart, with the files `.BLim` and
      `.Restart`, byte-identical; 155 calls without a problem; one call of MoS2 differs by 3e-8 in the density
      (four printed plane waves in the 9th digit), a call in which the original itself is that sensitive to
      the last digit of its input (D-026).
  - *Inside `run_lapw` of the original* with `wienx lapw0`, `lapw1`, `lapw2`, `lcore` and `mixer` together
    (`validation/scf_with_wienx.sh`, both runs with PRATT 0.2): Si and GaAs each 44 iterations in both runs; `:ENE`,
    `:DEN`, `:GAP` equal as printed in every iteration, `:FER` within 1e-10 Ry, `:SUM` within 1e-9 Ry; 292 s
    against 468 s (Si) and 422 s against 623 s (GaAs) on one thread.
  - **A second density, `case.clmsc`**, is added to the valence density harmonic by harmonic and plane wave
    by plane wave. With the file `.lcore` it holds the superposed core densities and takes the place of
    `case.clmcor`; its spherical part is then reported as the core charge (`:CINT`). Fifth run of
    `compare_mixer.py` (`case.clmsc` from `wienx dstart -lcore`, `case.clmcor` removed, `.lcore` present):
    **100 of 100 cases** identical byte for byte with `PRATT` and in the first step of MSR1, with its state
    files (28.3 million lines).
  - **Not migrated:** the other schemes (`MSEC3`, `MSR2`, `MSEC4`, `MSR1a` with atoms), MSR1 with a factor
    other than 0.2, with option lines in `case.inm` or with the files that steer single steps (`.pratt`,
    `.msec`, `.push` and so on), its fallback to a straight step when no damped step fits the bound; a change of
    the lists of harmonics or plane waves between iterations, spin flips (`SpinFlip` of `case.inm`), density
    matrices and orbital potentials, energy terms of `EECE`, hybrids and meta-GGA, moving atoms. The command
    refuses these.
  - **Spin polarization.** With `case.clmvalup` the mixer works on the densities of both spins as the
    original does: the core density of each spin file counts half, charges and normalization are summed over
    the spins, the multisecant vector holds plane waves and sphere parts of spin up, then of spin down;
    `case.clmup`, `case.clmdn` and `case.clmsum` are written, and `case.scfm` gets the charges of each spin,
    the moments (`:MMINT`, `:MMInnn`, `:MMTOT`), the hyperfine fields (`:HFF`) and core energies from
    `case.incup`/`case.incdn`. If the two spins hold the same density the output is that of a calculation
    without spin, as in the original. Against the comparison build (`validation/compare_spin_mixer.py`, 10
    magnetic cases with moments up to 9.6, 3 of them complex, 6 with forces): `PRATT`, the first `MSR1` step
    with its state files, and the superposed core (`.lcore`) byte-identical in all 10, three runs each;
    equal spins 6 identical and 4 refused by both. A recorded `runsp_lapw` run of bcc Fe
    (`validation/compare_msr1.py`, 17 mixer calls): calls 1 and 2 byte-identical, later the density within
    8.2e-12 and the state within 2.1e-12. The 100 cases without spin are unchanged. Test:
    `crates/scientific/wienx-mixing/tests/spin.rs` on the first recorded call. Found on the way: defect D-29
    (the list `PW CHANGE` of the original reads past its arrays when the cell has fewer than 120 plane-wave
    stars in the list).
  - **Licence:** parts of this crate are written from files that carry the GPL (v3 or later, L. D. Marks),
    among them all of the multisecant scheme; they are kept in named modules (DECISIONS D-024). To be settled
    with the terms of the permission.
- **SCF cycle** (`wienx scf CASE [-ec] [-cc] [-i]`, crate `wienx-scf`; `wienx testconv`): the control of
  `run_lapw`, and of `runsp_lapw` for spin-polarized calculations (below): order of the five programs, files kept between
  iterations, `case.scf`, the Fermi energy worked into `case.in1` after `lapw2` as the script `x` does it, the
  convergence tests of `testconv` in decimal arithmetic, a day file, stop by a file `.stop`. The cycle is a
  library that reports events; the command line is its first user.
  - `wienx testconv` against `testconv` of WIEN2k (`validation/compare_testconv.py`): the same words in
    **1,584 of 1,584** tests on six recorded cycles (each cut after every iteration, six limits for energy and
    charge each).
  - **Silicon and GaAs run by WienX alone** (`validation/scf_alone.sh`; same initialisation, PRATT 0.2,
    `-ec 0.000001 -cc 0.00001`): Si converges in 44 iterations as unmodified WIEN2k does, with `:ENE`, `:FER`,
    `:DEN`, `:GAP` equal as printed in every iteration (`:ENE` −1160.14339284 Ry); `case.scf` is identical
    line for line (6,803 lines without the date labels) to the run in which WIEN2k's script drives the WienX
    programs, and differs from unmodified WIEN2k in 24 lines (last digits of one `:SUM`, one `:PTO`, two
    `:FIT`, and the notes on rescaling by 1.00000000 with their empty lines). The first line of `case.in1`, 20 digits carried through
    44 updates, is the same in all three runs. GaAs (complex version): 45 iterations in
    both runs, `:ENE`, `:FER`, `:DEN`, `:SUM`, `:GAP` equal as printed in every iteration (`:ENE` −8410.46549271
    Ry), 63 of 9,674 lines of `case.scf` different (last digits of `:RTO`, `:PTO` and two core eigenvalues,
    rescaling notes); 344 s against 637 s.
  - **Core densities superposed in every iteration.** With the file `.lcore` (the initialisation leaves it
    when core charge leaks out of a sphere) the cycle runs `dstart -lcore` after `lcore`, removes
    `case.clmcor` and notes the first and last plane wave of `case.clmsc` in the record, as `run_lapw` does
    (D-040). Against `run_lapw` with the `dstart` whose `tau_mode` is defined (`DSTART=... SCHEME=MSR1
    validation/scf_alone.sh`, two threads, `-ec 0.000001 -cc 0.00001`): Fe4N (200 k-points, `TETRA`), 19
    iterations in both runs, the first six `:ENE` equal as printed, all within 3.3e-7 Ry (final
    −10291.76841437 and −10291.76841460 Ry; both runs move by that much in their last iterations), `:FER`
    within 3.2e-8 Ry; YBa2Cu3O7 (50 k-points, where the initialisation chooses `TEMP`), 28 iterations in
    both, `:ENE` within 1.3e-6 Ry in the middle of the cycle and 1.1e-7 Ry at the end (−50313.44619636 and
    −50313.44619647 Ry), `:FER` within 2.2e-8 Ry at the end. Two calculations; In2O3 (matrix size 6402) was
    not run to the end. The unchanged `dstart` of WIEN2k gives no fixed result here
    (docs/NUMERICAL_ALGORITHMS.md D-18).
  - **Speed on a larger matrix:** YBa2Cu3O7 (matrix size 1948, 11 k-points, two threads) took 3077 s against
    1603 s of WIEN2k: `lapw1` 84 s an iteration against 31 s, when it worked on one k-point after the other
    (now 50 s with two threads, see `lapw1` above; the cycle was not run again). On Si and GaAs the engine is
    the faster one.
  - **The same with the default mixer MSR1** (`SCHEME=MSR1 validation/scf_alone.sh`). Si: 10 iterations in both
    runs, `:FER`, `:DEN`, `:SUM`, `:GAP`, `:DIS` and all `:MIX` lines equal as printed in every iteration, `:ENE`
    equal except 1e-8 Ry in one iteration (final −1160.14339288 Ry in both); 62 of 2,042 lines of `case.scf`
    differ (the `:SING` signs and `:DTRUS` counts of D-026, last digits); 50 s against 103 s. GaAs: 14 iterations
    in both runs, `:ENE` within 1e-8 Ry in every iteration (final −8410.46549263 and −8410.46549262 Ry), `:FER`
    within 1.1e-8 Ry and equal at the end, `:GAP` equal; in the middle of the cycle `:DEN` and `:SUM` differ by
    up to 4e-6 and 1e-6 Ry (their sum does not): a difference of 1e-10 in one mixing step, grown by the cycle
    itself and gone at convergence; 110 s against 199 s. `wienx scf` removes `case.broyd*` at the start as
    `run_lapw` does, `-NI` keeps them.
  - **Spin-polarized cycle.** If `case.clmup` and `case.clmdn` are there (or with `-sp`, which stops without
    them), the cycle is that of `runsp_lapw`: `lapw0`, `lapw1 -up`, `lapw1 -dn`, `lapw2 -up` (after which the
    Fermi energy goes into `case.in1`), `lapw2 -dn`, `lcore -up`, `lcore -dn` (with `.lcore` also
    `dstart -lcore` for each spin), `mixer`; the potentials and densities of both spins are kept as `_old`.
    bcc Fe against `runsp_lapw` from the same files (1000 k-points, `MSR1`, `-ec 1e-6 -cc 1e-5`): 17
    iterations in both, `:MMTOT` and `:DIS` identical in every iteration, `:ENE` as printed in all but one
    (1e-8 Ry), final −2545.59418775 Ry and 2.21450 μB; the same from `wienx init -sp`. From the struct file
    alone with 200 k-points (`SP=1 scf_alone.sh`): FeF2 26, Fe2P (complex) 32 and Fe4N (with `.lcore`) 25
    iterations, in both programs, final energies equal within 1e-8 Ry and moments as printed (table in
    SCIENTIFIC_VALIDATION). The events of a job name `lapw1`, `lapw2` and `lcore` twice in an iteration, with
    the spin; the events of an iteration and of the end carry the spin moment of the cell. In the
    application: the choice "Magnetism" of a new calculation (API setting `spin_polarized`), a column with
    the moment in the table of iterations and the moment in the result. End-to-end step 16 starts bcc Fe
    from the dialog (100 k-points, energy limit 0.001 Ry): 10 iterations, −2545.59815276 Ry, 2.21235 μB on
    the page, which is what `init_lapw -b -sp -prec 1 -numk 100` and `runsp_lapw -ec 0.001` give.
  - **Fixed spin moment** (`wienx scf CASE -fsm M`, the cycle of `runfsm_lapw -m M`; D-050): `case.in2up`
    and `case.in2dn` are `case.in2` with the number of electrons raised and lowered by `M`, written as the
    `awk` line of the script writes them; `lapw2` of each spin runs with its file and with its own
    eigenvalues in the place of the other spin's, so that each spin gets its own Fermi energy. Against
    `runfsm_lapw` from the same initialisation (`FSM=M scf_alone.sh`): bcc Fe with 1.5 μB, 13 iterations in
    both, final energy and Fermi energy as printed; Fe2P (complex) with 5 μB, 32 iterations in both, final
    energies within 6e-8 Ry (table in SCIENTIFIC_VALIDATION). In the application: the field "Fixed spin
    moment" of a new spin-polarized calculation (API setting `fixed_moment`). Bands and densities of states
    made afterwards use the one Fermi energy that `lapw2` finds for both spins, as after any spin-polarized
    cycle, not the two of the fixed moment.
  - **Antiferromagnet with the symmetry between the spins** (`wienx scf CASE -afm`, the cycle of
    `runafm_lapw`; D-051): `lapw1` and `lapw2` run for spin up only; `wienx clmcopy` (crate
    `wienx-density`, module `spin_copy`) makes the valence density and the record of spin down from those of
    spin up after `lapw2`, and the whole density once more after the mixer, by the rules of
    `case.inclmcopy`; `wienx struct_afm_check` tests the positions before the first iteration. `clmcopy`
    against the original (`validation/compare_clmcopy.sh`): densities of the three test cases that come with
    `afminput` (NiO, CuO, Cr) byte-identical to the original built with double-precision phases, and within
    2e-24 of the unchanged original (defect D-31); the record `case.scf2dn` byte-identical on made-up
    records with and without forces, with the lines that the original leaves out left out (D-32). Whole
    calculations against `runafm_lapw` (`AFM=... scf_alone.sh`): bcc Cr in 19 iterations and NiO in 16
    iterations in both programs, final energies, moments and Fermi energies as printed, converged densities
    within 3e-11.
  - **The rules of an antiferromagnet** (`wienx afminput CASE [-shift X,Y,Z | -op "R R R T; R R R T; R R R T"]`,
    crate `wienx-density`, module `spin_rules`; D-052): `case.inclmcopy` from the struct file, the lattice
    harmonics of `case.clmup` and the operation between the spins, which is given or taken from
    `case.struct_supergroup`. Against `afminput` of WIEN2k (`validation/compare_afminput.sh`, seven cases):
    the file is identical for Cr (test case and a fresh initialisation), NiO and hexagonal MnTe; for the CuO
    test case identical to the original with its defect D-33 mended (the unchanged original writes rules
    there that fail on its own densities by 0.5 %). On purpose different for atoms whose local axes are
    turned (the F atoms of FeF2, D-34: the original ignores the local rotation matrices), and FeF2 in the
    base-centred cell of the WIEN2k example gets rules where the original stops. Every file is tested on the
    densities: `case.clmdn` of `dstart` has to be what `clmcopy` makes of `case.clmup`, and is, to 1e-11 of
    values up to 43, in all cases (with the rules of the original: FeF2 off by 3.6e-2 of 4.9). `struct_afm_check`
    turns positions with the operation as `afminput` takes it, not transposed as the original does (D-35),
    and accepts a position in the centred copy of the cell. Whole calculation: FeF2 with the fourfold screw
    axis between the spins, `wienx scf -afm` in 17 iterations to −5890.52809017 Ry, the plain spin-polarized
    cycle in 20 iterations (and twice the time) to −5890.52809018 Ry, moments equal as printed; the chain of
    WIEN2k itself reports convergence there at −5889.34289874 Ry, 1.185 Ry too high (D-34, D-35).
    **In the application:** the field "Operation between the spins" of a new spin-polarized calculation (API
    setting `spin_operation`; `wienx calculate -afm OPERATION` writes the rules after the initialisation and
    runs the cycle for spin up). Chromium started from the application: 10 iterations, −4203.55857030 Ry and
    ±0.91002 μB, as `afminput` and `runafm_lapw` of WIEN2k with the same settings (end-to-end step).
    **The operation found by the program** (`wienx afminput CASE -find`, also without any option when there
    is no `case.struct_supergroup`; the word `auto` in the field of the application and in `spin_operation`;
    D-053): the rotations of the lattice (matrices of -1, 0, 1 that keep lengths and angles) with the
    translations that bring one magnetic atom onto an atom of opposite moment are tried, pure translations
    first; an operation is taken if it turns every atom into an atom of its kind whose spherical density of
    spin down is its own of spin up, and if it gives rules. For Cr, CuO and NiO it finds the translation that
    was given by hand; for FeF2 (both cells) and MnTe another operation of the same set, with the same
    changes of the harmonics. All six rule files pass the test on the densities, and FeF2 run with the
    operation found converges as before (17 iterations, −5890.52809017 Ry). A ferromagnet, a ferrimagnet
    or a structure without moments is refused with a message that says which.
    **Not there yet:** density matrices in
    `clmcopy`; rules that exchange a cosine and a sine harmonic with opposite signs for the two directions
    are refused (the file cannot say them; none met).
  - **Not migrated:** all other options of `run_lapw` and `runsp_lapw` (spin-orbit coupling, orbital
    potentials, k-points in parallel, hybrid functionals, iterative
    diagonalization).
- **Initialisation** (`wienx init CASE [options]`, crate `wienx-init`): `init_lapw` in batch mode with
  `instgen_lapw`, as one command over the migrated programs: `nn` (regrouped atoms taken over from
  `case.struct_nn`), `symmetry`, the table of atomic configurations (119 elements), `lstart`, the choice of
  RKmax, `LVNS`, GMAX and the mesh factor from the smallest sphere and its element (precision 0 to 3), the edits of the input
  files, the real or complex version, `kgen` with the automatic mesh, `dstart`. `wienx nn` now writes
  `case.struct_nn` always and `wienx symmetry` writes `case.struct_st`, both in the layout of the originals.
  - Against `init_lapw -b` of WIEN2k 24.1 (`validation/compare_init.py`; the example struct files of WIEN2k,
    the test materials and every fourth synthetic structure, nine sets of options in turn): **139 of
    162 cases identical in all files** (35,545,148 lines; 81 without inversion, 3 with `.lcore`); in
    3 of them the struct files differ in the sign of translations that are zero. 19 cases are stopped by
    both (overlapping spheres, atom names without an element symbol), 4 differ by recorded defects of
    the original `symmetry`, none differs otherwise.
  - **From the struct file to the converged energy** with no original program: Si (`-numk 1000 -rkmax 7 -vxc
    PBE`) 10 iterations, −1160.14339288 Ry, 27 s. GaAs with all defaults against `init_lapw -b` and `run_lapw
    -ec 0.000001 -cc 0.00001` of WIEN2k (with the `dstart` whose `tau_mode` is defined): 12 iterations in both,
    −8410.43950962 Ry in both; over the cycle one `:ENE`, two `:FER` and one `:DIS` line differ in the last
    digit, `:GAP` in none.
  - Test: `apps/wienx-cli/tests/init.rs` runs the command on GaAs and compares 17 files with those recorded
    from `init_lapw -b -prec 0`.
  - `-sp` (spin polarization, as `init_lapw -sp`): `dstart` also for each spin (`case.clmup`, `case.clmdn`
    from the moments of the configurations in `case.inst`), the number of bands in `case.in1` not halved.
    28 of the 162 comparisons run with it: 23 identical in all files, 2 stopped by both, 3 differ by recorded
    defects of the original.
  - Starting moments (`wienx instgen CASE [-up|-dn|-nm|-ask LETTERS]`, `wienx init -moments LETTERS`): the
    atomic configurations with the moment of every atom up, down or absent, from the three tables of
    `instgen_lapw`; the letters are the answers to its questions, one for each atom (DECISIONS D-043).
    `validation/compare_instgen.py`: 790 of 790 files identical to the script's (118 elements alone and 40
    random groups, each with the default, `-up`, `-dn`, `-nm` and `-ask`); for seaborgium the four lines
    that the script misspells (D-25) are the only difference. With `-moments ud` on bcc Fe and Cr as cells
    of two atoms, all 13 files of `init_lapw -b -sp` after `instgen_lapw -ask` are identical. To convergence
    (`MOMENTS=ud scf_alone.sh`): the first 4 (Fe) and 12 (Cr) iterations as the original prints them, then
    the two runs separate (the mirror symmetry of the two spins is not held by anything, and the energy
    hardly depends on the size of the moment) and meet again: Fe 22 and 23 iterations, the same energy as
    printed, moments 1.67261 and 1.67253 μB; Cr 21 and 23 iterations, energies within 3e-8 Ry, 1.12356 μB
    in both. In the application: the field "Starting moments" of a spin-polarized calculation.
  - `-prec 2` and `3` (and `2n`, `3n`): the cutoffs and mesh factors of these levels (RKmax up to 12, GMAX
    20 to 40, LVNS 6 and 8, k-mesh factor 10 and 30), high-derivative local orbitals unless `-nohdlo`; the
    spheres of the first element above 2.35 bohr are set to 2.35 (`setrmt -a`) and the run starts again at
    `symmetry`, until none is left; if core charge leaks out of a sphere, `lstart` is repeated with the core
    limit 0.1 Ry below the leaking state, so that no `.lcore` is left. `PREC=1 validation/compare_init.py`
    (five sets of options): all files identical to `init_lapw -b` in 139 of 162 structures (126,930,242
    lines), 19 stopped by both, 4 with the recorded defects of the original `symmetry`, 0 different. To
    convergence at precision 2 against `run_lapw`: silicon (with HDLOs) 10 iterations in both, within
    1e-8 Ry; Fe4N (core limit lowered, HDLOs) 22 in both, within 4e-8 Ry. In the application: the levels 2
    and 3 of "Precision of the initialisation".
  - `-red X`: first the sphere radii of `setrmt` (X per cent below touching spheres, or a list such as
    `Si:2.0,O:1.6`). `RED=1 validation/compare_init.py` (six sets of options): 139 of 162 identical
    (29,790,779 lines), 19 stopped by both, 4 recorded defects of the original, 0 different.
  - **Not migrated** (refused with a message): `-nodstart`, the interactive mode; `sgroup` is not run and no
    day file is written (D-027).
  - Found on the way (docs/NUMERICAL_ALGORITHMS.md): D-25 (`instgen_lapw`, seaborgium unreadable), D-26
    (`latsym.f`, translations of `CXZ` lattices), platform-dependent rounding of RKmax, an endless loop after
    `nn`, success reported for atom names such as `O1`.
- **Calculations in the application** (crates `wienx-workflow`, `wienx-jobs`; endpoints `/jobs`; page Job
  Manager; DECISIONS D-028):
  - `wienx-workflow` holds the commands of the command-line program as a library; new command `wienx calculate
    CASE [-events FILE] [-init ...] [-scf ...]`: initialisation, then cycle, with one JSON line per stage,
    program and iteration.
  - `wienx-jobs`: a job is a directory and a process of its own (the application started again as `engine`);
    queue with one running job, cancel, jobs marked `interrupted` when the application ends, log and files.
    Tested with a stand-in engine (6 tests: life of a job, ends of the engine, queue and cancel, shutdown,
    left-over manifest, refused requests).
  - API: `POST /jobs` (struct file and settings: precision 0 or 1, k-points, PBE/LDA/PBEsol, RKmax, broadening
    by a Fermi function (the `-fermit` of the initialisation, at most 0.02 Ry), limits,
    iterations), `GET /jobs`, `/jobs/{id}` with every iteration, cancel, delete, log, files (3 contract tests
    with a stand-in engine, 2 unit tests of the settings). Projects now report their number of calculations.
  - Interface: Job Manager (list, new-calculation dialog, page of a job with result, convergence table and
    chart of the charge distance, output, files); calculations on the dashboard and on the page of a project.
    Texts that said "no calculation engine" are replaced by what the engine can and cannot do.
  - **Run through the real engine:** end-to-end step 10 starts silicon from `si.struct` in the browser
    (10 k-points, energy limit 0.001 Ry): 7 iterations, −1159.95529945 Ry, gap 0.603 eV on the page, equal to
    `wienx calculate` on the command line (test `apps/wienx-cli/tests/calculate.rs`). By hand through the
    server: Si with 200 k-points, limits 0.00001 Ry and 0.0001 e: 9 iterations, −1160.13834604 Ry, 11 s; Si
    with LDA: 7 iterations, −1155.96886471 Ry.
  - **From the structure of a project** (DECISIONS D-031): without a struct file the backend writes the
    structure of the project atom by atom, and the engine finds the conventional cell and the equivalent
    atoms (`sgroup`), sets the sphere radii (`setrmt`) and initialises (`wienx calculate -sgroup -setrmt`;
    setting `find_symmetry`, also for struct files). The dialog offers "Structure of the project" or "WIEN2k
    struct file" and the choice of symmetry. Against the original chain `sgroup`, `setrmt_lapw`, `init_lapw
    -b` on structures written atom by atom (`SGROUP=1 validation/compare_init.py`): **146 of 162 cases
    identical in all files** (20,117,056 lines), 15 stopped by both, 1 with a recorded defect of the original
    `symmetry`, 0 different. End-to-end step 11 stores silicon as 8 atoms in a project and starts it in the
    browser: the engine computes the face-centred cell with one atom, 7 iterations, −1159.95500608 Ry, equal
    to the command line. A structure that `sgroup` refuses ends the job with its message.
  - **Limits:** `sgroup` needs positions and cell parameters exact to 0.00001 as in WIEN2k, unless the
    choice for rounded positions is taken (see the paragraph on `sgroup`); one job at a time unless the settings say more (see below); the LDA and PBEsol paths were validated program by program (lapw0), not as whole
    cycles against WIEN2k; the desktop program was not started with a job (only the server was).
- **Continuing a calculation** (`wienx calculate … -continue`, `POST /jobs/{id}/continue`, button "Continue"
  on the page of a job; D-035): a job that was cancelled, interrupted by the end of the application, stopped
  by an error, or that used its iterations without converging goes on in its own directory. As `run_lapw`
  started again: an initialisation that had finished is kept (the file `.initialised` says so; else all is
  done again from `case.struct_given`), the cycle starts from the last `case.clmsum` with a new history of the
  mixer, `case.scf`, the record of events and the log are continued. Files that carry the state
  (`case.clmsum`, `case.in1`, the outputs of the programs) are written beside and renamed, so that a process
  killed while writing leaves the earlier file.
  - **Checked:** against WIEN2k (`RESTART=3 SCHEME=MSR1 validation/scf_alone.sh`): stopped after 3 iterations
    and started again, Si takes 13 iterations in both with `:ENE`, `:DIS`, `:MIX`, `:FER` equal as printed in
    every one; GaAs 15 in both, `:ENE` within 1e-8 Ry, `:FER` within 9e-10 Ry, `:DIS` and `:MIX` equal.
    Against itself (`validation/validate_continue.py`): the process killed with SIGKILL at three steps of the
    initialisation, in `lapw0`, `lapw1`, `lapw2`, `lcore` and `mixer` of the first iterations, and twice in
    one calculation; each of the 9 runs, for Si and for GaAs, converges, to within
    4.7e-7 Ry (Si) and 8e-8 Ry (GaAs) of the uninterrupted energy (limit of the test 1e-5 Ry); after a kill
    in the initialisation `case.scf` is the same but for its labels; no half-written file is left.
    End-to-end step 12 cancels a running silicon job and continues it with the button: converged, one
    initialisation, iterations numbered on, the energy of the uninterrupted job.
    Job manager and API with a stand-in engine (2 + 1 tests), interface with a test backend (1 test).
  - **Limits:** a kill or cancel costs iterations, because the mixer starts anew (Si: 9 uninterrupted, up to 11 with
    stops); the settings of a continued job cannot be changed; a job that fails for a reason that is still
    there fails again; the run time shown is that since the job was continued; a process killed in the
    instant in which a block is appended to `case.scf` can leave half a block there (not seen in the tests,
    not excluded); no pause within an iteration.
- **Stop after the iteration, and several calculations at a time** (`POST /jobs/{id}/stop`, button "Stop
  after this iteration"; setting "Calculations at the same time"; D-036):
  - A running job is asked to stop with the file `.stop`, as `run_lapw` is: the cycle (which already
    honoured it) ends after the iteration it is in with the result `stopped`. Continued, such a job keeps the
    history of the mixer (`-NI`), as does one that ran out of iterations; a job that was killed or cancelled
    does not, because its history may be half written.
  - The job manager runs as many jobs at once as the setting says (1 to 64, default 1); a change applies at
    once and never touches a running job. Threads are shared out when a job is submitted: budget (else
    logical cores) divided by the number of jobs, at least 1.
  - **Checked:** against WIEN2k (`KEEP=1 RESTART=3 SCHEME=MSR1 validation/scf_alone.sh`: 3 iterations, then
    started again with `-NI`): Si 11 iterations in both, `:ENE`, `:DIS`, `:MIX`, `:FER` equal as printed in
    every one; GaAs 14 in both, `:ENE` within 1e-8 Ry, `:FER` within 1.1e-8 Ry, `:DIS` within 3e-7, `:MIX`
    within one unit of its last digit. Against itself (`validate_continue.py`, four more cases: stopped in
    iteration 1, in iteration 3, twice, and stopped then killed): a calculation stopped once
    or twice and continued takes the iterations of the uninterrupted one and gives the identical energy
    (Si 9 iterations, GaAs 10); stopped and later killed, it converges within 1.3e-7 Ry (Si 12, GaAs 14
    iterations). All 13 cases, kills included, pass for both materials.
    Job manager (2 tests) and API (2 tests) with a stand-in engine; interface with a test backend.
    End-to-end step 13: two silicon jobs run at the same time with one thread each, one is stopped with the
    button and continued; both give 7 iterations and −1159.95500608 Ry, as the job that ran alone.
  - **Limits:** the engine uses only part of the cores it is given (2.4 cores busy on average in the GaAs
    job measured below, on a machine with more), so several jobs at once use a machine better today; the share of threads of a job is not changed after it was
    submitted; no priorities; a job in its initialisation stops only after its first iteration.
- **Resource use per job** (`usage` in the manifest and in `Job` of the API; rows "Processor time" and
  "Memory" on the page of a job): the job manager reads `/proc/<pid>` of the process of each job
  (`wienx-resource::process`): processor time of all threads (user and system) ten times a second and once
  more when the process has ended and was not yet waited for, so it is that of its whole life; resident
  memory and threads about twice a second, the peak being the kernel's own figure (`VmHWM`). When a job is
  continued, processor time and run time are added up over its runs and the peak is the largest. The page
  shows cores busy on average (processor time over run time).
  - **Checked:** against `/usr/bin/time -v` on the same GaAs calculation run separately (7 iterations):
    processor time 69.35 s (job) and 69.42 s, largest resident memory 168.7 MB (job) and 166.8 MB.
    Parsing and bookkeeping: 1 test in `wienx-resource`, 1 in `wienx-jobs` (live figures, end, a computing
    process, a continued job, the manifest). End-to-end: the figures of a real silicon job are there and
    consistent (processor time above zero and below run time times threads, peak above 10 MiB).
  - **Limits:** Linux only; a rise of the memory in the last half second of a process can be missing from
    the peak; a process that lives less than 0.1 s is not measured; processes started by the engine would
    not be counted (it starts none).
- **Memory check** (`wienx-jobs`: `admit`, `exceeded`, the guard; setting "Memory limit"; D-037, D-038). It
  works with measured figures and, once a job is initialised, with the estimate of the engine (next item).
  - *Before a start beside others:* the memory of every running job must be known: the engine has given its
    estimate (after the initialisation) or an iteration of this run is finished. A running job counts with
    the larger of its measured peak and its estimate. The newcomer's need is the larger of its own peak and
    estimate if it ran before, else the largest among the running jobs (a guess). It starts if the peaks of the running jobs plus that need stay
    within the memory limit of the settings, and if the memory available on the machine, less what the
    running jobs may grow back to and less a floor (2 % of the machine, at least 256 MiB), covers the need.
    Else it waits, first in the queue, with the reason as its message. A job that would run alone always
    starts.
  - *While jobs run* (twice a second): if they hold more than the limit together, or several run and the
    machine is below its floor, or several run and their estimates say that they will exceed the limit or
    what the machine has free, the job started last is ended. A job alone is never ended on an estimate. Beside others it goes back in the queue
    (`displaced` counts it) and is continued when its now known need fits; alone it fails with the reason,
    because waiting cannot help it.
  - **Checked:** the rules as functions (1 test); the manager with a stand-in engine that holds
    40 MB or announces 500 MB without taking it (3 tests: a job put back on the estimates alone before any
    memory is held, waiting for the limit, start when it is lifted, displacement of the job started last
    while the other goes on, waiting with its measured need, continuation when the first has ended, failing
    alone, waiting for the machine with a memory reading given by the test). End-to-end step 14 with the
    real engine: with a limit of one and a half times the measured peak of a silicon job, the second of two
    jobs waits with the reason shown and starts when the first has ended, both converge as usual (7
    iterations, −1159.95500608 Ry); with a limit of 32 MiB a job is ended with "does not fit into the limit".
  - **Limits:** displacement was exercised with the stand-in engine only, not with the real one; a displaced
    job was killed, so it starts the history of its mixer anew; the guess for a job that never ran can be
    wrong in both directions until its initialisation has finished (then its estimate decides, and it is put
    back if it does not fit); starts beside others are spaced by the initialisation of the job before; a waiting job is not overtaken by smaller ones behind it; resident memory is what is
    counted (not swap, not the page cache of the files); with no limit set a job alone is left to the
    machine; nothing is reserved for other programs beyond the floor.
- **Memory of the engine** (D-039). The cycle holds about half of what it held before 2026-12-25, with the
  same arithmetic: `lapw0` 42 instead of 80 bytes for each point of its Fourier mesh (the density kept real,
  two numbers a point instead of the whole result of the functional, meshes freed before the next is made);
  `lapw1` three matrices of the matrix size for a moment and two after it instead of five, and the
  eigenvectors written to `case.vector` k-point by k-point instead of all at the end; `lapw2` reads
  `case.vector` k-point by k-point instead of whole.
  - **Checked:** `case.clmsum` after the initialisation and one iteration is bit for bit that of the engine
    before the change, and `case.scf` the same but for its labels, on 9 calculations (Si, GaAs, Cr2O3 with
    44 k-points, B12 with RKmax 5, FeF2 with 400 k-points asked for, CaB6, Cd16Te15Sb, FeCl2, Te). Peaks
    before and after in MiB: Si 102 and 54, GaAs 139 and 72, Cr2O3 92 and 47, Cd16Te15Sb 1309 and 669,
    FeCl2 1065 and 537, Te 545 and 279. Tests: the solver with both matrices in one array gives bit for bit
    what it gave with two (1 test, real and complex, three orders); the vector file written k-point by
    k-point is the same bytes and is read back from the file as from memory (in the two tests of the
    complete `lapw1` for silicon).
  - **Limits:** compared with the engine before, not anew with the original (the tests against the original's
    files pass as before). The process must be started with `MALLOC_MMAP_THRESHOLD_` as a job is, else the
    allocator keeps freed arrays (next item). `lapw0` still holds the step function through the integrals;
    `lapw1` collects the text of `case.energy` and `case.output1` for all k-points.
- **Memory estimate** (`wienx estimate CASE`, module `estimate` of `wienx-workflow`; event `estimate` of
  `wienx calculate`; row "Memory expected" on the page of a job; D-038). From the files of the
  initialisation it counts what each program of the cycle allocates: `lapw0` 40 bytes for each point of its
  Fourier mesh; `lapw1` three matrices of the matrix size (the plane waves are counted for every k-point as
  `lapw1` lists them, plus the local orbitals) and the eigenvectors of one k-point; `lapw2` the eigenvectors
  of one k-point; the mixer its history. What is not counted array by array (tables of the spheres and of
  the plane waves, the program itself, 2 bytes a mesh point) are allowances fitted to measurements. The
  estimate is the largest of the four.
  - **Checked:** matrix size, mesh and complex flag against the reference calculations of the original
    for Si and GaAs (1 test: the matrix size equals the largest of the original `lapw1`, 184 and 203).
    `validation/validate_memory.py` on the example struct files of WIEN2k in three settings (8 k-points; 400
    k-points; RKmax 5 with 30 k-points), each a whole calculation with one iteration started as a job is:
    47 calculations compared, measured peaks 15 to 715 MiB, estimate over measurement **0.93 to 1.21**,
    median 1.03, 42 within 10 %. `lapw1` and `lapw2` run alone: where they hold 64 MiB or more (4 and 2
    runs, up to 577 MiB) 1.00 to 1.04 and 0.98 to 0.99. End-to-end: the estimate of a real silicon job is
    within 0.75 to 1.35 of its measured peak and shown on its page. After `TEMP` and the superposition of
    core densities were migrated, the 16 calculations refused for them were run the same way (Au slab of 23
    layers, CrB2, MoS2, Te; Fe4N, YBCO7, In2O3): 14 compared, peaks 15 to 537 MiB, **0.96 to 1.25** (YBCO7
    with one k-point), 11 within 10 %; `lapw1` alone at 64 MiB or more (6 runs) 0.93 to 1.25, `lapw2` alone
    (1 run) 1.13. One was over the time allowed (In2O3 with 400 k-points); Fe4N with one k-point is refused
    for the tetrahedron count, as the original `lapw2` refuses it (29.0 states instead of 30.5).
    **With several k-points at the same time (D-041)** the term of `lapw1` counts the matrices of all k-points
    it works on together and the term of `lapw2` the eigenvectors of all atoms it works on together; the
    allowances were fitted again on 108 measurements. Everything was measured again with 2 threads
    (`THREADS=2`, 3 calculations at a time, cap 2048 MiB): **61 calculations compared, peaks 15 to 1000 MiB,
    estimate over measurement 0.92 to 1.64, median 1.03, 48 within 10 %**; `lapw1` is now the largest program
    in 20 of them. 59 are inside the band the script accepts, which is now 0.75 to 1.5 (it was 0.75 to 1.35);
    the two outside are Fe2P (complex matrices of size 502, peaks 48 and 51 MiB), estimated 1.64 and 1.56 times
    too high, that is by about 30 MiB: the two k-points did not hold their matrices at the same moment. Nothing
    was estimated lower than 0.92 of what was measured. `lapw1` alone at 64 MiB or more (13 runs) 1.01 to 1.48,
    median 1.15; `lapw2` alone at 64 MiB or more (4 runs) 1.02 to 1.24. 11 were left out: Al2O3 (3, old struct
    format), ferrocene (3, estimated 8 to 19 GiB, above the cap), three longer than 900 s, and the two refusals
    of the tetrahedron count with one k-point (CoS2, Fe4N). Other thread counts were only spot-checked (FeF2,
    YBCO7, Cr2O3 with 6 threads and an earlier form of the formula: 1.02 to 1.13).
  - **Limits:** in 41 of the 47 calculations `lapw0` is the largest program, so the whole-calculation figure
    tests mostly its term; the terms of `lapw1` and `lapw2` are tested by the 6 runs alone named above and
    nowhere above 600 MiB. Where these programs hold little, their fixed allowances are off in both
    directions (0.69 to 2.4 below 30 MiB); where `lapw1` is taken as the largest on a small cell the
    estimate was up to 1.21. The allowances were fitted to the same structures (other settings), so the
    test is not independent of the fit; no structure outside the examples was measured. Not measured at
    all: calculations estimated above 1.5 GiB (ferrocene: 4 to 12 GiB), three that took longer than the test
    allows, 5 cases the engine refuses (Al2O3, whose struct file has the old format without labels: `init_lapw -b`
    of WIEN2k stops on it with the same message, "no atoms found"; two refusals of the tetrahedron count that the
    original shares), spin-polarized
    calculations (not migrated). The number of eigenvalues is assumed, within a third on Si and GaAs. The
    figures hold for the engine started as a job is (`MALLOC_MMAP_THRESHOLD_=1048576`): without it the
    allocator keeps the arrays of one program while the next runs (measured before the reduction: up to 1.5
    times the estimate). There is no estimate before the initialisation. Linux with glibc only.
- **Space group and conventional cell** (`wienx sgroup CASE [-tol T]`, crate `wienx-sgroup`): the program
  `sgroup` as `x sgroup` uses it. From a struct file it finds the true translations, the Bravais lattice
  (Niggli reduction, the 44 cases of International Tables), the operations, the point group and the space
  group with its standard axes and origin, divides the atoms into sets of equivalent atoms and writes the
  report `case.outputsgroup` and the struct file `case.struct_sgroup` (rhombohedral lattices in the primitive
  basis, centred monoclinic ones B-centred, as WIEN2k wants them).
  - Against the original (`validation/compare_sgroup.py`, 5435 struct files, see SCIENTIFIC_VALIDATION.md):
    **5103 cases with both files byte for byte identical** (1,478,336 lines), **331 refused by both with the
    same message**, 1 refused by WienX alone on purpose (below), none different otherwise. All 230 space
    groups occur; every structure generated from a space group is found as that group.
  - Other tolerances (`TOL=… compare_sgroup.py`, `-set-TOL` against `wienx sgroup -tol`): at 0.0001, 0.001
    and 0.01 every case is identical or refused by both (5089, 5089 and 4690 identical; 343, 332 and 557
    refused), none different.
  - **Deviation from the original** (D-032): operations found within the tolerance that are not a group
    (one rotation accepted, its square not) are refused. The original goes on with them as point group 1
    and reads past the table of that group (defect D-28); it then mostly stops with "space group not
    found" and in one case of the comparison writes P1 with two operations.
  - A larger tolerance alone does not make an inexact structure usable: `sgroup` names the group but keeps
    the positions as given, and `symmetry` then finds fewer operations than the file lists and the
    initialisation stops (tried: silicon with positions moved by 3e-5, tolerance 0.001: Fd-3m found, 12 of
    48 operations confirmed).
  - **Rounded positions made exact** (`wienx sgroup CASE -tol T -exact`, DECISIONS D-034; **not a step of
    WIEN2k**): the group is found with tolerance T, every atom is moved onto its site (mean of its images
    under the operations that keep it in place), the cell gets the shape of its lattice, and report and
    struct file are those of `sgroup` with its usual tolerance for that exact structure. In a calculation:
    `wienx calculate -exact T`, setting `symmetry_tolerance`, and in the dialog "positions are rounded to 4
    decimals" (T = 0.0002) or "to 3 decimals" (T = 0.002).
    Checked on structures whose exact form is known (`validation/validate_exact.py`): 1484 structures
    (examples of WIEN2k, test crystals, synthetic ones, one setting of each of the 230 space groups; as
    given and written atom by atom), each spoiled in three ways (positions rounded to 4 decimals; to 3
    decimals with the edges; moved at random by 3e-5): of 4452 cases **4222 recovered** with the lattice
    type, sets of atoms and space group of the exact structure (4 decimals: 1437 of 1484; 3 decimals:
    1397; random: 1388), **77 found as a subgroup** (correct, less symmetry), **153 refused**, **none
    wrong** (no case with more symmetry than the exact structure, no change larger than twice the
    tolerance). For every result the original `sgroup` finds the same lattice type, cell volume, group
    and sets and writes the file `wienx sgroup` writes; `setrmt` and `init` accept it wherever they accept
    the exact structure (2827 cases; in the others `nn` refuses both for spheres that cannot be placed),
    and there the neighbour distances agree with the exact structure within the damage done (largest
    difference 0.07 bohr for 3 decimals, 0.006 bohr for 4).
    Limits: about one case in thirty is refused, mostly because lattice and operations found with T
    contradict each other, and the answer then is to give better positions or another tolerance; a
    subgroup means a correct but more expensive calculation; the tolerance is the user's statement about
    the accuracy of the positions and is not found by the program.
  - The reference is the original built without optimisation; the optimised build of WIEN2k 24.1 with
    gcc 13 stops on every cubic structure (defect D-27 in docs/NUMERICAL_ALGORITHMS.md).
  - Not taken over: the generic input format of the program and its options `-prim`, `-noeq` (D-030).
    `wienx init` does not call it (as `init_lapw -b`, where it has no effect on the files).
- **Sphere radii** (`wienx setrmt CASE [-r %] [-orig] [-a ...]`, `wienx-init::radii`): the script
  `setrmt_lapw`, which reads the output of `nn` by columns, shares every bond out between its two atoms and
  gives all atoms of an element the smallest radius found.
  - Against `setrmt_lapw` (`validation/compare_setrmt.py`; the 162 structures of the init comparison, each
    with no option, `-r 3`, `-orig` and `-a`): **647 of 647 calls identical** (`case.struct_setrmt` byte for
    byte, 23,631 lines; the printed table; the `nn` output of the run inside).
  - As the first step of a calculation (`wienx calculate -setrmt`, setting `set_radii` of the API, choice
    "Sphere radii" in the dialog): the chain of radii and initialisation against `setrmt_lapw`, then
    `init_lapw -b` (`SETRMT=1 validation/compare_init.py`): **139 of 162 cases identical in all files**
    (18,652,331 lines), 19 stopped by both, 4 with the recorded defects of the original `symmetry`, none
    different otherwise.
  - **Struct file from a structure of the application** (`wienx-structure::wien2k::write_struct`, `wienx
    struct expand`): the cell as given, lattice `P` or `H`, each atom on its own, meshes as `cif2struct`
    chooses them; atoms numbered (`Si1`, `Si2`) or, with `-elements`, named by the element alone as `sgroup`
    needs them. Tested by reading the file back. Used for calculations from the structure of a project
    (above).
- Numerical backends chosen and tested: `wienx-faer`, `wienx-fft`, and `wienx-lapack` for cross-checks
  (DECISIONS D-014). New dependencies: faer, rustfft; `wienx-lapack` links the system's OpenBLAS.

- **Spin-orbit coupling, the programs** (2026-12-28; DECISIONS D-057): `wienx lapwso` and `wienx lapw2 -so`,
  from the command line. `lapwso` on the eigenvectors of the original's `lapw1` agrees with `x lapwso` in 186
  of 186 runs on 36 cases (eigenvalues to 1.1e-13 Ry, `case.scfso` byte for byte); `lapw2 -so` on the files of
  the original's `lapwso` in 164 of 164 runs (`case.scf2`, `case.weight` byte for byte). One defect of the
  original found (D-39). **Not done:** the cycle with spin-orbit coupling (`wienx scf -so`), its
  initialisation, the setting in the application; relativistic local orbitals, `-orb`, partial charges with
  spin-orbit coupling. A calculation with spin-orbit coupling can so far only be put together by hand from the
  single programs.

- **Structure Studio: vacuum, several atoms, layers** (2026-12-28; DECISIONS D-058): vacuum along each
  lattice vector with presets for slabs, wires and molecules; selection of several atoms by Ctrl+click,
  Shift+click, a box drawn in the view, by layer, all, inverted; a list of the layers along a, b or c; for the
  selection: delete (after a confirmation that names atoms and layers), duplicate, move by a vector, change
  element, hide, keep as a named group. Every change of the structure is one operation of the backend and one
  step of undo. Tested: unit tests of the operations (distances between the faces, positions in space to
  1e-12 Å), tests of the selection logic and of the page, and an end-to-end step on quartz in the real 3D
  view.

- **k-mesh by divisions** (2026-12-28; DECISIONS D-059): fields Kx, Ky, Kz, the position of the mesh and
  presets by dimensionality in the dialog of a new calculation; "Count k-points" asks the engine for the
  k-points of the whole zone and of the irreducible wedge before anything runs (`wienx kmesh`,
  `POST /jobs/kmesh`). Tested: options of the engine from the settings, the command on silicon (8 × 8 × 8: 512
  and 29 k-points; unequal divisions refused), the dialog, and end to end with the real engine. The meshes
  themselves are those of `wienx kgen`, compared with the original for divisions before.
- **Volume optimization and equation of state** (2026-12-28; DECISIONS D-060): the kind "Volume
  optimization" of a new calculation (range, number of volumes, order of the Birch-Murnaghan form,
  refinements, tolerance, reduction of the sphere radii); the engine runs the series as one job
  (`wienx calculate -volumes`), fits the equation of state and ends at the volume of its minimum; the page of
  the job shows energy against volume with the fitted curve, V0, E0, B0, B0', the lattice parameters at V0,
  the quality of the fit, the table of the volumes, and exports them. Also `wienx optimize` (struct files of
  `x optimize`, choice 1) and `wienx eosfit`. Validated against WIEN2k (`validation/compare_optimize.py`):
  struct files byte for byte, the fit in every printed digit, a whole series for silicon to 3e-8 Ry. Limits:
  volume at constant a:b:c only; not for antiferromagnets with an operation
  between the spins; every volume starts from the atoms (no extrapolation of the density); one material
  (silicon) compared as a whole series.
- **Forces and optimization of atomic positions** (2026-12-28; DECISIONS D-061; stage D of
  docs/ENHANCEMENT_PLAN.md).
  - *Forces.* `wienx lapw2` in mode `FOR` computes the valence part (`:FVA`, `:FSU`), `wienx mixer` adds
    the parts and prints `:FOR`, `:FGL`, `:FCHECK` as total forces; `wienx scf -fc` tests the forces as
    `run_lapw -fc` does and switches `case.in2` to `FOR`. Validated (`validation/compare_forces.py`, 14
    cases: tilted and triclinic cells, 8 without inversion, 3 spin-polarized): 68 lines `:FVA`/`:FSU` on
    the eigenvectors of the original within 4.4e-13 of the largest component, with WienX's own `lapw1`
    within 2.0e-11, all other lines of `case.scf2` byte for byte; 56 mixer lines within two units of the
    last digit. Whole cycle (`validation/compare_relax.py`): `wienx scf -fc` and `run_lapw -fc` take the
    same 13 iterations to the same energy and forces (1e-9 mRy/bohr); the force equals the energy
    difference of two displaced cells to 6e-4, with a sum of forces over the cell of 0.19 mRy/bohr at
    this basis size (the original has the same numbers).
  - *Positions.* `wienx calculate -positions bfgs|lbfgs|cg` with `-fmax`, `-steps`, `-maxstep`, `-fix`,
    `-fixz`: an optimizer of WienX's own in the symmetry-allowed coordinates (WIEN2k's MSR1a inside the
    mixer and `min_lapw` are not migrated). Kinds "Atomic position optimization" and "Volume optimization
    with the positions optimized at every volume" of a new calculation; threshold in eV/Å, independent of
    the energy and charge limits; page "Position optimization" of a job with the force of every
    geometry on a logarithmic scale, the table of geometries, the last positions and a CSV export; the
    iteration table shows the forces and marks partial ones. Tested: displaced SiGe relaxes to the
    zincblende bond with all three methods (4, 4 and 5 geometries, energies within 1.2e-7 Ry), with a
    fixed atom, after an interruption (continues behind the finished geometries onto the same path), and
    inside a series of volumes; unit tests of the optimizers, of the symmetry of the steps and of the
    struct file; CLI, job manager, API and interface tests.
  - *Limits.* One material was optimized; no comparison of a whole optimization with `min_lapw` (a
    different method; only the forces and the minimum can be compared). No forces with spin-orbit
    coupling, a fixed spin moment or an operation between the spins. The cell shape is not relaxed. Every
    geometry starts from superposed atomic densities (no extrapolation), so a geometry costs a whole
    cycle. The whole crystal may drift by the small sum of the forces. At every volume of a series the
    optimization starts from the positions given, not from those of the volume before.

- **Hubbard U (LDA+U)** (2026-12-28; DECISIONS D-062; stage E of docs/ENHANCEMENT_PLAN.md).
  - *Programs.* `wienx orb -up|-dn` (the orbital potential `case.vorb*` and its energy `:EORB` from U, J and
    the density matrices; double counting AMF, FLL, HMF), `wienx lapw1 -orb` (the potential in the
    Hamiltonian), `wienx lapw2 -orb` (the density matrices of the shells of `case.indm`, symmetrized,
    `case.dmat*`), `wienx mixer -orb` (density matrices mixed with the density, `PRATT` and `MSR1`; `:EORB`
    in the total energy), `wienx scf -orb` (the iteration of `runsp_lapw -orb`; the first one without `orb`).
  - *In a calculation.* `wienx calculate -hubbard 'Ni:d:8.0:0.95;2:f:6.0' [-dc fll|amf|hmf]`: shells by element
    or inequivalent atom, U and J in eV; writes `case.inorb`, `case.indm`, `case.indmc` after the
    initialisation, records an event `hubbard` with the shells in eV and Ry, runs the cycle with `-orb` and
    band structure and densities of states with the potential. Setting `hubbard` of a new calculation, the
    section "Hubbard U (LDA+U)" of the dialog (shell by shell, no value filled in), the settings on the page of
    the job. A calculation that is continued or post-processed keeps them.
  - *Evidence* (`validation/compare_orb.py`, run on 2026-12-28, six cases: fcc Ni with FLL and with AMF,
    antiferromagnetic NiO with two Ni atoms, zincblende MnS without inversion with HMF, hcp Co with two
    equivalent atoms, GdN with U on 4f; four iterations of `runsp_lapw -orb` of WIEN2k 24.1 each): `orb` on the
    original's density matrices, 72 files `case.vorb*` and `case.scforb*` byte for byte; `lapw1 -orb` on the
    original's potentials, eigenvalues within 6e-14 Ry (GdN spin down 1.2e-9 Ry, see the limits); `lapw2 -orb`,
    48 files of density matrices within 1e-13; the mixer on the original's files, mixed density matrices
    within 1e-14, densities within 1e-12 relative, `:ENE` as printed, 350 to 470 lines of `case.scfm` per case
    equal; the whole cycle from the same start, four iterations: `:ENE`, `:DIS`, `:EORB`, `:MMTOT`, `:FER`
    equal as printed in all six cases, the last density matrices within 3e-10. Tests: 1 CLI test on the
    golden files of Ni (`validation/golden/hubbard_ni`), unit tests of the crates, the API and the dialog.
  - *Gates* (2026-12-28): 448 Rust tests, 86 frontend tests, 23 end-to-end steps (one of them this
    calculation of nickel through the dialog, its first four energies those of the original), all passed.
  - *Forces with U* (2026-12-28; D-064). `lapw2 -orb` in mode `FOR` adds the term of the orbital potential to
    the valence force (`forb` of `fomai1.f`, read from `case.vorbup/dn`), so `scf -orb -fc`, `-hubbard` with
    `-fc` and with `-positions` work, and the dialog offers Hubbard U with an optimization of the positions.
    Evidence (`compare_orb.py`, parts `forces` and `difference`, three made-up cells in which the atom with U
    has a free coordinate: a polar NiO cell, wurtzite CoO with two equivalent Co atoms and AMF, a polar GdN
    cell with U on 4f): `runsp_lapw -orb -ec 0.00001 -fc 0.5` of WIEN2k 24.1 and `wienx scf` from the same
    start take the same 21, 15 and 18 iterations, the last energy is equal as printed (within 2e-8 Ry), the
    total forces agree within 1.4e-8, 4.1e-8 and 2.5e-6 mRy/bohr, where the term of the orbital potential
    itself is 1.3, 6.0 and 8.9 mRy/bohr. On the way the energies of GdN differ by up to 9e-7 Ry (2.6e-6 Ry in
    an earlier run) in the iterations in which the energy still changes by 0.03 Ry, and come together again;
    the cause was not looked for further (the eigenvalues of GdN agree only to 1.2e-9 Ry, see above). Force
    against the slope of the total energy, in WienX alone: in these small metallic cells the two differ by
    0.4 to 0.6 mRy/bohr already without U (the forces on the two kinds of atoms do not cancel either, by 0.2
    to 0.3), and U changes that difference by 0.01 (CoO) and 0.02 mRy/bohr (GdN); the NiO cell was left out,
    its difference without U moves by 1 mRy/bohr with the size of the basis. So the check shows that U adds
    no inconsistency above 0.02 mRy/bohr; it is not a test of the absolute accuracy of the forces. A position
    optimization of the CoO cell with U through `wienx calculate -hubbard … -positions bfgs` ends in three
    geometries, largest force 29.3 → 3.1 → 0.5 mRy/bohr, energy falling by 3.7 mRy. Test: 1 CLI test on
    golden files of the NiO cell (`validation/golden/hubbard_forces_nio`, about a minute).
    Refused: forces with U on a shell that has a local orbital of the second kind in `case.in1`. The terms are
    written as in the original, but in three attempts (a d orbital added to Ni by hand, U on Ga 3d in a
    polar cell and in wurtzite GaN) WIEN2k itself stopped in the second iteration with ghost bands (QTL-B),
    and WienX at the same place, so there is nothing to compare with.
    Gates (2026-12-28): 459 Rust tests, 94 frontend tests, 24 end-to-end steps, all passed.
  - *Limits.* d and f shells only (for p the original reads a number it never set). Not with spin-orbit coupling, a fixed spin moment, an operation between the spins, or
    without spin polarization. A high-derivative local orbital on the shell with U is refused (as the
    original), so precision 2 and 3 of the initialisation end with that message for such atoms. Not compared
    with the original: a shell with a local orbital of the second kind (LO), where WienX follows the
    weight `1 + overlap` of the original; `nmod` 2 and 3 are not available. For GdN spin down
    `lapw1` differs from the original by up to 1.2e-9 Ry in the eigenvalues, with and without the orbital
    potential. That is the rounding noise of this basis, not a difference of method: the original itself
    gives eigenvalues 3.0e-10 Ry apart with 1 and with 4 threads on the same files (measured on
    2026-12-28). The cycle agrees as printed.

- **Phonons (finite displacements, Phonopy)** (2026-12-28; DECISIONS D-063; stage F of docs/ENHANCEMENT_PLAN.md).
  - *What runs.* `wienx calculate -phonons N1,N2,N3 [-displacement Å] [-qmesh M1,M2,M3] [-tmax K]`: the unit
    cell is initialised, Phonopy (an external program, found by `wienx phonopy`) names the displaced supercells,
    each is written as a struct file with its equivalent atoms, initialised with a k-mesh thinned by the number
    of cells and converged with forces; the forces on all atoms go to Phonopy in its axes and units, and its
    results come back as `case.phonons.json`: dispersion on the usual path of the lattice, density of states,
    free energy, entropy and heat capacity, the modes at the zone centre with their representations and whether
    symmetry allows them in an infrared or Raman spectrum. `FORCE_SETS`, `phonopy_disp.yaml` and
    `phonopy_params.yaml` stay with the job for Phonopy itself. A calculation that is continued calculates only
    the displaced cells that had not finished.
  - *In the application.* Kind "Phonons" of a new calculation: whether Phonopy is there (asked of the engine,
    with its version or how to install it), supercell with presets, displacement, q-mesh, highest temperature,
    reduction of the sphere radii; refused with what it does not go with. The page of the job: the displaced
    cells as they are calculated (atom moved, space group left, energy, largest force), then the tab "Phonons"
    with dispersion, density of states, thermal properties, the table of modes at the zone centre, frequencies
    in THz, cm⁻¹ or meV, three CSV files. Imaginary frequencies raise a warning that names the instability and
    marks the thermal properties as no result.
  - *Evidence* (`validation/compare_phonons.py`, run on 2026-12-28). Silicon, cubic cell of 8 atoms, one
    displaced cell: `init_lapw` and `run_lapw -ec 0.00001 -fc 0.1` of WIEN2k 24.1 on WienX's displaced struct
    file give the same 13 iterations, energies within one unit of the last digit printed (the original rounds
    the displaced coordinate to 8 digits), the last energy as printed and the total forces of the 5
    inequivalent atoms within 1e-6 mRy/bohr; the forces on all 8 atoms equal those that Phonopy's own WIEN2k
    interface makes from the same `case.scf` within 1.3e-8 eV/Å (largest force 0.138); the optical mode at the
    zone centre is 15.450 THz (measured 15.53), named T2g and Raman-allowed, the acoustic modes vanish to
    2e-7 THz. Magnesium (hcp, lattice H, supercell 2,2,1 of 8 atoms, broadening 0.008 Ry): one displaced
    cell without symmetry; the forces given to Phonopy are those of a separate cycle on the cell with every
    atom on its own, read in its local Cartesian axes, to 1e-17 eV/Å (a test of axes and order, not of the
    cycle); highest frequency 7.90 THz. GeTe (lattice R, a made-up polar structure that is not at its minimum,
    supercell 2,2,2 of 16 atoms written as lattice R): 4 displaced cells of 12 inequivalent atoms each; the
    forces carried to the equivalent atoms cancel across the polar axis to 1.2e-5 eV/Å (largest force 0.16;
    along the axis 2.3e-3 remain in every cell, the error of the forces themselves); modes at the zone centre
    E and A1, both allowed in infrared and Raman as the group 3m requires; the structure shows imaginary
    frequencies (-0.47 THz), which the result marks. A cycle without symmetry could not be made for it (see
    limits).
    Tests: 3 CLI tests (one the silicon calculation against golden files of the original,
    `validation/golden/phonons_si`, and its continuation), unit tests of the workflow, the job record, the
    settings of the API, 4 tests of dialog and page, 4 of the helpers.
  - *Gates* (2026-12-28): 458 Rust tests, 94 frontend tests, 24 end-to-end steps (one of them this
    calculation of silicon through the dialog with the real engine and Phonopy), all passed.
  - *Phonons with Hubbard U* (2026-12-28; D-065). `-phonons` with `-hubbard`: after the initialisation of
    every displaced supercell the shells of the elements named are written for its inequivalent atoms
    (`case.inorb`, `case.indm`, kept as `case_displacement_NNN.inorb/.indm`; an event `hubbard` with the
    number of the displacement), density matrices and orbital potentials of the cell before are removed, and
    the cycle runs with `-orb -fc`. Shells named by the number of an atom are refused with phonons (engine,
    API, dialog): the inequivalent atoms of a displaced supercell are other ones. Evidence
    (`compare_phonons.py nio`): ferromagnetic rocksalt NiO, a = 7.90 bohr, U = 0.50 Ry and J = 0.07 Ry on Ni d
    (FLL), conventional cell as supercell (8 atoms, 2 displacements, 3 inequivalent Ni atoms in the first
    displaced cell, all with the potential); `init_lapw -b -sp` and `runsp_lapw -orb -ec 0.00001 -fc 0.1` of
    WIEN2k 24.1 on the first displaced struct file with the same `case.inorb`: 19 iterations in both,
    energies within 2e-8 Ry, forces of the 6 inequivalent atoms within 2.4e-6 mRy/bohr (largest 4.35).
    Zone centre: acoustic modes within 9e-5 THz, the optical mode T1u at 11.29 THz, infrared-allowed; no
    imaginary modes. This number is for the ferromagnetic state without LO-TO splitting and was not compared
    with a measurement. Only the forces are checked against the original; with a supercell of one
    conventional cell the dispersion away from the zone centre is not converged.
    Gates (2026-12-28): 459 Rust tests, 94 frontend tests, 24 end-to-end steps, all passed.
  - *Born effective charges and LO-TO splitting* (2026-12-28; D-066). `-phonons … -born K1,K2,K3
    [-epsilon E]`: after the supercells with forces, the cell of the struct file with every independent atom
    moved forth and back (named by Phonopy with the symmetry of each site) is initialised and converged, the
    states of a K1 x K2 x K3 mesh over the whole zone are calculated, and WienX makes the Berry phases of the
    occupied bands from the overlaps between neighbouring k-points (`wienx w2w`, `wienx berry`: the formulation
    of wien2wannier and the procedure of BerryPI, written anew; neither program runs). The change of the
    polarization between forth and back gives the tensor of the atom, symmetry those of the others; they are
    written to `case.phonons.json` with their mean over the atoms (acoustic sum rule) and shown in a table. The
    dielectric tensor of the electrons is not calculated: only if the user gives it does Phonopy add the
    dipole-dipole part, and the page then lists the zone-centre frequencies for each direction of approach. A
    metal is refused. Evidence (`compare_berry.py`, all parts agree): GaAs, on the files of WIEN2k 24.1:
    37 632 overlaps against `w2w` within 1.3e-6 (median 8e-10; the largest are not explained, D-066), Berry
    phases against BerryPI within 5e-7 rad (the digits it prints) for the crystal, for As moved, and for the
    same run with two spins; polarization up to quanta within 7e-7 C/m2. Wurtzite ZnO (lattice H): phases
    within 9e-7 rad. Four displaced 8-atom cells of GaAs: phases within 4e-9 rad on the files of WIEN2k;
    charges from cycles of WienX and from BerryPI after cycles of WIEN2k on the same cells agree to the four digits printed (2.1154 and -2.1152). The whole calculation: GaAs Z*(Ga) = 2.115, Z*(As) = -2.115, mean
    over the atoms 1e-4 (measured about 2.2); with ε∞ = 10.9 given, transverse 8.21 and longitudinal 8.87 THz
    in a cell of 8 atoms (measured 8.02 and 8.55). ZnO Z*(Zn) = 2.122 across and 2.176 along the axis,
    Z*(O) = -2.108 and -2.176, mean 0.007. A golden test runs the chain on GaAs with As moved against BerryPI
    after a cycle of WIEN2k (phases within 1e-4 rad at a charge convergence of 1e-4).
    Gates (2026-12-28): 470 Rust tests, 96 frontend tests, 24 end-to-end steps, all passed.
  - *Infrared intensities* (2026-12-29; D-067). With `-born`, the modes at the zone centre get their infrared
    intensity from the Born charges and the eigenvectors of the transverse modes: the dipole per unit of the
    normal coordinate, squared and summed over the modes of one frequency (e²/amu), with the split by the
    direction of the field. `case.phonons.json` holds them in `gamma.infrared` and `intensities.infrared` is
    true; the page has a table of lines. With `-epsilon` the static dielectric tensor is given as well (what
    the vibrations add to the given one). Evidence (`compare_berry.py infrared`, all agree, on the jobs of the
    parts born and zno): the strengths of all modes add up to `Σ Z* Z*^T/M` within 1e-15; GaAs: the three
    transverse modes 0.3716896 against `3 Z*²/μ` = 0.3716898 e²/amu; ZnO: E2 and B1, which symmetry forbids,
    at most 1e-29, A1 (11.04 THz) 0.737 and E1 (12.02 THz) 1.392 e²/amu; the static dielectric constant over
    the given one equals the squared ratio of Phonopy's longitudinal and transverse frequencies
    (Lyddane-Sachs-Teller) to 1e-5: GaAs 12.70 with 10.9 given (measured 12.9), ZnO 8.18 across and 9.37 along
    the axis with 3.70 and 3.75 given (measured 7.8 and 8.75). No other program was run for this: the checks
    are identities, and Phonopy's dipole-dipole term as a second way to the same charges and eigenvectors.
    Gates (2026-12-29): 470 Rust tests, 96 frontend tests, 24 end-to-end steps, all passed.
  - *Optics chain and the dielectric tensor of the electrons* (2026-12-29; D-068). `wienx optic`, `joint`, `kram`
    are the three programs of WIEN2k for optical properties: momentum matrix elements, the imaginary part of the
    dielectric function by the tetrahedron method (also for a metal), the real part by Kramers-Kronig with
    conductivity, absorption, loss function, refraction, reflectivity, sum rules. `wienx epsilon` makes from a
    converged insulator the dielectric tensor at zero frequency on a dense k-mesh, and a phonon calculation can ask
    for it (`-epsilon calculated -epsilon-k N [-epsilon-de E]`; in the dialog "Calculated from the bands" with the
    number of k-points, for which nothing is assumed) instead of a given value: one more cell, the unit cell as it
    is, then the LO-TO splitting and the static dielectric constant use the calculated tensor. The page names the
    approximation where the value appears: independent particles in the bands of the functional, no local fields,
    no excitons, the gap of the bands. Evidence (`compare_optic.py`, 39 of 39 checks agree, GaAs, ZnO, Si, Ni with
    two spins, on the files of the original): matrix elements within 1e-5 with `-as-wien2k`, `case.joint` within
    8e-8 of its largest value, the seven files of `kram` digit for digit, `joint` of the original reads the file of
    WienX; `wienx epsilon` equals the chain of the three programs without broadening within 8e-5 (GaAs 12.868,
    ZnO 4.559 and 4.514, Si 12.495 on the small meshes of the test). Two defects of the original's `optic` were
    found (D-40: terms between a local orbital and the angular momentum below it are lost; D-41: a table reused
    across k-points with an unfilled margin); WienX has the terms, which makes the momentum Hermitian to 1e-5 where
    the original is at 3e-3 (GaAs), and changes the dielectric function below 13.6 eV by 3e-3 (GaAs) or less.
    In a phonon calculation: GaAs 13.04 (3000 k-points; 13.8 with 30000; measured 10.9), longitudinal mode 8.76 THz
    beside the transverse 8.21; ZnO 4.73 and 4.74 (1000 k-points; measured 3.70 and 3.75). A golden test runs
    `optic`, `joint`, `kram` and `epsilon` on the files of the original for silicon.
    Gates (2026-12-29): 488 Rust tests, 97 frontend tests, 24 end-to-end steps, all passed.
  - *Optical spectra in the application* (2026-12-29; D-069). A new calculation, or one that has converged (the
    button "Bands, densities of states, optical spectra" of its page), can be asked for optical spectra: the number
    of k-points of their mesh (required, nothing is assumed), the limit of the states (default 4 Ry above the Fermi
    energy), the Lorentzian broadening (default 0.1 eV) and a shift of the transitions (scissors operator, not for
    a metal). The engine (`wienx optics`, `calculate -optics`) makes them on a dense k-mesh of their own and puts
    the files of the mesh of the cycle back; the tab "Optical spectra" draws what it wrote: imaginary and real part
    of the dielectric function, conductivity, absorption, loss function, refractive index, extinction coefficient
    and reflectivity, one curve per component that symmetry leaves different (xx = yy and zz for a hexagonal
    crystal), off-diagonal components where they are not zero. Below the plot: the gap on that mesh, the static
    dielectric constant (insulator without shift), what the sum rule counts. The caption names the k-points, the
    range in which the spectra are complete, the broadening, the shift and the approximation; for a metal a note
    says that only the transitions between the bands are there and that the Drude term is missing. `case.joint`
    and the seven files of `kram` are among the files of the job. Evidence: `compare_optic.py`, 43 of 43 checks
    agree; check (g) compares the spectra with the chain of the separate programs on GaAs, ZnO, Si and Ni (two
    spins, metal): `case.joint` within 4e-6, the dielectric function within 6e-5 (the rounding of the energies in
    `case.joint`, which `wienx optics` does not go through; shown by writing them in full). A golden test on
    silicon; an end-to-end step asks the silicon job for spectra through the dialog and the iron job (metal, two
    spins) through the API, and checks the refusal of a shift for the metal.
    A test of the phonon file raced with another over one scratch directory (seen once in the gate): each now has
    its own. Gates (2026-12-29): 490 Rust tests, 99 frontend tests, 25 end-to-end steps, all passed.
  - *Plasma frequency and Drude term* (2026-12-29; D-070). For a metal the optical spectra now come with the
    plasma frequency of the electrons at the Fermi energy along x, y and z, calculated as `joint` of WIEN2k does
    with switch 6 (the spins added), and shown below the plot. With a damping of the Drude term (a field of both
    dialogs, `-drude D`; not calculated, no default) the Drude term is added to every curve, the page says that
    the damping was given, and the metal reflects at low energy as it should (nickel 0.98 instead of 0.52 at
    14 meV). On the command line `wienx joint` knows switch 6 and 7 of `case.injoint` and `wienx kram` the Drude
    term of `case.inkram`. Evidence: `compare_optic.py`, 76 of 76 checks agree, aluminium added as a fifth case
    and hcp magnesium as a sixth (two plasma frequencies, across and along the axis: 6.4848 and 5.3146 eV on the
    original's files with 500 k-points, the same in both programs);
    against the original on Ni and Al the plasma frequency to its four printed decimals (5.3216 and 4.6171 eV for
    the spins of Ni, 11.6316 eV for Al on 500 k-points) and the seven files of `kram` digit for digit. Two more
    defects of the original were found and are not repeated: D-42, the conductivity of `case.sigma_intra` in eV
    is too large by 185; D-43, with broadening the absorption coefficient of `kram` lacks the Drude term. A golden
    test on nickel; the end-to-end step asks iron for the Drude term and silicon in vain.
    Gates (2026-12-29): 492 Rust tests, 99 frontend tests, 25 end-to-end steps, all passed.
  - *Finer mesh of the plasma frequency* (2026-12-29; D-071). The plasma frequency of a metal no longer waits
    for a huge number of k-points. `wienx optics` sums it on a mesh of its own, finer along each reciprocal
    vector until its points are within 0.015 bohr⁻¹ (`-refine M` gives the factor, `-refine 1` leaves the mesh as
    it is), whose bands and momenta come from the momentum matrix elements of the nearest k-point (k·p), with
    what the states left out do fitted to the eigenvalues of the neighbouring k-points. The Fermi energy is found
    anew on that mesh. States that are degenerate at a k-point share the trace of the squared momentum. The page
    shows the mesh and how well the bands of k·p meet the neighbouring k-points, and says so when more k-points
    are needed (above 2 mRy root mean square). Results, k-points asked for → plasma frequency:
    magnesium (across / along the axis) 500 → 7.50 / 8.20 eV in 10 s, 1000 → 7.52 / 8.19, 3000 → 7.49 / 8.20; on
    the k-points themselves 6.5 / 5.3, 5.9 / 5.9, 6.3 / 7.2, and 7.42 / 8.16 with 100000 in 166 s, still rising.
    Aluminium 300 → 12.35 (flagged: 6 mRy), 1000 → 12.47, 5000 → 12.47; on the k-points themselves 10.35, 11.75,
    and 12.36 with 30000 (measured 12.5 ± 0.3, a published FLAPW calculation 12.6). Nickel 500 → 6.91,
    3000 → 6.93; on the k-points themselves 7.05, 6.78, and 6.90 with 400000 in 172 s.
    Evidence: check (k) of `compare_optic.py` — k·p from 1000 (Ni: 500) k-points on a mesh three times finer
    against `lapw1`, `lapw2 -fermi`, `optic` and `joint` on that mesh: Mg 7.456 / 7.988 against 7.449 / 7.987 eV,
    Fermi energy within 2e-6 Ry; Al 12.486 against 12.494, 2e-5 Ry; Ni 6.971 against 6.894 (1.1 per cent),
    2e-4 Ry. Four unit tests of the k·p routine, a golden test on aluminium, the end-to-end step on iron.
    Gates (2026-12-29): 498 Rust tests, 99 frontend tests, 25 end-to-end steps, all passed.
  - *Finer mesh of the transitions* (2026-12-29; D-072). The transitions between the bands can be summed on a
    finer mesh too: `wienx optics -finer M`, `wienx epsilon -finer M`, the field "Finer mesh of the transitions"
    of both dialogs (setting `optics_finer`, 2 to 15; nothing is refined unless asked). All states of a k-point,
    1 Ry more than asked for, give the bands and the matrix elements at the points of the finer mesh around it
    (k·p, with the fit of D-071 to all bands at the neighbouring k-points); the Fermi energy and the occupations
    are those of the finer mesh. The page names the mesh, shows how far the bands of k·p miss the eigenvalues of
    the neighbouring k-points and warns above 7 mRy (root mean square). Results: silicon, static constant, 1000
    k-points 12.49; with `-finer 3` 13.325 in 6 s against 13.331 from 27000 k-points in 21 s; with `-finer 5`
    13.458 in 11 s against 13.465 from 125000 in 86 s. Magnesium, spectra: 35 s against 55 s on 23328 k-points.
    Evidence: check (l) of `compare_optic.py`, k·p three times finer against `kgen -div`, `lapw1`, `lapw2 -fermi`,
    `optic`, `joint` and `kram` on that mesh; largest difference of the dielectric function, of the largest value
    of its curve (in brackets: summed on the k-points themselves): Si 1.6e-3 (0.29), GaAs 1.2e-3 (0.24), ZnO from
    300 k-points 1.3e-2 (0.19), Al 8.1e-3 (0.57), Mg 1.4e-2 (0.63), Ni from 500 k-points 6.8e-2 (0.57; flagged:
    18 mRy); static constants Si 13.325 / 13.322, GaAs 13.765 / 13.745, ZnO 4.874, 4.917 / 4.893, 4.933; Fermi
    energies of the metals within 3e-5 Ry. A unit test of the sum over the states, a golden test on silicon
    (`epsilon -finer 3` from 200 k-points: 12.878 against 12.889 on 15 × 15 × 15), tests of the setting and the
    page, an end-to-end step on silicon. `joint` itself became faster with identical files (D-072, item 7).
    Gates (2026-12-29): 499 Rust tests, 99 frontend tests, 25 end-to-end steps, all passed; 85 of 85 checks of
    `compare_optic.py` agree.
  - *Limits of the finer mesh of the transitions.* An approximation whose size depends on the crystal: parts in a
    thousand for silicon and GaAs, one per cent for ZnO, aluminium and magnesium, several per cent for nickel
    (d bands; the result says so). Coarse starting meshes are the weak point (five k-points along a reciprocal
    vector for silicon: 9 mRy, flagged). The fit is one number per state, the same in every direction. No factor
    is chosen automatically and the application does not test the convergence. Memory: the products of all pairs
    of bands at every irreducible point of the finer mesh (refused beyond 2 GB). Not timed on a large cell, where
    `lapw1` costs most and k·p should gain most. Not with spin-orbit coupling. Not for the Born charges or the
    dielectric tensor of a phonon calculation (they use the k-points themselves).
  - *Raman activities* (2026-12-29; D-073). `-phonons … -raman N [-raman-de E] [-raman-finer M]`, with or
    without `-born`: in the displaced unit cells that Phonopy names (every independent atom forth and back) the
    dielectric tensor of the electrons is made as `wienx epsilon` makes it, with N k-points, the states up to E
    above the Fermi energy and, if asked, the transitions on a mesh M times finer by k·p (D-072). Its
    derivative by the position of every atom follows by least squares over the operations of the site and by
    the operations of the space group, as the derivative of the polarizability of the cell (Å²); the helper
    makes the Raman tensor of every mode at the zone centre, the activity `45 a² + 7 γ²` of a powder
    (Å⁴/amu), the depolarization ratio and the squares of the elements, per line of degenerate modes.
    `case.phonons.json` carries `raman` (the derivatives and how they were made) and `gamma.raman`;
    `intensities.raman` says whether they are there. A continued job reads the tensors of finished cells back.
    In the application: "Raman activities" in the dialog of a phonon calculation with the three numbers (no
    k-points are assumed, the reason is given), the table "Raman activities of the modes at the zone centre"
    on the page of the phonons with what it rests on, and a warning if k·p did not meet the neighbouring
    k-points.
    Evidence (`validation/compare_raman.py`, run on 2026-12-29, 8 of 8 checks of the parts `si` and `flow`
    agree). No program of WIEN2k makes Raman activities; compared with WIEN2k 24.1 is what they are made of:
    silicon, one atom of two moved by 0.01 Å along z, 1000 k-points — its own cycle, `lapw1`, `lapw2 -fermi`,
    `optic`, `joint`, `kram` give Re ε_xy = 0.20357 at the lowest energy, WienX with its own cycle 0.20359
    (xx 12.46080 and 12.46099, zz 12.52670 and 12.52813). Convergence of that element, as the Raman
    polarizability Ω dχ_xy/du_z: 65.0 Å² with 1000 k-points, 28.6 with 8000, 22.35 with 27000, 20.65 with
    64000 (20.7 with 125000 and 21.1 with 216000, by hand); by k·p 23.25 (1000, 3 times finer), 21.6 (1000, 5
    times) and 21.26 (8000, 3 times: the mesh of 216000). Measured: 23 ± 4 Å². Through the workflow in the
    cell of eight atoms (`-raman 512 -raman-de 3 -raman-finer 5`): only the three modes T2g at 15.433 THz
    have an activity, their tensors have the elements xy, xz and yz alone and all the same, depolarization
    ratio 3/4, activity = 126 d²/M to all digits with the one number d = 20.38 Å² of the derivative, of one
    sign on one sublattice and the other on the other (sum over the atoms 9e-16); the same number by hand
    from the two tensors in the events; `-continue` starts nothing again. 20.38 against 21.26 from the other
    cell and the other route: 4 per cent. Part `zno` (3 of 3 checks; wurtzite ZnO, `-born 4,4,3 -raman 300
    -raman-de 3 -raman-finer 3`, four displaced cells that serve the charges and the activities): the two
    modes B1 have no activity, A1 has xx = yy and zz alone, E1 xz and yz alone and equal, E2 xx = yy = xy
    alone, as the representations require (activities 3.3 and 5.6 Å⁴/amu for E2, 5.5 for A1, 1.2 for E1,
    depolarization 0.75 for E1 and E2 and 0.010 for A1); the mean of the derivatives over the atoms is 3.7
    per cent of the largest, which is what these k-points are worth; the Born charges are those without
    `-raman` (2.124 and 2.177). These numbers of ZnO are not compared with a measurement. Also a unit test of the least squares, a test of the engine
    (silicon, 30 k-points: shapes and identities) and of the options, tests of the API and the pages, the
    end-to-end step on silicon (which asks for the activities through the dialog and reads the table).
    Gates (2026-12-29): 500 Rust tests, 99 frontend tests, 25 end-to-end steps, all passed (the end-to-end
    steps in a run of their own after two corrections of their script; the sources were those of the gate).
  - *Sphere radii by hand and X nn in a new calculation* (2026-12-30; D-076). The dialog has a section
    "RMT / X nn Parameters" before the choice of the symmetry: the inequivalent atoms as the engine lists them
    for the structure and symmetry chosen (atom/site, atomic number, radius, unit, the radius of setrmt,
    status), a radius by hand for each, one radius for all sites of an element or each site on its own,
    "Restore automatic values"; nn with a factor of the user's ("Run X nn"), the neighbours, distances,
    coordination and overlapping pairs it finds, and its output file ("View X nn output"); "Accept RMT
    settings and continue". nn sets no radius and nothing typed is changed: overlapping spheres are refused
    by the dialog and by the engine. Engine: `wienx spheres` (the preview), `-rmt ATOM:ELEMENT:RADIUS,...`
    and `-nn F` in `wienx init` and `wienx calculate`; API: `settings.radii`, `settings.nn_factor`,
    `POST /jobs/spheres`. The radii are written once, before the symmetry is set up, and stay in the struct
    file through the cycle, every volume, every geometry and the displaced cells of phonons.
    Evidence: `validation/compare_spheres.py` against nn of WIEN2k 24.1 (581 of 581 checks on 11 structures:
    radii written to the atoms named, `case.outputnn` line by line, neighbours, distances, overlaps); tests of
    the engine (`apps/wienx-cli/tests/spheres.rs`: the preview on SiGe, refusals, a series of four volumes of
    silicon in which every struct file keeps the radius given), of the options (API) and of the dialog
    (`App.test.tsx`, `lib/spheres.test.ts`), and an end-to-end step in which the real engine lists the atoms
    of silicon, nn refuses spheres of 2.3 bohr, and a calculation with 2.0 bohr converges and shows its
    radius. Limits: the radii are kept with the calculation and loaded again through "New calculation
    with these settings" (D-077), not as a named preset; a series of volumes needs radii that fit its smallest volume; the
    coordination number counts neighbours within 5 % of the nearest distance, which is a convention of the
    page; a calculation whose atoms nn groups anew gets the numbers after that, and the dialog says so.
    Gates (2026-12-30): 511 Rust tests, 105 frontend tests, 26 end-to-end steps, all passed.
  - *Displaced cells of phonons several at the same time* (2026-12-30; D-078). The dialog has "Displaced cells
    at the same time" (1 to 16; `phonons.cells_at_once`, `-at-once N`): so many displaced supercells run at
    once inside the one engine process, each in a directory of its own with its part of the threads; the
    memory estimate is that of so many cycles; stop and continue work as for cells one after the other.
    Evidence: GaAs in its cubic cell (two displaced cells), both ways: energies, forces (to the last bit)
    and frequencies identical, 1:32 instead of 2:19 on 8 threads; a test of the engine that runs both ways,
    stops the two cells after their first iterations with `.stop`, continues and compares
    (`apps/wienx-cli/tests/phonons.rs`); tests of the options and the dialog; the end-to-end step passes the
    setting through (its supercell has one displaced cell).
    *The displaced unit cells of Born charges and Raman activities as well* (same day): each with its cycle,
    Berry phases and dielectric tensor in its directory; the recorded memory estimate is that of so many
    cycles. Evidence: silicon, Born 2×2×2 with Raman (30 k-points), two cells: forces, Berry phases,
    dielectric tensors and the whole `case.phonons.json` identical to the run one after the other (largest
    difference 0.0), 2:40 instead of 3:15 on 8 threads; the silicon test of the engine repeats its two Raman
    cells at once with Born charges and compares energies and dielectric tensors.
    Limits: the cell without displacement of `-epsilon calculated` runs alone; the dielectric step of a Raman
    cell is not in the memory estimate; it
    pays only where a supercell has fewer k-points than threads; the output of the engine has the lines of
    the cells mixed; not run end to end through the application with more than one supercell cell.
    Gates (2026-12-30): 512 Rust tests, 110 frontend tests, 26 end-to-end steps, all passed. The same counts after the extension to the unit cells (run again).
  - *Position optimization of a polar crystal* (2027-01-01; D-080). With no atom held, the mean of the
    calculated forces over all atoms of the cell is taken off before the forces are followed and judged: the
    energy does not change when all atoms move together, so that mean is an error of the forces. Before,
    wurtzite ZnO with a threshold of 0.2 mRy/bohr (below the 0.4 mRy/bohr the forces summed to) was pushed
    along its axis for 35 geometries with the energy rising, and ended unconverged. The mean force is
    recorded (`net_force`), written to `case.outputmin` and shown on the page of the calculation; with an
    atom held nothing changes.
    Evidence (`compare_relax.py methods polar`): ZnO with no atom held converges in 4 geometries, energy
    within 2.2e-7 Ry of the run with zinc held, layer distance 0.37123 against 0.37128 of c, the centre of
    the atoms unmoved; the three methods on the Si-Ge cell end at the same minimum as before (energies
    within 1.5e-7 Ry). Unit tests of the mean force and the step; a test of the page.
    Since then (2027-01-01): the length of the mean force is recorded, and when it exceeds the threshold
    `case.outputmin` and the page warn that the forces are not known as well as the threshold asks; ZnO of
    the comparison is such a case (0.234 against 0.2 mRy/bohr), the Si-Ge cell of the tests is not.
    Limits: no original to compare with (the optimizer is WienX's own); the warning compares with the
    threshold only and does not say which of k-mesh, RKmax or convergence is the cause.
    Gates after the warning (2027-01-01): 521 Rust tests, 114 frontend tests, 28 end-to-end steps, all passed.
    Gates (2027-01-01): 518 Rust tests, 112 frontend tests, 27 end-to-end steps, all passed.
  - *Positions on a grid of volumes and ratios* (2027-01-01; D-082). The kind "Volume and cell shape
    optimization with the positions optimized at every point" (`-volumes … -coa … -positions`): every point
    of the grid starts from the positions given and its energy is that of the optimized ones; the optimized
    struct file of every point of any series with positions is kept as `NAME_relaxed.struct`.
    Evidence (`compare_relax.py grid defect`): wurtzite ZnO, volumes and ratios at -3, 0, +3 %, RKmax 8,
    forces below 0.3 mRy/bohr: ten points, 36 geometries; the internal coordinate falls from 0.390 to 0.373
    with growing c/a at every volume; the surface fits the nine energies with Sigma 2.0e-6 Ry (largest
    difference 3.2e-6). At two of the optimized structures, a corner of the grid and the refinement, the
    original (`run_lapw -fc`, same inputs) gives the same energy (0 and 1e-8 Ry apart) and the same force
    along c (0.029 and 0.083 mRy/bohr, as WienX).
    Found on the way: (1) defect D-44 of the original `dstart` (a logical never set; `dstart -lcore` takes by
    chance the routine for potentials, and the cycle of these structures then does not converge): the
    comparison uses the original with that line added, and `wienx dstart -lcore` agrees with it to 1e-15;
    (2) with the RKmax of the initialisation (6.26, about 320 plane waves) the same grid has steps of a mRy
    in its energies, Sigma 3.7e-4 Ry: the dialog now says so; (3) the FFT mesh of `lapw0`, which a series
    keeps from the structure given, moves the energy of the compressed cell by 6e-5 Ry against a fresh
    initialisation of it: the same in the original, and a limit of every series.
    Limits: the minimum of that ZnO grid lies outside it (volume +3.6 %), so the point calculated there
    is 3e-5 Ry from the extrapolated surface; no test of the suite runs a grid with positions (the engine
    path is that of a series of volumes with positions, which is tested; the grid itself takes half an
    hour); one material.
    Gates (2027-01-01): 521 Rust tests, 114 frontend tests, 28 end-to-end steps, all passed.
  - *Volume and c/a together* (2027-01-01; D-081). A new kind of calculation, "Volume and cell shape
    optimization: every volume at every c/a" (`volume_optimization` and `shape_optimization` together,
    `wienx calculate -volumes P1,… -coa Q1,…`, `wienx optimize -volumes … -coa …`, `wienx parabolfit`): the
    grid of choice 8 of `x optimize`, the harmonic surface of `parabolfit_lapw -t 2` in a and c fitted to
    its energies, the point at the minimum of the surface calculated too; the page of the job with the
    surface drawn over the changes of volume and c/a, the calculated points, volume, c/a and lattice
    parameters at the minimum, the differences point by point and the export; `case.ene`, `case.latparam`,
    `case.outputvc`.
    Evidence: struct files of `x optimize` choice 8, 51 of 51 byte for byte, nine files each
    (`compare_optimize.py grids`); the surface against `eosfit6` on 200 sets of energies: 137 the same in
    every printed digit, 63 where `eosfit6` stopped at a Sigma not smaller than that of WienX, none the other
    way (`surfaces`); hcp magnesium, three volumes at three ratios (±4 %), against the original point by
    point: `:ENE` within 1.2e-7 Ry, and `eosfit6` and `wienx parabolfit` on the energies of the original give
    the same six parameters in every printed digit (a 6.047165, c 9.790125 bohr; `plane`). A test of the
    engine (files of the original, refusals, a 3×3 grid on Mg with its refinement and the files), tests of
    the options, dialog and page, and an end-to-end step (Mg through the dialog in the real engine).
    Limits: the surface is harmonic: on that Mg grid it differs from the energies by up to 9e-5 Ry (Sigma
    5e-5), and the point calculated at its minimum lies 2e-5 Ry below what it gave, so the minimum is as good
    as the grid is narrow; no bulk modulus; b/a and the other choices
    of `x optimize` are not available; the 63 sets that differ from `eosfit6` differ because its iteration
    stops early or at its bounds, which was judged by the sums of squares only.
    Gates (2027-01-01): 521 Rust tests, 114 frontend tests, 28 end-to-end steps, all passed.
  - *Cell shape: the ratio c/a at constant volume* (2027-01-01; D-079). A new kind of calculation, "Cell
    shape optimization: c/a at constant volume" (and one with the positions optimized at every ratio;
    `settings.shape_optimization`, `wienx calculate -coa P1,P2,…`, `wienx optimize -coa`): a series of ratios
    around that of the structure, with b = a and the volume kept, for hexagonal, rhombohedral and tetragonal
    lattices; a polynomial fitted to the energies; the ratio of its minimum calculated too (`-refine`,
    `-ctol`); the page of the job with the curve, c/a and lattice parameters at the minimum, the table of the
    ratios and the export; `case.outputcoa`. Other lattices are refused after the initialisation, a cubic
    struct file among them.
    Evidence: struct files of `x optimize` choice 2, 51 of 51 byte for byte (`compare_optimize.py ratios`);
    hcp magnesium, five ratios, against the original run ratio by ratio: `:ENE` within 3e-8 Ry, `:VOL`
    identical; the fitted curve within 1.1e-13 Ry of least squares in exact arithmetic, minimum at -0.0458 %
    (c/a 1.622762), the calculation at the minimum 4e-8 Ry from the energy the fit gave
    (`compare_optimize.py ratio`). With positions: wurtzite ZnO, five ratios from -4 to +4 %, one atom held,
    forces below 0.2 mRy/bohr: the internal coordinate falls steadily from 0.3927 to 0.3713 with growing c/a,
    minimum at +0.066 % (c/a 1.60255), root mean square difference between curve and six energies 2.4e-6 Ry;
    this run has no original beside it. A test of the engine (files, refusals, a series of three ratios on Mg
    with its refinement), tests of the options and of the dialog and page, and an end-to-end step (Mg through
    the dialog in the real engine; silicon refused as cubic).
    Limits: the volume is not optimized by this job (volume and c/a at once is a kind of its own, D-081;
    b/a is not available); the k-mesh is that of the ratio given for all ratios; the minimum is a property of
    the fit, which the original leaves to the eye, so no number of the original stands beside it; gnuplot
    itself was not run. With no more ratios than coefficients (up to five) the curve passes through every
    point and the page says that its differences say nothing.
    **Found on the way, repaired in the next entry:** the optimization of positions failed for a polar
    structure in which every atom is free along the axis (ZnO at +4 %: 40 geometries, not converged).
    Gates (2027-01-01): 517 Rust tests, 112 frontend tests, 27 end-to-end steps, all passed.
  - *The check of the spheres on the page of the calculation; the drawn spectra end to end* (2026-12-30).
    A calculation with radii given by hand or a factor for nn shows, on its page, what nn found for the
    spheres it ran with (radius, nearest neighbour, distance, sum of the radii, distance between the
    spheres, coordination, neighbours up to the factor): the event `spheres` of its initialisation, which
    was recorded but not shown (`JobDetail.spheres`). The end-to-end step of the phonon calculation now also
    draws the Raman spectrum with another width and as Stokes intensities, and checks through the API that
    the line stands at the optical mode and that its area is the activity.
    Evidence: tests of the record of events, of the page (`App.test.tsx`), and the two end-to-end steps.
    Gates (2026-12-30): 511 Rust tests, 110 frontend tests, 26 end-to-end steps, all passed.
  - *A new calculation with the settings of another* (2026-12-30; D-077). A calculation keeps the settings it
    was asked for with; its page has "New calculation with these settings", which opens the dialog filled
    with them and, for a calculation that started from a struct file, with that file as it was given.
    Radii given by hand come back for the atoms they were given for and are checked by nn again before the
    start. This is how a configuration is saved and loaded; there are no named presets.
    Evidence: tests of the dialog (a settings object with a k-mesh, spin, Hubbard U, bands, densities of
    states, optical spectra, a volume and position optimization is posted again unchanged, with the struct
    file read back; radii by hand and phonon settings likewise, after nn was run again), of the table of
    fields (`lib/template.test.ts`), of the API (the settings come back with the job), and the end-to-end
    step on silicon: the second calculation, started from the page of the first, has the same settings and
    options and converges to the same energy in the same number of iterations.
    Limits: calculations made before this do not offer it; a calculation from the structure of a project
    starts from the structure the project has now; no export or import of settings as a file.
    Gates (2026-12-30): 511 Rust tests, 109 frontend tests, 26 end-to-end steps, all passed.
  - *Phonopy of any recent version* (2026-12-30; D-075). A phonon calculation failed on a user's machine with
    `'dict' object has no attribute 'equivalent_atoms'`: the helper read the symmetry dataset of spglib as an
    object, which older spglib (before 2.5) returns as a dictionary. Repaired by reading datasets, operations
    and units by their kind; the whole helper was then run with Phonopy 2.34.1 / spglib 2.4.0 / numpy 1.26.4
    and Phonopy 2.43.6 / spglib 2.5.0 / numpy 2.6.0 beside 4.16.0 / 2.8.0 / 2.5.5, which found two more
    places that failed (thermal properties, units) and three that changed numbers without failing (zero modes
    in the thermal properties, stale `FORCE_SETS`/`BORN` read from the directory, the dipole-dipole
    interpolation of Phonopy 2); the first two are repaired, the third is recorded in the result and warned
    of on the page. Failures now name task, exception, place and versions and leave a traceback in
    `phonons_TASK_error.log` and in the output. `wienx phonopy` and the dialog show the versions.
    Evidence: `validation/compare_phonopy_versions.py` (60 of 60 checks: the three environments give the same
    displacements, symmetry, frequencies, density of states, thermal properties to 1e-8, representations,
    infrared and Raman lines for silicon and ZnO; 8 notes on the dipole-dipole difference);
    `phonons_helper.py` (13 tests of the helper, in the gate with the Phonopy found, here also with the two
    older environments); a test that a failure is reported with its traceback; the silicon test of the engine
    and the end-to-end step, both also run with Phonopy 2.34.1. Limits: Phonopy before 2.34 and spglib before
    2.4 untested; with Phonopy 2 and a dielectric tensor the dispersion away from the zone centre is that of
    its interpolation; displaced cells share the directory of the case.
    Gates (2026-12-30, with D-074 and D-075): 507 Rust tests, 99 frontend tests, 25 end-to-end steps, all
    passed; the end-to-end steps once more with Phonopy 2.34.1 (25 passed).
  - *Drawn infrared and Raman spectra* (2026-12-30; D-074). `wienx spectra case [-width THz] [-laser NM
    [-temperature K]]` turns the lines of a phonon calculation with infrared intensities or Raman activities
    into curves: every line a Lorentzian of its area and of one width, which is chosen and not calculated;
    with the wavelength of the light the Raman activities become Stokes intensities at a temperature,
    `S (ν₀ − ν)⁴/ν (n + 1)`, relative to the strongest line. The page of the phonons has the section
    "Spectra" (width in cm⁻¹, light, temperature, "Draw", CSV), which asks the engine through
    `POST /jobs/{id}/phonons/spectra`. Evidence: three unit tests of the engine (area, place, height and half
    width of a line; the Stokes factor at 0 K and 300 K; refusals), a test of the API options, the silicon
    test of the engine (one line at the optical mode, area 1), a test of the page. Limits: no calculated
    widths, relative and not absolute Raman intensities, no response of an instrument, transverse modes only.
  - *Limits of the Raman activities.* Far from resonance and at zero frequency of the light (Placzek), with
    the dielectric tensor of independent particles: no local fields, no excitons, the gap of the functional.
    No calculated widths (the drawn spectra take a chosen one, D-074).
    The modes are the transverse ones; for a longitudinal mode of a polar crystal the electro-optic part is
    missing. The k-points decide the result and nothing tests them: for silicon the derivative moved between
    17.0 and 20.4 Å² on meshes of 24³ to 40³ points in the cubic cell (19.3, 17.0, 20.4: not even in one
    direction), so an activity, which goes with its square, is uncertain by tens of per cent unless meshes are
    compared. k·p adds its own few per cent (4 from 1000 k-points of silicon, 0.7 from 8000). Each displaced
    cell costs a cycle and a dielectric tensor; the cells are the conventional ones (eight atoms for silicon,
    not two). Insulators only, not with spin-orbit coupling, Hubbard U untested here. One displacement size,
    that of the forces.
  - *Limits of the plasma frequency.* The finer mesh is as good as k·p is: within a few parts in a thousand
    for the sp metals, about one per cent for nickel, whose d bands the basis of one k-point holds least well
    (each spin of nickel alone is off by 2 to 4 per cent, the two in opposite directions: 24.1 and 23.9 eV²
    against 24.6 and 23.0). The fit of the states left out is one number per state, the same in every direction.
    Without `-finer` only the plasma frequency is summed on the finer mesh. At most 2 million points; every point costs a diagonalisation among the states up to 1 Ry above
    the Fermi energy, which is seconds for these metals and has not been timed for a large cell. No published
    value for magnesium was found to compare with. The application does not test this. The damping is the user's number; a single Drude term
    per axis, the same damping for all axes and both spins in the application (per column on the command line).
    The finer mesh was run on cubic metals and one hexagonal one; no metal of lower symmetry. No Drude term off the diagonal. Not with spin-orbit coupling.
  - *Limits of the spectra.* Independent particles in the bands of the functional: no local fields, no excitons,
    the gap of the bands (a shift can be given by hand; it is the user's number). They change with the number of
    k-points and are not converged on the meshes of the tests; the application does not test the convergence. For
    a metal the Drude term needs a damping from the user (see below); without one the curves are not those of the
    real metal at low energies. Not with spin-orbit coupling (refused), not for a phonon job. No comparison with a measurement was made. The
    plot has no zoom other than the choice of the energy range, and no export other than the files of `kram`.
  - *Limits.* The calculated dielectric tensor of the electrons is that of independent particles and lies above
    the measured one (20 to 30 % in the two examples), so the splitting comes out too small with it; it converges
    slowly with the k-points and is not tested automatically; not for a metal, not with spin-orbit coupling, not
    compared for a spin-polarized insulator, with Hubbard U, or for monoclinic and rhombohedral cells (the
    calculation stops if the axes do not fit). Optics: no other switch of
    `joint`, no XMCD. Without a tensor, given or
    calculated, the splitting of longitudinal and transverse optical modes of a polar crystal is missing. Born charges: not
    with spin-orbit coupling; a magnetic insulator and a rhombohedral lattice were not compared (two spins only
    on non-magnetic GaAs); the k-mesh of the phases and the size of the displacement are the user's to test;
    the displaced cells are those of the cell of the struct file (four primitive cells for lattice F).
    Infrared intensities only with Born charges, Raman activities only if asked for, both as lines without widths;
    no drawn spectra. Harmonic approximation at one volume: no thermal expansion. Not with an
    operation between the spins, a fixed spin moment or starting moments atom by atom; ferromagnetic
    spin-polarized calculations run but were not compared. Supercells are multiples of the cell of the struct
    file along its three vectors, at most 6 each, and equal ones for a rhombohedral lattice; displaced cells run one after the other or several at the same time (D-078), each from superposed
    atomic densities. The frequencies depend on the size of the supercell, the k-mesh and the convergence of the
    forces; nothing of that is tested automatically. Compared with measured frequencies on silicon only. The forces
    carried to equivalent atoms are compared with a calculation without symmetry only through the cubic
    silicon cell (Phonopy's WIEN2k interface); for the rhombohedral case only their sum is tested, because that
    cell with every atom on its own is a triclinic cell with three acute angles, where the symmetry step fails
    (WIEN2k's resets such angles).
    Phonopy has to be installed by the user (docs/EXTERNAL_DEPENDENCIES.md).

## Dependencies introduced in v0.1

Rust: serde, serde_json, toml, thiserror, tracing, tracing-subscriber, rusqlite (bundled SQLite), sha2, time,
uuid, rustix, axum, tokio, tower-http, tauri, tauri-build. Frontend: react, react-dom, three, lucide-react;
development tools vite, typescript, vitest, eslint. Test only: playwright-core.

## Next milestone

Usual k-paths for the other lattices; more whole spin-polarized calculations against the original.
