# WienX application API contract (v1)

One contract, two transports:

- **Desktop (Tauri):** `invoke("api_request", { method, path, body })` returns `{ status, body }`.
- **Server (Axum, optional, binds 127.0.0.1 by default):** `METHOD /api/v1{path}` with a JSON body.

Both call the same Rust function, `wienx_api::App::handle(method, path, body)`. Paths below omit the
`/api/v1` prefix. All field names are `snake_case`. Times are RFC 3339 UTC strings. Lengths are in
ångström, angles in degrees, unless a field name says otherwise.

Errors: status >= 400 and body

```json
{ "error": { "code": "not_found", "message": "what failed, in plain words", "details": null } }
```

Codes: `bad_request`, `not_found`, `conflict`, `invalid_structure`, `no_structure`, `unsupported`, `storage`, `unavailable`, `internal`.

## Types

```text
Structure      { name: string,
                 lattice: { vectors: [[f64;3];3] },        rows a, b, c in Cartesian ångström
                 sites: [Site] }
Site           { label: string, element: string, fractional: [f64;3] }
CellParameters { a, b, c, alpha, beta, gamma: f64 }

Issue          { severity: "error" | "warning" | "info", code: string, message: string,
                 explanation: string, sites: [int] }        indices into Structure.sites
Report         { valid: bool,                               false when any issue has severity "error"
                 issues: [Issue],
                 summary: null | {
                   formula: string, site_count: int,
                   species: [{ element, atomic_number: int, count: int }],
                   cell: CellParameters, volume: f64 (Å^3), density: f64 | null (g/cm^3),
                   min_distance: null | { value: f64, sites: [int, int] } },
                 sites: [{ atomic_number: int | null, cartesian: [f64;3] }] }
                 summary is null when the lattice itself is invalid.

Checked        { structure: Structure, report: Report }

SymmetryReport { tolerance: f64 (Å), operation_count: int, point_group_order: int,
                 translation_count: int,                    pure lattice translations inside the cell (1 = primitive)
                 centrosymmetric: bool,
                 operations: [{ rotation: [[int;3];3], translation: [f64;3], xyz: string }],
                 orbits: [[int]],                           sets of symmetry-equivalent site indices
                 notes: [string] }

Project        { id: string, name: string, material: string, description: string, path: string,
                 created_at: string, modified_at: string, archived: bool,
                 has_structure: bool, formula: string | null, site_count: int | null,
                 calculation_count: int }

Element        { atomic_number: int, symbol: string, name: string, mass: f64 (u),
                 covalent_radius: f64 | null (Å) }

Settings       { theme: "system" | "light" | "dark",
                 density: "standard" | "comfortable" | "compact",
                 execution_profile: "safe" | "balanced" | "performance" | "custom",
                 thread_budget: int | null, memory_limit_bytes: int | null,
                 symmetry_tolerance: f64 (Å), onboarding_done: bool }

Resources      { cpu: { vendor, model, architecture: string, sockets, physical_cores, logical_cores: int,
                        simd: [string], frequency_mhz: f64 | null },
                 memory: { total_bytes, available_bytes, swap_total_bytes, swap_free_bytes: int,
                           limit_bytes: int | null },       limit_bytes = cgroup limit when one applies
                 numa: [{ id: int, cpus: string, memory_total_bytes: int | null }],
                 disks: [{ purpose: string, path: string, total_bytes, available_bytes: int }],
                 gpus: [{ name: string }],
                 libraries: [{ name: string, found: bool, detail: string }],
                 usage: { cpu_percent: f64 | null, per_core_percent: [f64], load_average: [f64;3],
                          process_rss_bytes: int, process_threads: int },
                 measured_at: string }
                 usage.cpu_percent is the system-wide average since the previous call (null on the first).

Verification   { backend: string, started_at: string, duration_ms: f64,
                 tests: [{ id, name, description, quantity: string,
                           status: "passed" | "failed", measured: f64, tolerance: f64 }] }

Feature        { id, area, name: string,
                 status: "planned" | "in_development" | "implemented" | "implemented_not_validated"
                       | "experimental" | "validated" | "production" | "unsupported",
                 interface: "gui" | "cli" | "none", note: string }
```

## Operations

| Method | Path | Request body | Response body |
|---|---|---|---|
| GET | `/system/health` | – | `{ status: "ok", version: string, data_dir: string }` |
| GET | `/system/resources` | – | `Resources` |
| GET | `/system/phonopy` | – | `{ available: true, version: string, python: string, versions: { python, executable, phonopy, spglib, numpy, scipy, h5py, pyyaml } \| null }` (what that Python has; a package that is missing is null) or `{ available: false, message: string }`: whether the engine finds Phonopy on its machine (it runs `wienx phonopy`); the message says where it looked and how to install it |
| GET | `/system/verification` | – | `Verification` or `null` when not yet run in this session |
| POST | `/system/verification/run` | – | `Verification` |
| GET | `/features` | – | `[Feature]` |
| GET | `/elements` | – | `[Element]` |
| GET | `/settings` | – | `Settings` |
| PUT | `/settings` | `Settings` | `Settings` |
| GET | `/projects` | – | `[Project]` (archived included) |
| POST | `/projects` | `{ name, material?, description? }` | `Project` (201) |
| GET | `/projects/{id}` | – | `Project` |
| PATCH | `/projects/{id}` | any of `{ name, material, description, archived }` | `Project` |
| DELETE | `/projects/{id}` | – | `{ trashed_to: string }`; the folder is moved to the trash folder, not erased |
| POST | `/projects/{id}/duplicate` | `{ name }` | `Project` (201) |
| GET | `/projects/{id}/structure` | – | `Checked`, or 404 `not_found` when the project has none |
| PUT | `/projects/{id}/structure` | `Structure` | `Checked`; 422 `invalid_structure` (details = `Report`) when it has errors |
| POST | `/structures/validate` | `Structure` | `Report` |
| POST | `/structures/edit` | `{ structure: Structure, operation: Operation }` | `Checked` |
| POST | `/structures/import` | `{ format: "cif" \| "wien2k-struct", filename: string, content: string }` | `{ structure, report, notes: [string] }` |
| POST | `/structures/export` | `{ structure: Structure, format: "cif" }` | `{ filename: string, content: string }` |
| POST | `/structures/symmetry` | `{ structure: Structure, tolerance?: f64 }` | `SymmetryReport` |
| POST | `/structures/layers` | `{ structure: Structure, axis: 0 \| 1 \| 2, tolerance?: f64 }` | `Layers` |
| POST | `/structures/new` | `{ name, cell: CellParameters }` | `Checked` (empty cell) |

`Operation` is tagged by `type`:

```text
{ type: "set_cell_parameters", cell: CellParameters }             fractional coordinates are kept
{ type: "set_lattice_vectors", vectors: [[f64;3];3], keep: "fractional" | "cartesian" }
{ type: "add_site", element: string, label?: string, fractional: [f64;3] }
{ type: "remove_site", index: int }
{ type: "move_site", index: int, fractional?: [f64;3], cartesian?: [f64;3] }   exactly one of the two
{ type: "set_element", index: int, element: string }
{ type: "set_label", index: int, label: string }
{ type: "rename", name: string }
{ type: "supercell", repeat: [int;3] }
{ type: "wrap" }                                                   bring all fractional coordinates into [0,1)
{ type: "add_vacuum", thickness: [f64;3], centre?: bool }          Å added between the faces along a, b, c
{ type: "remove_sites", indices: [int] }
{ type: "duplicate_sites", indices: [int], shift: [f64;3] }        copies appended, moved by a fractional vector
{ type: "translate_sites", indices: [int], shift: [f64;3], cartesian?: bool }   fractional, or Å with cartesian
{ type: "set_elements", indices: [int], element: string }
```

`add_vacuum`: `thickness[i]` is added to the distance between the two faces of the cell that the i-th lattice
vector connects (the volume over the area of the face of the other two vectors); the vector is lengthened in its
own direction, the other two stay. Cartesian positions are kept; with `centre` all atoms are moved by half of
the added vectors, so that the space is added in equal parts on both sides. Negative values and three zeros are
refused. The operations with `indices` refuse an empty list, an index twice and an index that is not there;
each is one request, so that the interface has one step of undo for it.

`Layers`, the atoms grouped by their height along one lattice vector (coordinate taken in [0, 1)): `{ axis,
spacing: f64 (Å between the faces), layers: [{ height: f64 (Å, mean of the layer), sites: [int] }] }`, from the
lowest to the highest. Atoms belong to one layer when their heights differ by no more than `tolerance` Å
(default 0.3) from a neighbour in height, also across the face of the cell. Every atom is in exactly one layer.

`/structures/edit` applies the operation and returns the new structure with its report; an operation
that cannot be applied (index out of range, unknown element, singular lattice) gives 400 `bad_request`.
It never refuses a structure merely because the result has validation errors: these are in the report.

## Calculations (jobs)

A job is one calculation: initialisation and self-consistent cycle from a WIEN2k struct file, run by the
engine in a process and a directory of its own (`<data>/jobs/<id>/`; see ARCHITECTURE.md). As many jobs run at the
same time as the setting `concurrent_jobs` says (default one); the others wait in the order of submission. Jobs do not outlive the application: when it ends, running
and queued jobs become `interrupted`.

| Method | Path | Request body | Answer |
|---|---|---|---|
| GET | `/jobs` | – | `[JobSummary]`, newest first |
| GET | `/projects/{id}/jobs` | – | `[JobSummary]` of one project; 404 if the project does not exist |
| POST | `/jobs` | `NewCalculation` | `JobSummary` (201); 404 unknown project; 422 `invalid_structure` if the text is not a struct file or the structure of the project cannot be written as one; 422 `no_structure` if no struct file is given and the project has no structure; 400 for settings out of range; 503 `unavailable` if the installation has no engine |
| POST | `/jobs/spheres` | `NewCalculation` (the name is not used; `settings.find_symmetry`, `symmetry_tolerance`, `set_radii`, `radii` and `nn_factor` are read) | `SpheresPreview`: the spheres this calculation would start with and what nn says about them. The engine runs `sgroup` if the symmetry is looked for, `nn` (which may group the atoms anew, as in the initialisation), `setrmt` (always, for the estimates; its radii are taken for the structure of a project or with `set_radii`), writes the radii given by hand and runs `nn` with the factor, in a directory of its own, which is removed; no job is made. `{ factor, atoms: [{ atom (number in the struct file, from 1), name, element, atomic_number, multiplicity, rmt, estimate (the radius setrmt would choose), by_hand, nearest: { atom, name, distance, sum_of_radii, gap }, coordination (neighbours within 5 % of the nearest distance), neighbours: [{ atom, name, distance, count }] (those nearer than factor × nearest, as nn lists them), status: "valid" \| "warning" \| "invalid", messages }], overlaps: [{ atoms: [i, j], names, distance, sum_of_radii, by }], warnings, valid (no overlap), lattice, regrouped, radii_from: "file" \| "setrmt", symmetry_searched, command, output (the text of case.outputnn), units: "bohr" }`. Overlapping spheres are an answer (200, `valid: false`), not an error. 400 with the engine's message for radii whose elements are not those of the atoms numbered, a number beyond the atoms of the file, or a setting out of range; otherwise the errors of `POST /jobs` |
| POST | `/jobs/kmesh` | `NewCalculation` (the name is not used; `settings.kmesh` or `settings.kpoints` is required) | `KMeshPreview`: the k-mesh this calculation would get. The engine runs the steps of the initialisation that fix it (`sgroup` if the symmetry is looked for, `nn`, `symmetry`, `kgen`) in a directory of its own, which is removed; no job is made. 400 with the engine's message when the mesh cannot be made (divisions the lattice does not allow, symmetry not found), or when no mesh is named; otherwise the errors of `POST /jobs` |
| GET | `/jobs/{id}` | – | `JobDetail` |
| POST | `/jobs/{id}/cancel` | – | `JobSummary`; a queued job leaves the queue, the process of a running one is ended, its files stay; 400 if the job has ended |
| POST | `/jobs/{id}/stop` | – | `JobSummary`. A running job is asked to end after the iteration it is in (the file `.stop` of WIEN2k): it stays `running` with `stop_requested: true` until the engine has ended by itself, then is `completed` with the result `stopped` and can be continued without loss. A job still in its initialisation stops after its first iteration. A queued job leaves the queue (`cancelled`); 400 if the job has ended |
| POST | `/jobs/{id}/continue` | – | `JobSummary` of the job, queued again with `continued` raised by one. Allowed where `can_continue` is true: the job was cancelled, interrupted, failed, or completed without converging. The engine goes on as described below; 400 if the job is queued, running or converged; 503 `unavailable` without an engine |
| POST | `/jobs/{id}/postprocess` | `PostProcessing` | `JobSummary` of the job, queued again with `post_processing: true` and `job.post` set. Allowed where `can_post_process` is true: the job is `completed` and its calculation has converged. The engine does only what is asked (see "After a calculation has converged" below); 400 if nothing is asked for, a value is out of range, a field of the calculation itself is given, or the job is queued, running or has not converged; 404 unknown job; 503 `unavailable` without an engine |
| DELETE | `/jobs/{id}` | – | `{ deleted: true }`; removes the job with all its files; 400 unless the job has ended |
| GET | `/jobs/{id}/bands` | – | `BandStructure`: what the engine wrote into `case.bands.json` after the cycle; 404 if the calculation has none (not asked for, or not converged yet). While a band structure asked for afterwards is made, the one of before is answered |
| GET | `/jobs/{id}/dos` | – | `DensityOfStates`: what the engine wrote into `case.dos.json` after the cycle; 404 if the calculation has none (not asked for, or not converged yet) |
| GET | `/jobs/{id}/optics` | – | `OpticalSpectra`: what the engine wrote into `case.optics.json`; 404 if the calculation has none |
| POST | `/jobs/{id}/phonons/spectra` | `{ width_thz?, laser_nm?, temperature_k? }` (width 0.001 to 30 THz, default 0.15; wavelength 100 to 20000 nm; temperature 0 to 5000 K, default 300, only with a wavelength; unknown fields 400) | `VibrationalSpectra`, drawn by the engine (`wienx spectra`, D-074) from the lines of `case.phonons.json`: `{ width_thz, shape, frequencies: [THz], step_thz, note, infrared?: { units, line_units, lines: [{ frequency, intensity, modes }], left_out: [{ frequency, modes, reason }], spectrum: [number] }, raman?: { the same, lines with activity as well, quantity: "activity" \| "stokes_intensity", laser_nm?, laser_thz?, temperature_k?, factor? } }`. Every line is a Lorentzian of area one times its intensity; with `laser_nm` the Raman lines are Stokes intensities relative to the strongest. 400 with the engine's message if the calculation has no phonons, neither intensities nor activities, or the light is not far above the modes |
| GET | `/jobs/{id}/phonons` | – | `PhononResult`: what the engine wrote into `case.phonons.json` (see "Phonons"); 404 if the calculation has none (not a phonon calculation, or not all displaced cells converged yet) |
| GET | `/jobs/{id}/log` | – | `{ text: string }`: the end of the engine's output, at most 256 KiB |
| GET | `/jobs/{id}/files` | – | `[{ name: string, size: int }]`: the files of the calculation |
| GET | `/jobs/{id}/files/{name}` | – | `{ name, size, truncated: bool, text: string }`: the end of one file, at most 256 KiB |

```text
NewCalculation  { project_id: string, name: string (1 to 120 characters), struct_file?: string, settings?: CalculationSettings }
  struct_file                      text of a WIEN2k struct file. Without it the calculation starts from the structure
                                   of the project: the backend writes its cell atom by atom as a struct file, and the
                                   sphere radii are always set by the engine (as with set_radii)
CalculationSettings   all optional; unknown entries are refused
  precision: 0 | 1 | 2 | 3         precision setting of the initialisation (default 1)
  kpoints: int 1..1000000          k-points in the whole Brillouin zone (default: from the precision)
  kmesh: [int; 3] 1..200           the k-mesh by its divisions along the three reciprocal lattice vectors of
                                   the cell the calculation runs in (init_lapw -numk 0 N1 N2 N3); not
                                   together with kpoints. The engine refuses divisions the lattice does not
                                   allow (unequal ones along equivalent vectors): the job fails with its words
  kmesh_shift: bool                false: the mesh contains the zone centre (-nokshift); default: shifted
                                   where the symmetry allows it, as init_lapw
  radius_reduction: string         decimal number from 0 to 50: the sphere radii are set as setrmt does, this
                                   many per cent below touching spheres (init_lapw -red). A series of volumes
                                   needs spheres that do not overlap at its smallest volume
  shape_optimization: { range_percent: number 0.5..15, points: int 3..21, refinements?: int 0..5 (default 1),
                        tolerance_percent?: number 0.01..5 (default 0.1) }
                                   with it the calculation is a series of ratios c/a at constant volume and
                                   the polynomial fit of its energies (see "Cell shape optimization"); not
                                   with spin_operation or phonons. Together with volume_optimization: a grid,
                                   every volume at every ratio (see "Volume and cell shape together")
  volume_optimization: VolumeOptimization
                                   with it the calculation is a series of volumes and the fit of the equation
                                   of state, not one cycle (see "Volume optimization"); not with spin_operation
  position_optimization: PositionOptimization
                                   with it the atomic positions are optimized until the forces are below a
                                   threshold (see "Position optimization"); with volume_optimization at every
                                   volume of the series; not with spin_operation or fixed_moment
  hubbard: Hubbard                 with it the shells named get an orbital potential (see "Hubbard U"); needs
                                   spin_polarized; not with spin_operation, fixed_moment or
                                   position_optimization
  phonons: Phonons                 with it the calculation is one of phonons by finite displacements (see
                                   "Phonons"); needs Phonopy on the machine of the engine; not with
                                   volume_optimization, position_optimization, hubbard, spin_operation,
                                   fixed_moment, moments, band_structure or density_of_states
  functional: "PBE" | "LDA" | "PBESOL"   (default PBE)
  rkmax: string                    decimal number between 2 and 12 (default: chosen by the initialisation)
  broadening: string               decimal number in Ry above 0 and at most 0.02: the states are occupied by a
                                   Fermi function of this width (TEMP of WIEN2k) instead of the tetrahedron method
                                   (default: tetrahedron method; the engine itself takes 0.002 for a k-mesh with
                                   one division along z)
  energy_limit: string             decimal number in Ry (default "0.0001")
  charge_limit: string             decimal number in electrons (default: the charge is not tested)
  max_iterations: int 1..500       (default 40)
  spin_polarized: bool             a collinear spin-polarized calculation, as init_lapw -sp and runsp_lapw:
                                   every atom starts with the moment of its free atom, all in one direction
                                   (default false); becomes the option -sp of the initialisation and the cycle
  moments: string                  only with spin_polarized: the moment each atom starts with, one letter for
                                   each inequivalent atom in the order of the struct file the initialisation
                                   works on (after the symmetry search, if there is one): u up, d down, n none,
                                   as the answers to instgen_lapw -ask; becomes -moments of the initialisation.
                                   A wrong count ends the job with a message that lists the atoms
  fixed_moment: string             only with spin_polarized: the spin moment of the cell in Bohr magnetons that
                                   the cycle keeps fixed, a decimal number without exponent, 0 and negative
                                   values included, at most 1000 in size (runfsm_lapw -m; becomes -fsm of the
                                   cycle). Each spin then has a Fermi energy of its own; both are in the
                                   record (case.scf), and fermi_energy of the events is the one printed last,
                                   that of spin down
  spin_operation: string           only with spin_polarized and moments that name atoms up and down, not with
                                   fixed_moment: the calculation is that of an antiferromagnet whose spin down
                                   follows from spin up by a symmetry operation of the structure without
                                   moments (afminput and runafm_lapw). The operation, in the coordinates of
                                   the struct file the initialisation works on: a translation "X,Y,Z" in
                                   fractions of the lattice constants ("0.5,0.5,0.5"), or three rows of a
                                   rotation in whole numbers (-1, 0, 1) and a translation, "R R R T; R R R T;
                                   R R R T" ("0 -1 0 0.5; 1 0 0 0.5; 0 0 1 0.5"); decimal numbers without
                                   exponent. Or the word "auto": the engine looks for the operation itself
                                   (wienx afminput -find: an operation of the lattice that turns every atom
                                   into an atom of its kind with the opposite starting moment), and the job
                                   ends with a message if the magnetic order has none. After the initialisation the engine writes the rules
                                   (case.inclmcopy, as wienx afminput) and runs the cycle for spin up only
                                   (-afm of the cycle is added). An operation that does not turn every atom
                                   into an atom of the structure ends the job with a message that says so
  band_structure: bool             after a cycle that converged also the band structure along a path through
                                   the Brillouin zone (wienx bands: lapw1 on the k-points of the path and
                                   spaghetti, for each spin); default false
  band_weight_atom: int            only with band_structure: the inequivalent atom (from 1, in the order of the
                                   struct file the calculation works on) whose partial charge weights the bands
                                   (also lapw2 on the path); an atom that is not there ends the job after the
                                   initialisation
  band_weight_part: string         only with band_weight_atom: "total" (default), "s", "p", "d" or "f"
  density_of_states: bool          after a cycle that converged also the densities of states (wienx dos: lapw2
                                   -qtl and tetra for each spin): the total and the total, s, p and d parts of
                                   every atom, from the k-mesh of the cycle; default false
  dos_kpoints: int                 only with density_of_states: k-points in the whole Brillouin zone (1 to
                                   1000000) of a mesh for the densities of states alone (kgen and lapw1 once
                                   more; the files of the mesh of the cycle stay); default: the mesh of the cycle
  optical_spectra: bool            after a cycle that converged also the optical spectra (wienx optics), on a
                                   dense k-mesh of their own; needs optics_kpoints; default false. The other
                                   four only with it
  optics_kpoints: int              k-points in the whole Brillouin zone, 10 to 1000000; no default
  optics_above_fermi_ry: number    states up to this many Ry above the Fermi energy, 0.5 to 50; default 4. The
                                   spectra are complete up to this photon energy
  optics_broadening_ev: number     Lorentzian broadening in eV, 0 to 5; default 0.1
  optics_shift_ev: number          shift of the transitions to higher energies in eV (scissors operator), 0 to
                                   20; default none. For a metal the engine refuses it
  optics_drude_ev: number          damping of the Drude term of a metal in eV, 0.001 to 5; no default. With it
                                   the electrons at the Fermi energy are added to the curves with the calculated
                                   plasma frequency; without it the plasma frequency is only reported. Refused
                                   together with a shift above zero (400); for a crystal with a gap the engine
                                   refuses it
  optics_finer: int                2 to 15; no default. The transitions are summed on a mesh this many times
                                   finer along each reciprocal vector than optics_kpoints, with the bands and
                                   matrix elements between the k-points from k·p (D-072); the states of lapw1
                                   then go 1 Ry above optics_above_fermi_ry. Without it: on the k-points themselves
  band_path: string                only with band_structure: the corners of the path, "NAME x y z" separated
                                   by commas, "|" where the path jumps; coordinates as in case.klist, as
                                   fractions (1/3) or decimals. Default: the usual path of the lattice, which
                                   every lattice of WIEN2k has (for most its corners follow the cell and are
                                   rounded to 1/1000 of a reciprocal vector; DECISIONS D-054), followed for a
                                   crystal of lower symmetry than its lattice by the lines that are other lines
                                   for this crystal (D-056)
  band_points: int 10..2000        only with band_structure: about how many k-points the path has (default 100)
  set_radii: bool                  set the sphere radii from the neighbour distances first, as setrmt_lapw
                                   (default false: the radii of the struct file)
  radii: [{ atom: int, element: string, radius: string }]
                                   sphere radii given by hand: the number of the inequivalent atom in the struct
                                   file the initialisation works on (as POST /jobs/spheres lists the atoms), its
                                   element (the engine refuses radii whose elements are not those of the atoms
                                   numbered), the radius in bohr, 0.3 to 5. Written after the symmetry search and
                                   after set_radii; atoms not named keep their radius. Not with
                                   radius_reduction. Overlapping spheres, and at precision 2 or 3 a sphere above
                                   2.35 bohr, end the calculation in its initialisation: no radius is changed.
                                   The engine receives them as -rmt 1:Si:2.10,2:O:1.60 in init_options
  nn_factor: string                decimal number from 1 to 10 (default 2): nn lists neighbours up to this many
                                   times the nearest distance, as x nn asks; the spheres are checked before the
                                   symmetry is set up and the calculation records an event "spheres" (the atoms
                                   as in SpheresPreview). The engine receives it as -nn F in init_options.
                                   With radii or nn_factor, JobDetail has spheres: { factor, atoms, overlaps,
                                   warnings, valid, lattice } as in SpheresPreview (estimate is null): the spheres
                                   the calculation ran with, as its initialisation checked them; in a series of
                                   volumes those of the volume initialised last; null otherwise
  find_symmetry: bool              find space group, conventional cell and equivalent atoms first, as x sgroup, and
                                   continue with its struct file (default: true for the structure of a project,
                                   false for a struct file). false for a structure of a project: the cell as it is,
                                   every atom on its own. If sgroup refuses the structure the job fails with its message
  symmetry_tolerance: string       for rounded positions (1/3 given as 0.3333): decimal number between 0.00001 and
                                   0.01, about four times the rounding (0.0002 for four decimals). The symmetry is
                                   found with it, atoms are moved onto their sites and the cell gets the shape of
                                   its lattice, then sgroup runs as usual (not a step of WIEN2k). Only where the
                                   symmetry is looked for, else 400
Job  { id, project_id, name, state: "queued" | "running" | "completed" | "failed" | "cancelled" | "interrupted",
       message: string (why it failed or was interrupted, or, while queued, why it waits for memory; of a completed
                job: why a band structure or densities of states asked for afterwards were not made), created_at, started_at?, finished_at?,
       init_options: [string], scf_options: [string] (the options given to the engine), set_radii: bool,
       settings?: CalculationSettings (as they were given with POST /jobs, unchanged, for starting another calculation
       alike; absent or null in calculations made before they were kept, and when none were given),
       find_symmetry: bool, symmetry_tolerance?: string, spin_operation?: string (the operation between the spins of an
       antiferromagnet, as the engine receives it), from_structure: bool (started from the structure of the project),
       threads?: int (from the setting thread_budget), pid?: int, exit_code?: int,
       continued: int (how many times it was continued),
       post?: { bands_options?: [string], dos_options?: [string] } (only while the job is queued or running for a
              band structure or densities of states asked for afterwards: the options of wienx bands and wienx dos),
       post_runs: int (how many times the engine was started for that alone),
       stop_requested: bool (asked to end after its iteration; only while it runs),
       elapsed_seconds_earlier: f64 (run time of the runs before it was continued),
       usage?: { cpu_seconds: f64 (processor time of all threads of its process, user and system, all runs),
                 cpu_seconds_earlier: f64 (the part from runs before it was continued),
                 peak_memory_bytes: int (largest resident memory of the process, all runs),
                 memory_bytes?: int, live_threads?: int (now; absent when the process does not run) },
       displaced: int (how many times it was ended and put back in the queue because the memory did not suffice) }
JobSummary  { job: Job, elapsed_seconds?: f64 (run time of the process so far or in all, measured by the backend;
              of a continued job: all its runs together),
              can_continue: bool (it ended before its time or without converging, and can go on),
              can_post_process: bool (completed and converged: a band structure or densities of states can be asked for),
              post_processing: bool (queued or running only for what was asked afterwards),
              stage?: "init" | "scf", program?: string (the program of the cycle that runs now),
              cycle?: int (iteration that began last), iterations: int (finished iterations),
              volumes?: int (of a series of volumes: how many have converged),
              geometries?: int (of an optimization of positions: how many geometries are finished),
              largest_force?: number (mRy/bohr, of the last finished iteration, if it printed forces),
              energy?: string, distance?: string (of the last finished iteration, as printed by the engine),
              result?: "converged" | "not_converged" | "stopped" | "failed",
              estimated_memory_bytes: int | null (what the engine expects the cycle to hold at most) }
JobDetail   JobSummary and { iteration_records: [Iteration], end?: End,
              volume_records: [Volume] (empty unless the job is a series of volumes or of ratios c/a),
              eos?: EquationOfState, shape?: ShapeFit (of a series of ratios),
              geometry_records: [Geometry] (empty unless the positions are optimized), relaxation?: Relaxation }
KMeshPreview  { divisions: [int; 3], points: int (k-points of the whole Brillouin zone, the product of the
              divisions), irreducible: int (k-points of the irreducible wedge, those of case.klist), shifted: bool,
              shift_allowed: bool, lattice: string (lattice type of the cell after the symmetry search),
              atoms: int (atoms in that cell) }
Iteration   { number: int, energy?: string (Ry), distance?: string (electrons), fermi_energy?: string (Ry),
              moment?: string (spin moment of the cell in Bohr magnetons, as printed in :MMTOT; null without
              spin polarization and when both spins hold the same density),
              energy_converged?: bool, charge_converged?: bool (null: not tested), energy_change?: string,
              seconds: f64, time: f64 (seconds since 1970) }
End         { result, energy?, fermi_energy?, gap_ev? (spin-polarized: the gap of all states), moment?, message?, time }
```

State `completed` means that the engine ran to its end; whether the calculation converged is `result`.
Energies and distances are text, exactly as the engine prints them into `case.scf`; the interface does not
recompute them. There is no percentage of progress: the number of iterations a cycle needs is not known in
advance.

### Volume optimization

```
VolumeOptimization {
  range_percent: number 0.5..30    the series runs from this many per cent below the volume of the structure
                                   to as many above, at constant ratios a:b:c
  points: int 4..21                number of volumes, evenly spaced over the range (3..21 for order 2); the
                                   changes are rounded to 0.01 per cent
  order?: 2 | 3                    order of the Birch-Murnaghan form (default 3; 2 fixes B0' at 4)
  refinements?: int 0..5           calculations at the fitted minimum that may follow the series (default 1)
  tolerance_percent?: number 0.01..5   the minimum counts as found when it lies within this of the volume
                                   calculated last (default 0.1)
}                                  any other field is refused (400)
Volume  { state: "started" | "finished", number: int (from one, in the order of the calculation), of: int
          (volumes of the series proper; higher numbers are calculations at the fitted minimum),
          change_percent: number, refinement: bool,
          volume?: number (bohr^3, from :VOL), energy?: number (Ry), energy_text?: string (as printed in
          :ENE); the last three only when finished }
EquationOfState  { order: 2 | 3, volume: number (V0, bohr^3), volume_angstrom3: number, energy: number (E0, Ry),
          bulk_modulus_gpa: number (with 1 Ry/bohr^3 = 14710.5076 GPa), derivative: number (B0'; 4 for order 2),
          residual: number (root of the mean squared difference between energies and curve, Ry),
          largest_difference: number (Ry), bracketed: bool (the minimum lies between the smallest and the
          largest volume calculated), change_percent: number (the minimum from the volume given),
          lattice: [number; 3] (a, b, c at the minimum, bohr), lattice_angstrom: [number; 3],
          settled: bool (the volume calculated last is the minimum within the tolerance),
          tolerance_percent: number, final: bool (false: a calculation at this minimum follows),
          points: [{ change_percent, volume, energy, difference (curve minus energy, Ry), pressure_gpa (of the
          curve at that volume) }], curve: [[volume, energy]; 61] (the fitted curve, from a tenth of the width
          of the series below its smallest volume to a tenth above its largest) }
```

The job is one job with one directory. Its engine is started with `calculate case -volumes P1,P2,… -eos N
[-refine N] [-vtol T] -init … -scf …` (`job.volume_options` holds these options): after the initialisation the
cycle runs once per volume, each from a new starting density, with the sphere radii, k-mesh and plane-wave
limits of the initialisation; then the fit, and the calculations at its minimum. `max_iterations` and the
convergence limits hold for every volume. The record of events gets `{ event: "volume", state, number, of,
change_percent, refinement, volume?, energy?, energy_text? }` at the beginning and the end of every volume, the
event `iteration` carries `volume: int`, and after the last volume of the series and after every refinement
`{ event: "eos", … }` with the fields of `EquationOfState`. `JobSummary.volumes` counts the volumes that have
converged (null for other jobs); `iterations`, `energy` and `end` are those of all volumes and of the volume
calculated last. Everything shown of the fit — parameters, differences, pressures, the curve — is computed by
the engine; the interface draws it.

A series ends as `failed` before its first cycle if the spheres overlap at its smallest volume, and as
`completed` with `result: "not_converged"` if a cycle does not converge (its energy cannot be fitted). A minimum
outside the volumes calculated is reported (`bracketed: false`) and followed by at most half the width of the
series beyond its edge. Continuing (`POST /jobs/{id}/continue`) keeps the volumes that have converged and
starts the one that was cut off again from its starting density. A band structure and densities of states,
asked for with the job or afterwards, are made at the volume calculated last. The files `case.vol` (volumes and
energies, the input of `eosfit`), `case.outputeos` (the fit in words) and, for every volume,
`case_vol_<change>.struct`, `.scf` and `.clmsum` are among the files of the job.

### Cell shape optimization

`settings.shape_optimization` makes the job a series of ratios c/a at constant volume, with b = a, for
hexagonal and rhombohedral lattices and for tetragonal ones (P, B or F with a = b, right angles and c different
from a; a primitive cell may have any angle between a and b). It is carried like a series of volumes: the engine
is started with `calculate case -coa P1,P2,… [-refine N] [-ctol T] -init … -scf …`, `job.volume_options` holds
these options (its first word, `-coa`, tells the two kinds of series apart), the points are the records
`volume_records` with `vary: "ratio"` and `ratio: number` (c/a of the point; `change_percent` is then the change
of c/a and `volume` stays that of the structure), `JobSummary.volumes` counts them, and the event `iteration`
carries `volume: int`, the number of the ratio. After the last ratio of the series and after every refinement
the record gets `{ event: "shape", … }`, which `JobDetail.shape` returns:

```
ShapeFit  { degree: int (4, or the number of ratios less one if that is smaller),
            coefficients: [number] (of the powers of the change in per cent, from the constant on; Ry),
            change_percent: number | null, ratio: number | null, energy: number | null (the minimum: change of
            c/a, c/a itself, energy in Ry; null if the curve has no minimum between the ratios calculated or
            within half their width beyond), initial_ratio: number (c/a of the structure given),
            residual: number, largest_difference: number (Ry), overdetermined: bool (false: no more points
            than coefficients, the curve passes through every point and the differences are zero),
            bracketed: bool, lattice: [number; 3] | null (a, b, c at the minimum, bohr),
            lattice_angstrom: [number; 3] | null, settled: bool, tolerance_percent: number, final: bool,
            points: [{ change_percent, ratio, volume, energy, difference }],
            curve: [[change_percent, energy]; 61] }
```

The struct files are those of `x optimize` (choice 2), which holds a·b·c and c/a in single precision: the
volume is that of the structure given to seven digits, and so are the lattice parameters at a change of zero.
A series ends as `failed` after the initialisation, before its first cycle, if the lattice is not one of those
above (a cubic lattice among them: its struct file has symmetry operations that another ratio does not have) or
if the spheres overlap at either end of the range. With `position_optimization` the positions are optimized at
every ratio, each time from the positions given. Refinement, continuation, bands and densities of states are
as for a series of volumes. The files `case.outputcoa` (the fit in words) and, for every ratio,
`case_coa_<change>.struct`, `.scf` and `.clmsum` are among the files of the job. The volume is not optimized by
this job.

### Volume and cell shape together

`settings.volume_optimization` and `settings.shape_optimization` together make the job a grid: every volume at
every ratio c/a (choice 8 of `x optimize`), for the lattices of a series of ratios. Bounds on a grid: both
`range_percent` 0.5..15, both `points` 3..9; `order` is refused (no equation of state is fitted); `refinements`
may be given with either and must agree if given with both; `tolerance_percent` of each is its own. With
`position_optimization` the positions are optimized at every point, each time from those given, and the
energy of a point is that of its optimized positions. The engine is started with
`calculate case -volumes P1,… -coa Q1,… [-refine N] [-vtol T] [-ctol T] -init … -scf …`, which is
`job.volume_options` (first word `-volumes`, and `-coa` among them). The points are `volume_records` with
`vary: "both"`, `change_percent` (of the volume), `ratio_change_percent`, `lattice: [a, b, c]` (bohr), `ratio`
and `volume`, in the order of the original: volumes outside, ratios inside. When the grid is through, and after
every refinement, the record gets `{ event: "surface", … }`, which `JobDetail.surface` returns:

```
SurfaceFit { stationary_energy: number (x1, Ry), stationary_lattice: [number; 3] (x3, x3, x5; bohr),
             curvatures: [x2, x4, x6] (Ry/bohr²), eigenvalues: [number; 2] (of [[x2, x6/2], [x6/2, x4]], the
             smaller first), sigma: number (root of the sum of squared differences over the number of points
             less one, as eosfit6 prints it), largest_difference: number, overdetermined: bool (false: six
             points), minimum: bool (both eigenvalues positive),
             energy, lattice, lattice_angstrom, volume, volume_angstrom3, ratio, change_percent,
             ratio_change_percent: of the minimum, all null if the stationary point is not one,
             bracketed: bool (the minimum lies within the volumes and ratios calculated),
             settled: bool, tolerance_percent: number, ratio_tolerance_percent: number, final: bool,
             points: [{ change_percent, ratio_change_percent, lattice, ratio, volume, energy, difference }],
             grid: { changes_percent: [number; 25], ratio_changes_percent: [number; 25],
                     energies: [[number; 25]; 25] (rows: ratios; the surface, for drawing) } }
```

The surface is E = x1 + x2(a-x3)² + x4(c-x5)² + x6(a-x3)(c-x5), the form of `parabolfit_lapw -t 2`; it has no
odd or higher terms and gives no bulk modulus. `JobDetail.eos` and `.shape` are null for such a job. The files
`case.ene` and `case.latparam` (the input of `parabolfit_lapw`), `case.outputvc` (the fit in words) and, for
every point, `case_v+c_<volume><ratio>.struct`, `.scf` and `.clmsum` are among the files of the job; with
`position_optimization` also `case_v+c_<volume><ratio>_relaxed.struct`, the optimized structure of the point
(a series of volumes or of ratios with positions keeps `<name>_relaxed.struct` in the same way).

### Hubbard U

```
Hubbard {
  double_counting: "fll" | "amf" | "hmf"
                                   fully localized limit (default; SIC in WIEN2k), around the mean field,
                                   mean field Hubbard
  shells: [HubbardShell]           at least one; a shell of an atom only once
}
HubbardShell {
  element: string                  every inequivalent atom of this element, or
  atom: number                     one inequivalent atom, from 1 in the order of the struct file the
                                   calculation works on (exactly one of the two)
  shell: "d" | "f"
  u_ev: number                     above 0, at most 30
  j_ev: number                     0 (default) to u_ev
}
```

No value is assumed for U or J. The job runs `wienx calculate … -hubbard ATOM:L:U:J;… -dc SCHEME -init … -scf …`
(`job.hubbard_options`; also given to `-post`, so that band structure and densities of states asked for
afterwards use the orbital potential). The engine resolves the shells after the initialisation, writes
`case.inorb`, `case.indm` and `case.indmc` (U and J in Ry) and records
`{ event: "hubbard", double_counting, method, shells: [{ atom, name, l, shell, u_ev, j_ev, u_ry, j_ry }] }`.
An element that is not in the structure, a d shell below Sc or an f shell below La end the job with that
message. The iterations are those of `runsp_lapw -orb`: the first has no orbital potential yet.
`hubbard` goes with `position_optimization` and with a force limit (the forces contain the term of the orbital
potential), and with `phonons` when every shell is named by `element` (a shell named by `atom` is refused
there: the atoms of a displaced supercell are other ones; the engine then records an event `hubbard` with
`displacement` for every displaced cell). It is refused with `spin_operation` and `fixed_moment`. A shell with U that has a local
orbital of the second kind in `case.in1` ends a job with forces with a message (not validated).

### Phonons

```
Phonons {
  supercell: [n1, n2, n3]          cells along the three vectors the positions of the struct file refer to
                                   (the conventional cell; the rhombohedral cell for lattice R, where the
                                   three numbers must be equal): each 1 to 6
  displacement_angstrom: number    0.001 to 0.2 (default 0.01)
  q_mesh: [m1, m2, m3]             mesh of density of states and thermal properties: each 1 to 60 (default 16)
  max_temperature: number          10 to 5000 K (default 1000); thermal properties from 0 K in steps of 10 K
  cells_at_once: int 1..16         displaced cells calculated at the same time (default 1): the supercells,
                                   and the unit cells of Born charges and Raman activities, each in a
                                   directory of its own with its part of the threads of the job; the memory
                                   estimate of the job is that of so many cycles. The results do not depend on
                                   it. The engine receives it as -at-once N (not for 1). The record then has
                                   an event "cells_at_once" { cells, pending, threads_each }, and the
                                   iterations of the cells follow each other as they end, each with its
                                   "displacement" and numbered through
}
```

`phonons.born_charges: { k_mesh: [k1, k2, k3], dielectric?: number[], dielectric_calculated?: { k_points?,
above_fermi_ry? } }` asks for the Born effective charges as
well (`-born K1,K2,K3`, each 1 to 24; D-066) and, with `dielectric` (one number, the three of the diagonal or the
nine of the symmetric tensor, on the diagonal 1 to 1000; `-epsilon`), for the splitting of the longitudinal modes.
With `dielectric_calculated` instead (not both: 400) the tensor is calculated (`-epsilon calculated -epsilon-k N
-epsilon-de E`; D-068): `k_points` in the whole zone, 10 to 1000000 (the engine takes 5000 if it is missing; the
application always sends one), `above_fermi_ry` 0.5 to 50 (default 4). The dielectric tensor has no default.

`phonons.raman: { k_points, above_fermi_ry?, finer? }` asks for the Raman activities of the modes at the zone centre
(`-raman N [-raman-de E] [-raman-finer M]`; D-073): `k_points` of the dielectric tensor of every displaced unit cell
in the whole zone, 10 to 1000000, no default; `above_fermi_ry` 0.5 to 50 (default 4); `finer` 2 to 15 (the
transitions on a mesh that many times finer by k·p, D-072). With or without `born_charges`: the displaced unit
cells are the same.

The job runs `wienx calculate … -phonons N1,N2,N3 [-displacement Å] [-qmesh M1,M2,M3] [-tmax K] [-born K1,K2,K3
[-epsilon …]] -init … -scf …` (`job.phonon_options`). The engine refuses before anything runs if Phonopy is not found. The unit cell is
initialised with the options given; Phonopy then names the displaced supercells
(`{ event: "phonopy", version, python, versions, space_group, supercell, atoms, primitive_atoms, displacements, distance_angstrom }`),
and each is initialised (k-mesh thinned by the number of cells) and converged with forces (default energy
convergence 0.00001 Ry and `-fc 0.1` unless given):
`{ event: "displacement", number, of, state: "started", atom, vector_angstrom, space_group, operations, inequivalent_atoms, atoms }`,
then `state: "finished"` with `energy` (Ry, as printed), `forces` (eV/Å on every atom of the supercell, in
Phonopy's axes and order), `largest_force_ev_angstrom` and `drift_ev_angstrom` (the mean force taken off).
Iterations carry `displacement: number`. With Born charges the event `phonopy` also has `for_forces`,
`for_born_charges` and `born_mesh`, and `displacements` counts both kinds; the displaced unit cells of the charges
follow those with forces and carry `kind: "born"`: finished, they have `energy`, `occupied_bands`, `phase` (the
whole phase along the three reciprocal vectors, wrapped), `largest_spread` and `phases` (the phase of every string
of k-points, which a continued job reads back; left out of `displacement_records`), and no forces. Before each
the stage `berry` is announced. Then `{ event: "born_charges", charges, dielectric }`. If the dielectric tensor of the
electrons is calculated (`born_charges.dielectric_calculated` of the settings), the event `phonopy` has
`for_dielectric: 1` and one more cell follows, the unit cell as it is, with `kind: "dielectric"`, `kpoints` and
`above_fermi_ry`; before its tensor the stage `dielectric` is announced, and finished it carries `energy` and
`dielectric` (the `CalculatedDielectric` below), which a continued job reads back. If a task of the Phonopy helper
fails (`displacements`, `born`, `results`), the job fails with one line, `Phonopy (task): Exception: message [in
function, line N of phonons.py] [Phonopy V, spglib V, numpy V, Python V]; the traceback is in
phonons_TASK_error.log`; that file (exception, place, the Python that ran, versions, traceback) lies next to the
case, the request `phonons_TASK.json` too, and the same text is in the output of the job. With Raman activities the event
`phonopy` has `unit_cells_for: { born_charges, raman }` and `raman_kpoints`; the displaced unit cells carry
`kind: "raman"` if no Born charges are asked for (else `"born"`), the stage `dielectric` is announced before the
tensor of each, and finished they carry `dielectric` as well (null without Raman activities; `phases` is null
without Born charges). Then `{ event: "raman_derivatives", derivatives }`. At the end stage `phonons` and
`{ event: "phonons", displacements, atoms, lowest_thz, highest_thz, imaginary, dispersion, born_charges, lo_to,
infrared_intensities, raman_activities, dielectric_calculated }`.

`JobSummary` of such a job has `displacements` (finished displaced cells) and `displacements_of` (how many
Phonopy asked for; null before); `JobDetail` has `phonopy` (the event above), `displacement_records` (the last
event of every displaced cell, without `forces`) and `phonons` (the last event). `can_post_process` is false:
the job ends in a displaced supercell. Continuing keeps the displaced cells that had finished.

```
PhononResult {                      case.phonons.json; frequencies in THz, imaginary ones negative
  phonopy: string                   version
  versions: { python, executable, phonopy, spglib, numpy, scipy, h5py, pyyaml }   what ran; absent in older files
  thermal_cutoff_thz: number        modes below it do not enter the thermal properties (0.01: the translations at the zone centre)
  supercell: [n1, n2, n3], atoms, primitive_atoms, displacements, distance_angstrom
  born_charges: false | {           the Born effective charges, if asked for (units of e, Cartesian)
    mesh: [k1, k2, k3], cells       k-mesh of the Berry phases, displaced unit cells calculated
    atoms: [{ atom, name, inequivalent_atom, position, charge: 3x3 }]   every atom of the cell of the struct file
    independent_atoms: number[]     the atoms that were moved; the others follow by symmetry
    sum_rule: { mean: 3x3, largest }   the mean of the tensors over the atoms, which should vanish
    largest_phase_change: number    rad, between a cell forth and the cell back
  }
  dielectric: 3x3 | null            given by the user or calculated (D-068)
  dielectric_given: boolean         true only for a given one
  dielectric_calculated: false | {  CalculatedDielectric: independent particles in the bands of the functional
    tensor: 3x3, axes: string       Cartesian, the axes of the vectors given to Phonopy
    kpoints, irreducible_kpoints, tetrahedra: number
    above_fermi_ry, transitions_up_to_ry, step_ry: number
    spins: [{ spin: null | "up" | "dn", full_bands, bands, gap_ry, fermi_ry, sum_rule_electrons }]
    gap_ry: number                  smallest gap between full and empty bands on the mesh
    sum_rule_electrons: number, valence_electrons: number | null
    approximation: string
  }
  lo_to: null | {                   only with charges and dielectric tensor: the frequencies include the dipole-dipole part
    sum_rule_removed: 3x3           the mean that was taken off every tensor before
    dipole_dipole: "full" | "reciprocal_only" | "unknown"   how the Phonopy that ran interpolates the dipole-dipole part away
                                    from the zone centre (D-075); "reciprocal_only" (Phonopy 2) gives other dispersions,
                                    densities of states and thermal properties than "full" (Phonopy 4), the limits below are the same
    limits: [{ towards: "b1" | "b2" | "b3" | "x" | "y" | "z", direction, frequencies }]   the zone centre approached from a direction
  }
  raman: false | {                  the derivatives of the polarizability that the Raman activities are made from (D-073)
    kpoints, above_fermi_ry: number, finer: number | null     how the dielectric tensor of every displaced cell was made
    transitions_mesh: null | {...}  as in CASE.optics.json, of the first displaced cell, with finer
    cells: number, volume_angstrom3: number
    atoms: [{ atom, name, inequivalent_atom, position, derivative: 3x3x3 }]   [a][b][c]: d(alpha_ab)/d(u_c), angstrom^2
    independent_atoms: [number]
    sum_rule: { mean: 3x3x3, largest, largest_derivative }    the mean over the atoms, which should vanish
    largest_change_of_dielectric: number, smallest_gap_ry: number
    units: "angstrom^2", axes, approximation: string
  }
  intensities: { infrared: boolean, raman: boolean }   infrared ones come with the Born charges (gamma.infrared), Raman
                                    activities with phonons.raman (gamma.raman)
  lowest, highest: number           over path and mesh
  imaginary: boolean                a frequency below imaginary_below (-0.1)
  drift_ev_angstrom: [number]       per displaced cell
  dispersion: { distances: [number], ticks: [{ distance, label }], branches: [[number]] } | null
                                    one axis for the whole usual path; a label "A|B" and two points at one
                                    distance where the path jumps; null for a lattice without a usual path
  dos: { frequencies: [number], total: [number] }      states per THz and primitive cell
  mesh: { divisions, points, lowest, highest }
  thermal: { temperatures: [K], free_energy: [kJ/mol], entropy: [J/(K mol)], heat_capacity: [J/(K mol)] }
                                    per mole of primitive cells
  gamma: { frequencies: [number], point_group: string | null,
           sets: [{ modes: [index], frequency, label: string | null, acoustic: boolean,
                    infrared: boolean | null, raman: boolean | null, intensity?: number, raman_activity?: number }],
           infrared?: {             only with Born charges (D-067); strengths 3x3 Cartesian in e^2/amu
             units: "e^2/amu",
             lines: [{ modes: [index], acoustic, frequency, intensity, strength: 3x3 }]   modes of one frequency together
             modes: [{ frequency, acoustic, intensity, strength: 3x3 }]   the split within a line is arbitrary
             sum_rule_removed: 3x3
             dielectric_of_the_lattice?: 3x3, static_dielectric?: 3x3   only with the dielectric tensor given
             no_static_dielectric?: string },
           raman?: {                only with phonons.raman (D-073); far from resonance
             units: "angstrom^4/amu", tensor_units: "angstrom^2/sqrt(amu)",
             lines: [{ modes: [index], acoustic, frequency, activity, mean_squared, anisotropy_squared,
                       depolarization: number | null, squares: 3x3 }]    activity = 45 a^2 + 7 gamma^2 of a powder;
                                    squares: the squared elements of the Raman tensors summed over the line
             modes: [{ frequency, acoustic, tensor: 3x3, activity, mean_squared, anisotropy_squared,
                       largest_imaginary_part }]     the split within a line is arbitrary
             sum_rule_removed: 3x3x3 } } | null
                                    infrared, raman: allowed by symmetry or not; null without a label
  units: { frequency, cm_per_thz, free_energy, entropy, heat_capacity, per }
}
```

The files `FORCE_SETS`, `phonopy_disp.yaml`, `phonopy_params.yaml` (with the force constants), `case_unit.struct`
and, for every displaced cell, `case_displacement_NNN.struct` and `.scf` are among the files of the job.

### Position optimization

```
PositionOptimization {             all optional
  method: "bfgs" | "lbfgs" | "cg"  how the steps are chosen (default bfgs; cg: conjugate gradients)
  force_threshold_ev_angstrom: number 0.001..1
                                   the positions count as optimized when the largest force on an atom that may
                                   move is below this (default 0.05); the engine takes it in mRy/bohr
                                   (1 mRy/bohr = 0.025711034 eV/Å). A test of its own, next to energy_limit and
                                   charge_limit of the cycles
  max_steps: int 1..500            largest number of geometries (default 40)
  max_displacement_bohr: number 0.01..1
                                   the farthest an atom may move in one step (default 0.2)
  fixed_atoms: [int >= 1]          inequivalent atoms that stay in place, counted from one in the order of the
                                   struct file the calculation works on (after a symmetry search: its result)
  fixed_layer: [number; 2]         lower and upper coordinate z of the struct file, 0..1: every set of
                                   equivalent atoms with an atom in between stays in place
}
Geometry  { state: "started" | "finished", number: int (from one), of: int (max_steps), volume?: int (in a
          series of volumes), displacement: number (the farthest an atom moved in the step to it, bohr),
          energy?: number (Ry), energy_text?: string, largest_force?: number (mRy/bohr, over the atoms that may
          move; if no atom is held, of the forces less net_force), largest_force_ev_angstrom?: number,
          net_force?: [number; 3] | null (if no atom is held: the mean of the calculated forces over all atoms
          of the cell, Cartesian, mRy/bohr; it is an error of the forces, which the optimization does not
          follow; null with an atom held), net_force_size?: number | null (its length),
          net_force_large?: bool | null (that length exceeds the threshold: the forces are not known as well
          as the threshold asks, and the page says so), converged?: bool (that force is below the threshold),
          positions?: [[number; 3]] (first atom of every set, coordinates of the struct file),
          forces?: [[number; 3]] (the total force on it, Cartesian, mRy/bohr) }
Relaxation  { converged: bool, geometries: int, method, threshold: number (mRy/bohr), threshold_ev_angstrom,
          largest_force, largest_force_ev_angstrom, energy: number (Ry, last geometry), energy_change: number
          (last minus first), fixed: [int] (atoms held, from one, with those of the layer),
          net_force?, net_force_size?, net_force_large? (as for a geometry, of the last one),
          positions: [[number; 3]] (every atom of the cell), volume?: int }
```

The engine is started with `calculate case -positions METHOD -fmax F [-steps N] [-maxstep D] [-fix A,…]
[-fixz Z1,Z2] -init … -scf …` (`job.position_options`). Every geometry is one cycle that first converges
energy and charge and then calculates total forces (`wienx scf -fc`); from the second geometry on it starts
from superposed atomic densities. The symmetry of the structure is kept. The record of events gets
`{ event: "geometry", … }` at the beginning and the end of every geometry and `{ event: "relaxation", … }` when
the optimization ends; the event `iteration` carries `geometry: int` and, whenever the iteration printed
forces, `forces: [{ atom, magnitude, local: [number; 3], lattice }]`, `largest_force`, `total_forces: bool`
(false: partial forces without the valence part, no measure of the force) and, when the forces were tested,
`force_converged: bool | null`. A job whose geometries are used up ends as `not_converged` and can be continued:
the geometries that finished are kept and the one cut off starts again. The files `case_start.struct` (the
positions given), `case.struct` (the last geometry), `case.outputmin` (a table) and `case.scf_geometries`
(the records of the cycles before the last) are among the files of the job. Refused before anything runs: an
atom number beyond the atoms of the structure, every atom held (both after the initialisation, as `failed`),
spin-orbit coupling.

### After a calculation has converged

```
PostProcessing {                   all optional, at least band_structure, density_of_states or optical_spectra; meaning and ranges
  band_structure: bool               as the settings of the same names in CalculationSettings
  band_path: string
  band_points: int
  band_weight_atom: int
  band_weight_part: string
  density_of_states: bool
  dos_kpoints: int
  optical_spectra: bool
  optics_kpoints: int
  optics_above_fermi_ry: number
  optics_broadening_ev: number
  optics_shift_ev: number
  optics_drude_ev: number
  optics_finer: int
}                                  any other field is refused (400): nothing of the calculation itself changes
```

The job is the same job: same directory, same record of events, same log (appended). It goes through the queue
again (`queued`, `running`, with the memory check as for any job) and its engine is started with
`calculate case -events ../events.jsonl -post [-bands ...] [-dos ...]`, which runs neither the initialisation nor an
iteration. The record gets `{ event: "post", state: "started", bands: bool, dos: bool }`, the events of the stages
(`stage` is `"bands"` or `"dos"`), and `{ event: "post", state: "finished" }` or
`{ event: "post", state: "failed", message }`; the event `end` of the cycle stays the last `end`, so `result`,
`energy`, `iterations` and `end` of the job do not change.

Afterwards the job is `completed` with `exit_code` 0 again, whatever became of the step:

- done: `message` is empty, and `bands_options` / `dos_options` are those of what was made (what was not asked
  for this time keeps its options and its plot);
- refused by the engine (a lattice without a usual path and no corners, an atom that does not exist, ...):
  `message` is `after the calculation had ended, the band structure was not made: <reason>` (or `the densities of
  states were`, or both), and the options and plots of before stay;
- cancelled (`POST /jobs/{id}/cancel`): `message` is `the band structure was cancelled` (and so on);
- the application ended first: `message` is `... not made: the application ended first`.

`POST /jobs/{id}/stop` answers 400 while such a run is under way: there is no iteration to end after. A run that
was ended from outside can leave files of the k-mesh of the cycle under names ending in `.of_the_mesh`; the next
run of the engine in that directory (another request, `wienx bands`, `wienx dos`, the cycle) brings them back
before it does anything else.

### Continuing

A continued job is the same job: same directory, same record of events, same log (appended). The engine is
started with `-continue`. If the initialisation had finished it is kept, else everything is done again from
the struct file that was given. The cycle starts from the density of the last iteration that finished, with a
new history of the mixer and with as many iterations to go as `max_iterations` says; iterations are numbered
on. The record gets `{ event: "continued", iterations_before: int, initialisation: "kept" | "repeated" }`,
and `stage`, `program`, `result` and `end` describe the run that goes on. Settings cannot be changed when a
job is continued.

The history of the mixer is kept (`mixer_history: "kept"` in the `continued` event, else `"new"`) if the run
before had ended by itself after a whole iteration: asked to stop, or out of iterations.

How many jobs run at the same time is the setting `concurrent_jobs` (1 to 64, default 1). A change applies at
once: a larger number starts waiting jobs, a smaller one lets running jobs end. The threads of a job are fixed
when it is submitted: with one job at a time the setting `thread_budget` (none: the choice of the engine),
with several `thread_budget` (none: the logical cores) divided by `concurrent_jobs`, at least 1.

The memory check (STATUS.md has the rules in full): a queued job starts beside running ones only when the
memory of each of them is known (the engine has given its estimate after the initialisation, or an iteration
is finished) and the memory suffices for what the job is expected to need, within the setting
`memory_limit_bytes` (all jobs together) and within what the machine has available; until then it stays
`queued` with the reason in `message` ("waits for memory: …", "waits until …"). If running jobs exceed the
limit or exhaust the machine, or their estimates say that they will, the one started last is ended and queued
again (`displaced` is raised, it is continued later); a job that exceeds the limit alone becomes `failed`
with a message that begins "ended by the memory check" (only on what it holds, never on an estimate). A
change of the limit applies within half a second.

An antiferromagnet (`spin_operation`): after the initialisation the record of events has
`{ event: "afminput", operation: string, used: { rotation: [[int; 3]; 3], translation: [f64; 3] } }` (`used`: the
operation the rules are made for, the one given or the one found), written once the rules `case.inclmcopy` are there; `lapw1` and `lapw2`
are then reported for spin up only, and `clmcopy` twice in every iteration.

The estimate: after the initialisation the engine writes
`{ event: "estimate", memory_bytes: int, largest: "lapw0" | "lapw1" | "lapw2" | "mixer", mesh: [int; 3],
matrix_size: int, complex: bool, spin_polarized: bool, k_points: int, eigenvalues_assumed: int,
k_points_at_once: int }` into the
record of the job (`k_points_at_once`: how many k-points `lapw1` is expected to work on at the same time, from
the threads of the job and the memory that is free; its memory grows with it)
(`wienx estimate CASE` prints the same for a directory). `spin_polarized`: the directory holds the densities of
both spins; the cycle then runs `lapw1`, `lapw2` and `lcore` once for each spin, and the record names each of
these programs twice in an iteration, with `spin: "up"` or `"dn"` in the event `program` (DECISIONS D-042);
`program` of `JobSummary` is then for instance `lapw1 -up`. `estimated_memory_bytes` of `JobSummary` is its
`memory_bytes`, of the last run; null before the initialisation has finished and for an engine that gives
none. The engine of a job is started with `WIENX_MEMORY_LIMIT` (bytes) in its environment when a memory limit
is set, and with `MALLOC_MMAP_THRESHOLD_=1048576` unless the
variable is set already (D-038).

Not available yet: pause, priorities, results beyond the files of the calculation.

### DensityOfStates

```
unit: "eV"                         energies relative to the Fermi energy
density_unit: string               "states/eV", or "states/eV per spin" for a spin-polarized calculation
fermi_energy_ry: number            the Fermi energy of case.qtl (five decimals)
k_points: int                      inequivalent k-points of the mesh
own_mesh: bool                     whether the mesh was made for the densities of states alone (dos_kpoints)
window: [number, number]           lower and upper end asked for, eV relative to the Fermi energy. The energies
                                   of a spin can end below the upper end: tetra ends a curve where the highest
                                   band that every k-point has begins
eigenvalues_above_fermi_ry: number | null
                                   on a mesh of its own: up to how many Ry above the Fermi energy lapw1
                                   computed eigenvalues (the limit of case.in1, raised by 1.5 Ry up to three
                                   times while the curves would end below the upper end); null on the mesh
                                   of the cycle
spins: [{
  spin: "up" | "dn" | null         null without spin polarization
  energies: [number]               the mesh; it ends at the bottom of the highest band computed, as tetra cuts it
  columns: [{
    heading: string                the heading of the column in case.dos1
    atom: int | null               0: all states; else the number of the inequivalent atom
    name: string | null            name of the atom in the struct file
    part: "total"|"s"|"p"|"d"|null which part of the charge inside the sphere
    atoms_counted: int | null      the total of an atom counts all its equivalent atoms (this many), a part one
                                   sphere, as in case.qtl of WIEN2k
    density: [number]              at every energy, smoothed as asked (tetrahedron method)
  }]                               atom, name, part, atoms_counted are null if wienx dos read a case.int of the
                                   user (-int); a job never does
}]
```

The setting `density_of_states: bool` (default false) of a new calculation asks for it; the job then carries
`dos_options` (the options of `wienx dos`, or null), `stage` is `"dos"` while they are made, and the record of
events has `{"event":"stage","stage":"dos"}` and `{"event":"dos","seconds":…}` before the event `end`, after
those of the band structure if both were asked for.

### OpticalSpectra

The setting `optical_spectra: bool` asks for them; the job then carries `optics_options` (the options of `wienx
optics`, or null), `stage` is `"optics"` while they are made, and the record of events has
`{"event":"stage","stage":"optics"}` and `{"event":"optics","seconds":…}`, after those of the band structure and
the densities of states. The event `post` has `optics: bool` beside `bands` and `dos`.

```
energies_ev: [number]              photon energies, up to complete_up_to_ev
components: [{
  label: string                    the components equal by symmetry as one, such as "xx = yy = zz"
  members: [string]                of "xx", "yy", "zz", "xy", "xz", "yz"
  diagonal: bool                   off-diagonal components are present only if they are not zero
  epsilon_re, epsilon_im: [number] the dielectric function at every energy
  conductivity: [number]           real part of the optical conductivity, units.conductivity
  static: number | null            real part at zero frequency without broadening; null for a metal or with a shift
  plasma_frequency_ev: number | null   for a metal, diagonal components: calculated from the bands at the Fermi
                                   energy, the spins added; null otherwise
  absorption, loss, refractive_index, extinction, reflectivity: [number]
                                   only for diagonal components; absorption in units.absorption, reflectivity at
                                   normal incidence, loss = -Im 1/epsilon
}]
units: { energy: "eV", conductivity: "1/(Ohm cm)", absorption: "10^4/cm" }
axes: string                       the Cartesian axes of the components
kpoints: int                       as asked for, in the whole zone: the k-points of lapw1
irreducible_kpoints, tetrahedra: int       of those k-points
above_fermi_ry: number
complete_up_to_ev: number          above_fermi_ry in eV: up to here every transition is counted
transitions_up_to_ev: number       the widest transition that entered the Kramers-Kronig relation and the sum rule
broadening_ev, shift_ev: number
metal: bool                        bands filled in part on this mesh
plasma_frequency_mesh: null | {    for a metal: the finer mesh the plasma frequency was summed on (D-071); null if
                                   it was summed on the k-points themselves (-refine 1, or a mesh fine enough)
  refinement: number               times finer along each reciprocal vector
  divisions: [number, number, number], kpoints, irreducible_kpoints, tetrahedra, bands: number
  fermi_ry: number                 Fermi energy of the bands of this mesh
  states_up_to_ry_above_fermi: number         the states of k·p
  rms_difference_at_neighbours_ry: number     bands of k·p against the eigenvalues of the neighbouring k-points,
                                              within neighbours_compared_within_ry_of_fermi of the Fermi energy
  rms_difference_wanted_ry: number, neighbours_met: bool      false: more k-points are needed, the page says so
  largest_difference_at_neighbours_ry, largest_difference_at_neighbours_unfitted_ry: number
  eigenvalues_compared: number, largest_step_from_a_kpoint_per_bohr: number
}
transitions_mesh: null | {         the finer mesh the transitions between the bands were summed on, if optics_finer
                                   (-finer M) asked for one (D-072); null otherwise. The fields of
                                   plasma_frequency_mesh without bands and neighbours_compared_within_ry_of_fermi;
                                   states_up_to_ry_above_fermi is above_fermi_ry + 1, the bands are compared up to
                                   bands_compared_up_to_ry_above_fermi, rms_difference_wanted_ry is 0.007; fermi_ry,
                                   gap_ev, metal and the occupations of spins are those of this mesh
}
intraband: bool                    whether the Drude term of the electrons at the Fermi energy is part of the curves
drude_damping_ev: number | null    the damping that was given for it
gap_ev: number | null              the gap of the bands on this mesh; null for a metal
spins: [{ spin, bands, bands_with_electrons, full_bands, fermi_ry, gap_ry, sum_rule_electrons,
          plasma_frequency_squared_ev2 (x, y, z; what the result is made of), plasma_frequency_squared_on_the_mesh_ev2
          (with a finer mesh: the value on the k-points themselves), plasma_frequency_squared_as_joint_ev2 (as joint
          with switch 6 has it from case.mat_diag), bands_at_fermi, degenerate_states_averaged }]
sum_rule_electrons, valence_electrons: number
approximation: string              what the spectra leave out, in words
```

### BandStructure

```
unit: "eV" | "Ry"                  eV: energies relative to the Fermi energy of the cycle
fermi_level: number                where the Fermi energy lies on the energy axis (0 with eV)
fermi_energy_ry: number            the Fermi energy of the last iteration, as in case.scf
window: [number, number]           range of the energy axis, as in case.insp
weight: { atoms: [int], part: string } | null
                                   what weights the bands, if anything: the atoms and the heading of the column
                                   of case.qtl ("tot", "s", "p", "d", "f", "PX", ...)
spins: [{
  spin: "up" | "dn" | null         null without spin polarization
  distance: [number]               of every k-point from the first one along the path, 1/bohr; a jump counts as
                                   three steps, as spaghetti of WIEN2k draws it
  ticks: [{ distance, label }]     the ends of the straight lines of the path; label is the name of the k-point
                                   (with ' for the image of a corner on a line added for the crystal, D-056)
  jumps: [int]                     indices (from 0) of the k-points after which the path jumps
  first_band: int                  number of the first band given, counted from 1
  bands: [[number]]                energy of every band at every k-point; bands are numbered by energy at each
                                   k-point and are not followed through crossings (links does that)
  weights: [[number]] | null       with weight: for every band and k-point the share of the state (0 to 1) that
                                   is this charge inside one sphere of the atom ("tot": inside all its
                                   equivalent spheres), summed over the atoms, the mean over degenerate states
  links: [[int | null]] | null     where the irreducible representations of the states were found: for every
                                   k-point but the last and every band the band (index into bands, from 0) of the
                                   next k-point that it goes on as, by the compatibility of the representations
                                   as spaghetti of WIEN2k draws its lines; null where no line is drawn (over a
                                   jump, or to a band that is not given). null or absent (files of older
                                   versions; irrep or the relations failed): join the bands in their order
  symmetry: [{ group: string, labels: [string] }] | null
                                   with the representations: for every k-point its point group ("Oh", "C4v",
                                   "Nop" where irrep gives no names) and for every band the name of its
                                   representation in the numbering of Koster et al. ("G1", "G5+", a sum such as
                                   "G1 + G3" for states that happen to have one energy; "" for none)
}]
```

The job carries `bands_options` (the options of `wienx bands`, or null), and `stage` of a job summary is
`"bands"` while the band structure is made. The record of events has `{"event":"stage","stage":"bands"}` and
`{"event":"bands","seconds":…}` before the event `end`.
