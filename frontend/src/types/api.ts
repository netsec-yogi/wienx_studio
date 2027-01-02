// Mirrors wienx/API_CONTRACTS.md (v1). Field names are snake_case exactly as the
// backend sends them. Lengths in ångström, angles in degrees, times RFC 3339 UTC.

export type Vec3 = [number, number, number];
export type Mat3 = [Vec3, Vec3, Vec3];

export interface Lattice {
  /** Rows a, b, c in Cartesian ångström. */
  vectors: Mat3;
}

export interface Site {
  label: string;
  element: string;
  fractional: Vec3;
}

export interface Structure {
  name: string;
  lattice: Lattice;
  sites: Site[];
}

export interface CellParameters {
  a: number;
  b: number;
  c: number;
  alpha: number;
  beta: number;
  gamma: number;
}

export type Severity = "error" | "warning" | "info";

export interface Issue {
  severity: Severity;
  code: string;
  message: string;
  explanation: string;
  /** Indices into Structure.sites. */
  sites: number[];
}

export interface SpeciesCount {
  element: string;
  atomic_number: number;
  count: number;
}

export interface ReportSummary {
  formula: string;
  site_count: number;
  species: SpeciesCount[];
  cell: CellParameters;
  /** Å^3 */
  volume: number;
  /** g/cm^3 */
  density: number | null;
  min_distance: null | { value: number; sites: [number, number] };
}

export interface ReportSite {
  atomic_number: number | null;
  cartesian: Vec3;
}

export interface Report {
  valid: boolean;
  issues: Issue[];
  /** null when the lattice itself is invalid. */
  summary: ReportSummary | null;
  sites: ReportSite[];
}

export interface Checked {
  structure: Structure;
  report: Report;
}

export interface SymmetryOperation {
  rotation: [[number, number, number], [number, number, number], [number, number, number]];
  translation: Vec3;
  xyz: string;
}

export interface SymmetryReport {
  /** Å */
  tolerance: number;
  operation_count: number;
  point_group_order: number;
  /** Pure lattice translations inside the cell (1 = primitive). */
  translation_count: number;
  centrosymmetric: boolean;
  operations: SymmetryOperation[];
  /** Sets of symmetry-equivalent site indices. */
  orbits: number[][];
  notes: string[];
}

export interface Project {
  id: string;
  name: string;
  material: string;
  description: string;
  path: string;
  created_at: string;
  modified_at: string;
  archived: boolean;
  has_structure: boolean;
  formula: string | null;
  site_count: number | null;
  calculation_count: number;
}

export interface Element {
  atomic_number: number;
  symbol: string;
  name: string;
  /** u */
  mass: number;
  /** Å */
  covalent_radius: number | null;
}

export type ThemeSetting = "system" | "light" | "dark";
export type DensitySetting = "standard" | "comfortable" | "compact";
export type ExecutionProfile = "safe" | "balanced" | "performance" | "custom";

export interface Settings {
  theme: ThemeSetting;
  density: DensitySetting;
  execution_profile: ExecutionProfile;
  thread_budget: number | null;
  memory_limit_bytes: number | null;
  /** How many calculations run at the same time; the threads are shared out between them. */
  concurrent_jobs: number;
  /** Å */
  symmetry_tolerance: number;
  onboarding_done: boolean;
}

export interface Resources {
  cpu: {
    vendor: string;
    model: string;
    architecture: string;
    sockets: number;
    physical_cores: number;
    logical_cores: number;
    simd: string[];
    frequency_mhz: number | null;
  };
  memory: {
    total_bytes: number;
    available_bytes: number;
    swap_total_bytes: number;
    swap_free_bytes: number;
    /** cgroup limit when one applies */
    limit_bytes: number | null;
  };
  numa: { id: number; cpus: string; memory_total_bytes: number | null }[];
  disks: { purpose: string; path: string; total_bytes: number; available_bytes: number }[];
  gpus: { name: string }[];
  libraries: { name: string; found: boolean; detail: string }[];
  usage: {
    /** System-wide average since the previous call; null on the first. */
    cpu_percent: number | null;
    per_core_percent: number[];
    load_average: Vec3;
    process_rss_bytes: number;
    process_threads: number;
  };
  measured_at: string;
}

export interface VerificationTest {
  id: string;
  name: string;
  description: string;
  quantity: string;
  status: "passed" | "failed";
  measured: number;
  tolerance: number;
}

export interface Verification {
  backend: string;
  started_at: string;
  duration_ms: number;
  tests: VerificationTest[];
}

export type FeatureStatus =
  | "planned"
  | "in_development"
  | "implemented"
  | "implemented_not_validated"
  | "experimental"
  | "validated"
  | "production"
  | "unsupported";

export interface Feature {
  id: string;
  area: string;
  name: string;
  status: FeatureStatus;
  interface: "gui" | "cli" | "none";
  note: string;
}

export interface Health {
  status: "ok";
  version: string;
  data_dir: string;
}

export interface ProjectCreate {
  name: string;
  material?: string;
  description?: string;
}

export interface ProjectPatch {
  name?: string;
  material?: string;
  description?: string;
  archived?: boolean;
}

export type ImportFormat = "cif" | "wien2k-struct";

export interface ImportRequest {
  format: ImportFormat;
  filename: string;
  content: string;
}

export interface ImportResult {
  structure: Structure;
  report: Report;
  notes: string[];
}

export interface ExportResult {
  filename: string;
  content: string;
}

export type Operation =
  | { type: "set_cell_parameters"; cell: CellParameters }
  | { type: "set_lattice_vectors"; vectors: Mat3; keep: "fractional" | "cartesian" }
  | { type: "add_site"; element: string; label?: string; fractional: Vec3 }
  | { type: "remove_site"; index: number }
  | { type: "move_site"; index: number; fractional: Vec3 }
  | { type: "move_site"; index: number; cartesian: Vec3 }
  | { type: "set_element"; index: number; element: string }
  | { type: "set_label"; index: number; label: string }
  | { type: "rename"; name: string }
  | { type: "supercell"; repeat: [number, number, number] }
  | { type: "wrap" }
  | { type: "add_vacuum"; thickness: Vec3; centre: boolean }
  | { type: "remove_sites"; indices: number[] }
  | { type: "duplicate_sites"; indices: number[]; shift: Vec3 }
  | { type: "translate_sites"; indices: number[]; shift: Vec3; cartesian: boolean }
  | { type: "set_elements"; indices: number[]; element: string };

/** Atoms at the same height along a lattice vector. */
export interface Layer {
  /** Å above the face of the cell through the origin, along the normal of that face. */
  height: number;
  sites: number[];
}

export interface Layers {
  /** 0, 1 or 2: the layers are stacked along a, b or c. */
  axis: number;
  /** Distance between the two faces of the cell that this vector connects, Å. */
  spacing: number;
  layers: Layer[];
}

export type ErrorCode =
  | "bad_request"
  | "not_found"
  | "conflict"
  | "invalid_structure"
  | "unsupported"
  | "storage"
  | "internal";

// Calculations (jobs). Energies and distances are text exactly as the engine prints them.

export type JobState = "queued" | "running" | "completed" | "failed" | "cancelled" | "interrupted";
export type JobResult = "converged" | "not_converged" | "stopped" | "failed";

export interface Job {
  id: string;
  project_id: string;
  name: string;
  state: JobState;
  /**
   * Why the job failed or was interrupted, or why it waits in the queue for memory; of a completed job, why a band
   * structure or densities of states asked for afterwards were not made; empty otherwise.
   */
  message: string;
  created_at: string;
  started_at: string | null;
  finished_at: string | null;
  init_options: string[];
  /** The settings the calculation was asked for with, as they were given; absent or null in jobs made before they were kept. */
  settings?: CalculationSettings | null;
  /** Options of the band structure that follows the cycle; null if none was asked for. Absent in jobs of older versions. */
  bands_options?: string[] | null;
  /** Options of the densities of states that follow the cycle; null if none were asked for. Absent in jobs of older versions. */
  dos_options?: string[] | null;
  /** Options of the optical spectra that follow the cycle; null if none were asked for. Absent in jobs of older versions. */
  optics_options?: string[] | null;
  /** Options of the series of volumes, if the calculation is one (equation of state); null or absent otherwise. */
  volume_options?: string[] | null;
  /** Options of the optimization of the atomic positions, if the calculation does one; null or absent otherwise. */
  position_options?: string[] | null;
  /** Options of the orbital potential (Hubbard U), if the calculation has one: -hubbard atom:l:U:J;… -dc scheme, U and J in eV. */
  hubbard_options?: string[] | null;
  /** Options of a phonon calculation, if it is one: -phonons n1,n2,n3 and what was given of -displacement, -qmesh, -tmax. */
  phonon_options?: string[] | null;
  /** While the job is queued or running only for a band structure, densities of states or optical spectra asked for afterwards: their options. */
  post?: { bands_options: string[] | null; dos_options: string[] | null; optics_options?: string[] | null } | null;
  /** How many times the engine was started only for what follows the calculation. */
  post_runs?: number;
  scf_options: string[];
  set_radii: boolean;
  find_symmetry: boolean;
  symmetry_tolerance: string | null;
  /** The operation between the spins of an antiferromagnet whose spin down follows from spin up, if it is one. */
  spin_operation?: string | null;
  from_structure: boolean;
  threads: number | null;
  pid: number | null;
  exit_code: number | null;
  /** How many times the job was continued after it had ended before its time. */
  continued: number;
  /** Whether the running job was asked to end after the iteration it is in. */
  stop_requested: boolean;
  /** What the process of the job used, measured by the backend; null if it never ran long enough. */
  usage: JobUsage | null;
  /** How many times the job was ended and put back in the queue because the memory did not suffice. */
  displaced: number;
}

export interface JobUsage {
  /** Processor time of all threads, user and system, all runs of the job together. */
  cpu_seconds: number;
  cpu_seconds_earlier: number;
  /** Largest resident memory of the process over all runs. */
  peak_memory_bytes: number;
  /** Resident memory now; null when the process does not run. */
  memory_bytes: number | null;
  live_threads: number | null;
}

export interface JobSummary {
  job: Job;
  /** Run time of the process, measured by the backend; null if it never started. */
  elapsed_seconds: number | null;
  /** Whether the calculation ended before its time, or without converging, and can go on from what it left. */
  can_continue: boolean;
  /** Whether the calculation has converged, so that a band structure or densities of states can be asked for now. */
  can_post_process: boolean;
  /** Whether the job is queued or running only for a band structure or densities of states asked for afterwards. */
  post_processing: boolean;
  /** What the engine expects the cycle to hold at most, estimated after the initialisation; null before. */
  estimated_memory_bytes: number | null;
  stage: "init" | "scf" | "bands" | "dos" | "optics" | "phonons" | null;
  /** Program of the cycle that runs now. */
  program: string | null;
  /** Iteration that began last. */
  cycle: number | null;
  /** Finished iterations. */
  iterations: number;
  /** Of a series of volumes: how many volumes have converged; null for other calculations. */
  volumes?: number | null;
  /** Of an optimization of the atomic positions: how many geometries are finished; null for other calculations. */
  geometries?: number | null;
  /** Of a phonon calculation: how many displaced supercells are finished; null for other calculations. */
  displacements?: number | null;
  /** Of a phonon calculation: how many displaced supercells Phonopy asked for; null before it has. */
  displacements_of?: number | null;
  /** The largest force of the last iteration that printed forces, mRy/bohr, in the local coordinates of the atoms. */
  largest_force?: number | null;
  energy: string | null;
  distance: string | null;
  result: JobResult | null;
}

export interface IterationRecord {
  number: number;
  energy: string | null;
  distance: string | null;
  fermi_energy?: string | null;
  /** Spin moment of the cell in Bohr magnetons; only of a spin-polarized calculation. */
  moment?: string | null;
  /** null: this test was not asked for. */
  energy_converged?: boolean | null;
  charge_converged?: boolean | null;
  energy_change?: string;
  seconds?: number;
  /** Of a series of volumes: the number of the volume the iteration belongs to. */
  volume?: number;
  /** Of an optimization of the atomic positions: the number of the geometry the iteration belongs to. */
  geometry?: number;
  /** The largest force the iteration printed, mRy/bohr; absent if no atom has a free coordinate. */
  largest_force?: number;
  /** Whether these forces contain the valence part: before that they are partial and no measure of anything. */
  total_forces?: boolean;
  /** Only when the forces were tested (a limit for them was given); null: not tested in this iteration. */
  force_converged?: boolean | null;
}

/** A geometry of an optimization of the atomic positions, as the engine recorded it last. */
export interface GeometryRecord {
  state: "started" | "finished";
  /** Counted from one. */
  number: number;
  /** The largest number of geometries. */
  of: number;
  /** In a series of volumes: the number of the volume. */
  volume?: number;
  /** The farthest an atom moved in the step to this geometry, bohr. */
  displacement: number;
  energy?: number;
  energy_text?: string | null;
  /** The largest total force on an atom that may move, mRy/bohr and eV/Å; if no atom is held, of the forces less their mean over all atoms of the cell. */
  largest_force?: number;
  largest_force_ev_angstrom?: number;
  /** If no atom is held: the mean of the calculated forces over all atoms of the cell, Cartesian, mRy/bohr. It is an error of the forces and is not followed. */
  net_force?: [number, number, number] | null;
  /** The length of that mean force, mRy/bohr, and whether it exceeds the threshold for the largest force: the forces are then not known as well as the threshold asks. */
  net_force_size?: number | null;
  net_force_large?: boolean | null;
  /** Whether that force is below the threshold. */
  converged?: boolean;
  /** The first atom of every set of equivalent atoms, in the coordinates of the struct file. */
  positions?: [number, number, number][];
  /** The total force on it, Cartesian, mRy/bohr. */
  forces?: [number, number, number][];
}

/** How an optimization of the atomic positions ended, as the engine recorded it. */
export interface RelaxationRecord {
  converged: boolean;
  geometries: number;
  method: "bfgs" | "lbfgs" | "cg";
  /** mRy/bohr. */
  threshold: number;
  threshold_ev_angstrom: number;
  largest_force: number;
  largest_force_ev_angstrom: number;
  /** Total energy of the last geometry and its difference from the first, Ry. */
  energy: number;
  energy_change: number;
  /** Inequivalent atoms that were held in place, counted from one. */
  fixed: number[];
  /** As for a geometry: the mean force of the last geometry, if no atom is held. */
  net_force?: [number, number, number] | null;
  net_force_size?: number | null;
  net_force_large?: boolean | null;
  /** Every atom of the cell in the last geometry, in the coordinates of the struct file. */
  positions: [number, number, number][];
  volume?: number;
}

/** A volume of a series, as the engine recorded it last. */
export interface VolumeRecord {
  state: "started" | "finished";
  /** Counted from one, in the order of the calculation. */
  number: number;
  /** Volumes of the series proper; numbers above it are calculations at the fitted minimum. */
  of: number;
  change_percent: number;
  refinement: boolean;
  /** "ratio": a point of a series of ratios c/a at constant volume; the change is then that of c/a. "both": a point of a grid of volumes and ratios. */
  vary?: "volume" | "ratio" | "both";
  /** Of a series of ratios: which ratio, c/a or b/a. */
  axis?: "c/a" | "b/a" | null;
  /** Of a series of ratios or a grid: c/a of this point. */
  ratio?: number | null;
  /** Of a grid: the change of c/a in per cent (change_percent is that of the volume), and a, b, c of the point in bohr. */
  ratio_change_percent?: number;
  lattice?: [number, number, number];
  /** bohr³, from the :VOL line; only when finished. */
  volume?: number;
  energy?: number;
  /** The total energy as printed in case.scf. */
  energy_text?: string | null;
}

/** The Birch-Murnaghan fit of a series of volumes, as the engine made it. Energies in Ry, volumes in bohr³. */
export interface EquationOfState {
  order: 2 | 3;
  volume: number;
  volume_angstrom3: number;
  energy: number;
  bulk_modulus_gpa: number;
  derivative: number;
  /** Root of the mean squared difference between the energies and the curve. */
  residual: number;
  largest_difference: number;
  /** Whether the minimum lies between the smallest and the largest volume calculated. */
  bracketed: boolean;
  /** The minimum, in per cent from the volume of the structure given. */
  change_percent: number;
  /** a, b, c at the minimum, bohr. */
  lattice: [number, number, number];
  lattice_angstrom: [number, number, number];
  /** Whether the volume calculated last is the minimum within the tolerance. */
  settled: boolean;
  tolerance_percent: number;
  /** false: a calculation at the minimum of this fit follows. */
  final: boolean;
  points: { change_percent: number; volume: number; energy: number; difference: number; pressure_gpa: number }[];
  /** The fitted curve: volume and energy at 61 volumes. */
  curve: [number, number][];
}

/** The polynomial fitted to the energies of a series of ratios c/a, as the engine made it. Energies in Ry, changes in per cent of c/a. */
export interface ShapeFit {
  /** The ratio the series varies; absent in records from before b/a could be varied: c/a. */
  axis?: "c/a" | "b/a";
  /** What stays beside the volume: "b = a", or the other ratio as given if a and b differ. */
  constant?: "b = a" | "b/a" | "c/a";
  degree: number;
  /** Coefficients of the powers of the change, from the constant on. */
  coefficients: number[];
  /** The minimum: change of c/a, the ratio itself and the energy there; null if the curve has none within reach of the ratios calculated. */
  change_percent: number | null;
  ratio: number | null;
  energy: number | null;
  /** c/a of the structure given. */
  initial_ratio: number;
  residual: number;
  largest_difference: number;
  /** false: no more points than coefficients, the curve passes through every point. */
  overdetermined: boolean;
  bracketed: boolean;
  /** a, b, c at the minimum, bohr. */
  lattice: [number, number, number] | null;
  lattice_angstrom: [number, number, number] | null;
  settled: boolean;
  tolerance_percent: number;
  final: boolean;
  points: { change_percent: number; ratio: number; volume: number; energy: number; difference: number }[];
  /** The fitted curve: change and energy at 61 changes. */
  curve: [number, number][];
}

/** The harmonic surface fitted to the energies of a grid of volumes and ratios, as the engine made it: E = x1 + x2(a-x3)² + x4(c-x5)² + x6(a-x3)(c-x5), Ry and bohr. */
export interface SurfaceFit {
  /** x1, and a (= b) and c at the stationary point (x3, x3, x5). */
  stationary_energy: number;
  stationary_lattice: [number, number, number];
  /** x2, x4, x6. */
  curvatures: [number, number, number];
  /** Of [[x2, x6/2], [x6/2, x4]], the smaller first; both positive for a minimum. */
  eigenvalues: [number, number];
  /** Root of the sum of squared differences over the number of points less one, as eosfit6 prints it. */
  sigma: number;
  largest_difference: number;
  /** false: six points for six parameters. */
  overdetermined: boolean;
  /** Whether the stationary point is a minimum; the fields below are null if it is not. */
  minimum: boolean;
  energy: number | null;
  lattice: [number, number, number] | null;
  lattice_angstrom: [number, number, number] | null;
  volume: number | null;
  volume_angstrom3: number | null;
  ratio: number | null;
  /** The minimum from the structure given: change of the volume and of c/a, per cent. */
  change_percent: number | null;
  ratio_change_percent: number | null;
  bracketed: boolean;
  settled: boolean;
  tolerance_percent: number;
  ratio_tolerance_percent: number;
  final: boolean;
  points: { change_percent: number; ratio_change_percent: number; lattice: [number, number, number]; ratio: number; volume: number; energy: number; difference: number }[];
  /** The surface on a grid: energies[row][column] at ratio_changes_percent[row] and changes_percent[column]. */
  grid: { changes_percent: number[]; ratio_changes_percent: number[]; energies: number[][] };
}

export interface JobEnd {
  result: JobResult;
  energy?: string | null;
  fermi_energy?: string | null;
  gap_ev?: string | null;
  /** Spin moment of the cell in Bohr magnetons; only of a spin-polarized calculation. */
  moment?: string | null;
  message?: string;
}

export interface JobDetail extends JobSummary {
  iteration_records: IterationRecord[];
  end: JobEnd | null;
  /** Of a series of volumes: every volume begun, in the order of the calculation. */
  volume_records?: VolumeRecord[];
  eos?: EquationOfState | null;
  /** Of a series of ratios c/a: the last fit. */
  shape?: ShapeFit | null;
  /** Of a grid of volumes and ratios: the last fitted surface. */
  surface?: SurfaceFit | null;
  /** Of an optimization of the atomic positions: every geometry begun, in the order of the calculation. */
  geometry_records?: GeometryRecord[];
  relaxation?: RelaxationRecord | null;
  /** Of a phonon calculation: what Phonopy asked for. */
  phonopy?: PhonopyRecord | null;
  /**
   * Of a calculation with radii given by hand or a factor for nn: the spheres as its initialisation left them, with their
   * neighbours (in a series of volumes, those of the volume initialised last). No estimates of setrmt here.
   */
  spheres?: SpheresRecord | null;
  /** Of a phonon calculation: every displaced supercell that was begun. */
  displacement_records?: DisplacementRecord[];
}

/** An optimization of the atomic positions at fixed cell, until the forces are below a threshold. */
export interface PositionOptimization {
  method?: "bfgs" | "lbfgs" | "cg";
  /** The largest force on an atom that may move at which the positions count as optimized. */
  force_threshold_ev_angstrom?: number;
  /** The largest number of geometries. */
  max_steps?: number;
  /** The farthest an atom may move in one step. */
  max_displacement_bohr?: number;
  /** Inequivalent atoms that stay in place, counted from one in the order of the struct file. */
  fixed_atoms?: number[];
  /** A layer whose atoms stay in place: lower and upper coordinate z of the struct file. */
  fixed_layer?: [number, number];
}

/** One shell with an orbital potential: named by an element (all its atoms) or by the number of one inequivalent atom. */
/** What Phonopy made of the structure: the supercell and its displacements. */
export interface PhonopyRecord {
  version: string;
  space_group: string;
  supercell: [number, number, number];
  /** Atoms of the supercell and of the primitive cell. */
  atoms: number;
  primitive_atoms: number;
  displacements: number;
  distance_angstrom: number;
  /** With Born effective charges: how many of the displaced cells are supercells with forces, how many unit cells for
   * the charges, and the k-mesh of their Berry phases. */
  for_forces?: number;
  for_born_charges?: number;
  /** 1 if the dielectric tensor of the electrons is calculated in one more unit cell, else 0. */
  for_dielectric?: number;
  born_mesh?: [number, number, number] | null;
  /** What the displaced unit cells are for; absent in records of older versions (then: the Born charges). */
  unit_cells_for?: { born_charges: boolean; raman: boolean };
  /** k-points of the dielectric tensor of every displaced unit cell, with Raman activities. */
  raman_kpoints?: number | null;
}

/** The dielectric tensor of the electrons at zero frequency as the engine calculated it: independent particles in the
 * bands of the functional (no local fields, no excitons). */
export interface CalculatedDielectric {
  tensor: number[][];
  axes: string;
  kpoints: number;
  irreducible_kpoints: number;
  tetrahedra: number;
  above_fermi_ry: number;
  transitions_up_to_ry: number;
  /** The smallest gap between full and empty bands on the mesh, Ry. */
  gap_ry: number;
  /** What the sum rule of the transitions counts, and the number of valence electrons it tends to. */
  sum_rule_electrons: number;
  valence_electrons: number | null;
  approximation: string;
}

/** One displaced supercell of a phonon calculation, as the engine recorded it last. */
export interface DisplacementRecord {
  number: number;
  of: number;
  state: "started" | "finished";
  /** "born": a displaced unit cell for the Born effective charges (Berry phases, no forces); "dielectric": the unit cell
   * without a displacement, for the dielectric tensor of the electrons; absent for a supercell with forces. */
  kind?: "born" | "raman" | "dielectric";
  /** The displaced atom, counted from 1 in the supercell, and its displacement along the Cartesian axes. */
  atom?: number;
  vector_angstrom?: [number, number, number];
  /** Space group of the displaced cell and how many of its atoms are inequivalent. */
  space_group?: string;
  inequivalent_atoms?: number;
  /** Finished: total energy as printed (Ry), the largest force on an atom and the mean force that was taken off (eV/Å). */
  energy?: string;
  largest_force_ev_angstrom?: number;
  drift_ev_angstrom?: number;
}

/** Whether Phonopy is found on the machine of the engine (GET /system/phonopy). */
export interface PhonopyAvailability {
  available: boolean;
  version?: string;
  python?: string;
  /** What that Python has: its own version and those of the packages Phonopy works with (null: not installed). */
  versions?: { python?: string; executable?: string; phonopy?: string | null; spglib?: string | null; numpy?: string | null; scipy?: string | null } | null;
  message?: string;
}

/** One set of degenerate modes at the zone centre. */
export interface GammaModes {
  /** Numbers of the modes, from 0 in the order of the frequencies. */
  modes: number[];
  /** THz. */
  frequency: number;
  /** Irreducible representation; null where Phonopy could not name it. */
  label: string | null;
  acoustic: boolean;
  /** Whether symmetry allows the modes in an infrared or a Raman spectrum; null without a label. */
  infrared: boolean | null;
  raman: boolean | null;
  /** Infrared intensity of the set in e²/amu, only with Born effective charges. */
  intensity?: number;
  /** Raman activity of the set in Å⁴/amu, only if Raman activities were asked for. */
  raman_activity?: number;
}

/** Raman activities at the zone centre, far from resonance: tensors in Å²/√amu, activities in Å⁴/amu, Cartesian. */
export interface RamanActivities {
  units: string;
  tensor_units: string;
  /** Modes of one frequency together: only sums over them do not depend on the choice of the eigenvectors. */
  lines: {
    modes: number[];
    acoustic: boolean;
    frequency: number;
    /** 45 a² + 7 γ²: what a powder scatters, both polarizations. */
    activity: number;
    mean_squared: number;
    anisotropy_squared: number;
    /** Scattered light polarized across over along the polarization of the incoming light, for a powder; null without activity. */
    depolarization: number | null;
    /** The squares of the elements of the Raman tensors, summed over the modes of the line. */
    squares: number[][];
  }[];
  modes: { frequency: number; acoustic: boolean; tensor: number[][]; activity: number }[];
  sum_rule_removed: number[][][];
}

/** The derivatives of the polarizability by the positions of the atoms that the Raman activities are made from. */
export interface RamanDerivatives {
  kpoints: number;
  above_fermi_ry: number;
  finer: number | null;
  transitions_mesh?: PlasmaFrequencyMesh | null;
  /** Displaced unit cells that were calculated for them. */
  cells: number;
  atoms: { atom: number; name: string; inequivalent_atom: number; derivative: number[][][] }[];
  /** The mean over the atoms, which should vanish, its largest element, and the largest element of all derivatives (Å²). */
  sum_rule: { mean: number[][][]; largest: number; largest_derivative: number };
  largest_change_of_dielectric: number;
  smallest_gap_ry: number | null;
  approximation: string;
}

/** Infrared intensities at the zone centre from Born charges and eigenvectors. Strengths in e²/amu, Cartesian. */
export interface InfraredIntensities {
  units: string;
  /** Modes of one frequency together: only their sum does not depend on the choice of the eigenvectors. */
  lines: { modes: number[]; acoustic: boolean; frequency: number; intensity: number; strength: number[][] }[];
  modes: { frequency: number; acoustic: boolean; intensity: number; strength: number[][] }[];
  sum_rule_removed: number[][];
  /** Only with the dielectric tensor of the electrons given: what the vibrations add, and the sum of both. */
  dielectric_of_the_lattice?: number[][];
  static_dielectric?: number[][];
  no_static_dielectric?: string;
}

/** What POST /jobs/{id}/phonons/spectra is asked: how the lines are drawn. */
export interface VibrationalSpectraRequest {
  width_thz?: number;
  laser_nm?: number;
  temperature_k?: number;
}

export interface DrawnSpectrum {
  units: string;
  line_units: string;
  lines: { frequency: number; intensity: number; activity?: number; modes: number[] }[];
  left_out: { frequency: number; modes: number[]; reason: string }[];
  spectrum: number[];
}

/** What POST /jobs/{id}/phonons/spectra answers: the lines as Lorentzians of one chosen width, added. Frequencies in THz. */
export interface VibrationalSpectra {
  width_thz: number;
  shape: string;
  frequencies: number[];
  step_thz: number;
  note: string;
  infrared?: DrawnSpectrum;
  raman?: DrawnSpectrum & { quantity: "activity" | "stokes_intensity"; laser_nm?: number; laser_thz?: number; temperature_k?: number; factor?: string };
}

/** What GET /jobs/{id}/phonons answers: case.phonons.json of the engine. Frequencies in THz. */
export interface PhononResult {
  phonopy: string;
  supercell: [number, number, number];
  atoms: number;
  primitive_atoms: number;
  displacements: number;
  distance_angstrom: number;
  /** The Born effective charges if they were asked for, else false. */
  born_charges: BornCharges | false;
  /** The dielectric tensor of the electrons, given by the user or calculated, or null. */
  dielectric?: number[][] | null;
  /** Whether that tensor was given by the user. */
  dielectric_given?: boolean;
  /** The tensor as it was calculated and what it was made from, else false. */
  dielectric_calculated?: CalculatedDielectric | false;
  /** With charges and dielectric tensor: the frequencies have the splitting of the longitudinal modes; else null. */
  lo_to?: LoToSplitting | null;
  /** The derivatives of the polarizability if Raman activities were asked for, else false; absent in older files. */
  raman?: RamanDerivatives | false;
  /** Infrared intensities exist with Born effective charges, Raman activities if they were asked for. */
  intensities: { infrared: boolean; raman: boolean };
  lowest: number;
  highest: number;
  /** Whether a frequency lies below imaginary_below (negative: imaginary). */
  imaginary: boolean;
  imaginary_below: number;
  drift_ev_angstrom: number[];
  dispersion: { distances: number[]; ticks: { distance: number; label: string }[]; branches: number[][] } | null;
  dos: { frequencies: number[]; total: number[] };
  mesh: { divisions: [number, number, number]; points: number; lowest: number; highest: number };
  thermal: { temperatures: number[]; free_energy: number[]; entropy: number[]; heat_capacity: number[] };
  gamma: { frequencies: number[]; point_group: string | null; sets: GammaModes[]; infrared?: InfraredIntensities; raman?: RamanActivities } | null;
  units: { frequency: string; cm_per_thz: number; free_energy: string; entropy: string; heat_capacity: string; per: string };
}

/** Born effective charges from Berry phases; the tensors are Cartesian, in units of the elementary charge. */
export interface BornCharges {
  mesh: [number, number, number];
  /** Displaced unit cells that were calculated for them. */
  cells: number;
  atoms: { atom: number; name: string; inequivalent_atom: number; position: number[]; charge: number[][] }[];
  independent_atoms: number[];
  /** The mean of the tensors over the atoms, which the acoustic sum rule wants to be zero, and its largest element. */
  sum_rule: { mean: number[][]; largest: number };
  largest_phase_change: number;
}

/** The zone centre with the field of the longitudinal modes, approached from several directions. THz. */
export interface LoToSplitting {
  sum_rule_removed: number[][];
  /** How the Phonopy that ran treats the dipole-dipole part away from the zone centre; absent in older files. */
  dipole_dipole?: "full" | "reciprocal_only" | "unknown";
  limits: { towards: string; direction: number[]; frequencies: number[] }[];
}

/** Phonons by finite displacements with Phonopy. */
export interface PhononSettings {
  /** Cells of the supercell along the three vectors the positions of the struct file refer to: each 1 to 6. */
  supercell: [number, number, number];
  /** Length of a displacement, 0.001 to 0.2 Å (default 0.01). */
  displacement_angstrom?: number;
  /** q-mesh of density of states and thermal properties, each 1 to 60 (default 16). */
  q_mesh?: [number, number, number];
  /** Highest temperature of the thermal properties, 10 to 5000 K (default 1000). */
  max_temperature?: number;
  /** Displaced supercells calculated at the same time, 1 to 16 (default 1): each with its part of the threads; the results do not depend on it. */
  cells_at_once?: number;
  /** Born effective charges as well: the k-mesh of the Berry phases (each 1 to 24) and the dielectric tensor of the
   * electrons, either given (one number, three, or nine) or calculated (k-points in the whole zone, 10 to 1000000, and
   * the states up to so many Ry above the Fermi energy, 0.5 to 50), not both. */
  born_charges?: { k_mesh: [number, number, number]; dielectric?: number[]; dielectric_calculated?: { k_points?: number; above_fermi_ry?: number } };
  /** Raman activities as well: the k-points of the dielectric tensor of every displaced unit cell (whole zone, 10 to
   * 1000000), the states up to so many Ry above the Fermi energy (0.5 to 50, default 4), and optionally a mesh of the
   * transitions 2 to 15 times finer by k·p. */
  raman?: { k_points: number; above_fermi_ry?: number; finer?: number };
}

export interface HubbardShell {
  element?: string;
  atom?: number;
  shell: "d" | "f";
  u_ev: number;
  j_ev?: number;
}

/** Hubbard U (LDA+U): an orbital potential on correlated shells; the calculation must be spin-polarized. */
export interface HubbardSettings {
  /** fll: fully localized limit (default); amf: around the mean field; hmf: mean field Hubbard. */
  double_counting?: "fll" | "amf" | "hmf";
  shells: HubbardShell[];
}

/** A series of volumes around the volume of the structure and the Birch-Murnaghan fit of its energies. */
export interface VolumeOptimization {
  /** The series runs from this many per cent below the volume given to as many above. */
  range_percent: number;
  points: number;
  order?: 2 | 3;
  /** Calculations at the fitted minimum that may follow the series. */
  refinements?: number;
  tolerance_percent?: number;
}

/** A series of ratios c/a around that of the structure, at constant volume, and the polynomial fit of its energies. */
export interface ShapeOptimization {
  /** The series runs from this many per cent below c/a of the structure to as many above. */
  range_percent: number;
  points: number;
  refinements?: number;
  tolerance_percent?: number;
  /** The ratio to vary: c/a (default) or b/a (lattices with a and b different; not together with a series of volumes). */
  ratio?: "c/a" | "b/a";
}

export interface CalculationSettings {
  precision?: 0 | 1 | 2 | 3;
  kpoints?: number;
  /** Divisions of the k-mesh along the three reciprocal lattice vectors; not together with kpoints. */
  kmesh?: [number, number, number];
  /** false: the mesh contains the centre of the zone; otherwise shifted where the symmetry allows it. */
  kmesh_shift?: boolean;
  /** Sphere radii this many per cent below touching spheres (a decimal number as text). */
  radius_reduction?: string;
  /** Sphere radii given by hand: number of the inequivalent atom (as `POST /jobs/spheres` lists them), its element, the radius in bohr. */
  radii?: { atom: number; element: string; radius: string }[];
  /** Factor of nn, 1 to 10: neighbours up to this many times the nearest distance; the spheres are then checked before the symmetry is set up. */
  nn_factor?: string;
  /** With it the calculation is a series of volumes with the fit of the equation of state. */
  volume_optimization?: VolumeOptimization;
  /** With it the calculation is a series of ratios c/a at constant volume; together with volume_optimization, every volume at every ratio. */
  shape_optimization?: ShapeOptimization;
  /** With it the atomic positions are optimized; with a series of volumes, at every volume. */
  position_optimization?: PositionOptimization;
  /** With it the shells named get an orbital potential (LDA+U). */
  hubbard?: HubbardSettings;
  /** With it the calculation is one of phonons; needs Phonopy on the machine. */
  phonons?: PhononSettings;
  functional?: "PBE" | "LDA" | "PBESOL";
  rkmax?: string;
  broadening?: string;
  energy_limit?: string;
  charge_limit?: string;
  max_iterations?: number;
  set_radii?: boolean;
  /** Collinear spin polarization; every atom starts with the moment of its free atom. */
  spin_polarized?: boolean;
  /** One letter for each inequivalent atom in the order of the struct file: u, d or n. Only with spin_polarized. */
  moments?: string;
  /** The spin moment of the cell in Bohr magnetons that the cycle keeps fixed, as a decimal number. Only with spin_polarized. */
  fixed_moment?: string;
  /** For an antiferromagnet whose spin down follows from spin up: the operation between the spins, a translation "X,Y,Z" or the rows "R R R T; R R R T; R R R T". Only with spin_polarized and moments up and down, not with fixed_moment. */
  spin_operation?: string;
  /** Absent: looked for in the structure of a project, not in a struct file. */
  find_symmetry?: boolean;
  /** For rounded positions: the symmetry is found with this tolerance and the structure made exact for it. */
  symmetry_tolerance?: string;
  /** After a cycle that converged also the band structure along a path through the Brillouin zone. */
  band_structure?: boolean;
  /** Corners of the path: "NAME x y z" separated by commas, "|" where the path jumps. Absent: the usual path of the lattice. */
  band_path?: string;
  /** About how many k-points the path has, 10 to 2000. */
  band_points?: number;
  /** Inequivalent atom (from 1) whose partial charge weights the bands. */
  band_weight_atom?: number;
  /** Which part of its charge: total (default), s, p, d or f. */
  band_weight_part?: "total" | "s" | "p" | "d" | "f";
  /** After a cycle that converged also the densities of states: the total and the parts of every atom. */
  density_of_states?: boolean;
  /** k-points in the whole zone of a mesh for the densities of states alone; absent: the mesh of the cycle. */
  dos_kpoints?: number;
  /** After a cycle that converged also the optical spectra, on a dense k-mesh of their own; needs optics_kpoints. */
  optical_spectra?: boolean;
  /** k-points in the whole zone of the mesh of the optical spectra, 10 to 1000000; nothing is assumed. */
  optics_kpoints?: number;
  /** States up to this many Ry above the Fermi energy, 0.5 to 50 (default 4). */
  optics_above_fermi_ry?: number;
  /** Lorentzian broadening in eV, 0 to 5 (default 0.1). */
  optics_broadening_ev?: number;
  /** Shift of the transitions to higher energies in eV, 0 to 20 (scissors operator); not for a metal. */
  optics_shift_ev?: number;
  /** Damping of the Drude term of a metal in eV, 0.001 to 5; without it no Drude term is added. Not for an insulator. */
  optics_drude_ev?: number;
  /** The transitions summed on a mesh this many times finer along each reciprocal vector, 2 to 15, with the bands between the k-points from k·p. */
  optics_finer?: number;
}

/** Body of POST /jobs/{id}/postprocess: what a calculation that has converged is asked to do afterwards. */
export type PostProcessing = Pick<
  CalculationSettings,
  | "band_structure"
  | "band_path"
  | "band_points"
  | "band_weight_atom"
  | "band_weight_part"
  | "density_of_states"
  | "dos_kpoints"
  | "optical_spectra"
  | "optics_kpoints"
  | "optics_above_fermi_ry"
  | "optics_broadening_ev"
  | "optics_shift_ev"
  | "optics_drude_ev"
  | "optics_finer"
>;

/** One component of the dielectric tensor with its spectra, on the energies of the file. */
export interface OpticalComponent {
  /** The components that are equal by symmetry, such as "xx = yy = zz". */
  label: string;
  members: string[];
  diagonal: boolean;
  epsilon_re: number[];
  epsilon_im: number[];
  /** Real part of the optical conductivity. */
  conductivity: number[];
  /** Static value of the real part without broadening; null for a metal or with a shift. */
  static: number | null;
  /** For a metal, diagonal components: the plasma frequency of the electrons at the Fermi energy, eV; null otherwise. Absent in files of older versions. */
  plasma_frequency_ev?: number | null;
  /** Written for diagonal components only. */
  absorption?: number[];
  loss?: number[];
  refractive_index?: number[];
  extinction?: number[];
  reflectivity?: number[];
}

/** The optical spectra of a calculation, as the engine wrote them (case.optics.json). */
/** A finer mesh with the bands between the k-points from k·p (`plasma_frequency_mesh` and `transitions_mesh` of `CASE.optics.json`). */
export interface PlasmaFrequencyMesh {
  /** How many times finer along each reciprocal vector than the k-points of the spectra. */
  refinement: number;
  divisions: [number, number, number];
  /** Points in the whole zone. */
  kpoints: number;
  irreducible_kpoints: number;
  /** Fermi energy of the bands of this mesh, Ry. */
  fermi_ry: number;
  /** Root mean square of the differences between the bands of k·p and the eigenvalues of the neighbouring k-points, Ry. */
  rms_difference_at_neighbours_ry: number;
  /** The root mean square up to which the bands of k·p are taken as good, Ry. */
  rms_difference_wanted_ry: number;
  /** Whether the root mean square is within that. */
  neighbours_met: boolean;
  largest_difference_at_neighbours_ry: number;
}

export interface OpticalSpectra {
  energies_ev: number[];
  components: OpticalComponent[];
  units: { energy: string; conductivity: string; absorption: string };
  axes: string;
  kpoints: number;
  irreducible_kpoints: number;
  tetrahedra: number;
  above_fermi_ry: number;
  /** Up to this photon energy every transition is counted. */
  complete_up_to_ev: number;
  transitions_up_to_ev: number;
  broadening_ev: number;
  shift_ev: number;
  metal: boolean;
  /**
   * For a metal: the finer mesh that the plasma frequency was summed on, with the bands between the k-points from
   * k·p. Null if it was summed on the k-points themselves; absent in files of older versions.
   */
  plasma_frequency_mesh?: PlasmaFrequencyMesh | null;
  /**
   * The finer mesh that the transitions between the bands were summed on, if one was asked for, with the bands and
   * matrix elements between the k-points from k·p. Null or absent: they were summed on the k-points themselves.
   */
  transitions_mesh?: PlasmaFrequencyMesh | null;
  /** Whether the Drude term of the electrons at the Fermi energy is part of the curves. */
  intraband: boolean;
  /** The damping of the Drude term that was given, eV; null or absent without one. */
  drude_damping_ev?: number | null;
  gap_ev: number | null;
  sum_rule_electrons: number;
  valence_electrons: number;
  approximation: string;
}

/** One density of states on the energies of its spin. */
export interface DensityColumn {
  /** The heading of the column in case.dos1. */
  heading: string;
  /** 0: all states; else the number of the inequivalent atom. Null if the engine read a case.int of the user. */
  atom: number | null;
  name: string | null;
  part: "total" | "s" | "p" | "d" | null;
  /** How many equivalent atoms the column counts: all of them for the total of an atom, one for its parts. */
  atoms_counted: number | null;
  /** States per eV (per spin in a spin-polarized calculation) at every energy. */
  density: number[];
}

/** The densities of states of a calculation, as the engine wrote them. */
export interface DensityOfStates {
  unit: "eV";
  density_unit: string;
  fermi_energy_ry: number;
  /** Inequivalent k-points of the mesh, and whether it was made for the densities of states alone. Absent in files of older versions. */
  k_points?: number;
  own_mesh?: boolean;
  /** Lower and upper end asked for, in eV relative to the Fermi energy. Absent in files of older versions. */
  window?: [number, number];
  /** On a mesh of its own: up to how many Ry above the Fermi energy lapw1 computed eigenvalues. */
  eigenvalues_above_fermi_ry?: number | null;
  spins: { spin: "up" | "dn" | null; /** eV relative to the Fermi energy. */ energies: number[]; columns: DensityColumn[] }[];
}

/** The bands of one spin along the path, as the engine wrote them. */
export interface BandsOfSpin {
  spin: "up" | "dn" | null;
  /** Distance of every k-point from the first one along the path, in 1/bohr. */
  distance: number[];
  /** Ends of the straight lines of the path. */
  ticks: { distance: number; label: string }[];
  /** Indices of the k-points after which the path jumps. */
  jumps: number[];
  first_band: number;
  /** Energy of every band at every k-point. */
  bands: number[][];
  /** With weighted bands: the share (0 to 1) of every state that is the partial charge asked for. */
  weights?: number[][] | null;
  /**
   * Where the irreducible representations of the states were found: for every k-point but the last and every band
   * the band (index into `bands`) it goes on as at the next k-point, null where no line is drawn. Absent or null:
   * the bands are joined in the order of their energy.
   */
  links?: (number | null)[][] | null;
  /** With `links`: per k-point its point group and per band the name of its irreducible representation ("" for none). */
  symmetry?: { group: string; labels: string[] }[] | null;
}

export interface BandStructure {
  unit: "eV" | "Ry";
  /** Where the Fermi energy lies on the energy axis: 0 if the energies are relative to it. */
  fermi_level: number;
  fermi_energy_ry: number;
  /** Range of the energy axis. */
  window: [number, number];
  /** What weights the bands, if anything: inequivalent atoms and the heading of the column of case.qtl (tot, s, p, d, f, PX, ...). */
  weight?: { atoms: number[]; part: string } | null;
  spins: BandsOfSpin[];
}

export interface NewCalculation {
  project_id: string;
  name: string;
  /** Absent: the calculation starts from the structure of the project. */
  struct_file?: string;
  settings?: CalculationSettings;
}

export interface JobFile {
  name: string;
  size: number;
}

export interface JobFileText extends JobFile {
  truncated: boolean;
  text: string;
}

/** One inequivalent atom of the struct file a calculation would start with, with its sphere and its neighbours as nn finds them. */
export interface SphereAtom {
  /** Number in the struct file, from 1: the number the radii given by hand go by. */
  atom: number;
  /** Name in the struct file, such as "O 1". */
  name: string;
  element: string;
  atomic_number: number;
  /** Equivalent atoms of this site in the cell. */
  multiplicity: number;
  /** Sphere radius in bohr the calculation would use. */
  rmt: number;
  /** The radius setrmt would choose, in bohr. */
  estimate: number | null;
  by_hand: boolean;
  nearest: { atom: number; name: string; distance: number; sum_of_radii: number; gap: number } | null;
  /** Neighbours no farther than 5 % beyond the nearest. */
  coordination: number;
  /** Neighbours up to the factor times the nearest distance, those at one distance together. */
  neighbours: { atom: number; name: string; distance: number; count: number }[];
  status: "valid" | "warning" | "invalid";
  messages: string[];
}

/** Spheres and their neighbours as nn finds them. Lengths in bohr. */
export interface SpheresRecord {
  factor: number;
  atoms: SphereAtom[];
  overlaps: { atoms: [number, number]; names: [string, string]; distance: number; sum_of_radii: number; by: number }[];
  warnings: string[];
  /** No spheres overlap. */
  valid: boolean;
  lattice: string;
}

/** The spheres a calculation would start with and what nn says about them (`POST /jobs/spheres`). */
export interface SpheresPreview extends SpheresRecord {
  /** Whether nn grouped the atoms anew (the numbers are those after that). */
  regrouped: boolean;
  radii_from: "file" | "setrmt";
  symmetry_searched: boolean;
  command: string;
  /** The output file of nn, as WIEN2k writes case.outputnn. */
  output: string;
}

/** The k-mesh a calculation would get, as the engine finds it. */
export interface KMeshPreview {
  divisions: [number, number, number];
  /** k-points of the whole Brillouin zone. */
  points: number;
  /** k-points of the irreducible wedge, those the calculation works on. */
  irreducible: number;
  shifted: boolean;
  shift_allowed: boolean;
  /** Lattice type of the cell the calculation runs in (after the symmetry search). */
  lattice: string;
  /** Atoms in that cell. */
  atoms: number;
}
