// Test double for the backend: answers the operations of API_CONTRACTS.md with
// fixed, contract-shaped fixtures and records every request. Used by tests only.

import { vi } from "vitest";
import type { BandStructure, Checked, DensityOfStates, Feature, JobDetail, NewCalculation, OpticalSpectra, PhononResult, PhonopyAvailability, VibrationalSpectra, VibrationalSpectraRequest, PostProcessing, Project, Report, Resources, Settings, Structure, Verification } from "../types/api";

export const STRUCTURE: Structure = {
  name: "rock salt",
  lattice: { vectors: [[5.64, 0, 0], [0, 5.64, 0], [0, 0, 5.64]] },
  sites: [
    { label: "Na1", element: "Na", fractional: [0, 0, 0] },
    { label: "Cl1", element: "Cl", fractional: [0.5, 0.5, 0.5] },
  ],
};

export const REPORT: Report = {
  valid: true,
  issues: [
    { severity: "warning", code: "test_warning", message: "Fixture warning about site 2", explanation: "Explains why it matters.", sites: [1] },
  ],
  summary: {
    formula: "NaCl",
    site_count: 2,
    species: [
      { element: "Na", atomic_number: 11, count: 1 },
      { element: "Cl", atomic_number: 17, count: 1 },
    ],
    cell: { a: 5.64, b: 5.64, c: 5.64, alpha: 90, beta: 90, gamma: 90 },
    volume: 179.406144,
    density: 1.0819,
    min_distance: { value: 4.8844, sites: [0, 1] },
  },
  sites: [
    { atomic_number: 11, cartesian: [0, 0, 0] },
    { atomic_number: 17, cartesian: [2.82, 2.82, 2.82] },
  ],
};

export const PROJECT: Project = {
  id: "p1",
  name: "Fixture project",
  material: "NaCl",
  description: "",
  path: "/data/projects/p1",
  created_at: "2026-01-01T10:00:00Z",
  modified_at: "2026-02-01T10:00:00Z",
  archived: false,
  has_structure: true,
  formula: "NaCl",
  site_count: 2,
  calculation_count: 0,
};

export const SETTINGS: Settings = {
  theme: "light",
  density: "standard",
  execution_profile: "balanced",
  thread_budget: null,
  memory_limit_bytes: null,
  concurrent_jobs: 1,
  symmetry_tolerance: 0.0001,
  onboarding_done: true,
};

export const RESOURCES: Resources = {
  cpu: { vendor: "TestVendor", model: "Fixture CPU 9000", architecture: "x86_64", sockets: 1, physical_cores: 4, logical_cores: 8, simd: ["avx2"], frequency_mhz: 3000 },
  memory: { total_bytes: 16 * 1024 ** 3, available_bytes: 12 * 1024 ** 3, swap_total_bytes: 0, swap_free_bytes: 0, limit_bytes: null },
  numa: [{ id: 0, cpus: "0-7", memory_total_bytes: 16 * 1024 ** 3 }],
  disks: [{ purpose: "data", path: "/data", total_bytes: 100 * 1024 ** 3, available_bytes: 40 * 1024 ** 3 }],
  gpus: [],
  libraries: [{ name: "fixture-blas", found: false, detail: "not searched in tests" }],
  usage: { cpu_percent: 12.5, per_core_percent: [10, 15, 10, 15, 10, 15, 10, 15], load_average: [0.5, 0.4, 0.3], process_rss_bytes: 50 * 1024 ** 2, process_threads: 6 },
  measured_at: "2026-02-01T10:00:03Z",
};

export const FEATURES: Feature[] = [
  { id: "structure.cif_import", area: "Structure", name: "CIF import", status: "implemented_not_validated", interface: "gui", note: "fixture" },
  { id: "scf.cycle", area: "Calculation", name: "SCF cycle", status: "planned", interface: "none", note: "fixture" },
];

export const VERIFICATION: Verification = {
  backend: "fixture-backend",
  started_at: "2026-02-01T10:05:00Z",
  duration_ms: 12.5,
  tests: [
    { id: "t1", name: "Fixture identity", description: "A fixed test record", quantity: "max |error|", status: "passed", measured: 1.5e-13, tolerance: 1e-10 },
    { id: "t2", name: "Fixture failure", description: "A fixed failing record", quantity: "residual", status: "failed", measured: 3e-4, tolerance: 1e-8 },
  ],
};

/** A finished calculation as the backend describes it. */
export const JOB: JobDetail = {
  job: {
    id: "j1",
    project_id: "p1",
    name: "Fixture run",
    state: "completed",
    message: "",
    created_at: "2026-02-02T09:00:00Z",
    started_at: "2026-02-02T09:00:01Z",
    finished_at: "2026-02-02T09:00:31Z",
    init_options: ["-prec", "1", "-vxc", "PBE"],
    scf_options: ["-ec", "0.0001", "-i", "40"],
    set_radii: false,
    find_symmetry: false,
    symmetry_tolerance: null,
    from_structure: false,
    threads: null,
    pid: null,
    exit_code: 0,
    continued: 0,
    stop_requested: false,
    usage: { cpu_seconds: 27, cpu_seconds_earlier: 0, peak_memory_bytes: 268435456, memory_bytes: null, live_threads: null },
    displaced: 0,
  },
  elapsed_seconds: 30,
  can_continue: false,
  can_post_process: true,
  post_processing: false,
  estimated_memory_bytes: 251658240,
  stage: "scf",
  program: null,
  cycle: 2,
  iterations: 2,
  energy: "-1160.14339288",
  distance: "0.0012345",
  result: "converged",
  iteration_records: [
    { number: 1, energy: "-1160.10000000", distance: "0.0456789", fermi_energy: "0.4100000000", energy_converged: false, charge_converged: null, seconds: 14.2 },
    { number: 2, energy: "-1160.14339288", distance: "0.0012345", fermi_energy: "0.4120000000", energy_converged: true, charge_converged: null, seconds: 15.1 },
  ],
  end: { result: "converged", energy: "-1160.14339288", fermi_energy: "0.4120000000", gap_ev: "0.603" },
};

export interface Recorded {
  method: string;
  path: string;
  body: unknown;
}

export interface FakeBackendOptions {
  settings?: Settings;
  projects?: Project[];
  jobs?: JobDetail[];
  /** What GET /jobs/{id}/bands answers; without it there is no band structure. */
  bands?: BandStructure;
  /** What GET /jobs/{id}/dos answers; without it there are no densities of states. */
  dos?: DensityOfStates;
  /** What GET /jobs/{id}/optics answers; without it there are no optical spectra. */
  optics?: OpticalSpectra;
  /** What GET /jobs/{id}/phonons answers; without it there are no phonons. */
  phonons?: PhononResult;
  /** What GET /system/phonopy answers; without it Phonopy 4.16.0 is there. */
  phonopy?: PhonopyAvailability;
  /** When true every request fails as if nothing were listening. */
  down?: boolean;
}

function json(status: number, body: unknown): Response {
  return new Response(JSON.stringify(body), { status, headers: { "Content-Type": "application/json" } });
}

function notFound(what: string): Response {
  return json(404, { error: { code: "not_found", message: `${what} does not exist`, details: null } });
}

export function installFakeBackend(options: FakeBackendOptions = {}) {
  const state = {
    down: options.down ?? false,
    settings: options.settings ?? SETTINGS,
    projects: options.projects ?? [PROJECT],
    // copies: what a test does to a job does not reach the fixture of the next
    jobs: (options.jobs ?? []).map((entry) => ({ ...entry })),
    verification: null as Verification | null,
    requests: [] as Recorded[],
  };
  const checked: Checked = { structure: STRUCTURE, report: REPORT };

  const route = (method: string, path: string, body: unknown): Response => {
    const key = `${method} ${path}`;
    switch (key) {
      case "GET /system/health":
        return json(200, { status: "ok", version: "0.1.0-test", data_dir: "/data" });
      case "GET /system/resources":
        return json(200, RESOURCES);
      case "GET /system/phonopy":
        return json(200, options.phonopy ?? { available: true, version: "4.16.0", python: "python3" });
      case "GET /system/verification":
        return json(200, state.verification);
      case "POST /system/verification/run":
        state.verification = VERIFICATION;
        return json(200, VERIFICATION);
      case "GET /features":
        return json(200, FEATURES);
      case "GET /elements":
        return json(200, [
          { atomic_number: 11, symbol: "Na", name: "Sodium", mass: 22.99, covalent_radius: 1.66 },
          { atomic_number: 17, symbol: "Cl", name: "Chlorine", mass: 35.45, covalent_radius: 1.02 },
        ]);
      case "GET /settings":
        return json(200, state.settings);
      case "PUT /settings":
        state.settings = body as Settings;
        return json(200, state.settings);
      case "GET /projects":
        return json(200, state.projects);
      case "POST /projects": {
        const created: Project = { ...PROJECT, ...(body as { name: string }), id: "p-new", has_structure: false, formula: null, site_count: null };
        state.projects = [...state.projects, created];
        return json(201, created);
      }
      case "POST /structures/edit": {
        const request = body as { structure: Structure; operation: { type: string; indices?: number[] } };
        // the one edit the fake carries out itself: several atoms removed
        const gone = request.operation.type === "remove_sites" ? new Set(request.operation.indices ?? []) : new Set<number>();
        const sites = request.structure.sites.filter((_, index) => !gone.has(index));
        return json(200, { structure: { ...request.structure, sites }, report: REPORT });
      }
      case "POST /structures/layers": {
        const request = body as { structure: Structure; axis: number };
        // one layer for every different coordinate along the axis
        const heights = new Map<number, number[]>();
        request.structure.sites.forEach((site, index) => {
          const height = site.fractional[request.axis] ?? 0;
          heights.set(height, [...(heights.get(height) ?? []), index]);
        });
        const layers = [...heights.entries()].sort((a, b) => a[0] - b[0]).map(([height, sites]) => ({ height, sites }));
        return json(200, { axis: request.axis, spacing: 1, layers });
      }
      default:
        break;
    }
    if (key === "GET /jobs") return json(200, state.jobs);
    if (key === "POST /jobs/kmesh") {
      const request = body as NewCalculation;
      const mesh = request.settings?.kmesh;
      if (mesh === undefined) return json(400, { error: { code: "bad_request", message: "give the divisions of the k-mesh or a number of k-points", details: null } });
      if (mesh[0] !== mesh[1]) {
        return json(400, { error: { code: "bad_request", message: `the lattice needs equal divisions along reciprocal vectors 1 and 2, got ${mesh[0]} and ${mesh[1]}`, details: null } });
      }
      const shifted = request.settings?.kmesh_shift !== false;
      return json(200, { divisions: mesh, points: mesh[0] * mesh[1] * mesh[2], irreducible: 29, shifted, shift_allowed: true, lattice: "F", atoms: 2 });
    }
    if (key === "POST /jobs/spheres") {
      // rock salt with the atoms 5.329 bohr apart; with an exact symmetry search the engine of this double finds a third atom
      const request = body as NewCalculation;
      const sites = [
        { atom: 1, name: "Na", element: "Na", atomic_number: 11, estimate: 2.5 },
        { atom: 2, name: "Cl", element: "Cl", atomic_number: 17, estimate: 2.5 },
        ...(request.settings?.symmetry_tolerance === undefined ? [] : [{ atom: 3, name: "Cl 2", element: "Cl", atomic_number: 17, estimate: 2.5 }]),
      ];
      const given = request.settings?.radii ?? [];
      const wrong = given.find((radius) => sites[radius.atom - 1]?.element !== radius.element);
      if (wrong !== undefined) {
        return json(400, { error: { code: "bad_request", message: `-rmt gives atom ${wrong.atom} as ${wrong.element}: the radii were given for another structure`, details: null } });
      }
      const distance = 5.329;
      const radius = (atom: number) => Number(given.find((entry) => entry.atom === atom)?.radius ?? 2.5);
      const factor = Number(request.settings?.nn_factor ?? "2");
      const atoms = sites.map((site) => {
        const other = site.atom === 1 ? 2 : 1;
        const sum = radius(site.atom) + radius(other);
        return {
          ...site,
          multiplicity: 4,
          rmt: radius(site.atom),
          by_hand: given.some((entry) => entry.atom === site.atom),
          nearest: { atom: other, name: sites[other - 1]?.name ?? "", distance, sum_of_radii: sum, gap: distance - sum },
          coordination: 6,
          neighbours: [{ atom: other, name: sites[other - 1]?.name ?? "", distance, count: 6 }],
          status: sum > distance ? "invalid" : "valid",
          messages: sum > distance ? [`overlaps the sphere of atom ${other}`] : [],
        };
      });
      const sum = radius(1) + radius(2);
      const overlaps = sum > distance ? [{ atoms: [1, 2], names: ["Na", "Cl"], distance, sum_of_radii: sum, by: sum - distance }] : [];
      return json(200, {
        factor,
        atoms,
        overlaps,
        warnings: [],
        valid: overlaps.length === 0,
        lattice: "F",
        units: "bohr",
        regrouped: false,
        radii_from: request.struct_file === undefined || request.settings?.set_radii === true ? "setrmt" : "file",
        symmetry_searched: request.settings?.find_symmetry ?? request.struct_file === undefined,
        command: `x nn (factor ${factor})`,
        output: ` ATOM:  1  EQUIV.  1  Na         AT   0.00000   0.00000   0.00000\n RMT(  1)=${radius(1).toFixed(5)} AND RMT(  2)=${radius(2).toFixed(5)}\n`,
      });
    }
    if (key === "POST /jobs") {
      const request = body as NewCalculation;
      const created: JobDetail = {
        ...JOB,
        job: {
          ...JOB.job,
          id: "j-new",
          name: request.name,
          project_id: request.project_id,
          state: "running",
          finished_at: null,
          exit_code: null,
          continued: 0,
          stop_requested: false,
          usage: null,
          displaced: 0,
          from_structure: request.struct_file === undefined,
          find_symmetry: request.settings?.find_symmetry ?? request.struct_file === undefined,
          symmetry_tolerance: request.settings?.symmetry_tolerance ?? null,
          spin_operation: request.settings?.spin_operation ?? null,
          volume_options: request.settings?.shape_optimization !== undefined ? (request.settings.volume_optimization !== undefined ? ["-volumes", "-coa"] : ["-coa"]) : request.settings?.volume_optimization === undefined ? null : ["-volumes"],
          position_options: request.settings?.position_optimization === undefined ? null : ["-positions", "bfgs"],
          hubbard_options: request.settings?.hubbard === undefined ? null : ["-hubbard", "Ni:d:8:0.95", "-dc", "fll"],
          phonon_options: request.settings?.phonons === undefined ? null : ["-phonons", request.settings.phonons.supercell.join(",")],
          set_radii: request.struct_file === undefined || request.settings?.set_radii === true,
          settings: request.settings ?? null,
          init_options: [
            ...JOB.job.init_options,
            ...(request.settings?.radii === undefined ? [] : ["-rmt", request.settings.radii.map((entry) => `${entry.atom}:${entry.element}:${entry.radius}`).join(",")]),
            ...(request.settings?.nn_factor === undefined ? [] : ["-nn", request.settings.nn_factor]),
          ],
        },
        elapsed_seconds: 1,
        can_continue: false,
        can_post_process: false,
        post_processing: false,
        estimated_memory_bytes: null,
        stage: "init",
        cycle: null,
        iterations: 0,
        energy: null,
        distance: null,
        result: null,
        iteration_records: [],
        end: null,
      };
      state.jobs = [created, ...state.jobs];
      return json(201, created);
    }
    const jobsOf = /^\/projects\/([^/]+)\/jobs$/.exec(path);
    if (jobsOf !== null && method === "GET") return json(200, state.jobs.filter((entry) => entry.job.project_id === jobsOf[1]));
    const jobPath = /^\/jobs\/([^/]+)(\/.*)?$/.exec(path);
    if (jobPath !== null) {
      const found = state.jobs.find((entry) => entry.job.id === jobPath[1]);
      if (found === undefined) return notFound("The calculation");
      const rest = jobPath[2] ?? "";
      if (method === "GET" && rest === "") return json(200, found);
      if (method === "GET" && rest === "/log") return json(200, { text: "cycle 2: energy -1160.14339288 Ry\n\nconverged after 2 iterations\n" });
      if (method === "GET" && rest === "/optics") return options.optics === undefined ? notFound("The optical spectra") : json(200, options.optics);
      if (method === "GET" && rest === "/dos") return options.dos === undefined ? notFound("The densities of states") : json(200, options.dos);
      if (method === "POST" && rest === "/phonons/spectra") {
        // shaped as the engine answers; the numbers are fixtures, the request is echoed
        const asked = body as VibrationalSpectraRequest;
        const answer: VibrationalSpectra = {
          width_thz: asked.width_thz ?? 0.15,
          shape: "Lorentzian",
          frequencies: [0, 5, 10, 15],
          step_thz: 5,
          note: "The width is chosen, not calculated: a phonon calculation in the harmonic approximation gives lines without a width.",
          ...(options.phonons?.intensities.infrared ? { infrared: { units: "e^2/amu per THz", line_units: "e^2/amu", lines: [{ frequency: 10, intensity: 1, modes: [3] }], left_out: [], spectrum: [0, 0.1, 4.2, 0.1] } } : {}),
          ...(options.phonons?.intensities.raman
            ? {
                raman: {
                  units: asked.laser_nm === undefined ? "angstrom^4/amu per THz" : "relative to the strongest line, per THz",
                  line_units: "",
                  quantity: asked.laser_nm === undefined ? "activity" : "stokes_intensity",
                  ...(asked.laser_nm === undefined ? {} : { laser_nm: asked.laser_nm, temperature_k: asked.temperature_k ?? 300 }),
                  lines: [{ frequency: 10, intensity: 1, activity: 25, modes: [3] }],
                  left_out: [],
                  spectrum: [0, 0.2, 8.4, 0.2],
                },
              }
            : {}),
        };
        return json(200, answer);
      }
      if (method === "GET" && rest === "/phonons") return options.phonons === undefined ? notFound("The phonons") : json(200, options.phonons);
      if (method === "GET" && rest === "/bands") return options.bands === undefined ? notFound("The band structure") : json(200, options.bands);
      if (method === "GET" && rest === "/files") return json(200, [{ name: "case.scf", size: 2048 }, { name: "case.struct", size: 900 }, { name: "case.struct_given", size: 13 }]);
      if (method === "GET" && rest === "/files/case.struct_given") return json(200, { name: "case.struct_given", size: 13, truncated: false, text: "given struct\n" });
      if (method === "GET" && rest === "/files/case.scf") return json(200, { name: "case.scf", size: 2048, truncated: false, text: ":ENE  : -1160.14339288\n" });
      if (method === "POST" && rest === "/cancel") {
        found.job = { ...found.job, state: "cancelled" };
        found.can_continue = true;
        return json(200, found);
      }
      if (method === "POST" && rest === "/stop") {
        found.job = { ...found.job, stop_requested: true };
        return json(200, found);
      }
      if (method === "POST" && rest === "/continue") {
        if (!found.can_continue) return json(400, { error: { code: "bad_request", message: "the job ran to its end; there is nothing to continue", details: null } });
        found.job = { ...found.job, state: "queued", message: "", finished_at: null, exit_code: null, continued: found.job.continued + 1 };
        found.can_continue = false;
        found.result = null;
        return json(200, found);
      }
      if (method === "POST" && rest === "/postprocess") {
        if (!found.can_post_process) return json(400, { error: { code: "bad_request", message: "the calculation has not converged", details: null } });
        const asked = body as PostProcessing;
        const post = {
          bands_options: asked.band_structure === true ? (asked.band_weight_atom === undefined ? [] : ["-atom", String(asked.band_weight_atom), "-part", asked.band_weight_part ?? "total"]) : null,
          dos_options: asked.density_of_states === true ? (asked.dos_kpoints === undefined ? [] : ["-numk", String(asked.dos_kpoints)]) : null,
          optics_options: asked.optical_spectra === true ? ["-numk", String(asked.optics_kpoints ?? "")] : null,
        };
        found.job = { ...found.job, state: "running", message: "", finished_at: null, exit_code: null, post, post_runs: (found.job.post_runs ?? 0) + 1 };
        found.can_post_process = false;
        found.post_processing = true;
        found.stage = post.bands_options !== null ? "bands" : post.dos_options !== null ? "dos" : "optics";
        return json(200, found);
      }
      if (method === "DELETE" && rest === "") {
        state.jobs = state.jobs.filter((entry) => entry !== found);
        return json(200, { deleted: true });
      }
    }
    const structureOf = /^\/projects\/([^/]+)\/structure$/.exec(path);
    if (structureOf !== null) {
      const project = state.projects.find((entry) => entry.id === structureOf[1]);
      if (project === undefined) return notFound("The project");
      if (method === "GET") return project.has_structure ? json(200, checked) : notFound("A structure for this project");
      if (method === "PUT") return json(200, { structure: body, report: REPORT });
    }
    return json(400, { error: { code: "bad_request", message: `the test backend has no answer for ${key}`, details: null } });
  };

  const fetchMock = vi.fn((url: string, init?: RequestInit) => {
    if (state.down) return Promise.reject(new TypeError("connection refused"));
    const path = url.replace(/^\/api\/v1/, "");
    const method = init?.method ?? "GET";
    const body: unknown = typeof init?.body === "string" ? JSON.parse(init.body) : undefined;
    state.requests.push({ method, path, body });
    return Promise.resolve(route(method, path, body));
  });
  vi.stubGlobal("fetch", fetchMock);

  return {
    state,
    requests: (method: string, path: string) => state.requests.filter((request) => request.method === method && request.path === path),
  };
}

/** Phonons of a two-atom crystal as the engine writes them: two points of dispersion on each of two lines with a jump between. */
export const PHONONS: PhononResult = {
  phonopy: "4.16.0",
  supercell: [2, 2, 2],
  atoms: 64,
  primitive_atoms: 2,
  displacements: 1,
  distance_angstrom: 0.01,
  born_charges: false,
  intensities: { infrared: false, raman: false },
  lowest: 0,
  highest: 15.45,
  imaginary: false,
  imaginary_below: -0.1,
  drift_ev_angstrom: [3.6e-6],
  dispersion: {
    distances: [0, 0.1, 0.1, 0.2],
    ticks: [
      { distance: 0, label: "GAMMA" },
      { distance: 0.1, label: "X|K" },
      { distance: 0.2, label: "GAMMA" },
    ],
    branches: [
      [0, 4.2, 4.0, 0],
      [15.45, 13.8, 13.9, 15.45],
    ],
  },
  dos: { frequencies: [0, 5, 10, 15], total: [0, 0.2, 0.1, 0.4] },
  mesh: { divisions: [16, 16, 16], points: 145, lowest: 0, highest: 15.45 },
  thermal: { temperatures: [0, 10, 20], free_energy: [11.9, 11.9, 11.8], entropy: [0, 0.01, 0.12], heat_capacity: [0, 0.04, 0.4] },
  gamma: {
    frequencies: [0, 0, 0, 15.45, 15.45, 15.45],
    point_group: "m-3m",
    sets: [
      { modes: [0, 1, 2], frequency: 0, label: "T1u", acoustic: true, infrared: false, raman: false },
      { modes: [3, 4, 5], frequency: 15.45, label: "T2g", acoustic: false, infrared: false, raman: true },
    ],
  },
  units: { frequency: "THz", cm_per_thz: 33.3564095198152, free_energy: "kJ/mol", entropy: "J/(K mol)", heat_capacity: "J/(K mol)", per: "primitive cell" },
};
