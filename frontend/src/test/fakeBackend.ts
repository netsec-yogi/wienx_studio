// Test double for the backend: answers the operations of API_CONTRACTS.md with
// fixed, contract-shaped fixtures and records every request. Used by tests only.

import { vi } from "vitest";
import type { Checked, Feature, Project, Report, Resources, Settings, Structure, Verification } from "../types/api";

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

export interface Recorded {
  method: string;
  path: string;
  body: unknown;
}

export interface FakeBackendOptions {
  settings?: Settings;
  projects?: Project[];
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
        const request = body as { structure: Structure };
        return json(200, { structure: { ...request.structure }, report: REPORT });
      }
      default:
        break;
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
