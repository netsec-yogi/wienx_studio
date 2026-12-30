import type {
  BandStructure,
  CellParameters,
  Checked,
  DensityOfStates,
  OpticalSpectra,
  Element,
  ErrorCode,
  ExportResult,
  Feature,
  Health,
  ImportRequest,
  ImportResult,
  JobDetail,
  JobFile,
  JobFileText,
  JobSummary,
  KMeshPreview,
  SpheresPreview,
  Layers,
  NewCalculation,
  Operation,
  PhononResult,
  VibrationalSpectra,
  VibrationalSpectraRequest,
  PhonopyAvailability,
  PostProcessing,
  Project,
  ProjectCreate,
  ProjectPatch,
  Report,
  Resources,
  Settings,
  Structure,
  SymmetryReport,
  Verification,
} from "../types/api";

export type Method = "GET" | "POST" | "PUT" | "PATCH" | "DELETE";

/** Codes produced by the transport itself, never by the backend. */
export type TransportCode = "unreachable" | "malformed_response";

/**
 * Every failed request becomes an ApiError: `code` and `message` come from the
 * backend error body when there is one, and `operation` says what was attempted.
 */
export class ApiError extends Error {
  readonly code: ErrorCode | TransportCode;
  readonly status: number;
  readonly details: unknown;
  readonly operation: string;

  constructor(args: {
    code: ErrorCode | TransportCode;
    message: string;
    status: number;
    details?: unknown;
    operation: string;
  }) {
    super(args.message);
    this.name = "ApiError";
    this.code = args.code;
    this.status = args.status;
    this.details = args.details ?? null;
    this.operation = args.operation;
  }

  /** True when the backend could not be reached at all. */
  get unreachable(): boolean {
    return this.code === "unreachable";
  }
}

interface TauriResponse {
  status: number;
  body: unknown;
}

interface TauriGlobal {
  core: { invoke: (command: string, args: Record<string, unknown>) => Promise<unknown> };
}

declare global {
  interface Window {
    __TAURI__?: TauriGlobal;
  }
}

const HTTP_PREFIX = "/api/v1";

const ERROR_CODES: readonly string[] = [
  "bad_request",
  "not_found",
  "conflict",
  "invalid_structure",
  "unsupported",
  "storage",
  "internal",
];

function isRecord(value: unknown): value is Record<string, unknown> {
  return typeof value === "object" && value !== null;
}

function isErrorCode(value: unknown): value is ErrorCode {
  return typeof value === "string" && ERROR_CODES.includes(value);
}

function tauri(): TauriGlobal | undefined {
  return typeof window === "undefined" ? undefined : window.__TAURI__;
}

function describeFailure(cause: unknown): string {
  return cause instanceof Error ? cause.message : String(cause);
}

function errorFromResponse(status: number, body: unknown, operation: string): ApiError {
  const error = isRecord(body) ? body.error : undefined;
  if (isRecord(error) && isErrorCode(error.code) && typeof error.message === "string") {
    return new ApiError({ code: error.code, message: error.message, status, details: error.details, operation });
  }
  return new ApiError({
    code: "malformed_response",
    message: `The backend answered with status ${status} but without a readable error description.`,
    status,
    operation,
  });
}

async function viaTauri(api: TauriGlobal, method: Method, path: string, body: unknown, operation: string): Promise<TauriResponse> {
  let raw: unknown;
  try {
    raw = await api.core.invoke("api_request", { method, path, body: body ?? null });
  } catch (cause) {
    throw new ApiError({
      code: "unreachable",
      message: `The WienX backend did not respond (${describeFailure(cause)}).`,
      status: 0,
      operation,
    });
  }
  if (!isRecord(raw) || typeof raw.status !== "number") {
    throw new ApiError({
      code: "malformed_response",
      message: "The WienX backend returned a response in an unexpected form.",
      status: 0,
      operation,
    });
  }
  return { status: raw.status, body: raw.body };
}

async function viaHttp(method: Method, path: string, body: unknown, operation: string): Promise<TauriResponse> {
  let response: Response;
  try {
    response = await fetch(HTTP_PREFIX + path, {
      method,
      headers: body === undefined ? { Accept: "application/json" } : { Accept: "application/json", "Content-Type": "application/json" },
      body: body === undefined ? undefined : JSON.stringify(body),
    });
  } catch (cause) {
    throw new ApiError({
      code: "unreachable",
      message: `The WienX backend could not be reached (${describeFailure(cause)}).`,
      status: 0,
      operation,
    });
  }
  const text = await response.text();
  let parsed: unknown = null;
  let readable = true;
  if (text.length > 0) {
    try {
      parsed = JSON.parse(text) as unknown;
    } catch {
      readable = false;
    }
  }
  // A proxy with no backend behind it answers 502–504 without the contract's error body.
  const gateway = response.status >= 502 && response.status <= 504 && !(isRecord(parsed) && isRecord(parsed.error));
  if (gateway) {
    throw new ApiError({
      code: "unreachable",
      message: `The WienX backend could not be reached (gateway status ${response.status}).`,
      status: response.status,
      operation,
    });
  }
  if (!readable) {
    throw new ApiError({
      code: "malformed_response",
      message: `The backend answered with status ${response.status} and a body that is not JSON.`,
      status: response.status,
      operation,
    });
  }
  return { status: response.status, body: parsed };
}

/**
 * The single entry point to the backend. Uses the Tauri command when running in
 * the desktop shell and HTTP otherwise; both reach the same Rust handler.
 */
export async function request<T>(method: Method, path: string, body?: unknown, operation?: string): Promise<T> {
  const what = operation ?? `${method} ${path}`;
  const api = tauri();
  const response = api ? await viaTauri(api, method, path, body, what) : await viaHttp(method, path, body, what);
  if (response.status >= 400) throw errorFromResponse(response.status, response.body, what);
  return response.body as T;
}

const id = (value: string): string => encodeURIComponent(value);

export const api = {
  health: () => request<Health>("GET", "/system/health", undefined, "Check the backend"),
  resources: () => request<Resources>("GET", "/system/resources", undefined, "Read system resources"),
  verification: () => request<Verification | null>("GET", "/system/verification", undefined, "Read the verification results"),
  runVerification: () => request<Verification>("POST", "/system/verification/run", undefined, "Run the numerical verification"),
  features: () => request<Feature[]>("GET", "/features", undefined, "Read the feature matrix"),
  elements: () => request<Element[]>("GET", "/elements", undefined, "Read the element table"),

  settings: () => request<Settings>("GET", "/settings", undefined, "Read the settings"),
  saveSettings: (settings: Settings) => request<Settings>("PUT", "/settings", settings, "Save the settings"),

  projects: () => request<Project[]>("GET", "/projects", undefined, "List the projects"),
  project: (projectId: string) => request<Project>("GET", `/projects/${id(projectId)}`, undefined, "Open the project"),
  createProject: (body: ProjectCreate) => request<Project>("POST", "/projects", body, "Create the project"),
  patchProject: (projectId: string, body: ProjectPatch) =>
    request<Project>("PATCH", `/projects/${id(projectId)}`, body, "Update the project"),
  deleteProject: (projectId: string) =>
    request<{ trashed_to: string }>("DELETE", `/projects/${id(projectId)}`, undefined, "Delete the project"),
  duplicateProject: (projectId: string, name: string) =>
    request<Project>("POST", `/projects/${id(projectId)}/duplicate`, { name }, "Duplicate the project"),
  projectStructure: (projectId: string) =>
    request<Checked>("GET", `/projects/${id(projectId)}/structure`, undefined, "Load the project structure"),
  saveProjectStructure: (projectId: string, structure: Structure) =>
    request<Checked>("PUT", `/projects/${id(projectId)}/structure`, structure, "Save the structure to the project"),

  validateStructure: (structure: Structure) => request<Report>("POST", "/structures/validate", structure, "Validate the structure"),
  editStructure: (structure: Structure, operation: Operation) =>
    request<Checked>("POST", "/structures/edit", { structure, operation }, "Edit the structure"),
  importStructure: (body: ImportRequest) => request<ImportResult>("POST", "/structures/import", body, `Import ${body.filename}`),
  exportStructure: (structure: Structure) =>
    request<ExportResult>("POST", "/structures/export", { structure, format: "cif" }, "Export the structure as CIF"),
  symmetry: (structure: Structure, tolerance?: number) =>
    request<SymmetryReport>(
      "POST",
      "/structures/symmetry",
      tolerance === undefined ? { structure } : { structure, tolerance },
      "Analyse the symmetry",
    ),
  layers: (structure: Structure, axis: number, tolerance?: number) =>
    request<Layers>(
      "POST",
      "/structures/layers",
      tolerance === undefined ? { structure, axis } : { structure, axis, tolerance },
      "Find the layers of the structure",
    ),
  newStructure: (name: string, cell: CellParameters) =>
    request<Checked>("POST", "/structures/new", { name, cell }, "Create a new structure"),

  jobs: () => request<JobSummary[]>("GET", "/jobs", undefined, "List the calculations"),
  projectJobs: (projectId: string) => request<JobSummary[]>("GET", `/projects/${id(projectId)}/jobs`, undefined, "List the calculations of the project"),
  job: (jobId: string) => request<JobDetail>("GET", `/jobs/${id(jobId)}`, undefined, "Read the calculation"),
  submitJob: (body: NewCalculation) => request<JobSummary>("POST", "/jobs", body, "Start the calculation"),
  kmesh: (body: NewCalculation) => request<KMeshPreview>("POST", "/jobs/kmesh", body, "Count the k-points"),
  spheres: (body: NewCalculation) => request<SpheresPreview>("POST", "/jobs/spheres", body, "Check the spheres"),
  postProcessJob: (jobId: string, asked: PostProcessing) =>
    request<JobSummary>("POST", `/jobs/${id(jobId)}/postprocess`, asked, "Ask for band structure, densities of states or optical spectra"),
  continueJob: (jobId: string) => request<JobSummary>("POST", `/jobs/${id(jobId)}/continue`, undefined, "Continue the calculation"),
  stopJob: (jobId: string) => request<JobSummary>("POST", `/jobs/${id(jobId)}/stop`, undefined, "Stop the calculation after its iteration"),
  cancelJob: (jobId: string) => request<JobSummary>("POST", `/jobs/${id(jobId)}/cancel`, undefined, "Cancel the calculation"),
  deleteJob: (jobId: string) => request<{ deleted: boolean }>("DELETE", `/jobs/${id(jobId)}`, undefined, "Delete the calculation"),
  jobLog: (jobId: string) => request<{ text: string }>("GET", `/jobs/${id(jobId)}/log`, undefined, "Read the output of the calculation"),
  jobDos: (jobId: string) => request<DensityOfStates>("GET", `/jobs/${id(jobId)}/dos`, undefined, "Read the densities of states"),
  jobOptics: (jobId: string) => request<OpticalSpectra>("GET", `/jobs/${id(jobId)}/optics`, undefined, "Read the optical spectra"),
  jobPhonons: (jobId: string) => request<PhononResult>("GET", `/jobs/${id(jobId)}/phonons`, undefined, "Read the phonons"),
  phononSpectra: (jobId: string, asked: VibrationalSpectraRequest) =>
    request<VibrationalSpectra>("POST", `/jobs/${id(jobId)}/phonons/spectra`, asked, "Draw the spectra"),
  phonopy: () => request<PhonopyAvailability>("GET", "/system/phonopy", undefined, "Look for Phonopy"),
  jobBands: (jobId: string) => request<BandStructure>("GET", `/jobs/${id(jobId)}/bands`, undefined, "Read the band structure"),
  jobFiles: (jobId: string) => request<JobFile[]>("GET", `/jobs/${id(jobId)}/files`, undefined, "List the files of the calculation"),
  jobFile: (jobId: string, name: string) =>
    request<JobFileText>("GET", `/jobs/${id(jobId)}/files/${id(name)}`, undefined, `Read ${name}`),
};

/** One-line description for the user: what failed and why. */
export function describeError(error: unknown): string {
  if (error instanceof ApiError) return `${error.operation} failed: ${error.message} [${error.code}]`;
  if (error instanceof Error) return error.message;
  return String(error);
}
