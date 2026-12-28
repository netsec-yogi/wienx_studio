import { createContext, useContext } from "react";
import type { ToastKind } from "../components/ui/Toasts";
import type { History } from "../lib/history";
import type { SiteGroup } from "./sessionReducer";
import type {
  Checked,
  Element,
  Health,
  Operation,
  Project,
  ProjectCreate,
  ProjectPatch,
  Resources,
  Settings,
  SymmetryReport,
  Structure,
  Verification,
} from "../types/api";

export type BackendState =
  | { phase: "connecting" }
  | { phase: "ok"; health: Health }
  | { phase: "unavailable"; error: unknown };

export interface VerificationState {
  /** "idle" until the stored result has been asked for. */
  phase: "idle" | "loading" | "running" | "ready" | "error";
  /** null when the verification has not been executed in this backend session. */
  result: Verification | null;
  error: unknown;
}

export interface AppContextValue {
  backend: BackendState;
  retryBackend: () => void;

  settings: Settings | null;
  /** Why the settings could not be read, when they could not. */
  settingsError: unknown;
  updateSettings: (patch: Partial<Settings>) => Promise<boolean>;

  projects: Project[] | null;
  projectsError: unknown;
  reloadProjects: () => Promise<void>;
  createProject: (body: ProjectCreate) => Promise<Project | null>;
  patchProject: (id: string, patch: ProjectPatch) => Promise<Project | null>;
  duplicateProject: (id: string, name: string) => Promise<Project | null>;
  deleteProject: (id: string) => Promise<boolean>;

  currentProjectId: string | null;
  currentProject: Project | null;
  setCurrentProjectId: (id: string | null) => void;

  elements: Element[];

  verification: VerificationState;
  loadVerification: () => Promise<void>;
  runVerification: () => Promise<void>;

  notify: (kind: ToastKind, title: string, detail?: string) => void;
  /** Shows a failed operation to the user: what failed and the backend's message. */
  reportError: (error: unknown) => void;

  openPalette: () => void;
  openOnboarding: () => void;
  openCreateProject: () => void;
}

/** One measurement of /system/resources, kept while the application is open. */
export interface ResourceSample {
  measuredAt: string;
  cpuPercent: number | null;
  memoryUsedBytes: number;
  swapUsedBytes: number;
  processRssBytes: number;
  processThreads: number;
}

export interface ResourcesContextValue {
  latest: Resources | null;
  history: ResourceSample[];
  error: unknown;
}

export const POLL_INTERVAL_MS = 3000;
export const HISTORY_SAMPLES = 200;

export type LoadPhase = "idle" | "loading" | "ready" | "error";

export interface SymmetryResult {
  report: SymmetryReport;
  /** The structure the analysis was made for; stale once the structure changes. */
  structure: Structure;
}

export interface StructureSessionValue {
  /** Project whose structure is being edited; null for a structure not attached to a project. */
  projectId: string | null;
  phase: LoadPhase;
  loadError: unknown;
  history: History<Checked>;
  current: Checked | null;
  dirty: boolean;
  busy: boolean;
  selection: number[];
  /** Atoms not drawn in the view (display only). */
  hidden: number[];
  /** Named selections of this editing session. */
  groups: SiteGroup[];
  symmetry: SymmetryResult | null;
  symmetryBusy: boolean;
  importRequested: boolean;

  loadProject: (projectId: string | null) => Promise<void>;
  attachToProject: (projectId: string) => void;
  apply: (operation: Operation) => Promise<boolean>;
  adopt: (checked: Checked) => void;
  save: () => Promise<boolean>;
  undo: () => void;
  redo: () => void;
  select: (sites: number[]) => void;
  hide: (sites: number[]) => void;
  showAll: () => void;
  saveGroup: (name: string, sites: number[]) => void;
  removeGroup: (name: string) => void;
  analyseSymmetry: (tolerance: number | undefined) => Promise<void>;
  requestImport: (requested: boolean) => void;
}

export const AppContext = createContext<AppContextValue | null>(null);
export const ResourcesContext = createContext<ResourcesContextValue | null>(null);
export const StructureSessionContext = createContext<StructureSessionValue | null>(null);

function required<T>(value: T | null, name: string): T {
  if (value === null) throw new Error(`${name} is used outside its provider`);
  return value;
}

export function useApp(): AppContextValue {
  return required(useContext(AppContext), "AppContext");
}

export function useResources(): ResourcesContextValue {
  return required(useContext(ResourcesContext), "ResourcesContext");
}

export function useStructureSession(): StructureSessionValue {
  return required(useContext(StructureSessionContext), "StructureSessionContext");
}
