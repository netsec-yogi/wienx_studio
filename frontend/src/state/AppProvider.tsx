import { useCallback, useEffect, useMemo, useRef, useState, type ReactNode } from "react";
import { Toasts, type Toast, type ToastKind } from "../components/ui/Toasts";
import { ApiError, api, describeError } from "../services/api";
import type { Element, Project, ProjectCreate, ProjectPatch, Resources, Settings } from "../types/api";
import {
  AppContext,
  HISTORY_SAMPLES,
  POLL_INTERVAL_MS,
  ResourcesContext,
  type AppContextValue,
  type BackendState,
  type ResourceSample,
  type ResourcesContextValue,
  type VerificationState,
} from "./contexts";

const CURRENT_PROJECT_KEY = "wienx.currentProject";
const TOAST_LIFETIME_MS = 6000;

function storedProjectId(): string | null {
  try {
    return window.localStorage.getItem(CURRENT_PROJECT_KEY);
  } catch {
    return null;
  }
}

function storeProjectId(id: string | null): void {
  try {
    if (id === null) window.localStorage.removeItem(CURRENT_PROJECT_KEY);
    else window.localStorage.setItem(CURRENT_PROJECT_KEY, id);
  } catch {
    // Storage can be unavailable (private mode); the selection then lasts for this session only.
  }
}

function sampleOf(resources: Resources): ResourceSample {
  return {
    measuredAt: resources.measured_at,
    cpuPercent: resources.usage.cpu_percent,
    memoryUsedBytes: resources.memory.total_bytes - resources.memory.available_bytes,
    swapUsedBytes: resources.memory.swap_total_bytes - resources.memory.swap_free_bytes,
    processRssBytes: resources.usage.process_rss_bytes,
    processThreads: resources.usage.process_threads,
  };
}

function resolveTheme(setting: Settings["theme"], systemDark: boolean): "light" | "dark" {
  if (setting === "system") return systemDark ? "dark" : "light";
  return setting;
}

function useSystemDark(): boolean {
  const [dark, setDark] = useState(() => window.matchMedia("(prefers-color-scheme: dark)").matches);
  useEffect(() => {
    const query = window.matchMedia("(prefers-color-scheme: dark)");
    const listener = (event: MediaQueryListEvent) => setDark(event.matches);
    query.addEventListener("change", listener);
    return () => query.removeEventListener("change", listener);
  }, []);
  return dark;
}

interface UiHandlers {
  openPalette: () => void;
  openOnboarding: () => void;
  openCreateProject: () => void;
}

interface AppProviderProps extends UiHandlers {
  children: ReactNode;
}

export function AppProvider({ children, openPalette, openOnboarding, openCreateProject }: AppProviderProps) {
  const [backend, setBackend] = useState<BackendState>({ phase: "connecting" });
  const [settings, setSettings] = useState<Settings | null>(null);
  const [settingsError, setSettingsError] = useState<unknown>(null);
  const [projects, setProjects] = useState<Project[] | null>(null);
  const [projectsError, setProjectsError] = useState<unknown>(null);
  const [elements, setElements] = useState<Element[]>([]);
  const [currentProjectId, setCurrentId] = useState<string | null>(storedProjectId);
  const [toasts, setToasts] = useState<Toast[]>([]);
  const [resources, setResources] = useState<ResourcesContextValue>({ latest: null, history: [], error: null });
  const [verification, setVerification] = useState<VerificationState>({ phase: "idle", result: null, error: null });
  const nextToastId = useRef(1);
  const settingsRef = useRef<Settings | null>(null);

  const dismissToast = useCallback((id: number) => setToasts((list) => list.filter((toast) => toast.id !== id)), []);

  const notify = useCallback(
    (kind: ToastKind, title: string, detail?: string) => {
      const id = nextToastId.current;
      nextToastId.current += 1;
      setToasts((list) => [...list.slice(-4), { id, kind, title, detail }]);
      if (kind !== "error") window.setTimeout(() => dismissToast(id), TOAST_LIFETIME_MS);
    },
    [dismissToast],
  );

  const reportError = useCallback(
    (error: unknown) => {
      if (error instanceof ApiError) {
        if (error.unreachable) setBackend({ phase: "unavailable", error });
        notify("error", `${error.operation} failed`, `${error.message} [${error.code}]`);
      } else {
        notify("error", "Unexpected error", describeError(error));
      }
    },
    [notify],
  );

  const reloadProjects = useCallback(async () => {
    try {
      setProjects(await api.projects());
      setProjectsError(null);
    } catch (error) {
      setProjectsError(error);
    }
  }, []);

  /** Health first; the rest of the start-up data only once the backend answers. */
  const connect = useCallback(async () => {
    let health;
    try {
      health = await api.health();
    } catch (error) {
      setBackend({ phase: "unavailable", error });
      return;
    }
    setBackend({ phase: "ok", health });
    const [settingsResult, elementsResult] = await Promise.allSettled([api.settings(), api.elements(), reloadProjects()]);
    if (settingsResult.status === "fulfilled") {
      settingsRef.current = settingsResult.value;
      setSettings(settingsResult.value);
      setSettingsError(null);
    } else {
      setSettingsError(settingsResult.reason);
    }
    if (elementsResult.status === "fulfilled") setElements(elementsResult.value);
    else reportError(elementsResult.reason);
  }, [reloadProjects, reportError]);

  const retryBackend = useCallback(() => {
    setBackend({ phase: "connecting" });
    void connect();
  }, [connect]);

  useEffect(() => {
    void connect();
  }, [connect]);

  // One timer: measures resources while the backend is up, probes for it while it is down.
  const phase = backend.phase;
  useEffect(() => {
    if (phase === "connecting") return;
    let cancelled = false;
    const tick = async () => {
      if (phase === "unavailable") {
        await connect();
        return;
      }
      try {
        const latest = await api.resources();
        if (cancelled) return;
        setResources((previous) => ({
          latest,
          history: [...previous.history, sampleOf(latest)].slice(-HISTORY_SAMPLES),
          error: null,
        }));
      } catch (error) {
        if (cancelled) return;
        if (error instanceof ApiError && error.unreachable) setBackend({ phase: "unavailable", error });
        else setResources((previous) => ({ ...previous, error }));
      }
    };
    if (phase === "ok") void tick();
    const timer = window.setInterval(() => void tick(), POLL_INTERVAL_MS);
    return () => {
      cancelled = true;
      window.clearInterval(timer);
    };
  }, [phase, connect]);

  const updateSettings = useCallback(
    async (patch: Partial<Settings>) => {
      const previous = settingsRef.current;
      if (previous === null) return false;
      const next = { ...previous, ...patch };
      settingsRef.current = next;
      setSettings(next);
      try {
        const saved = await api.saveSettings(next);
        if (settingsRef.current === next) {
          settingsRef.current = saved;
          setSettings(saved);
        }
        return true;
      } catch (error) {
        if (settingsRef.current === next) {
          settingsRef.current = previous;
          setSettings(previous);
        }
        reportError(error);
        return false;
      }
    },
    [reportError],
  );

  const setCurrentProjectId = useCallback((id: string | null) => {
    storeProjectId(id);
    setCurrentId(id);
  }, []);

  const replaceProject = useCallback((project: Project) => {
    setProjects((list) => {
      if (list === null) return [project];
      return list.some((entry) => entry.id === project.id)
        ? list.map((entry) => (entry.id === project.id ? project : entry))
        : [...list, project];
    });
  }, []);

  const createProject = useCallback(
    async (body: ProjectCreate) => {
      try {
        const project = await api.createProject(body);
        replaceProject(project);
        return project;
      } catch (error) {
        reportError(error);
        return null;
      }
    },
    [replaceProject, reportError],
  );

  const patchProject = useCallback(
    async (id: string, patch: ProjectPatch) => {
      try {
        const project = await api.patchProject(id, patch);
        replaceProject(project);
        return project;
      } catch (error) {
        reportError(error);
        return null;
      }
    },
    [replaceProject, reportError],
  );

  const duplicateProject = useCallback(
    async (id: string, name: string) => {
      try {
        const project = await api.duplicateProject(id, name);
        replaceProject(project);
        return project;
      } catch (error) {
        reportError(error);
        return null;
      }
    },
    [replaceProject, reportError],
  );

  const deleteProject = useCallback(
    async (id: string) => {
      try {
        const result = await api.deleteProject(id);
        setProjects((list) => (list === null ? list : list.filter((entry) => entry.id !== id)));
        setCurrentId((current) => {
          if (current !== id) return current;
          storeProjectId(null);
          return null;
        });
        notify("success", "Project moved to the trash", result.trashed_to);
        return true;
      } catch (error) {
        reportError(error);
        return false;
      }
    },
    [notify, reportError],
  );

  const loadVerification = useCallback(async () => {
    setVerification((previous) => (previous.phase === "running" ? previous : { ...previous, phase: "loading", error: null }));
    try {
      const result = await api.verification();
      setVerification((previous) => (previous.phase === "running" ? previous : { phase: "ready", result, error: null }));
    } catch (error) {
      setVerification((previous) => (previous.phase === "running" ? previous : { ...previous, phase: "error", error }));
    }
  }, []);

  const runVerification = useCallback(async () => {
    setVerification((previous) => ({ ...previous, phase: "running", error: null }));
    try {
      const result = await api.runVerification();
      setVerification({ phase: "ready", result, error: null });
      const failed = result.tests.filter((test) => test.status === "failed").length;
      if (failed === 0) notify("success", "Numerical verification finished", `${result.tests.length} tests passed.`);
      else notify("warning", "Numerical verification finished", `${failed} of ${result.tests.length} tests failed.`);
    } catch (error) {
      setVerification((previous) => ({ ...previous, phase: "error", error }));
      reportError(error);
    }
  }, [notify, reportError]);

  const systemDark = useSystemDark();
  const theme = resolveTheme(settings?.theme ?? "system", systemDark);
  const density = settings?.density ?? "standard";
  useEffect(() => {
    document.documentElement.dataset.theme = theme;
    document.documentElement.dataset.density = density;
  }, [theme, density]);

  const currentProject = useMemo(
    () => projects?.find((project) => project.id === currentProjectId) ?? null,
    [projects, currentProjectId],
  );

  const value = useMemo<AppContextValue>(
    () => ({
      backend,
      retryBackend,
      settings,
      settingsError,
      updateSettings,
      projects,
      projectsError,
      reloadProjects,
      createProject,
      patchProject,
      duplicateProject,
      deleteProject,
      currentProjectId: currentProject?.id ?? null,
      currentProject,
      setCurrentProjectId,
      elements,
      verification,
      loadVerification,
      runVerification,
      notify,
      reportError,
      openPalette,
      openOnboarding,
      openCreateProject,
    }),
    [
      backend,
      retryBackend,
      settings,
      settingsError,
      updateSettings,
      projects,
      projectsError,
      reloadProjects,
      createProject,
      patchProject,
      duplicateProject,
      deleteProject,
      currentProject,
      setCurrentProjectId,
      elements,
      verification,
      loadVerification,
      runVerification,
      notify,
      reportError,
      openPalette,
      openOnboarding,
      openCreateProject,
    ],
  );

  return (
    <AppContext.Provider value={value}>
      <ResourcesContext.Provider value={resources}>
        {children}
        <Toasts toasts={toasts} onDismiss={dismissToast} />
      </ResourcesContext.Provider>
    </AppContext.Provider>
  );
}
