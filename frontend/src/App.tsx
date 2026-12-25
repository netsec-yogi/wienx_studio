import { Suspense, lazy, useCallback, useEffect, useState } from "react";
import { CommandPalette } from "./components/shell/CommandPalette";
import { Header } from "./components/shell/Header";
import { Onboarding } from "./components/shell/Onboarding";
import { CreateProjectDialog } from "./components/shell/ProjectDialogs";
import { Sidebar } from "./components/shell/Sidebar";
import { StatusBar } from "./components/shell/StatusBar";
import { Button } from "./components/ui/Button";
import { ErrorBoundary } from "./components/ui/ErrorBoundary";
import { EmptyState, ErrorState, LoadingState } from "./components/ui/States";
import { navigate, routeSegments, routes, useRoutePath } from "./lib/router";
import { DashboardPage } from "./pages/DashboardPage";
import { EnginePendingPage, PENDING_PAGES } from "./pages/EnginePendingPage";
import { ProjectOverviewPage } from "./pages/ProjectOverviewPage";
import { ProjectsPage } from "./pages/ProjectsPage";
import { JobDetailPage } from "./pages/jobs/JobDetailPage";
import { JobsPage } from "./pages/jobs/JobsPage";
import { SettingsPage } from "./pages/SettingsPage";
import { SystemMonitorPage } from "./pages/SystemMonitorPage";
import { ValidationPage } from "./pages/ValidationPage";
import { AppProvider } from "./state/AppProvider";
import { StructureSessionProvider } from "./state/StructureSessionProvider";
import { useApp } from "./state/contexts";

// Three.js is only needed by Structure Studio, so it is loaded with that page.
const StructureStudioPage = lazy(() => import("./pages/StructureStudioPage"));

const SIDEBAR_KEY = "wienx.sidebarCollapsed";

function storedCollapsed(): boolean {
  try {
    return window.localStorage.getItem(SIDEBAR_KEY) === "true";
  } catch {
    return false;
  }
}

function Page({ segments }: { segments: readonly string[] }) {
  const [section, detail] = segments;
  switch (section) {
    case "dashboard":
      return <DashboardPage />;
    case "projects":
      return detail === undefined ? <ProjectsPage /> : <ProjectOverviewPage projectId={detail} />;
    case "structure":
      return (
        <Suspense fallback={<LoadingState label="Loading Structure Studio…" />}>
          <StructureStudioPage />
        </Suspense>
      );
    case "calculations":
      return <EnginePendingPage spec={PENDING_PAGES.calculations} />;
    case "jobs":
      return detail === undefined ? <JobsPage /> : <JobDetailPage jobId={detail} />;
    case "visualization":
      return <EnginePendingPage spec={PENDING_PAGES.visualization} />;
    case "results":
      return <EnginePendingPage spec={PENDING_PAGES.results} />;
    case "validation":
      return <ValidationPage />;
    case "system":
      return <SystemMonitorPage />;
    case "settings":
      return <SettingsPage />;
    default:
      return (
        <div className="page">
          <EmptyState icon={null} title="Page not found" actions={<Button onClick={() => navigate(routes.dashboard)}>Go to the dashboard</Button>}>
            <p>There is no page at this address.</p>
          </EmptyState>
        </div>
      );
  }
}

function Workspace({ path }: { path: string }) {
  const { backend, retryBackend } = useApp();
  if (backend.phase === "connecting") {
    return (
      <div className="page">
        <LoadingState label="Connecting to the WienX backend…" />
      </div>
    );
  }
  if (backend.phase === "unavailable") {
    return (
      <div className="page">
        <ErrorState title="Backend unavailable" error={backend.error} onRetry={retryBackend} />
        <p className="muted" style={{ textAlign: "center" }}>
          WienX Studio needs its backend for everything it shows. It keeps trying to reconnect every few seconds.
        </p>
      </div>
    );
  }
  return (
    <ErrorBoundary
      key={path}
      fallback={(error, retry) => (
        <div className="page">
          <ErrorState title="This page failed to display" error={error} onRetry={retry} />
        </div>
      )}
    >
      <Page segments={routeSegments(path)} />
    </ErrorBoundary>
  );
}

interface ShellProps {
  paletteOpen: boolean;
  closePalette: () => void;
  onboardingRequested: boolean;
  closeOnboarding: () => void;
  createOpen: boolean;
  closeCreate: () => void;
}

function Shell({ paletteOpen, closePalette, onboardingRequested, closeOnboarding, createOpen, closeCreate }: ShellProps) {
  const { settings, updateSettings, openCreateProject } = useApp();
  const path = useRoutePath();
  const [collapsed, setCollapsed] = useState(storedCollapsed);
  const [introDismissed, setIntroDismissed] = useState(false);
  const firstRun = settings !== null && !settings.onboarding_done && !introDismissed;
  const flush = path === routes.structure;

  const toggleSidebar = () => {
    const next = !collapsed;
    setCollapsed(next);
    try {
      window.localStorage.setItem(SIDEBAR_KEY, String(next));
    } catch {
      // Without storage the choice lasts for this session only.
    }
  };

  const finishOnboarding = (createProject: boolean) => {
    setIntroDismissed(true);
    closeOnboarding();
    if (settings !== null && !settings.onboarding_done) void updateSettings({ onboarding_done: true });
    if (createProject) openCreateProject();
  };

  return (
    <div className="shell" data-collapsed={collapsed}>
      <a className="skip-link" href="#main">
        Skip to content
      </a>
      <Header />
      <Sidebar path={path} collapsed={collapsed} onToggle={toggleSidebar} />
      <main id="main" className={`main ${flush ? "main--flush" : ""}`} tabIndex={-1}>
        <Workspace path={path} />
      </main>
      <StatusBar />
      {paletteOpen && <CommandPalette onClose={closePalette} />}
      {createOpen && <CreateProjectDialog onClose={closeCreate} />}
      {(firstRun || onboardingRequested) && !createOpen && <Onboarding onDone={finishOnboarding} />}
    </div>
  );
}

export function App() {
  const [paletteOpen, setPaletteOpen] = useState(false);
  const [onboardingRequested, setOnboardingRequested] = useState(false);
  const [createOpen, setCreateOpen] = useState(false);

  const openPalette = useCallback(() => setPaletteOpen(true), []);
  const openOnboarding = useCallback(() => setOnboardingRequested(true), []);
  const openCreateProject = useCallback(() => setCreateOpen(true), []);

  useEffect(() => {
    const onKey = (event: KeyboardEvent) => {
      if ((event.ctrlKey || event.metaKey) && event.key.toLowerCase() === "k") {
        event.preventDefault();
        setPaletteOpen((open) => !open);
      }
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, []);

  return (
    <AppProvider openPalette={openPalette} openOnboarding={openOnboarding} openCreateProject={openCreateProject}>
      <StructureSessionProvider>
        <Shell
          paletteOpen={paletteOpen}
          closePalette={() => setPaletteOpen(false)}
          onboardingRequested={onboardingRequested}
          closeOnboarding={() => setOnboardingRequested(false)}
          createOpen={createOpen}
          closeCreate={() => setCreateOpen(false)}
        />
      </StructureSessionProvider>
    </AppProvider>
  );
}
