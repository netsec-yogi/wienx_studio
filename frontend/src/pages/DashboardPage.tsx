import { Atom, CircleOff, FolderPlus, FolderOpen, ShieldCheck, Upload } from "lucide-react";
import { CpuHistoryChart } from "../components/ResourceCharts";
import { recentProjects } from "../components/shell/commands";
import { Button } from "../components/ui/Button";
import { Meter } from "../components/ui/Charts";
import { PageHeader, Panel } from "../components/ui/Panel";
import { EmptyState, ErrorState, LoadingState } from "../components/ui/States";
import { formatBytes, formatDateTime, formatPercent } from "../lib/format";
import { navigate, routes } from "../lib/router";
import { useApp, useResources, useStructureSession } from "../state/contexts";
import type { Project } from "../types/api";

function Counts({ projects }: { projects: readonly Project[] }) {
  const tiles = [
    { label: "Projects", value: projects.length },
    { label: "With a structure", value: projects.filter((project) => project.has_structure).length },
    { label: "Archived", value: projects.filter((project) => project.archived).length },
  ];
  return (
    <dl className="tiles">
      {tiles.map((tile) => (
        <div key={tile.label} className="tile">
          <dt>{tile.label}</dt>
          <dd className="num">{tile.value}</dd>
        </div>
      ))}
    </dl>
  );
}

function RecentProjects({ projects }: { projects: readonly Project[] }) {
  const { setCurrentProjectId } = useApp();
  const recent = recentProjects(projects);
  if (recent.length === 0) return <p className="muted">All projects are archived. Open the Projects page to see them.</p>;
  return (
    <ul className="link-list">
      {recent.map((project) => (
        <li key={project.id}>
          <a
            href={`#${routes.project(project.id)}`}
            onClick={() => setCurrentProjectId(project.id)}
          >
            <strong>{project.name}</strong>
            <span className="muted">
              {project.formula ?? "no structure"} · modified {formatDateTime(project.modified_at)}
            </span>
          </a>
        </li>
      ))}
    </ul>
  );
}

function ResourceOverview() {
  const { latest, error } = useResources();
  if (latest === null) {
    return error === null ? <LoadingState label="Measuring…" /> : <ErrorState title="Resources could not be read" error={error} />;
  }
  const { memory, usage, cpu } = latest;
  const used = memory.total_bytes - memory.available_bytes;
  return (
    <div className="stack">
      <Meter
        label={`CPU, system-wide (${cpu.physical_cores} cores)`}
        fraction={usage.cpu_percent === null ? null : usage.cpu_percent / 100}
        text={usage.cpu_percent === null ? "first measurement pending" : formatPercent(usage.cpu_percent)}
      />
      <Meter label="Memory in use" fraction={used / memory.total_bytes} text={`${formatBytes(used)} of ${formatBytes(memory.total_bytes)}`} />
      {latest.disks.map((disk) => (
        <Meter
          key={`${disk.purpose}:${disk.path}`}
          label={`Disk: ${disk.purpose}`}
          fraction={disk.total_bytes > 0 ? (disk.total_bytes - disk.available_bytes) / disk.total_bytes : null}
          text={`${formatBytes(disk.available_bytes)} free of ${formatBytes(disk.total_bytes)}`}
        />
      ))}
      <CpuHistoryChart height={64} />
      <p className="muted">
        NUMA nodes: {latest.numa.length > 0 ? latest.numa.length : "not reported"} · GPUs:{" "}
        {latest.gpus.length > 0 ? latest.gpus.map((gpu) => gpu.name).join(", ") : "none detected"} ·{" "}
        <a href={`#${routes.system}`}>System Monitor</a>
      </p>
    </div>
  );
}

export function DashboardPage() {
  const { projects, projectsError, reloadProjects, openCreateProject, runVerification } = useApp();
  const session = useStructureSession();

  const importStructure = () => {
    session.requestImport(true);
    navigate(routes.structure);
  };

  return (
    <div className="page">
      <PageHeader title="Dashboard" description="Projects and the state of this machine. All figures are read from the backend." />

      {projects === null && projectsError === null && <LoadingState label="Loading projects…" />}
      {projects === null && projectsError !== null && (
        <ErrorState title="The projects could not be loaded" error={projectsError} onRetry={() => void reloadProjects()} />
      )}

      {projects !== null && projects.length === 0 && (
        <Panel title="Start with a project">
          <EmptyState
            icon={<FolderPlus size={28} aria-hidden />}
            title="No projects yet"
            actions={
              <Button variant="primary" icon={<FolderPlus size={15} aria-hidden />} onClick={openCreateProject}>
                Create your first project
              </Button>
            }
          >
            <p>
              A project holds a crystal structure and everything derived from it. Create one, then import a CIF or WIEN2k
              struct file, or build the cell by hand, in Structure Studio.
            </p>
          </EmptyState>
        </Panel>
      )}

      {projects !== null && projects.length > 0 && (
        <>
          <Counts projects={projects} />
          <div className="grid grid--2">
            <Panel title="Recent projects" actions={<a href={`#${routes.projects}`}>All projects</a>}>
              <RecentProjects projects={projects} />
            </Panel>
            <Panel title="Quick actions">
              <div className="row">
                <Button icon={<FolderPlus size={15} aria-hidden />} onClick={openCreateProject}>
                  New project
                </Button>
                <Button icon={<Upload size={15} aria-hidden />} onClick={importStructure}>
                  Import structure
                </Button>
                <Button icon={<Atom size={15} aria-hidden />} onClick={() => navigate(routes.structure)}>
                  Open Structure Studio
                </Button>
                <Button icon={<FolderOpen size={15} aria-hidden />} onClick={() => navigate(routes.projects)}>
                  Browse projects
                </Button>
                <Button
                  icon={<ShieldCheck size={15} aria-hidden />}
                  onClick={() => {
                    navigate(routes.validation);
                    void runVerification();
                  }}
                >
                  Run numerical verification
                </Button>
              </div>
            </Panel>
          </div>
        </>
      )}

      <div className="grid grid--2">
        <Panel title="Active calculations">
          <EmptyState icon={<CircleOff size={26} aria-hidden />} title="No calculation engine available yet">
            <p>
              This version cannot run calculations, so there is nothing to monitor here and no calculation figures are
              shown. See the Validation page for what is implemented.
            </p>
          </EmptyState>
        </Panel>
        <Panel title="Resources (live)">
          <ResourceOverview />
        </Panel>
      </div>
    </div>
  );
}
