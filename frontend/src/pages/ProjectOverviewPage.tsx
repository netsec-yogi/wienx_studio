import { Archive, ArchiveRestore, Atom, CircleOff, Copy, Pencil, Trash2 } from "lucide-react";
import { useCallback, useEffect, useState } from "react";
import { DeleteProjectDialog, DuplicateProjectDialog, EditProjectDialog } from "../components/shell/ProjectDialogs";
import { Button } from "../components/ui/Button";
import { Facts, PageHeader, Panel } from "../components/ui/Panel";
import { EmptyState, ErrorState, LoadingState } from "../components/ui/States";
import { SeverityBadge } from "../components/ui/Status";
import { formatDateTime, formatFixed } from "../lib/format";
import { navigate, routes } from "../lib/router";
import { useAsyncData } from "../lib/useAsyncData";
import { ApiError, api } from "../services/api";
import { useApp } from "../state/contexts";
import type { Checked, Project, Severity } from "../types/api";

function StructureSummary({ project }: { project: Project }) {
  const { setCurrentProjectId } = useApp();
  // modified_at changes when the structure is saved, which makes the summary reload.
  const stamp = project.modified_at;
  const load = useCallback(async (): Promise<{ checked: Checked | null; stamp: string }> => {
    try {
      return { checked: await api.projectStructure(project.id), stamp };
    } catch (error) {
      if (error instanceof ApiError && error.code === "not_found") return { checked: null, stamp };
      throw error;
    }
  }, [project.id, stamp]);
  const structure = useAsyncData(load);

  const openStudio = (
    <Button
      variant="primary"
      icon={<Atom size={15} aria-hidden />}
      onClick={() => {
        setCurrentProjectId(project.id);
        navigate(routes.structure);
      }}
    >
      Open in Structure Studio
    </Button>
  );

  if (structure.loading) return <LoadingState label="Loading the structure…" />;
  if (structure.error !== null) return <ErrorState title="The structure could not be loaded" error={structure.error} onRetry={structure.reload} />;
  const checked = structure.data?.checked ?? null;
  if (checked === null) {
    return (
      <EmptyState icon={<Atom size={26} aria-hidden />} title="This project has no structure yet" actions={openStudio}>
        <p>Import a CIF or WIEN2k struct file, or build a cell by hand, in Structure Studio.</p>
      </EmptyState>
    );
  }

  const { summary, issues, valid } = checked.report;
  const count = (severity: Severity) => issues.filter((issue) => issue.severity === severity).length;
  return (
    <div className="stack">
      {summary === null ? (
        <p>The lattice of “{checked.structure.name}” is invalid, so no summary can be given. Open it in Structure Studio to see why.</p>
      ) : (
        <Facts
          items={[
            { label: "Name", value: checked.structure.name },
            { label: "Formula", value: summary.formula },
            { label: "Sites", value: summary.site_count },
            { label: "Species", value: summary.species.map((species) => `${species.element} × ${species.count}`).join(", ") || "none" },
            {
              label: "Cell a, b, c (Å)",
              value: [summary.cell.a, summary.cell.b, summary.cell.c].map((value) => formatFixed(value, 4)).join(" · "),
            },
            {
              label: "Cell α, β, γ (°)",
              value: [summary.cell.alpha, summary.cell.beta, summary.cell.gamma].map((value) => formatFixed(value, 3)).join(" · "),
            },
            { label: "Volume", value: `${formatFixed(summary.volume, 3)} Å³` },
            { label: "Density", value: summary.density === null ? "not available" : `${formatFixed(summary.density, 4)} g/cm³` },
          ]}
        />
      )}
      <div className="row">
        <span>Validation:</span>
        {valid && issues.length === 0 && <span>no issues reported.</span>}
        {(["error", "warning", "info"] as const).map(
          (severity) =>
            count(severity) > 0 && (
              <span key={severity} className="row">
                <SeverityBadge severity={severity} />
                <span className="num">× {count(severity)}</span>
              </span>
            ),
        )}
      </div>
      <div className="row">{openStudio}</div>
    </div>
  );
}

type DialogKind = "edit" | "duplicate" | "delete" | null;

export function ProjectOverviewPage({ projectId }: { projectId: string }) {
  const { projects, projectsError, reloadProjects, currentProjectId, setCurrentProjectId, patchProject } = useApp();
  const [dialog, setDialog] = useState<DialogKind>(null);
  const project = projects?.find((entry) => entry.id === projectId) ?? null;
  const known = project !== null;

  // A project opened by its address becomes the current project.
  useEffect(() => {
    if (known && currentProjectId !== projectId) setCurrentProjectId(projectId);
  }, [known, currentProjectId, projectId, setCurrentProjectId]);

  if (projects === null) {
    return (
      <div className="page">
        {projectsError === null ? (
          <LoadingState label="Loading the project…" />
        ) : (
          <ErrorState title="The project could not be loaded" error={projectsError} onRetry={() => void reloadProjects()} />
        )}
      </div>
    );
  }
  if (project === null) {
    return (
      <div className="page">
        <EmptyState
          icon={<CircleOff size={26} aria-hidden />}
          title="Project not found"
          actions={<Button onClick={() => navigate(routes.projects)}>Back to projects</Button>}
        >
          <p>
            There is no project with the identifier <code>{projectId}</code>. It may have been deleted.
          </p>
        </EmptyState>
      </div>
    );
  }

  return (
    <div className="page">
      <PageHeader
        title={project.name}
        description={project.description || "No description."}
        actions={
          <>
            <Button icon={<Pencil size={15} aria-hidden />} onClick={() => setDialog("edit")}>
              Rename / edit
            </Button>
            <Button icon={<Copy size={15} aria-hidden />} onClick={() => setDialog("duplicate")}>
              Duplicate
            </Button>
            <Button
              icon={project.archived ? <ArchiveRestore size={15} aria-hidden /> : <Archive size={15} aria-hidden />}
              onClick={() => void patchProject(project.id, { archived: !project.archived })}
            >
              {project.archived ? "Unarchive" : "Archive"}
            </Button>
            <Button variant="danger" icon={<Trash2 size={15} aria-hidden />} onClick={() => setDialog("delete")}>
              Delete
            </Button>
          </>
        }
      />
      <div className="grid grid--2">
        <Panel title="Project">
          <Facts
            items={[
              { label: "Material or system", value: project.material || "not given" },
              { label: "Status", value: project.archived ? "Archived" : "Active" },
              { label: "Created", value: formatDateTime(project.created_at) },
              { label: "Last modified", value: formatDateTime(project.modified_at) },
              { label: "Location", value: <code>{project.path}</code> },
              { label: "Identifier", value: <code>{project.id}</code> },
            ]}
          />
        </Panel>
        <Panel title="Structure">
          <StructureSummary project={project} />
        </Panel>
      </div>
      <Panel title="Calculations">
        <EmptyState icon={<CircleOff size={26} aria-hidden />} title="No calculation engine available yet">
          <p>
            Calculations cannot be set up or run in this version. The backend records{" "}
            <span className="num">{project.calculation_count}</span> calculation{project.calculation_count === 1 ? "" : "s"} for this project.
          </p>
        </EmptyState>
      </Panel>

      {dialog === "edit" && <EditProjectDialog project={project} onClose={() => setDialog(null)} />}
      {dialog === "duplicate" && <DuplicateProjectDialog project={project} onClose={() => setDialog(null)} />}
      {dialog === "delete" && <DeleteProjectDialog project={project} onClose={() => setDialog(null)} onDeleted={() => navigate(routes.projects)} />}
    </div>
  );
}
