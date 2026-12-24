import { Archive, ArchiveRestore, Copy, FolderOpen, FolderPlus, LayoutGrid, Pencil, Search, Table2, Trash2 } from "lucide-react";
import { useMemo, useState } from "react";
import { DeleteProjectDialog, DuplicateProjectDialog, EditProjectDialog } from "../components/shell/ProjectDialogs";
import { Button, IconButton } from "../components/ui/Button";
import { PageHeader } from "../components/ui/Panel";
import { EmptyState, ErrorState, LoadingState } from "../components/ui/States";
import { StatusBadge } from "../components/ui/Status";
import { formatDateTime } from "../lib/format";
import { fuzzyFilter } from "../lib/fuzzy";
import { navigate, routes } from "../lib/router";
import { useApp } from "../state/contexts";
import type { Project } from "../types/api";

type SortKey = "modified" | "created" | "name";
type Filter = "active" | "archived" | "all";
type View = "table" | "grid";
type DialogState = { kind: "edit" | "duplicate" | "delete"; project: Project } | null;

const SORTS: Record<SortKey, (x: Project, y: Project) => number> = {
  modified: (x, y) => y.modified_at.localeCompare(x.modified_at),
  created: (x, y) => y.created_at.localeCompare(x.created_at),
  name: (x, y) => x.name.localeCompare(y.name),
};

function structureText(project: Project): string {
  if (!project.has_structure) return "No structure";
  const sites = project.site_count === null ? "" : ` · ${project.site_count} site${project.site_count === 1 ? "" : "s"}`;
  return `${project.formula ?? "Structure"}${sites}`;
}

function ArchiveBadge({ archived }: { archived: boolean }) {
  return archived ? (
    <StatusBadge tone="neutral" icon={<Archive size={14} aria-hidden />}>
      Archived
    </StatusBadge>
  ) : (
    <StatusBadge tone="info" icon={<FolderOpen size={14} aria-hidden />}>
      Active
    </StatusBadge>
  );
}

interface RowActions {
  open: (project: Project) => void;
  dialog: (state: DialogState) => void;
  toggleArchive: (project: Project) => void;
}

function Actions({ project, actions }: { project: Project; actions: RowActions }) {
  return (
    <div className="row-actions">
      <IconButton label={`Open ${project.name}`} onClick={() => actions.open(project)}>
        <FolderOpen size={15} aria-hidden />
      </IconButton>
      <IconButton label={`Rename ${project.name}`} onClick={() => actions.dialog({ kind: "edit", project })}>
        <Pencil size={15} aria-hidden />
      </IconButton>
      <IconButton label={`Duplicate ${project.name}`} onClick={() => actions.dialog({ kind: "duplicate", project })}>
        <Copy size={15} aria-hidden />
      </IconButton>
      <IconButton label={project.archived ? `Unarchive ${project.name}` : `Archive ${project.name}`} onClick={() => actions.toggleArchive(project)}>
        {project.archived ? <ArchiveRestore size={15} aria-hidden /> : <Archive size={15} aria-hidden />}
      </IconButton>
      <IconButton label={`Delete ${project.name}`} onClick={() => actions.dialog({ kind: "delete", project })}>
        <Trash2 size={15} aria-hidden />
      </IconButton>
    </div>
  );
}

function ProjectTable({ projects, actions }: { projects: readonly Project[]; actions: RowActions }) {
  return (
    <div className="table-wrap">
      <table className="table">
        <caption className="sr-only">Projects</caption>
        <thead>
          <tr>
            <th scope="col">Name</th>
            <th scope="col">Material</th>
            <th scope="col">Structure</th>
            <th scope="col" className="table__num">
              Calculations
            </th>
            <th scope="col">Modified</th>
            <th scope="col">Location</th>
            <th scope="col">Status</th>
            <th scope="col">Actions</th>
          </tr>
        </thead>
        <tbody>
          {projects.map((project) => (
            <tr key={project.id}>
              <th scope="row">
                <button type="button" className="link-btn" onClick={() => actions.open(project)}>
                  {project.name}
                </button>
              </th>
              <td>{project.material || <span className="muted">–</span>}</td>
              <td>{structureText(project)}</td>
              <td className="table__num num">{project.calculation_count}</td>
              <td className="num">{formatDateTime(project.modified_at)}</td>
              <td className="table__path mono" title={project.path}>
                {project.path}
              </td>
              <td>
                <ArchiveBadge archived={project.archived} />
              </td>
              <td>
                <Actions project={project} actions={actions} />
              </td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

function ProjectGrid({ projects, actions }: { projects: readonly Project[]; actions: RowActions }) {
  return (
    <ul className="grid grid--3 card-list">
      {projects.map((project) => (
        <li key={project.id} className="card">
          <div className="row row--between">
            <button type="button" className="link-btn card__title" onClick={() => actions.open(project)}>
              {project.name}
            </button>
            <ArchiveBadge archived={project.archived} />
          </div>
          <p className="muted">{project.material || "No material given"}</p>
          <p>{structureText(project)}</p>
          <p className="muted num">Modified {formatDateTime(project.modified_at)}</p>
          <Actions project={project} actions={actions} />
        </li>
      ))}
    </ul>
  );
}

export function ProjectsPage() {
  const { projects, projectsError, reloadProjects, openCreateProject, setCurrentProjectId, patchProject, notify } = useApp();
  const [query, setQuery] = useState("");
  const [sort, setSort] = useState<SortKey>("modified");
  const [filter, setFilter] = useState<Filter>("active");
  const [view, setView] = useState<View>("table");
  const [dialog, setDialog] = useState<DialogState>(null);

  const visible = useMemo(() => {
    const filtered = (projects ?? []).filter((project) => filter === "all" || project.archived === (filter === "archived"));
    const sorted = [...filtered].sort(SORTS[sort]);
    if (query.trim().length === 0) return sorted;
    return fuzzyFilter(
      sorted.map((project) => ({ project, title: project.name, keywords: `${project.material} ${project.formula ?? ""} ${project.description}` })),
      query,
    ).map((entry) => entry.project);
  }, [projects, filter, sort, query]);

  const actions: RowActions = {
    open: (project) => {
      setCurrentProjectId(project.id);
      navigate(routes.project(project.id));
    },
    dialog: setDialog,
    toggleArchive: (project) => {
      void patchProject(project.id, { archived: !project.archived }).then((updated) => {
        if (updated !== null) notify("success", updated.archived ? `“${updated.name}” archived` : `“${updated.name}” restored from the archive`);
      });
    },
  };

  const createButton = (
    <Button variant="primary" icon={<FolderPlus size={15} aria-hidden />} onClick={openCreateProject}>
      New project
    </Button>
  );

  return (
    <div className="page">
      <PageHeader title="Projects" description="Each project is a folder in the WienX data directory." actions={createButton} />

      {projects === null && projectsError === null && <LoadingState label="Loading projects…" />}
      {projectsError !== null && <ErrorState title="The projects could not be loaded" error={projectsError} onRetry={() => void reloadProjects()} />}

      {projects !== null && projects.length === 0 && (
        <EmptyState icon={<FolderPlus size={28} aria-hidden />} title="No projects yet" actions={createButton}>
          <p>Create a project to start working on a crystal structure.</p>
        </EmptyState>
      )}

      {projects !== null && projects.length > 0 && (
        <>
          <div className="toolbar" role="search">
            <label className="search">
              <Search size={14} aria-hidden />
              <span className="sr-only">Search projects</span>
              <input type="search" placeholder="Search by name, material or formula" value={query} onChange={(event) => setQuery(event.target.value)} />
            </label>
            <label className="toolbar__field">
              <span>Show</span>
              <select className="input" value={filter} onChange={(event) => setFilter(event.target.value as Filter)}>
                <option value="active">Active</option>
                <option value="archived">Archived</option>
                <option value="all">All</option>
              </select>
            </label>
            <label className="toolbar__field">
              <span>Sort by</span>
              <select className="input" value={sort} disabled={query.trim().length > 0} onChange={(event) => setSort(event.target.value as SortKey)}>
                <option value="modified">Last modified</option>
                <option value="created">Created</option>
                <option value="name">Name</option>
              </select>
            </label>
            <span className="toolbar__spacer" />
            <div className="segmented" role="group" aria-label="View">
              <IconButton label="Table view" pressed={view === "table"} onClick={() => setView("table")}>
                <Table2 size={15} aria-hidden />
              </IconButton>
              <IconButton label="Grid view" pressed={view === "grid"} onClick={() => setView("grid")}>
                <LayoutGrid size={15} aria-hidden />
              </IconButton>
            </div>
          </div>

          <p className="muted" role="status">
            {visible.length} of {projects.length} project{projects.length === 1 ? "" : "s"} shown
            {query.trim().length > 0 ? ", ordered by how well they match the search" : ""}.
          </p>

          {visible.length === 0 && (
            <EmptyState icon={<Search size={26} aria-hidden />} title="No project matches">
              <p>Change the search text or the “Show” filter.</p>
            </EmptyState>
          )}
          {visible.length > 0 && view === "table" && <ProjectTable projects={visible} actions={actions} />}
          {visible.length > 0 && view === "grid" && <ProjectGrid projects={visible} actions={actions} />}
        </>
      )}

      {dialog?.kind === "edit" && <EditProjectDialog project={dialog.project} onClose={() => setDialog(null)} />}
      {dialog?.kind === "duplicate" && <DuplicateProjectDialog project={dialog.project} onClose={() => setDialog(null)} />}
      {dialog?.kind === "delete" && <DeleteProjectDialog project={dialog.project} onClose={() => setDialog(null)} />}
    </div>
  );
}
