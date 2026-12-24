import { Atom, Download, FilePlus2, Redo2, Save, Undo2, Upload } from "lucide-react";
import { useEffect, useState } from "react";
import { Button } from "../components/ui/Button";
import { EmptyState, ErrorState, LoadingState } from "../components/ui/States";
import { downloadText } from "../lib/download";
import { canRedo, canUndo } from "../lib/history";
import { api } from "../services/api";
import { useApp, useStructureSession } from "../state/contexts";
import { PropertiesPanel } from "./structure/PropertiesPanel";
import { StatusStrip } from "./structure/StatusStrip";
import { ImportDialog, NewStructureDialog } from "./structure/StructureDialogs";
import { StructureTree } from "./structure/StructureTree";
import { SymmetryPanel } from "./structure/SymmetryPanel";
import { Viewport } from "./structure/Viewport";

function isTextEntry(target: EventTarget | null): boolean {
  return target instanceof HTMLElement && (target.isContentEditable || ["INPUT", "TEXTAREA", "SELECT"].includes(target.tagName));
}

/** Shown when the project chosen in the header is not the one the unsaved structure belongs to. */
function ProjectMismatch() {
  const { projects, currentProject, setCurrentProjectId } = useApp();
  const session = useStructureSession();
  const owner = projects?.find((project) => project.id === session.projectId) ?? null;
  const target = currentProject === null ? "no project" : `“${currentProject.name}”`;

  return (
    <div className="notice notice--warning" role="alert">
      <div className="stack stack--tight">
        <strong>
          {owner === null
            ? "The structure being edited is not saved in any project."
            : `The structure being edited has unsaved changes and belongs to “${owner.name}”.`}
        </strong>
        <span>The header now shows {target}. Choose what to do with the unsaved structure.</span>
        <div className="row">
          {owner !== null && <Button onClick={() => setCurrentProjectId(owner.id)}>Go back to “{owner.name}”</Button>}
          {owner === null && currentProject !== null && (
            <Button onClick={() => session.attachToProject(currentProject.id)}>Keep it for “{currentProject.name}” (not saved until you press Save)</Button>
          )}
          <Button variant="danger" onClick={() => void session.loadProject(currentProject?.id ?? null)}>
            Discard it{currentProject === null ? "" : ` and load “${currentProject.name}”`}
          </Button>
        </div>
      </div>
    </div>
  );
}

export default function StructureStudioPage() {
  const { currentProjectId, currentProject, projects, elements, reportError, openCreateProject } = useApp();
  const session = useStructureSession();
  const [dialog, setDialog] = useState<"import" | "new" | null>(null);
  const [exporting, setExporting] = useState(false);
  const { current, dirty, projectId, phase, loadProject, importRequested, requestImport, undo, redo, save } = session;
  const mismatch = projects !== null && currentProjectId !== projectId;

  // Follow the project selected in the header, unless that would throw away unsaved work.
  useEffect(() => {
    if (projects === null) return;
    if (phase === "idle" || (currentProjectId !== projectId && !dirty)) void loadProject(currentProjectId);
  }, [projects, currentProjectId, projectId, dirty, phase, loadProject]);

  const importOpen = dialog === "import" || importRequested;
  const closeDialog = () => {
    setDialog(null);
    if (importRequested) requestImport(false);
  };

  useEffect(() => {
    const onKey = (event: KeyboardEvent) => {
      if (!(event.ctrlKey || event.metaKey) || isTextEntry(event.target)) return;
      const key = event.key.toLowerCase();
      if (key === "z") {
        event.preventDefault();
        if (event.shiftKey) redo();
        else undo();
      } else if (key === "y") {
        event.preventDefault();
        redo();
      } else if (key === "s") {
        event.preventDefault();
        void save();
      }
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [undo, redo, save]);

  useEffect(() => {
    if (!dirty) return;
    const warn = (event: BeforeUnloadEvent) => event.preventDefault();
    window.addEventListener("beforeunload", warn);
    return () => window.removeEventListener("beforeunload", warn);
  }, [dirty]);

  const exportCif = async () => {
    if (current === null) return;
    setExporting(true);
    try {
      const file = await api.exportStructure(current.structure);
      downloadText(file.filename, file.content, "chemical/x-cif");
    } catch (error) {
      reportError(error);
    } finally {
      setExporting(false);
    }
  };

  const owner = projects?.find((project) => project.id === projectId) ?? null;
  const saveHint =
    projectId === null
      ? "Select a project in the header to save this structure"
      : dirty
        ? `Save to “${owner?.name ?? projectId}” (Ctrl+S)`
        : "No unsaved changes";

  return (
    <div className="studio">
      <div className="studio__toolbar" role="toolbar" aria-label="Structure">
        <h1 className="studio__title">
          Structure Studio
          <span className="muted">{owner === null ? "no project" : owner.name}</span>
        </h1>
        <span className="studio__unsaved" role="status">
          {current !== null && dirty ? "● Unsaved changes" : ""}
        </span>
        <span className="toolbar__spacer" />
        <Button icon={<Undo2 size={15} aria-hidden />} disabled={!canUndo(session.history)} onClick={undo} title="Undo (Ctrl+Z)">
          Undo
        </Button>
        <Button icon={<Redo2 size={15} aria-hidden />} disabled={!canRedo(session.history)} onClick={redo} title="Redo (Ctrl+Shift+Z)">
          Redo
        </Button>
        <Button icon={<FilePlus2 size={15} aria-hidden />} onClick={() => setDialog("new")}>
          New
        </Button>
        <Button icon={<Upload size={15} aria-hidden />} onClick={() => setDialog("import")}>
          Import
        </Button>
        <Button icon={<Download size={15} aria-hidden />} disabled={current === null} busy={exporting} onClick={() => void exportCif()}>
          Export CIF
        </Button>
        <Button
          variant="primary"
          icon={<Save size={15} aria-hidden />}
          disabled={current === null || projectId === null || !dirty || session.busy}
          title={saveHint}
          onClick={() => void save()}
        >
          Save
        </Button>
      </div>

      {mismatch && dirty && <ProjectMismatch />}

      {phase === "loading" && <LoadingState label="Loading the structure…" />}
      {phase === "error" && (
        <ErrorState title="The structure could not be loaded" error={session.loadError} onRetry={() => void loadProject(projectId)} />
      )}

      {phase !== "loading" && phase !== "error" && current === null && (
        <EmptyState
          icon={<Atom size={30} aria-hidden />}
          title={currentProject === null ? "No structure open" : `“${currentProject.name}” has no structure yet`}
          actions={
            <>
              <Button variant="primary" icon={<Upload size={15} aria-hidden />} onClick={() => setDialog("import")}>
                Import CIF or struct file
              </Button>
              <Button icon={<FilePlus2 size={15} aria-hidden />} onClick={() => setDialog("new")}>
                New empty structure
              </Button>
              {currentProject === null && <Button onClick={openCreateProject}>Create a project</Button>}
            </>
          }
        >
          <p>
            {currentProject === null
              ? "Without a project selected you can still build or import a structure and export it, but it can only be saved once a project is selected in the header."
              : "Import a structure file or create an empty cell and add atoms to it."}
          </p>
        </EmptyState>
      )}

      {phase !== "loading" && phase !== "error" && current !== null && (
        <>
          <div className="studio__panels">
            <aside className="studio__side" aria-label="Structure tree">
              <StructureTree structure={current.structure} elements={elements} selection={session.selection} onSelect={session.select} />
              <SymmetryPanel />
            </aside>
            <section className="studio__view" aria-label="3D view">
              <Viewport
                structure={current.structure}
                latticeValid={current.report.summary !== null}
                elements={elements}
                selection={session.selection}
                onSelect={session.select}
              />
            </section>
            <aside className="studio__side" aria-label="Properties">
              <PropertiesPanel checked={current} />
            </aside>
          </div>
          <StatusStrip report={current.report} busy={session.busy} onSelectSites={session.select} />
        </>
      )}

      {importOpen && <ImportDialog onClose={closeDialog} onAccept={session.adopt} />}
      {dialog === "new" && <NewStructureDialog onClose={closeDialog} onCreated={session.adopt} />}
    </div>
  );
}
