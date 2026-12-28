import { Atom, Download, FilePlus2, Redo2, Save, Undo2, Upload } from "lucide-react";
import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { Button } from "../components/ui/Button";
import { ConfirmDialog } from "../components/ui/Dialog";
import { Fold } from "../components/ui/Panel";
import { EmptyState, ErrorState, LoadingState } from "../components/ui/States";
import { downloadText } from "../lib/download";
import { parseNumber } from "../lib/format";
import { canRedo, canUndo } from "../lib/history";
import { allSites, clickMode, invertedSelection, layerSites, layersOfSelection, selectionAfterClick } from "../lib/selection";
import { ApiError, api } from "../services/api";
import type { Layers, Structure } from "../types/api";
import { useApp, useStructureSession } from "../state/contexts";
import { LAYER_AXES, LayersPanel, type LayerAxis } from "./structure/LayersPanel";
import { PropertiesPanel } from "./structure/PropertiesPanel";
import type { PointerKeys } from "./structure/scene";
import { SelectionBar, type SelectMode } from "./structure/SelectionBar";
import { StatusStrip } from "./structure/StatusStrip";
import { ImportDialog, NewStructureDialog } from "./structure/StructureDialogs";
import { StructureTree, treeOrder } from "./structure/StructureTree";
import { SymmetryPanel } from "./structure/SymmetryPanel";
import { Viewport } from "./structure/Viewport";

function isTextEntry(target: EventTarget | null): boolean {
  return target instanceof HTMLElement && (target.isContentEditable || ["INPUT", "TEXTAREA", "SELECT"].includes(target.tagName));
}

interface LayerState {
  /** The structure the layers belong to. */
  structure: Structure;
  request: string;
  layers: Layers | null;
  error: string | null;
}

/** The layers of the structure along one lattice vector, found by the backend whenever the structure changes. */
function useLayers(structure: Structure | null, axis: LayerAxis, tolerance: string): { layers: Layers | null; error: string | null } {
  const [state, setState] = useState<LayerState | null>(null);
  const width = parseNumber(tolerance);
  const request = `${axis}|${width === null ? "" : String(width)}`;
  useEffect(() => {
    if (structure === null) return;
    if (width === null || width < 0) return;
    let current = true;
    api
      .layers(structure, Number(axis), width)
      .then((layers) => {
        if (current) setState({ structure, request, layers, error: null });
      })
      .catch((error: unknown) => {
        if (current) setState({ structure, request, layers: null, error: error instanceof ApiError ? error.message : "The layers could not be found." });
      });
    return () => {
      current = false;
    };
  }, [structure, axis, width, request]);
  if (width === null || width < 0) return { layers: null, error: "Enter a distance of 0 Å or more." };
  // an answer for an earlier structure names atoms that may no longer be there
  if (state === null || state.structure !== structure || state.request !== request) return { layers: null, error: null };
  return { layers: state.layers, error: state.error };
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
  const [selectMode, setSelectMode] = useState<SelectMode>("atom");
  const [layerAxis, setLayerAxis] = useState<LayerAxis>("2");
  const [layerTolerance, setLayerTolerance] = useState("0.3");
  const [deleting, setDeleting] = useState<number[] | null>(null);
  const anchor = useRef<number | null>(null);
  const { current, dirty, projectId, phase, loadProject, importRequested, requestImport, undo, redo, save, selection, select } = session;
  const structure = current?.structure ?? null;
  const { layers, error: layerError } = useLayers(structure, layerAxis, layerTolerance);
  const siteCount = structure?.sites.length ?? 0;
  const order = useMemo(() => (structure === null ? [] : treeOrder(structure)), [structure]);
  const inLayers = useMemo(() => (layers === null ? null : layersOfSelection(layers.layers, selection)), [layers, selection]);

  const pick = useCallback(
    (site: number | null, keys: PointerKeys) => {
      const mode = clickMode(keys);
      if (site === null) {
        if (mode === "replace") select([]);
        return;
      }
      const sites = selectMode === "layer" && layers !== null ? layerSites(layers.layers, site) : [site];
      select(selectionAfterClick(selection, sites, mode, order, anchor.current));
      anchor.current = site;
    },
    [selectMode, layers, selection, order, select],
  );
  const boxed = useCallback(
    (sites: number[], keys: PointerKeys) => {
      const inside = selectMode === "layer" && layers !== null ? [...new Set(sites.flatMap((site) => layerSites(layers.layers, site)))] : sites;
      select(clickMode(keys) === "replace" ? inside : [...new Set([...selection, ...inside])].sort((a, b) => a - b));
    },
    [selectMode, layers, selection, select],
  );
  const requestDelete = useCallback((sites: number[]) => {
    if (sites.length > 0) setDeleting(sites);
  }, []);
  const confirmDelete = async () => {
    if (deleting === null) return;
    const done = await session.apply({ type: "remove_sites", indices: deleting });
    if (done) setDeleting(null);
  };
  const deletingLayers = deleting === null || layers === null ? null : layersOfSelection(layers.layers, deleting);
  const mismatch = projects !== null && currentProjectId !== projectId;

  // Follow the project selected in the header, unless that would throw away unsaved work.
  useEffect(() => {
    if (projects === null) return;
    if (phase === "idle" || (currentProjectId !== projectId && !dirty)) void loadProject(currentProjectId);
  }, [projects, currentProjectId, projectId, dirty, phase, loadProject]);

  const importOpen = dialog === "import" || importRequested;
  const dialogOpen = importOpen || dialog !== null || deleting !== null;
  const closeDialog = () => {
    setDialog(null);
    if (importRequested) requestImport(false);
  };

  useEffect(() => {
    const onKey = (event: KeyboardEvent) => {
      if (isTextEntry(event.target) || dialogOpen) return;
      if (!(event.ctrlKey || event.metaKey)) {
        if (event.key === "Delete" && selection.length > 0) {
          event.preventDefault();
          setDeleting(selection);
        } else if (event.key === "Escape" && selection.length > 0) {
          select([]);
        }
        return;
      }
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
      } else if (key === "a" && siteCount > 0) {
        event.preventDefault();
        select(allSites(siteCount));
      }
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [undo, redo, save, select, selection, siteCount, dialogOpen]);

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
              <Fold title="Layers" meta={layers === null ? "" : String(layers.layers.length)} defaultOpen={false}>
                <LayersPanel
                  structure={current.structure}
                  layers={layers}
                  error={layerError}
                  axis={layerAxis}
                  onAxis={setLayerAxis}
                  tolerance={layerTolerance}
                  onTolerance={setLayerTolerance}
                  selection={session.selection}
                  onSelect={session.select}
                />
              </Fold>
              <SymmetryPanel />
            </aside>
            <section className="studio__view" aria-label="3D view">
              <SelectionBar
                mode={selectMode}
                onMode={setSelectMode}
                total={siteCount}
                selected={selection.length}
                layers={inLayers === null || layers === null ? null : { touched: inLayers.touched.length, total: layers.layers.length, axis: LAYER_AXES[layers.axis] ?? "" }}
                hidden={session.hidden.length}
                busy={session.busy}
                onSelectAll={() => select(allSites(siteCount))}
                onInvert={() => select(invertedSelection(selection, siteCount))}
                onClear={() => select([])}
                onHide={() => session.hide(selection)}
                onShowAll={session.showAll}
                onDelete={() => requestDelete(selection)}
              />
              <Viewport
                structure={current.structure}
                latticeValid={current.report.summary !== null}
                elements={elements}
                selection={session.selection}
                hidden={session.hidden}
                boxMode={selectMode === "box"}
                onPick={pick}
                onBox={boxed}
              />
            </section>
            <aside className="studio__side" aria-label="Properties">
              <PropertiesPanel checked={current} onDelete={requestDelete} />
            </aside>
          </div>
          <StatusStrip report={current.report} busy={session.busy} onSelectSites={session.select} />
        </>
      )}

      {deleting !== null && (
        <ConfirmDialog
          title={deleting.length === 1 ? "Delete the atom?" : `Delete ${deleting.length} atoms?`}
          confirmLabel={deleting.length === 1 ? "Delete atom" : `Delete ${deleting.length} atoms`}
          danger
          busy={session.busy}
          onConfirm={() => void confirmDelete()}
          onCancel={() => setDeleting(null)}
        >
          <p>
            {deleting.length} of {siteCount} atoms will be removed from the structure
            {deletingLayers === null || layers === null
              ? "."
              : `: they lie in ${deletingLayers.touched.length} of the ${layers.layers.length} layers along ${LAYER_AXES[layers.axis] ?? ""}, ${deletingLayers.whole.length} of which ${deletingLayers.whole.length === 1 ? "is" : "are"} removed whole.`}
          </p>
          <p className="muted">The remaining atoms are renumbered. The deletion is one step and can be undone with Undo (Ctrl+Z).</p>
        </ConfirmDialog>
      )}
      {importOpen && <ImportDialog onClose={closeDialog} onAccept={session.adopt} />}
      {dialog === "new" && <NewStructureDialog onClose={closeDialog} onCreated={session.adopt} />}
    </div>
  );
}
