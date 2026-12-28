import { useCallback, useEffect, useMemo, useReducer, useRef, type ReactNode } from "react";
import { ApiError, api } from "../services/api";
import type { Checked, Operation } from "../types/api";
import { StructureSessionContext, useApp, type StructureSessionValue } from "./contexts";
import { initialSession, sessionReducer } from "./sessionReducer";

function selectionAfter(operation: Operation, result: Checked): number[] | null {
  switch (operation.type) {
    case "add_site":
      return [result.structure.sites.length - 1];
    case "remove_site":
    case "remove_sites":
    case "supercell":
      return [];
    case "duplicate_sites": {
      // the copies are appended in the order of the indices
      const count = result.structure.sites.length;
      return operation.indices.map((_, position) => count - operation.indices.length + position);
    }
    default:
      return null;
  }
}

/**
 * The structure being edited. It lives above the pages so unsaved work and the
 * undo history survive navigation. Every change of the structure itself is
 * computed by the backend; this only keeps the returned snapshots.
 */
export function StructureSessionProvider({ children }: { children: ReactNode }) {
  const { reportError, notify, reloadProjects } = useApp();
  const [state, dispatch] = useReducer(sessionReducer, initialSession);
  const stateRef = useRef(state);
  useEffect(() => {
    stateRef.current = state;
  }, [state]);

  const loadProject = useCallback(
    async (projectId: string | null) => {
      dispatch({ type: "load_started", projectId });
      if (projectId === null) {
        dispatch({ type: "load_finished", projectId, checked: null });
        return;
      }
      try {
        dispatch({ type: "load_finished", projectId, checked: await api.projectStructure(projectId) });
      } catch (error) {
        // 404 not_found is the contract's way of saying the project has no structure yet.
        if (error instanceof ApiError && error.code === "not_found") dispatch({ type: "load_finished", projectId, checked: null });
        else dispatch({ type: "load_failed", projectId, error });
      }
    },
    [],
  );

  const attachToProject = useCallback((projectId: string) => dispatch({ type: "attached", projectId }), []);

  const apply = useCallback(
    async (operation: Operation) => {
      const current = stateRef.current.history.present;
      if (current === null || stateRef.current.pending > 0) return false;
      dispatch({ type: "pending", delta: 1 });
      try {
        const checked = await api.editStructure(current.structure, operation);
        dispatch({ type: "edited", checked, selection: selectionAfter(operation, checked) });
        return true;
      } catch (error) {
        reportError(error);
        return false;
      } finally {
        dispatch({ type: "pending", delta: -1 });
      }
    },
    [reportError],
  );

  const adopt = useCallback((checked: Checked) => dispatch({ type: "edited", checked, selection: [] }), []);

  const save = useCallback(async () => {
    const { projectId, history } = stateRef.current;
    const entry = history.present;
    if (projectId === null || entry === null) return false;
    dispatch({ type: "pending", delta: 1 });
    try {
      await api.saveProjectStructure(projectId, entry.structure);
      dispatch({ type: "saved", entry });
      notify("success", "Structure saved to the project");
      await reloadProjects();
      return true;
    } catch (error) {
      reportError(error);
      return false;
    } finally {
      dispatch({ type: "pending", delta: -1 });
    }
  }, [notify, reloadProjects, reportError]);

  const analyseSymmetry = useCallback(
    async (tolerance: number | undefined) => {
      const current = stateRef.current.history.present;
      if (current === null) return;
      dispatch({ type: "symmetry_started" });
      try {
        const report = await api.symmetry(current.structure, tolerance);
        dispatch({ type: "symmetry_finished", result: { report, structure: current.structure } });
      } catch (error) {
        dispatch({ type: "symmetry_finished", result: null });
        reportError(error);
      }
    },
    [reportError],
  );

  const undo = useCallback(() => dispatch({ type: "undo" }), []);
  const redo = useCallback(() => dispatch({ type: "redo" }), []);
  const select = useCallback((sites: number[]) => dispatch({ type: "select", sites }), []);
  const hide = useCallback((sites: number[]) => dispatch({ type: "hide", sites }), []);
  const showAll = useCallback(() => dispatch({ type: "show_all" }), []);
  const saveGroup = useCallback((name: string, sites: number[]) => dispatch({ type: "group_saved", group: { name, sites } }), []);
  const removeGroup = useCallback((name: string) => dispatch({ type: "group_removed", name }), []);
  const requestImport = useCallback((requested: boolean) => dispatch({ type: "import_requested", requested }), []);

  const value = useMemo<StructureSessionValue>(
    () => ({
      projectId: state.projectId,
      phase: state.phase,
      loadError: state.loadError,
      history: state.history,
      current: state.history.present,
      dirty: state.history.present !== state.saved,
      busy: state.pending > 0,
      selection: state.selection,
      hidden: state.hidden,
      groups: state.groups,
      symmetry: state.symmetry,
      symmetryBusy: state.symmetryBusy,
      importRequested: state.importRequested,
      loadProject,
      attachToProject,
      apply,
      adopt,
      save,
      undo,
      redo,
      select,
      hide,
      showAll,
      saveGroup,
      removeGroup,
      analyseSymmetry,
      requestImport,
    }),
    [state, loadProject, attachToProject, apply, adopt, save, undo, redo, select, hide, showAll, saveGroup, removeGroup, analyseSymmetry, requestImport],
  );

  return <StructureSessionContext.Provider value={value}>{children}</StructureSessionContext.Provider>;
}
