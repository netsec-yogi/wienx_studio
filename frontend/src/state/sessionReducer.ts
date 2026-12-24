import { emptyHistory, historyReducer, type History } from "../lib/history";
import type { Checked } from "../types/api";
import type { LoadPhase, SymmetryResult } from "./contexts";

export interface SessionState {
  projectId: string | null;
  phase: LoadPhase;
  loadError: unknown;
  history: History<Checked>;
  /** The history entry that matches what is stored in the project. */
  saved: Checked | null;
  selection: number[];
  pending: number;
  symmetry: SymmetryResult | null;
  symmetryBusy: boolean;
  importRequested: boolean;
}

export type SessionAction =
  | { type: "load_started"; projectId: string | null }
  | { type: "load_finished"; projectId: string | null; checked: Checked | null }
  | { type: "load_failed"; projectId: string | null; error: unknown }
  | { type: "attached"; projectId: string }
  | { type: "pending"; delta: 1 | -1 }
  | { type: "edited"; checked: Checked; selection: number[] | null }
  | { type: "saved"; entry: Checked }
  | { type: "undo" }
  | { type: "redo" }
  | { type: "select"; sites: number[] }
  | { type: "symmetry_started" }
  | { type: "symmetry_finished"; result: SymmetryResult | null }
  | { type: "import_requested"; requested: boolean };

export const initialSession: SessionState = {
  projectId: null,
  phase: "idle",
  loadError: null,
  history: emptyHistory<Checked>(),
  saved: null,
  selection: [],
  pending: 0,
  symmetry: null,
  symmetryBusy: false,
  importRequested: false,
};

function validSelection(selection: number[], checked: Checked | null): number[] {
  const count = checked?.structure.sites.length ?? 0;
  return selection.filter((index) => index >= 0 && index < count);
}

export function sessionReducer(state: SessionState, action: SessionAction): SessionState {
  switch (action.type) {
    case "load_started":
      return { ...initialSession, importRequested: state.importRequested, projectId: action.projectId, phase: "loading" };
    case "load_finished":
      if (action.projectId !== state.projectId) return state;
      return {
        ...state,
        phase: "ready",
        loadError: null,
        history: historyReducer(state.history, { type: "reset", present: action.checked }),
        saved: action.checked,
      };
    case "load_failed":
      if (action.projectId !== state.projectId) return state;
      return { ...state, phase: "error", loadError: action.error };
    case "attached":
      return { ...state, projectId: action.projectId, saved: null, phase: "ready" };
    case "pending":
      return { ...state, pending: Math.max(0, state.pending + action.delta) };
    case "edited":
      return {
        ...state,
        phase: "ready",
        history: historyReducer(state.history, { type: "push", entry: action.checked }),
        selection: validSelection(action.selection ?? state.selection, action.checked),
      };
    case "saved":
      return { ...state, saved: action.entry };
    case "undo": {
      const history = historyReducer(state.history, { type: "undo" });
      return { ...state, history, selection: validSelection(state.selection, history.present) };
    }
    case "redo": {
      const history = historyReducer(state.history, { type: "redo" });
      return { ...state, history, selection: validSelection(state.selection, history.present) };
    }
    case "select":
      return { ...state, selection: validSelection(action.sites, state.history.present) };
    case "symmetry_started":
      return { ...state, symmetryBusy: true };
    case "symmetry_finished":
      return { ...state, symmetryBusy: false, symmetry: action.result ?? state.symmetry };
    case "import_requested":
      return { ...state, importRequested: action.requested };
  }
}
