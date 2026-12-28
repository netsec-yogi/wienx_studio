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
  /** Atoms not drawn in the view. Display only; emptied when the number of atoms changes. */
  hidden: number[];
  /** Named selections of this editing session; emptied when the number of atoms changes. */
  groups: SiteGroup[];
  pending: number;
  symmetry: SymmetryResult | null;
  symmetryBusy: boolean;
  importRequested: boolean;
}

export interface SiteGroup {
  name: string;
  sites: number[];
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
  | { type: "hide"; sites: number[] }
  | { type: "show_all" }
  | { type: "group_saved"; group: SiteGroup }
  | { type: "group_removed"; name: string }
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
  hidden: [],
  groups: [],
  pending: 0,
  symmetry: null,
  symmetryBusy: false,
  importRequested: false,
};

function validSelection(selection: number[], checked: Checked | null): number[] {
  const count = checked?.structure.sites.length ?? 0;
  return selection.filter((index) => index >= 0 && index < count);
}

/** Hidden atoms and groups name atoms by their index, which only means the same atom while the list keeps its length. */
function marks(state: SessionState, next: Checked | null): Pick<SessionState, "hidden" | "groups"> {
  const before = state.history.present?.structure.sites.length ?? 0;
  const after = next?.structure.sites.length ?? 0;
  return before === after ? { hidden: state.hidden, groups: state.groups } : { hidden: [], groups: [] };
}

export function sessionReducer(state: SessionState, action: SessionAction): SessionState {
  switch (action.type) {
    case "hide": {
      const hidden = [...new Set([...state.hidden, ...validSelection(action.sites, state.history.present)])].sort((a, b) => a - b);
      // what is not drawn cannot stay selected unseen
      return { ...state, hidden, selection: state.selection.filter((site) => !hidden.includes(site)) };
    }
    case "show_all":
      return { ...state, hidden: [] };
    case "group_saved": {
      const name = action.group.name.trim();
      const sites = validSelection(action.group.sites, state.history.present);
      if (name === "" || sites.length === 0) return state;
      return { ...state, groups: [...state.groups.filter((group) => group.name !== name), { name, sites }] };
    }
    case "group_removed":
      return { ...state, groups: state.groups.filter((group) => group.name !== action.name) };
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
        ...marks(state, action.checked),
        phase: "ready",
        history: historyReducer(state.history, { type: "push", entry: action.checked }),
        selection: validSelection(action.selection ?? state.selection, action.checked),
      };
    case "saved":
      return { ...state, saved: action.entry };
    case "undo": {
      const history = historyReducer(state.history, { type: "undo" });
      return { ...state, ...marks(state, history.present), history, selection: validSelection(state.selection, history.present) };
    }
    case "redo": {
      const history = historyReducer(state.history, { type: "redo" });
      return { ...state, ...marks(state, history.present), history, selection: validSelection(state.selection, history.present) };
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
