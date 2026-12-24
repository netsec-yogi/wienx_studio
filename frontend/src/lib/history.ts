/** Linear undo/redo history. Entries are immutable snapshots. */
export interface History<T> {
  past: T[];
  present: T | null;
  future: T[];
}

export type HistoryAction<T> =
  | { type: "reset"; present: T | null }
  | { type: "push"; entry: T }
  | { type: "undo" }
  | { type: "redo" };

export const HISTORY_LIMIT = 100;

export function emptyHistory<T>(): History<T> {
  return { past: [], present: null, future: [] };
}

export function canUndo<T>(history: History<T>): boolean {
  return history.past.length > 0;
}

export function canRedo<T>(history: History<T>): boolean {
  return history.future.length > 0;
}

export function historyReducer<T>(history: History<T>, action: HistoryAction<T>): History<T> {
  switch (action.type) {
    case "reset":
      return { past: [], present: action.present, future: [] };
    case "push": {
      const past = history.present === null ? history.past : [...history.past, history.present];
      return { past: past.slice(-HISTORY_LIMIT), present: action.entry, future: [] };
    }
    case "undo": {
      const previous = history.past.at(-1);
      if (previous === undefined || history.present === null) return history;
      return { past: history.past.slice(0, -1), present: previous, future: [history.present, ...history.future] };
    }
    case "redo": {
      const next = history.future[0];
      if (next === undefined || history.present === null) return history;
      return { past: [...history.past, history.present], present: next, future: history.future.slice(1) };
    }
  }
}
