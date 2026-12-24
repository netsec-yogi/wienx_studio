import { describe, expect, it } from "vitest";
import { HISTORY_LIMIT, canRedo, canUndo, emptyHistory, historyReducer, type History } from "./history";

function push(history: History<string>, ...entries: string[]): History<string> {
  return entries.reduce((state, entry) => historyReducer(state, { type: "push", entry }), history);
}

describe("historyReducer", () => {
  it("starts empty with nothing to undo or redo", () => {
    const history = emptyHistory<string>();
    expect(history.present).toBeNull();
    expect(canUndo(history)).toBe(false);
    expect(canRedo(history)).toBe(false);
    expect(historyReducer(history, { type: "undo" })).toBe(history);
    expect(historyReducer(history, { type: "redo" })).toBe(history);
  });

  it("does not record the empty state as an undo step", () => {
    const history = push(emptyHistory<string>(), "a");
    expect(history).toEqual({ past: [], present: "a", future: [] });
  });

  it("undoes and redoes in order", () => {
    let history = push(emptyHistory<string>(), "a", "b", "c");
    history = historyReducer(history, { type: "undo" });
    expect(history).toEqual({ past: ["a"], present: "b", future: ["c"] });
    history = historyReducer(history, { type: "undo" });
    expect(history).toEqual({ past: [], present: "a", future: ["b", "c"] });
    history = historyReducer(history, { type: "redo" });
    expect(history).toEqual({ past: ["a"], present: "b", future: ["c"] });
  });

  it("drops the redo branch when a new entry is pushed", () => {
    let history = push(emptyHistory<string>(), "a", "b");
    history = historyReducer(history, { type: "undo" });
    history = push(history, "x");
    expect(history).toEqual({ past: ["a"], present: "x", future: [] });
  });

  it("keeps entries by identity so an undo returns the very same snapshot", () => {
    const first = { n: 1 };
    let history = historyReducer(emptyHistory<{ n: number }>(), { type: "push", entry: first });
    history = historyReducer(history, { type: "push", entry: { n: 2 } });
    expect(historyReducer(history, { type: "undo" }).present).toBe(first);
  });

  it("resets to a single state", () => {
    const history = historyReducer(push(emptyHistory<string>(), "a", "b"), { type: "reset", present: "z" });
    expect(history).toEqual({ past: [], present: "z", future: [] });
  });

  it("limits the number of undo steps", () => {
    const entries = Array.from({ length: HISTORY_LIMIT + 20 }, (_, index) => `s${index}`);
    const history = push(emptyHistory<string>(), ...entries);
    expect(history.past).toHaveLength(HISTORY_LIMIT);
    expect(history.past[0]).toBe("s19");
    expect(history.present).toBe(`s${HISTORY_LIMIT + 19}`);
  });
});
