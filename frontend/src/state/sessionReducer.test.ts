import { describe, expect, it } from "vitest";
import type { Checked } from "../types/api";
import { initialSession, sessionReducer, type SessionState } from "./sessionReducer";

function checked(name: string, siteCount: number): Checked {
  return {
    structure: {
      name,
      lattice: { vectors: [[1, 0, 0], [0, 1, 0], [0, 0, 1]] },
      sites: Array.from({ length: siteCount }, (_, index) => ({ label: `X${index + 1}`, element: "X", fractional: [0, 0, 0] })),
    },
    report: { valid: true, issues: [], summary: null, sites: [] },
  };
}

function loaded(entry: Checked | null): SessionState {
  const started = sessionReducer(initialSession, { type: "load_started", projectId: "p" });
  return sessionReducer(started, { type: "load_finished", projectId: "p", checked: entry });
}

const dirty = (state: SessionState) => state.history.present !== state.saved;

describe("sessionReducer", () => {
  it("is clean after loading and dirty after an edit", () => {
    const first = checked("a", 2);
    let state = loaded(first);
    expect(state.phase).toBe("ready");
    expect(dirty(state)).toBe(false);
    state = sessionReducer(state, { type: "edited", checked: checked("b", 2), selection: null });
    expect(dirty(state)).toBe(true);
  });

  it("is clean again when the edit is undone, and after saving", () => {
    let state = loaded(checked("a", 2));
    const edit = checked("b", 2);
    state = sessionReducer(state, { type: "edited", checked: edit, selection: null });
    expect(dirty(sessionReducer(state, { type: "undo" }))).toBe(false);
    state = sessionReducer(state, { type: "saved", entry: edit });
    expect(dirty(state)).toBe(false);
    expect(dirty(sessionReducer(state, { type: "undo" }))).toBe(true);
  });

  it("ignores a load result that arrives for another project", () => {
    const state = sessionReducer(initialSession, { type: "load_started", projectId: "new" });
    const late = sessionReducer(state, { type: "load_finished", projectId: "old", checked: checked("old", 1) });
    expect(late).toBe(state);
  });

  it("drops selected sites that no longer exist", () => {
    let state = loaded(checked("a", 3));
    state = sessionReducer(state, { type: "select", sites: [0, 2, 7] });
    expect(state.selection).toEqual([0, 2]);
    state = sessionReducer(state, { type: "edited", checked: checked("b", 2), selection: null });
    expect(state.selection).toEqual([0]);
    state = sessionReducer(state, { type: "undo" });
    expect(state.selection).toEqual([0]);
  });

  it("treats a structure attached to a project as unsaved", () => {
    let state = sessionReducer(initialSession, { type: "edited", checked: checked("scratch", 1), selection: [] });
    expect(state.projectId).toBeNull();
    state = sessionReducer(state, { type: "attached", projectId: "p" });
    expect(state.projectId).toBe("p");
    expect(dirty(state)).toBe(true);
  });

  it("keeps the previous symmetry result when a new analysis fails", () => {
    const entry = checked("a", 1);
    const result = {
      structure: entry.structure,
      report: { tolerance: 1e-4, operation_count: 1, point_group_order: 1, translation_count: 1, centrosymmetric: false, operations: [], orbits: [[0]], notes: [] },
    };
    let state = sessionReducer(loaded(entry), { type: "symmetry_finished", result });
    state = sessionReducer(sessionReducer(state, { type: "symmetry_started" }), { type: "symmetry_finished", result: null });
    expect(state.symmetry).toBe(result);
    expect(state.symmetryBusy).toBe(false);
  });
});
