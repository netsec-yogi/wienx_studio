import { describe, expect, it } from "vitest";
import { allSites, clickMode, invertedSelection, layerSites, layersOfSelection, pointsInBox, selectionAfterClick } from "./selection";

const key = (ctrlKey: boolean, shiftKey: boolean, metaKey = false) => ({ ctrlKey, shiftKey, metaKey });

describe("selection", () => {
  it("reads the kind of click from the modifier keys", () => {
    expect(clickMode(key(false, false))).toBe("replace");
    expect(clickMode(key(true, false))).toBe("toggle");
    expect(clickMode(key(false, false, true))).toBe("toggle");
    expect(clickMode(key(false, true))).toBe("range");
    expect(clickMode(key(true, true))).toBe("range");
  });

  it("replaces, toggles and extends", () => {
    expect(selectionAfterClick([1, 2], [5], "replace")).toEqual([5]);
    expect(selectionAfterClick([1, 2], [], "replace")).toEqual([]);
    expect(selectionAfterClick([1, 2], [], "toggle")).toEqual([1, 2]);
    expect(selectionAfterClick([1, 2], [5], "toggle")).toEqual([1, 2, 5]);
    expect(selectionAfterClick([1, 2, 5], [2], "toggle")).toEqual([1, 5]);
    // a group (a layer) is added unless all of it is selected already
    expect(selectionAfterClick([1], [1, 3], "toggle")).toEqual([1, 3]);
    expect(selectionAfterClick([1, 3, 4], [1, 3], "toggle")).toEqual([4]);
  });

  it("selects a range in the order of the list", () => {
    const order = [4, 0, 2, 1, 3];
    expect(selectionAfterClick([4], [1], "range", order, 4)).toEqual([0, 1, 2, 4]);
    expect(selectionAfterClick([3], [0], "range", order, 3)).toEqual([0, 1, 2, 3]);
    // other selected atoms stay
    expect(selectionAfterClick([3, 4], [2], "range", order, 0)).toEqual([0, 2, 3, 4]);
    // no anchor: like a plain click
    expect(selectionAfterClick([3], [2], "range", order, null)).toEqual([2]);
  });

  it("selects all and inverts", () => {
    expect(allSites(3)).toEqual([0, 1, 2]);
    expect(invertedSelection([0, 2], 4)).toEqual([1, 3]);
    expect(invertedSelection([], 2)).toEqual([0, 1]);
  });

  it("counts the layers of a selection", () => {
    const layers = [
      { height: 0, sites: [0, 4] },
      { height: 2, sites: [1, 5] },
      { height: 4, sites: [2] },
    ];
    expect(layersOfSelection(layers, [0, 4, 1])).toEqual({ touched: [0, 1], whole: [0] });
    expect(layersOfSelection(layers, [])).toEqual({ touched: [], whole: [] });
    expect(layerSites(layers, 5)).toEqual([1, 5]);
    expect(layerSites(layers, 9)).toEqual([9]);
  });

  it("finds the points inside a box drawn in any direction", () => {
    const points = [{ x: 10, y: 10 }, { x: 50, y: 40 }, null, { x: 90, y: 90 }];
    expect(pointsInBox(points, { x: 0, y: 0 }, { x: 60, y: 60 })).toEqual([0, 1]);
    expect(pointsInBox(points, { x: 60, y: 60 }, { x: 0, y: 0 })).toEqual([0, 1]);
    expect(pointsInBox(points, { x: 95, y: 5 }, { x: 45, y: 95 })).toEqual([1, 3]);
  });
});
