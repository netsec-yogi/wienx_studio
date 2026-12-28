import type { Layer } from "../types/api";

/** How a click changes the selection: alone, with Ctrl (or ⌘), with Shift. */
export type ClickMode = "replace" | "toggle" | "range";

export function clickMode(event: { ctrlKey: boolean; metaKey: boolean; shiftKey: boolean }): ClickMode {
  if (event.shiftKey) return "range";
  return event.ctrlKey || event.metaKey ? "toggle" : "replace";
}

function sorted(sites: Iterable<number>): number[] {
  return [...new Set(sites)].sort((a, b) => a - b);
}

/**
 * The selection after a click on `sites` (one atom, or all atoms of a layer).
 * `order` is the sequence in which the atoms are listed; a range runs in it from `anchor` to the first
 * clicked atom and is added to the selection. Without an anchor a range click selects like a plain click.
 */
export function selectionAfterClick(
  current: readonly number[],
  sites: readonly number[],
  mode: ClickMode,
  order: readonly number[] = [],
  anchor: number | null = null,
): number[] {
  if (sites.length === 0) return mode === "replace" ? [] : [...current];
  if (mode === "replace") return sorted(sites);
  if (mode === "toggle") {
    const chosen = new Set(current);
    const allIn = sites.every((site) => chosen.has(site));
    for (const site of sites) {
      if (allIn) chosen.delete(site);
      else chosen.add(site);
    }
    return sorted(chosen);
  }
  const from = anchor === null ? -1 : order.indexOf(anchor);
  const to = order.indexOf(sites[0] ?? -1);
  if (from === -1 || to === -1) return sorted(sites);
  const between = order.slice(Math.min(from, to), Math.max(from, to) + 1);
  return sorted([...current, ...between, ...sites]);
}

export function allSites(count: number): number[] {
  return Array.from({ length: count }, (_, index) => index);
}

export function invertedSelection(current: readonly number[], count: number): number[] {
  const chosen = new Set(current);
  return allSites(count).filter((site) => !chosen.has(site));
}

/** The layers that hold at least one of the selected atoms, and those that are selected whole. */
export function layersOfSelection(layers: readonly Layer[], selection: readonly number[]): { touched: number[]; whole: number[] } {
  const chosen = new Set(selection);
  const touched: number[] = [];
  const whole: number[] = [];
  layers.forEach((layer, index) => {
    const inside = layer.sites.filter((site) => chosen.has(site)).length;
    if (inside > 0) touched.push(index);
    if (inside > 0 && inside === layer.sites.length) whole.push(index);
  });
  return { touched, whole };
}

/** The atoms of the layer that holds `site`; the atom alone when no layer does. */
export function layerSites(layers: readonly Layer[], site: number): number[] {
  return layers.find((layer) => layer.sites.includes(site))?.sites ?? [site];
}

/** Indices of the points inside the rectangle spanned by two corners (pixels). */
export function pointsInBox(points: readonly ({ x: number; y: number } | null)[], a: { x: number; y: number }, b: { x: number; y: number }): number[] {
  const [left, right] = a.x <= b.x ? [a.x, b.x] : [b.x, a.x];
  const [top, bottom] = a.y <= b.y ? [a.y, b.y] : [b.y, a.y];
  const inside: number[] = [];
  points.forEach((point, index) => {
    if (point !== null && point.x >= left && point.x <= right && point.y >= top && point.y <= bottom) inside.push(index);
  });
  return inside;
}
