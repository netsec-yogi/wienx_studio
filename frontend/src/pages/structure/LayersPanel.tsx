import { useMemo, useRef } from "react";
import { SelectField, TextField } from "../../components/ui/Field";
import { formatFixed } from "../../lib/format";
import { clickMode, layersOfSelection, selectionAfterClick } from "../../lib/selection";
import type { Layers, Structure } from "../../types/api";

export const LAYER_AXES = ["a", "b", "c"] as const;
export type LayerAxis = "0" | "1" | "2";

const AXIS_OPTIONS: readonly { value: LayerAxis; label: string }[] = [
  { value: "0", label: "stacked along a" },
  { value: "1", label: "stacked along b" },
  { value: "2", label: "stacked along c" },
];

interface LayersPanelProps {
  structure: Structure;
  /** Layers as the backend found them for this structure, or null while they are not known. */
  layers: Layers | null;
  error: string | null;
  axis: LayerAxis;
  onAxis: (axis: LayerAxis) => void;
  tolerance: string;
  onTolerance: (tolerance: string) => void;
  selection: readonly number[];
  onSelect: (sites: number[]) => void;
}

function composition(structure: Structure, sites: readonly number[]): string {
  const counts = new Map<string, number>();
  for (const site of sites) {
    const element = structure.sites[site]?.element ?? "?";
    counts.set(element, (counts.get(element) ?? 0) + 1);
  }
  return [...counts.entries()].map(([element, count]) => (count === 1 ? element : `${element}${count}`)).join(" ");
}

/** The atomic layers along one lattice vector; several can be selected with Ctrl and Shift. */
export function LayersPanel({ structure, layers, error, axis, onAxis, tolerance, onTolerance, selection, onSelect }: LayersPanelProps) {
  const anchor = useRef<number | null>(null);
  const whole = useMemo(() => new Set(layers === null ? [] : layersOfSelection(layers.layers, selection).whole), [layers, selection]);
  const partly = useMemo(() => new Set(layers === null ? [] : layersOfSelection(layers.layers, selection).touched), [layers, selection]);

  return (
    <div className="stack side-pad">
      <SelectField label="Layers" value={axis} options={AXIS_OPTIONS} onChange={onAxis} />
      <TextField
        label="Same layer within"
        unit="Å"
        numeric
        value={tolerance}
        onChange={onTolerance}
        hint="Atoms whose heights differ by no more than this from a neighbour in height form one layer."
      />
      {error !== null && (
        <p className="field__error" role="alert">
          {error}
        </p>
      )}
      {layers !== null && (
        <>
          <p className="muted">
            {layers.layers.length} layer{layers.layers.length === 1 ? "" : "s"}; the faces of the cell are {formatFixed(layers.spacing, 3)} Å apart. Ctrl+click
            selects several, Shift+click a range.
          </p>
          <ul className="tree" aria-label={`Layers along ${LAYER_AXES[layers.axis] ?? ""}`}>
            {layers.layers.map((layer, index) => (
              <li key={layer.sites.join(",")}>
                <button
                  type="button"
                  className="tree__layer"
                  aria-pressed={whole.has(index)}
                  title={partly.has(index) && !whole.has(index) ? "Some atoms of this layer are selected" : undefined}
                  onClick={(event) => {
                    const mode = clickMode(event);
                    if (mode === "range" && anchor.current !== null) {
                      const [from, to] = [Math.min(anchor.current, index), Math.max(anchor.current, index)];
                      const sites = layers.layers.slice(from, to + 1).flatMap((member) => member.sites);
                      onSelect([...new Set([...selection, ...sites])].sort((a, b) => a - b));
                    } else {
                      onSelect(selectionAfterClick(selection, layer.sites, mode === "range" ? "replace" : mode));
                    }
                    anchor.current = index;
                  }}
                >
                  <span className="num muted">{index + 1}</span>
                  <span>
                    {composition(structure, layer.sites)}
                    {partly.has(index) && !whole.has(index) ? " (part selected)" : ""}
                  </span>
                  <span className="num muted layer-list__height">{formatFixed(layer.height, 3)} Å</span>
                </button>
              </li>
            ))}
          </ul>
        </>
      )}
    </div>
  );
}
