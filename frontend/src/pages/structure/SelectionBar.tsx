import { BoxSelect, Eye, EyeOff, Layers as LayersIcon, MousePointer2, Trash2 } from "lucide-react";
import { Button, IconButton } from "../../components/ui/Button";

export type SelectMode = "atom" | "layer" | "box";

interface SelectionBarProps {
  mode: SelectMode;
  onMode: (mode: SelectMode) => void;
  /** Number of atoms of the structure. */
  total: number;
  selected: number;
  /** Layers that hold selected atoms and the number of layers, or null while the layers are not known. */
  layers: { touched: number; total: number; axis: string } | null;
  hidden: number;
  busy: boolean;
  onSelectAll: () => void;
  onInvert: () => void;
  onClear: () => void;
  onHide: () => void;
  onShowAll: () => void;
  onDelete: () => void;
}

function plural(count: number, word: string): string {
  return `${count} ${word}${count === 1 ? "" : "s"}`;
}

/** What a click in the view selects, and what is done with the selection. */
export function SelectionBar(props: SelectionBarProps) {
  const { mode, onMode, total, selected, layers, hidden, busy } = props;
  return (
    <div className="selection-bar" role="toolbar" aria-label="Selection">
      <span className="viewport__text">Select</span>
      <IconButton label="Atoms: a click selects one atom (Ctrl+click adds or removes, Shift+click a range)" pressed={mode === "atom"} onClick={() => props.onMode("atom")}>
        <MousePointer2 size={15} aria-hidden />
      </IconButton>
      <IconButton label="Layers: a click selects all atoms of the layer of the atom" pressed={mode === "layer"} onClick={() => onMode("layer")}>
        <LayersIcon size={15} aria-hidden />
      </IconButton>
      <IconButton label="Box: drag a rectangle in the view to select the atoms inside (Ctrl adds)" pressed={mode === "box"} onClick={() => onMode("box")}>
        <BoxSelect size={15} aria-hidden />
      </IconButton>
      <span className="viewport__sep" />
      <Button disabled={total === 0} onClick={props.onSelectAll} title="Select all atoms (Ctrl+A)">
        All
      </Button>
      <Button disabled={total === 0} onClick={props.onInvert} title="Select the atoms that are not selected, and no others">
        Invert
      </Button>
      <Button disabled={selected === 0} onClick={props.onClear} title="Select nothing (Esc)">
        Clear
      </Button>
      <span className="viewport__sep" />
      <Button icon={<EyeOff size={14} aria-hidden />} disabled={selected === 0} onClick={props.onHide} title="Do not draw the selected atoms; the structure is not changed">
        Hide
      </Button>
      <Button icon={<Eye size={14} aria-hidden />} disabled={hidden === 0} onClick={props.onShowAll} title="Draw all atoms again">
        Show all
      </Button>
      <Button variant="danger" icon={<Trash2 size={14} aria-hidden />} disabled={selected === 0 || busy} onClick={props.onDelete} title="Delete the selected atoms (Del)">
        Delete selected
      </Button>
      <span className="selection-bar__count" role="status">
        {selected === 0
          ? `Nothing selected (${plural(total, "atom")})`
          : `${plural(selected, "atom")} selected${layers === null ? "" : ` in ${plural(layers.touched, "layer")} of ${layers.total} along ${layers.axis}`}`}
        {hidden > 0 ? ` · ${hidden} hidden` : ""}
      </span>
    </div>
  );
}
