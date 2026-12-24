import { CircleCheck, CircleX, Plus, Trash2 } from "lucide-react";
import { useState, type SubmitEvent } from "react";
import { Button } from "../../components/ui/Button";
import { SelectField, TextField } from "../../components/ui/Field";
import { Facts, Fold } from "../../components/ui/Panel";
import { StatusBadge } from "../../components/ui/Status";
import { editableNumber, formatFixed, parseNumber } from "../../lib/format";
import { useApp, useStructureSession } from "../../state/contexts";
import type { CellParameters, Checked, Element, Vec3 } from "../../types/api";
import { IssueList } from "./IssueList";
import { parseTriple, withEntry, type Triple } from "./numbers";

type CoordinateSystem = "fractional" | "cartesian";

const SYSTEMS: readonly { value: CoordinateSystem; label: string }[] = [
  { value: "fractional", label: "Fractional (units of a, b, c)" },
  { value: "cartesian", label: "Cartesian (Å)" },
];

function texts(values: Vec3, digits: number): Triple {
  return [editableNumber(values[0], digits), editableNumber(values[1], digits), editableNumber(values[2], digits)];
}

function elementOptions(elements: readonly Element[], current?: string): { value: string; label: string }[] {
  const options = elements.map((element) => ({ value: element.symbol, label: `${element.symbol} — ${element.name} (Z = ${element.atomic_number})` }));
  if (current !== undefined && !elements.some((element) => element.symbol === current)) {
    options.unshift({ value: current, label: `${current} — not in the element table` });
  }
  return options;
}

function TripleFields({ labels, unit, values, onChange }: { labels: readonly [string, string, string]; unit?: string; values: Triple; onChange: (next: Triple) => void }) {
  return (
    <div className="triple">
      {labels.map((label, index) => (
        <TextField key={label} label={label} unit={unit} numeric value={values[index] ?? ""} onChange={(value) => onChange(withEntry(values, index, value))} />
      ))}
    </div>
  );
}

function StructureName({ checked }: { checked: Checked }) {
  const session = useStructureSession();
  const [name, setName] = useState(checked.structure.name);
  const changed = name.trim() !== checked.structure.name && name.trim().length > 0;
  return (
    <form
      className="stack side-pad"
      onSubmit={(event) => {
        event.preventDefault();
        if (changed) void session.apply({ type: "rename", name: name.trim() });
      }}
    >
      <TextField label="Structure name" value={name} onChange={setName} />
      <div className="row row--end">
        <Button type="submit" disabled={!changed || session.busy}>
          Rename
        </Button>
      </div>
    </form>
  );
}

function AtomEditor({ checked, index }: { checked: Checked; index: number }) {
  const { elements } = useApp();
  const session = useStructureSession();
  const site = checked.structure.sites[index];
  const detail = checked.report.sites[index];
  const [label, setLabel] = useState(site?.label ?? "");
  const [system, setSystem] = useState<CoordinateSystem>("fractional");
  const [coordinates, setCoordinates] = useState<Triple>(() => texts(site?.fractional ?? [0, 0, 0], 8));
  const [error, setError] = useState<string | null>(null);
  if (site === undefined) return null;

  const orbit =
    session.symmetry !== null && session.symmetry.structure === checked.structure
      ? session.symmetry.report.orbits.find((members) => members.includes(index))
      : undefined;

  const switchSystem = (next: CoordinateSystem) => {
    setSystem(next);
    setError(null);
    // Both sets of coordinates come from the backend; nothing is converted here.
    if (next === "fractional") setCoordinates(texts(site.fractional, 8));
    else if (detail !== undefined) setCoordinates(texts(detail.cartesian, 6));
  };

  const move = (event: SubmitEvent) => {
    event.preventDefault();
    const target = parseTriple(coordinates);
    if (target === null) {
      setError("Enter three numbers.");
      return;
    }
    setError(null);
    void session.apply(system === "fractional" ? { type: "move_site", index, fractional: target } : { type: "move_site", index, cartesian: target });
  };

  return (
    <div className="stack side-pad">
      <Facts
        items={[
          { label: "Site", value: `${index + 1} of ${checked.structure.sites.length}` },
          { label: "Atomic number", value: detail === undefined || detail.atomic_number === null ? "unknown element" : detail.atomic_number },
          { label: "Fractional", value: <span className="num">{site.fractional.map((value) => formatFixed(value, 6)).join(", ")}</span> },
          {
            label: "Cartesian (Å)",
            value: <span className="num">{detail === undefined ? "–" : detail.cartesian.map((value) => formatFixed(value, 5)).join(", ")}</span>,
          },
          {
            label: "Symmetry-equivalent sites",
            value: orbit === undefined ? "analyse the symmetry to see them" : orbit.map((member) => member + 1).join(", "),
          },
        ]}
      />
      <SelectField
        label="Element"
        value={site.element}
        options={elementOptions(elements, site.element)}
        disabled={session.busy}
        onChange={(element) => void session.apply({ type: "set_element", index, element })}
      />
      <form
        className="inline-form"
        onSubmit={(event) => {
          event.preventDefault();
          void session.apply({ type: "set_label", index, label: label.trim() });
        }}
      >
        <TextField label="Label" value={label} onChange={setLabel} />
        <Button type="submit" disabled={session.busy || label.trim() === site.label}>
          Set label
        </Button>
      </form>
      <form className="stack" onSubmit={move} noValidate>
        <SelectField label="Coordinate system for editing" value={system} options={SYSTEMS} onChange={switchSystem} disabled={system === "fractional" && detail === undefined} />
        <TripleFields labels={system === "fractional" ? ["u", "v", "w"] : ["x", "y", "z"]} unit={system === "fractional" ? "fractional" : "Å"} values={coordinates} onChange={setCoordinates} />
        {error !== null && (
          <p className="field__error" role="alert">
            {error}
          </p>
        )}
        <div className="row row--between">
          <Button variant="danger" icon={<Trash2 size={15} aria-hidden />} disabled={session.busy} onClick={() => void session.apply({ type: "remove_site", index })}>
            Delete atom
          </Button>
          <Button type="submit" variant="primary" disabled={session.busy}>
            Move atom
          </Button>
        </div>
      </form>
    </div>
  );
}

function Selection({ checked }: { checked: Checked }) {
  const session = useStructureSession();
  const { selection } = session;
  if (selection.length === 0) return <p className="muted side-pad">Click an atom in the view or in the list to inspect and edit it.</p>;
  const first = selection[0];
  if (selection.length === 1 && first !== undefined) {
    const site = checked.structure.sites[first];
    const key = `${first}|${site?.label ?? ""}|${site?.element ?? ""}|${site?.fractional.join(",") ?? ""}`;
    return <AtomEditor key={key} checked={checked} index={first} />;
  }
  return (
    <div className="stack side-pad">
      <p>
        {selection.length} sites selected: <span className="num">{selection.map((site) => site + 1).join(", ")}</span>. Select a single site to edit it.
      </p>
      <div className="row">
        <Button onClick={() => session.select([])}>Clear selection</Button>
      </div>
    </div>
  );
}

const CELL_FIELDS: readonly { key: keyof CellParameters; label: string; unit: string }[] = [
  { key: "a", label: "a", unit: "Å" },
  { key: "b", label: "b", unit: "Å" },
  { key: "c", label: "c", unit: "Å" },
  { key: "alpha", label: "α", unit: "°" },
  { key: "beta", label: "β", unit: "°" },
  { key: "gamma", label: "γ", unit: "°" },
];

type CellDraft = Record<keyof CellParameters, string>;

export function cellDraft(cell: CellParameters | null): CellDraft {
  const text = (value: number | undefined) => (value === undefined ? "" : editableNumber(value, 6));
  return { a: text(cell?.a), b: text(cell?.b), c: text(cell?.c), alpha: text(cell?.alpha), beta: text(cell?.beta), gamma: text(cell?.gamma) };
}

export function parseCell(draft: CellDraft): CellParameters | null {
  const a = parseNumber(draft.a);
  const b = parseNumber(draft.b);
  const c = parseNumber(draft.c);
  const alpha = parseNumber(draft.alpha);
  const beta = parseNumber(draft.beta);
  const gamma = parseNumber(draft.gamma);
  if (a === null || b === null || c === null || alpha === null || beta === null || gamma === null) return null;
  return { a, b, c, alpha, beta, gamma };
}

export function CellFields({ draft, onChange }: { draft: CellDraft; onChange: (draft: CellDraft) => void }) {
  return (
    <div className="triple">
      {CELL_FIELDS.map((field) => (
        <TextField key={field.key} label={field.label} unit={field.unit} numeric value={draft[field.key]} onChange={(value) => onChange({ ...draft, [field.key]: value })} />
      ))}
    </div>
  );
}

function LatticeEditor({ checked }: { checked: Checked }) {
  const session = useStructureSession();
  const [draft, setDraft] = useState(() => cellDraft(checked.report.summary?.cell ?? null));
  const [error, setError] = useState<string | null>(null);

  const submit = (event: SubmitEvent) => {
    event.preventDefault();
    const cell = parseCell(draft);
    if (cell === null) {
      setError("Enter six numbers.");
      return;
    }
    setError(null);
    void session.apply({ type: "set_cell_parameters", cell });
  };

  return (
    <form className="stack side-pad" onSubmit={submit} noValidate>
      {checked.report.summary === null && <p>The backend reports the lattice as invalid, so it gives no cell parameters. Enter new ones.</p>}
      <CellFields draft={draft} onChange={setDraft} />
      {error !== null && (
        <p className="field__error" role="alert">
          {error}
        </p>
      )}
      <p className="muted">Fractional coordinates are kept, so the atoms move with the cell. The backend validates the new cell.</p>
      <div className="row row--end">
        <Button type="submit" variant="primary" disabled={session.busy}>
          Apply cell parameters
        </Button>
      </div>
      <table className="table table--dense">
        <caption>Lattice vectors (Cartesian, Å)</caption>
        <thead>
          <tr>
            <th scope="col" />
            <th scope="col" className="table__num">x</th>
            <th scope="col" className="table__num">y</th>
            <th scope="col" className="table__num">z</th>
          </tr>
        </thead>
        <tbody>
          {(["a", "b", "c"] as const).map((name, row) => (
            <tr key={name}>
              <th scope="row">{name}</th>
              {(checked.structure.lattice.vectors[row] ?? [0, 0, 0]).map((value, column) => (
                <td key={["x", "y", "z"][column]} className="table__num num">
                  {formatFixed(value, 5)}
                </td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </form>
  );
}

function AddAtom() {
  const { elements } = useApp();
  const session = useStructureSession();
  const [element, setElement] = useState("");
  const [label, setLabel] = useState("");
  const [position, setPosition] = useState<Triple>(["0", "0", "0"]);
  const [error, setError] = useState<string | null>(null);

  const submit = (event: SubmitEvent) => {
    event.preventDefault();
    const fractional = parseTriple(position);
    if (element === "") {
      setError("Choose an element.");
      return;
    }
    if (fractional === null) {
      setError("Enter three numbers for the position.");
      return;
    }
    setError(null);
    const trimmed = label.trim();
    void session.apply(trimmed === "" ? { type: "add_site", element, fractional } : { type: "add_site", element, label: trimmed, fractional });
  };

  return (
    <form className="stack side-pad" onSubmit={submit} noValidate>
      <SelectField label="Element" value={element} options={[{ value: "", label: "Choose an element…" }, ...elementOptions(elements)]} onChange={setElement} />
      <TextField label="Label" value={label} onChange={setLabel} hint="Optional; the backend assigns one when left empty." />
      <TripleFields labels={["u", "v", "w"]} unit="fractional" values={position} onChange={setPosition} />
      {error !== null && (
        <p className="field__error" role="alert">
          {error}
        </p>
      )}
      <div className="row row--end">
        <Button type="submit" variant="primary" icon={<Plus size={15} aria-hidden />} disabled={session.busy}>
          Add atom
        </Button>
      </div>
    </form>
  );
}

function CellOperations() {
  const session = useStructureSession();
  const [repeat, setRepeat] = useState<Triple>(["1", "1", "1"]);
  const [error, setError] = useState<string | null>(null);

  const build = (event: SubmitEvent) => {
    event.preventDefault();
    const counts = parseTriple(repeat);
    if (counts === null || counts.some((count) => !Number.isInteger(count) || count < 1)) {
      setError("Enter three whole numbers of at least 1.");
      return;
    }
    if (counts.every((count) => count === 1)) {
      setError("1 × 1 × 1 leaves the cell unchanged.");
      return;
    }
    setError(null);
    void session.apply({ type: "supercell", repeat: counts });
  };

  return (
    <div className="stack side-pad">
      <form className="stack" onSubmit={build} noValidate>
        <TripleFields labels={["along a", "along b", "along c"]} values={repeat} onChange={setRepeat} />
        {error !== null && (
          <p className="field__error" role="alert">
            {error}
          </p>
        )}
        <div className="row row--end">
          <Button type="submit" disabled={session.busy}>
            Build supercell
          </Button>
        </div>
      </form>
      <p className="muted">Unlike “Cells” in the view toolbar, which only draws copies, a supercell changes the structure itself.</p>
      <div className="row row--between">
        <span>Bring all fractional coordinates into [0, 1)</span>
        <Button disabled={session.busy} onClick={() => void session.apply({ type: "wrap" })}>
          Wrap into cell
        </Button>
      </div>
    </div>
  );
}

function Validation({ checked }: { checked: Checked }) {
  const session = useStructureSession();
  const { report } = checked;
  return (
    <div className="stack side-pad">
      <div className="row">
        {report.valid ? (
          <StatusBadge tone="success" icon={<CircleCheck size={14} aria-hidden />}>
            No errors
          </StatusBadge>
        ) : (
          <StatusBadge tone="error" icon={<CircleX size={14} aria-hidden />}>
            Has errors
          </StatusBadge>
        )}
        <span className="muted">Checked by the backend after every change.</span>
      </div>
      <IssueList issues={report.issues} onSelectSites={session.select} />
    </div>
  );
}

export function PropertiesPanel({ checked }: { checked: Checked }) {
  const { selection } = useStructureSession();
  const cellKey = JSON.stringify(checked.report.summary?.cell ?? checked.structure.lattice.vectors);
  return (
    <>
      <Fold title="Validation" meta={`${checked.report.issues.length} issue${checked.report.issues.length === 1 ? "" : "s"}`}>
        <Validation checked={checked} />
      </Fold>
      <Fold title="Selected atom" meta={selection.length === 0 ? "none" : `${selection.length} selected`}>
        <Selection checked={checked} />
      </Fold>
      <Fold title="Lattice">
        <LatticeEditor key={cellKey} checked={checked} />
      </Fold>
      <Fold title="Add atom">
        <AddAtom />
      </Fold>
      <Fold title="Cell operations" defaultOpen={false}>
        <CellOperations />
      </Fold>
      <Fold title="Structure" defaultOpen={false}>
        <StructureName key={checked.structure.name} checked={checked} />
      </Fold>
    </>
  );
}
