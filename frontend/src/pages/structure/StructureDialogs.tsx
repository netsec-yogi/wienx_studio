import { FileUp } from "lucide-react";
import { useRef, useState, type SubmitEvent } from "react";
import { Button } from "../../components/ui/Button";
import { Dialog } from "../../components/ui/Dialog";
import { TextField } from "../../components/ui/Field";
import { Facts } from "../../components/ui/Panel";
import { ErrorState, LoadingState } from "../../components/ui/States";
import { formatFixed } from "../../lib/format";
import { api } from "../../services/api";
import { useApp } from "../../state/contexts";
import type { Checked, ImportFormat, ImportResult } from "../../types/api";
import { IssueList } from "./IssueList";
import { CellFields, cellDraft, parseCell } from "./PropertiesPanel";

const FORMAT_LABEL: Record<ImportFormat, string> = { cif: "CIF", "wien2k-struct": "WIEN2k struct" };
const SITE_ROWS_SHOWN = 200;

export function formatOfFile(filename: string): ImportFormat | null {
  const lower = filename.toLowerCase();
  if (lower.endsWith(".cif")) return "cif";
  if (lower.endsWith(".struct")) return "wien2k-struct";
  return null;
}

type ImportState =
  | { stage: "choose"; problem: string | null }
  | { stage: "reading"; filename: string }
  | { stage: "failed"; filename: string; error: unknown }
  | { stage: "review"; filename: string; format: ImportFormat; result: ImportResult };

function Review({ filename, format, result }: { filename: string; format: ImportFormat; result: ImportResult }) {
  const { structure, report, notes } = result;
  const cell = report.summary?.cell ?? null;
  return (
    <div className="stack">
      <p>
        Nothing has been changed yet. Check what the backend read from the file, then accept it or cancel.
      </p>
      <Facts
        items={[
          { label: "File", value: filename },
          { label: "Format", value: FORMAT_LABEL[format] },
          { label: "Structure name", value: structure.name },
          { label: "Formula", value: report.summary?.formula ?? "not available" },
          { label: "Sites", value: structure.sites.length },
          {
            label: "Cell a, b, c (Å)",
            value: cell === null ? "lattice invalid" : [cell.a, cell.b, cell.c].map((value) => formatFixed(value, 5)).join(" · "),
          },
          {
            label: "Cell α, β, γ (°)",
            value: cell === null ? "lattice invalid" : [cell.alpha, cell.beta, cell.gamma].map((value) => formatFixed(value, 4)).join(" · "),
          },
          { label: "Volume", value: report.summary === null ? "not available" : `${formatFixed(report.summary.volume, 3)} Å³` },
        ]}
      />
      <h3>Notes from the import</h3>
      {notes.length === 0 ? (
        <p className="muted">The backend made no remarks about conventions or assumptions.</p>
      ) : (
        <ul className="plain-list">
          {notes.map((note) => (
            <li key={note}>{note}</li>
          ))}
        </ul>
      )}
      <h3>Validation</h3>
      <IssueList issues={report.issues} />
      <h3>Sites (fractional coordinates)</h3>
      <div className="table-wrap table-wrap--scroll">
        <table className="table table--dense">
          <thead>
            <tr>
              <th scope="col" className="table__num">#</th>
              <th scope="col">Label</th>
              <th scope="col">Element</th>
              <th scope="col" className="table__num">u</th>
              <th scope="col" className="table__num">v</th>
              <th scope="col" className="table__num">w</th>
            </tr>
          </thead>
          <tbody>
            {structure.sites.slice(0, SITE_ROWS_SHOWN).map((site, index) => (
              <tr key={`${index}:${site.label}`}>
                <td className="table__num num">{index + 1}</td>
                <td>{site.label}</td>
                <td>{site.element}</td>
                {site.fractional.map((value, axis) => (
                  <td key={["u", "v", "w"][axis]} className="table__num num">
                    {formatFixed(value, 6)}
                  </td>
                ))}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      {structure.sites.length > SITE_ROWS_SHOWN && (
        <p className="muted">
          The first {SITE_ROWS_SHOWN} of {structure.sites.length} sites are listed; all of them are imported.
        </p>
      )}
    </div>
  );
}

interface ImportDialogProps {
  onClose: () => void;
  onAccept: (checked: Checked) => void;
}

export function ImportDialog({ onClose, onAccept }: ImportDialogProps) {
  const [state, setState] = useState<ImportState>({ stage: "choose", problem: null });
  const inputRef = useRef<HTMLInputElement>(null);

  const read = async (file: File) => {
    const format = formatOfFile(file.name);
    if (format === null) {
      setState({ stage: "choose", problem: `“${file.name}” is neither a .cif nor a .struct file.` });
      return;
    }
    setState({ stage: "reading", filename: file.name });
    try {
      const content = await file.text();
      const result = await api.importStructure({ format, filename: file.name, content });
      setState({ stage: "review", filename: file.name, format, result });
    } catch (error) {
      setState({ stage: "failed", filename: file.name, error });
    }
  };

  const chooser = (
    <div className="stack">
      <input
        ref={inputRef}
        type="file"
        className="sr-only"
        accept=".cif,.struct"
        aria-label="Structure file"
        onChange={(event) => {
          const file = event.target.files?.[0];
          event.target.value = "";
          if (file !== undefined) void read(file);
        }}
      />
      <div className="row">
        <Button variant="primary" icon={<FileUp size={15} aria-hidden />} autoFocus onClick={() => inputRef.current?.click()}>
          Choose a .cif or .struct file…
        </Button>
      </div>
    </div>
  );

  return (
    <Dialog
      title="Import structure"
      size="lg"
      onClose={onClose}
      footer={
        <>
          <Button onClick={onClose}>Cancel</Button>
          {state.stage === "review" && (
            <Button
              variant="primary"
              onClick={() => {
                onAccept({ structure: state.result.structure, report: state.result.report });
                onClose();
              }}
            >
              Accept structure
            </Button>
          )}
        </>
      }
    >
      {state.stage === "choose" && (
        <div className="stack">
          <p>
            Supported formats: CIF (<code>.cif</code>) and WIEN2k structure files (<code>.struct</code>). The file is read by the backend and you
            review the result before it replaces the structure being edited.
          </p>
          {state.problem !== null && (
            <p className="field__error" role="alert">
              {state.problem}
            </p>
          )}
          {chooser}
        </div>
      )}
      {state.stage === "reading" && <LoadingState label={`Reading ${state.filename}…`} />}
      {state.stage === "failed" && (
        <div className="stack">
          <ErrorState title={`${state.filename} could not be imported`} error={state.error} />
          {chooser}
        </div>
      )}
      {state.stage === "review" && <Review filename={state.filename} format={state.format} result={state.result} />}
    </Dialog>
  );
}

interface NewStructureDialogProps {
  onClose: () => void;
  onCreated: (checked: Checked) => void;
}

export function NewStructureDialog({ onClose, onCreated }: NewStructureDialogProps) {
  const { reportError } = useApp();
  const [name, setName] = useState("");
  const [draft, setDraft] = useState(() => ({ ...cellDraft(null), alpha: "90", beta: "90", gamma: "90" }));
  const [error, setError] = useState<string | null>(null);
  const [busy, setBusy] = useState(false);

  const submit = async (event: SubmitEvent) => {
    event.preventDefault();
    const cell = parseCell(draft);
    if (name.trim() === "") {
      setError("Give the structure a name.");
      return;
    }
    if (cell === null) {
      setError("Enter the six cell parameters as numbers.");
      return;
    }
    setError(null);
    setBusy(true);
    try {
      onCreated(await api.newStructure(name.trim(), cell));
      onClose();
    } catch (failure) {
      reportError(failure);
    } finally {
      setBusy(false);
    }
  };

  return (
    <Dialog title="New empty structure" onClose={onClose}>
      <form className="stack" onSubmit={(event) => void submit(event)} noValidate>
        <p>Creates an empty cell from its parameters. Atoms are added afterwards. The backend builds and validates the lattice.</p>
        <TextField label="Name" value={name} onChange={setName} autoFocus />
        <CellFields draft={draft} onChange={setDraft} />
        {error !== null && (
          <p className="field__error" role="alert">
            {error}
          </p>
        )}
        <div className="row row--end">
          <Button onClick={onClose}>Cancel</Button>
          <Button type="submit" variant="primary" busy={busy}>
            Create structure
          </Button>
        </div>
      </form>
    </Dialog>
  );
}
