import { FileUp } from "lucide-react";
import { useRef, useState, type SubmitEvent } from "react";
import { Button } from "../../components/ui/Button";
import { Dialog } from "../../components/ui/Dialog";
import { SelectField, TextField } from "../../components/ui/Field";
import { formatBytes } from "../../lib/format";
import { decimalError, integerError } from "../../lib/jobs";
import { api } from "../../services/api";
import { useApp } from "../../state/contexts";
import type { CalculationSettings, JobSummary, Project } from "../../types/api";

const FUNCTIONALS = [
  { value: "PBE", label: "PBE (generalised gradient approximation)" },
  { value: "PBESOL", label: "PBEsol" },
  { value: "LDA", label: "LDA" },
] as const;

const RADII = [
  { value: "file", label: "As in the struct file" },
  { value: "set", label: "Set from the neighbour distances (setrmt)" },
] as const;

const PRECISIONS = [
  { value: "1", label: "1: standard (WIEN2k default)" },
  { value: "0", label: "0: coarse, fast" },
] as const;

interface Props {
  projects: readonly Project[];
  /** Project chosen when the dialog opens. */
  projectId: string | null;
  onClose: () => void;
  onSubmitted: (job: JobSummary) => void;
}

/**
 * Collects what a calculation needs and hands it to the backend. Nothing is
 * decided here: empty fields leave the choice to the initialisation of the engine.
 */
export function NewCalculationDialog({ projects, projectId, onClose, onSubmitted }: Props) {
  const { reportError } = useApp();
  const first = projects.find((project) => project.id === projectId) ?? projects[0];
  const [project, setProject] = useState(first?.id ?? "");
  const [name, setName] = useState("");
  const [file, setFile] = useState<{ name: string; size: number; text: string } | null>(null);
  const [radii, setRadii] = useState<"file" | "set">("file");
  const [precision, setPrecision] = useState<"0" | "1">("1");
  const [functional, setFunctional] = useState<"PBE" | "PBESOL" | "LDA">("PBE");
  const [kpoints, setKpoints] = useState("");
  const [rkmax, setRkmax] = useState("");
  const [energyLimit, setEnergyLimit] = useState("0.0001");
  const [chargeLimit, setChargeLimit] = useState("");
  const [iterations, setIterations] = useState("40");
  const [touched, setTouched] = useState(false);
  const [busy, setBusy] = useState(false);
  const inputRef = useRef<HTMLInputElement>(null);

  const rkmaxRange = rkmax.trim() !== "" && (Number(rkmax) < 2 || Number(rkmax) > 12) ? "RKmax must be between 2 and 12." : null;
  const errors = {
    name: name.trim() === "" ? "A calculation needs a name." : null,
    file: file === null ? "Choose the struct file of the structure." : null,
    kpoints: integerError(kpoints, "The number of k-points", 1, 1000000),
    rkmax: decimalError(rkmax, "RKmax") ?? rkmaxRange,
    energyLimit: decimalError(energyLimit, "The energy limit"),
    chargeLimit: decimalError(chargeLimit, "The charge limit"),
    iterations: integerError(iterations, "The number of iterations", 1, 500),
  };
  const invalid = Object.values(errors).some((error) => error !== null);
  const shown = (error: string | null) => (touched ? error : null);

  const read = async (chosen: File) => {
    try {
      setFile({ name: chosen.name, size: chosen.size, text: await chosen.text() });
      if (name.trim() === "") setName(chosen.name.replace(/\.struct$/i, ""));
    } catch (error) {
      reportError(error);
    }
  };

  const submit = async (event: SubmitEvent) => {
    event.preventDefault();
    setTouched(true);
    if (invalid || file === null || project === "") return;
    const settings: CalculationSettings = { precision: precision === "0" ? 0 : 1, functional };
    if (kpoints.trim() !== "") settings.kpoints = Number(kpoints);
    if (rkmax.trim() !== "") settings.rkmax = rkmax.trim();
    if (energyLimit.trim() !== "") settings.energy_limit = energyLimit.trim();
    if (chargeLimit.trim() !== "") settings.charge_limit = chargeLimit.trim();
    if (iterations.trim() !== "") settings.max_iterations = Number(iterations);
    if (radii === "set") settings.set_radii = true;
    setBusy(true);
    try {
      onSubmitted(await api.submitJob({ project_id: project, name: name.trim(), struct_file: file.text, settings }));
      onClose();
    } catch (error) {
      reportError(error);
      setBusy(false);
    }
  };

  return (
    <Dialog title="New calculation" onClose={onClose} size="lg">
      <form className="stack" onSubmit={(event) => void submit(event)} noValidate>
        <p className="muted">
          A self-consistent calculation without spin polarisation: initialisation as <code>init_lapw</code> of WIEN2k in batch mode, then the SCF
          cycle. It starts from a WIEN2k struct file, which carries the sphere radii; the structure stored in a project cannot be used directly yet.
        </p>
        <SelectField
          label="Project"
          value={project}
          options={projects.map((entry) => ({ value: entry.id, label: entry.name }))}
          onChange={setProject}
          hint="The calculation is listed under this project."
        />
        <div className="stack">
          <input
            ref={inputRef}
            type="file"
            className="sr-only"
            accept=".struct"
            aria-label="Struct file"
            onChange={(event) => {
              const chosen = event.target.files?.[0];
              event.target.value = "";
              if (chosen !== undefined) void read(chosen);
            }}
          />
          <div className="row">
            <Button icon={<FileUp size={15} aria-hidden />} onClick={() => inputRef.current?.click()}>
              Choose struct file…
            </Button>
            <span className={file === null ? "muted" : "mono"}>{file === null ? "No file chosen" : `${file.name} (${formatBytes(file.size)})`}</span>
          </div>
          {shown(errors.file) !== null && (
            <span className="field__error" role="alert">
              {errors.file}
            </span>
          )}
        </div>
        <TextField label="Name" value={name} onChange={setName} error={shown(errors.name)} required />
        <div className="grid grid--2">
          <SelectField
            label="Sphere radii"
            value={radii}
            options={RADII}
            onChange={setRadii}
            hint="Setting them gives all atoms of an element the same radius, as setrmt_lapw of WIEN2k does."
          />
          <SelectField
            label="Precision of the initialisation"
            value={precision}
            options={PRECISIONS}
            onChange={setPrecision}
            hint="Sets RKmax, the k-mesh and the Fourier cut-offs unless given below."
          />
          <SelectField label="Exchange-correlation functional" value={functional} options={FUNCTIONALS} onChange={setFunctional} />
          <TextField
            label="k-points in the whole Brillouin zone"
            value={kpoints}
            onChange={setKpoints}
            error={shown(errors.kpoints)}
            hint="Empty: chosen from the precision."
            numeric
          />
          <TextField label="RKmax" value={rkmax} onChange={setRkmax} error={shown(errors.rkmax)} hint="Empty: chosen from the smallest sphere." numeric />
          <TextField label="Energy convergence" value={energyLimit} onChange={setEnergyLimit} error={shown(errors.energyLimit)} unit="Ry" numeric />
          <TextField
            label="Charge convergence"
            value={chargeLimit}
            onChange={setChargeLimit}
            error={shown(errors.chargeLimit)}
            unit="e"
            hint="Empty: the charge distance is not tested."
            numeric
          />
          <TextField label="Largest number of iterations" value={iterations} onChange={setIterations} error={shown(errors.iterations)} numeric />
        </div>
        <div className="row row--end">
          <Button onClick={onClose}>Cancel</Button>
          <Button type="submit" variant="primary" busy={busy}>
            Start calculation
          </Button>
        </div>
      </form>
    </Dialog>
  );
}
