import { useState, type SubmitEvent } from "react";
import { Button } from "../../components/ui/Button";
import { Dialog } from "../../components/ui/Dialog";
import { SelectField, TextField } from "../../components/ui/Field";
import { NO_OPTICS, PARTS, bandPathError, integerError, opticsErrors, opticsSettings } from "../../lib/jobs";
import { api } from "../../services/api";
import { useApp } from "../../state/contexts";
import type { JobSummary, PostProcessing } from "../../types/api";
import { OpticsFields } from "./OpticsFields";

const WANTED = [
  { value: "no", label: "No" },
  { value: "yes", label: "Yes" },
] as const;

interface Props {
  job: JobSummary;
  onClose: () => void;
  onAsked: (job: JobSummary) => void;
}

/**
 * Asks for a band structure, densities of states or optical spectra of a calculation that has converged. Nothing
 * is decided here: the choices go to the backend, and the engine makes them from the potential the calculation left.
 */
export function PostProcessDialog({ job, onClose, onAsked }: Props) {
  const { reportError } = useApp();
  const [bands, setBands] = useState<"no" | "yes">("no");
  const [bandPath, setBandPath] = useState("");
  const [bandAtom, setBandAtom] = useState("");
  const [bandPart, setBandPart] = useState<"total" | "s" | "p" | "d" | "f">("total");
  const [dos, setDos] = useState<"no" | "yes">("no");
  const [dosKpoints, setDosKpoints] = useState("");
  const [optics, setOptics] = useState(NO_OPTICS);
  const [touched, setTouched] = useState(false);
  const [busy, setBusy] = useState(false);

  const errors = {
    nothing: bands === "no" && dos === "no" && optics.wanted === "no" ? "Choose the band structure, the densities of states or the optical spectra." : null,
    bandPath: bands === "yes" ? bandPathError(bandPath) : null,
    bandAtom: bands === "yes" ? integerError(bandAtom, "The atom", 1, 9999) : null,
    dosKpoints: dos === "yes" ? integerError(dosKpoints, "The number of k-points", 1, 1000000) : null,
    ...opticsErrors(optics),
  };
  const invalid = Object.values(errors).some((error) => error !== null);
  const shown = (error: string | null) => (touched ? error : null);
  const had = (job.job.bands_options ?? null) !== null || (job.job.dos_options ?? null) !== null || (job.job.optics_options ?? null) !== null;

  const submit = async (event: SubmitEvent) => {
    event.preventDefault();
    setTouched(true);
    if (invalid) return;
    const asked: PostProcessing = {};
    if (bands === "yes") asked.band_structure = true;
    if (bands === "yes" && bandPath.trim() !== "") asked.band_path = bandPath.trim();
    if (bands === "yes" && bandAtom.trim() !== "") {
      asked.band_weight_atom = Number(bandAtom);
      asked.band_weight_part = bandPart;
    }
    if (dos === "yes") asked.density_of_states = true;
    if (dos === "yes" && dosKpoints.trim() !== "") asked.dos_kpoints = Number(dosKpoints);
    Object.assign(asked, opticsSettings(optics));
    setBusy(true);
    try {
      onAsked(await api.postProcessJob(job.job.id, asked));
      onClose();
    } catch (error) {
      reportError(error);
      setBusy(false);
    }
  };

  return (
    <Dialog title="Band structure, densities of states and optical spectra" onClose={onClose} size="lg">
      <form className="stack" onSubmit={(event) => void submit(event)} noValidate>
        <p className="muted">
          For “{job.job.name}”, which has converged. The engine starts once more and makes only what is chosen here, from the potential the
          calculation left; the cycle is not run again and its results stay as they are.
          {had ? " What is made again replaces the plot the calculation has now." : ""}
        </p>
        <div className="grid grid--2">
          <SelectField
            label="Band structure"
            value={bands}
            options={WANTED}
            onChange={setBands}
            hint="Eigenvalues along a path through the Brillouin zone (lapw1 on the path, spaghetti), about 100 k-points."
          />
          {bands === "yes" && (
            <TextField
              label="Path of the bands"
              value={bandPath}
              onChange={setBandPath}
              error={shown(errors.bandPath)}
              hint="Empty: the usual path of the lattice (for most lattices its corners follow the cell), and for a crystal of lower symmetry than its lattice the lines it needs besides. Corners as in case.klist: name and three coordinates, commas between corners, | where the path jumps, such as GAMMA 0 0 0, X 1/2 0 0 | Z 0 0 1/2, GAMMA 0 0 0."
            />
          )}
          {bands === "yes" && (
            <TextField
              label="Atom that weights the bands"
              value={bandAtom}
              onChange={setBandAtom}
              error={shown(errors.bandAtom)}
              hint="Empty: plain bands. A number: the inequivalent atom, counted from 1 in the order of the struct file the calculation works on; the points of the bands then grow with the share of each state inside its sphere (lapw2 on the path)."
              numeric
            />
          )}
          {bands === "yes" && bandAtom.trim() !== "" && <SelectField label="Part of its charge" value={bandPart} options={PARTS} onChange={setBandPart} />}
          <SelectField
            label="Densities of states"
            value={dos}
            options={WANTED}
            onChange={setDos}
            hint="The total and the s, p and d parts of every atom by the tetrahedron method (lapw2 -qtl, tetra)."
          />
          {dos === "yes" && (
            <TextField
              label="k-points for the densities of states"
              value={dosKpoints}
              onChange={setDosKpoints}
              error={shown(errors.dosKpoints)}
              hint="Empty: the k-mesh of the cycle. A number: a mesh of this many k-points in the whole Brillouin zone for the densities of states alone (kgen and lapw1 once more, with as many bands as the curves need up to 8 eV); smooth curves need a dense mesh, and on the mesh of the cycle a curve can end below 8 eV."
              numeric
            />
          )}
          <OpticsFields choice={optics} onChange={setOptics} touched={touched} />
        </div>
        {shown(errors.nothing) !== null && (
          <span className="field__error" role="alert">
            {errors.nothing}
          </span>
        )}
        <div className="row row--end">
          <Button onClick={onClose}>Cancel</Button>
          <Button type="submit" variant="primary" busy={busy}>
            Start
          </Button>
        </div>
      </form>
    </Dialog>
  );
}
