import { FileUp, Plus, Trash2 } from "lucide-react";
import { useEffect, useRef, useState, type SubmitEvent } from "react";
import { Button } from "../../components/ui/Button";
import { Dialog } from "../../components/ui/Dialog";
import { SelectField, TextField } from "../../components/ui/Field";
import { formatBytes } from "../../lib/format";
import { PARTS, bandPathError, decimalError, hubbardError, integerError, opticsErrors, opticsSettings, spinOperationError, tripleError, type HubbardRow } from "../../lib/jobs";
import { spheresError, spheresSettings } from "../../lib/spheres";
import { BLANK, fieldsOf, type CalculationTemplate, type Fields } from "../../lib/template";
import { OpticsFields } from "./OpticsFields";
import { SpheresSection } from "./SpheresSection";
import { ApiError, api } from "../../services/api";
import { useApp } from "../../state/contexts";
import type { CalculationSettings, JobSummary, KMeshPreview, NewCalculation, PhonopyAvailability, Project } from "../../types/api";

const HUBBARD = [
  { value: "no", label: "No" },
  { value: "yes", label: "Yes: orbital potential on the shells named below" },
] as const;

const DOUBLE_COUNTING = [
  { value: "fll", label: "Fully localized limit (FLL; SIC in WIEN2k)" },
  { value: "amf", label: "Around the mean field (AMF)" },
  { value: "hmf", label: "Mean field Hubbard (HMF)" },
] as const;

const SHELLS = [
  { value: "d", label: "d" },
  { value: "f", label: "f" },
] as const;

const FUNCTIONALS = [
  { value: "PBE", label: "PBE (generalised gradient approximation)" },
  { value: "PBESOL", label: "PBEsol" },
  { value: "LDA", label: "LDA" },
] as const;

const SOURCES = [
  { value: "project", label: "Structure of the project" },
  { value: "file", label: "WIEN2k struct file" },
] as const;

const SYMMETRY = [
  { value: "find", label: "Find space group and equivalent atoms (sgroup)" },
  { value: "find4", label: "Find it; positions are rounded to 4 decimals" },
  { value: "find3", label: "Find it; positions are rounded to 3 decimals" },
  { value: "given", label: "Use the cell as it is" },
] as const;

type Symmetry = (typeof SYMMETRY)[number]["value"];

/** Tolerances for rounded positions: four times the rounding, as the validation of the engine used them. */
const ROUNDED: Partial<Record<Symmetry, string>> = { find4: "0.0002", find3: "0.002" };

const RADII = [
  { value: "file", label: "As in the struct file" },
  { value: "set", label: "Set from the neighbour distances (setrmt)" },
] as const;

const SPIN = [
  { value: "no", label: "Without spin polarization" },
  { value: "yes", label: "Spin-polarized (collinear)" },
] as const;

const BORN = [
  { value: "no", label: "No" },
  { value: "yes", label: "From Berry phases, in further displaced cells" },
] as const;

const RAMAN = [
  { value: "no", label: "No" },
  { value: "yes", label: "From the dielectric tensor of displaced cells" },
] as const;

const DIELECTRIC = [
  { value: "given", label: "Given below, or none" },
  { value: "calculated", label: "Calculated from the bands (independent particles)" },
] as const;

/** One, three or nine numbers for the dielectric tensor of the electrons, or nothing. */
function dielectricError(text: string): string | null {
  if (text.trim() === "") return null;
  const values = text.split(",").map((part) => part.trim());
  const wrong = "The dielectric constant is one number, the three of the diagonal or the nine of the symmetric tensor, separated by commas, each on the diagonal from 1 to 1000.";
  if (![1, 3, 9].includes(values.length) || !values.every((part) => /^-?(\d+\.?\d*|\.\d+)$/.test(part))) return wrong;
  const numbers = values.map(Number);
  const diagonal = numbers.length === 9 ? [numbers[0], numbers[4], numbers[8]] : numbers;
  const symmetric = numbers.length !== 9 || (numbers[1] === numbers[3] && numbers[2] === numbers[6] && numbers[5] === numbers[7]);
  return symmetric && diagonal.every((value) => value !== undefined && value >= 1 && value <= 1000) ? null : wrong;
}

const BANDS = [
  { value: "no", label: "No" },
  { value: "yes", label: "After the cycle has converged" },
] as const;

const PRECISIONS = [
  { value: "1", label: "1: standard (WIEN2k default)" },
  { value: "0", label: "0: coarse, fast" },
  { value: "2", label: "2: high" },
  { value: "3", label: "3: highest, slow" },
] as const;

const KINDS = [
  { value: "scf", label: "Self-consistent field: one structure" },
  { value: "positions", label: "Atomic position optimization: forces below a threshold" },
  { value: "volume", label: "Volume optimization: equation of state" },
  { value: "volume_positions", label: "Volume optimization with the positions optimized at every volume" },
  { value: "shape", label: "Cell shape optimization: c/a at constant volume" },
  { value: "shape_positions", label: "Cell shape optimization with the positions optimized at every ratio" },
  { value: "volume_shape", label: "Volume and cell shape optimization: every volume at every c/a" },
  { value: "volume_shape_positions", label: "Volume and cell shape optimization with the positions optimized at every point" },
  { value: "phonons", label: "Phonons: finite displacements in a supercell (needs Phonopy)" },
] as const;

type Kind = (typeof KINDS)[number]["value"];

const METHODS = [
  { value: "bfgs", label: "BFGS (quasi-Newton, the usual choice)" },
  { value: "lbfgs", label: "L-BFGS (limited memory: many atoms)" },
  { value: "cg", label: "Conjugate gradients (Polak–Ribière)" },
] as const;

/** Numbers of atoms from one, with commas; empty: none. */
function fixedAtomsError(text: string): string | null {
  if (text.trim() === "") return null;
  return text.split(",").every((word) => /^\d+$/.test(word.trim()) && Number(word) >= 1 && Number(word) <= 9999) ? null : "The atoms held in place are whole numbers from 1 with commas, such as 1,3.";
}

const SUPERCELL_PRESETS: readonly { label: string; title: string; cells: [string, string, string] }[] = [
  { label: "1 × 1 × 1", title: "The cell itself: a quick test, and the modes at the zone centre of a cell that is not small", cells: ["1", "1", "1"] },
  { label: "2 × 2 × 2", title: "The usual start for a small cell of a bulk crystal", cells: ["2", "2", "2"] },
  { label: "3 × 3 × 3", title: "For a check of the convergence with the size of the supercell; 27 times the atoms", cells: ["3", "3", "3"] },
  { label: "2 × 2 × 1", title: "A layer or slab with the vacuum along c", cells: ["2", "2", "1"] },
];

const SHAPE_RATIOS: readonly { value: "c/a" | "b/a"; label: string }[] = [
  { value: "c/a", label: "c/a" },
  { value: "b/a", label: "b/a (a and b different)" },
];

const EOS_ORDERS = [
  { value: "3", label: "Third order: V0, E0, B0 and B0′ fitted" },
  { value: "2", label: "Second order: B0′ fixed at 4" },
] as const;

const MESH_PRESETS: readonly { label: string; title: string; divisions: [string, string, string] }[] = [
  { label: "3D bulk", title: "8 × 8 × 8: a starting mesh for a small cell of a bulk crystal", divisions: ["8", "8", "8"] },
  { label: "2D (vacuum along c)", title: "12 × 12 × 1: a layer or slab; one division along the vacuum", divisions: ["12", "12", "1"] },
  { label: "1D (chain along c)", title: "1 × 1 × 12: a chain or tube; one division along each vacuum direction", divisions: ["1", "1", "12"] },
  { label: "Molecule", title: "1 × 1 × 1: an isolated molecule in a large cell", divisions: ["1", "1", "1"] },
];

const MESH_POSITIONS: readonly { value: "shifted" | "centre"; label: string }[] = [
  { value: "shifted", label: "Shifted where the symmetry allows it (as init_lapw of WIEN2k)" },
  { value: "centre", label: "Contains the zone centre Γ (not shifted)" },
];

/** All three divisions or none; whole numbers from 1 to 200; not beside a number of k-points. */
function divisionsError(divisions: readonly string[], kpoints: string): string | null {
  const given = divisions.filter((text) => text.trim() !== "");
  if (given.length === 0) return null;
  if (given.length < 3) return "Give all three of Kx, Ky and Kz, or none.";
  if (given.some((text) => !/^\d+$/.test(text.trim()) || Number(text) < 1 || Number(text) > 200)) return "Kx, Ky and Kz are whole numbers from 1 to 200.";
  if (kpoints.trim() !== "") return "Give either the number of k-points or Kx, Ky, Kz, not both.";
  return null;
}

interface Props {
  projects: readonly Project[];
  /** Project chosen when the dialog opens. */
  projectId: string | null;
  onClose: () => void;
  onSubmitted: (job: JobSummary) => void;
  /** A calculation whose settings and structure the dialog starts with. */
  template?: CalculationTemplate;
}

/**
 * Collects what a calculation needs and hands it to the backend. Nothing is
 * decided here: empty fields leave the choice to the initialisation of the engine.
 */
export function NewCalculationDialog({ projects, projectId, onClose, onSubmitted, template }: Props) {
  const { reportError } = useApp();
  const first = projects.find((project) => project.id === (template?.projectId ?? projectId)) ?? projects[0];
  // the fields start blank, or with the settings of the calculation another one is to be alike
  const [start] = useState<Fields>(() => (template === undefined ? BLANK : fieldsOf(template.settings)));
  const [project, setProject] = useState(first?.id ?? "");
  const [name, setName] = useState(template === undefined ? "" : `${template.name} (again)`);
  const [source, setSource] = useState<"project" | "file">(template !== undefined ? (template.fromStructure ? "project" : "file") : first?.has_structure === true ? "project" : "file");
  // null: as the backend chooses, which is to look for it in a structure of a project and not in a struct file
  const [symmetry, setSymmetry] = useState<Symmetry | null>(start.symmetry);
  const [file, setFile] = useState<{ name: string; size: number; text: string } | null>(template?.file ?? null);
  const [radii, setRadii] = useState<"file" | "set">(start.radii);
  const [precision, setPrecision] = useState<"0" | "1" | "2" | "3">(start.precision);
  const [functional, setFunctional] = useState<"PBE" | "PBESOL" | "LDA">(start.functional);
  const [spin, setSpin] = useState<"no" | "yes">(start.spin);
  const [moments, setMoments] = useState(start.moments);
  const [fixedMoment, setFixedMoment] = useState(start.fixedMoment);
  const [spinOperation, setSpinOperation] = useState(start.spinOperation);
  const [hubbard, setHubbard] = useState<"no" | "yes">(start.hubbard);
  const [doubleCounting, setDoubleCounting] = useState<"fll" | "amf" | "hmf">(start.doubleCounting);
  const [shells, setShells] = useState<HubbardRow[]>(start.shells);
  const [bands, setBands] = useState<"no" | "yes">(start.bands);
  const [bandPath, setBandPath] = useState(start.bandPath);
  const [bandAtom, setBandAtom] = useState(start.bandAtom);
  const [bandPart, setBandPart] = useState<"total" | "s" | "p" | "d" | "f">(start.bandPart);
  const [dos, setDos] = useState<"no" | "yes">(start.dos);
  const [dosKpoints, setDosKpoints] = useState(start.dosKpoints);
  const [optics, setOptics] = useState(start.optics);
  const [kpoints, setKpoints] = useState(start.kpoints);
  const [divisions, setDivisions] = useState<[string, string, string]>(start.divisions);
  const [kshift, setKshift] = useState<"shifted" | "centre">(start.kshift);
  const [preview, setPreview] = useState<{ key: string; result: KMeshPreview | null; error: string | null } | null>(null);
  const [counting, setCounting] = useState(false);
  const [rkmax, setRkmax] = useState(start.rkmax);
  const [broadening, setBroadening] = useState(start.broadening);
  const [energyLimit, setEnergyLimit] = useState(start.energyLimit);
  const [chargeLimit, setChargeLimit] = useState(start.chargeLimit);
  const [iterations, setIterations] = useState(start.iterations);
  const [kind, setKind] = useState<Kind>(start.kind);
  const [method, setMethod] = useState<"bfgs" | "lbfgs" | "cg">(start.method);
  const [forceLimit, setForceLimit] = useState(start.forceLimit);
  const [geometries, setGeometries] = useState(start.geometries);
  const [largestStep, setLargestStep] = useState(start.largestStep);
  const [fixedAtoms, setFixedAtoms] = useState(start.fixedAtoms);
  const [layerLow, setLayerLow] = useState(start.layerLow);
  const [layerHigh, setLayerHigh] = useState(start.layerHigh);
  const [volumeRange, setVolumeRange] = useState(start.volumeRange);
  const [volumePoints, setVolumePoints] = useState(start.volumePoints);
  const [eosOrder, setEosOrder] = useState<"3" | "2">(start.eosOrder);
  const [refinements, setRefinements] = useState(start.refinements);
  const [volumeTolerance, setVolumeTolerance] = useState(start.volumeTolerance);
  const [shapeRange, setShapeRange] = useState(start.shapeRange);
  const [shapeRatio, setShapeRatio] = useState(start.shapeRatio);
  const [shapePoints, setShapePoints] = useState(start.shapePoints);
  const [shapeTolerance, setShapeTolerance] = useState(start.shapeTolerance);
  const [reduction, setReduction] = useState(start.reduction);
  const [spheres, setSpheres] = useState(start.spheres);
  const [supercell, setSupercell] = useState<[string, string, string]>(start.supercell);
  const [displacement, setDisplacement] = useState(start.displacement);
  const [qMesh, setQMesh] = useState<[string, string, string]>(start.qMesh);
  const [highestTemperature, setHighestTemperature] = useState(start.highestTemperature);
  const [cellsAtOnce, setCellsAtOnce] = useState(start.cellsAtOnce);
  const [born, setBorn] = useState<"no" | "yes">(start.born);
  const [bornMesh, setBornMesh] = useState<[string, string, string]>(start.bornMesh);
  const [dielectric, setDielectric] = useState(start.dielectric);
  const [dielectricFrom, setDielectricFrom] = useState<"given" | "calculated">(start.dielectricFrom);
  const [dielectricPoints, setDielectricPoints] = useState(start.dielectricPoints);
  const [dielectricAbove, setDielectricAbove] = useState(start.dielectricAbove);
  const [raman, setRaman] = useState<"no" | "yes">(start.raman);
  const [ramanPoints, setRamanPoints] = useState(start.ramanPoints);
  const [ramanAbove, setRamanAbove] = useState(start.ramanAbove);
  const [ramanFiner, setRamanFiner] = useState(start.ramanFiner);
  const [phonopy, setPhonopy] = useState<PhonopyAvailability | null>(null);
  const [touched, setTouched] = useState(false);
  const [busy, setBusy] = useState(false);
  const inputRef = useRef<HTMLInputElement>(null);

  const rkmaxRange = rkmax.trim() !== "" && (Number(rkmax) < 2 || Number(rkmax) > 12) ? "RKmax must be between 2 and 12." : null;
  const broadeningRange =
    broadening.trim() !== "" && !(Number(broadening) > 0 && Number(broadening) <= 0.02) ? "The broadening must be above 0 and at most 0.02 Ry." : null;
  const required = (text: string, what: string) => (text.trim() === "" ? `${what} is needed.` : null);
  const within = (text: string, low: number, high: number, message: string) => (text.trim() !== "" && !(Number(text) >= low && Number(text) <= high) ? message : null);
  const series = kind === "volume" || kind === "volume_positions";
  // a series of ratios c/a at constant volume
  const shaping = kind === "shape" || kind === "shape_positions";
  // every volume at every ratio, with a harmonic surface
  const gridding = kind === "volume_shape" || kind === "volume_shape_positions";
  const gridPoints = gridding && /^\d+$/.test(volumePoints.trim()) && /^\d+$/.test(shapePoints.trim()) ? Number(volumePoints) * Number(shapePoints) : null;
  const relaxing = kind === "positions" || kind === "volume_positions" || kind === "shape_positions" || kind === "volume_shape_positions";
  const layerGiven = layerLow.trim() !== "" || layerHigh.trim() !== "";
  const vibrating = kind === "phonons";
  // whether phonons can run on this machine is asked of the engine when the kind is chosen, not assumed
  useEffect(() => {
    if (!vibrating || phonopy !== null) return;
    let current = true;
    api
      .phonopy()
      .then((answer) => {
        if (current) setPhonopy(answer);
      })
      .catch((error: unknown) => {
        if (current) setPhonopy({ available: false, message: error instanceof ApiError ? error.message : "The backend could not be asked." });
      });
    return () => {
      current = false;
    };
  }, [vibrating, phonopy]);
  const errors = {
    name: name.trim() === "" ? "A calculation needs a name." : null,
    volumeRange: series
      ? (required(volumeRange, "The range") ?? decimalError(volumeRange, "The range") ?? within(volumeRange, 0.5, 30, "The range must be between 0.5 and 30 per cent."))
      : gridding
        ? (required(volumeRange, "The range") ?? decimalError(volumeRange, "The range") ?? within(volumeRange, 0.5, 15, "On a grid the range must be between 0.5 and 15 per cent."))
        : null,
    volumePoints: series
      ? (required(volumePoints, "The number of volumes") ?? integerError(volumePoints, "The number of volumes", eosOrder === "3" ? 4 : 3, 21))
      : gridding
        ? (required(volumePoints, "The number of volumes") ?? integerError(volumePoints, "The number of volumes", 3, 9))
        : null,
    shapeRange: shaping || gridding ? (required(shapeRange, "The range") ?? decimalError(shapeRange, "The range") ?? within(shapeRange, 0.5, 15, "The range must be between 0.5 and 15 per cent.")) : null,
    shapePoints: shaping || gridding ? (required(shapePoints, "The number of ratios") ?? integerError(shapePoints, "The number of ratios", 3, gridding ? 9 : 21)) : null,
    shapeTolerance: shaping || gridding
      ? (required(shapeTolerance, "The tolerance") ?? decimalError(shapeTolerance, "The tolerance") ?? within(shapeTolerance, 0.01, 5, "The tolerance must be between 0.01 and 5 per cent."))
      : null,
    refinements: series || shaping || gridding ? (required(refinements, "The number of refinements") ?? integerError(refinements, "The number of refinements", 0, 5)) : null,
    volumeTolerance: series || gridding
      ? (required(volumeTolerance, "The tolerance") ?? decimalError(volumeTolerance, "The tolerance") ?? within(volumeTolerance, 0.01, 5, "The tolerance must be between 0.01 and 5 per cent."))
      : null,
    reduction: decimalError(reduction, "The reduction") ?? within(reduction, 0, 50, "The reduction must be between 0 and 50 per cent."),
    series:
      (series || shaping || gridding) && spin === "yes" && spinOperation.trim() !== ""
        ? `${series ? "A volume optimization" : gridding ? "A volume and cell shape optimization" : "A cell shape optimization"} is not available yet with an operation between the spins.`
        : null,
    forceLimit: relaxing
      ? (required(forceLimit, "The force threshold") ?? decimalError(forceLimit, "The force threshold") ?? within(forceLimit, 0.001, 1, "The force threshold must be between 0.001 and 1 eV/Å."))
      : null,
    geometries: relaxing ? (required(geometries, "The number of geometries") ?? integerError(geometries, "The number of geometries", 1, 500)) : null,
    largestStep: relaxing
      ? (required(largestStep, "The largest step") ?? decimalError(largestStep, "The largest step") ?? within(largestStep, 0.01, 1, "The largest step must be between 0.01 and 1 bohr."))
      : null,
    fixedAtoms: relaxing ? fixedAtomsError(fixedAtoms) : null,
    layer:
      relaxing && layerGiven
        ? layerLow.trim() === "" || layerHigh.trim() === ""
          ? "Give both bounds of the layer, or none."
          : [layerLow, layerHigh].every((text) => /^(\d+\.?\d*|\.\d+)$/.test(text.trim())) && Number(layerHigh) <= 1 && Number(layerLow) <= Number(layerHigh)
            ? null
            : "The layer lies between 0 and 1 in z, the lower bound first."
        : null,
    relaxing:
      relaxing && spin === "yes" && (spinOperation.trim() !== "" || fixedMoment.trim() !== "")
        ? "The positions are not optimized yet with a fixed spin moment or an operation between the spins: the forces are not validated for them."
        : null,
    supercell: vibrating ? tripleError(supercell, "The supercell", 1, 6) : null,
    displacement: vibrating
      ? (required(displacement, "The displacement") ?? decimalError(displacement, "The displacement") ?? within(displacement, 0.001, 0.2, "The displacement must be between 0.001 and 0.2 Å."))
      : null,
    qMesh: vibrating ? tripleError(qMesh, "The q-mesh", 1, 60) : null,
    bornMesh: vibrating && born === "yes" ? tripleError(bornMesh, "The k-mesh of the Berry phases", 1, 24) : null,
    dielectric: vibrating && born === "yes" && dielectricFrom === "given" ? dielectricError(dielectric) : null,
    dielectricPoints:
      vibrating && born === "yes" && dielectricFrom === "calculated"
        ? (required(dielectricPoints, "The number of k-points") ??
          (/^\d+$/.test(dielectricPoints.trim()) ? null : "The number of k-points is a whole number.") ??
          within(dielectricPoints, 10, 1000000, "The number of k-points must be between 10 and 1000000."))
        : null,
    ramanPoints:
      vibrating && raman === "yes"
        ? (required(ramanPoints, "The number of k-points") ?? integerError(ramanPoints, "The number of k-points", 10, 1000000))
        : null,
    ramanAbove:
      vibrating && raman === "yes"
        ? (required(ramanAbove, "The upper limit of the states") ??
          decimalError(ramanAbove, "The upper limit of the states") ??
          within(ramanAbove, 0.5, 50, "The upper limit of the states must be between 0.5 and 50 Ry."))
        : null,
    ramanFiner: vibrating && raman === "yes" ? integerError(ramanFiner, "The factor of the finer mesh", 2, 15) : null,
    dielectricAbove:
      vibrating && born === "yes" && dielectricFrom === "calculated"
        ? (required(dielectricAbove, "The upper limit of the states") ??
          decimalError(dielectricAbove, "The upper limit of the states") ??
          within(dielectricAbove, 0.5, 50, "The upper limit of the states must be between 0.5 and 50 Ry."))
        : null,
    cellsAtOnce: vibrating ? (required(cellsAtOnce, "The number of cells at the same time") ?? integerError(cellsAtOnce, "The number of cells at the same time", 1, 16)) : null,
    highestTemperature: vibrating
      ? (required(highestTemperature, "The highest temperature") ??
        decimalError(highestTemperature, "The highest temperature") ??
        within(highestTemperature, 10, 5000, "The highest temperature must be between 10 and 5000 K."))
      : null,
    phonons: !vibrating
      ? null
      : phonopy?.available === false
        ? "Phonopy was not found on this machine, so a phonon calculation cannot run."
        : hubbard === "yes" && shells.some((shell) => /^\d+$/.test(shell.atom.trim()))
          ? "With phonons the shells of Hubbard U are named by element, not by the number of an atom: the inequivalent atoms of a displaced supercell are not those of the cell."
          : spin === "yes" && (spinOperation.trim() !== "" || fixedMoment.trim() !== "" || moments.trim() !== "")
            ? "Phonons are not available yet with starting moments atom by atom, a fixed spin moment or an operation between the spins."
            : bands === "yes" || dos === "yes" || optics.wanted === "yes"
              ? "A phonon calculation ends in a displaced supercell: ask for band structure, densities of states and optical spectra in a calculation of their own."
              : null,
    hubbard:
      hubbard !== "yes"
        ? null
        : spin !== "yes"
          ? "Hubbard U needs a spin-polarized calculation: choose it under Magnetism."
          : fixedMoment.trim() !== "" || spinOperation.trim() !== ""
            ? "Hubbard U is not available yet with a fixed spin moment or an operation between the spins: those parts of the orbital potential are not migrated."
            : hubbardError(shells),
    file: source === "file" && file === null ? "Choose the struct file of the structure." : null,
    structure:
      source === "project" && projects.find((entry) => entry.id === project)?.has_structure !== true
        ? "This project has no structure yet. Import or build one in the structure editor, or choose a struct file."
        : null,
    moments:
      spin === "yes" && moments.trim() !== "" && !/^[udn]+$/.test(moments.trim())
        ? "The starting moments are one letter for each atom: u, d or n."
        : null,
    fixedMoment:
      spin === "yes" && fixedMoment.trim() !== "" && !(/^-?(\d+\.?\d*|\.\d+)$/.test(fixedMoment.trim()) && Math.abs(Number(fixedMoment)) <= 1000)
        ? "The fixed spin moment is a decimal number of Bohr magnetons, such as 2.2 or 0."
        : null,
    spinOperation: spin === "yes" && spinOperation.trim() !== "" ? spinOperationError(spinOperation, moments, fixedMoment) : null,
    bandPath: bands === "yes" ? bandPathError(bandPath) : null,
    bandAtom: bands === "yes" ? integerError(bandAtom, "The atom", 1, 9999) : null,
    dosKpoints: dos === "yes" ? integerError(dosKpoints, "The number of k-points", 1, 1000000) : null,
    opticsKpoints: opticsErrors(optics).kpoints,
    opticsAbove: opticsErrors(optics).above,
    opticsBroadening: opticsErrors(optics).broadening,
    opticsShift: opticsErrors(optics).shift,
    opticsDrude: opticsErrors(optics).drude,
    opticsFiner: opticsErrors(optics).finer,
    kpoints: integerError(kpoints, "The number of k-points", 1, 1000000),
    divisions: divisionsError(divisions, kpoints),
    rkmax: decimalError(rkmax, "RKmax") ?? rkmaxRange,
    broadening: decimalError(broadening, "The broadening") ?? broadeningRange,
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

  /** The settings of the k-mesh as typed; the fields are known to be valid. */
  const meshSettings = (): Pick<CalculationSettings, "kpoints" | "kmesh" | "kmesh_shift"> => {
    const mesh: Pick<CalculationSettings, "kpoints" | "kmesh" | "kmesh_shift"> = {};
    if (kpoints.trim() !== "") mesh.kpoints = Number(kpoints);
    if (divisions.every((text) => text.trim() !== "")) mesh.kmesh = [Number(divisions[0]), Number(divisions[1]), Number(divisions[2])];
    if (kshift === "centre") mesh.kmesh_shift = false;
    return mesh;
  };
  const symmetrySettings = (): Pick<CalculationSettings, "find_symmetry" | "symmetry_tolerance"> => {
    const chosen: Pick<CalculationSettings, "find_symmetry" | "symmetry_tolerance"> = {};
    if (symmetry !== null) chosen.find_symmetry = symmetry !== "given";
    const tolerance = symmetry === null ? undefined : ROUNDED[symmetry];
    if (tolerance !== undefined) chosen.symmetry_tolerance = tolerance;
    return chosen;
  };
  // what the atoms and their automatic radii depend on: radii typed and a check by nn belong to exactly these
  const structureKey = JSON.stringify([project, source, file?.name, file?.size, symmetry, source === "file" ? radii : "set"]);
  const spheresBlocked = spheresError(spheres, structureKey, Number(precision), reduction);
  const spheresRequest = (chosen: Pick<CalculationSettings, "radii" | "nn_factor">): NewCalculation | null => {
    if (project === "" || errors.file !== null || errors.structure !== null) return null;
    const body: NewCalculation = { project_id: project, name: "spheres", settings: { ...symmetrySettings(), ...chosen } };
    if (source === "file" && radii === "set") body.settings = { ...body.settings, set_radii: true };
    if (source === "file" && file !== null) body.struct_file = file.text;
    return body;
  };
  // what the count of k-points depends on: a count shown belongs to exactly these choices
  const meshKey = JSON.stringify([project, source, file?.name, file?.size, symmetry, kpoints, divisions, kshift]);
  const meshNamed = kpoints.trim() !== "" || divisions.every((text) => text.trim() !== "");
  const canCount = meshNamed && errors.kpoints === null && errors.divisions === null && errors.file === null && errors.structure === null && project !== "";
  const count = async () => {
    const key = meshKey;
    const body: NewCalculation = { project_id: project, name: "k-mesh", settings: { ...meshSettings(), ...symmetrySettings() } };
    if (source === "file" && file !== null) body.struct_file = file.text;
    setCounting(true);
    try {
      setPreview({ key, result: await api.kmesh(body), error: null });
    } catch (error) {
      // the engine says why a mesh cannot be made (divisions the lattice does not allow, symmetry not found)
      setPreview({ key, result: null, error: error instanceof ApiError ? error.message : "The k-points could not be counted." });
    } finally {
      setCounting(false);
    }
  };
  const counted = preview !== null && preview.key === meshKey ? preview : null;

  const submit = async (event: SubmitEvent) => {
    event.preventDefault();
    setTouched(true);
    if (invalid || spheresBlocked !== null || project === "") return;
    const settings: CalculationSettings = { precision: Number(precision) as 0 | 1 | 2 | 3, functional };
    Object.assign(settings, meshSettings());
    if (rkmax.trim() !== "") settings.rkmax = rkmax.trim();
    if (broadening.trim() !== "") settings.broadening = broadening.trim();
    if (energyLimit.trim() !== "") settings.energy_limit = energyLimit.trim();
    if (chargeLimit.trim() !== "") settings.charge_limit = chargeLimit.trim();
    if (iterations.trim() !== "") settings.max_iterations = Number(iterations);
    if (spin === "yes") settings.spin_polarized = true;
    if (spin === "yes" && moments.trim() !== "") settings.moments = moments.trim();
    if (spin === "yes" && fixedMoment.trim() !== "") settings.fixed_moment = fixedMoment.trim();
    if (spin === "yes" && spinOperation.trim() !== "") settings.spin_operation = spinOperation.trim();
    if (hubbard === "yes") {
      settings.hubbard = {
        double_counting: doubleCounting,
        shells: shells.map((entry) => {
          const atom = entry.atom.trim();
          const named = /^\d+$/.test(atom) ? { atom: Number(atom) } : { element: atom };
          return { ...named, shell: entry.shell, u_ev: Number(entry.u), j_ev: entry.j.trim() === "" ? 0 : Number(entry.j) };
        }),
      };
    }
    if (bands === "yes") settings.band_structure = true;
    if (bands === "yes" && bandPath.trim() !== "") settings.band_path = bandPath.trim();
    if (bands === "yes" && bandAtom.trim() !== "") {
      settings.band_weight_atom = Number(bandAtom);
      settings.band_weight_part = bandPart;
    }
    if (dos === "yes") settings.density_of_states = true;
    if (dos === "yes" && dosKpoints.trim() !== "") settings.dos_kpoints = Number(dosKpoints);
    Object.assign(settings, opticsSettings(optics));
    if (source === "file" && radii === "set") settings.set_radii = true;
    if (reduction.trim() !== "") settings.radius_reduction = reduction.trim();
    Object.assign(settings, spheresSettings(spheres));
    if (series) {
      settings.volume_optimization = {
        range_percent: Number(volumeRange),
        points: Number(volumePoints),
        order: eosOrder === "3" ? 3 : 2,
        refinements: Number(refinements),
        tolerance_percent: Number(volumeTolerance),
      };
    }
    if (gridding) {
      settings.volume_optimization = { range_percent: Number(volumeRange), points: Number(volumePoints), refinements: Number(refinements), tolerance_percent: Number(volumeTolerance) };
      settings.shape_optimization = { range_percent: Number(shapeRange), points: Number(shapePoints), refinements: Number(refinements), tolerance_percent: Number(shapeTolerance) };
    }
    if (shaping) {
      settings.shape_optimization = {
        range_percent: Number(shapeRange),
        points: Number(shapePoints),
        refinements: Number(refinements),
        tolerance_percent: Number(shapeTolerance),
        ...(shapeRatio === "b/a" ? { ratio: "b/a" as const } : {}),
      };
    }
    if (vibrating) {
      settings.phonons = {
        supercell: [Number(supercell[0]), Number(supercell[1]), Number(supercell[2])],
        displacement_angstrom: Number(displacement),
        q_mesh: [Number(qMesh[0]), Number(qMesh[1]), Number(qMesh[2])],
        max_temperature: Number(highestTemperature),
        ...(Number(cellsAtOnce) > 1 ? { cells_at_once: Number(cellsAtOnce) } : {}),
      };
      if (born === "yes") {
        settings.phonons.born_charges = { k_mesh: [Number(bornMesh[0]), Number(bornMesh[1]), Number(bornMesh[2])] };
        if (dielectricFrom === "calculated") settings.phonons.born_charges.dielectric_calculated = { k_points: Number(dielectricPoints), above_fermi_ry: Number(dielectricAbove) };
        else if (dielectric.trim() !== "") settings.phonons.born_charges.dielectric = dielectric.split(",").map((text) => Number(text.trim()));
      }
      if (raman === "yes") {
        settings.phonons.raman = { k_points: Number(ramanPoints), above_fermi_ry: Number(ramanAbove), ...(ramanFiner.trim() === "" ? {} : { finer: Number(ramanFiner) }) };
      }
    }
    if (relaxing) {
      settings.position_optimization = { method, force_threshold_ev_angstrom: Number(forceLimit), max_steps: Number(geometries), max_displacement_bohr: Number(largestStep) };
      if (fixedAtoms.trim() !== "") settings.position_optimization.fixed_atoms = fixedAtoms.split(",").map((word) => Number(word.trim()));
      if (layerGiven) settings.position_optimization.fixed_layer = [Number(layerLow), Number(layerHigh)];
    }
    Object.assign(settings, symmetrySettings());
    setBusy(true);
    try {
      const request: NewCalculation = { project_id: project, name: name.trim(), settings };
      if (source === "file" && file !== null) request.struct_file = file.text;
      onSubmitted(await api.submitJob(request));
      onClose();
    } catch (error) {
      reportError(error);
      setBusy(false);
    }
  };

  return (
    <Dialog title="New calculation" onClose={onClose} size="lg">
      <form className="stack" onSubmit={(event) => void submit(event)} noValidate>
        {template !== undefined && (
          <p className="notice notice--info">
            The fields are filled with the settings of “{template.name}”{template.file !== null ? " and the struct file it was given" : ""}. Nothing is taken from its results: this is a
            calculation of its own, and every field can be changed.
          </p>
        )}
        <p className="muted">
          A self-consistent calculation without spin polarisation: initialisation as <code>init_lapw</code> of WIEN2k in batch mode, then the SCF
          cycle. It starts from the structure stored in the project or from a WIEN2k struct file.
        </p>
        <SelectField
          label="Project"
          value={project}
          options={projects.map((entry) => ({ value: entry.id, label: entry.name }))}
          onChange={setProject}
          hint="The calculation is listed under this project."
        />
        <SelectField
          label="Structure"
          value={source}
          options={SOURCES}
          onChange={setSource}
          hint={
            source === "project"
              ? "The cell is written with every atom on its own; the sphere radii are set from the neighbour distances (setrmt)."
              : "The file is used as it is, with its lattice type, equivalent atoms and sphere radii, unless chosen otherwise below."
          }
        />
        {source === "project" && shown(errors.structure) !== null && (
          <span className="field__error" role="alert">
            {errors.structure}
          </span>
        )}
        {source === "file" && (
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
        )}
        <TextField label="Name" value={name} onChange={setName} error={shown(errors.name)} required />
        <SelectField
          label="Kind of calculation"
          value={kind}
          options={KINDS}
          onChange={setKind}
          hint="A position optimization moves the atoms along the forces, at fixed cell, until the largest force is below a threshold. A volume optimization runs the cycle at several volumes around the one given, at constant ratios a:b:c, and fits the Birch–Murnaghan equation of state to the total energies (x optimize, run_lapw and eosfit of WIEN2k); the positions stay as given unless the kind with positions is chosen, which optimizes them at every volume before its energy is used. A cell shape optimization does the same for the ratio c/a at constant volume, for hexagonal, rhombohedral and tetragonal lattices, and fits a polynomial to the energies. Phonons: one atom at a time is moved a little in a supercell, the forces on all atoms are calculated, and Phonopy makes the vibrations of the crystal from them."
        />
        {vibrating && (
          <fieldset className="stack">
            <legend>Phonons</legend>
            <p role="status" className={phonopy?.available === false ? "field__error" : "muted"}>
              {phonopy === null
                ? "Looking for Phonopy…"
                : phonopy.available
                  ? `Phonopy ${phonopy.version ?? ""} found (${phonopy.python ?? "python"}${phonopy.versions ? `; spglib ${phonopy.versions.spglib ?? "not found"}, numpy ${phonopy.versions.numpy ?? "not found"}, Python ${phonopy.versions.python ?? "?"}` : ""}). It is a program of its own, not part of WienX: it chooses the displacements and makes the phonons from the forces that WienX calculates.`
                  : (phonopy.message ?? "Phonopy was not found.")}
            </p>
            <div className="grid grid--2">
              <fieldset className="stack">
                <legend>Supercell</legend>
                <div className="triple">
                  {(["Cells along a", "Cells along b", "Cells along c"] as const).map((label, index) => (
                    <TextField
                      key={label}
                      label={label}
                      value={supercell[index] ?? ""}
                      onChange={(value) => {
                        const next: [string, string, string] = [...supercell];
                        next[index] = value;
                        setSupercell(next);
                      }}
                      numeric
                    />
                  ))}
                </div>
                {shown(errors.supercell) !== null && (
                  <p className="field__error" role="alert">
                    {errors.supercell}
                  </p>
                )}
                <div className="chips">
                  {SUPERCELL_PRESETS.map((preset) => (
                    <Button
                      key={preset.label}
                      title={preset.title}
                      onClick={() => {
                        setSupercell(preset.cells);
                      }}
                    >
                      {preset.label}
                    </Button>
                  ))}
                </div>
                <p className="muted">
                  Multiples of the cell the positions of the struct file refer to: the conventional cell (4 primitive cells for a face-centred lattice, 2 for body- and base-centred
                  ones; the rhombohedral cell for lattice R, which needs three equal numbers). Forces between atoms farther apart than the supercell reaches are cut off, so the frequencies have to be tested against a
                  larger one; the time grows roughly with the third power of the number of atoms.
                </p>
              </fieldset>
              <TextField
                label="Displacement"
                value={displacement}
                onChange={setDisplacement}
                error={shown(errors.displacement)}
                unit="Å"
                hint="How far an atom is moved. 0.01 Å is the default of Phonopy: small enough for the harmonic approximation, large enough for forces well above their noise. Which atoms and directions are needed follows from the symmetry."
                numeric
                required
              />
              <fieldset className="stack">
                <legend>q-mesh for density of states and thermal properties</legend>
                <div className="triple">
                  {(["Qx", "Qy", "Qz"] as const).map((label, index) => (
                    <TextField
                      key={label}
                      label={label}
                      value={qMesh[index] ?? ""}
                      onChange={(value) => {
                        const next: [string, string, string] = [...qMesh];
                        next[index] = value;
                        setQMesh(next);
                      }}
                      numeric
                    />
                  ))}
                </div>
                {shown(errors.qMesh) !== null && (
                  <p className="field__error" role="alert">
                    {errors.qMesh}
                  </p>
                )}
                <p className="muted">Wave vectors of the primitive cell at which Phonopy interpolates the frequencies; this costs seconds, not calculations.</p>
              </fieldset>
              <TextField
                label="Highest temperature"
                value={highestTemperature}
                onChange={setHighestTemperature}
                error={shown(errors.highestTemperature)}
                unit="K"
                hint="Free energy, entropy and heat capacity are given from 0 K to this temperature in steps of 10 K, in the harmonic approximation."
                numeric
                required
              />
              <TextField
                label="Displaced cells at the same time"
                value={cellsAtOnce}
                onChange={setCellsAtOnce}
                error={shown(errors.cellsAtOnce)}
                hint="1: one displaced cell after the other. More: so many at the same time, each in a directory of its own with its part of the threads of the calculation, and the memory of so many cycles. The forces and frequencies do not depend on it. It pays when a cell has fewer k-points than the calculation has threads. It holds for the supercells and for the displaced unit cells of Born charges and Raman activities."
                numeric
                required
              />
              <SelectField
                label="Born effective charges"
                value={born}
                options={BORN}
                onChange={setBorn}
                hint="For an insulator whose atoms carry charge: how much the polarization changes when an atom moves. They are calculated from Berry phases (the method of BerryPI) in the cell of the struct file with every independent atom moved forth and back, which adds displaced cells to the calculation. With them the infrared intensities of the modes at the zone centre are given. A metal has no polarization: the calculation stops if the occupied bands are not separated from the empty ones."
              />
              {born === "yes" && (
                <fieldset className="stack">
                  <legend>k-mesh of the Berry phases</legend>
                  <div className="triple">
                    {(["K1", "K2", "K3"] as const).map((label, index) => (
                      <TextField
                        key={label}
                        label={label}
                        value={bornMesh[index] ?? ""}
                        onChange={(value) => {
                          const next: [string, string, string] = [...bornMesh];
                          next[index] = value;
                          setBornMesh(next);
                        }}
                        numeric
                      />
                    ))}
                  </div>
                  {shown(errors.bornMesh) !== null && (
                    <p className="field__error" role="alert">
                      {errors.bornMesh}
                    </p>
                  )}
                  <p className="muted">
                    Points along the three reciprocal vectors of the cell the positions refer to, over the whole zone and without symmetry: the states of all of them are calculated
                    once for every displaced cell. The charges have to be tested against a denser mesh; 4 to 8 points along an axis of 5 Å are usual.
                  </p>
                </fieldset>
              )}
              {born === "yes" && (
                <SelectField
                  label="Dielectric tensor of the electrons"
                  value={dielectricFrom}
                  options={DIELECTRIC}
                  onChange={setDielectricFrom}
                  hint="With it Phonopy splits the longitudinal from the transverse optical modes (LO–TO). Calculated: one more calculation of the unit cell, then the momentum matrix elements between full and empty bands on a dense k-mesh give the tensor of independent particles in the bands of the functional. That leaves out local fields and excitons, and the gap is the one of the bands, which is usually too small: the tensor comes out larger than the measured one, often by 10 to 20 %."
                />
              )}
              {born === "yes" && dielectricFrom === "given" && (
                <TextField
                  label="Dielectric constant of the electrons (ε∞)"
                  value={dielectric}
                  onChange={setDielectric}
                  error={shown(errors.dielectric)}
                  hint="Nothing is assumed: give a measured or calculated value, one number for a cubic crystal, the three of the diagonal (x, y, z) or the nine of the tensor, separated by commas. Empty: the charges are calculated and reported, and the frequencies stay without the splitting."
                />
              )}
              {born === "yes" && dielectricFrom === "calculated" && (
                <TextField
                  label="k-points of the dielectric tensor"
                  value={dielectricPoints}
                  onChange={setDielectricPoints}
                  error={shown(errors.dielectricPoints)}
                  hint="In the whole Brillouin zone of the unit cell, as for kgen. The tensor converges slowly with them, the more slowly the smaller the gap: test it against a denser mesh. Several thousand are usual for a cell of two atoms."
                  numeric
                  required
                />
              )}
              {born === "yes" && dielectricFrom === "calculated" && (
                <TextField
                  label="States of the dielectric tensor up to"
                  value={dielectricAbove}
                  onChange={setDielectricAbove}
                  error={shown(errors.dielectricAbove)}
                  unit="Ry above the Fermi energy"
                  hint="Transitions to all empty bands below this limit are summed. The result reports how many electrons their sum rule counts."
                  numeric
                  required
                />
              )}
              <SelectField
                label="Raman activities"
                value={raman}
                options={RAMAN}
                onChange={setRaman}
                hint="For an insulator: how strongly each mode at the zone centre scatters light far from resonance. The dielectric tensor of the electrons is calculated in the cell of the struct file with every independent atom moved forth and back (the same displaced cells as for the Born effective charges) and differentiated by the displacement. Independent particles in the bands of the functional, no local fields; for the longitudinal modes of a polar crystal the part of their electric field is missing. A metal is refused."
              />
              {raman === "yes" && (
                <TextField
                  label="k-points of the Raman activities"
                  value={ramanPoints}
                  onChange={setRamanPoints}
                  error={shown(errors.ramanPoints)}
                  hint="In the whole Brillouin zone of the unit cell, 10 to 1000000, for the dielectric tensor of every displaced cell. Nothing is assumed: the derivative converges much more slowly than the tensor itself (silicon is three times too large with 1000 k-points of its cell of two atoms), so use the finer mesh below and test against more k-points."
                  numeric
                  required
                />
              )}
              {raman === "yes" && (
                <TextField
                  label="States of the Raman activities up to"
                  value={ramanAbove}
                  onChange={setRamanAbove}
                  error={shown(errors.ramanAbove)}
                  unit="Ry above the Fermi energy"
                  hint="Transitions to all empty bands below this limit are summed."
                  numeric
                  required
                />
              )}
              {raman === "yes" && (
                <TextField
                  label="Finer mesh of the Raman activities"
                  value={ramanFiner}
                  onChange={setRamanFiner}
                  error={shown(errors.ramanFiner)}
                  hint="A whole number from 2 to 15, or empty. A number M: the transitions are summed on a mesh M times finer along each reciprocal vector, with the bands and matrix elements between the k-points from k·p. This is the affordable way to a converged derivative."
                  numeric
                />
              )}
              <TextField
                label="Reduction of the sphere radii"
                value={reduction}
                onChange={setReduction}
                error={shown(errors.reduction)}
                unit="%"
                hint="Empty: the radii as they are. The spheres stay the same in all displaced cells, and a displaced atom must not push its sphere into a neighbour's: with touching spheres the engine refuses the displaced cell. The radii are then set as setrmt does, this much below touching spheres (init_lapw -red); 1 to 3 % is enough for displacements of 0.01 Å."
                numeric
              />
            </div>
            {shown(errors.phonons) !== null && (
              <p className="field__error" role="alert">
                {errors.phonons}
              </p>
            )}
            <p className="muted">
              Start from optimized positions (and volume): forces that are left in the structure show up as wrong or imaginary frequencies. Every displaced cell is initialised with
              the choices below (its k-mesh thinned by the number of cells, so give the mesh of the unit cell) and converged with forces; with an energy convergence looser than
              0.00001 Ry the forces are too noisy. Calculated are frequencies and what follows from them; the modes at the zone centre are marked as allowed by symmetry or not.
              Infrared intensities come only with the Born effective charges chosen above, and the LO–TO splitting of a polar crystal needs the dielectric constant of the electrons
              as well, given or calculated. Raman activities come only if they are chosen above.
            </p>
          </fieldset>
        )}
        {relaxing && (
          <fieldset className="stack">
            <legend>Position optimization</legend>
            <div className="grid grid--2">
              <SelectField
                label="Method"
                value={method}
                options={METHODS}
                onChange={setMethod}
                hint="All three use only the forces of the geometries calculated so far and start with a careful step along the forces."
              />
              <TextField
                label="Force threshold"
                value={forceLimit}
                onChange={setForceLimit}
                error={shown(errors.forceLimit)}
                unit="eV/Å"
                hint="The positions count as optimized when the largest force on an atom that may move is below this. 0.05 eV/Å (about 2 mRy/bohr) suits most purposes; phonons need 0.005 or below. This test is separate from the energy and charge convergence of the cycles below."
                numeric
                required
              />
              <TextField
                label="Largest number of geometries"
                value={geometries}
                onChange={setGeometries}
                error={shown(errors.geometries)}
                hint="Each geometry is a whole cycle from a new starting density. The calculation ends as not converged when they are used up, and can be continued."
                numeric
                required
              />
              <TextField
                label="Largest step of an atom"
                value={largestStep}
                onChange={setLargestStep}
                error={shown(errors.largestStep)}
                unit="bohr"
                hint="No atom moves farther than this from one geometry to the next. A step that would let spheres overlap is shortened; spheres that nearly touch leave the atoms little room (see the reduction of the sphere radii)."
                numeric
                required
              />
              <TextField
                label="Atoms held in place"
                value={fixedAtoms}
                onChange={setFixedAtoms}
                error={shown(errors.fixedAtoms)}
                hint="Empty: every atom may move as far as its site symmetry allows. Numbers of inequivalent atoms, counted from 1 in the order of the struct file the calculation works on, such as 1,3. With the symmetry search that order is the one of its result."
              />
              <fieldset className="stack">
                <legend>Layer held in place</legend>
                <div className="triple">
                  <TextField label="From z" value={layerLow} onChange={setLayerLow} numeric />
                  <TextField label="To z" value={layerHigh} onChange={setLayerHigh} numeric />
                </div>
                {shown(errors.layer) !== null && (
                  <p className="field__error" role="alert">
                    {errors.layer}
                  </p>
                )}
                <p className="muted">Empty: none. Every atom whose coordinate z in the cell (0 to 1) lies between the two is held, such as the bottom layers of a slab: 0 to 0.25.</p>
              </fieldset>
            </div>
            {!series && !shaping && !gridding && (
              <TextField
                label="Reduction of the sphere radii"
                value={reduction}
                onChange={setReduction}
                error={shown(errors.reduction)}
                unit="%"
                hint="Empty: the radii as they are. The spheres stay the same in all geometries; with touching spheres the atoms cannot approach each other. The radii are then set as setrmt does, this much below touching spheres (init_lapw -red); 3 to 5 % is usual for an optimization."
                numeric
              />
            )}
            {shown(errors.relaxing) !== null && (
              <p className="field__error" role="alert">
                {errors.relaxing}
              </p>
            )}
            <p className="muted">
              The symmetry of the structure is kept: atoms on sites without a free coordinate do not move, and equivalent atoms move together. Each cycle first converges energy and
              charge, then calculates the total forces; only those are compared with the threshold. Not available with spin-orbit coupling.
            </p>
          </fieldset>
        )}
        {series && (
          <fieldset className="stack">
            <legend>Volume optimization</legend>
            <div className="grid grid--2">
              <TextField
                label="Range of the volume"
                value={volumeRange}
                onChange={setVolumeRange}
                error={shown(errors.volumeRange)}
                unit="± %"
                hint="The volumes are spread evenly from this much below the volume given to as much above."
                numeric
                required
              />
              <TextField
                label="Number of volumes"
                value={volumePoints}
                onChange={setVolumePoints}
                error={shown(errors.volumePoints)}
                hint="Each is a whole cycle from a new starting density. At least 4 for the third order, 3 for the second."
                numeric
                required
              />
              <SelectField label="Birch–Murnaghan form" value={eosOrder} options={EOS_ORDERS} onChange={setEosOrder} />
              <TextField
                label="Refinement runs at the fitted minimum"
                value={refinements}
                onChange={setRefinements}
                error={shown(errors.refinements)}
                hint="After the series the volume of the fitted minimum is calculated too and the fit repeated, at most this many times. With 0 the calculation is left at the last volume of the series."
                numeric
                required
              />
              <TextField
                label="Tolerance of the volume"
                value={volumeTolerance}
                onChange={setVolumeTolerance}
                error={shown(errors.volumeTolerance)}
                unit="%"
                hint="The minimum counts as found when it lies within this of the volume calculated last."
                numeric
                required
              />
              <TextField
                label="Reduction of the sphere radii"
                value={reduction}
                onChange={setReduction}
                error={shown(errors.reduction)}
                unit="%"
                hint="Empty: the radii as they are. The spheres stay the same at all volumes and must not overlap at the smallest one, or the engine refuses the series: a volume 10 % smaller shortens every distance by 3.5 %. The radii are then set as setrmt does, this much below touching spheres (init_lapw -red)."
                numeric
              />
            </div>
            {shown(errors.series) !== null && (
              <p className="field__error" role="alert">
                {errors.series}
              </p>
            )}
            <p className="muted">
              Energies of different volumes are compared, so the cycles need a tight energy convergence (0.00001 Ry or below); k-mesh, RKmax and the other choices below hold for
              every volume. A band structure or densities of states asked for below are made at the volume calculated last.
            </p>
          </fieldset>
        )}
        {gridding && (
          <fieldset className="stack">
            <legend>Volume and cell shape optimization</legend>
            <div className="grid grid--2">
              <TextField
                label="Range of the volume"
                value={volumeRange}
                onChange={setVolumeRange}
                error={shown(errors.volumeRange)}
                unit="± %"
                hint="The volumes are spread evenly from this much below the volume given to as much above. The fitted surface is harmonic, so a narrow range around the minimum (a few per cent) serves best."
                numeric
                required
              />
              <TextField
                label="Number of volumes"
                value={volumePoints}
                onChange={setVolumePoints}
                error={shown(errors.volumePoints)}
                hint="3 to 9. Every volume is calculated at every ratio."
                numeric
                required
              />
              <TextField
                label="Range of c/a"
                value={shapeRange}
                onChange={setShapeRange}
                error={shown(errors.shapeRange)}
                unit="± %"
                hint="The ratios are spread evenly from this much below c/a of the structure given to as much above; a and b stay equal."
                numeric
                required
              />
              <TextField
                label="Number of ratios"
                value={shapePoints}
                onChange={setShapePoints}
                error={shown(errors.shapePoints)}
                hint="3 to 9."
                numeric
                required
              />
              <TextField
                label="Refinement runs at the fitted minimum"
                value={refinements}
                onChange={setRefinements}
                error={shown(errors.refinements)}
                hint="After the grid the volume and ratio of the fitted minimum are calculated too and the fit repeated, at most this many times. With 0 the calculation is left at the last point of the grid."
                numeric
                required
              />
              <TextField
                label="Tolerance of the volume"
                value={volumeTolerance}
                onChange={setVolumeTolerance}
                error={shown(errors.volumeTolerance)}
                unit="%"
                hint="The minimum counts as found when it lies within this of the volume calculated last, and within the tolerance of c/a of its ratio."
                numeric
                required
              />
              <TextField
                label="Tolerance of c/a"
                value={shapeTolerance}
                onChange={setShapeTolerance}
                error={shown(errors.shapeTolerance)}
                unit="%"
                hint="See the tolerance of the volume."
                numeric
                required
              />
              <TextField
                label="Reduction of the sphere radii"
                value={reduction}
                onChange={setReduction}
                error={shown(errors.reduction)}
                unit="%"
                hint="Empty: the radii as they are. The spheres stay the same at all points and must not overlap at the smallest volume at either end of the ratios, or the engine refuses the grid. The radii are then set as setrmt does, this much below touching spheres (init_lapw -red)."
                numeric
              />
            </div>
            {shown(errors.series) !== null && (
              <p className="field__error" role="alert">
                {errors.series}
              </p>
            )}
            <p className="muted">
              {gridPoints !== null ? `${gridPoints} ${relaxing ? "optimizations of the positions" : "whole cycles"}, each from a new starting density, before the refinements. ` : ""}
              For hexagonal, rhombohedral and tetragonal lattices; the engine refuses others after the initialisation. The energies are fitted with the harmonic surface of
              parabolfit_lapw (six parameters in a and c), which gives the volume and c/a of the minimum but no bulk modulus. The cycles need a tight energy convergence (0.000001
              Ry), a dense k-mesh, and a plane-wave limit RKmax large enough that the number of plane waves does not jump between the points: with the limit the initialisation
              chooses for small spheres the energies can carry steps of a mRy (wurtzite ZnO: RKmax 6.26 gave differences of 6e-4 Ry from the surface, RKmax 8 gave 3e-6). The
              page of the calculation shows these differences.
              {relaxing
                ? " The positions are optimized at every point, each time from those given; the energy fitted is that of the optimized positions, so the force threshold has to be tight enough for energy differences of a tenth of a mRy."
                : " The positions of the atoms stay as given, in the coordinates of the cell; the kind with positions optimizes them at every point."}
            </p>
          </fieldset>
        )}
        {shaping && (
          <fieldset className="stack">
            <legend>Cell shape optimization</legend>
            <div className="grid grid--2">
              <SelectField
                label="Ratio varied"
                value={shapeRatio}
                options={SHAPE_RATIOS}
                onChange={setShapeRatio}
                hint="c/a: with b = a for hexagonal, rhombohedral and tetragonal lattices; at the b/a given where a and b differ (orthorhombic and lower). b/a: at the c/a given, where a and b differ."
              />
              <TextField
                label={`Range of ${shapeRatio}`}
                value={shapeRange}
                onChange={setShapeRange}
                error={shown(errors.shapeRange)}
                unit="± %"
                hint={`The ratios are spread evenly from this much below ${shapeRatio} of the structure given to as much above; the volume stays the same, and so does ${shapeRatio === "b/a" ? "c/a" : "b/a (a = b stays a = b)"}.`}
                numeric
                required
              />
              <TextField
                label="Number of ratios"
                value={shapePoints}
                onChange={setShapePoints}
                error={shown(errors.shapePoints)}
                hint="Each is a whole cycle from a new starting density. At least 3; the fitted polynomial has the degree 4, or the number of ratios less one if that is smaller, so differences between curve and energies show only from 6 ratios on."
                numeric
                required
              />
              <TextField
                label="Refinement runs at the fitted minimum"
                value={refinements}
                onChange={setRefinements}
                error={shown(errors.refinements)}
                hint="After the series the ratio of the fitted minimum is calculated too and the fit repeated, at most this many times. With 0 the calculation is left at the last ratio of the series."
                numeric
                required
              />
              <TextField
                label={`Tolerance of ${shapeRatio}`}
                value={shapeTolerance}
                onChange={setShapeTolerance}
                error={shown(errors.shapeTolerance)}
                unit="%"
                hint="The minimum counts as found when it lies within this of the ratio calculated last."
                numeric
                required
              />
              <TextField
                label="Reduction of the sphere radii"
                value={reduction}
                onChange={setReduction}
                error={shown(errors.reduction)}
                unit="%"
                hint="Empty: the radii as they are. The spheres stay the same at all ratios and must not overlap at either end of the range, or the engine refuses the series. The radii are then set as setrmt does, this much below touching spheres (init_lapw -red)."
                numeric
              />
            </div>
            {shown(errors.series) !== null && (
              <p className="field__error" role="alert">
                {errors.series}
              </p>
            )}
            <p className="muted">
              The engine tests after the initialisation whether the lattice has this ratio to vary and refuses the series if not: a cubic cell, b/a where a = b, or two lattice
              parameters that are equal and would differ afterwards. The energy differences between ratios are small (tenths of a
              mRy), so the cycles need a tight energy convergence (0.000001 Ry) and a dense k-mesh, which is that of the ratio given for all of them. The volume is not optimized
              here: optimize it first or afterwards, from the result.
            </p>
          </fieldset>
        )}
        <SpheresSection choice={spheres} onChange={setSpheres} structureKey={structureKey} request={spheresRequest} precision={Number(precision)} error={touched ? spheresBlocked : null} />
        <div className="grid grid--2">
          <SelectField
            label="Symmetry"
            value={symmetry ?? (source === "project" ? "find" : "given")}
            options={SYMMETRY}
            onChange={setSymmetry}
            hint="Finding it gives the conventional cell with its lattice type, as sgroup of WIEN2k does; it needs positions and cell parameters exact to 0.00001. For rounded positions (0.3333 for 1/3) the atoms are first moved onto their sites, which WIEN2k does not do."
          />
          {source === "file" && (
            <SelectField
              label="Sphere radii"
              value={radii}
              options={RADII}
              onChange={setRadii}
              hint="Setting them gives all atoms of an element the same radius, as setrmt_lapw of WIEN2k does."
            />
          )}
          <SelectField
            label="Precision of the initialisation"
            value={precision}
            options={PRECISIONS}
            onChange={setPrecision}
            hint="Sets RKmax, the k-mesh and the Fourier cut-offs unless given below. At 2 and 3 also high-derivative local orbitals; spheres above 2.35 bohr are set to 2.35, and core states that leak out of their sphere are treated as valence states."
          />
          <SelectField label="Exchange-correlation functional" value={functional} options={FUNCTIONALS} onChange={setFunctional} />
          <SelectField
            label="Magnetism"
            value={spin}
            options={SPIN}
            onChange={setSpin}
            hint="Spin-polarized: every atom starts with the moment of its free atom, all in the same direction, as init_lapw -sp of WIEN2k does. Takes about twice the time."
          />
          {spin === "yes" && (
            <TextField
              label="Starting moments"
              value={moments}
              onChange={setMoments}
              error={shown(errors.moments)}
              hint="Empty: all up. For an antiferromagnetic start one letter for each inequivalent atom in the order of the struct file: u (up), d (down), n (none), such as ud. Atoms that are to differ must be different atoms of the structure; with the symmetry search the order is that of its result, and a wrong count ends the calculation with the list of atoms."
            />
          )}
          {spin === "yes" && (
            <TextField
              label="Fixed spin moment"
              value={fixedMoment}
              onChange={setFixedMoment}
              error={shown(errors.fixedMoment)}
              unit="μB"
              hint="Empty: the moment is found by the cycle. A number: the spin moment of the whole cell is kept at this value in every iteration (runfsm_lapw -m of WIEN2k); each spin then has a Fermi energy of its own, and the total energy is that of this moment."
              numeric
            />
          )}
          {spin === "yes" && (
            <TextField
              label="Operation between the spins"
              value={spinOperation}
              onChange={setSpinOperation}
              error={shown(errors.spinOperation)}
              hint="Empty: both spins are calculated. For an antiferromagnet whose spin down is the image of spin up, only spin up is calculated (afminput and runafm_lapw of WIEN2k), in about half the time. The word auto: the program looks for the symmetry operation that turns every atom into an atom with the opposite starting moment, and ends the calculation with a message if there is none. Or the operation itself, in the coordinates of the struct file: a translation such as 0.5,0.5,0.5, or three rows of rotation and translation such as 0 -1 0 0.5; 1 0 0 0.5; 0 0 1 0.5."
            />
          )}
          <SelectField label="Hubbard U (LDA+U)" value={hubbard} options={HUBBARD} onChange={setHubbard} hint="An orbital potential on correlated shells (LDA+U, runsp_lapw -orb of WIEN2k): in every iteration it is made from the density matrix of the shell and added to the Hamiltonian, and its energy to the total energy. It needs a spin-polarized calculation. U and J depend on the material, the shell, the sphere radius and the double counting: none is proposed here; take them from the literature for the compound or from a constrained calculation, and report them with the result." />
          {hubbard === "yes" && (
            <fieldset className="stack">
              <legend>Shells with Hubbard U</legend>
              <SelectField
                label="Double counting"
                value={doubleCounting}
                options={DOUBLE_COUNTING}
                onChange={setDoubleCounting}
                hint="How the part of the interaction that the functional already contains is taken off. Fully localized limit: for shells with nearly whole occupations, as in insulating oxides. Around the mean field: for weakly correlated metals. Mean field Hubbard: as around the mean field, with the mean occupation of both spins together (Anisimov and others, 1991). The energies of different choices cannot be compared."
              />
              {shells.map((entry, index) => {
                const change = (patch: Partial<HubbardRow>) => {
                  setShells(shells.map((other, at) => (at === index ? { ...other, ...patch } : other)));
                };
                return (
                  <div className="hubbard-row" key={index} role="group" aria-label={`Hubbard shell ${index + 1}`}>
                    <TextField label={`Atom ${index + 1}`} value={entry.atom} onChange={(atom) => { change({ atom }); }} title="An element, such as Ni: every atom of it. Or the number of one inequivalent atom, from 1 in the order of the struct file the calculation works on." />
                    <SelectField label={`Shell ${index + 1}`} value={entry.shell} options={SHELLS} onChange={(shell) => { change({ shell }); }} />
                    <TextField label={`U ${index + 1}`} value={entry.u} onChange={(u) => { change({ u }); }} unit="eV" numeric />
                    <TextField label={`J ${index + 1}`} value={entry.j} onChange={(j) => { change({ j }); }} unit="eV" numeric />
                    <Button
                      icon={<Trash2 size={15} aria-hidden />}
                      aria-label={`Remove shell ${index + 1}`}
                      title="Remove this shell"
                      disabled={shells.length === 1}
                      onClick={() => {
                        setShells(shells.filter((_, at) => at !== index));
                      }}
                    />
                  </div>
                );
              })}
              <div className="row">
                <Button
                  icon={<Plus size={15} aria-hidden />}
                  onClick={() => {
                    setShells([...shells, { atom: "", shell: "d", u: "", j: "" }]);
                  }}
                >
                  Add a shell
                </Button>
              </div>
              <p className="muted">
                Atom: an element (every inequivalent atom of it) or the number of one inequivalent atom. The shells are d and f: for others WIEN2k has no interaction. U and J in eV; J empty is 0, and the potential is then that of U alone (an effective U). With J above 0 the
                whole interaction with its Slater integrals is used.
              </p>
            </fieldset>
          )}
          {shown(errors.hubbard) !== null && (
            <p className="field__error" role="alert">
              {errors.hubbard}
            </p>
          )}
          <TextField
            label="k-points in the whole Brillouin zone"
            value={kpoints}
            onChange={setKpoints}
            error={shown(errors.kpoints)}
            hint="Empty: chosen from the precision, or given by Kx, Ky, Kz below."
            numeric
          />
          <fieldset className="stack">
            <legend>k-mesh by divisions</legend>
            <div className="triple">
              {(["Kx", "Ky", "Kz"] as const).map((label, index) => (
                <TextField
                  key={label}
                  label={label}
                  value={divisions[index] ?? ""}
                  onChange={(value) => {
                    const next: [string, string, string] = [...divisions];
                    next[index] = value;
                    setDivisions(next);
                  }}
                  numeric
                />
              ))}
            </div>
            {shown(errors.divisions) !== null && (
              <p className="field__error" role="alert">
                {errors.divisions}
              </p>
            )}
            <div className="chips">
              {MESH_PRESETS.map((preset) => (
                <Button
                  key={preset.label}
                  title={preset.title}
                  onClick={() => {
                    setDivisions(preset.divisions);
                    setKpoints("");
                  }}
                >
                  {preset.label}
                </Button>
              ))}
            </div>
            <p className="muted">
              Divisions along the three reciprocal lattice vectors of the cell the calculation runs in (the cell after the symmetry search), as kgen of WIEN2k
              takes them; all three empty: the number of k-points above or the precision decides. The presets are starting values for a vacuum along c (2D), a
              chain along c (1D) or no periodicity; the mesh has to be tested for convergence. The lattice may demand equal divisions along equivalent
              directions; the count below says so.
            </p>
            <SelectField
              label="Position of the mesh"
              value={kshift}
              options={MESH_POSITIONS}
              onChange={setKshift}
              hint="Shifted meshes need fewer k-points for the same accuracy; a mesh that contains Γ is needed when Γ itself matters. kgen ignores the shift where the symmetry does not allow it."
            />
            <div className="row">
              <Button busy={counting} disabled={!canCount} onClick={() => void count()} title={meshNamed ? undefined : "Give Kx, Ky, Kz or a number of k-points first"}>
                Count k-points
              </Button>
              <span role="status">
                {counted?.result != null &&
                  `${counted.result.divisions.join(" × ")} = ${counted.result.points} k-points in the whole Brillouin zone, ${counted.result.irreducible} in the irreducible wedge (${counted.result.shifted ? "shifted" : counted.result.shift_allowed ? "contains Γ" : "contains Γ: the symmetry allows no shift"}; lattice ${counted.result.lattice}, ${counted.result.atoms} atom${counted.result.atoms === 1 ? "" : "s"} in the cell).`}
              </span>
            </div>
            {counted?.error != null && (
              <p className="field__error" role="alert">
                {counted.error}
              </p>
            )}
          </fieldset>
          <TextField label="RKmax" value={rkmax} onChange={setRkmax} error={shown(errors.rkmax)} hint="Empty: chosen from the smallest sphere." numeric />
          <TextField
            label="Broadening"
            value={broadening}
            onChange={setBroadening}
            error={shown(errors.broadening)}
            hint="Empty: tetrahedron method. A Fermi function of this width, for metals with few k-points and for slabs."
            unit="Ry"
            numeric
          />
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
          <SelectField
            label="Band structure"
            value={bands}
            options={BANDS}
            onChange={setBands}
            hint="Eigenvalues along a path through the Brillouin zone with the converged potential (lapw1 on the path, spaghetti), about 100 k-points."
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
            options={BANDS}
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
