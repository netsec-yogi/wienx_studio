import { Download } from "lucide-react";
import { useCallback, useState } from "react";
import { Button } from "../../components/ui/Button";
import { SelectField, TextField } from "../../components/ui/Field";
import { Facts } from "../../components/ui/Panel";
import { ErrorState, LoadingState } from "../../components/ui/States";
import { downloadText, fileStem } from "../../lib/download";
import { columnsCsv, dispersionCsv, inUnit, type FrequencyUnit } from "../../lib/jobs";
import { useAsyncData } from "../../lib/useAsyncData";
import { api, ApiError } from "../../services/api";
import type { JobDetail, PhononResult, VibrationalSpectraRequest } from "../../types/api";
import { energyTicks } from "./BandPlot";

const WIDTH = 600;
const HEIGHT = 320;
const SMALL = 200;

const UNITS = [
  { value: "THz", label: "THz" },
  { value: "cm-1", label: "cm⁻¹" },
  { value: "meV", label: "meV" },
] as const;

const unitName = (unit: FrequencyUnit) => (unit === "cm-1" ? "cm⁻¹" : unit);

/** The name of a corner as it is printed: Γ for GAMMA. */
export function cornerName(label: string): string {
  return label
    .split("|")
    .map((name) => (name.toUpperCase() === "GAMMA" ? "Γ" : name))
    .join(" | ");
}

/** One SVG path for a branch: a new stroke begins where the path jumps (two points at the same distance). */
export function branchLine(distances: readonly number[], values: readonly number[], x: (distance: number) => number, y: (value: number) => number): string {
  return values
    .map((value, index) => {
      const here = distances[index] ?? 0;
      const jump = index > 0 && here === distances[index - 1];
      return `${index === 0 || jump ? "M" : "L"}${x(here).toFixed(1)},${y(value).toFixed(1)}`;
    })
    .join("");
}

function Dispersion({ result, unit }: { result: PhononResult; unit: FrequencyUnit }) {
  const dispersion = result.dispersion;
  if (dispersion === null || dispersion.distances.length < 2) return <p className="muted">The lattice has no usual path, so no dispersion was made; the density of states below covers the whole zone.</p>;
  const end = dispersion.distances.at(-1) ?? 1;
  const all = dispersion.branches.flat().map((value) => inUnit(value, unit));
  const low = Math.min(0, ...all);
  const high = Math.max(...all) * 1.05 || 1;
  const bottom = low < 0 ? low * 1.1 : 0;
  const x = (distance: number) => (distance / end) * WIDTH;
  const y = (value: number) => ((high - value) / (high - bottom)) * HEIGHT;
  const ticks = energyTicks(bottom, high);
  return (
    <figure className="chart">
      <div className="bands">
        <div className="bands__axis" style={{ height: HEIGHT }} aria-hidden>
          {ticks.map((tick) => (
            <span key={tick} className="bands__energy num" style={{ top: `${(((high - tick) / (high - bottom)) * 100).toFixed(2)}%` }}>
              {tick}
            </span>
          ))}
        </div>
        <div className="chart__plot" style={{ height: HEIGHT }}>
          <svg
            viewBox={`0 0 ${WIDTH} ${HEIGHT}`}
            preserveAspectRatio="none"
            role="img"
            aria-label={`Phonon dispersion: ${dispersion.branches.length} branches along the path, frequencies in ${unitName(unit)}`}
          >
            {ticks.map((tick) => (
              <line key={tick} className="chart__grid" x1={0} x2={WIDTH} y1={y(tick)} y2={y(tick)} />
            ))}
            {dispersion.ticks.map((tick, index) => (
              <line key={index} className="chart__grid bands__corner" x1={x(tick.distance)} x2={x(tick.distance)} y1={0} y2={HEIGHT} />
            ))}
            {dispersion.branches.map((branch, index) => (
              <path
                key={index}
                className="chart__line bands__band chart__line--primary"
                d={branchLine(
                  dispersion.distances,
                  branch.map((value) => inUnit(value, unit)),
                  x,
                  y,
                )}
              />
            ))}
            {bottom < 0 && <line className="bands__fermi" x1={0} x2={WIDTH} y1={y(0)} y2={y(0)} />}
          </svg>
        </div>
        <div className="bands__corners" aria-hidden>
          {dispersion.ticks.map((tick, index) => (
            <span key={index} className="bands__label" style={{ left: `${((tick.distance / end) * 100).toFixed(2)}%` }}>
              {cornerName(tick.label)}
            </span>
          ))}
        </div>
      </div>
      <figcaption className="chart__caption">
        <span className="muted">
          {dispersion.branches.length} branches at {dispersion.distances.length} points of the usual path of the lattice ({dispersion.ticks.map((tick) => cornerName(tick.label)).join(" – ")}
          ), in {unitName(unit)}, in the order of their frequency at every point. Interpolated by Phonopy from the force constants of the {result.supercell.join(" × ")} supercell:
          exact only at wave vectors that fit into it.{bottom < 0 ? " Frequencies below the thin line are imaginary (drawn as negative)." : ""}
        </span>
      </figcaption>
    </figure>
  );
}

/** A curve over an axis, both with ticks: density of states and thermal properties. */
function Curve({ xs, ys, label, xName, yName }: { xs: readonly number[]; ys: readonly number[]; label: string; xName: string; yName: string }) {
  if (xs.length < 2) return null;
  const [low, high] = [xs[0] ?? 0, xs.at(-1) ?? 1];
  const top = Math.max(...ys, 0) * 1.05 || 1;
  const bottom = Math.min(...ys, 0) * 1.05;
  const x = (value: number) => ((value - low) / (high - low)) * WIDTH;
  const y = (value: number) => ((top - value) / (top - bottom)) * SMALL;
  const vertical = energyTicks(bottom, top);
  const horizontal = energyTicks(low, high);
  return (
    <figure className="chart">
      <div className="bands">
        <div className="bands__axis" style={{ height: SMALL }} aria-hidden>
          {vertical.map((tick) => (
            <span key={tick} className="bands__energy num" style={{ top: `${(((top - tick) / (top - bottom)) * 100).toFixed(2)}%` }}>
              {tick}
            </span>
          ))}
        </div>
        <div className="chart__plot" style={{ height: SMALL }}>
          <svg viewBox={`0 0 ${WIDTH} ${SMALL}`} preserveAspectRatio="none" role="img" aria-label={label}>
            {vertical.map((tick) => (
              <line key={tick} className="chart__grid" x1={0} x2={WIDTH} y1={y(tick)} y2={y(tick)} />
            ))}
            {horizontal.map((tick) => (
              <line key={tick} className="chart__grid" x1={x(tick)} x2={x(tick)} y1={0} y2={SMALL} />
            ))}
            <path className="chart__line bands__band chart__line--primary" d={xs.map((value, index) => `${index === 0 ? "M" : "L"}${x(value).toFixed(1)},${y(ys[index] ?? 0).toFixed(1)}`).join("")} />
          </svg>
        </div>
        <div className="bands__corners" aria-hidden>
          {horizontal.map((tick) => (
            <span key={tick} className="bands__label num" style={{ left: `${(((tick - low) / (high - low)) * 100).toFixed(2)}%` }}>
              {tick}
            </span>
          ))}
        </div>
      </div>
      <figcaption className="chart__caption">
        <span className="muted">
          {yName} against {xName}.
        </span>
      </figcaption>
    </figure>
  );
}

const THERMAL = [
  { value: "heat_capacity", label: "Heat capacity at constant volume" },
  { value: "entropy", label: "Entropy" },
  { value: "free_energy", label: "Helmholtz free energy" },
] as const;

function allowed(value: boolean | null): string {
  return value === null ? "not determined" : value ? "allowed" : "–";
}

/** A number typed into a field, if it is one within the limits. */
function typed(text: string, low: number, high: number): number | null {
  const value = Number(text.trim());
  return /^\d+(\.\d+)?$/.test(text.trim()) && value >= low && value <= high ? value : null;
}

/**
 * The infrared and the Raman spectrum, drawn by the engine from the lines: every line a Lorentzian of the width given here.
 * The width is entered in cm⁻¹, as spectra are measured; the engine is asked in THz.
 */
function Spectra({ jobId, result, unit, stem }: { jobId: string; result: PhononResult; unit: FrequencyUnit; stem: string }) {
  const perThz = result.units.cm_per_thz;
  const [width, setWidth] = useState("5");
  const [laser, setLaser] = useState("");
  const [temperature, setTemperature] = useState("300");
  const [asked, setAsked] = useState<VibrationalSpectraRequest>({ width_thz: 5 / perThz });
  const load = useCallback(() => api.phononSpectra(jobId, asked), [jobId, asked]);
  const drawn = useAsyncData(load);
  const hasRaman = result.intensities.raman;
  const widthValue = typed(width, 0.05, 1000);
  const laserValue = laser.trim() === "" ? null : typed(laser, 100, 20000);
  const temperatureValue = typed(temperature, 0, 5000);
  const widthError = widthValue === null ? "A width from 0.05 to 1000 cm⁻¹." : undefined;
  const laserError = laser.trim() !== "" && laserValue === null ? "A wavelength from 100 to 20000 nm, or nothing." : undefined;
  const temperatureError = laser.trim() !== "" && temperatureValue === null ? "A temperature from 0 to 5000 K." : undefined;
  const ready = widthValue !== null && laserError === undefined && temperatureError === undefined;
  const draw = () => {
    if (widthValue === null) return;
    setAsked({
      width_thz: widthValue / perThz,
      ...(hasRaman && laserValue !== null && temperatureValue !== null ? { laser_nm: laserValue, temperature_k: temperatureValue } : {}),
    });
  };
  const spectra = drawn.data;
  const xs = spectra === null ? [] : spectra.frequencies.map((thz) => inUnit(thz, unit));
  return (
    <div className="stack">
      <h3>Spectra</h3>
      <div className="toolbar">
        <TextField label="Width of the lines" value={width} onChange={setWidth} unit="cm⁻¹" numeric error={widthError} hint="Full width at half maximum. Chosen, not calculated." />
        {hasRaman && (
          <TextField
            label="Light of the Raman experiment"
            value={laser}
            onChange={setLaser}
            unit="nm"
            numeric
            error={laserError}
            hint="Wavelength, for instance 532. Empty: the activities are drawn as they are."
          />
        )}
        {hasRaman && laser.trim() !== "" && <TextField label="Temperature" value={temperature} onChange={setTemperature} unit="K" numeric error={temperatureError} />}
        <Button variant="secondary" onClick={draw} disabled={!ready || drawn.loading}>
          Draw
        </Button>
        {spectra !== null && (
          <Button
            variant="secondary"
            onClick={() =>
              downloadText(
                `${stem}-vibrational-spectra.csv`,
                columnsCsv([
                  { name: "frequency_thz", values: spectra.frequencies },
                  ...(spectra.infrared ? [{ name: `infrared (${spectra.infrared.units})`, values: spectra.infrared.spectrum }] : []),
                  ...(spectra.raman ? [{ name: `raman ${spectra.raman.quantity} (${spectra.raman.units})`, values: spectra.raman.spectrum }] : []),
                ]),
                "text/csv",
              )
            }
          >
            <Download size={16} aria-hidden /> Spectra (CSV)
          </Button>
        )}
      </div>
      {spectra === null ? (
        drawn.loading ? (
          <LoadingState label="Drawing the spectra…" />
        ) : (
          <ErrorState title="The spectra could not be drawn" error={drawn.error} onRetry={drawn.reload} />
        )
      ) : (
        <>
          {spectra.infrared && (
            <Curve
              xs={xs}
              ys={spectra.infrared.spectrum}
              label={`Infrared spectrum: ${spectra.infrared.lines.length} lines of width ${(spectra.width_thz * perThz).toFixed(1)} cm⁻¹`}
              xName={`frequency (${unitName(unit)})`}
              yName={`Infrared intensity (${spectra.infrared.units.replace("e^2", "e²")})`}
            />
          )}
          {spectra.raman && (
            <Curve
              xs={xs}
              ys={spectra.raman.spectrum}
              label={`Raman spectrum: ${spectra.raman.lines.length} lines of width ${(spectra.width_thz * perThz).toFixed(1)} cm⁻¹`}
              xName={`frequency (${unitName(unit)})`}
              yName={
                spectra.raman.quantity === "stokes_intensity"
                  ? `Intensity of the Stokes lines for light of ${spectra.raman.laser_nm ?? 0} nm at ${spectra.raman.temperature_k ?? 0} K (${spectra.raman.units})`
                  : `Raman activity (${spectra.raman.units.replace("angstrom^4", "Å⁴")})`
              }
            />
          )}
          <p className="muted">
            Every line of the tables above as a Lorentzian of the same width, with the area of the line, added up by the engine. {spectra.note} So the heights depend on the width
            given here, the areas do not.
            {spectra.raman?.quantity === "stokes_intensity"
              ? " The Raman spectrum is that of the Stokes lines of a powder: every activity times (ν₀ − ν)⁴/ν × (n + 1), with the frequency ν₀ of the light and the number n of phonons at the temperature, relative to the strongest line. Still far from resonance, and without the response of the instrument."
              : spectra.raman
                ? " The Raman spectrum is drawn from the activities as they are; with the wavelength of the light they become the intensities of the Stokes lines at a temperature."
                : ""}
            {[...(spectra.infrared?.left_out ?? []), ...(spectra.raman?.left_out ?? [])].length > 0 ? " Modes with an imaginary frequency are left out." : ""}
          </p>
        </>
      )}
    </div>
  );
}

function Result({ result, name, jobId }: { result: PhononResult; name: string; jobId: string }) {
  const [unit, setUnit] = useState<FrequencyUnit>("THz");
  const [quantity, setQuantity] = useState<(typeof THERMAL)[number]["value"]>("heat_capacity");
  const stem = fileStem(name, "calculation");
  const digits = unit === "THz" ? 3 : unit === "cm-1" ? 1 : 2;
  const shown = (thz: number) => inUnit(thz, unit).toFixed(digits);
  const drift = Math.max(0, ...result.drift_ev_angstrom);
  const quantityUnit = result.units[quantity];
  const quantityLabel = THERMAL.find((entry) => entry.value === quantity)?.label ?? "";
  const gamma = result.gamma;
  const charges = result.born_charges;
  const split = result.lo_to ?? null;
  const calculated = result.dielectric_calculated === undefined || result.dielectric_calculated === false ? null : result.dielectric_calculated;
  const infrared = gamma?.infrared ?? null;
  const lines = (infrared?.lines ?? []).filter((line) => !line.acoustic);
  const strongest = Math.max(0, ...lines.map((line) => line.intensity));
  const raman = gamma?.raman ?? null;
  const ramanLines = (raman?.lines ?? []).filter((line) => !line.acoustic);
  const mostActive = Math.max(0, ...ramanLines.map((line) => line.activity));
  const derivatives = result.raman === undefined || result.raman === false ? null : result.raman;
  return (
    <div className="stack">
      {result.imaginary && (
        <div className="notice notice--warning" role="alert">
          <div>
            <strong>Imaginary frequencies.</strong> The lowest frequency is {shown(result.lowest)} {unitName(unit)} (imaginary frequencies are given as negative numbers). The structure
            is not at a minimum of the energy for such a vibration (a dynamical instability), or the calculation is not converged: forces, k-mesh, size of the supercell, positions that
            were not optimized. Free energy, entropy and heat capacity leave these modes out and are not results for this structure.
          </div>
        </div>
      )}
      <Facts
        items={[
          { label: "Supercell", value: `${result.supercell.join(" × ")} cells, ${result.atoms} atoms (${result.primitive_atoms} in the primitive cell)` },
          { label: "Displacements", value: `${result.displacements} of ${result.distance_angstrom} Å, chosen by Phonopy ${result.phonopy} from the symmetry` },
          { label: "Lowest and highest frequency", value: <span className="num">{`${shown(result.lowest)} and ${shown(result.highest)} ${unitName(unit)}`}</span> },
          { label: "Mean force taken off", value: <span className="num">{`at most ${drift.toExponential(1)} eV/Å per atom`}</span> },
        ]}
      />
      <div className="row">
        <SelectField label="Unit of the frequencies" value={unit} options={UNITS} onChange={setUnit} />
      </div>
      <h3>Dispersion</h3>
      <Dispersion result={result} unit={unit} />
      <h3>Density of states</h3>
      <Curve
        xs={result.dos.frequencies.map((value) => inUnit(value, unit))}
        ys={result.dos.total.map((value) => value / inUnit(1, unit))}
        label={`Phonon density of states: ${result.dos.frequencies.length} frequencies`}
        xName={`the frequency in ${unitName(unit)}`}
        yName={`Density of states in states per ${unitName(unit)} and primitive cell (tetrahedron method of Phonopy on a ${result.mesh.divisions.join(" × ")} q-mesh, ${result.mesh.points} inequivalent points)`}
      />
      <h3>Thermal properties</h3>
      <div className="row">
        <SelectField label="Quantity" value={quantity} options={THERMAL} onChange={setQuantity} />
      </div>
      <Curve
        xs={result.thermal.temperatures}
        ys={result.thermal[quantity]}
        label={`${quantityLabel} from ${result.thermal.temperatures[0] ?? 0} to ${result.thermal.temperatures.at(-1) ?? 0} K`}
        xName="the temperature in K"
        yName={`${quantityLabel} in ${quantityUnit} of ${result.units.per}s, harmonic approximation at the volume calculated`}
      />
      <p className="muted">
        From the frequencies of the q-mesh alone: no thermal expansion (that needs phonons at several volumes, the quasi-harmonic approximation, which is not available), no
        contribution of the electrons. The free energy contains the zero-point energy and not the total energy of the crystal.
      </p>
      <h3>Modes at the zone centre</h3>
      {gamma === null ? (
        <p className="muted">Phonopy gave no modes at the zone centre.</p>
      ) : (
        <div className="stack">
          <div className="table-wrap">
            <table className="table table--dense">
              <caption className="sr-only">Modes at the zone centre</caption>
              <thead>
                <tr>
                  <th scope="col">Modes</th>
                  <th scope="col" className="table__num">
                    Frequency ({unitName(unit)})
                  </th>
                  <th scope="col">Representation</th>
                  <th scope="col">Infrared, by symmetry</th>
                  <th scope="col">Raman, by symmetry</th>
                </tr>
              </thead>
              <tbody>
                {gamma.sets.map((set) => (
                  <tr key={set.modes.join("-")}>
                    <th scope="row" className="num">
                      {set.modes.length === 1 ? (set.modes[0] ?? 0) + 1 : `${(set.modes[0] ?? 0) + 1}–${(set.modes.at(-1) ?? 0) + 1}`}
                    </th>
                    <td className="table__num num">{set.frequency < result.imaginary_below ? `${shown(set.frequency)} (imaginary)` : shown(set.frequency)}</td>
                    <td>{set.label ?? "not named"}</td>
                    <td>{set.acoustic ? "acoustic" : allowed(set.infrared)}</td>
                    <td>{set.acoustic ? "acoustic" : allowed(set.raman)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <p className="muted">
            {gamma.point_group === null ? "" : `Point group ${gamma.point_group}. `}“Allowed” says only that the symmetry of the mode permits it in such a spectrum.{" "}
            {infrared === null && raman === null
              ? "This is not an infrared or Raman spectrum: no intensities are calculated, so an allowed mode can be too weak to see. Infrared intensities need Born effective charges, Raman activities have to be asked for."
              : infrared !== null && raman !== null
                ? "Infrared intensities and Raman activities are given below."
                : infrared !== null
                  ? "Infrared intensities are given below; Raman activities were not asked for, so a mode allowed there can be too weak to see."
                  : "Raman activities are given below; infrared intensities need Born effective charges."}{" "}
            {split === null
              ? "The frequencies are those without the electric field of the vibration: the splitting of longitudinal and transverse optical modes (LO–TO) of a polar crystal is missing. It needs Born effective charges and the dielectric constant of the electrons."
              : "The frequencies of this table are those without the electric field of the vibration (transverse); with the field they depend on the direction from which the zone centre is approached, see below."}
          </p>
        </div>
      )}
      {infrared !== null && (
        <div className="stack">
          <h3>Infrared intensities</h3>
          <div className="table-wrap">
            <table className="table table--dense">
              <caption className="sr-only">Infrared intensities of the modes at the zone centre</caption>
              <thead>
                <tr>
                  <th scope="col">Modes</th>
                  <th scope="col" className="table__num">
                    Frequency ({unitName(unit)})
                  </th>
                  <th scope="col">Representation</th>
                  <th scope="col" className="table__num">
                    Intensity (e²/amu)
                  </th>
                  <th scope="col" className="table__num">
                    Of the strongest
                  </th>
                  <th scope="col" className="table__num">
                    Field along x
                  </th>
                  <th scope="col" className="table__num">
                    y
                  </th>
                  <th scope="col" className="table__num">
                    z
                  </th>
                </tr>
              </thead>
              <tbody>
                {lines.map((line) => (
                  <tr key={line.modes.join("-")}>
                    <th scope="row" className="num">
                      {line.modes.length === 1 ? (line.modes[0] ?? 0) + 1 : `${(line.modes[0] ?? 0) + 1}–${(line.modes.at(-1) ?? 0) + 1}`}
                    </th>
                    <td className="table__num num">{line.frequency < result.imaginary_below ? `${shown(line.frequency)} (imaginary)` : shown(line.frequency)}</td>
                    <td>{gamma?.sets.find((set) => set.modes.join("-") === line.modes.join("-"))?.label ?? "not named"}</td>
                    <td className="table__num num">{line.intensity.toFixed(4)}</td>
                    <td className="table__num num">{strongest > 0 ? `${((100 * line.intensity) / strongest).toFixed(1)} %` : "–"}</td>
                    {[0, 1, 2].map((axis) => (
                      <td key={axis} className="table__num num">
                        {(line.strength[axis]?.[axis] ?? 0).toFixed(4)}
                      </td>
                    ))}
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <p className="muted">
            For every mode the dipole it makes per unit of its normal coordinate, from the Born effective charges (after the mean over the atoms was taken off) and the eigenvectors of
            the transverse modes; the intensity is its square, summed over modes of one frequency, and the absorption integrated over the line is proportional to it. The last columns
            split it by the direction of the electric field of the light. Harmonic and at zero temperature: no line widths, so this is a list of lines and not a measured spectrum.
          </p>
          {infrared.static_dielectric !== undefined && infrared.dielectric_of_the_lattice !== undefined ? (
            <p>
              Static dielectric constant along x, y, z:{" "}
              <span className="num">{[0, 1, 2].map((axis) => (infrared.static_dielectric?.[axis]?.[axis] ?? 0).toFixed(2)).join(", ")}</span>, of which the vibrations add{" "}
              <span className="num">{[0, 1, 2].map((axis) => (infrared.dielectric_of_the_lattice?.[axis]?.[axis] ?? 0).toFixed(2)).join(", ")}</span> to the dielectric constant of the
              electrons that was given.
            </p>
          ) : (
            <p className="muted">
              {infrared.no_static_dielectric !== undefined
                ? `No static dielectric constant: ${infrared.no_static_dielectric}.`
                : "The static dielectric constant, to which these modes add, needs the dielectric constant of the electrons, which was not given."}
            </p>
          )}
        </div>
      )}
      {raman !== null && (
        <div className="stack">
          <h3>Raman activities</h3>
          <div className="table-wrap">
            <table className="table table--dense">
              <caption className="sr-only">Raman activities of the modes at the zone centre</caption>
              <thead>
                <tr>
                  <th scope="col">Modes</th>
                  <th scope="col" className="table__num">
                    Frequency ({unitName(unit)})
                  </th>
                  <th scope="col">Representation</th>
                  <th scope="col" className="table__num">
                    Activity (Å⁴/amu)
                  </th>
                  <th scope="col" className="table__num">
                    Of the most active
                  </th>
                  <th scope="col" className="table__num">
                    Depolarization
                  </th>
                  <th scope="col">Squares of the tensor: xx, yy, zz; xy, xz, yz (Å⁴/amu)</th>
                </tr>
              </thead>
              <tbody>
                {ramanLines.map((line) => (
                  <tr key={line.modes.join("-")}>
                    <th scope="row" className="num">
                      {line.modes.length === 1 ? (line.modes[0] ?? 0) + 1 : `${(line.modes[0] ?? 0) + 1}–${(line.modes.at(-1) ?? 0) + 1}`}
                    </th>
                    <td className="table__num num">{line.frequency < result.imaginary_below ? `${shown(line.frequency)} (imaginary)` : shown(line.frequency)}</td>
                    <td>{gamma?.sets.find((set) => set.modes.join("-") === line.modes.join("-"))?.label ?? "not named"}</td>
                    <td className="table__num num">{line.activity.toFixed(3)}</td>
                    <td className="table__num num">{mostActive > 0 ? `${((100 * line.activity) / mostActive).toFixed(1)} %` : "–"}</td>
                    <td className="table__num num">{line.depolarization === null || line.activity < 1e-6 * mostActive ? "–" : line.depolarization.toFixed(3)}</td>
                    <td className="num">
                      {[0, 1, 2].map((axis) => (line.squares[axis]?.[axis] ?? 0).toFixed(3)).join(", ")};{" "}
                      {[
                        [0, 1],
                        [0, 2],
                        [1, 2],
                      ]
                        .map(([a, b]) => (line.squares[a ?? 0]?.[b ?? 0] ?? 0).toFixed(3))
                        .join(", ")}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <p className="muted">
            For every mode the change of the polarizability of the cell per unit of its normal coordinate (the Raman tensor, Å²/√amu), from the dielectric tensor of the electrons of
            the displaced cells; the activity is 45 a² + 7 γ² with the mean a and the anisotropy γ of that tensor, summed over modes of one frequency: what a powder scatters. The
            last column gives the squared elements of the tensor, which say for which polarizations of incoming and scattered light a crystal shows the line. Far from resonance: the
            dielectric tensor is the one at zero frequency, of independent particles in the bands of the functional (no local fields, no excitons). The eigenvectors are those
            of the transverse modes; for a longitudinal mode of a polar crystal the part of its electric field is missing. Harmonic, no line widths, and no factor of the
            frequency of the light or the temperature: a list of activities and not a measured spectrum.
            {derivatives === null
              ? ""
              : ` Made from ${derivatives.cells} displaced unit cells with ${derivatives.kpoints} k-points${derivatives.transitions_mesh ? `, the transitions summed on ${derivatives.transitions_mesh.kpoints} k-points by k·p` : ""}, states up to ${derivatives.above_fermi_ry} Ry; the derivatives of all atoms add up to ${derivatives.sum_rule.largest.toExponential(1)} Å² at most (largest single one ${derivatives.sum_rule.largest_derivative.toFixed(2)} Å²), which a translation of the crystal wants to be zero. The derivative converges slowly with the k-points: repeat it with more before it is used.`}
          </p>
          {derivatives?.transitions_mesh && !derivatives.transitions_mesh.neighbours_met && (
            <p className="notice notice--warning" role="alert">
              On the finer mesh of the transitions the bands between the k-points miss the eigenvalues of the neighbouring k-points by more than the{" "}
              {(derivatives.transitions_mesh.rms_difference_wanted_ry * 1000).toFixed(0)} mRy wanted: the Raman activities are less sure than they could be. Ask for them again with
              more k-points.
            </p>
          )}
        </div>
      )}
      {(infrared !== null || raman !== null) && <Spectra jobId={jobId} result={result} unit={unit} stem={stem} />}
      {charges !== false && (
        <div className="stack">
          <h3>Born effective charges</h3>
          <div className="table-wrap">
            <table className="table table--dense">
              <caption className="sr-only">Born effective charges</caption>
              <thead>
                <tr>
                  <th scope="col">Atom</th>
                  <th scope="col">Polarization along</th>
                  <th scope="col" className="table__num">
                    moved along x
                  </th>
                  <th scope="col" className="table__num">
                    y
                  </th>
                  <th scope="col" className="table__num">
                    z
                  </th>
                </tr>
              </thead>
              <tbody>
                {charges.atoms.flatMap((atom) =>
                  (["x", "y", "z"] as const).map((axis, row) => (
                    <tr key={`${atom.atom}-${axis}`}>
                      <th scope="row">{row === 0 ? `${atom.atom} ${atom.name}` : ""}</th>
                      <td>{axis}</td>
                      {[0, 1, 2].map((column) => (
                        <td key={column} className="table__num num">
                          {(atom.charge[row]?.[column] ?? 0).toFixed(3)}
                        </td>
                      ))}
                    </tr>
                  )),
                )}
              </tbody>
            </table>
          </div>
          <p className="muted">
            In units of the elementary charge, Cartesian axes: the change of the polarization times the volume when the atom is moved, from Berry phases on a{" "}
            {charges.mesh.join(" × ")} k-mesh in {charges.cells} displaced cells (atoms moved forth and back by {result.distance_angstrom} Å); the other atoms follow by symmetry. The
            charges of all atoms should add up to zero (acoustic sum rule): their mean is at most <span className="num">{charges.sum_rule.largest.toFixed(4)}</span> here, a measure of
            the convergence with the k-mesh and the cycle.{" "}
            {split === null
              ? "No dielectric constant of the electrons was given, so the frequencies are without the LO–TO splitting."
              : "For the splitting this mean was taken off every atom."}
          </p>
        </div>
      )}
      {split !== null && (
        <div className="stack">
          <h3>Zone centre with the field of the longitudinal modes</h3>
          {split.dipole_dipole === "reciprocal_only" && (
            <p className="notice notice--warning" role="alert">
              The Phonopy that ran ({result.phonopy}) leaves the real-space part of the dipole-dipole interaction out when it interpolates between the points of the supercell; newer
              versions add it. The frequencies at the zone centre below do not depend on that. The dispersion away from the zone centre, the density of states and the thermal
              properties do, the more the smaller the supercell: with a newer Phonopy they come out differently.
            </p>
          )}
          <div className="table-wrap">
            <table className="table table--dense">
              <caption className="sr-only">Frequencies at the zone centre by direction</caption>
              <thead>
                <tr>
                  <th scope="col">Approached along</th>
                  <th scope="col">Frequencies ({unitName(unit)})</th>
                </tr>
              </thead>
              <tbody>
                {split.limits.map((limit) => (
                  <tr key={limit.towards}>
                    <th scope="row">{limit.towards}</th>
                    <td className="num">{limit.frequencies.map((value) => shown(value)).join("  ")}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <p className="muted">
            Phonopy adds the dipole–dipole part of the forces from the Born effective charges and the dielectric tensor of the electrons that was{" "}
            {calculated === null ? "given" : "calculated"}
            {result.dielectric == null ? "" : ` (diagonal ${[0, 1, 2].map((index) => (result.dielectric?.[index]?.[index] ?? 0).toFixed(calculated === null ? 4 : 3).replace(/\.?0+$/, "")).join(", ")})`};{" "}
            {calculated === null
              ? "that tensor was not calculated here, and the splitting is only as good as it."
              : `it is the tensor of independent particles in the bands of the functional, from ${String(calculated.kpoints)} k-points in the zone (${String(calculated.irreducible_kpoints)} irreducible) and the states up to ${String(calculated.above_fermi_ry)} Ry above the Fermi energy, with a gap of ${calculated.gap_ry.toFixed(4)} Ry between the bands; the sum rule of its transitions counts ${calculated.sum_rule_electrons.toFixed(1)}${calculated.valence_electrons == null ? "" : ` of ${String(calculated.valence_electrons)} valence`} electrons. Local fields and excitons are left out and the gap of the bands is usually too small, so the tensor tends to be larger than the measured one and the splitting smaller; test it against more k-points.`}{" "}
            b1 to b3 are the reciprocal vectors of the primitive cell, x, y, z the Cartesian axes. Dispersion, density of states and thermal
            properties above include this part.
          </p>
        </div>
      )}
      <div className="row">
        {result.dispersion !== null && (
          <Button
            variant="secondary"
            icon={<Download size={15} aria-hidden />}
            onClick={() => {
              if (result.dispersion !== null) downloadText(`${stem}-phonon-dispersion.csv`, dispersionCsv(result.dispersion), "text/csv");
            }}
          >
            Dispersion (CSV)
          </Button>
        )}
        <Button
          variant="secondary"
          icon={<Download size={15} aria-hidden />}
          onClick={() => {
            downloadText(
              `${stem}-phonon-dos.csv`,
              columnsCsv([
                { name: "frequency_THz", values: result.dos.frequencies },
                { name: "states_per_THz", values: result.dos.total },
              ]),
              "text/csv",
            );
          }}
        >
          Density of states (CSV)
        </Button>
        <Button
          variant="secondary"
          icon={<Download size={15} aria-hidden />}
          onClick={() => {
            downloadText(
              `${stem}-thermal.csv`,
              columnsCsv([
                { name: "temperature_K", values: result.thermal.temperatures },
                { name: "free_energy_kJ_per_mol", values: result.thermal.free_energy },
                { name: "entropy_J_per_K_mol", values: result.thermal.entropy },
                { name: "heat_capacity_J_per_K_mol", values: result.thermal.heat_capacity },
              ]),
              "text/csv",
            );
          }}
        >
          Thermal properties (CSV)
        </Button>
      </div>
      <p className="muted">
        The files of Phonopy are among the files of the calculation: FORCE_SETS, phonopy_disp.yaml and phonopy_params.yaml (with the force constants), from which Phonopy itself
        makes whatever is missing here.
      </p>
    </div>
  );
}

/** The displaced supercells of a phonon calculation as they are calculated. */
function Displacements({ detail }: { detail: JobDetail }) {
  const records = detail.displacement_records ?? [];
  const phonopy = detail.phonopy ?? null;
  if (phonopy === null) return <p className="muted">Phonopy has not named the displacements yet: the unit cell is initialised first.</p>;
  return (
    <div className="stack">
      <p>
        Phonopy {phonopy.version}: a supercell of {phonopy.supercell.join(" × ")} cells with {phonopy.atoms} atoms (space group {phonopy.space_group}), {phonopy.displacements}{" "}
        displaced cell{phonopy.displacements === 1 ? "" : "s"} with one atom moved by {phonopy.distance_angstrom} Å each. Every one is a whole calculation
        {(phonopy.for_born_charges ?? 0) > 0
          ? `: ${String(phonopy.for_forces ?? "")} supercells with forces, then ${String(phonopy.for_born_charges ?? "")} unit cells for ${[
              (phonopy.unit_cells_for?.born_charges ?? true) ? `the Born effective charges, each with the Berry phases of a ${(phonopy.born_mesh ?? []).join(" × ")} k-mesh` : "",
              (phonopy.unit_cells_for?.raman ?? false) ? `the Raman activities, each with its dielectric tensor on ${String(phonopy.raman_kpoints ?? "")} k-points` : "",
            ]
              .filter((part) => part !== "")
              .join(" and ")}${(phonopy.for_dielectric ?? 0) > 0 ? ", then the unit cell as it is for the dielectric tensor of the electrons" : ""}.`
          : " with forces."}
      </p>
      {records.length > 0 && (
        <div className="table-wrap table-wrap--scroll">
          <table className="table table--dense">
            <caption className="sr-only">Displaced supercells</caption>
            <thead>
              <tr>
                <th scope="col" className="table__num">
                  Cell
                </th>
                <th scope="col" className="table__num">
                  Atom moved
                </th>
                <th scope="col">Along (Å)</th>
                <th scope="col">Space group left</th>
                <th scope="col" className="table__num">
                  Inequivalent atoms
                </th>
                <th scope="col" className="table__num">
                  Total energy (Ry)
                </th>
                <th scope="col" className="table__num">
                  Largest force (eV/Å)
                </th>
                <th scope="col">For</th>
                <th scope="col">State</th>
              </tr>
            </thead>
            <tbody>
              {records.map((record) => (
                <tr key={record.number}>
                  <th scope="row" className="table__num num">
                    {record.number}
                  </th>
                  <td className="table__num num">{record.atom ?? "–"}</td>
                  <td className="num">{record.vector_angstrom === undefined ? "–" : record.vector_angstrom.map((value) => value.toFixed(4)).join(", ")}</td>
                  <td>{record.space_group ?? "–"}</td>
                  <td className="table__num num">{record.inequivalent_atoms ?? "–"}</td>
                  <td className="table__num num">{record.energy ?? "–"}</td>
                  <td className="table__num num">{record.largest_force_ev_angstrom === undefined ? "–" : record.largest_force_ev_angstrom.toFixed(5)}</td>
                  <td>{record.kind === "born" ? ((phonopy.unit_cells_for?.raman ?? false) ? "Born charges, Raman" : "Born charges") : record.kind === "raman" ? "Raman" : record.kind === "dielectric" ? "dielectric tensor" : "forces"}</td>
                  <td>{record.state === "finished" ? "finished" : "being calculated"}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      )}
    </div>
  );
}

/** Phonons of a calculation: the displaced cells while they run, then what Phonopy made of the forces (case.phonons.json). */
export function PhononPanel({ detail, live }: { detail: JobDetail; live: boolean }) {
  const jobId = detail.job.id;
  const load = useCallback(() => api.jobPhonons(jobId), [jobId]);
  const result = useAsyncData(load);
  const missing = result.error instanceof ApiError && result.error.status === 404;
  return (
    <div className="stack">
      <Displacements detail={detail} />
      {result.data !== null ? (
        <Result result={result.data} name={detail.job.name} jobId={jobId} />
      ) : result.loading ? (
        <LoadingState label="Reading the phonons…" />
      ) : missing ? (
        <p className="muted">
          {live
            ? "Dispersion, density of states and thermal properties are made when the forces of all displaced cells are there."
            : "This calculation left no phonons: they are made only when every displaced cell has converged with its forces. A calculation that ended early can be continued; finished cells are not calculated again."}
        </p>
      ) : (
        <ErrorState title="The phonons could not be read" error={result.error} onRetry={result.reload} />
      )}
    </div>
  );
}
