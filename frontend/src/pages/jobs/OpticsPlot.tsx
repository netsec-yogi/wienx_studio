import { useCallback, useState } from "react";
import { SelectField } from "../../components/ui/Field";
import { ErrorState, LoadingState } from "../../components/ui/States";
import { useAsyncData } from "../../lib/useAsyncData";
import { api, ApiError } from "../../services/api";
import type { OpticalComponent, OpticalSpectra } from "../../types/api";
import { energyTicks } from "./BandPlot";
import { densityLine } from "./DosPlot";

const WIDTH = 600;
const HEIGHT = 340;

type Curve = "epsilon_im" | "epsilon_re" | "conductivity" | "absorption" | "loss" | "refractive_index" | "extinction" | "reflectivity";

/** The curves the engine writes; those marked are written for the diagonal components only. */
export const QUANTITIES: readonly { value: Curve; label: string; diagonalOnly: boolean }[] = [
  { value: "epsilon_im", label: "Dielectric function, imaginary part", diagonalOnly: false },
  { value: "epsilon_re", label: "Dielectric function, real part", diagonalOnly: false },
  { value: "conductivity", label: "Optical conductivity, real part", diagonalOnly: false },
  { value: "absorption", label: "Absorption coefficient", diagonalOnly: true },
  { value: "loss", label: "Energy loss function", diagonalOnly: true },
  { value: "refractive_index", label: "Refractive index", diagonalOnly: true },
  { value: "extinction", label: "Extinction coefficient", diagonalOnly: true },
  { value: "reflectivity", label: "Reflectivity", diagonalOnly: true },
];

const STYLES = ["chart__line--primary", "chart__line--secondary", "chart__line--tertiary"] as const;
const KEYS = ["", " chart__key--secondary", " chart__key--tertiary"] as const;

/** In what the curve is given, as the engine says for those that have a unit. */
function unitOf(curve: Curve, spectra: OpticalSpectra): string {
  if (curve === "conductivity") return `in ${spectra.units.conductivity}`;
  if (curve === "absorption") return `in ${spectra.units.absorption}`;
  return "without unit";
}

function Plot({ spectra }: { spectra: OpticalSpectra }) {
  const [curve, setCurve] = useState<Curve>("epsilon_im");
  const [group, setGroup] = useState<"diagonal" | "off">("diagonal");
  const [upTo, setUpTo] = useState("");
  const energies = spectra.energies_ev;
  const last = energies.at(-1) ?? 0;
  if (energies.length < 2 || spectra.components.length === 0) return <p className="muted">The engine wrote no optical spectra.</p>;
  const quantity = QUANTITIES.find((entry) => entry.value === curve) ?? QUANTITIES[0];
  if (quantity === undefined) return null;
  const offDiagonal = spectra.components.some((component) => !component.diagonal);
  const shownGroup = quantity.diagonalOnly ? "diagonal" : group;
  const components: OpticalComponent[] = spectra.components.filter((component) => component.diagonal === (shownGroup === "diagonal")).slice(0, STYLES.length);
  // only how much of the energy axis is drawn; the curves are the engine's
  const ranges = [5, 10, 20, 40].filter((value) => value < last);
  const high = upTo === "" ? (ranges.includes(20) ? 20 : last) : upTo === "all" ? last : Math.min(Number(upTo), last);
  const count = energies.filter((energy) => energy <= high + 1e-9).length;
  const xs = energies.slice(0, count);
  const curves = components.map((component) => ({ label: component.label, values: (component[curve] ?? []).slice(0, count) }));
  const values = curves.flatMap((entry) => entry.values);
  const largest = Math.max(...values, 0);
  const smallest = Math.min(...values, 0);
  const span = largest - smallest > 0 ? largest - smallest : 1;
  const top = largest + span * 0.05;
  const bottom = smallest < 0 ? smallest - span * 0.05 : 0;
  const low = 0;
  const x = (energy: number) => ((energy - low) / (high - low)) * WIDTH;
  const y = (value: number) => ((top - value) / (top - bottom)) * HEIGHT;
  const percentY = (value: number) => `${(((top - value) / (top - bottom)) * 100).toFixed(2)}%`;
  const percentX = (energy: number) => `${(((energy - low) / (high - low)) * 100).toFixed(2)}%`;
  const valueTicks = energyTicks(bottom, top);
  const energyAxis = energyTicks(low, high);
  const statics = spectra.components.filter((component) => component.diagonal && component.static !== null);
  const mesh = spectra.plasma_frequency_mesh ?? null;
  const wider = spectra.transitions_mesh ?? null;
  const plasma = spectra.components.filter((component) => component.diagonal && (component.plasma_frequency_ev ?? null) !== null);
  return (
    <div className="stack">
      <div className="grid grid--3">
        <SelectField label="Spectrum shown" value={curve} options={QUANTITIES.map(({ value, label }) => ({ value, label }))} onChange={setCurve} />
        {offDiagonal && !quantity.diagonalOnly && (
          <SelectField
            label="Components"
            value={group}
            options={[
              { value: "diagonal", label: "Diagonal" },
              { value: "off", label: "Off-diagonal" },
            ]}
            onChange={setGroup}
          />
        )}
        <SelectField
          label="Energies shown"
          value={upTo === "" ? (ranges.includes(20) ? "20" : "all") : upTo}
          options={[...ranges.map((value) => ({ value: String(value), label: `up to ${value} eV` })), { value: "all", label: `all, up to ${last.toFixed(1)} eV` }]}
          onChange={setUpTo}
        />
      </div>
      <figure className="chart">
        <div className="bands">
          <div className="bands__axis" style={{ height: HEIGHT }} aria-hidden>
            {valueTicks.map((tick) => (
              <span key={tick} className="bands__energy num" style={{ top: percentY(tick) }}>
                {tick}
              </span>
            ))}
          </div>
          <div className="chart__plot" style={{ height: HEIGHT }}>
            <svg viewBox={`0 0 ${WIDTH} ${HEIGHT}`} preserveAspectRatio="none" role="img" aria-label={`${quantity.label}, ${curves.map((entry) => entry.label).join(", ")}: ${xs.length} energies up to ${high.toFixed(2)} eV`}>
              {valueTicks.map((tick) => (
                <line key={tick} className="chart__grid" x1={0} x2={WIDTH} y1={y(tick)} y2={y(tick)} />
              ))}
              {energyAxis.map((tick) => (
                <line key={tick} className="chart__grid" x1={x(tick)} x2={x(tick)} y1={0} y2={HEIGHT} />
              ))}
              {curves.map((entry, index) => (
                <path key={entry.label} className={`chart__line bands__band ${STYLES[index] ?? STYLES[0]}`} d={densityLine(xs, entry.values, x, y)} />
              ))}
            </svg>
          </div>
          <div className="bands__corners" aria-hidden>
            {energyAxis.map((tick) => (
              <span key={tick} className="bands__label num" style={{ left: percentX(tick) }}>
                {tick}
              </span>
            ))}
          </div>
        </div>
        <figcaption className="chart__caption">
          <span className="muted">
            {quantity.label}, {unitOf(curve, spectra)}, against the photon energy in eV. Transitions between the bands on {spectra.kpoints} k-points in the whole Brillouin zone (
            {spectra.irreducible_kpoints} inequivalent, tetrahedron method)
            {wider ? `, summed on a mesh of ${wider.kpoints} k-points with the bands between them from k·p` : ""}, states up to {spectra.above_fermi_ry} Ry above the Fermi energy: the spectra are complete up to{" "}
            {spectra.complete_up_to_ev.toFixed(1)} eV. Lorentzian broadening {spectra.broadening_ev} eV
            {spectra.shift_ev > 0 ? `; transitions shifted up by ${spectra.shift_ev} eV` : ""}
            {spectra.intraband ? `; Drude term with the calculated plasma frequency and the damping ${spectra.drude_damping_ev ?? "?"} eV that was given` : ""}. Axes: {spectra.axes}. Approximation: {spectra.approximation}.
          </span>
          <span className="chart__legend">
            {curves.map((entry, index) => (
              <span key={entry.label} className={`chart__key${KEYS[index] ?? ""}`}>
                {entry.label}
              </span>
            ))}
          </span>
        </figcaption>
      </figure>
      {spectra.metal && !spectra.intraband && (
        <div className="notice notice--warning" role="note">
          <div>
            This is a metal, and the curves hold the transitions between the bands only: the Drude term of the electrons at the Fermi energy is not in them. At low energies the real
            metal therefore differs from these curves: its reflectivity goes to 1 and its dielectric function diverges.{" "}
            {plasma.length > 0
              ? "The plasma frequency below is calculated; the Drude term also needs a damping, which is not calculated. Ask for the spectra again with a damping of the Drude term to have it added."
              : "These spectra were made by a version that did not calculate the plasma frequency: ask for them again."}
          </div>
        </div>
      )}
      {spectra.intraband && (
        <div className="notice notice--info" role="note">
          <div>
            The curves include the Drude term of the electrons at the Fermi energy: the plasma frequency is calculated from the bands, the damping of {spectra.drude_damping_ev ?? "?"} eV
            was given and is not a result. Below the first transitions between the bands the curves are set by that number.
          </div>
        </div>
      )}
      <dl className="facts">
        {!spectra.metal && spectra.gap_ev !== null && (
          <div>
            <dt>Gap on this mesh</dt>
            <dd className="num">{spectra.gap_ev.toFixed(3)} eV</dd>
          </div>
        )}
        {plasma.map((component) => (
          <div key={`plasma ${component.label}`}>
            <dt>Plasma frequency of the electrons at the Fermi energy, {component.label}</dt>
            <dd className="num">{(component.plasma_frequency_ev ?? 0).toFixed(2)} eV</dd>
          </div>
        ))}
        {mesh && plasma.length > 0 && (
          <div>
            <dt>Mesh of the plasma frequency</dt>
            <dd className="num">
              {mesh.kpoints} k-points ({mesh.divisions.join(" × ")}), bands between the {spectra.kpoints} k-points from k·p
            </dd>
          </div>
        )}
        {mesh && plasma.length > 0 && (
          <div>
            <dt>Bands of k·p against the eigenvalues of the neighbouring k-points</dt>
            <dd className="num">{(mesh.rms_difference_at_neighbours_ry * 1000).toFixed(2)} mRy (root mean square)</dd>
          </div>
        )}
        {wider && (
          <div>
            <dt>Mesh of the transitions</dt>
            <dd className="num">
              {wider.kpoints} k-points ({wider.divisions.join(" × ")}), bands and matrix elements between the {spectra.kpoints} k-points from k·p
            </dd>
          </div>
        )}
        {wider && (
          <div>
            <dt>Bands of k·p of the transitions against the eigenvalues of the neighbouring k-points</dt>
            <dd className="num">{(wider.rms_difference_at_neighbours_ry * 1000).toFixed(2)} mRy (root mean square)</dd>
          </div>
        )}
        {statics.map((component) => (
          <div key={component.label}>
            <dt>Static dielectric constant of the electrons, {component.label}</dt>
            <dd className="num">{(component.static ?? 0).toFixed(3)}</dd>
          </div>
        ))}
        <div>
          <dt>Sum rule up to {spectra.transitions_up_to_ev.toFixed(1)} eV</dt>
          <dd className="num">
            {spectra.sum_rule_electrons.toFixed(2)} of {spectra.valence_electrons} valence electrons
          </dd>
        </div>
      </dl>
      {mesh && plasma.length > 0 && !mesh.neighbours_met && (
        <p className="notice notice--warning" role="alert">
          The bands between the k-points miss the eigenvalues of the neighbouring k-points by more than the {(mesh.rms_difference_wanted_ry * 1000).toFixed(0)} mRy wanted: the plasma
          frequency is less sure than it could be. Ask for the spectra again with more k-points.
        </p>
      )}
      {wider && !wider.neighbours_met && (
        <p className="notice notice--warning" role="alert">
          On the finer mesh of the transitions the bands between the k-points miss the eigenvalues of the neighbouring k-points by more than the{" "}
          {(wider.rms_difference_wanted_ry * 1000).toFixed(0)} mRy wanted: the spectra are less sure than they could be. Ask for them again with more k-points.
        </p>
      )}
      <p className="muted">
        The result changes with the number of k-points, slowly for the static constant of a semiconductor
        {mesh ? "" : " and for the plasma frequency of a metal"}: repeat it with more k-points before it is used.
        {mesh
          ? " The plasma frequency is summed on a finer mesh of its own, whose bands come from the momentum matrix elements of the nearest k-point (k·p)."
          : ""}{" "}
        The files of kram
        (epsilon, sigmak, absorp, eloss, refraction, reflectivity, sumrules) are among the files of the calculation.
      </p>
    </div>
  );
}

/** The optical spectra of a calculation, as the engine wrote them into case.optics.json. */
export function OpticsPlot({ jobId, done }: { jobId: string; done: boolean }) {
  const load = useCallback(() => api.jobOptics(jobId), [jobId]);
  const spectra = useAsyncData(load);
  if (spectra.data !== null) return <Plot spectra={spectra.data} />;
  if (spectra.loading) return <LoadingState label="Reading the optical spectra…" />;
  if (spectra.error instanceof ApiError && spectra.error.status === 404) {
    return <p className="muted">{done ? "This calculation left no optical spectra: they are made only after a cycle that converged." : "The optical spectra are made after the cycle has converged."}</p>;
  }
  return <ErrorState title="The optical spectra could not be read" error={spectra.error} onRetry={spectra.reload} />;
}
