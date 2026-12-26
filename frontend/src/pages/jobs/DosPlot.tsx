import { useCallback, useState } from "react";
import { SelectField } from "../../components/ui/Field";
import { ErrorState, LoadingState } from "../../components/ui/States";
import { useAsyncData } from "../../lib/useAsyncData";
import { api, ApiError } from "../../services/api";
import type { DensityColumn, DensityOfStates } from "../../types/api";
import { energyTicks } from "./BandPlot";

const WIDTH = 600;
const HEIGHT = 340;

/** What a column is called in the list: "Total", or the atom with its number and the part of its charge. */
export function columnLabel(column: DensityColumn): string {
  if (column.atom === 0) return "Total";
  if (column.atom === null || column.part === null) return column.heading;
  const atom = `${column.name ?? "atom"} (atom ${column.atom})`;
  if (column.part !== "total") return `${atom}: ${column.part}`;
  return (column.atoms_counted ?? 1) > 1 ? `${atom}: total of its ${column.atoms_counted} equivalent atoms` : `${atom}: total`;
}

/** One SVG path through the values given, straight from point to point. */
export function densityLine(energies: readonly number[], density: readonly number[], x: (energy: number) => number, y: (value: number) => number): string {
  return energies.map((energy, index) => `${index === 0 ? "M" : "L"}${x(energy).toFixed(1)},${y(density[index] ?? 0).toFixed(1)}`).join("");
}

function Plot({ dos }: { dos: DensityOfStates }) {
  const [shown, setShown] = useState("0");
  const first = dos.spins[0];
  if (first === undefined || first.energies.length < 2 || first.columns.length === 0) return <p className="muted">The engine wrote no densities of states.</p>;
  const which = Math.min(Number(shown), first.columns.length - 1);
  const column = first.columns[which];
  if (column === undefined) return null;
  const both = dos.spins.length > 1;
  // spin down is drawn downwards
  const curves = dos.spins.map((spin, index) => ({ energies: spin.energies, density: (spin.columns[which]?.density ?? []).map((value) => (index === 1 ? -value : value)) }));
  const low = Math.min(...dos.spins.map((spin) => spin.energies[0] ?? 0));
  const high = Math.max(...dos.spins.map((spin) => spin.energies.at(-1) ?? 0));
  const largest = Math.max(...curves.flatMap((curve) => curve.density.map(Math.abs)), 0);
  const top = largest > 0 ? largest * 1.05 : 1;
  const bottom = both ? -top : 0;
  const x = (energy: number) => ((energy - low) / (high - low)) * WIDTH;
  const y = (value: number) => ((top - value) / (top - bottom)) * HEIGHT;
  const percentY = (value: number) => `${(((top - value) / (top - bottom)) * 100).toFixed(2)}%`;
  const percentX = (energy: number) => `${(((energy - low) / (high - low)) * 100).toFixed(2)}%`;
  const densities = energyTicks(bottom, top);
  const energies = energyTicks(low, high);
  const label = columnLabel(column);
  // tetra ends a curve where the highest band that every k-point has begins; say so where that is below what was asked
  const asked = dos.window?.[1];
  const step = (first.energies[1] ?? 0) - (first.energies[0] ?? 0);
  const short = asked === undefined ? [] : dos.spins.filter((spin) => (spin.energies.at(-1) ?? asked) < asked - 2 * step);
  return (
    <div className="stack">
      <SelectField label="Density shown" value={String(which)} options={first.columns.map((entry, index) => ({ value: String(index), label: columnLabel(entry) }))} onChange={setShown} />
      <figure className="chart">
        <div className="bands">
          <div className="bands__axis" style={{ height: HEIGHT }} aria-hidden>
            {densities.map((tick) => (
              <span key={tick} className="bands__energy num" style={{ top: percentY(tick) }}>
                {Math.abs(tick)}
              </span>
            ))}
          </div>
          <div className="chart__plot" style={{ height: HEIGHT }}>
            <svg viewBox={`0 0 ${WIDTH} ${HEIGHT}`} preserveAspectRatio="none" role="img" aria-label={`Density of states, ${label}: ${first.energies.length} energies from ${low} to ${high} eV`}>
              {densities.map((tick) => (
                <line key={tick} className="chart__grid" x1={0} x2={WIDTH} y1={y(tick)} y2={y(tick)} />
              ))}
              {energies.map((tick) => (
                <line key={tick} className="chart__grid" x1={x(tick)} x2={x(tick)} y1={0} y2={HEIGHT} />
              ))}
              {curves.map((curve, index) => (
                <path key={index} className={`chart__line bands__band ${index === 0 ? "chart__line--primary" : "chart__line--secondary"}`} d={densityLine(curve.energies, curve.density, x, y)} />
              ))}
              <line className="bands__fermi" x1={x(0)} x2={x(0)} y1={0} y2={HEIGHT} />
            </svg>
          </div>
          <div className="bands__corners" aria-hidden>
            {energies.map((tick) => (
              <span key={tick} className="bands__label num" style={{ left: percentX(tick) }}>
                {tick}
              </span>
            ))}
          </div>
        </div>
        <figcaption className="chart__caption">
          <span className="muted">
            {label}, in {dos.density_unit}, against the energy in eV relative to the Fermi energy ({dos.fermi_energy_ry} Ry, thin line). Tetrahedron method on{" "}
            {dos.k_points === undefined ? "the k-mesh of the cycle" : `${dos.k_points} inequivalent k-points (${dos.own_mesh === true ? "a mesh for the densities of states alone" : "the mesh of the cycle"})`}
            , smoothed as the engine was asked to{both ? "; spin down is drawn downwards" : ""}. The parts of an atom are the charge inside one of its spheres; states
            between the spheres belong to the total only.
          </span>
          {both && (
            <span className="chart__legend">
              <span className="chart__key">spin up</span>
              <span className="chart__key chart__key--secondary">spin down</span>
            </span>
          )}
        </figcaption>
      </figure>
      {short.length > 0 && asked !== undefined && (
        <div className="notice notice--warning" role="note">
          <div>
            {short.map((spin) => `The curve${spin.spin === null ? "" : ` of spin ${spin.spin === "up" ? "up" : "down"}`} ends at ${(spin.energies.at(-1) ?? 0).toFixed(2)} eV`).join("; ")}, below the{" "}
            {asked} eV asked for. Above that energy not every k-point has the next band, and the tetrahedron method (tetra, as in WIEN2k) ends a curve where the highest band that
            all k-points have begins.{" "}
            {dos.own_mesh === true
              ? `lapw1 computed eigenvalues up to ${dos.eigenvalues_above_fermi_ry ?? "?"} Ry above the Fermi energy, the most it is asked for by itself.`
              : "On the k-mesh of the cycle the eigenvalues are those of the cycle; ask for the densities of states again with k-points of their own, and lapw1 computes as many bands as the curves need."}
          </div>
        </div>
      )}
    </div>
  );
}

/** The densities of states of a calculation, as the engine wrote them into case.dos.json. */
export function DosPlot({ jobId, done }: { jobId: string; done: boolean }) {
  const load = useCallback(() => api.jobDos(jobId), [jobId]);
  const dos = useAsyncData(load);
  if (dos.data !== null) return <Plot dos={dos.data} />;
  if (dos.loading) return <LoadingState label="Reading the densities of states…" />;
  if (dos.error instanceof ApiError && dos.error.status === 404) {
    return (
      <p className="muted">
        {done ? "This calculation left no densities of states: they are made only after a cycle that converged." : "The densities of states are made after the cycle has converged."}
      </p>
    );
  }
  return <ErrorState title="The densities of states could not be read" error={dos.error} onRetry={dos.reload} />;
}
