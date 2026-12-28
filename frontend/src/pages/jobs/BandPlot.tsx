import { useCallback } from "react";
import { ErrorState, LoadingState } from "../../components/ui/States";
import { useAsyncData } from "../../lib/useAsyncData";
import { api, ApiError } from "../../services/api";
import type { BandStructure, BandsOfSpin } from "../../types/api";

const WIDTH = 600;
const HEIGHT = 380;
const GREEK: Record<string, string> = { GAMMA: "Γ", DELTA: "Δ", LAMBDA: "Λ", SIGMA: "Σ" };

/** The name of a corner as it is shown: Greek letters for their names; the marks ' of an image of a corner are kept. */
export function cornerName(label: string): string {
  const marks = /'*$/.exec(label)?.[0] ?? "";
  const base = label.slice(0, label.length - marks.length);
  return (GREEK[base.toUpperCase()] ?? base) + marks;
}

/** Round steps of the energy axis: 1, 2 or 5 times a power of ten, about six of them. */
export function energyTicks(low: number, high: number): number[] {
  const span = high - low;
  if (!(span > 0)) return [];
  const rough = span / 6;
  const power = 10 ** Math.floor(Math.log10(rough));
  const step = [1, 2, 5, 10].map((factor) => factor * power).find((candidate) => candidate >= rough) ?? 10 * power;
  const ticks: number[] = [];
  for (let n = Math.ceil(low / step); n * step <= high + step * 1e-9; n += 1) ticks.push(Number((n * step).toPrecision(12)));
  return ticks;
}

/** One SVG path for a band: a new stroke begins after every k-point at which the path jumps. */
export function bandLine(energies: readonly number[], x: (index: number) => number, y: (energy: number) => number, jumps: readonly number[]): string {
  return energies.map((energy, index) => `${index === 0 || jumps.includes(index - 1) ? "M" : "L"}${x(index).toFixed(1)},${y(energy).toFixed(1)}`).join("");
}

/**
 * One SVG path for the lines that leave a band: from each k-point to the band of the next k-point that the
 * irreducible representations join it to, which need not be the band of the same number.
 */
export function bandSegments(
  bands: readonly (readonly number[])[],
  band: number,
  links: readonly (readonly (number | null)[])[],
  x: (index: number) => number,
  y: (energy: number) => number,
): string {
  let d = "";
  links.forEach((line, index) => {
    const target = line[band] ?? null;
    const from = bands[band]?.[index];
    const to = target === null ? undefined : bands[target]?.[index + 1];
    if (from === undefined || to === undefined) return;
    d += `M${x(index).toFixed(1)},${y(from).toFixed(1)}L${x(index + 1).toFixed(1)},${y(to).toFixed(1)}`;
  });
  return d;
}

/**
 * The irreducible representations at the named k-points of the path: per corner its point group and the levels
 * inside the window from the lowest, bands of one level and one name together.
 */
export function cornerSymmetry(spin: BandsOfSpin, window: readonly [number, number]): { label: string; group: string; levels: { energy: number; name: string; bands: number }[] }[] {
  const symmetry = spin.symmetry ?? null;
  if (symmetry === null) return [];
  const rows: { label: string; group: string; levels: { energy: number; name: string; bands: number }[] }[] = [];
  spin.ticks.forEach((tick) => {
    const index = spin.distance.indexOf(tick.distance);
    const at = symmetry[index];
    if (tick.label === "" || index < 0 || at === undefined) return;
    const levels: { energy: number; name: string; bands: number }[] = [];
    spin.bands.forEach((energies, band) => {
      const energy = energies[index];
      const name = at.labels[band] ?? "";
      if (energy === undefined || energy < window[0] || energy > window[1]) return;
      const last = levels.at(-1);
      if (last !== undefined && last.name === name && Math.abs(last.energy - energy) < 1e-3) last.bands += 1;
      else levels.push({ energy, name, bands: 1 });
    });
    rows.push({ label: cornerName(tick.label), group: at.group, levels });
  });
  return rows;
}

const CLASSES = 8;

/**
 * The points of weighted bands, sorted into eight sizes: for each size one SVG path of strokes without length,
 * which round line ends draw as dots of that diameter in pixels. States with less than a fiftieth of the
 * charge and energies outside the window get no dot.
 */
export function weightDots(
  bands: readonly (readonly number[])[],
  weights: readonly (readonly number[])[],
  x: (index: number) => number,
  y: (energy: number) => number,
  window: readonly [number, number],
): { diameter: number; d: string }[] {
  const paths: string[] = Array.from({ length: CLASSES }, () => "");
  bands.forEach((energies, band) => {
    energies.forEach((energy, index) => {
      const weight = weights[band]?.[index] ?? 0;
      if (!(weight >= 0.02) || energy < window[0] || energy > window[1]) return;
      const size = Math.min(CLASSES, Math.ceil(weight * CLASSES));
      paths[size - 1] = `${paths[size - 1] ?? ""}M${x(index).toFixed(1)},${y(energy).toFixed(1)}h0`;
    });
  });
  return paths.map((d, index) => ({ diameter: 2 + 1.75 * (index + 1), d })).filter((entry) => entry.d !== "");
}

/** In words what weights the bands: "p charge of atom 1". */
export function weightLabel(weight: { atoms: number[]; part: string }): string {
  const part = weight.part === "tot" ? "whole" : weight.part;
  return `${part} charge of atom${weight.atoms.length > 1 ? "s" : ""} ${weight.atoms.join(", ")}`;
}

/** The corners of the path with their positions; the two ends of a jump share one label. */
export function cornerLabels(spin: BandsOfSpin): { distance: number; label: string }[] {
  const jumpEnds = new Set(spin.jumps.map((index) => spin.distance[index]));
  const labels: { distance: number; label: string }[] = [];
  const name = cornerName;
  for (let i = 0; i < spin.ticks.length; i += 1) {
    const tick = spin.ticks[i];
    const next = spin.ticks[i + 1];
    if (tick === undefined) continue;
    if (next !== undefined && jumpEnds.has(tick.distance)) {
      labels.push({ distance: (tick.distance + next.distance) / 2, label: `${name(tick.label)} | ${name(next.label)}` });
      i += 1;
    } else {
      labels.push({ distance: tick.distance, label: name(tick.label) });
    }
  }
  return labels;
}

function Plot({ bands }: { bands: BandStructure }) {
  const first = bands.spins[0];
  if (first === undefined || first.distance.length < 2) return <p className="muted">The engine wrote no bands.</p>;
  const [low, high] = bands.window;
  const end = first.distance.at(-1) ?? 1;
  const y = (energy: number) => ((high - energy) / (high - low)) * HEIGHT;
  const percentY = (energy: number) => `${(((high - energy) / (high - low)) * 100).toFixed(2)}%`;
  const percentX = (distance: number) => `${((distance / end) * 100).toFixed(2)}%`;
  const ticks = energyTicks(low, high);
  const count = first.bands.length;
  const weighted = (bands.weight ?? null) !== null && bands.spins.some((spin) => (spin.weights ?? null) !== null) ? (bands.weight ?? null) : null;
  const largest = Math.max(0, ...bands.spins.flatMap((spin) => (spin.weights ?? []).flat()));
  const bySymmetry = bands.spins.every((spin) => (spin.links ?? null) !== null);
  const corners = bands.spins.map((spin) => ({ spin: spin.spin, rows: cornerSymmetry(spin, bands.window) })).filter((entry) => entry.rows.length > 0);
  return (
    <figure className="chart">
      <div className="bands">
        <div className="bands__axis" style={{ height: HEIGHT }} aria-hidden>
          {ticks.map((tick) => (
            <span key={tick} className="bands__energy num" style={{ top: percentY(tick) }}>
              {tick}
            </span>
          ))}
        </div>
        <div className="chart__plot" style={{ height: HEIGHT }}>
          <svg viewBox={`0 0 ${WIDTH} ${HEIGHT}`} preserveAspectRatio="none" role="img" aria-label={`Band structure: ${count} bands along the path, energies in ${bands.unit}`}>
            {ticks.map((tick) => (
              <line key={tick} className="chart__grid" x1={0} x2={WIDTH} y1={y(tick)} y2={y(tick)} />
            ))}
            {first.ticks.map((tick, index) => (
              <line key={index} className="chart__grid bands__corner" x1={(tick.distance / end) * WIDTH} x2={(tick.distance / end) * WIDTH} y1={0} y2={HEIGHT} />
            ))}
            {bands.spins.map((spin, which) =>
              spin.bands.map((energies, band) => (
                <path
                  key={`${which}-${band}`}
                  className={`chart__line bands__band ${which === 0 ? "chart__line--primary" : "chart__line--secondary"}`}
                  d={
                    (spin.links ?? null) === null
                      ? bandLine(energies, (index) => ((spin.distance[index] ?? 0) / end) * WIDTH, y, spin.jumps)
                      : bandSegments(spin.bands, band, spin.links ?? [], (index) => ((spin.distance[index] ?? 0) / end) * WIDTH, y)
                  }
                />
              )),
            )}
            {bands.spins.map((spin, which) =>
              weightDots(spin.bands, spin.weights ?? [], (index) => ((spin.distance[index] ?? 0) / end) * WIDTH, y, bands.window).map((dots) => (
                <path key={`${which}-w${dots.diameter}`} className={`bands__weight ${which === 0 ? "bands__weight--primary" : "bands__weight--secondary"}`} strokeWidth={dots.diameter} d={dots.d} />
              )),
            )}
            <line className="bands__fermi" x1={0} x2={WIDTH} y1={y(bands.fermi_level)} y2={y(bands.fermi_level)} />
          </svg>
        </div>
        <div className="bands__corners" aria-hidden>
          {cornerLabels(first).map((corner, index) => (
            <span key={index} className="bands__label" style={{ left: percentX(corner.distance) }}>
              {corner.label}
            </span>
          ))}
        </div>
      </div>
      <figcaption className="chart__caption">
        <span className="muted">
          {count} bands at {first.distance.length} k-points, bands {first.first_band} to {first.first_band + count - 1}. Energies in {bands.unit}
          {bands.unit === "eV" ? `, relative to the Fermi energy of the cycle (${bands.fermi_energy_ry} Ry, thin line)` : "; the thin line is the Fermi energy"}. Only
          computed eigenvalues are drawn, joined by straight lines
          {bySymmetry
            ? " that follow the irreducible representations of the states: bands of different symmetry cross, bands of the same symmetry do not."
            : " in the order of their energy."}
          {weighted !== null &&
            ` The dots grow with the ${weightLabel(weighted)} inside its sphere, in eight steps up to the whole state; the largest share here is ${largest.toFixed(3)}.`}
        </span>
        {bands.spins.length > 1 && (
          <span className="chart__legend">
            <span className="chart__key">spin up</span>
            <span className="chart__key chart__key--secondary">spin down</span>
          </span>
        )}
      </figcaption>
      {corners.length > 0 && (
        <details className="bands__symmetry">
          <summary>Irreducible representations at the corners of the path</summary>
          <p className="muted">
            Names as the program irrep of WIEN2k gives them, in the numbering of Koster et al. (G1, G2, …; + even and − odd under inversion), for the point group of each
            k-point; the number of bands of a level is in brackets where it is more than one. Which name a representation gets can depend on the choice of the axes. No
            name: the level could not be told (at some k-points on the surface of the zone of a crystal with screw axes or glide planes no names are given at all).
          </p>
          {corners.map((entry) => (
            <table key={entry.spin ?? "one"} className="table">
              <caption>{entry.spin === null ? "Levels inside the window, from the lowest" : `Spin ${entry.spin === "up" ? "up" : "down"}: levels inside the window, from the lowest`}</caption>
              <thead>
                <tr>
                  <th scope="col">k-point</th>
                  <th scope="col">Point group</th>
                  <th scope="col">Levels ({bands.unit})</th>
                </tr>
              </thead>
              <tbody>
                {entry.rows.map((row, index) => (
                  <tr key={index}>
                    <th scope="row">{row.label}</th>
                    <td>{row.group}</td>
                    <td className="num">
                      {row.levels.map((level) => `${level.energy.toFixed(2)} ${level.name === "" ? "–" : level.name}${level.bands > 1 ? ` (${level.bands})` : ""}`).join(", ")}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          ))}
        </details>
      )}
    </figure>
  );
}

/** The band structure of a calculation, as the engine wrote it into case.bands.json. */
export function BandPlot({ jobId, done }: { jobId: string; done: boolean }) {
  const load = useCallback(() => api.jobBands(jobId), [jobId]);
  const bands = useAsyncData(load);
  if (bands.data !== null) return <Plot bands={bands.data} />;
  if (bands.loading) return <LoadingState label="Reading the band structure…" />;
  if (bands.error instanceof ApiError && bands.error.status === 404) {
    return (
      <p className="muted">
        {done ? "This calculation left no band structure: the bands are made only after a cycle that converged." : "The band structure is made after the cycle has converged."}
      </p>
    );
  }
  return <ErrorState title="The band structure could not be read" error={bands.error} onRetry={bands.reload} />;
}
