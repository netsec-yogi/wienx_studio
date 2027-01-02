import { Download } from "lucide-react";
import { useState } from "react";
import { Button } from "../../components/ui/Button";
import { SelectField } from "../../components/ui/Field";
import { Facts } from "../../components/ui/Panel";
import { downloadText, fileStem } from "../../lib/download";
import type { GeometryRecord, JobDetail, RelaxationRecord } from "../../types/api";

const WIDTH = 600;
const HEIGHT = 220;

/** One mRy/bohr in eV/Å (1 Ry = 13.605693123 eV, 1 bohr = 0.529177210903 Å). */
export const EV_ANGSTROM_PER_MRY_BOHR = 0.025711034;

const METHODS: Record<string, string> = { bfgs: "BFGS", lbfgs: "L-BFGS", cg: "conjugate gradients" };

/** The threshold in eV/Å that the options of the calculation name (-fmax in mRy/bohr), if they do. */
export function thresholdOf(options: readonly string[] | null | undefined): number | null {
  const at = options?.indexOf("-fmax") ?? -1;
  const value = at < 0 ? Number.NaN : Number(options?.[at + 1]);
  return Number.isFinite(value) && value > 0 ? value * EV_ANGSTROM_PER_MRY_BOHR : null;
}

/** The geometries as a table for other programs: one row per finished geometry. */
export function geometriesCsv(records: readonly GeometryRecord[]): string {
  const finished = records.filter((record) => record.state === "finished");
  const series = finished.some((record) => record.volume !== undefined);
  const lines = [
    "# optimization of the atomic positions: total energy and largest force on an atom that may move, per geometry",
    `${series ? "volume," : ""}geometry,energy_Ry,largest_force_mRy_per_bohr,largest_force_eV_per_angstrom,largest_step_bohr,below_threshold`,
    ...finished.map((record) =>
      [...(series ? [record.volume ?? ""] : []), record.number, record.energy_text ?? record.energy ?? "", record.largest_force ?? "", record.largest_force_ev_angstrom ?? "", record.displacement, record.converged === true ? "yes" : "no"].join(","),
    ),
  ];
  return `${lines.join("\n")}\n`;
}

function Plot({ records, threshold }: { records: readonly GeometryRecord[]; threshold: number | null }) {
  const points = records
    .filter((record) => record.state === "finished" && record.largest_force_ev_angstrom !== undefined && record.largest_force_ev_angstrom > 0)
    .map((record) => ({ n: record.number, value: record.largest_force_ev_angstrom ?? 0 }));
  if (points.length === 0) return null;
  const logs = [...points.map((point) => Math.log10(point.value)), ...(threshold === null ? [] : [Math.log10(threshold)])];
  const top = Math.ceil(Math.max(...logs) + 1e-9);
  const bottom = Math.min(Math.floor(Math.min(...logs) - 1e-9), top - 1);
  const span = top - bottom;
  const first = points[0]?.n ?? 1;
  const last = Math.max(points.at(-1)?.n ?? first, first + 1);
  const fraction = (n: number) => (n - first) / (last - first);
  const height = (log: number) => (top - log) / span;
  const line = points.map((point, index) => `${index === 0 ? "M" : "L"}${(fraction(point.n) * WIDTH).toFixed(1)},${(height(Math.log10(point.value)) * HEIGHT).toFixed(1)}`).join("");
  const decades = Array.from({ length: span - 1 }, (_, index) => bottom + index + 1);
  return (
    <figure className="chart">
      <div className="chart__plot" style={{ height: HEIGHT }}>
        <span className="chart__tick chart__tick--top num">
          10<sup>{top}</sup> eV/Å
        </span>
        <span className="chart__tick chart__tick--bottom num">
          10<sup>{bottom}</sup> eV/Å
        </span>
        <svg
          viewBox={`0 0 ${WIDTH} ${HEIGHT}`}
          preserveAspectRatio="none"
          role="img"
          aria-label={`Largest force per geometry, logarithmic scale: ${points.length} ${points.length === 1 ? "geometry" : "geometries"}, the last at ${(points.at(-1)?.value ?? 0).toFixed(4)} eV/Å${threshold === null ? "" : `, threshold ${threshold.toFixed(4)} eV/Å`}`}
        >
          {decades.map((decade) => (
            <line key={decade} className="chart__grid" x1={0} x2={WIDTH} y1={height(decade) * HEIGHT} y2={height(decade) * HEIGHT} />
          ))}
          {threshold !== null && <line className="bands__fermi" x1={0} x2={WIDTH} y1={height(Math.log10(threshold)) * HEIGHT} y2={height(Math.log10(threshold)) * HEIGHT} />}
          <path d={line} className="chart__line chart__line--primary" />
        </svg>
        {points.map((point) => (
          <span key={point.n} className="eos__point" style={{ left: `${(fraction(point.n) * 100).toFixed(2)}%`, top: `${(height(Math.log10(point.value)) * 100).toFixed(2)}%` }} aria-hidden />
        ))}
      </div>
      <figcaption className="chart__caption">
        <span className="muted">
          Largest total force on an atom that may move, geometries {first} to {points.at(-1)?.n ?? first}, logarithmic scale{threshold === null ? "" : "; dotted line: the threshold"}. Only
          geometries whose cycle ended with total forces are drawn.
        </span>
      </figcaption>
    </figure>
  );
}

function Geometries({ records, series }: { records: readonly GeometryRecord[]; series: boolean }) {
  const first = (record: GeometryRecord) => records.find((other) => other.volume === record.volume && other.state === "finished" && other.energy !== undefined)?.energy;
  return (
    <div className="table-wrap table-wrap--scroll">
      <table className="table table--dense">
        <caption className="sr-only">Geometries of the optimization</caption>
        <thead>
          <tr>
            {series && (
              <th scope="col" className="table__num">
                Volume
              </th>
            )}
            <th scope="col" className="table__num">
              Geometry
            </th>
            <th scope="col" className="table__num">
              Total energy (Ry)
            </th>
            <th scope="col" className="table__num">
              Change from the first (mRy)
            </th>
            <th scope="col" className="table__num">
              Largest force (eV/Å)
            </th>
            <th scope="col" className="table__num">
              Largest force (mRy/bohr)
            </th>
            <th scope="col" className="table__num">
              Largest step to it (bohr)
            </th>
            <th scope="col">State</th>
          </tr>
        </thead>
        <tbody>
          {records.map((record) => {
            const start = first(record);
            return (
              <tr key={`${record.volume ?? 0}-${record.number}`}>
                {series && <td className="table__num num">{record.volume ?? "–"}</td>}
                <th scope="row" className="table__num num">
                  {record.number}
                </th>
                <td className="table__num num">{record.energy_text ?? record.energy ?? "–"}</td>
                <td className="table__num num">{record.energy === undefined || start === undefined ? "–" : ((record.energy - start) * 1000).toFixed(3)}</td>
                <td className="table__num num">{record.largest_force_ev_angstrom?.toFixed(4) ?? "–"}</td>
                <td className="table__num num">{record.largest_force?.toFixed(3) ?? "–"}</td>
                <td className="table__num num">{record.displacement.toFixed(4)}</td>
                <td>{record.state === "started" ? "begun" : record.converged === true ? "forces below the threshold" : "calculated"}</td>
              </tr>
            );
          })}
        </tbody>
      </table>
    </div>
  );
}

function Positions({ relaxation }: { relaxation: RelaxationRecord }) {
  return (
    <div className="table-wrap table-wrap--scroll">
      <table className="table table--dense">
        <caption className="sr-only">Atomic positions of the last geometry</caption>
        <thead>
          <tr>
            <th scope="col" className="table__num">
              Atom of the cell
            </th>
            <th scope="col" className="table__num">
              x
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
          {relaxation.positions.map((position, index) => (
            // the atoms have no other identity than their place in the struct file
            <tr key={index}>
              <th scope="row" className="table__num num">
                {index + 1}
              </th>
              {position.map((value, axis) => (
                <td key={axis} className="table__num num">
                  {value.toFixed(8)}
                </td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

/** The geometries of an optimization of the atomic positions: force history, energies and the last positions. */
export function PositionsPanel({ detail, live }: { detail: JobDetail; live: boolean }) {
  const records = detail.geometry_records ?? [];
  const relaxation = detail.relaxation ?? null;
  const volumes = [...new Set(records.map((record) => record.volume).filter((volume) => volume !== undefined))];
  const [chosen, setChosen] = useState<number | null>(null);
  if (records.length === 0) {
    return <p className="muted">{live ? "No geometry has been begun yet: the optimization follows the initialisation." : "The calculation ended before its first geometry."}</p>;
  }
  const series = volumes.length > 0;
  const shown = chosen ?? volumes.at(-1) ?? null;
  const drawn = series ? records.filter((record) => record.volume === shown) : records;
  const threshold = relaxation?.threshold_ev_angstrom ?? thresholdOf(detail.job.position_options);
  const finished = drawn.filter((record) => record.state === "finished");
  const last = finished.at(-1);
  // the summary of the engine belongs to the volume it was written for
  const summary = relaxation !== null && (!series || relaxation.volume === shown) ? relaxation : null;
  // the mean of the calculated forces over all atoms, which the engine records when no atom is held
  const meanForce = last?.net_force ?? null;
  const reached = summary?.converged ?? last?.converged === true;
  // what the series varies: the volume, the ratio c/a, or both on a grid
  const options = detail.job.volume_options ?? [];
  const point = options[0] === "-coa" || options[0] === "-boa" ? "Ratio" : options.includes("-coa") ? "Point" : "Volume";
  return (
    <div className="stack">
      {volumes.length > 1 && (
        <SelectField
          label={`${point} of the series`}
          value={String(shown)}
          options={volumes.map((volume) => ({ value: String(volume), label: `${point} ${volume}` }))}
          onChange={(value) => setChosen(Number(value))}
          hint={`The positions are optimized anew at every ${point.toLowerCase()}; the picture and the facts are those of the ${point.toLowerCase()} chosen.`}
        />
      )}
      <Plot records={drawn} threshold={threshold} />
      <Facts
        items={[
          {
            label: "Result",
            value: reached
              ? "The forces are below the threshold: the positions are optimized."
              : live
                ? "The optimization is running."
                : last === undefined
                  ? "No geometry was finished."
                  : "The forces are not below the threshold: the optimization ended before."
          },
          { label: "Method", value: METHODS[summary?.method ?? detail.job.position_options?.[1] ?? ""] ?? "–" },
          { label: "Threshold for the largest force", value: threshold === null ? "–" : `${threshold.toFixed(4)} eV/Å (${(threshold / EV_ANGSTROM_PER_MRY_BOHR).toFixed(3)} mRy/bohr)` },
          {
            label: "Largest force of the last geometry",
            value: last?.largest_force_ev_angstrom === undefined || last.largest_force === undefined ? "–" : `${last.largest_force_ev_angstrom.toFixed(4)} eV/Å (${last.largest_force.toFixed(3)} mRy/bohr)`,
          },
          { label: "Geometries calculated", value: String(finished.length) },
          ...(summary === null ? [] : [{ label: "Energy gained since the first geometry", value: `${(-summary.energy_change * 1000).toFixed(3)} mRy` }]),
          ...(summary !== null && summary.fixed.length > 0 ? [{ label: "Atoms held in place", value: summary.fixed.join(", ") }] : []),
          ...(meanForce !== null && Math.hypot(...meanForce) >= 0.0005
            ? [{ label: "Mean force on all atoms, not followed", value: `${meanForce.map((value) => value.toFixed(3)).join(", ")} mRy/bohr` }]
            : []),
        ]}
      />
      {last?.net_force_large === true && last.net_force_size != null && threshold !== null && (
        <div className="notice notice--warning" role="note">
          <div>
            The mean force on all atoms ({last.net_force_size.toFixed(3)} mRy/bohr) is larger than the threshold ({(threshold / EV_ANGSTROM_PER_MRY_BOHR).toFixed(3)} mRy/bohr). It is
            an error that every calculated force shares, so the forces are not known as well as the threshold asks{reached ? ", and that they are below it says less than it seems to" : ""}
            . A denser k-mesh, a larger RKmax or a tighter convergence of the cycle make them more precise; otherwise a larger threshold is the honest one.
          </div>
        </div>
      )}
      <p className="muted">
        The test of the forces is its own: a geometry counts only when its cycle has converged in energy and charge and its total forces (with the valence part, which only then is
        calculated) have settled; the positions count as optimized when the largest of these forces is below the threshold. When no atom is held, the mean of the forces over all
        atoms of the cell is taken off first: the energy does not change when all atoms move together, so that mean is an error of the forces, and along a polar axis it would
        otherwise push the whole crystal. The symmetry of the structure is kept, and the cell is not
        changed. The struct file of the last geometry is case.struct among the files, the one the optimization started from case_start.struct.
      </p>
      <div>
        <Button variant="secondary" icon={<Download size={15} aria-hidden />} onClick={() => downloadText(`${fileStem(detail.job.name, "calculation")}-geometries.csv`, geometriesCsv(records), "text/csv")}>
          Export geometries (CSV)
        </Button>
      </div>
      <Geometries records={records} series={series} />
      {summary !== null && (
        <>
          <h3>Positions of the last geometry</h3>
          <p className="muted">In the coordinates of the struct file, every atom of the cell in its order there.</p>
          <Positions relaxation={summary} />
        </>
      )}
    </div>
  );
}
