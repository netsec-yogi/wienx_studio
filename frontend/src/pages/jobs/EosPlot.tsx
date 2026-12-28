import { Download } from "lucide-react";
import { Button } from "../../components/ui/Button";
import { Facts } from "../../components/ui/Panel";
import { downloadText, fileStem } from "../../lib/download";
import type { EquationOfState, JobDetail, VolumeRecord } from "../../types/api";
import { energyTicks } from "./BandPlot";

const WIDTH = 600;
const HEIGHT = 320;

/** One SVG path through the points of the fitted curve. */
export function curveLine(curve: readonly (readonly [number, number])[], x: (volume: number) => number, y: (energy: number) => number): string {
  return curve.map(([volume, energy], index) => `${index === 0 ? "M" : "L"}${x(volume).toFixed(1)},${y(energy).toFixed(1)}`).join("");
}

/** The points and the fit as a table for other programs: comment lines with the fit, then one row per volume. */
export function eosCsv(eos: EquationOfState): string {
  const lines = [
    `# Birch-Murnaghan equation of state, order ${eos.order}`,
    `# V0 = ${eos.volume} bohr^3, E0 = ${eos.energy} Ry, B0 = ${eos.bulk_modulus_gpa} GPa, B0' = ${eos.derivative}`,
    `# a, b, c at V0 = ${eos.lattice.join(", ")} bohr`,
    `# root mean square difference between the energies and the curve = ${eos.residual} Ry`,
    "change_percent,volume_bohr3,energy_Ry,curve_minus_energy_Ry,pressure_GPa",
    ...eos.points.map((point) => [point.change_percent, point.volume, point.energy, point.difference, point.pressure_gpa].join(",")),
  ];
  return `${lines.join("\n")}\n`;
}

function Plot({ eos }: { eos: EquationOfState }) {
  // energies in mRy above the fitted minimum: the differences are what the picture is about
  const relative = (energy: number) => (energy - eos.energy) * 1000;
  const volumes = eos.curve.map(([volume]) => volume);
  const low = Math.min(...volumes);
  const high = Math.max(...volumes);
  const values = [...eos.curve.map(([, energy]) => relative(energy)), ...eos.points.map((point) => relative(point.energy))];
  const bottom = Math.min(0, ...values);
  const top = Math.max(...values, bottom + 1e-6) * 1.05;
  const x = (volume: number) => ((volume - low) / (high - low)) * WIDTH;
  const y = (value: number) => ((top - value) / (top - bottom)) * HEIGHT;
  const percentX = (volume: number) => `${(((volume - low) / (high - low)) * 100).toFixed(2)}%`;
  const percentY = (value: number) => `${(((top - value) / (top - bottom)) * 100).toFixed(2)}%`;
  const energies = energyTicks(bottom, top);
  const ticks = energyTicks(low, high);
  const inside = eos.volume >= low && eos.volume <= high;
  return (
    <figure className="chart">
      <div className="bands">
        <div className="bands__axis" style={{ height: HEIGHT }} aria-hidden>
          {energies.map((tick) => (
            <span key={tick} className="bands__energy num" style={{ top: percentY(tick) }}>
              {tick}
            </span>
          ))}
        </div>
        <div className="chart__plot" style={{ height: HEIGHT }}>
          <svg
            viewBox={`0 0 ${WIDTH} ${HEIGHT}`}
            preserveAspectRatio="none"
            role="img"
            aria-label={`Total energy against volume: ${eos.points.length} calculated volumes and the fitted Birch-Murnaghan curve with its minimum at ${eos.volume.toFixed(3)} cubic bohr`}
          >
            {energies.map((tick) => (
              <line key={tick} className="chart__grid" x1={0} x2={WIDTH} y1={y(tick)} y2={y(tick)} />
            ))}
            {ticks.map((tick) => (
              <line key={tick} className="chart__grid" x1={x(tick)} x2={x(tick)} y1={0} y2={HEIGHT} />
            ))}
            <path className="chart__line chart__line--primary" d={curveLine(eos.curve, x, (energy) => y(relative(energy)))} />
            {inside && <line className="bands__fermi" x1={x(eos.volume)} x2={x(eos.volume)} y1={0} y2={HEIGHT} />}
          </svg>
          {eos.points.map((point) => (
            <span key={point.change_percent} className="eos__point" style={{ left: percentX(point.volume), top: percentY(relative(point.energy)) }} aria-hidden />
          ))}
        </div>
        <div className="bands__corners" aria-hidden>
          {ticks.map((tick) => (
            <span key={tick} className="bands__label num" style={{ left: percentX(tick) }}>
              {tick}
            </span>
          ))}
        </div>
      </div>
      <figcaption className="chart__caption">
        <span className="muted">
          Total energy in mRy above the fitted minimum, against the volume of the cell in bohr³. Dots: the calculated volumes; line: the Birch–Murnaghan form of order{" "}
          {eos.order} fitted to them by the engine{inside ? "; thin line: its minimum" : ""}.
        </span>
      </figcaption>
    </figure>
  );
}

function Volumes({ records, eos }: { records: readonly VolumeRecord[]; eos: EquationOfState | null }) {
  const fitted = (record: VolumeRecord) => eos?.points.find((point) => Math.abs(point.change_percent - record.change_percent) < 0.005);
  return (
    <div className="table-wrap table-wrap--scroll">
      <table className="table table--dense">
        <caption className="sr-only">Volumes of the series</caption>
        <thead>
          <tr>
            <th scope="col" className="table__num">
              Volume
            </th>
            <th scope="col" className="table__num">
              Change (%)
            </th>
            <th scope="col" className="table__num">
              Volume (bohr³)
            </th>
            <th scope="col" className="table__num">
              Total energy (Ry)
            </th>
            <th scope="col" className="table__num">
              Curve − energy (Ry)
            </th>
            <th scope="col" className="table__num">
              Pressure of the curve (GPa)
            </th>
            <th scope="col">State</th>
          </tr>
        </thead>
        <tbody>
          {records.map((record) => {
            const point = fitted(record);
            return (
              <tr key={record.number}>
                <th scope="row" className="table__num num">
                  {record.number}
                </th>
                <td className="table__num num">{record.change_percent}</td>
                <td className="table__num num">{record.volume ?? "–"}</td>
                <td className="table__num num">{record.energy_text ?? record.energy ?? "–"}</td>
                <td className="table__num num">{point === undefined ? "–" : point.difference.toExponential(1)}</td>
                <td className="table__num num">{point === undefined ? "–" : point.pressure_gpa.toFixed(2)}</td>
                <td>{record.state === "finished" ? (record.refinement ? "converged (at the fitted minimum)" : "converged") : "begun"}</td>
              </tr>
            );
          })}
        </tbody>
      </table>
    </div>
  );
}

/** The series of volumes of a calculation and the equation of state the engine fitted to it. */
export function EosPanel({ detail, live }: { detail: JobDetail; live: boolean }) {
  const records = detail.volume_records ?? [];
  const eos = detail.eos ?? null;
  if (records.length === 0) {
    return <p className="muted">{live ? "No volume has been begun yet: the series follows the initialisation." : "The calculation ended before its first volume."}</p>;
  }
  return (
    <div className="stack">
      {eos === null ? (
        <p className="muted">{live ? "The fit follows when every volume of the series has converged." : "The series did not reach its last volume, so nothing was fitted."}</p>
      ) : (
        <>
          <Plot eos={eos} />
          <Facts
            items={[
              {
                label: "Volume at the minimum, V0",
                value: `${eos.volume.toFixed(4)} bohr³ (${eos.volume_angstrom3.toFixed(4)} Å³), ${eos.change_percent >= 0 ? "+" : ""}${eos.change_percent.toFixed(2)} % from the volume given`,
              },
              { label: "Lattice parameters at V0", value: `${eos.lattice.map((value) => value.toFixed(5)).join(", ")} bohr (${eos.lattice_angstrom.map((value) => value.toFixed(5)).join(", ")} Å)` },
              { label: "Energy at the minimum, E0", value: `${eos.energy.toFixed(6)} Ry` },
              { label: "Bulk modulus, B0", value: `${eos.bulk_modulus_gpa.toFixed(2)} GPa` },
              { label: "Its pressure derivative, B0′", value: eos.order === 2 ? "4 (fixed by the second order)" : eos.derivative.toFixed(3) },
              {
                label: "Quality of the fit",
                value: `root mean square difference ${eos.residual.toExponential(1)} Ry, largest ${eos.largest_difference.toExponential(1)} Ry, ${eos.points.length} volumes`,
              },
            ]}
          />
          {!eos.bracketed && (
            <div className="notice notice--warning" role="note">
              <div>The minimum of the curve lies outside the volumes calculated: it is extrapolated. A series around {eos.volume.toFixed(1)} bohr³ gives a minimum that can be relied on.</div>
            </div>
          )}
          {eos.final && !eos.settled && (
            <div className="notice notice--warning" role="note">
              <div>
                The volume calculated last is not the minimum of the fit within {eos.tolerance_percent} %: the calculation is left at {records.at(-1)?.change_percent} % and not at the
                minimum. More refinements, or a series around the minimum, bring it there.
              </div>
            </div>
          )}
          <p className="muted">
            {eos.final ? "" : "A fit of the volumes so far; a calculation at its minimum follows. "}
            The differences between curve and energies show how far the cycles were converged: a bulk modulus needs energies converged well below them. Sphere radii, k-mesh and
            plane-wave limits are those of the initialisation at all volumes, as in WIEN2k. The bulk modulus uses 1 Ry/bohr³ = 14710.5 GPa (eosfit of WIEN2k: 14703.6).
          </p>
          <div>
            <Button variant="secondary" icon={<Download size={15} aria-hidden />} onClick={() => downloadText(`${fileStem(detail.job.name, "calculation")}-eos.csv`, eosCsv(eos), "text/csv")}>
              Export volumes and fit (CSV)
            </Button>
          </div>
        </>
      )}
      <Volumes records={records} eos={eos} />
    </div>
  );
}
