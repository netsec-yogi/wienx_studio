import { Download } from "lucide-react";
import { Button } from "../../components/ui/Button";
import { Facts } from "../../components/ui/Panel";
import { downloadText, fileStem } from "../../lib/download";
import type { JobDetail, SurfaceFit, VolumeRecord } from "../../types/api";
import { energyTicks } from "./BandPlot";

const WIDTH = 600;
const HEIGHT = 360;

/** The points and the fit as a table for other programs: comment lines with the fit, then one row per point. */
export function surfaceCsv(fit: SurfaceFit): string {
  const lines = [
    "# Total energy against a (= b) and c: E = x1 + x2(a-x3)^2 + x4(c-x5)^2 + x6(a-x3)(c-x5), Ry and bohr",
    `# x1 = ${fit.stationary_energy}, x3 = ${fit.stationary_lattice[0]}, x5 = ${fit.stationary_lattice[2]}, x2 = ${fit.curvatures[0]}, x4 = ${fit.curvatures[1]}, x6 = ${fit.curvatures[2]}`,
    `# eigenvalues of [[x2, x6/2], [x6/2, x4]] = ${fit.eigenvalues.join(", ")}`,
    fit.minimum && fit.volume !== null && fit.ratio !== null
      ? `# minimum: V = ${fit.volume} bohr^3, c/a = ${fit.ratio}, change of V ${fit.change_percent} %, of c/a ${fit.ratio_change_percent} %`
      : "# the stationary point is not a minimum",
    `# Sigma (root of the sum of squared differences over the points less one) = ${fit.sigma} Ry`,
    "volume_change_percent,ratio_change_percent,a_bohr,c_bohr,c_over_a,volume_bohr3,energy_Ry,surface_minus_energy_Ry",
    ...fit.points.map((point) => [point.change_percent, point.ratio_change_percent, point.lattice[0], point.lattice[2], point.ratio, point.volume, point.energy, point.difference].join(",")),
  ];
  return `${lines.join("\n")}\n`;
}

/** The fitted surface as cells, the darker the higher the energy, with the calculated points and the minimum on it. */
function Plot({ fit }: { fit: SurfaceFit }) {
  const { changes_percent: xs, ratio_changes_percent: ys, energies } = fit.grid;
  const all = energies.flat();
  const lowest = Math.min(...all);
  const highest = Math.max(...all, lowest + 1e-12);
  const [x0, x1] = [xs[0] ?? 0, xs.at(-1) ?? 1];
  const [y0, y1] = [ys[0] ?? 0, ys.at(-1) ?? 1];
  // every value of the grid is the middle of its cell
  const stepX = (x1 - x0) / Math.max(xs.length - 1, 1);
  const stepY = (y1 - y0) / Math.max(ys.length - 1, 1);
  const [left, right, bottom, top] = [x0 - stepX / 2, x1 + stepX / 2, y0 - stepY / 2, y1 + stepY / 2];
  const x = (value: number) => ((value - left) / (right - left)) * WIDTH;
  const y = (value: number) => ((top - value) / (top - bottom)) * HEIGHT;
  const percentX = (value: number) => `${(((value - left) / (right - left)) * 100).toFixed(2)}%`;
  const percentY = (value: number) => `${(((top - value) / (top - bottom)) * 100).toFixed(2)}%`;
  const ticksX = energyTicks(left, right);
  const ticksY = energyTicks(bottom, top);
  const minimum = fit.minimum && fit.change_percent !== null && fit.ratio_change_percent !== null ? ([fit.change_percent, fit.ratio_change_percent] as const) : null;
  const inside = minimum !== null && minimum[0] >= left && minimum[0] <= right && minimum[1] >= bottom && minimum[1] <= top;
  return (
    <figure className="chart">
      <div className="bands">
        <div className="bands__axis" style={{ height: HEIGHT }} aria-hidden>
          {ticksY.map((tick) => (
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
            aria-label={`Total energy against the changes of volume and c/a: ${fit.points.length} calculated points and the fitted harmonic surface${fit.minimum && fit.volume !== null && fit.ratio !== null ? ` with its minimum at ${fit.volume.toFixed(3)} cubic bohr and c/a ${fit.ratio.toFixed(5)}` : ", whose stationary point is not a minimum"}`}
          >
            {ys.map((ratio, row) =>
              xs.map((volume, column) => (
                <rect
                  key={`${row}-${column}`}
                  className="surface__cell"
                  x={x(volume - stepX / 2)}
                  y={y(ratio + stepY / 2)}
                  width={WIDTH / xs.length + 0.5}
                  height={HEIGHT / ys.length + 0.5}
                  fillOpacity={(0.04 + 0.8 * (((energies[row]?.[column] ?? lowest) - lowest) / (highest - lowest))).toFixed(3)}
                />
              )),
            )}
            {inside && <line className="bands__fermi" x1={x(minimum[0])} x2={x(minimum[0])} y1={0} y2={HEIGHT} />}
            {inside && <line className="bands__fermi" x1={0} x2={WIDTH} y1={y(minimum[1])} y2={y(minimum[1])} />}
          </svg>
          {fit.points.map((point) => (
            <span
              key={`${point.change_percent}/${point.ratio_change_percent}`}
              className="eos__point"
              style={{ left: percentX(point.change_percent), top: percentY(point.ratio_change_percent) }}
              aria-hidden
            />
          ))}
        </div>
        <div className="bands__corners" aria-hidden>
          {ticksX.map((tick) => (
            <span key={tick} className="bands__label num" style={{ left: percentX(tick) }}>
              {tick}
            </span>
          ))}
        </div>
      </div>
      <figcaption className="chart__caption">
        <span className="muted">
          The fitted surface over the change of the volume (across, %) and of c/a (upwards, %), both from the structure given: the darker a cell, the higher the energy, from the
          lowest to {((highest - lowest) * 1000).toFixed(3)} mRy above it. Dots: the calculated points{inside ? "; thin lines: the minimum of the surface" : ""}.
        </span>
      </figcaption>
    </figure>
  );
}

function Points({ records, fit }: { records: readonly VolumeRecord[]; fit: SurfaceFit | null }) {
  const fitted = (record: VolumeRecord) =>
    fit?.points.find((point) => Math.abs(point.change_percent - record.change_percent) < 0.005 && Math.abs(point.ratio_change_percent - (record.ratio_change_percent ?? 0)) < 0.005);
  return (
    <div className="table-wrap table-wrap--scroll">
      <table className="table table--dense">
        <caption className="sr-only">Points of the grid</caption>
        <thead>
          <tr>
            <th scope="col" className="table__num">
              Point
            </th>
            <th scope="col" className="table__num">
              Change of V (%)
            </th>
            <th scope="col" className="table__num">
              Change of c/a (%)
            </th>
            <th scope="col" className="table__num">
              a (bohr)
            </th>
            <th scope="col" className="table__num">
              c (bohr)
            </th>
            <th scope="col" className="table__num">
              Total energy (Ry)
            </th>
            <th scope="col" className="table__num">
              Surface − energy (Ry)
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
                <td className="table__num num">{record.ratio_change_percent ?? "–"}</td>
                <td className="table__num num">{record.lattice?.[0].toFixed(6) ?? "–"}</td>
                <td className="table__num num">{record.lattice?.[2].toFixed(6) ?? "–"}</td>
                <td className="table__num num">{record.energy_text ?? record.energy ?? "–"}</td>
                <td className="table__num num">{point === undefined ? "–" : point.difference.toExponential(1)}</td>
                <td>{record.state === "finished" ? (record.refinement ? "converged (at the fitted minimum)" : "converged") : "begun"}</td>
              </tr>
            );
          })}
        </tbody>
      </table>
    </div>
  );
}

/** The grid of volumes and ratios of a calculation and the harmonic surface the engine fitted to it. */
export function SurfacePanel({ detail, live }: { detail: JobDetail; live: boolean }) {
  const records = detail.volume_records ?? [];
  const fit = detail.surface ?? null;
  if (records.length === 0) {
    return <p className="muted">{live ? "No point has been begun yet: the grid follows the initialisation." : "The calculation ended before its first point."}</p>;
  }
  const found = fit !== null && fit.minimum && fit.volume !== null && fit.volume_angstrom3 !== null && fit.ratio !== null && fit.lattice !== null && fit.lattice_angstrom !== null && fit.energy !== null;
  return (
    <div className="stack">
      {fit === null ? (
        <p className="muted">{live ? "The surface follows when every point of the grid has converged." : "The grid did not reach its last point, so nothing was fitted."}</p>
      ) : (
        <>
          <Plot fit={fit} />
          {found && fit.volume !== null && fit.volume_angstrom3 !== null && fit.ratio !== null && fit.lattice !== null && fit.lattice_angstrom !== null && fit.energy !== null ? (
            <Facts
              items={[
                {
                  label: "Volume at the minimum",
                  value: `${fit.volume.toFixed(4)} bohr³ (${fit.volume_angstrom3.toFixed(4)} Å³), ${(fit.change_percent ?? 0) >= 0 ? "+" : ""}${(fit.change_percent ?? 0).toFixed(2)} % from the volume given`,
                },
                { label: "c/a at the minimum", value: `${fit.ratio.toFixed(6)}, ${(fit.ratio_change_percent ?? 0) >= 0 ? "+" : ""}${(fit.ratio_change_percent ?? 0).toFixed(2)} % from c/a given` },
                {
                  label: "Lattice parameters at the minimum",
                  value: `${fit.lattice.map((value) => value.toFixed(5)).join(", ")} bohr (${fit.lattice_angstrom.map((value) => value.toFixed(5)).join(", ")} Å)`,
                },
                { label: "Energy at the minimum", value: `${fit.energy.toFixed(6)} Ry` },
                { label: "Curvatures x2, x4, x6", value: `${fit.curvatures.map((value) => value.toFixed(6)).join(", ")} Ry/bohr²` },
                {
                  label: "Quality of the fit",
                  value: fit.overdetermined
                    ? `Sigma ${fit.sigma.toExponential(1)} Ry, largest difference ${fit.largest_difference.toExponential(1)} Ry, ${fit.points.length} points`
                    : "six points for six parameters: the surface passes through every point, so the differences say nothing",
                },
              ]}
            />
          ) : (
            <div className="notice notice--warning" role="note">
              <div>
                The stationary point of the fitted surface is not a minimum (eigenvalues {fit.eigenvalues.map((value) => value.toExponential(2)).join(" and ")} Ry/bohr²; both have to be
                positive): the energies do not curve upwards in every direction on this grid. A grid around the minimum, or better converged energies, are needed.
              </div>
            </div>
          )}
          {found && !fit.bracketed && (
            <div className="notice notice--warning" role="note">
              <div>The minimum of the surface lies outside the volumes and ratios calculated: it is extrapolated, and a harmonic surface extrapolates badly. A grid around it is needed.</div>
            </div>
          )}
          {fit.final && found && !fit.settled && (
            <div className="notice notice--warning" role="note">
              <div>
                The point calculated last is not the minimum of the surface within {fit.tolerance_percent} % of the volume and {fit.ratio_tolerance_percent} % of c/a: the calculation is
                not left at the minimum. More refinements, or a grid around the minimum, bring it there.
              </div>
            </div>
          )}
          <p className="muted">
            {fit.final ? "" : "A fit of the grid so far; a calculation at its minimum follows. "}
            The surface is the harmonic form that parabolfit_lapw and eosfit6 of WIEN2k fit, E = x1 + x2(a−x3)² + x4(c−x5)² + x6(a−x3)(c−x5), found here directly as the least-squares
            solution. It has no odd or higher terms, so it describes the energies only in a narrow range around the minimum: on a wide grid the differences in the table show it. It
            gives no bulk modulus; a series of volumes at the c/a found here does.
          </p>
          <div>
            <Button variant="secondary" icon={<Download size={15} aria-hidden />} onClick={() => downloadText(`${fileStem(detail.job.name, "calculation")}-surface.csv`, surfaceCsv(fit), "text/csv")}>
              Export points and fit (CSV)
            </Button>
          </div>
        </>
      )}
      <Points records={records} fit={fit} />
    </div>
  );
}
