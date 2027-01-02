import { Download } from "lucide-react";
import { Button } from "../../components/ui/Button";
import { Facts } from "../../components/ui/Panel";
import { downloadText, fileStem } from "../../lib/download";
import type { JobDetail, ShapeFit, VolumeRecord } from "../../types/api";
import { energyTicks } from "./BandPlot";
import { curveLine } from "./EosPlot";

const WIDTH = 600;
const HEIGHT = 320;

/** The other ratio, if the series kept it as given (a and b different); null if it kept b = a. */
function kept(fit: ShapeFit): string | null {
  return fit.constant === undefined || fit.constant === "b = a" ? null : fit.constant;
}

/** The points and the fit as a table for other programs: comment lines with the fit, then one row per ratio. */
export function shapeCsv(fit: ShapeFit): string {
  const ratio = fit.axis ?? "c/a";
  const lines = [
    `# Total energy against ${ratio} at constant volume${kept(fit) === null ? "" : ` and ${kept(fit)}`}: polynomial of degree ${fit.degree} in the change x of ${ratio} in per cent`,
    `# coefficients of x^0, x^1, ... = ${fit.coefficients.join(", ")} Ry`,
    `# ${ratio} of the structure given = ${fit.initial_ratio}`,
    fit.change_percent === null || fit.ratio === null
      ? "# no minimum within reach of the ratios calculated"
      : `# minimum at ${fit.change_percent} %, ${ratio} = ${fit.ratio}, E = ${fit.energy} Ry, a, b, c = ${(fit.lattice ?? []).join(", ")} bohr`,
    `# root mean square difference between the energies and the curve = ${fit.residual} Ry`,
    `change_percent,${ratio === "b/a" ? "b_over_a" : "c_over_a"},volume_bohr3,energy_Ry,curve_minus_energy_Ry`,
    ...fit.points.map((point) => [point.change_percent, point.ratio, point.volume, point.energy, point.difference].join(",")),
  ];
  return `${lines.join("\n")}\n`;
}

function Plot({ fit }: { fit: ShapeFit }) {
  const ratio = fit.axis ?? "c/a";
  // energies in mRy above the lowest of curve and points: the differences are what the picture is about
  const lowest = fit.energy ?? Math.min(...fit.points.map((point) => point.energy));
  const relative = (energy: number) => (energy - lowest) * 1000;
  const changes = fit.curve.map(([change]) => change);
  const low = Math.min(...changes);
  const high = Math.max(...changes);
  const values = [...fit.curve.map(([, energy]) => relative(energy)), ...fit.points.map((point) => relative(point.energy))];
  const bottom = Math.min(0, ...values);
  const top = Math.max(...values, bottom + 1e-6) * 1.05;
  const x = (change: number) => ((change - low) / (high - low)) * WIDTH;
  const y = (value: number) => ((top - value) / (top - bottom)) * HEIGHT;
  const percentX = (change: number) => `${(((change - low) / (high - low)) * 100).toFixed(2)}%`;
  const percentY = (value: number) => `${(((top - value) / (top - bottom)) * 100).toFixed(2)}%`;
  const energies = energyTicks(bottom, top);
  const ticks = energyTicks(low, high);
  const minimum = fit.change_percent;
  const inside = minimum !== null && minimum >= low && minimum <= high;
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
            aria-label={`Total energy against the change of ${ratio}: ${fit.points.length} calculated ratios and the fitted polynomial${fit.ratio === null ? ", which has no minimum here" : ` with its minimum at ${ratio} ${fit.ratio.toFixed(5)}`}`}
          >
            {energies.map((tick) => (
              <line key={tick} className="chart__grid" x1={0} x2={WIDTH} y1={y(tick)} y2={y(tick)} />
            ))}
            {ticks.map((tick) => (
              <line key={tick} className="chart__grid" x1={x(tick)} x2={x(tick)} y1={0} y2={HEIGHT} />
            ))}
            <path className="chart__line chart__line--primary" d={curveLine(fit.curve, x, (energy) => y(relative(energy)))} />
            {inside && <line className="bands__fermi" x1={x(minimum)} x2={x(minimum)} y1={0} y2={HEIGHT} />}
          </svg>
          {fit.points.map((point) => (
            <span key={point.change_percent} className="eos__point" style={{ left: percentX(point.change_percent), top: percentY(relative(point.energy)) }} aria-hidden />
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
          Total energy in mRy above {fit.energy === null ? "the lowest calculated" : "the fitted minimum"}, against the change of {ratio} in per cent from the structure given, at constant
          volume{kept(fit) === null ? "" : ` and ${kept(fit)}`}. Dots: the calculated ratios; line: the polynomial of degree {fit.degree} fitted to them by the engine{inside ? "; thin line: its minimum" : ""}.
        </span>
      </figcaption>
    </figure>
  );
}

function Ratios({ records, fit, ratio }: { records: readonly VolumeRecord[]; fit: ShapeFit | null; ratio: string }) {
  const fitted = (record: VolumeRecord) => fit?.points.find((point) => Math.abs(point.change_percent - record.change_percent) < 0.005);
  return (
    <div className="table-wrap table-wrap--scroll">
      <table className="table table--dense">
        <caption className="sr-only">Ratios of the series</caption>
        <thead>
          <tr>
            <th scope="col" className="table__num">
              Ratio
            </th>
            <th scope="col" className="table__num">
              Change of {ratio} (%)
            </th>
            <th scope="col" className="table__num">
              {ratio}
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
                <td className="table__num num">{record.ratio == null ? "–" : record.ratio.toFixed(6)}</td>
                <td className="table__num num">{record.volume ?? "–"}</td>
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

/** The series of ratios c/a of a calculation and the polynomial the engine fitted to it. */
export function ShapePanel({ detail, live }: { detail: JobDetail; live: boolean }) {
  const records = detail.volume_records ?? [];
  const fit = detail.shape ?? null;
  const ratio = fit?.axis ?? records[0]?.axis ?? (detail.job.volume_options?.[0] === "-boa" ? "b/a" : "c/a");
  if (records.length === 0) {
    return <p className="muted">{live ? "No ratio has been begun yet: the series follows the initialisation." : "The calculation ended before its first ratio."}</p>;
  }
  return (
    <div className="stack">
      {fit === null ? (
        <p className="muted">{live ? "The fit follows when every ratio of the series has converged." : "The series did not reach its last ratio, so nothing was fitted."}</p>
      ) : (
        <>
          <Plot fit={fit} />
          {fit.change_percent === null || fit.ratio === null || fit.energy === null || fit.lattice === null || fit.lattice_angstrom === null ? (
            <div className="notice notice--warning" role="note">
              <div>
                The fitted curve has no minimum between the ratios calculated or within half their width beyond: the energies do not curve upwards there. A wider range, or one that
                lies elsewhere, is needed; {ratio} of the structure given is {fit.initial_ratio.toFixed(6)}.
              </div>
            </div>
          ) : (
            <Facts
              items={[
                {
                  label: `${ratio} at the minimum`,
                  value: `${fit.ratio.toFixed(6)}, ${fit.change_percent >= 0 ? "+" : ""}${fit.change_percent.toFixed(3)} % from ${ratio} given (${fit.initial_ratio.toFixed(6)})`,
                },
                {
                  label: "Lattice parameters at the minimum",
                  value: `${fit.lattice.map((value) => value.toFixed(5)).join(", ")} bohr (${fit.lattice_angstrom.map((value) => value.toFixed(5)).join(", ")} Å)`,
                },
                { label: "Energy at the minimum", value: `${fit.energy.toFixed(6)} Ry` },
                {
                  label: "Quality of the fit",
                  value: fit.overdetermined
                    ? `root mean square difference ${fit.residual.toExponential(1)} Ry, largest ${fit.largest_difference.toExponential(1)} Ry, ${fit.points.length} ratios`
                    : `${fit.points.length} ratios for ${fit.degree + 1} coefficients: the curve passes through every point, so the differences say nothing`,
                },
              ]}
            />
          )}
          {fit.ratio !== null && !fit.bracketed && (
            <div className="notice notice--warning" role="note">
              <div>The minimum of the curve lies outside the ratios calculated: it is extrapolated. A series around {ratio} {fit.ratio.toFixed(4)} gives a minimum that can be relied on.</div>
            </div>
          )}
          {fit.final && fit.ratio !== null && !fit.settled && (
            <div className="notice notice--warning" role="note">
              <div>
                The ratio calculated last is not the minimum of the fit within {fit.tolerance_percent} %: the calculation is left at {records.at(-1)?.change_percent} % and not at the
                minimum. More refinements, or a series around the minimum, bring it there.
              </div>
            </div>
          )}
          <p className="muted">
            {fit.final ? "" : "A fit of the ratios so far; a calculation at its minimum follows. "}
            The volume is that of the structure given at every ratio (to seven digits, as x optimize of WIEN2k writes the files), {kept(fit) === null ? "with a = b" : `and so is ${kept(fit)}`}. Sphere radii, k-mesh and plane-wave
            limits are those of the initialisation at all ratios. The polynomial is the one eplot_lapw -t {ratio === "b/a" ? "boa" : "coa"} of WIEN2k fits (degree 4, or the number of ratios less one).
          </p>
          <div>
            <Button variant="secondary" icon={<Download size={15} aria-hidden />} onClick={() => downloadText(`${fileStem(detail.job.name, "calculation")}-${ratio === "b/a" ? "boa" : "coa"}.csv`, shapeCsv(fit), "text/csv")}>
              Export ratios and fit (CSV)
            </Button>
          </div>
        </>
      )}
      <Ratios records={records} fit={fit} ratio={ratio} />
    </div>
  );
}
