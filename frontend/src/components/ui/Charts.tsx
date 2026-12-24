interface Series {
  label: string;
  /** Measured values, oldest first; null where nothing was measured. */
  values: readonly (number | null)[];
  color?: "primary" | "secondary";
}

interface TimeSeriesChartProps {
  /** Accessible description of what is plotted. */
  title: string;
  series: readonly Series[];
  min: number;
  max: number;
  format: (value: number) => string;
  /** Seconds between samples, for the time-axis caption. */
  intervalSeconds: number;
  height?: number;
}

const WIDTH = 600;

function path(values: readonly (number | null)[], slots: number, min: number, max: number, height: number): string {
  const span = max - min || 1;
  const step = slots > 1 ? WIDTH / (slots - 1) : WIDTH;
  const offset = slots - values.length;
  let d = "";
  let pen = false;
  values.forEach((value, index) => {
    if (value === null) {
      pen = false;
      return;
    }
    const x = (offset + index) * step;
    const y = height - ((Math.min(max, Math.max(min, value)) - min) / span) * height;
    d += `${pen ? "L" : "M"}${x.toFixed(1)},${y.toFixed(1)}`;
    pen = true;
  });
  return d;
}

function latest(values: readonly (number | null)[]): number | null {
  return values.at(-1) ?? null;
}

/**
 * Line chart of values measured while the application is open. It never
 * interpolates or invents points: gaps stay gaps and an empty series is said so.
 */
export function TimeSeriesChart({ title, series, min, max, format, intervalSeconds, height = 96 }: TimeSeriesChartProps) {
  const count = Math.max(0, ...series.map((entry) => entry.values.length));
  const slots = Math.max(count, 20);
  const measured = series.some((entry) => entry.values.some((value) => value !== null));
  const summary = series
    .map((entry) => {
      const value = latest(entry.values);
      return `${entry.label}: ${value === null ? "no measurement yet" : format(value)}`;
    })
    .join("; ");

  return (
    <figure className="chart">
      <div className="chart__plot" style={{ height }}>
        <span className="chart__tick chart__tick--top num">{format(max)}</span>
        <span className="chart__tick chart__tick--bottom num">{format(min)}</span>
        <svg viewBox={`0 0 ${WIDTH} ${height}`} preserveAspectRatio="none" role="img" aria-label={`${title}. Latest — ${summary}`}>
          {[0.25, 0.5, 0.75].map((fraction) => (
            <line key={fraction} className="chart__grid" x1={0} x2={WIDTH} y1={height * fraction} y2={height * fraction} />
          ))}
          {series.map((entry) => (
            <path key={entry.label} className={`chart__line chart__line--${entry.color ?? "primary"}`} d={path(entry.values, slots, min, max, height)} />
          ))}
        </svg>
        {!measured && <span className="chart__empty">No measurements yet</span>}
      </div>
      <figcaption className="chart__caption">
        <span className="chart__legend">
          {series.map((entry) => {
            const value = latest(entry.values);
            return (
              <span key={entry.label} className={`chart__key chart__key--${entry.color ?? "primary"}`}>
                {entry.label}: <strong className="num">{value === null ? "–" : format(value)}</strong>
              </span>
            );
          })}
        </span>
        <span className="muted">
          measured live, last {count} sample{count === 1 ? "" : "s"} (~{Math.round((count * intervalSeconds) / 60)} min)
        </span>
      </figcaption>
    </figure>
  );
}

interface MeterProps {
  label: string;
  /** 0–1, or null when unknown. */
  fraction: number | null;
  text: string;
}

export function Meter({ label, fraction, text }: MeterProps) {
  const percent = fraction === null ? 0 : Math.min(100, Math.max(0, fraction * 100));
  return (
    <div className="meter">
      <div className="meter__head">
        <span>{label}</span>
        <span className="num">{text}</span>
      </div>
      <div
        className="meter__track"
        role="meter"
        aria-label={label}
        aria-valuemin={0}
        aria-valuemax={100}
        aria-valuenow={fraction === null ? undefined : Math.round(percent)}
        aria-valuetext={text}
      >
        <div className="meter__fill" style={{ width: `${percent}%` }} />
      </div>
    </div>
  );
}
