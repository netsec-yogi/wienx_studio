import { CircleCheck, CircleX, LoaderCircle } from "lucide-react";
import { formatFixed } from "../../lib/format";
import type { Report } from "../../types/api";

interface StatusStripProps {
  report: Report;
  busy: boolean;
  onSelectSites: (sites: number[]) => void;
}

export function StatusStrip({ report, busy, onSelectSites }: StatusStripProps) {
  const { summary } = report;
  const errors = report.issues.filter((issue) => issue.severity === "error").length;
  const warnings = report.issues.filter((issue) => issue.severity === "warning").length;
  return (
    <footer className="strip" aria-label="Structure summary">
      {summary === null ? (
        <span>The lattice is invalid; no cell information is available.</span>
      ) : (
        <>
          <span>
            Formula <strong>{summary.formula || "–"}</strong>
          </span>
          <span>
            Sites <strong className="num">{summary.site_count}</strong>
          </span>
          <span>
            Volume <strong className="num">{formatFixed(summary.volume, 3)} Å³</strong>
          </span>
          <span>
            Density <strong className="num">{summary.density === null ? "–" : `${formatFixed(summary.density, 4)} g/cm³`}</strong>
          </span>
          <span>
            Min. distance{" "}
            {summary.min_distance === null ? (
              <strong>–</strong>
            ) : (
              <button
                type="button"
                className="link-btn num"
                title="Select the closest sites"
                onClick={() => onSelectSites([...new Set(summary.min_distance?.sites ?? [])])}
              >
                {formatFixed(summary.min_distance.value, 4)} Å (
                {summary.min_distance.sites[0] === summary.min_distance.sites[1]
                  ? `site ${summary.min_distance.sites[0] + 1} and its periodic image`
                  : `sites ${summary.min_distance.sites.map((site) => site + 1).join(" – ")}`}
                )
              </button>
            )}
          </span>
        </>
      )}
      <span className="strip__spacer" />
      {busy && (
        <span className="strip__state" role="status">
          <LoaderCircle size={13} className="spin" aria-hidden /> Waiting for the backend…
        </span>
      )}
      <span className="strip__state">
        {report.valid ? <CircleCheck size={13} aria-hidden /> : <CircleX size={13} aria-hidden />}
        {report.valid ? "Valid" : "Invalid"}: {errors} error{errors === 1 ? "" : "s"}, {warnings} warning{warnings === 1 ? "" : "s"}
      </span>
    </footer>
  );
}
