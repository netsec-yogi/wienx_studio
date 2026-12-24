import { SeverityBadge } from "../../components/ui/Status";
import type { Issue } from "../../types/api";

interface IssueListProps {
  issues: readonly Issue[];
  /** When given, an issue that names sites can be clicked to select them. */
  onSelectSites?: (sites: number[]) => void;
}

/** Validation issues exactly as reported by the backend: severity, message, explanation. */
export function IssueList({ issues, onSelectSites }: IssueListProps) {
  if (issues.length === 0) return <p className="muted">No issues reported.</p>;
  return (
    <ul className="issues">
      {issues.map((issue, index) => {
        const body = (
          <>
            <span className="row">
              <SeverityBadge severity={issue.severity} />
              <code className="muted">{issue.code}</code>
            </span>
            <span className="issues__message">{issue.message}</span>
            <span className="issues__explanation">{issue.explanation}</span>
            {issue.sites.length > 0 && (
              <span className="muted">
                Site{issue.sites.length === 1 ? "" : "s"}: {issue.sites.map((site) => site + 1).join(", ")}
                {onSelectSites !== undefined && " — click to select"}
              </span>
            )}
          </>
        );
        const key = `${issue.code}:${issue.sites.join(",")}:${index}`;
        return (
          <li key={key}>
            {onSelectSites !== undefined && issue.sites.length > 0 ? (
              <button type="button" className="issues__item issues__item--action" onClick={() => onSelectSites(issue.sites)}>
                {body}
              </button>
            ) : (
              <div className="issues__item">{body}</div>
            )}
          </li>
        );
      })}
    </ul>
  );
}
