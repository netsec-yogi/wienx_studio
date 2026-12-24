import { CircleHelp, Search } from "lucide-react";
import { navigate, routes } from "../../lib/router";
import { useApp } from "../../state/contexts";

export function Header() {
  const { projects, currentProjectId, setCurrentProjectId, openPalette, openOnboarding } = useApp();
  const selectable = (projects ?? []).filter((project) => !project.archived || project.id === currentProjectId);

  return (
    <header className="header">
      <a className="header__brand" href={`#${routes.dashboard}`}>
        WienX <small>Studio</small>
      </a>
      <label className="header__project">
        <span>Project</span>
        <select
          value={currentProjectId ?? ""}
          disabled={projects === null}
          onChange={(event) => {
            const id = event.target.value === "" ? null : event.target.value;
            setCurrentProjectId(id);
            if (id !== null) navigate(routes.project(id));
            else if (window.location.hash.startsWith(`#${routes.projects}/`)) navigate(routes.projects);
          }}
        >
          <option value="">{projects === null ? "Loading…" : "No project selected"}</option>
          {selectable.map((project) => (
            <option key={project.id} value={project.id}>
              {project.name}
              {project.archived ? " (archived)" : ""}
            </option>
          ))}
        </select>
      </label>
      <span className="header__spacer" />
      <button type="button" className="header__palette" onClick={openPalette} aria-keyshortcuts="Control+K">
        <Search size={14} aria-hidden />
        <span>Search commands…</span>
        <kbd>Ctrl K</kbd>
      </button>
      <button type="button" className="header__icon" onClick={openOnboarding} aria-label="Help: open the introduction" title="Help: open the introduction">
        <CircleHelp size={17} aria-hidden />
      </button>
    </header>
  );
}
