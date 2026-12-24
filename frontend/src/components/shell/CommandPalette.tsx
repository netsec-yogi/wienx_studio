import { Search } from "lucide-react";
import { useEffect, useId, useMemo, useRef, useState } from "react";
import { navigate, routes } from "../../lib/router";
import { useApp, useStructureSession } from "../../state/contexts";
import { useModal } from "../ui/useModal";
import { buildCommands, filterCommands, type Command } from "./commands";

export function CommandPalette({ onClose }: { onClose: () => void }) {
  const app = useApp();
  const session = useStructureSession();
  const dialogRef = useRef<HTMLDivElement>(null);
  const listRef = useRef<HTMLUListElement>(null);
  const [query, setQuery] = useState("");
  const [active, setActive] = useState(0);
  const listId = useId();

  const commands = useMemo(
    () =>
      buildCommands(app.projects ?? [], {
        navigate,
        createProject: app.openCreateProject,
        importStructure: () => {
          session.requestImport(true);
          navigate(routes.structure);
        },
        runVerification: () => {
          navigate(routes.validation);
          void app.runVerification();
        },
        openProject: (project) => {
          app.setCurrentProjectId(project.id);
          navigate(routes.project(project.id));
        },
        openHelp: app.openOnboarding,
      }),
    [app, session],
  );
  const matches = useMemo(() => filterCommands(commands, query), [commands, query]);
  const activeIndex = Math.min(active, Math.max(0, matches.length - 1));

  useModal(dialogRef, onClose);

  useEffect(() => {
    const option = listRef.current?.querySelector('[aria-selected="true"]');
    if (option instanceof HTMLElement && typeof option.scrollIntoView === "function") option.scrollIntoView({ block: "nearest" });
  }, [activeIndex]);

  const run = (command: Command | undefined) => {
    if (command === undefined) return;
    onClose();
    command.run();
  };

  return (
    <div
      className="overlay overlay--top"
      onMouseDown={(event) => {
        if (event.target === event.currentTarget) onClose();
      }}
    >
      <div ref={dialogRef} className="palette" role="dialog" aria-modal="true" aria-label="Command palette" tabIndex={-1}>
      <div className="palette__input">
        <Search size={16} aria-hidden />
        <input
          autoFocus
          type="text"
          role="combobox"
          aria-expanded="true"
          aria-controls={listId}
          aria-activedescendant={matches[activeIndex] === undefined ? undefined : `${listId}-${activeIndex}`}
          aria-label="Search commands"
          placeholder="Type a command or a project name…"
          value={query}
          spellCheck={false}
          onChange={(event) => {
            setQuery(event.target.value);
            setActive(0);
          }}
          onKeyDown={(event) => {
            if (event.key === "ArrowDown") {
              event.preventDefault();
              setActive(matches.length === 0 ? 0 : (activeIndex + 1) % matches.length);
            } else if (event.key === "ArrowUp") {
              event.preventDefault();
              setActive(matches.length === 0 ? 0 : (activeIndex - 1 + matches.length) % matches.length);
            } else if (event.key === "Enter") {
              event.preventDefault();
              run(matches[activeIndex]);
            }
          }}
        />
        <kbd>Esc</kbd>
      </div>
      <ul className="palette__list" id={listId} role="listbox" aria-label="Commands" ref={listRef}>
        {matches.map((command, index) => (
          <li
            key={command.id}
            id={`${listId}-${index}`}
            role="option"
            aria-selected={index === activeIndex}
            className="palette__item"
            onMouseMove={() => setActive(index)}
            onClick={() => run(command)}
          >
            <span>{command.title}</span>
            <span className="palette__group">{command.group}</span>
          </li>
        ))}
        {matches.length === 0 && <li className="palette__none">No command matches “{query}”.</li>}
      </ul>
      </div>
    </div>
  );
}
