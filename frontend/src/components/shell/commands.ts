import { fuzzyFilter } from "../../lib/fuzzy";
import type { Project } from "../../types/api";
import { NAV_ITEMS } from "./navigation";

export interface Command {
  id: string;
  group: "Navigate" | "Actions" | "Recent projects";
  title: string;
  keywords?: string;
  run: () => void;
}

export interface CommandActions {
  navigate: (path: string) => void;
  createProject: () => void;
  importStructure: () => void;
  runVerification: () => void;
  openProject: (project: Project) => void;
  openHelp: () => void;
}

export const RECENT_PROJECT_COUNT = 5;

/** Non-archived projects, most recently modified first. */
export function recentProjects(projects: readonly Project[], count = RECENT_PROJECT_COUNT): Project[] {
  return projects
    .filter((project) => !project.archived)
    .sort((x, y) => y.modified_at.localeCompare(x.modified_at))
    .slice(0, count);
}

export function buildCommands(projects: readonly Project[], actions: CommandActions): Command[] {
  const commands: Command[] = [
    { id: "create-project", group: "Actions", title: "Create project", keywords: "new project", run: actions.createProject },
    {
      id: "import-structure",
      group: "Actions",
      title: "Import CIF or WIEN2k struct file",
      keywords: "import structure cif struct open file",
      run: actions.importStructure,
    },
    {
      id: "run-verification",
      group: "Actions",
      title: "Run numerical verification",
      keywords: "validation tests verify",
      run: actions.runVerification,
    },
    { id: "help", group: "Actions", title: "Show introduction", keywords: "help onboarding welcome", run: actions.openHelp },
  ];
  for (const item of NAV_ITEMS) {
    commands.push({ id: `go:${item.path}`, group: "Navigate", title: `Go to ${item.label}`, run: () => actions.navigate(item.path) });
  }
  for (const project of recentProjects(projects)) {
    commands.push({
      id: `project:${project.id}`,
      group: "Recent projects",
      title: `Open project: ${project.name}`,
      keywords: `${project.material} ${project.formula ?? ""} recent`,
      run: () => actions.openProject(project),
    });
  }
  return commands;
}

export function filterCommands(commands: readonly Command[], query: string): Command[] {
  return fuzzyFilter(commands, query);
}

