import { describe, expect, it, vi } from "vitest";
import { fuzzyFilter, fuzzyScore } from "../../lib/fuzzy";
import type { Project } from "../../types/api";
import { buildCommands, filterCommands, recentProjects, type CommandActions } from "./commands";

function project(id: string, name: string, modified: string, archived = false): Project {
  return {
    id,
    name,
    material: "",
    description: "",
    path: `/data/${id}`,
    created_at: "2026-01-01T00:00:00Z",
    modified_at: modified,
    archived,
    has_structure: false,
    formula: null,
    site_count: null,
    calculation_count: 0,
  };
}

function actions(): CommandActions {
  return {
    navigate: vi.fn(),
    createProject: vi.fn(),
    importStructure: vi.fn(),
    runVerification: vi.fn(),
    openProject: vi.fn(),
    openHelp: vi.fn(),
  };
}

const PROJECTS = [
  project("a", "Silicon bulk", "2026-03-01T10:00:00Z"),
  project("b", "GaAs zincblende", "2026-05-01T10:00:00Z"),
  project("c", "Old perovskite", "2026-06-01T10:00:00Z", true),
];

describe("fuzzy matching", () => {
  it("matches subsequences case-insensitively and rejects other text", () => {
    expect(fuzzyScore("stst", "Structure Studio")).not.toBeNull();
    expect(fuzzyScore("SETT", "Go to Settings")).not.toBeNull();
    expect(fuzzyScore("xyz", "Go to Settings")).toBeNull();
  });

  it("ranks contiguous and word-start matches first", () => {
    const items = [{ title: "Run numerical verification" }, { title: "Go to Validation" }, { title: "Go to Visualization" }];
    expect(fuzzyFilter(items, "valid")[0]?.title).toBe("Go to Validation");
    expect(fuzzyFilter(items, "").map((item) => item.title)).toEqual(items.map((item) => item.title));
  });
});

describe("command palette", () => {
  it("lists recent projects newest first and leaves archived ones out", () => {
    expect(recentProjects(PROJECTS).map((entry) => entry.id)).toEqual(["b", "a"]);
  });

  it("offers navigation, actions and recent projects", () => {
    const titles = buildCommands(PROJECTS, actions()).map((command) => command.title);
    expect(titles).toContain("Create project");
    expect(titles).toContain("Import CIF or WIEN2k struct file");
    expect(titles).toContain("Run numerical verification");
    expect(titles).toContain("Go to Structure Studio");
    expect(titles).toContain("Open project: GaAs zincblende");
    expect(titles).not.toContain("Open project: Old perovskite");
  });

  it("filters by title and by keywords, titles first", () => {
    const commands = buildCommands(PROJECTS, actions());
    expect(filterCommands(commands, "import cif")[0]?.id).toBe("import-structure");
    expect(filterCommands(commands, "gaas")[0]?.id).toBe("project:b");
    expect(filterCommands(commands, "onboarding").map((command) => command.id)).toEqual(["help"]);
    expect(filterCommands(commands, "qqqq")).toEqual([]);
  });

  it("runs the matching action", () => {
    const handlers = actions();
    const commands = buildCommands(PROJECTS, handlers);
    filterCommands(commands, "system monitor")[0]?.run();
    expect(handlers.navigate).toHaveBeenCalledWith("/system");
    filterCommands(commands, "silicon")[0]?.run();
    expect(handlers.openProject).toHaveBeenCalledWith(PROJECTS[0]);
  });
});
