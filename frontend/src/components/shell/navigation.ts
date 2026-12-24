import {
  Atom,
  ChartLine,
  Cpu,
  FileChartColumn,
  FolderKanban,
  LayoutDashboard,
  ListChecks,
  Settings,
  ShieldCheck,
  SlidersHorizontal,
  type LucideIcon,
} from "lucide-react";
import { routes } from "../../lib/router";

export interface NavItem {
  path: string;
  label: string;
  icon: LucideIcon;
  /** Shown in the lower group of the sidebar. */
  secondary?: boolean;
}

export const NAV_ITEMS: readonly NavItem[] = [
  { path: routes.dashboard, label: "Dashboard", icon: LayoutDashboard },
  { path: routes.projects, label: "Projects", icon: FolderKanban },
  { path: routes.structure, label: "Structure Studio", icon: Atom },
  { path: routes.calculations, label: "Calculation Studio", icon: SlidersHorizontal },
  { path: routes.jobs, label: "Job Manager", icon: ListChecks },
  { path: routes.visualization, label: "Visualization", icon: ChartLine },
  { path: routes.results, label: "Results", icon: FileChartColumn },
  { path: routes.validation, label: "Validation", icon: ShieldCheck },
  { path: routes.system, label: "System Monitor", icon: Cpu, secondary: true },
  { path: routes.settings, label: "Settings", icon: Settings, secondary: true },
];

export function isActive(item: NavItem, path: string): boolean {
  return path === item.path || path.startsWith(`${item.path}/`);
}
