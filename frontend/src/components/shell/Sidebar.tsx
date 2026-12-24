import { PanelLeftClose, PanelLeftOpen } from "lucide-react";
import { NAV_ITEMS, isActive, type NavItem } from "./navigation";

interface SidebarProps {
  path: string;
  collapsed: boolean;
  onToggle: () => void;
}

function NavLink({ item, path, collapsed }: { item: NavItem; path: string; collapsed: boolean }) {
  const Icon = item.icon;
  return (
    <li>
      <a
        className="sidebar__link"
        href={`#${item.path}`}
        aria-current={isActive(item, path) ? "page" : undefined}
        aria-label={collapsed ? item.label : undefined}
        title={collapsed ? item.label : undefined}
      >
        <Icon size={18} aria-hidden />
        <span className="sidebar__label">{item.label}</span>
      </a>
    </li>
  );
}

export function Sidebar({ path, collapsed, onToggle }: SidebarProps) {
  const primary = NAV_ITEMS.filter((item) => item.secondary !== true);
  const secondary = NAV_ITEMS.filter((item) => item.secondary === true);
  return (
    <nav className="sidebar" aria-label="Main navigation">
      <ul>
        {primary.map((item) => (
          <NavLink key={item.path} item={item} path={path} collapsed={collapsed} />
        ))}
      </ul>
      <div className="sidebar__divider" role="separator" />
      <ul>
        {secondary.map((item) => (
          <NavLink key={item.path} item={item} path={path} collapsed={collapsed} />
        ))}
      </ul>
      <button
        type="button"
        className="sidebar__toggle"
        onClick={onToggle}
        aria-expanded={!collapsed}
        aria-label={collapsed ? "Expand navigation" : "Collapse navigation"}
        title={collapsed ? "Expand navigation" : undefined}
      >
        {collapsed ? <PanelLeftOpen size={18} aria-hidden /> : <PanelLeftClose size={18} aria-hidden />}
        <span className="sidebar__label">Collapse</span>
      </button>
    </nav>
  );
}
