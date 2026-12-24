import { ChevronRight } from "lucide-react";
import type { ReactNode } from "react";

interface PanelProps {
  title: string;
  actions?: ReactNode;
  children: ReactNode;
  className?: string;
}

export function Panel({ title, actions, children, className }: PanelProps) {
  return (
    <section className={`panel ${className ?? ""}`}>
      <header className="panel__header">
        <h2>{title}</h2>
        {actions !== undefined && <div className="row">{actions}</div>}
      </header>
      <div className="panel__body">{children}</div>
    </section>
  );
}

interface FoldProps {
  title: string;
  /** Short text shown next to the title, e.g. a count. */
  meta?: ReactNode;
  defaultOpen?: boolean;
  children: ReactNode;
}

/** Collapsible section inside a side panel. */
export function Fold({ title, meta, defaultOpen = true, children }: FoldProps) {
  return (
    <details className="fold" open={defaultOpen}>
      <summary>
        <ChevronRight size={14} className="fold__chevron" aria-hidden />
        <span className="fold__title">{title}</span>
        {meta !== undefined && <span className="fold__meta">{meta}</span>}
      </summary>
      <div className="fold__body">{children}</div>
    </details>
  );
}

interface PageHeaderProps {
  title: string;
  description?: ReactNode;
  actions?: ReactNode;
}

export function PageHeader({ title, description, actions }: PageHeaderProps) {
  return (
    <header className="page-header">
      <div className="page-header__text">
        <h1>{title}</h1>
        {description !== undefined && <p>{description}</p>}
      </div>
      {actions !== undefined && <div className="page-header__actions">{actions}</div>}
    </header>
  );
}

/** Label/value pairs for metadata. */
export function Facts({ items }: { items: readonly { label: string; value: ReactNode }[] }) {
  return (
    <dl className="facts">
      {items.map((item) => (
        <div key={item.label}>
          <dt>{item.label}</dt>
          <dd>{item.value}</dd>
        </div>
      ))}
    </dl>
  );
}
