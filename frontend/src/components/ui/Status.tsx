import {
  Ban,
  CircleAlert,
  CircleCheck,
  CircleDashed,
  CircleX,
  FlaskConical,
  Hammer,
  Info,
  TriangleAlert,
} from "lucide-react";
import type { ReactNode } from "react";
import type { FeatureStatus, Severity } from "../../types/api";

export type Tone = "success" | "warning" | "error" | "info" | "neutral" | "running";

interface StatusBadgeProps {
  tone: Tone;
  icon: ReactNode;
  children: ReactNode;
}

/** Status is always icon + text; the colour only reinforces it. */
export function StatusBadge({ tone, icon, children }: StatusBadgeProps) {
  return (
    <span className={`badge badge--${tone}`}>
      {icon}
      <span>{children}</span>
    </span>
  );
}

const SEVERITY: Record<Severity, { tone: Tone; label: string }> = {
  error: { tone: "error", label: "Error" },
  warning: { tone: "warning", label: "Warning" },
  info: { tone: "info", label: "Note" },
};

export function SeverityIcon({ severity, size = 14 }: { severity: Severity; size?: number }) {
  if (severity === "error") return <CircleX size={size} aria-hidden />;
  if (severity === "warning") return <TriangleAlert size={size} aria-hidden />;
  return <Info size={size} aria-hidden />;
}

export function SeverityBadge({ severity }: { severity: Severity }) {
  const meta = SEVERITY[severity];
  return (
    <StatusBadge tone={meta.tone} icon={<SeverityIcon severity={severity} />}>
      {meta.label}
    </StatusBadge>
  );
}

const FEATURE: Record<FeatureStatus, { tone: Tone; label: string }> = {
  planned: { tone: "neutral", label: "Planned" },
  in_development: { tone: "info", label: "In development" },
  implemented: { tone: "info", label: "Implemented" },
  implemented_not_validated: { tone: "warning", label: "Implemented, not validated" },
  experimental: { tone: "warning", label: "Experimental" },
  validated: { tone: "success", label: "Validated" },
  production: { tone: "success", label: "Production" },
  unsupported: { tone: "neutral", label: "Unsupported" },
};

function featureIcon(status: FeatureStatus): ReactNode {
  switch (status) {
    case "planned":
      return <CircleDashed size={14} aria-hidden />;
    case "in_development":
      return <Hammer size={14} aria-hidden />;
    case "implemented":
      return <CircleAlert size={14} aria-hidden />;
    case "implemented_not_validated":
      return <TriangleAlert size={14} aria-hidden />;
    case "experimental":
      return <FlaskConical size={14} aria-hidden />;
    case "validated":
    case "production":
      return <CircleCheck size={14} aria-hidden />;
    case "unsupported":
      return <Ban size={14} aria-hidden />;
  }
}

export function FeatureStatusBadge({ status }: { status: FeatureStatus }) {
  const meta = FEATURE[status];
  return (
    <StatusBadge tone={meta.tone} icon={featureIcon(status)}>
      {meta.label}
    </StatusBadge>
  );
}
