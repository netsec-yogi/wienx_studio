import { CircleX, LoaderCircle, RotateCw, ServerOff } from "lucide-react";
import type { ReactNode } from "react";
import { ApiError, describeError } from "../../services/api";
import { Button } from "./Button";

export function LoadingState({ label }: { label: string }) {
  return (
    <div className="state" role="status">
      <LoaderCircle size={22} className="spin" aria-hidden />
      <p>{label}</p>
    </div>
  );
}

interface EmptyStateProps {
  icon: ReactNode;
  title: string;
  children?: ReactNode;
  actions?: ReactNode;
}

export function EmptyState({ icon, title, children, actions }: EmptyStateProps) {
  return (
    <div className="state">
      <span className="state__icon">{icon}</span>
      <h3>{title}</h3>
      {children !== undefined && <div className="state__text">{children}</div>}
      {actions !== undefined && <div className="row">{actions}</div>}
    </div>
  );
}

interface ErrorStateProps {
  /** What the application was trying to do. */
  title: string;
  error: unknown;
  onRetry?: () => void;
}

export function ErrorState({ title, error, onRetry }: ErrorStateProps) {
  const unreachable = error instanceof ApiError && error.unreachable;
  return (
    <div className="state state--error" role="alert">
      <span className="state__icon">{unreachable ? <ServerOff size={26} aria-hidden /> : <CircleX size={26} aria-hidden />}</span>
      <h3>{unreachable ? "Backend unavailable" : title}</h3>
      <p className="state__text">{describeError(error)}</p>
      {onRetry !== undefined && (
        <Button icon={<RotateCw size={15} aria-hidden />} onClick={onRetry}>
          Retry
        </Button>
      )}
    </div>
  );
}
