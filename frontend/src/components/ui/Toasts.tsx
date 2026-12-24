import { CircleCheck, CircleX, Info, TriangleAlert, X } from "lucide-react";
import type { ReactNode } from "react";
import { IconButton } from "./Button";

export type ToastKind = "success" | "error" | "warning" | "info";

export interface Toast {
  id: number;
  kind: ToastKind;
  title: string;
  detail?: string;
}

const ICONS: Record<ToastKind, ReactNode> = {
  success: <CircleCheck size={16} aria-hidden />,
  error: <CircleX size={16} aria-hidden />,
  warning: <TriangleAlert size={16} aria-hidden />,
  info: <Info size={16} aria-hidden />,
};

const KIND_LABEL: Record<ToastKind, string> = { success: "Done", error: "Error", warning: "Warning", info: "Note" };

export function Toasts({ toasts, onDismiss }: { toasts: readonly Toast[]; onDismiss: (id: number) => void }) {
  return (
    <div className="toasts" aria-live="polite" aria-relevant="additions">
      {toasts.map((toast) => (
        <div key={toast.id} className={`toast toast--${toast.kind}`} role={toast.kind === "error" ? "alert" : "status"}>
          <span className="toast__icon">{ICONS[toast.kind]}</span>
          <div className="toast__text">
            <strong>
              <span className="sr-only">{KIND_LABEL[toast.kind]}: </span>
              {toast.title}
            </strong>
            {toast.detail !== undefined && <p>{toast.detail}</p>}
          </div>
          <IconButton label="Dismiss notification" onClick={() => onDismiss(toast.id)}>
            <X size={14} aria-hidden />
          </IconButton>
        </div>
      ))}
    </div>
  );
}
