import { LoaderCircle } from "lucide-react";
import type { ButtonHTMLAttributes, ReactNode } from "react";

type Variant = "primary" | "secondary" | "ghost" | "danger";

interface ButtonProps extends ButtonHTMLAttributes<HTMLButtonElement> {
  variant?: Variant;
  icon?: ReactNode;
  /** Shows a spinner and disables the button while an operation runs. */
  busy?: boolean;
}

export function Button({ variant = "secondary", icon, busy = false, disabled, children, type = "button", ...rest }: ButtonProps) {
  return (
    <button {...rest} type={type} className={`btn btn--${variant} ${rest.className ?? ""}`} disabled={disabled === true || busy} aria-busy={busy}>
      {busy ? <LoaderCircle size={15} className="spin" aria-hidden /> : icon}
      <span>{children}</span>
    </button>
  );
}

interface IconButtonProps extends Omit<ButtonHTMLAttributes<HTMLButtonElement>, "aria-label" | "title"> {
  /** Accessible name, also shown as tooltip. */
  label: string;
  /** For toggles: whether the option is currently on. */
  pressed?: boolean;
  children: ReactNode;
}

export function IconButton({ label, pressed, children, type = "button", ...rest }: IconButtonProps) {
  return (
    <button {...rest} type={type} className={`icon-btn ${rest.className ?? ""}`} aria-label={label} title={label} aria-pressed={pressed}>
      {children}
    </button>
  );
}
