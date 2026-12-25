import { useSyncExternalStore } from "react";

// Hash routing: the bundle is served as static files and embedded in Tauri, so
// no path may require a server-side route.

function subscribe(listener: () => void): () => void {
  window.addEventListener("hashchange", listener);
  return () => window.removeEventListener("hashchange", listener);
}

function currentPath(): string {
  const hash = window.location.hash.replace(/^#/, "");
  return hash.startsWith("/") ? hash : "/dashboard";
}

/** Path after the `#`, e.g. `/projects/abc`. */
export function useRoutePath(): string {
  return useSyncExternalStore(subscribe, currentPath);
}

export function navigate(path: string): void {
  window.location.hash = path;
}

export function routeSegments(path: string): string[] {
  return path
    .split("/")
    .filter((part) => part.length > 0)
    .map((part) => {
      try {
        return decodeURIComponent(part);
      } catch {
        return part;
      }
    });
}

export const routes = {
  dashboard: "/dashboard",
  projects: "/projects",
  project: (id: string) => `/projects/${encodeURIComponent(id)}`,
  structure: "/structure",
  calculations: "/calculations",
  jobs: "/jobs",
  job: (id: string) => `/jobs/${encodeURIComponent(id)}`,
  visualization: "/visualization",
  results: "/results",
  validation: "/validation",
  system: "/system",
  settings: "/settings",
} as const;
