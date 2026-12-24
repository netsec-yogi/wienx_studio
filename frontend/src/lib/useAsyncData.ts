import { useCallback, useEffect, useState } from "react";

export interface AsyncData<T> {
  data: T | null;
  error: unknown;
  loading: boolean;
  reload: () => void;
}

interface Loaded<T> {
  source: (() => Promise<T>) | null;
  attempt: number;
  data: T | null;
  error: unknown;
}

/**
 * Loads data when the component appears and whenever `load` changes identity,
 * so pass a stable function (module-level or useCallback).
 */
export function useAsyncData<T>(load: () => Promise<T>): AsyncData<T> {
  const [attempt, setAttempt] = useState(0);
  const [loaded, setLoaded] = useState<Loaded<T>>({ source: null, attempt: 0, data: null, error: null });

  useEffect(() => {
    let cancelled = false;
    load().then(
      (data) => {
        if (!cancelled) setLoaded({ source: load, attempt, data, error: null });
      },
      (error: unknown) => {
        if (!cancelled) setLoaded({ source: load, attempt, data: null, error });
      },
    );
    return () => {
      cancelled = true;
    };
  }, [load, attempt]);

  const reload = useCallback(() => setAttempt((count) => count + 1), []);
  const current = loaded.source === load;
  return {
    data: current ? loaded.data : null,
    error: current && loaded.attempt === attempt ? loaded.error : null,
    loading: !current || loaded.attempt !== attempt,
    reload,
  };
}
