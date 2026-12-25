import { useEffect } from "react";
import { useAsyncData, type AsyncData } from "./useAsyncData";

/**
 * As useAsyncData, and asks again every `intervalMs` while `active(data)` says
 * that the answer can still change. The last answer stays visible in between.
 */
export function usePolled<T>(load: () => Promise<T>, active: (data: T) => boolean, intervalMs = 2000): AsyncData<T> {
  const result = useAsyncData(load);
  const { data, reload } = result;
  const live = data !== null && active(data);
  useEffect(() => {
    if (!live) return undefined;
    const timer = window.setInterval(reload, intervalMs);
    return () => window.clearInterval(timer);
  }, [live, reload, intervalMs]);
  return result;
}
