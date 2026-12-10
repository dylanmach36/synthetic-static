import type { GraphData } from "./engine";

async function fetchJson<T>(path: string): Promise<T> {
  const res = await fetch(import.meta.env.BASE_URL + path);
  if (!res.ok) throw new Error(`Could not load ${path} (${res.status})`);
  return res.json();
}

let cached: Promise<GraphData> | null = null;

/** Loads the reaction graph once per page visit (drawings are separate files, loaded when shown). */
export function loadGraph(): Promise<GraphData> {
  if (!cached) {
    cached = fetchJson<GraphData>("data/graph.json");
    cached.catch(() => { cached = null; }); // allow a retry after a failure
  }
  return cached;
}
