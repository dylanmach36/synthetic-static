import type { GraphData } from "./engine";

export interface SiteData {
  graph: GraphData;
  /** SVG drawing for each molecule id */
  svgs: string[];
}

async function fetchJson<T>(path: string): Promise<T> {
  const res = await fetch(import.meta.env.BASE_URL + path);
  if (!res.ok) throw new Error(`Could not load ${path} (${res.status})`);
  return res.json();
}

let cached: Promise<SiteData> | null = null;

/** Loads the reaction graph and drawings once per page visit. */
export function loadSiteData(): Promise<SiteData> {
  if (!cached) {
    cached = Promise.all([
      fetchJson<GraphData>("data/graph.json"),
      fetchJson<string[]>("data/molecules.json"),
    ]).then(([graph, svgs]) => ({ graph, svgs }));
    cached.catch(() => { cached = null; }); // allow a retry after a failure
  }
  return cached;
}
