/**
 * Browser port of the Python problem engine (exporter/chemistry/engine.py).
 *
 * The expensive chemistry (running RDKit reactions) is done once at build time and
 * stored in graph.json. This file only replays the cheap part: given a selection of
 * reaction classes, rebuild the reaction graph breadth-first, find the shortest path
 * between every pair of molecules, and pick a problem uniformly at random.
 * Tests compare its counts with the Python engine.
 */
export const MAX_NODES = 5000;
export const MAX_DEPTH = 3;
export const MAX_PATH_STEPS = 7;

export interface GraphData {
  version: number;
  classes: string[];
  /** [name, class index, reagent] in the order reactions are tried */
  reactions: [string, number, string][];
  smiles: string[];
  /** drawing file name (site/public/mol/<name>.svg) for each molecule id */
  files: string[];
  seeds: number[];
  /** molecule id -> [reaction index, product ids][] for every expandable molecule */
  expansions: Record<string, [number, number[]][]>;
}

export interface Problem {
  /** molecule ids from start to end */
  path: number[];
  /** reagent for each step (one fewer than path) */
  reagents: string[];
}

export class Bank {
  readonly nodeIds: number[] = [];
  edgeCount = 0;
  private adj: Map<number, number>[] = []; // local node -> (local neighbour -> reaction index)
  private pairs: number[][] = Array.from({ length: MAX_PATH_STEPS + 1 }, () => []);

  constructor(private data: GraphData, allowed: boolean[]) {
    const local = new Map<number, number>();
    const addNode = (id: number): number => {
      let i = local.get(id);
      if (i === undefined) {
        i = this.nodeIds.length;
        local.set(id, i);
        this.nodeIds.push(id);
        this.adj.push(new Map());
      }
      return i;
    };

    const seen = new Set<number>();
    const queue: [number, number][] = [];
    for (const s of data.seeds) {
      addNode(s);
      if (!seen.has(s)) { seen.add(s); queue.push([s, 0]); }
    }
    for (let head = 0; head < queue.length && seen.size < MAX_NODES; head++) {
      const [u, depth] = queue[head];
      if (depth >= MAX_DEPTH) continue;
      const lu = local.get(u)!;
      for (const [r, products] of data.expansions[u] ?? []) {
        if (!allowed[data.reactions[r][1]]) continue;
        for (const p of products) {
          const lp = addNode(p);
          if (!this.adj[lu].has(lp)) this.edgeCount++;
          this.adj[lu].set(lp, r); // a later reaction for the same pair replaces the earlier one
          if (!seen.has(p)) { seen.add(p); queue.push([p, depth + 1]); }
        }
      }
    }
    this.computePaths();
  }

  /** Breadth-first search from `source`; returns each node's parent (-1 = unreached) and calls `visit` per new node. */
  private bfs(source: number, visit?: (node: number, level: number) => void): Int32Array {
    const parent = new Int32Array(this.nodeIds.length).fill(-1);
    parent[source] = source;
    let next = [source];
    for (let level = 1; level <= MAX_PATH_STEPS && next.length; level++) {
      const current = next;
      next = [];
      for (const v of current) {
        for (const w of this.adj[v].keys()) {
          if (parent[w] === -1) {
            parent[w] = v;
            next.push(w);
            visit?.(w, level);
          }
        }
      }
    }
    return parent;
  }

  /** Lists every (start, end) pair by path length. Only pair codes are kept, not the paths. */
  private computePaths(): void {
    const n = this.nodeIds.length;
    for (let s = 0; s < n; s++) {
      this.bfs(s, (w, level) => this.pairs[level].push(s * n + w));
    }
  }

  /** Number of (start, end) pairs whose shortest path has exactly k steps, for k = 0..7. */
  countBySteps(): number[] {
    return this.pairs.map((p) => p.length);
  }

  total(minSteps: number, maxSteps: number): number {
    let t = 0;
    for (let k = Math.max(1, minSteps); k <= Math.min(MAX_PATH_STEPS, maxSteps); k++) t += this.pairs[k].length;
    return t;
  }

  sample(minSteps: number, maxSteps: number, rng: () => number = Math.random): Problem | null {
    const total = this.total(minSteps, maxSteps);
    if (total === 0) return null;
    const n = this.nodeIds.length;
    let r = Math.floor(rng() * total);
    for (let k = Math.max(1, minSteps); k <= Math.min(MAX_PATH_STEPS, maxSteps); k++) {
      const list = this.pairs[k];
      if (r < list.length) {
        const code = list[r];
        return this.reconstruct(Math.floor(code / n), code % n);
      }
      r -= list.length;
    }
    return null;
  }

  private reconstruct(source: number, target: number): Problem {
    const parent = this.bfs(source); // same search as above, so the same shortest path
    const local: number[] = [target];
    while (local[local.length - 1] !== source) local.push(parent[local[local.length - 1]]);
    local.reverse();
    const reagents: string[] = [];
    for (let i = 0; i + 1 < local.length; i++) {
      reagents.push(this.data.reactions[this.adj[local[i]].get(local[i + 1])!][2]);
    }
    return { path: local.map((l) => this.nodeIds[l]), reagents };
  }
}

const caches = new WeakMap<GraphData, Map<string, Bank>>();
const MAX_CACHED_BANKS = 32;

/** Build (or reuse) the graph for a selection of reaction class names. */
export function getBank(data: GraphData, classNames: string[]): Bank {
  let cache = caches.get(data);
  if (!cache) { cache = new Map(); caches.set(data, cache); }
  const key = [...new Set(classNames)].sort().join("|");
  const hit = cache.get(key);
  if (hit) { cache.delete(key); cache.set(key, hit); return hit; }
  const chosen = new Set(classNames);
  const bank = new Bank(data, data.classes.map((c) => chosen.has(c)));
  cache.set(key, bank);
  if (cache.size > MAX_CACHED_BANKS) cache.delete(cache.keys().next().value as string);
  return bank;
}
