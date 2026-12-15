/**
 * Browser port of the Python problem engine (exporter/chemistry/engine.py).
 *
 * The expensive chemistry (running RDKit reactions) is done once at build time and
 * stored in graph.json. This file only replays the cheap part: given a selection of
 * reactions, rebuild the reaction graph breadth-first, find the shortest path
 * between every pair of molecules, and pick a problem at random.
 * Tests compare its counts with the Python engine.
 */
export const MAX_NODES = 20000;  // must match exporter/chemistry/engine.py
export const MAX_DEPTH = 3;
export const MAX_PATH_STEPS = 7;
/**
 * When a selection offers both aromatic and non-aromatic problems, this fraction of drawn problems
 * is aromatic. Without it the (much larger) group would almost always win. Aromatic rings are never
 * destroyed by any reaction, so a whole path is aromatic exactly when its starting molecule is.
 */
export const AROMATIC_SHARE = 0.5;

export interface GraphData {
  version: number;
  classes: string[];
  /** [name, class index, reagent] in the order reactions are tried */
  reactions: [string, number, string][];
  smiles: string[];
  /** drawing file name (site/public/mol/<name>.svg) for each molecule id */
  files: string[];
  /** 1 if the molecule contains an aromatic ring */
  aromatic: number[];
  seeds: number[];
  /** molecule id -> [reaction index, product ids][] for every expandable molecule */
  expansions: Record<string, [number, number[]][]>;
}

export interface Problem {
  /** molecule ids from start to end */
  path: number[];
  /** For each step (one fewer than path): every valid reagent, e.g. ["PCC", "CrO3/H2SO4"] */
  reagents: string[][];
  /** Names of the reactions behind each reagent: reactionNames[step][i] belongs to reagents[step][i] */
  reactionNames: string[][][];
}

export class Bank {
  readonly nodeIds: number[] = [];
  edgeCount = 0;
  private adj: Map<number, number[]>[] = []; // local node -> (local neighbour -> reaction indices that give it)
  // pairs[group][k]: (start, end) pair codes with a k-step shortest path; group 1 = aromatic start
  private pairs: number[][][] = [0, 1].map(() => Array.from({ length: MAX_PATH_STEPS + 1 }, () => []));

  /** `allowed[r]` says whether reaction number r (an index into data.reactions) may be used. */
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
        if (!allowed[r]) continue;
        for (const p of products) {
          const lp = addNode(p);
          const known = this.adj[lu].get(lp);
          if (!known) {
            this.adj[lu].set(lp, [r]);
            this.edgeCount++;
          } else if (!known.includes(r)) {
            known.push(r); // another reaction that gives the same product: keep it as an alternative
          }
          if (!seen.has(p)) { seen.add(p); queue.push([p, depth + 1]); }
        }
      }
    }
  }

  /** Breadth-first search from `source`; returns each node's parent (-1 = unreached) and calls `visit` per new node. */
  private bfs(source: number, visit?: (node: number, level: number) => void, cutoff = MAX_PATH_STEPS): Int32Array {
    const parent = new Int32Array(this.nodeIds.length).fill(-1);
    parent[source] = source;
    let next = [source];
    for (let level = 1; level <= cutoff && next.length; level++) {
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

  private computed = 0;
  private csrCache: { start: Int32Array; targets: Int32Array } | null = null;

  /** The graph as flat integer arrays (same neighbour order as `adj`): much faster to search than Maps. */
  private csr() {
    if (!this.csrCache) {
      const n = this.nodeIds.length;
      const start = new Int32Array(n + 1);
      for (let v = 0; v < n; v++) start[v + 1] = start[v] + this.adj[v].size;
      const targets = new Int32Array(start[n]);
      for (let v = 0, k = 0; v < n; v++) for (const w of this.adj[v].keys()) targets[k++] = w;
      this.csrCache = { start, targets };
    }
    return this.csrCache;
  }

  /**
   * Lists every (start, end) pair by path length, up to `upTo` steps. Only pair codes are kept, not the
   * paths. This is done lazily: the default view needs 4 steps, so the long paths are only worked out if
   * the step slider is moved up (the work grows steeply with path length).
   */
  private ensure(upTo: number): void {
    upTo = Math.min(MAX_PATH_STEPS, Math.max(1, upTo));
    if (upTo <= this.computed) return;
    for (const group of this.pairs) group.forEach((list) => (list.length = 0));
    const n = this.nodeIds.length;
    const { start, targets } = this.csr();
    const stamp = new Int32Array(n); // stamp[v] === s + 1 means "already reached from source s" (no clearing needed)
    const queue = new Int32Array(n);
    for (let s = 0; s < n; s++) {
      if (start[s] === start[s + 1]) continue; // nothing leaves this molecule
      const group = this.data.aromatic[this.nodeIds[s]] ? 1 : 0;
      stamp[s] = s + 1;
      queue[0] = s;
      let tail = 1, frontierStart = 0, frontierEnd = 1;
      for (let level = 1; level <= upTo && frontierStart < frontierEnd; level++) {
        const list = this.pairs[group][level];
        for (let i = frontierStart; i < frontierEnd; i++) {
          const v = queue[i];
          for (let e = start[v]; e < start[v + 1]; e++) {
            const w = targets[e];
            if (stamp[w] !== s + 1) {
              stamp[w] = s + 1;
              queue[tail++] = w;
              list.push(s * n + w);
            }
          }
        }
        frontierStart = frontierEnd;
        frontierEnd = tail;
      }
    }
    this.computed = upTo;
  }

  /** Number of (start, end) pairs whose shortest path has exactly k steps, for k = 0..7. */
  countBySteps(): number[] {
    this.ensure(MAX_PATH_STEPS);
    return this.pairs[0].map((p, k) => p.length + this.pairs[1][k].length);
  }

  /** The same, for aromatic starting molecules only. */
  countAromaticBySteps(): number[] {
    this.ensure(MAX_PATH_STEPS);
    return this.pairs[1].map((p) => p.length);
  }

  /** Number of problems with min <= steps <= max; `group` 0/1 restricts to non-aromatic/aromatic. */
  total(minSteps: number, maxSteps: number, group?: 0 | 1): number {
    this.ensure(maxSteps);
    let t = 0;
    for (let k = Math.max(1, minSteps); k <= Math.min(MAX_PATH_STEPS, maxSteps); k++) {
      if (group !== 1) t += this.pairs[0][k].length;
      if (group !== 0) t += this.pairs[1][k].length;
    }
    return t;
  }

  /** Draws a problem. Both groups are weighted by `aromaticShare` when each has problems in range. */
  sample(
    minSteps: number, maxSteps: number, rng: () => number = Math.random, aromaticShare: number = AROMATIC_SHARE,
  ): Problem | null {
    this.ensure(maxSteps);
    const aromatic = this.total(minSteps, maxSteps, 1);
    const other = this.total(minSteps, maxSteps, 0);
    if (aromatic + other === 0) return null;
    const group: 0 | 1 = other === 0 ? 1 : aromatic === 0 ? 0 : rng() < aromaticShare ? 1 : 0;
    const n = this.nodeIds.length;
    let r = Math.floor(rng() * (group === 1 ? aromatic : other));
    for (let k = Math.max(1, minSteps); k <= Math.min(MAX_PATH_STEPS, maxSteps); k++) {
      const list = this.pairs[group][k];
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
    const reagents: string[][] = [];
    const reactionNames: string[][][] = [];
    for (let i = 0; i + 1 < local.length; i++) {
      // group the reactions that give this product by reagent text (a reagent is shown once, with every name)
      const byReagent = new Map<string, string[]>();
      for (const r of this.adj[local[i]].get(local[i + 1])!) {
        const [name, , reagent] = this.data.reactions[r];
        byReagent.set(reagent, [...(byReagent.get(reagent) ?? []), name]);
      }
      reagents.push([...byReagent.keys()]);
      reactionNames.push([...byReagent.values()]);
    }
    return { path: local.map((l) => this.nodeIds[l]), reagents, reactionNames };
  }
}

/** Indices of every reaction that belongs to one of the named classes. */
export function reactionsForClasses(data: GraphData, classNames: Iterable<string>): number[] {
  const wanted = new Set(classNames);
  const out: number[] = [];
  data.reactions.forEach(([, classIndex], r) => {
    if (wanted.has(data.classes[classIndex])) out.push(r);
  });
  return out;
}

const caches = new WeakMap<GraphData, Map<string, Bank>>();
const MAX_CACHED_BANKS = 8;

/** Build (or reuse) the graph that uses exactly the given reactions (indices into data.reactions). */
export function getBank(data: GraphData, reactions: Iterable<number>): Bank {
  let cache = caches.get(data);
  if (!cache) { cache = new Map(); caches.set(data, cache); }
  const allowed = new Array<boolean>(data.reactions.length).fill(false);
  for (const r of reactions) allowed[r] = true;
  const key = allowed.map((on) => (on ? "1" : "0")).join("");
  const hit = cache.get(key);
  if (hit) { cache.delete(key); cache.set(key, hit); return hit; }
  const bank = new Bank(data, allowed);
  cache.set(key, bank);
  if (cache.size > MAX_CACHED_BANKS) cache.delete(cache.keys().next().value as string);
  return bank;
}