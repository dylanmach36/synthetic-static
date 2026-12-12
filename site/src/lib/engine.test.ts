import { describe, expect, test } from "vitest";
import fs from "node:fs";
import { getBank, GraphData, MAX_PATH_STEPS, reactionsForClasses } from "./engine";
import expected from "./__fixtures__/expected_counts.json";

const graph: GraphData = JSON.parse(fs.readFileSync("public/data/graph.json", "utf8"));
const ALL = graph.reactions.map((_, i) => i);
const byName = new Map(graph.reactions.map(([name], i) => [name, i]));
const idx = (names: string[]) => names.map((n) => byName.get(n)!);
const reagentOf = (name: string) => graph.reactions[byName.get(name)!][2];

// small deterministic random generator so statistical tests cannot flake
function seeded(seed: number) {
  return () => {
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

describe("JavaScript engine matches the Python engine", () => {
  test.each(expected.map((e) => [e.label, e] as const))("%s", (_label, e) => {
    const bank = getBank(graph, idx(e.reactions));
    expect(bank.nodeIds.length).toBe(e.nodes);
    expect(bank.edgeCount).toBe(e.edges);
    expect(bank.countBySteps().slice(1)).toEqual(e.bySteps);
    expect(bank.countAromaticBySteps().slice(1)).toEqual(e.aromaticBySteps);
  });
});

describe("choosing individual reactions", () => {
  test("a class is just the set of its reactions", () => {
    const grignards = reactionsForClasses(graph, ["Grignard"]);
    expect(grignards.length).toBeGreaterThan(0);
    for (const r of grignards) expect(graph.classes[graph.reactions[r][1]]).toBe("Grignard");
    expect(reactionsForClasses(graph, graph.classes).length).toBe(graph.reactions.length);
  });

  test("switching one reaction off removes it from every solution", () => {
    const hydroboration = reagentOf("Hydroboration-Oxidation");
    const without = getBank(graph, ALL.filter((r) => r !== byName.get("Hydroboration-Oxidation")));
    const rng = seeded(11);
    for (let i = 0; i < 1500; i++) {
      for (const options of without.sample(1, 3, rng)!.reagents) expect(options).not.toContain(hydroboration);
    }
  });

  test("a single reaction switched on is the only reagent offered", () => {
    const only = getBank(graph, idx(["Hydroboration-Oxidation"]));
    expect(only.total(1, 1)).toBeGreaterThan(0);
    expect(only.total(2, 7)).toBe(0); // its products are not reactive with nothing else switched on
    const rng = seeded(12);
    for (let i = 0; i < 100; i++) {
      expect(only.sample(1, 1, rng)!.reagents).toEqual([[reagentOf("Hydroboration-Oxidation")]]);
    }
  });

  test("nothing switched on means no problems", () => {
    expect(getBank(graph, []).sample(1, MAX_PATH_STEPS)).toBeNull();
    expect(getBank(graph, []).total(1, MAX_PATH_STEPS)).toBe(0);
  });

  test("switching reactions off never adds problems", () => {
    const all = getBank(graph, ALL).total(1, 7);
    const fewer = getBank(graph, ALL.filter((r) => r % 2 === 0)).total(1, 7);
    expect(fewer).toBeLessThan(all);
  });

  test("the same set in a different order is the same graph", () => {
    const a = getBank(graph, [3, 1, 2]);
    expect(getBank(graph, [1, 2, 3])).toBe(a);
  });
});

describe("balanced sampling", () => {
  test("aromatic and non-aromatic problems are drawn about half each", () => {
    const bank = getBank(graph, ALL);
    const rng = seeded(1);
    let aromatic = 0;
    const draws = 4000;
    for (let i = 0; i < draws; i++) aromatic += graph.aromatic[bank.sample(2, 4, rng)!.path[0]];
    expect(aromatic / draws).toBeGreaterThan(0.46);
    expect(aromatic / draws).toBeLessThan(0.54);
  });

  test("a selection with only one kind of problem still works", () => {
    const bank = getBank(graph, reactionsForClasses(graph, ["EAS"]));
    expect(bank.total(2, 4, 0)).toBe(0);
    const rng = seeded(2);
    for (let i = 0; i < 200; i++) expect(graph.aromatic[bank.sample(2, 4, rng)!.path[0]]).toBe(1);
  });

  test("the share can be changed", () => {
    const bank = getBank(graph, ALL);
    const rng = seeded(3);
    let aromatic = 0;
    for (let i = 0; i < 2000; i++) aromatic += graph.aromatic[bank.sample(2, 4, rng, 0.1)!.path[0]];
    expect(aromatic / 2000).toBeLessThan(0.15);
  });
});

describe("sampling", () => {
  test("every sampled path is made of real steps with reagents, within the step range", () => {
    const bank = getBank(graph, ALL);
    for (let i = 0; i < 300; i++) {
      const p = bank.sample(2, 5)!;
      expect(p.path.length - 1).toBeGreaterThanOrEqual(2);
      expect(p.path.length - 1).toBeLessThanOrEqual(5);
      expect(p.reagents.length).toBe(p.path.length - 1);
      expect(p.reagents.every((options) => options.length > 0 && options.every((r) => r.length > 0))).toBe(true);
      expect(new Set(p.path).size).toBe(p.path.length); // a shortest path never repeats a molecule
    }
  });

  test("a step shows every valid reagent once", () => {
    // 1-chloropropane and 2-chloropropane both give isopropylbenzene; PCC and CrO3 both give a ketone
    const bank = getBank(graph, ALL);
    const rng = seeded(7);
    let withAlternatives = 0;
    for (let i = 0; i < 3000; i++) {
      for (const options of bank.sample(1, 3, rng)!.reagents) {
        expect(new Set(options).size).toBe(options.length);
        if (options.length > 1) withAlternatives++;
      }
    }
    expect(withAlternatives).toBeGreaterThan(0);
  });

  test("impossible selections return null", () => {
    expect(getBank(graph, reactionsForClasses(graph, ["Grignard"])).sample(2, 4)).toBeNull();
  });

  test("each molecule has a drawing file", () => {
    expect(graph.files.length).toBe(graph.smiles.length);
    expect(new Set(graph.files).size).toBe(graph.files.length);
    for (const f of graph.files.filter((_, i) => i % 97 === 0)) {
      expect(fs.readFileSync(`public/mol/${f}.svg`, "utf8").startsWith("<svg")).toBe(true);
    }
  });
});
