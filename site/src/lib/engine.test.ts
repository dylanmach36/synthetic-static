import { describe, expect, test } from "vitest";
import fs from "node:fs";
import { getBank, GraphData, MAX_PATH_STEPS } from "./engine";
import expected from "./__fixtures__/expected_counts.json";

const graph: GraphData = JSON.parse(fs.readFileSync("public/data/graph.json", "utf8"));

describe("JavaScript engine matches the Python engine", () => {
  test.each(expected.map((e) => [e.classes.join(", "), e] as const))("%s", (_name, e) => {
    const bank = getBank(graph, e.classes);
    expect(bank.nodeIds.length).toBe(e.nodes);
    expect(bank.edgeCount).toBe(e.edges);
    expect(bank.countBySteps().slice(1)).toEqual(e.bySteps);
  });
});

describe("sampling", () => {
  test("every sampled path is made of real steps with reagents, within the step range", () => {
    const bank = getBank(graph, graph.classes);
    for (let i = 0; i < 300; i++) {
      const p = bank.sample(2, 5)!;
      expect(p.path.length - 1).toBeGreaterThanOrEqual(2);
      expect(p.path.length - 1).toBeLessThanOrEqual(5);
      expect(p.reagents.length).toBe(p.path.length - 1);
      expect(p.reagents.every((r) => r.length > 0)).toBe(true);
      expect(new Set(p.path).size).toBe(p.path.length); // a shortest path never repeats a molecule
    }
  });

  test("impossible selections return null", () => {
    expect(getBank(graph, ["Grignard"]).sample(2, 4)).toBeNull();
    expect(getBank(graph, []).sample(1, MAX_PATH_STEPS)).toBeNull();
  });

  test("each molecule has a drawing file", () => {
    expect(graph.files.length).toBe(graph.smiles.length);
    expect(new Set(graph.files).size).toBe(graph.files.length);
    for (const f of graph.files.filter((_, i) => i % 97 === 0)) {
      expect(fs.readFileSync(`public/mol/${f}.svg`, "utf8").startsWith("<svg")).toBe(true);
    }
  });
});
