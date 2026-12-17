import { getBank, GraphData } from "./engine";

export interface Stats {
  reactions: number;
  classes: number;
  molecules: number;
  startingMolecules: number;
  reagents: number;
  /** every (start, end) pair joined by a route of 1-7 steps */
  problems: number;
  /** the same for 2-4 steps, which is what the Practice page offers first */
  defaultProblems: number;
  aromaticProblems: number;
  longestRoute: number;
  bySteps: { label: string; value: number }[];
  perClass: { label: string; value: number }[];
}

/** Numbers about the whole problem bank (every reaction switched on). */
export function computeStats(graph: GraphData): Stats {
  const bank = getBank(graph, graph.reactions.map((_, i) => i));
  const byStep = bank.countBySteps().slice(1); // problems with 1, 2, ... 7 steps
  const sum = (values: number[]) => values.reduce((a, b) => a + b, 0);
  return {
    reactions: graph.reactions.length,
    classes: graph.classes.length,
    molecules: graph.smiles.length,
    startingMolecules: graph.seeds.length,
    reagents: new Set(graph.reactions.map((r) => r[2])).size,
    problems: sum(byStep),
    defaultProblems: byStep[1] + byStep[2] + byStep[3],
    aromaticProblems: sum(bank.countAromaticBySteps().slice(1)),
    longestRoute: byStep.reduce((longest, n, i) => (n > 0 ? i + 1 : longest), 0),
    bySteps: byStep.map((value, i) => ({ label: i === 0 ? "1 step" : `${i + 1} steps`, value })),
    perClass: graph.classes
      .map((label, ci) => ({ label, value: graph.reactions.filter(([, c]) => c === ci).length }))
      .sort((a, b) => b.value - a.value),
  };
}