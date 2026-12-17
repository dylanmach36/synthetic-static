import { CSSProperties, useEffect, useState } from "react";
import { loadGraph } from "../lib/data";
import { computeStats, Stats } from "../lib/stats";

// One colour per box: the box gets a coloured edge and a soft glow of the same colour.
const COLORS = ["#b94550", "#2f6fdb", "#2e9d57", "#8a4fd6", "#e08a1e", "#14a3a3", "#d6439a", "#b8920a"];
const fmt = (n: number) => n.toLocaleString("en-US");

function Box({ color, value, label, note }: { color: string; value: string; label: string; note?: string }) {
  return (
    <div className="stat" style={{ "--c": color } as CSSProperties}>
      <div className="stat-value">{value}</div>
      <div className="stat-label">{label}</div>
      {note && <div className="stat-note">{note}</div>}
    </div>
  );
}

function Bars({ color, title, items }: { color: string; title: string; items: { label: string; value: number }[] }) {
  const max = Math.max(...items.map((i) => i.value), 1);
  return (
    <div className="stat stat-wide" style={{ "--c": color } as CSSProperties}>
      <div className="stat-label">{title}</div>
      <div className="bars">
        {items.map((item) => (
          <div className="bar-row" key={item.label}>
            <span>{item.label}</span>
            <span className="bar-track"><span className="bar-fill" style={{ width: `${(100 * item.value) / max}%` }} /></span>
            <span className="bar-value">{fmt(item.value)}</span>
          </div>
        ))}
      </div>
    </div>
  );
}

export default function StatsPanel() {
  const [stats, setStats] = useState<Stats | null>(null);

  useEffect(() => {
    let alive = true;
    loadGraph()
      // counting takes a moment, so let the page paint first
      .then((graph) => setTimeout(() => alive && setStats(computeStats(graph)), 0))
      .catch(() => undefined); // the statistics are optional; the rest of the page still works
    return () => { alive = false; };
  }, []);

  if (!stats) return <p className="hint">Counting reactions…</p>;

  const aromatic = Math.round((100 * stats.aromaticProblems) / stats.problems);
  return (
    <section aria-label="Statistics">
      <h3>Synthetic in numbers</h3>
      <div className="stats">
        <Box color={COLORS[0]} value={fmt(stats.reactions)} label="Reactions" note={`in ${stats.classes} classes`} />
        <Box color={COLORS[1]} value={fmt(stats.molecules)} label="Molecules" note="each with its own drawing" />
        <Box color={COLORS[2]} value={fmt(stats.startingMolecules)} label="Starting materials" note="the molecules grow from these" />
        <Box color={COLORS[3]} value={fmt(stats.problems)} label="Possible problems" note="any route of 1 to 7 steps" />
        <Box color={COLORS[4]} value={fmt(stats.defaultProblems)} label="Problems at 2–4 steps" note="the default setting" />
        <Box color={COLORS[5]} value={`${stats.longestRoute} steps`} label="Longest route" />
        <Box color={COLORS[6]} value={fmt(stats.reagents)} label="Different reagents" note="distinct reagent combinations" />
        <Bars color={COLORS[7]} title="Problems by number of steps" items={stats.bySteps} />
        <Bars color={COLORS[0]} title="Reactions per class" items={stats.perClass} />
      </div>
    </section>
  );
}