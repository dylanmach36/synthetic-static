import { useDeferredValue, useEffect, useMemo, useRef, useState } from "react";
import { loadGraph } from "../lib/data";
import { getBank, GraphData, MAX_PATH_STEPS } from "../lib/engine";
import MoleculeImage from "../components/MoleculeImage";
import { Arrow, ReactionNames, ReagentInline, Reagents } from "../components/Reagent";

/** A checkbox that can show the "some, but not all" state. */
function GroupCheckbox({ checked, mixed, onChange, label }: {
  checked: boolean; mixed: boolean; onChange: () => void; label: string;
}) {
  const ref = useRef<HTMLInputElement>(null);
  useEffect(() => { if (ref.current) ref.current.indeterminate = mixed; }, [mixed]);
  return <input ref={ref} type="checkbox" checked={checked} onChange={onChange} aria-label={label} />;
}

export default function Practice() {
  const [data, setData] = useState<GraphData | null>(null);
  const [error, setError] = useState("");
  // The single source of truth: which individual reactions are switched on (indices into data.reactions).
  const [enabled, setEnabled] = useState<Set<number>>(new Set());
  const [filter, setFilter] = useState("");
  const [minSteps, setMinSteps] = useState(2);
  const [maxSteps, setMaxSteps] = useState(4);
  const [nonce, setNonce] = useState(0); // bump to draw a new problem
  const [showSolution, setShowSolution] = useState(false);

  useEffect(() => {
    loadGraph()
      .then((d) => { setData(d); setEnabled(new Set(d.reactions.map((_, i) => i))); })
      .catch((e) => setError(e instanceof Error ? e.message : "Could not load the problem data."));
  }, []);

  // Reaction numbers grouped by class, in class order.
  const byClass = useMemo(() => {
    const groups: number[][] = (data?.classes ?? []).map(() => []);
    data?.reactions.forEach(([, classIndex], r) => groups[classIndex].push(r));
    return groups;
  }, [data]);

  // Ticking boxes updates the page at once; the (heavier) new problem follows a moment later.
  const deferredEnabled = useDeferredValue(enabled);
  const draw = useMemo(() => {
    if (!data || deferredEnabled.size === 0) return { total: 0, mixed: false, problem: null };
    const bank = getBank(data, deferredEnabled);
    return {
      total: bank.total(minSteps, maxSteps),
      mixed: bank.total(minSteps, maxSteps, 0) > 0 && bank.total(minSteps, maxSteps, 1) > 0,
      problem: bank.sample(minSteps, maxSteps),
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [data, deferredEnabled, minSteps, maxSteps, nonce]);

  useEffect(() => setShowSolution(false), [draw]);

  // --- changing the selection -------------------------------------------------------------
  const setMany = (reactions: number[], on: boolean) =>
    setEnabled((cur) => {
      const next = new Set(cur);
      reactions.forEach((r) => (on ? next.add(r) : next.delete(r)));
      return next;
    });
  const countOn = (reactions: number[]) => reactions.filter((r) => enabled.has(r)).length;
  /** If every one is on, switch them off; otherwise switch them all on. */
  const toggleMany = (reactions: number[]) => setMany(reactions, countOn(reactions) < reactions.length);

  const total = data?.reactions.length ?? 0;
  const allReactions = useMemo(() => (data ? data.reactions.map((_, i) => i) : []), [data]);

  // --- the dropdown list -----------------------------------------------------------------
  const needle = filter.trim().toLowerCase();
  const matches = (r: number) =>
    !needle || `${data!.reactions[r][0]} ${data!.reactions[r][2]}`.toLowerCase().includes(needle);
  const visibleByClass = byClass.map((group) => group.filter(matches));
  const visibleAll = visibleByClass.flat();

  const mol = (id: number, width: number) =>
    data && <MoleculeImage file={data.files[id]} smiles={data.smiles[id]} width={width} />;
  const { problem } = draw;

  return (
    <>
      <h2>Practice Synthesis</h2>
      {error && <p className="error" role="alert">{error}</p>}
      {!data && !error && <p>Loading…</p>}

      {data && (
        <>
          <fieldset className="classes">
            <legend>Reaction Classes</legend>
            {data.classes.map((name, ci) => {
              const on = countOn(byClass[ci]);
              const state = on === byClass[ci].length ? "all" : on === 0 ? "none" : "some";
              return (
                <button key={name} type="button" aria-pressed={state === "all" ? true : state === "none" ? false : "mixed"}
                        className={state === "all" ? "chip on" : state === "some" ? "chip some" : "chip"}
                        onClick={() => toggleMany(byClass[ci])}>{name}</button>
              );
            })}
            <button type="button" className="link" onClick={() => setMany(allReactions, true)}>Select all</button>
            <button type="button" className="link" onClick={() => setMany(allReactions, false)}>Clear</button>
          </fieldset>

          <details className="rx-picker">
            <summary>Individual reactions <span className="count">({enabled.size} of {total} selected)</span></summary>
            <div className="rx-panel">
              <div className="rx-tools">
                <input type="search" value={filter} onChange={(e) => setFilter(e.target.value)}
                       placeholder="Search reactions, e.g. hydroboration or HBr" aria-label="Search reactions" />
                <button type="button" className="link" onClick={() => setMany(visibleAll, true)}>Select shown</button>
                <button type="button" className="link" onClick={() => setMany(visibleAll, false)}>Clear shown</button>
              </div>
              {visibleAll.length === 0 && <p className="hint">No reactions match.</p>}
              {data.classes.map((name, ci) => {
                const shown = visibleByClass[ci];
                if (!shown.length) return null;
                const on = countOn(shown);
                return (
                  <div className="rx-group" key={name}>
                    <label className="rx-head">
                      <GroupCheckbox checked={on === shown.length} mixed={on > 0 && on < shown.length}
                                     onChange={() => toggleMany(shown)} label={`All ${name} reactions`} />
                      <strong>{name}</strong> <span className="count">{on}/{shown.length}</span>
                    </label>
                    <ul>
                      {shown.map((r) => (
                        <li key={r}>
                          <label>
                            <input type="checkbox" checked={enabled.has(r)} onChange={() => toggleMany([r])} />
                            <span className="rx-name">{data.reactions[r][0]}</span>
                            <span className="rx-reagent"><ReagentInline text={data.reactions[r][2]} /></span>
                          </label>
                        </li>
                      ))}
                    </ul>
                  </div>
                );
              })}
            </div>
          </details>

          <div className="sliders">
            <label>Minimum steps: <strong>{minSteps}</strong>
              <input type="range" min={1} max={MAX_PATH_STEPS} value={minSteps}
                     onChange={(e) => { const v = Number(e.target.value); setMinSteps(v); if (v > maxSteps) setMaxSteps(v); }} />
            </label>
            <label>Maximum steps: <strong>{maxSteps}</strong>
              <input type="range" min={minSteps} max={MAX_PATH_STEPS} value={maxSteps}
                     onChange={(e) => setMaxSteps(Number(e.target.value))} />
            </label>
          </div>

          <p>Number of problems possible: {draw.total}</p>
          <button type="button" onClick={() => setNonce((n) => n + 1)} disabled={enabled.size === 0}>New Problem</button>
          {enabled.size === 0 && <p>Select at least one reaction.</p>}
          {enabled.size > 0 && !problem &&
            <p>No problems match these settings. Try more reactions or a different step range.</p>}

          {problem && (
            <>
              <section className="card solution">
                <label>
                  <input type="checkbox" checked={showSolution} onChange={(e) => setShowSolution(e.target.checked)} />
                  {" "}View solution
                </label>
                {showSolution && (
                  <div className="path">
                    {problem.path.map((id, i) => (
                      <div className="path-item" key={i}>
                        {mol(id, 200)}
                        {i < problem.reagents.length && (
                          <div className="step">
                            <Reagents options={problem.reagents[i]} />
                            <Arrow />
                            <ReactionNames names={problem.reactionNames[i]} />
                          </div>
                        )}
                      </div>
                    ))}
                  </div>
                )}
              </section>

              <div className="problem">
                {mol(problem.path[0], 300)}
                <div className="step"><div className="reagent">?</div><Arrow /></div>
                {mol(problem.path[problem.path.length - 1], 300)}
              </div>
            </>
          )}
        </>
      )}
    </>
  );
}
