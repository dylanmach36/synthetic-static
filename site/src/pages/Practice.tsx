import { useEffect, useMemo, useState } from "react";
import { loadGraph } from "../lib/data";
import { getBank, GraphData, MAX_PATH_STEPS } from "../lib/engine";
import MoleculeImage from "../components/MoleculeImage";
import Reagent, { Arrow, Reagents } from "../components/Reagent";

export default function Practice() {
  const [data, setData] = useState<GraphData | null>(null);
  const [error, setError] = useState("");
  const [classes, setClasses] = useState<string[]>([]);
  const [minSteps, setMinSteps] = useState(2);
  const [maxSteps, setMaxSteps] = useState(4);
  const [nonce, setNonce] = useState(0); // bump to draw a new problem
  const [showSolution, setShowSolution] = useState(false);

  useEffect(() => {
    loadGraph()
      .then((d) => { setData(d); setClasses(d.classes); })
      .catch((e) => setError(e instanceof Error ? e.message : "Could not load the problem data."));
  }, []);

  // A new problem is drawn whenever the settings change or "New Problem" is clicked.
  const draw = useMemo(() => {
    if (!data || !classes.length) return { total: 0, mixed: false, problem: null };
    const bank = getBank(data, classes);
    return {
      total: bank.total(minSteps, maxSteps),
      mixed: bank.total(minSteps, maxSteps, 0) > 0 && bank.total(minSteps, maxSteps, 1) > 0,
      problem: bank.sample(minSteps, maxSteps),
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [data, classes, minSteps, maxSteps, nonce]);

  useEffect(() => setShowSolution(false), [draw]);

  const toggle = (c: string) =>
    setClasses((cur) => (cur.includes(c) ? cur.filter((x) => x !== c) : [...cur, c]));

  const mol = (id: number, width: number) =>
    data && <MoleculeImage file={data.files[id]} smiles={data.smiles[id]} width={width} />;

  const { problem } = draw;
  const allClasses = data?.classes ?? [];

  return (
    <>
      <h2>Practice Synthesis</h2>
      {error && <p className="error" role="alert">{error}</p>}
      {!data && !error && <p>Loading…</p>}

      {data && (
        <>
          <fieldset className="classes">
            <legend>Reaction Classes</legend>
            {allClasses.map((c) => (
              <button key={c} type="button" className={classes.includes(c) ? "chip on" : "chip"}
                      aria-pressed={classes.includes(c)} onClick={() => toggle(c)}>{c}</button>
            ))}
            <button type="button" className="link" onClick={() => setClasses(allClasses)}>Select all</button>
            <button type="button" className="link" onClick={() => setClasses([])}>Clear</button>
          </fieldset>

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
          {draw.mixed && (
            <p className="hint">New problems are drawn about half from aromatic compounds and half from the rest.</p>
          )}
          <button type="button" onClick={() => setNonce((n) => n + 1)} disabled={!classes.length}>New Problem</button>
          {!classes.length && <p>Select at least one reaction class.</p>}
          {classes.length > 0 && !problem &&
            <p>No problems match these settings. Try more reaction classes or a different step range.</p>}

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
                          <div className="step"><Reagents options={problem.reagents[i]} /><Arrow /></div>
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
