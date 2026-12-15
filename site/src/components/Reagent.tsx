import { Fragment, type ReactNode } from "react";

/** Subscripts digits after letters or ) (H2O -> H₂O, (CH3)3CCl) and superscripts "+" (H3O+). */
function formatLine(line: string): ReactNode[] {
  const out: ReactNode[] = [];
  const re = /([A-Za-z)])(\d+)|\+/g;
  let last = 0, key = 0, m: RegExpExecArray | null;
  while ((m = re.exec(line))) {
    if (m.index > last) out.push(line.slice(last, m.index));
    if (m[1]) { out.push(m[1], <sub key={key++}>{m[2]}</sub>); }
    else out.push(<sup key={key++}>+</sup>);
    last = m.index + m[0].length;
  }
  if (last < line.length) out.push(line.slice(last));
  return out;
}

/** Raw reagent strings look like "H2/Pd", "NaOH, \Delta" or "1. MeMgBr \  2. H3O+". */
export default function Reagent({ text }: { text: string }) {
  const lines = text.replace(/\\Delta/g, "Δ").split(/\\\s+/).map((l) => l.trim());
  return (
    <div className="reagent">
      {lines.map((l, i) => <div key={i}>{formatLine(l)}</div>)}
    </div>
  );
}

export function Arrow() {
  return (
    <svg className="arrow" viewBox="0 0 60 12" width="60" height="12" aria-hidden="true">
      <path d="M0 6H56M50 1l6 5-6 5" fill="none" stroke="currentColor" strokeWidth="1.5" />
    </svg>
  );
}

/** A reagent on one line (steps separated by a dot), for lists where a block would be too tall. */
export function ReagentInline({ text }: { text: string }) {
  const lines = text.replace(/\\Delta/g, "Δ").split(/\\\s+/).map((l) => l.trim());
  return (
    <span className="reagent-inline">
      {lines.map((l, i) => (
        <Fragment key={i}>
          {i > 0 && " · "}
          {formatLine(l)}
        </Fragment>
      ))}
    </span>
  );
}

/** One or more valid reagents for a step, separated by "or". */
export function Reagents({ options }: { options: string[] }) {
  return (
    <div className="reagents">
      {options.map((text, i) => (
        <Fragment key={i}>
          {i > 0 && <div className="or">or</div>}
          <Reagent text={text} />
        </Fragment>
      ))}
    </div>
  );
}


/** Friendlier names for a few internal labels (display only; the chemistry tables are unchanged). */
const FRIENDLY: Record<string, string> = {
  PBr3: "Alcohol to Alkyl Bromide (PBr3)",
  SOCl2: "Chlorination with SOCl2",
  PCC: "Oxidation with PCC",
  "Chromic Acid": "Oxidation with Chromic Acid",
  Lindlar: "Lindlar Reduction",
  Hydrogenation: "Catalytic Hydrogenation",
  "NaBH4, Aldehyde": "NaBH4 Reduction",
  "LiAlH4, Acid": "LiAlH4 Reduction",
};

export function displayName(name: string): string {
  if (FRIENDLY[name]) return FRIENDLY[name];
  if (/^[A-Za-z]+MgBr$/.test(name)) return `Grignard Addition (${name})`;
  if (/^NaS[A-Za-z]+$/.test(name)) return `Thiolate Substitution (${name})`;
  return name.replace("H30+", "H3O+"); // typo in one of the original names
}

/** Formulas get subscripts (Br2 -> Br₂), but mechanism labels such as SN2 and E2 are left alone. */
function NameText({ text }: { text: string }) {
  return (
    <>
      {text.split(/\b(SN[12]|E[12])\b/).map((part, i) =>
        i % 2 ? part : <Fragment key={i}>{formatLine(part)}</Fragment>,
      )}
    </>
  );
}

/** The reaction name(s) printed under a step's arrow; "or" mirrors the list of reagents above it. */
export function ReactionNames({ names }: { names: string[][] }) {
  return (
    <div className="rx-names">
      {names.map((group, i) => (
        <Fragment key={i}>
          {i > 0 && <div className="or">or</div>}
          <div><NameText text={group.map(displayName).join(" / ")} /></div>
        </Fragment>
      ))}
    </div>
  );
}
