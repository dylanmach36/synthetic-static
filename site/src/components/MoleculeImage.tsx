/** Shows a molecule drawing. The SVG is a data URI in an <img>, so it never becomes page markup. */
export default function MoleculeImage({ svg, smiles, width }: { svg: string; smiles: string; width: number }) {
  const src = `data:image/svg+xml;utf8,${encodeURIComponent(svg)}`;
  return <img className="molecule" src={src} alt={`Molecule ${smiles}`} style={{ width: "100%", maxWidth: width }} />;
}
