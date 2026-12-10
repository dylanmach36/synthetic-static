/** Shows one molecule drawing (an SVG file loaded on demand and cached by the browser). */
export default function MoleculeImage({ file, smiles, width }: { file: string; smiles: string; width: number }) {
  return (
    <img className="molecule" src={`${import.meta.env.BASE_URL}mol/${file}.svg`} alt={`Molecule ${smiles}`}
         loading="lazy" decoding="async" style={{ width: "100%", maxWidth: width, aspectRatio: "1 / 1" }} />
  );
}
