# Synthetic (static site)

Organic-chemistry synthesis practice that runs entirely in the browser: no server, no database.
Hosted for free on GitHub Pages, which serves the prebuilt site in `docs/`.

```
docs/        the built website (what GitHub Pages serves; regenerate with `npm run build`)
site/        React + TypeScript source; src/lib/engine.ts picks problems in the browser
exporter/    Python + RDKit: runs the reaction engine once and writes the data the site uses
licenses/    font licenses
```


## Notes
- `site/public/data/molecules.json` holds the drawing of every molecule (~3.5 MB, compresses to a few hundred KB).
- Pages use `#` URLs (e.g. `.../#/practice`) so links work on GitHub Pages without server settings.
- Elimination (E2) selectivity is not enforced, exactly as in the original Streamlit app: every possible alkene
  is accepted as a product.

## Fonts
Body text uses Nunito Sans (SIL OFL 1.1); headings use New Computer Modern (GUST Font License).
Details are in `licenses/`.
