# Synthetic (static site)

Organic-chemistry synthesis practice that runs entirely in the browser: no server, no database.
Hosted for free on GitHub Pages, which serves the prebuilt site in `docs/`.

```
docs/        the built website (what GitHub Pages serves; regenerate with `npm run build`)
site/        React + TypeScript source; src/lib/engine.ts picks problems in the browser
exporter/    Python + RDKit: runs the reaction engine once and writes the data the site uses
licenses/    font licenses
```

## Publish on GitHub Pages
1. Put this project in a **public** GitHub repository (free Pages sites need a public repo).
2. In the repo: **Settings → Pages → Build and deployment → Source: Deploy from a branch**,
   choose branch **main** and folder **/docs**, then Save.
3. After a minute or two your site is live at `https://<username>.github.io/<repository>/`
   (shown at the top of the Pages settings).

## Change things
- **Wording, layout, colors** (`site/src`): `cd site && npm install && npm run dev`, edit, then
  `npm run build`. The build rewrites `docs/`; commit it.
- **Reactions or starting molecules** (`exporter/chemistry/reactions.py`, `data.py`):
  ```bash
  pip install -r exporter/requirements.txt
  python exporter/export_site_data.py     # regenerates site/public/data/*
  cd site && npm install && npm run build
  ```
  Then commit the changed files, including `docs/`.
- Tests: `cd site && npm test` (checks the browser engine against the Python engine and the practice page)
  and `cd exporter && python -m pytest`.

## Notes
- `site/public/data/molecules.json` holds the drawing of every molecule (~3.5 MB, compresses to a few hundred KB).
- Pages use `#` URLs (e.g. `.../#/practice`) so links work on GitHub Pages without server settings.
- Elimination (E2) selectivity is not enforced, exactly as in the original Streamlit app: every possible alkene
  is accepted as a product.

## Fonts
Body text uses Nunito Sans (SIL OFL 1.1); headings use New Computer Modern (GUST Font License).
Details are in `licenses/`.
