# Function overview: slides, document and PDFs

The overview of all functions, in the order of the workflow, is generated
from the package itself, so it can be remade after every release:

1. `Rscript dev/overview/collect.R` reads the overview table of README.md,
   the sensitivity table, NAMESPACE, the help titles and the reference
   index of `_pkgdown.yml`, and writes `overview.json`. It reports any
   exported function missing from the reference index.
2. `node dev/overview/deck.js` writes `preENM_overview.pptx` (16:9,
   editable: theme, layouts, sections; figures from `man/figures`).
   Needs pptxgenjs (with its jszip), react, react-dom, react-icons and
   sharp on `NODE_PATH`. The colours of the logo are stored in the deck
   theme.
3. `node dev/overview/doc.js` writes `preENM_overview.docx` (A4). Needs
   docx on `NODE_PATH`.
   Both use `dev/logo_original.png`; `man/figures/logo.png` is the same
   picture with 256 colours, a fifth of the size, for the package.
4. PDFs: open the files in PowerPoint and Word and export, or
   `soffice --headless --convert-to pdf <file>`.
5. Website: the PDF of the slides is published as
   `pkgdown/assets/preENM_overview.pdf` (shown in
   `vignettes/articles/overview.Rmd`, menu "Learn"), with the first slide
   as `man/figures/overview_cover.png`. Copy both again after
   regenerating, so the slides show the current version.

The generated files are not kept in git (see `.gitignore`).
