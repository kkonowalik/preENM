// Function overview of preENM as an editable Word document (A4).
// Same data as the deck: dev/overview/overview.json (collect.R) and
// man/figures. Run from the package root with docx on NODE_PATH:
//   node dev/overview/doc.js
const path = require("path");
const fs = require("fs");
const {
  Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, ImageRun,
  HeadingLevel, AlignmentType, WidthType, ShadingType, BorderStyle, Footer,
  PageNumber, LevelFormat, ExternalHyperlink, PageBreak,
} = require("docx");

const ROOT = process.cwd();
const OUT = path.join(ROOT, "dev", "overview");
const FIG = (f) => path.join(ROOT, "man", "figures", f);
const LOGO = path.join(ROOT, "dev", "logo_original.png");
const D = JSON.parse(fs.readFileSync(path.join(OUT, "overview.json"), "utf8"));

const GREEN = "0F4030", BLUE = "1F6F9A", GREY = "507367", TINT = "EEF5F1", RULE = "D3DDD8";
const BODY = "Calibri", HEAD = "Cambria", MONO = "Courier New";
const PAGE_W = 11906, MARGIN = 1134, TEXT_W = PAGE_W - 2 * MARGIN; // A4, 2 cm margins

const fnList = (a) => [].concat(a).map((s) => s.replace(/`/g, ""));
function mdRuns(md, size = 20) {
  const out = [];
  md.replace(/`/g, "").split(/(\*\*[^*]+\*\*)/).forEach((p) => {
    if (!p) return;
    const b = p.startsWith("**");
    out.push(new TextRun({ text: b ? p.slice(2, -2) : p, bold: b, size }));
  });
  return out;
}
const P = (text, opts = {}) => new Paragraph({ spacing: { after: 120 }, ...opts,
  children: typeof text === "string" ? [new TextRun(text)] : text });
const H1 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun(t)] });
const H2 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun(t)] });
const link = (text, url) => new ExternalHyperlink({ link: url,
  children: [new TextRun({ text, style: "Hyperlink" })] });

const border = { style: BorderStyle.SINGLE, size: 4, color: RULE };
const noBorder = { style: BorderStyle.NONE, size: 0, color: "FFFFFF" };
const cellBorders = { top: noBorder, left: noBorder, right: noBorder, bottom: border };
function cell(children, width, opts = {}) {
  return new TableCell({ width: { size: width, type: WidthType.DXA }, borders: cellBorders,
    margins: { top: 60, bottom: 60, left: 100, right: 100 },
    shading: opts.fill ? { fill: opts.fill, type: ShadingType.CLEAR, color: "auto" } : undefined,
    verticalAlign: opts.valign, columnSpan: opts.span, children });
}
function headRow(labels, widths) {
  return new TableRow({ tableHeader: true, children: labels.map((l, i) => cell([new Paragraph({
    children: [new TextRun({ text: l, bold: true, size: 18, color: GREY })] })], widths[i])) });
}
function table(widths, rows) {
  return new Table({ width: { size: widths.reduce((a, b) => a + b, 0), type: WidthType.DXA },
    columnWidths: widths, rows });
}
const monoParas = (fns, size = 18) => fnList(fns).map((f) => new Paragraph({
  children: [new TextRun({ text: f, font: MONO, size, color: GREEN })] }));

function sectionTable(rows, accent) {
  const w = [850, 4300, TEXT_W - 850 - 4300];
  return table(w, [headRow(["Section", "What it does", "Functions"], w), ...rows.map((r) => new TableRow({
    cantSplit: true, children: [
      cell([new Paragraph({ alignment: AlignmentType.CENTER, children: [new TextRun({ text: r.section,
        bold: true, color: "FFFFFF", size: 20 })] })], w[0], { fill: accent, valign: "center" }),
      cell([new Paragraph({ children: mdRuns(r.what) })], w[1]),
      cell(monoParas(r.functions), w[2], { fill: TINT }),
    ] }))]);
}
function figure(file, caption, widthIn = 5.6) {
  const b = fs.readFileSync(FIG(file));
  const pw = b.readUInt32BE(16), ph = b.readUInt32BE(20);
  let w = widthIn * 96, h = w * ph / pw;
  if (h > 4.2 * 96) { h = 4.2 * 96; w = h * pw / ph; }
  return [
    new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 160, after: 40 }, keepNext: true,
      children: [new ImageRun({ type: "png", data: b, transformation: { width: Math.round(w), height: Math.round(h) },
        altText: { title: caption, description: caption, name: file } })] }),
    new Paragraph({ alignment: AlignmentType.CENTER, spacing: { after: 200 },
      children: [new TextRun({ text: caption, italics: true, size: 18, color: GREY })] }),
  ];
}

// ---- content ---------------------------------------------------------------
const byArticle = {};
D.overview.forEach((o) => {
  const a = o.url.replace(/.*\/articles\/([a-z0-9-]+)\.html.*/, "$1");
  (byArticle[a] = byArticle[a] || []).push(o);
});
const SITE = "https://kkonowalik.github.io/preENM/";
const parts = [
  ["Before modelling", "Sections 1–16: records, the accessible area, predictors, sampling bias and checks of the design, before any model is fitted.", GREEN, [
    ["Records and the accessible area (M)", "records-and-m", ["m_scenarios.png", "plot_m_scenarios(): the accessible area under several methods", 4.2]],
    ["Predictors", "predictors", ["climate_indices.png", "climate_indices(): indices from monthly climatologies"]],
    ["Imprecise records and sampling bias", "sampling-bias", ["env_thinning.png", "plot_env_thinning(): records kept by environmental thinning"]],
    ["Checking the design", "design-checks", ["niche_truncation.png", "plot_niche_truncation(): where M truncates the niche"]],
  ]],
  ["After modelling", "Sections 17–30: predictions from any software evaluated, validated, combined, mapped, compared and reported.", BLUE, [
    ["Evaluating and selecting models", "evaluation", ["pareto_example.png", "plot_pareto(): AUC against MAE with the Pareto front"]],
    ["Validation", "validation", ["folds.png", "plot_folds(): spatial cross-validation folds", 4.6]],
    ["Maps, ranges and uncertainty", "maps-and-uncertainty", ["ensemble.png", "plot_ensemble(): ensemble and the disagreement between models"]],
    ["Niches and reporting", "niches-and-reporting", ["niche_overlap.png", "plot_niche_overlap(): niche overlap and its tests", 3.2]],
  ]],
];

const children = [];
const logo = fs.readFileSync(LOGO);
children.push(
  new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 240, after: 200 }, children: [
    new ImageRun({ type: "png", data: logo, transformation: { width: 173, height: 200 },
      altText: { title: "preENM logo", description: "preENM hex logo", name: "logo" } })] }),
  new Paragraph({ heading: HeadingLevel.TITLE, alignment: AlignmentType.CENTER, children: [new TextRun("preENM")] }),
  new Paragraph({ alignment: AlignmentType.CENTER, spacing: { after: 120 }, children: [new TextRun({
    text: "Before and after ecological niche and species distribution models", size: 28, color: GREY })] }),
  new Paragraph({ alignment: AlignmentType.CENTER, spacing: { after: 360 }, children: [
    new TextRun({ text: `Function overview · version ${D.version} · ${D.n_functions} functions · `, size: 22 }),
    link("kkonowalik.github.io/preENM", SITE)] }),
);

children.push(H1("What preENM does"),
  P("preENM is a toolkit for data preparation, quality assessment, sensitivity analysis and evaluation throughout ecological niche and species distribution modelling (ENM/SDM). It covers every step before and after fitting, but never fits a model itself."),
  P([new TextRun({ text: "Before modelling ", bold: true }), new TextRun("it takes occurrence tables and raster stacks and returns cleaned records, calibration areas, selected predictors and sampling designs. ")]),
  P([new TextRun({ text: "After modelling ", bold: true }), new TextRun("it takes prediction rasters, extracted predictions or variable-importance tables from any software (biomod2, ENMeval, Maxent, tidymodels or your own code) and returns metrics, rankings, diagnostics, maps and reports.")]),
  H2("How preENM works"));
[
  ["Any modelling software. ", "The same checks apply whatever algorithm you use."],
  ["Results in plain words. ", "Every printout leads with an IN SHORT summary, says when a result cannot be judged, and marks which limits come from the literature and which are preENM defaults."],
  ["How much does it depend on your choices? ", "Most steps can be repeated under alternative choices (calibration areas, thinning, background, grain, folds, thresholds) to show how much the conclusions depend on them."],
  ["Figures ready for a paper. ", "Every function that draws a figure saves it: file = \"figure.png\", .pdf, .svg or both; width and height in pixels. Plots are ggplot2 objects."],
].forEach(([b, t]) => children.push(new Paragraph({ numbering: { reference: "bullets", level: 0 }, spacing: { after: 80 },
  children: [new TextRun({ text: b, bold: true }), new TextRun(t)] })));

for (const [title, text, accent, arts] of parts) {
  children.push(new Paragraph({ children: [new PageBreak()] }), H1(title), P(text));
  for (const [t, art, [fig, cap, fw]] of arts) {
    children.push(H2(t), P([new TextRun("Manual: "), link(`${SITE}articles/${art}.html`, `${SITE}articles/${art}.html`)],
      { spacing: { after: 100 } }), sectionTable(byArticle[art], accent), ...figure(fig, cap, fw));
  }
}

children.push(H1("Across the workflow"),
  H2("How much does the result depend on your choices?"),
  P("Each of these functions repeats a step under alternative choices; ?sensitivity_analyses lists them all."));
{
  const w = [4200, TEXT_W - 4200 - 900, 900];
  children.push(table(w, [headRow(["Choice tested", "Functions", "Section"], w), ...D.sensitivity.map((r) => new TableRow({
    cantSplit: true, children: [
      cell([P(r.choice, { spacing: { after: 0 } })], w[0]),
      cell(monoParas(r.functions), w[1], { fill: TINT }),
      cell([new Paragraph({ alignment: AlignmentType.CENTER, children: [new TextRun({ text: r.section, bold: true, color: GREEN })] })], w[2]),
    ] }))]));
}
children.push(H2("With biomod2: the round trip"),
  P("to_biomod2() hands the records, background sets, predictors and folds chosen with preENM to biomod2; biomod2's predictions and variable importance go back into preENM. preENM fits nothing."));
[
  ["preENM: ", "records thinned, M, predictors, background sets (sample_background(n_sets = )), folds (spatial_folds() and others)."],
  ["to_biomod2(): ", "the design as arguments of BIOMOD_FormatingData() and BIOMOD_Modeling(), with PA.strategy = \"user.defined\" and CV.strategy = \"user.defined\"."],
  ["biomod2: ", "BIOMOD_FormatingData(), BIOMOD_Modeling(), BIOMOD_Projection()."],
  ["preENM: ", "get_predictions() into evaluate_models(), select_models(), ensemble_models(), thresholds(); get_variables_importance() into importance_stability()."],
].forEach(([b, t]) => children.push(new Paragraph({ numbering: { reference: "steps", level: 0 }, spacing: { after: 80 },
  children: [new TextRun({ text: b, bold: true }), new TextRun(t)] })));
children.push(...figure("biomod2_pareto.png", "18 biomod2 models (GLM, GAM, RF; two pseudo-absence sets; three spatial folds) evaluated by preENM", 3.6));

children.push(new Paragraph({ children: [new PageBreak()] }), H1(`All ${D.n_functions} functions`),
  P("Grouped as in the function reference of the website, alphabetically within each group, with the title of each help page."));
{
  const w = [3500, TEXT_W - 3500];
  for (const g of D.groups) {
    children.push(H2(`${g.title} (${g.functions.length})`));
    const fs_ = [...g.functions].sort((a, b) => a.name.localeCompare(b.name));
    children.push(table(w, fs_.map((f) => new TableRow({ cantSplit: true, children: [
      cell([new Paragraph({ children: [new TextRun({ text: f.name + "()", font: MONO, size: 18, bold: true, color: GREEN })] })], w[0]),
      cell([new Paragraph({ children: [new TextRun({ text: f.title, size: 19 })] })], w[1]),
    ] }))));
  }
}

children.push(H1("Getting started"),
  P("Install from GitHub:"),
  new Paragraph({ spacing: { after: 160 }, shading: { fill: TINT, type: ShadingType.CLEAR, color: "auto" },
    children: [new TextRun({ text: "remotes::install_github(\"kkonowalik/preENM\")", font: MONO, size: 20 })] }),
  P([new TextRun("The manual, a runnable Get started on simulated data and the function reference are at "), link("kkonowalik.github.io/preENM", SITE), new TextRun(".")]),
  P([new TextRun({ text: "Please cite: ", bold: true }), new TextRun("Konowalik, K., Nosol, A. (2021). Evaluation metrics and validation of presence-only species distribution models based on distributional maps with varying coverage. Scientific Reports 11, 1482. "),
    link("https://doi.org/10.1038/s41598-020-80062-1", "https://doi.org/10.1038/s41598-020-80062-1")]));

const doc = new Document({
  title: "preENM: function overview",
  description: "Functions of the R package preENM, in the order of the workflow",
  styles: {
    default: { document: { run: { font: BODY, size: 22 } } },
    paragraphStyles: [
      { id: "Title", name: "Title", basedOn: "Normal", next: "Normal", run: { font: HEAD, size: 64, bold: true, color: GREEN },
        paragraph: { spacing: { before: 0, after: 120 }, keepNext: true } },
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { font: HEAD, size: 36, bold: true, color: GREEN }, paragraph: { spacing: { before: 240, after: 160 }, keepNext: true, outlineLevel: 0 } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { font: HEAD, size: 27, bold: true, color: GREEN }, paragraph: { spacing: { before: 280, after: 100 }, keepNext: true, outlineLevel: 1 } },
    ],
  },
  numbering: { config: [
    { reference: "bullets", levels: [{ level: 0, format: LevelFormat.BULLET, text: "•", alignment: AlignmentType.LEFT,
      style: { paragraph: { indent: { left: 360, hanging: 260 } } } }] },
    { reference: "steps", levels: [{ level: 0, format: LevelFormat.DECIMAL, text: "%1.", alignment: AlignmentType.LEFT,
      style: { paragraph: { indent: { left: 360, hanging: 300 } } } }] },
  ] },
  sections: [{
    properties: { page: { size: { width: PAGE_W, height: 16838 }, margin: { top: MARGIN, bottom: MARGIN, left: MARGIN, right: MARGIN } } },
    footers: { default: new Footer({ children: [new Paragraph({ alignment: AlignmentType.RIGHT, children: [
      new TextRun({ text: `preENM ${D.version} · function overview · page `, size: 16, color: GREY }),
      new TextRun({ children: [PageNumber.CURRENT], size: 16, color: GREY })] })] }) },
    children,
  }],
});
Packer.toBuffer(doc).then((buf) => {
  const f = path.join(OUT, "preENM_overview.docx");
  fs.writeFileSync(f, buf);
  console.log("written", f);
});
