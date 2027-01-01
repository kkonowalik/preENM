// Function overview of preENM as an editable PowerPoint deck.
// Data: dev/overview/overview.json (made by collect.R); figures: man/figures.
// Run from the package root, with pptxgenjs, react, react-dom, react-icons
// and sharp on NODE_PATH (see README.md in this folder):
//   Rscript dev/overview/collect.R && node dev/overview/deck.js
const path = require("path");
const fs = require("fs");
const pptxgen = require("pptxgenjs");
const React = require("react");
const ReactDOMServer = require("react-dom/server");
const sharp = require("sharp");
const fa = require("react-icons/fa");

const ROOT = process.cwd();
const OUT = path.join(ROOT, "dev", "overview");
const FIG = (f) => path.join(ROOT, "man", "figures", f);
const LOGO = path.join(ROOT, "dev", "logo_original.png");
const D = JSON.parse(fs.readFileSync(path.join(OUT, "overview.json"), "utf8"));

// Colours of the logo: dark green, grey-green, light blue, the gold dots
const THEME = {
  name: "preENM",
  headFontFace: "Cambria",
  bodyFontFace: "Calibri",
  colors: {
    dk1: "1F2A26", lt1: "FFFFFF", dk2: "0F4030", lt2: "EEF5F1",
    accent1: "0F4030", accent2: "1F6F9A", accent3: "D9A800",
    accent4: "507367", accent5: "CEEAF5", accent6: "E3EFF6",
    hlink: "1F6F9A", folHlink: "507367",
  },
};
const HEX = THEME.colors;

// Store the colours in the deck theme: pptxgenjs writes Office's default
// ones, and the slides name their colours by their place in the theme
async function applyTheme(file) {
  const JSZip = require("jszip");
  const zip = await JSZip.loadAsync(fs.readFileSync(file));
  const parts = Object.keys(zip.files).filter((f) => /^ppt\/theme\/theme\d+\.xml$/.test(f));
  const scheme = `<a:clrScheme name="${THEME.name}">` + Object.entries(THEME.colors)
    .map(([k, v]) => `<a:${k}><a:srgbClr val="${v}"/></a:${k}>`).join("") + "</a:clrScheme>";
  let n = 0;
  for (const p of parts) {
    const xml = await zip.file(p).async("string");
    const out = xml.replace(/<a:clrScheme[\s\S]*?<\/a:clrScheme>/, () => { n += 1; return scheme; });
    zip.file(p, out);
  }
  if (!n) throw new Error("No colour scheme found in the deck theme");
  fs.writeFileSync(file, await zip.generateAsync({ type: "nodebuffer", compression: "DEFLATE" }));
}
const MONO = "Courier New";

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE"; // 13.333 x 7.5 in
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "preENM: function overview";
pres.subject = "Functions of the R package preENM, in the order of the workflow";
const C = pres.SchemeColor;
const W = 13.333, H = 7.5;
const FOOT = `preENM ${D.version}  ·  function overview  ·  kkonowalik.github.io/preENM`;

// ---- layouts ---------------------------------------------------------------
pres.defineSlideMaster({
  title: "Title",
  background: { color: HEX.dk2 },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.7, y: 2.0, w: 7.6, h: 1.3,
      fontFace: THEME.headFontFace, fontSize: 54, bold: true, color: C.background1, valign: "bottom", align: "left", margin: 0 },
      text: "Title" } },
    { placeholder: { options: { name: "body", type: "body", x: 0.7, y: 3.5, w: 7.6, h: 2.6,
      fontSize: 20, color: C.accent5, valign: "top", align: "left", margin: 0 }, text: "Subtitle" } },
  ],
});
pres.defineSlideMaster({
  title: "Divider",
  background: { color: HEX.dk2 },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.7, y: 2.6, w: 9.5, h: 1.1,
      fontFace: THEME.headFontFace, fontSize: 44, bold: true, color: C.background1, valign: "bottom", align: "left", margin: 0 },
      text: "Divider" } },
    { placeholder: { options: { name: "body", type: "body", x: 0.7, y: 3.85, w: 9.5, h: 1.6,
      fontSize: 20, color: C.accent5, valign: "top", align: "left", margin: 0 }, text: "Text" } },
    { text: { text: FOOT, options: { x: 0.7, y: 6.95, w: 9, h: 0.3, fontSize: 10, color: C.accent5, margin: 0 } } },
  ],
  slideNumber: { x: 12.2, y: 6.95, w: 0.6, h: 0.3, fontSize: 10, color: C.accent5, align: "right" },
});
pres.defineSlideMaster({
  title: "Content",
  background: { color: HEX.lt1 },
  margin: [0.5, 0.5, 0.75, 0.5],
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.5, y: 0.35, w: 12.33, h: 0.8,
      fontFace: THEME.headFontFace, fontSize: 30, bold: true, color: C.text2, valign: "middle", align: "left", margin: 0 },
      text: "Title" } },
    { text: { text: FOOT, options: { x: 0.5, y: 6.98, w: 9, h: 0.3, fontSize: 10, color: C.accent4, margin: 0 } } },
  ],
  slideNumber: { x: 12.23, y: 6.98, w: 0.6, h: 0.3, fontSize: 10, color: C.accent4, align: "right" },
});

// ---- helpers ---------------------------------------------------------------
async function icon(Comp, hex) {
  const svg = ReactDOMServer.renderToStaticMarkup(React.createElement(Comp, { color: "#" + hex, size: 256 }));
  const buf = await sharp(Buffer.from(svg)).png().toBuffer();
  return "image/png;base64," + buf.toString("base64");
}
function imgSize(f) {
  const b = fs.readFileSync(FIG(f));
  return { w: b.readUInt32BE(16), h: b.readUInt32BE(20) };
}
// "**bold** rest" -> text runs
function runs(md, base) {
  const out = [];
  md.replace(/`/g, "").split(/(\*\*[^*]+\*\*)/).forEach((p) => {
    if (!p) return;
    const b = p.startsWith("**");
    out.push({ text: b ? p.slice(2, -2) : p, options: Object.assign({}, base, { bold: b }) });
  });
  return out;
}
const fnText = (a) => [].concat(a).map((s) => s.replace(/`/g, "")).join(", ");
function addSection(title) { pres.addSection({ title }); return title; }
function slide(master, section) { return pres.addSlide({ masterName: master, sectionTitle: section }); }
function chip(s, x, y, w, h, text, fill, fontSize, textColor) {
  s.addText(text, { shape: pres.shapes.ROUNDED_RECTANGLE, rectRadius: 0.08, x, y, w, h,
    fill: { color: fill }, color: textColor || C.background1, bold: true, fontSize: fontSize || 14,
    align: "center", valign: "middle", margin: 0, isTextBox: true, objectName: "chip " + text });
}

// figures stacked in the right column, each with a caption
function figures(s, figs, x0 = 8.95, wMax = 3.88, y0 = 1.35, yMax = 6.75) {
  let y = y0;
  const items = figs.map(([f, cap]) => {
    const { w, h } = imgSize(f);
    let fw = wMax, fh = wMax * h / w;
    if (fh > 3.7) { fh = 3.7; fw = fh * w / h; }
    return { f, cap, fw, fh };
  });
  const caps = items.length * 0.45 - 0.15, sumH = items.reduce((a, it) => a + it.fh, 0);
  if (sumH + caps > yMax - y0) {
    const k = (yMax - y0 - caps) / sumH;
    items.forEach((it) => { it.fw *= k; it.fh *= k; });
  }
  const need = items.reduce((a, it) => a + it.fh + 0.45, 0) - 0.15;
  if (need < yMax - y0) y = y0 + (yMax - y0 - need) / 2;
  items.forEach((it) => {
        s.addImage({ path: FIG(it.f), x: x0 + (wMax - it.fw) / 2, y, w: it.fw, h: it.fh,
      altText: it.cap, objectName: "figure " + it.f });
    s.addText(it.cap, { x: x0, y: y + it.fh + 0.03, w: wMax, h: 0.27, fontSize: 10, italic: true,
      color: C.accent4, align: "center", margin: 0, isTextBox: true });
    y += it.fh + 0.45;
  });
}

const RULE = { type: "solid", pt: 0.75, color: "D3DDD8" };
const NONE = { type: "none" };
function sectionTable(s, rows, accent) {
  const head = ["Section", "What it does", "Functions"].map((t) => ({ text: t,
    options: { bold: true, fontSize: 11, color: C.accent4, border: [NONE, NONE, RULE, NONE], valign: "bottom" } }));
  const body = rows.map((r) => [
    { text: r.section, options: { bold: true, fontSize: 14, color: C.background1, fill: { color: accent },
      align: "center", valign: "middle", border: [RULE, NONE, RULE, NONE] } },
    { text: runs(r.what, { fontSize: 14, color: C.text1 }), options: { valign: "top", border: [NONE, NONE, RULE, NONE] } },
    { text: fnText(r.functions), options: { fontFace: MONO, fontSize: 12.5, color: C.text2, valign: "top",
      fill: { color: HEX.lt2 }, border: [NONE, NONE, RULE, NONE] } },
  ]);
  s.addTable([head, ...body], { x: 0.5, y: 1.35, w: 8.15, colW: [0.85, 3.8, 3.5],
    margin: [0.08, 0.1, 0.08, 0.1], fontFace: THEME.bodyFontFace, autoPage: false, objectName: "sections" });
}

// ---- data by article -------------------------------------------------------
const byArticle = {};
D.overview.forEach((o) => {
  const a = o.url.replace(/.*\/articles\/([a-z0-9-]+)\.html.*/, "$1");
  (byArticle[a] = byArticle[a] || []).push(o);
});
const pick = (a, secs) => byArticle[a].filter((o) => secs.includes(o.section));

// ---- build -----------------------------------------------------------------
(async () => {
  const GREEN = C.accent1, BLUE = C.accent2;

  // 1. title
  let sec = addSection("Introduction");
  let s = slide("Title", sec);
  s.addText("preENM", { placeholder: "title" });
  s.addText([
    { text: "Before and after ecological niche and species distribution models", options: { breakLine: true } },
    { text: " ", options: { fontSize: 10, breakLine: true } },
    { text: `Function overview  ·  version ${D.version}  ·  ${D.n_functions} functions`, options: { fontSize: 16, color: C.background1, breakLine: true } },
    { text: "kkonowalik.github.io/preENM", options: { fontSize: 16, color: C.accent3, breakLine: true } },
    { text: "doi.org/10.5281/zenodo.25007923", options: { fontSize: 14, color: C.accent3 } },
  ], { placeholder: "body" });
  s.addImage({ path: LOGO, x: 8.95, y: 1.05, w: 4.5 * 519 / 600, h: 4.5, altText: "preENM hex logo" });
  s.addNotes("preENM covers the steps before and after fitting ENM/SDM models with any software. This deck lists every function in the order of the workflow; the website holds the full manual.");

  // 2. the workflow around the modelling software
  s = slide("Content", sec);
  s.addText("preENM never fits a model: it works around your software", { placeholder: "title" });
  const before = [["1–3", "Records and accessible area (M)"], ["4–5", "Predictors and their selection"],
    ["6–10", "Imprecise records and sampling bias"], ["11–16", "Checking the design"]];
  const after = [["17–18", "Evaluating and selecting models"], ["19–20", "Validation"],
    ["21–28", "Maps, ranges and uncertainty"], ["29–30", "Niches and reporting"]];
  const col = (items, x, accent, tint, label) => {
    s.addText(label, { x, y: 1.4, w: 3.7, h: 0.4, fontSize: 16, bold: true, color: accent, margin: 0, isTextBox: true });
    items.forEach(([n, t], i) => {
      const y = 1.95 + i * 1.2;
      s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w: 3.7, h: 1.0, rectRadius: 0.1, fill: { color: tint },
        line: { color: tint }, objectName: "tile " + t });
      chip(s, x + 0.15, y + 0.2, 0.95, 0.6, n, accent, 14);
      s.addText(t, { x: x + 1.25, y, w: 2.35, h: 1.0, fontSize: 15, color: C.text1, valign: "middle", margin: 0, isTextBox: true });
    });
  };
  col(before, 0.5, GREEN, C.background2, "Before modelling");
  col(after, 9.13, BLUE, C.accent6, "After modelling");
  s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x: 4.95, y: 2.35, w: 3.43, h: 3.6, rectRadius: 0.15,
    fill: { color: C.text2 }, line: { color: C.text2 }, objectName: "your software" });
  s.addText([
    { text: "Your modelling software", options: { bold: true, fontSize: 18, breakLine: true } },
    { text: " ", options: { fontSize: 8, breakLine: true } },
    { text: "biomod2, Maxent, ENMeval, sdm, flexsdm, tidysdm, ENMTools or your own code", options: { fontSize: 14, color: C.accent5 } },
  ], { x: 5.15, y: 2.55, w: 3.03, h: 3.2, color: C.background1, align: "center", valign: "middle", margin: 0, isTextBox: true });
  s.addShape(pres.shapes.LINE, { x: 4.3, y: 4.15, w: 0.6, h: 0, line: { color: C.accent4, width: 2.5, endArrowType: "triangle" } });
  s.addShape(pres.shapes.LINE, { x: 8.43, y: 4.15, w: 0.6, h: 0, line: { color: C.accent4, width: 2.5, endArrowType: "triangle" } });
  s.addText("records, M, predictors, background, folds", { x: 4.95, y: 1.45, w: 3.43, h: 0.75, fontSize: 12,
    italic: true, color: C.accent4, align: "center", valign: "bottom", margin: 0, isTextBox: true });
  s.addText("predictions, variable importance", { x: 4.95, y: 6.05, w: 3.43, h: 0.5, fontSize: 12,
    italic: true, color: C.accent4, align: "center", valign: "top", margin: 0, isTextBox: true });
  s.addNotes("Before modelling preENM consumes occurrence tables and raster stacks and emits cleaned data, calibration areas, selected predictors and sampling designs. After modelling it consumes prediction rasters, extracted predictions or variable-importance tables from any software and emits metrics, rankings, diagnostics and reports.");

  // 3. four principles
  s = slide("Content", sec);
  s.addText("How preENM works", { placeholder: "title" });
  const cards = [
    [fa.FaPuzzlePiece, "Any software, one workflow", "Takes records, rasters and predictions from any software. The result of one step is the input of the next, without unpacking (?step_results)."],
    [fa.FaCommentDots, "Results in plain words", "Every printout leads with an IN SHORT summary, says when a result cannot be judged, and marks which limits come from the literature and which are preENM defaults."],
    [fa.FaSlidersH, "How much does it depend on your choices?", "Most steps can be repeated under alternative choices (calibration areas, thinning, background, grain, folds, thresholds) to show how much the conclusions depend on them."],
    [fa.FaChartArea, "Figures ready for a paper", "Every function that draws a figure saves it: file = \"figure.png\", .pdf, .svg or both; width and height in pixels. Plots are ggplot2 objects."],
  ];
  for (let i = 0; i < cards.length; i++) {
    const [Ic, head, txt] = cards[i];
    const x = 0.5 + (i % 2) * 6.27, y = 1.45 + Math.floor(i / 2) * 2.7;
    s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w: 6.06, h: 2.45, rectRadius: 0.12,
      fill: { color: C.background2 }, line: { color: C.background2 }, objectName: "card " + head });
    s.addShape(pres.shapes.OVAL, { x: x + 0.3, y: y + 0.35, w: 0.9, h: 0.9, fill: { color: C.accent1 },
      line: { color: C.accent1 }, objectName: "icon circle" });
    s.addImage({ data: await icon(Ic, "FFFFFF"), x: x + 0.53, y: y + 0.58, w: 0.44, h: 0.44, altText: head });
    s.addText(head, { x: x + 1.45, y: y + 0.3, w: 4.4, h: 0.6, fontSize: 18, bold: true, color: C.text2,
      valign: "middle", margin: 0, isTextBox: true });
    s.addText(txt, { x: x + 1.45, y: y + 0.95, w: 4.4, h: 1.35, fontSize: 14, color: C.text1, valign: "top",
      margin: 0, isTextBox: true });
  }

  // article slides
  const parts = [
    ["Before modelling", "Sections 1–16: records, the accessible area, predictors, sampling bias and checks of the design, before any model is fitted.", GREEN, [
      ["Records and the accessible area (M)", "records-and-m", ["1", "2", "3"], [["m_scenarios.png", "plot_m_scenarios(): M under several methods"]]],
      ["Predictors", "predictors", ["4.1", "4.2", "4.3"], [["climate_indices.png", "climate_indices(): indices from monthly data"], ["bio8_temp_wet_weighted.png", "bio8 against its smooth substitute temp_wet_weighted"]]],
      ["Predictors (continued)", "predictors", ["4.4", "4.5"], [["terrain.png", "topo_indices(): terrain from a DEM"]]],
      ["Selecting predictors", "predictors", ["5"], [["variable_sets.png", "plot_variable_sets(): sets passing in every period"], ["variable_tree.png", "plot_variable_tree(): correlated predictors"]]],
      ["Imprecise records and sampling bias", "sampling-bias", ["6", "7", "8"], [["jitter.png", "plot_jitter(): replicates within uncertainty"], ["env_thinning.png", "plot_env_thinning(): environmental thinning"]]],
      ["Sampling bias (continued)", "sampling-bias", ["9", "10"], [["target_group.png", "plot_target_group(): was the target group alike?"], ["bias_sensitivity.png", "plot_bias_sensitivity(): designs compared"]]],
      ["Checking the design", "design-checks", ["11", "12", "13"], [["niche_truncation.png", "plot_niche_truncation(): truncation by M"], ["random_variables.png", "random_variables(): a layer and two random ones"]]],
      ["Checking the design (continued)", "design-checks", ["13.1", "14", "15", "15.1", "16"], [["niche_scaling.png", "plot_niche_scaling(): niche breadth across grains"], ["extrapolation.png", "extrapolation_risk(): NT1, NT2 and MOP"]]],
    ]],
    ["After modelling", "Sections 17–30: predictions from any software evaluated, validated, combined, mapped, compared and reported.", BLUE, [
      ["Evaluating and selecting models", "evaluation", ["17", "17.3", "17.5", "17.6"], [["pareto_example.png", "plot_pareto(): AUC against MAE, Pareto front"], ["selection_zoom.png", "plot_selection(): zoom on the selected models"]]],
      ["Evaluating models (continued)", "evaluation", ["18.1", "18.2", "18.3", "18.4", "18.5"], [["response_check.png", "plot_response_check(): response shapes"], ["importance_stability.png", "plot_importance_stability()"]]],
      ["Validation", "validation", ["19", "19.1", "19.2", "19.3"], [["folds.png", "plot_folds(): spatial folds"]]],
      ["Validation (continued)", "validation", ["19.4", "19.5", "19.6", "20"], [["accuracy_novelty.png", "plot_accuracy_by_novelty(): accuracy by coverage"], ["cv_sensitivity.png", "plot_cv_sensitivity(): fold designs compared"]]],
      ["Ensembles, thresholds and ranges", "maps-and-uncertainty", ["21", "21.1", "22", "23"], [["ensemble.png", "plot_ensemble(): ensemble and disagreement"], ["range_metrics.png", "plot_range_metrics(): EOO, AOO by rule"]]],
      ["Range shifts and trends", "maps-and-uncertainty", ["23.1", "23.2", "23.3", "23.4"], [["suitability_trend.png", "plot_suitability_trend(): trend over time"]]],
      ["Uncertainty of projections", "maps-and-uncertainty", ["24", "25", "25.1", "26", "27"], [["partition.png", "plot_partition(): sources of uncertainty"], ["ignorance.png", "plot_ignorance(): where data are sparse"]]],
      ["Do the diagnostics work?", "maps-and-uncertainty", ["28"], [["benchmark_diagnostics.png", "plot_benchmark_diagnostics(): diagnostics against known truth"], ["reliability_report.png", "plot_reliability_report(): sources side by side"]]],
      ["Niches and reporting", "niches-and-reporting", ["29", "30", "30.1"], [["niche_overlap.png", "plot_niche_overlap(): overlap and tests"]]],
    ]],
  ];
  for (const [ptitle, ptext, accent, slides] of parts) {
    sec = addSection(ptitle);
    s = slide("Divider", sec);
    s.addText(ptitle, { placeholder: "title" });
    s.addText(ptext, { placeholder: "body" });
    for (const [t, art, secs, figs] of slides) {
      s = slide("Content", sec);
      s.addText(t, { placeholder: "title" });
      const rows = pick(art, secs);
      if (rows.length !== secs.length) throw new Error("Missing rows for " + t);
      sectionTable(s, rows, accent);
      figures(s, figs);
      s.addNotes("Manual: https://kkonowalik.github.io/preENM/articles/" + art + ".html");
    }
  }

  // across the workflow: sensitivity and biomod2
  sec = addSection("Across the workflow");
  s = slide("Divider", sec);
  s.addText("Across the workflow", { placeholder: "title" });
  s.addText("Sensitivity to the choices of the analysis, and preENM together with modelling programs.", { placeholder: "body" });

  const shead = ["Choice tested", "Functions", "Section"].map((t) => ({ text: t,
    options: { bold: true, fontSize: 11, color: C.accent4, border: [NONE, NONE, RULE, NONE] } }));
  const srow = (r) => [
    { text: r.choice, options: { fontSize: 13, color: C.text1, border: [NONE, NONE, RULE, NONE] } },
    { text: fnText(r.functions), options: { fontFace: MONO, fontSize: 11.5, color: C.text2, fill: { color: HEX.lt2 }, border: [NONE, NONE, RULE, NONE] } },
    { text: r.section, options: { fontSize: 12, bold: true, color: C.text2, align: "center", border: [NONE, NONE, RULE, NONE] } },
  ];
  // before modelling (sections up to 16) and after it, on two slides
  const sBefore = D.sensitivity.filter((r) => parseFloat(r.section) < 17);
  const sAfter = D.sensitivity.filter((r) => parseFloat(r.section) >= 17);
  const sparts = [
    ["How much does the result depend on your choices?", sBefore,
     [["m_scenarios.png", "plot_m_scenarios(): M under several methods"], ["replicate_designs.png", "plot_replicate_sufficiency(): how many runs and sets"]]],
    ["How much does the result depend on your choices? (continued)", sAfter,
     [["cv_sensitivity.png", "plot_cv_sensitivity(): fold designs compared"], ["partition.png", "plot_partition(): sources of uncertainty"]]],
  ];
  for (const [title, rows, figs] of sparts) {
    s = slide("Content", sec);
    s.addText(title, { placeholder: "title" });
    s.addTable([shead, ...rows.map(srow)], { x: 0.5, y: 1.3, w: 8.15, colW: [3.85, 3.5, 0.8], margin: [0.035, 0.08, 0.035, 0.08],
      fontFace: THEME.bodyFontFace, valign: "middle", objectName: "sensitivity analyses" });
    figures(s, figs);
    s.addNotes("?sensitivity_analyses lists all of them. Each sensitivity printout ends with the same closing line, so the results can be reported together.");
  }

  s = slide("Content", sec);
  s.addText("With biomod2: the round trip", { placeholder: "title" });
  const steps = [
    ["preENM", "Records thinned, M, predictors, background sets (sample_background(n_sets = )), folds (spatial_folds() and others)", C.accent1, C.background2],
    ["to_biomod2()", "The design as arguments: PA.strategy = \"user.defined\", CV.strategy = \"user.defined\"; full_models = TRUE adds models of all records", C.accent3, C.background2],
    ["biomod2", "BIOMOD_FormatingData(), BIOMOD_Modeling(), BIOMOD_Projection(); preENM fits nothing", C.text2, C.accent6],
    ["preENM", "biomod2_cv() for the held-out scores, into evaluate_cv() and worst_fold(); projections into evaluate_models(), select_models(), ensemble_models(), thresholds(); get_variables_importance() into importance_stability()", C.accent2, C.accent6],
  ];
  steps.forEach(([h, t, fill, tint], i) => {
    const y = 1.4 + i * 1.33;
    s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x: 0.5, y, w: 8.15, h: 1.1, rectRadius: 0.1, fill: { color: tint },
      line: { color: tint }, objectName: "step " + (i + 1) });
    chip(s, 0.65, y + 0.2, 1.9, 0.7, h, fill, 14, fill === C.accent3 ? C.text1 : undefined);
    s.addText(t, { x: 2.8, y, w: 5.7, h: 1.1, fontSize: 13.5, color: C.text1, valign: "middle", margin: 0, isTextBox: true });
    if (i < steps.length - 1) s.addShape(pres.shapes.LINE, { x: 1.6, y: y + 1.1, w: 0, h: 0.23,
      line: { color: C.accent4, width: 2, endArrowType: "triangle" } });
  });
  figures(s, [["biomod2_pareto.png", "18 biomod2 models evaluated by preENM"]]);
  s.addText("Tested with biomod2 4.3-4-8: the held-out AUC of every run equals biomod2's own.",
    { x: 0.5, y: 6.62, w: 8.15, h: 0.3, fontSize: 12, italic: true, color: C.accent4, margin: 0, isTextBox: true });
  s.addNotes("Article: https://kkonowalik.github.io/preENM/articles/biomod2.html");

  s = slide("Content", sec);
  s.addText("With other modelling programs", { placeholder: "title" });
  const ohead = ["Program", "preENM", "What the program gets", "Back into preENM", "Tested version"].map((t) => ({ text: t,
    options: { bold: true, fontSize: 11, color: C.accent4, border: [NONE, NONE, RULE, NONE] } }));
  const orows = [
    ["Maxent (Java)", "to_maxent(), read_maxent()", "SWD files, ASCII grids, a training and test file per fold, a script", "importance, AUCs, prediction grids", "3.4.4"],
    ["ENMeval", "to_enmeval()", "occs, bg, envs, partitions = \"user\", user.grp", "e@predictions", "2.0"],
    ["predicts, dismo", "to_predicts()", "x, p, a and fold vectors; a values table", "predict()", "0.2 (predicts)"],
    ["sdm", "to_sdm()", "sdmData() arguments; one set per fold, held-out fold as test data", "predict(), getVarImp()", "1.2-59"],
    ["flexsdm", "to_flexsdm()", "pr_ab tables with .part, background apart", "sdm_predict()", "1.4.2"],
    ["tidysdm", "to_tidysdm()", "sf table with class, folds as an rset", "predict_raster()", "1.0.4"],
    ["ENMTools", "to_enmtools()", "enmtools.species with background and M as range", "m$suitability", "1.1"],
    ["voluModel (3D)", "to_volumodel()", "maxent_df, occs and folds in three dimensions", "slices sampled with xyzSample()", "0.2.5"],
    ["Hmsc (joint)", "community_matrix(), to_hmsc()", "site x species matrix of complete cells; Y, XData, spatial level, folds", "hmsc_maps(): one raster per species", "3.3-7"],
    ["Wallace", "to_wallace()", "records CSV, M polygon, GeoTIFF layers", "downloaded maps", "files only"],
    ["proniche (presence-only)", "terra::extract()", "predictor values at the records; no background", "predict(), rescaled to 0-1 first", "0.6"],
  ].map((r) => [
    { text: r[0], options: { fontSize: 12.5, bold: true, color: C.text2, border: [NONE, NONE, RULE, NONE] } },
    { text: fnText(r[1]), options: { fontFace: MONO, fontSize: 11, color: C.text2, fill: { color: HEX.lt2 }, border: [NONE, NONE, RULE, NONE] } },
    { text: r[2], options: { fontSize: 12, color: C.text1, border: [NONE, NONE, RULE, NONE] } },
    { text: r[3], options: { fontSize: 12, color: C.text1, border: [NONE, NONE, RULE, NONE] } },
    { text: r[4], options: { fontSize: 12, color: C.text1, border: [NONE, NONE, RULE, NONE] } },
  ]);
  s.addTable([ohead, ...orows], { x: 0.5, y: 1.3, w: 12.33, colW: [1.85, 3.0, 3.93, 2.35, 1.2], margin: [0.04, 0.08, 0.04, 0.08],
    fontFace: THEME.bodyFontFace, valign: "middle", objectName: "other programs" });
  s.addText("Each takes the records and predictors prepared with preENM, and the background and folds where the program uses them; the folds cover presences and background alike.",
    { x: 0.5, y: 6.35, w: 12.33, h: 0.5, fontSize: 13, italic: true, color: C.accent4, margin: 0, isTextBox: true });
  s.addNotes("Article: https://kkonowalik.github.io/preENM/articles/other-software.html");

  // the tutorials of the website
  s = slide("Content", sec);
  s.addText("Learn by example: eleven tutorials", { placeholder: "title" });
  const thead = ["", "Tutorial", "What it shows"].map((t) => ({ text: t,
    options: { bold: true, fontSize: 11, color: C.accent4, border: [NONE, NONE, RULE, NONE] } }));
  const trows = [
    ["A first complete workflow", "Yellow-bellied toad in Europe, from records to map and report"],
    ["A future climate", "The toad in 2081-2100: change, speed, and how far to trust the map"],
    ["An invasive species", "Black locust: native and invaded niche, future climate"],
    ["An emblematic relict", "Ginkgo: planted trees, and when not to model"],
    ["A mountain endemic", "Soldanella carpatica: imprecise records, terrain, soil, cell size"],
    ["Past climates and pollen", "American beech over 15,000 years, compared with fossil pollen"],
    ["Several species together", "Five conifers of the Alps in a joint model (Hmsc)"],
    ["Designing the study", "Simulated species: bias, thinning, background, M, folds"],
    ["Judging the models", "Simulated species: scores, selection, ensembles, repetitions"],
    ["Another climate", "Simulated species: truncated niches, velocities, tests of risk maps"],
    ["Other programs and files", "One design in ten programs; merging records; saving results"],
  ].map((r, i) => [
    { text: String(i + 1), options: { fontSize: 13, bold: true, align: "center", color: C.background1,
      fill: { color: i < 7 ? C.accent1 : C.accent2 }, border: [RULE, NONE, RULE, NONE] } },
    { text: r[0], options: { fontSize: 13, bold: true, color: C.text2, border: [NONE, NONE, RULE, NONE] } },
    { text: r[1], options: { fontSize: 13, color: C.text1, border: [NONE, NONE, RULE, NONE] } },
  ]);
  s.addTable([thead, ...trows], { x: 0.5, y: 1.3, w: 8.15, colW: [0.5, 2.95, 4.7], margin: [0.06, 0.08, 0.06, 0.08],
    fontFace: THEME.bodyFontFace, valign: "middle", objectName: "tutorials" });
  s.addText("Tutorials 1 to 7 use real species and open data, 8 to 11 a simulated species with a known distribution.",
    { x: 0.5, y: 6.55, w: 8.15, h: 0.4, fontSize: 12, italic: true, color: C.accent4, margin: 0, isTextBox: true });
  figures(s, [["tutorial-first-workflow-m-1.png", "Tutorial 1: accessible area of the toad"],
              ["tutorial-simulated-design-remedy-maps-1.png", "Tutorial 8: which correction finds the truth?"]]);
  s.addNotes("All tutorials with a table of the functions they use: https://kkonowalik.github.io/preENM/articles/tutorials.html");

  // appendix: every function
  sec = addSection("Appendix: all functions");
  s = slide("Divider", sec);
  s.addText(`All ${D.n_functions} functions`, { placeholder: "title" });
  s.addText("Grouped as in the function reference of the website, with the title of each help page.", { placeholder: "body" });

  const lines = (t, w, pt) => Math.max(1, Math.ceil(t.length * pt * 0.0064 / w));
  const ROW = (n) => 0.06 + n * 0.18;
  const COLS = [[0.5, 5.95], [6.88, 5.95]], NAMEW = 2.8, TOP = 1.3, BOTTOM = 6.8;
  const entries = [];
  D.groups.forEach((g) => {
    entries.push({ head: g.title, n: g.functions.length });
    [...g.functions].sort((a, b) => a.name.localeCompare(b.name)).forEach((f) => entries.push({ name: f.name, title: f.title, group: g.title }));
  });
  let page = null, colI = 0, y = TOP, rows = [], lastGroup = null, cont = 0;
  const flush = () => {
    if (!rows.length) return;
    const [x, w] = COLS[colI];
    page.addTable(rows, { x, y: TOP, w, colW: [NAMEW, w - NAMEW], margin: [0.025, 0.06, 0.025, 0.06],
      fontFace: THEME.bodyFontFace, autoPage: false, objectName: "functions " + (colI + 1) });
    rows = [];
  };
  const newPage = () => {
    cont++;
    page = slide("Content", sec);
    page.addText(`All functions (${cont})`, { placeholder: "title" });
    colI = 0; y = TOP;
  };
  const headRow = (t) => [{ text: t, options: { colspan: 2, bold: true, fontSize: 12, color: C.background1,
    fill: { color: HEX.dk2 } } }];
  const rowH = (e) => e.head ? ROW(1) : ROW(Math.max(lines(e.title, 5.95 - NAMEW - 0.12, 10.5), lines(e.name + "()", NAMEW - 0.12, 11.5)));
  entries.forEach((e, i) => { e.h = rowH(e); });
  entries.forEach((e, i) => {
    if (!e.head) return;
    const rows_ = entries.slice(i + 1, i + 1 + e.n);
    e.groupH = rows_.reduce((a, r) => a + r.h, 0);
    e.firstH = rows_.slice(0, 2).reduce((a, r) => a + r.h, 0);
  });
  newPage();
  for (const e of entries) {
    const h = e.h;
    // a header keeps its group together when the group is small (up to 8),
    // otherwise it keeps its first two rows
    const need = e.head ? h + (e.n <= 8 ? e.groupH : e.firstH) : h;
    if (y + need > BOTTOM) {
      flush();
      if (colI === 0) { colI = 1; y = TOP; } else newPage();
      if (!e.head) { rows.push(headRow(lastGroup + " (continued)")); y += ROW(1); }
    }
    if (e.head) { rows.push(headRow(`${e.head} (${e.n})`)); lastGroup = e.head; }
    else rows.push([
      { text: e.name + "()", options: { fontFace: MONO, fontSize: 10.5, bold: true, color: C.text2, border: [NONE, NONE, RULE, NONE] } },
      { text: e.title, options: { fontSize: 10.5, color: C.text1, border: [NONE, NONE, RULE, NONE] } },
    ]);
    y += h;
  }
  flush();

  // closing
  sec = addSection("Getting started");
  s = slide("Title", sec);
  s.addText("Getting started", { placeholder: "title" });
  s.addText([
    { text: "Install from GitHub:", options: { breakLine: true } },
    { text: "remotes::install_github(\"kkonowalik/preENM\")", options: { fontFace: MONO, fontSize: 16, color: C.background1, breakLine: true } },
    { text: " ", options: { fontSize: 8, breakLine: true } },
    { text: "Manual, Get started and function reference: ", options: {} },
    { text: "kkonowalik.github.io/preENM", options: { color: C.accent3, breakLine: true } },
    { text: " ", options: { fontSize: 8, breakLine: true } },
    { text: "Please cite: Konowalik, K., Nosol, A. (2021) Scientific Reports 11, 1482. doi:10.1038/s41598-020-80062-1", options: { fontSize: 14 } },
  ], { placeholder: "body" });
  s.addImage({ path: LOGO, x: 8.95, y: 1.05, w: 4.5 * 519 / 600, h: 4.5, altText: "preENM hex logo" });

  const file = path.join(OUT, "preENM_overview.pptx");
  await pres.writeFile({ fileName: file });
  await applyTheme(file);
  console.log("written", file);
})().catch((e) => { console.error(e); process.exit(1); });
