/* Nature Aging submission docx from docs/paper_nc_draft.md */
const fs = require("fs");
const path = require("path");
const { Document, Packer, Paragraph, TextRun, ImageRun, Header, Footer,
        AlignmentType, LevelFormat, HeadingLevel, PageNumber } = require("docx");

const ROOT = "D:\\code\\bioinformatics\\repro";
const md = fs.readFileSync(path.join(ROOT, "docs", "paper_nc_draft.md"), "utf8")
  .replace(/^\uFEFF/, "");

/* ---------- helpers ---------- */
const stripCJK = (s) => s
  .replace(/[(（][^()（）]*[\u4e00-\u9fff][^()（）]*[)）]/g, " ")
  .replace(/[\u3000-\u303f\u4e00-\u9fff\uff00-\uffef]+/g, "")
  .trim();

function inlineRuns(text, base = {}) {
  const runs = [];
  const re = /(\*\*[^*]+\*\*|\*[^*\s][^*]*\*)/g;
  let last = 0, m;
  const push = (t, styles) => { if (t) runs.push(new TextRun({ text: t, ...base, ...styles })); };
  while ((m = re.exec(text)) !== null) {
    push(text.slice(last, m.index));
    const tok = m[0];
    if (tok.startsWith("**")) push(tok.slice(2, -2), { bold: true });
    else push(tok.slice(1, -1), { italics: true });
    last = m.index + tok.length;
  }
  push(text.slice(last));
  return runs;
}

const para = (text, opts = {}, base = {}) =>
  new Paragraph({ children: inlineRuns(text, base), ...opts });

/* ---------- parse markdown into blocks ---------- */
const lines = md.split(/\r?\n/);
const blocks = [];   // {type: h1|h2|p|bullet|ref|title|running|abstract}
let mode = "skip";
for (let raw of lines) {
  const line = raw.replace(/^\uFEFF/, "");
  if (line.startsWith("> ") || line.startsWith(">---") || line === ">") continue;
  if (/^---+$/.test(line.trim())) continue;
  if (mode === "skip") {
    if (/^## Title/.test(line)) { mode = "title"; continue; }
    continue;
  }
  if (/^## 主图规划/.test(line)) { mode = "skip"; continue; }
  if (/^## Extended Data/.test(line)) { mode = "edplan"; continue; }
  if (/^## 投稿核对单/.test(line)) { mode = "skip"; continue; }
  if (/^## Author contributions/.test(line)) { blocks.push({ t: "h1", x: "Author contributions" }); mode = "contrib"; continue; }
  if (/^## Acknowledgements/.test(line)) { blocks.push({ t: "h1", x: "Acknowledgements" }); mode = "contrib"; continue; }
  if (/^## Abstract/.test(line)) { mode = "abstract"; continue; }
  if (/^## References/.test(line)) { blocks.push({ t: "h1", x: "References" }); mode = "refs"; continue; }
  if (/^## Methods/.test(line)) { blocks.push({ t: "h1", x: "Methods" }); mode = "methods"; continue; }
  if (/^## 9\. Discussion/.test(line)) { blocks.push({ t: "h1", x: "Discussion" }); mode = "discussion"; continue; }
  if (/^## \d/.test(line)) { blocks.push({ t: "h2", x: stripCJK(line.replace(/^##\s*/, "")).replace(/^\d+\.\s*/, "") }); continue; }

  if (mode === "title") {
    if (/^Running title:/.test(line)) blocks.push({ t: "running", x: line.replace(/^Running title:\s*/, "") });
    else if (line.trim()) blocks.push({ t: "title", x: line.replace(/\*\*/g, "") });
  } else if (mode === "abstract") {
    if (line.trim()) blocks.push({ t: "abstract", x: stripCJK(line) });
    if (/（正文开头/.test(line)) mode = "main";
  } else if (mode === "main") {
    if (/^### /.test(line)) blocks.push({ t: "h2", x: stripCJK(line.replace(/^###\s*/, "")) });
    else if (line.trim()) blocks.push({ t: "p", x: stripCJK(line) });
  } else if (mode === "discussion" || mode === "methods") {
    if (/^### /.test(line)) blocks.push({ t: "h2", x: stripCJK(line.replace(/^###\s*/, "")) });
    else if (/^- /.test(line)) blocks.push({ t: "bullet", x: stripCJK(line.replace(/^-\s*/, "")) });
    else if (line.trim()) blocks.push({ t: "p", x: stripCJK(line) });
  } else if (mode === "edplan") {
    // ED 规划表（docx 由 edFiles/edCaptions 数组另行构建）：整段跳过，
    // 下一个 ## 标题由顶部 transition 规则恢复模式
  } else if (mode === "contrib") {
    if (/^## /.test(line)) { mode = "skip"; }
    else if (line.trim()) blocks.push({ t: "p", x: stripCJK(line) });
  } else if (mode === "refs") {
    if (/^\d+\. /.test(line)) blocks.push({ t: "ref", x: stripCJK(line) });
    else if (line.trim() && !line.startsWith("##")) blocks.push({ t: "ref", x: stripCJK(line.replace(/^>\s*/, "")) });
  }
}

/* ---------- figure captions ---------- */
const FIG = path.join(ROOT, "figures");
function pngSize(p) { const b = fs.readFileSync(p); return { w: b.readUInt32BE(16), h: b.readUInt32BE(20) }; }
const captions = [
"Figure 1 | The maturation (M) and aging (A) axes are separable dimensions of the single-cell transcriptome. a, Schematic of the two-axis construction: a supervised M axis trained on the developmental gradient (embryonic to sexual maturity) and an A axis built from residual age-correlated variation after maturity. b, M-axis trajectory across the kidney life course (positive = embryonic/naive). c, Axis-independence analysis: M-subspace and A-axis dimensions are orthogonal by construction and functionally distinct (GO). d, GO programs recruited by each axis: M separates respiratory/mitochondrial from translation programs; the A axis upregulates morphogenetic (Hox) programs and downregulates T-cell signalling. e, scATAC: identity peaks stay accessible with age whereas age-drift peaks close (accessibility-age correlation distributions). f, Age-drift peaks lie farther from identity peaks than matched random peaks (median 315 kb vs 1,083 kb; z = -7.0): decoupling is functional, not spatial.",
"Figure 2 | A sexual-maturity steady-state anchor replicated across organs. a, In kidney, four of ten major cell types satisfy the three-part SM-anchor criterion (12-week window; post-maturity slope ratio < 0.5; anchor-score SD < 0.25). b, Anchor centroid over 19,465 qualifying cells. c, Independent liver development atlas (GSE171993) projected onto the kidney M-axis model via scArches: five of six hepatobiliary lineages reach plateau (hepatocytes deepest, M = 0.27). d, The liver bulk aging signature keeps rising through the post-maturation plateau (rho = 0.80, 12-27 months), completing the sqrt-shaped life course. e, Whole-lifespan bulk data: the M axis is monotonic in cortex, liver, lung and muscle across 2-904 days (rho = 0.52-0.73).",
"Figure 3 | Transient in vivo OSKM pulses reset the A axis at low identity cost. a, A-axis youngward shift by cell type in the aged SVZ (GSE224438): eight of nine types reset significantly; neurons are the exception. b, Pathway-level reset is selective: interferon and proliferation programs reset, global senescence does not. c, Identity cost per cell type against the pre-registered 0.5 SD window: 7 of 11 types fall inside; quiescent neural stem cells exceed it (1.05 SD, dedifferentiation), astrocytes 0.50 and ependymal cells 0.55 are marginal. d, Reset efficiency (youngward shift per unit identity cost): proliferating cells 8.8, activated progenitors 5.9, quiescent stem cells 3.4.",
"Figure 4 | Calibrating the identity ceiling and discriminating reprogramming outcomes. a, M-axis escape during full reprogramming (GSE106340): monotonic rise 1.41 to 3.63 z by day 8 with a transient overshoot above the final iPSC state. b, 20% of the full-escape range defines a 0.67 z threshold, concordant with the 0.5 SD rule. c, d, Sustained hepatic four-factor induction (GSE144600): all four assessable liver cell types are classified identity-breaking (identity cost 0.85-2.86 SD) with paradoxical oldward A-axis shifts (+0.86 to +1.71 SD) and loss of hepatocytes after QC (2,439 to 262 cells).",
"Figure 5 | The framework maps systemic and lifespan-extending interventions on an intensity gradient. a, p16-driven OSK in aged mouse bulk tissues: no A-signature reset in any tissue (cross-tissue Stouffer z = -0.06). b, Heterochronic parabiosis: an organ-level trend (10/14 organs, pooled p = 0.125) resolves to endothelial youngward reset at cell-type resolution (7/8 organs, z = 1.80, p = 0.036); young partners show no aging-direction drift. c, NIA ITP 17-compound ladder: the only significant A-axis reset is lifelong rapamycin + acarbose in females (delta = -0.64, p = 0.025; reset fraction 0.78), with a timing/dose gradient across rapamycin arms; no signal in the other fifteen compounds. d, Lifelong caloric restriction in HSCs resets the A axis (delta = -0.29, p = 0.005), partly diet-driven in young HSCs (p = 0.043); 8-week interventions in adult liver do not move the axis. e, Summary classification across seven intervention classes: identity cost first, A-axis reset second.",
"Figure 6 | The interferon/MHC-II drift axis is conserved and intervention-responsive in human cells. a, IMR90 replicative senescence: MHC-II (rho = 0.93), interferon (rho = 0.98) and mouse-nominated target-homolog (rho = 0.83) axes drift monotonically with passage; long-term P16-OSK resets the interferon axis at day 125 (delta = -2.13 SD, p = 2.9e-6) without fully returning to young baseline. b, Plasma proteome (SomaScan v4, n = 5,676): all five detectable MHC-II/antigen-presentation proteins rise with age (module z = 9.5, all q < 0.05). c, The mouse brain aging signature tracks donor age in human PFC microglia (within-cohort Stouffer z = 2.93, p = 3.4e-3, n = 423 neurotypical adult donors; homeostatic microglia strongest, z = 3.48). d, Independent whole-brain cohort (VLPFC, 31 donors, ages 36-94): microglia rho = 0.73 (p = 2.8e-4), astrocytes rho = 0.59 (p = 4.6e-3); post-mortem interval unconfounded. e, Clock benchmark: supervised elastic net (Spearman 0.67) outperforms the A signature (0.39) but leaks cell identity in both (eta-sq = 0.31/0.45) - an axis, not a clock.",
"Figure 7 | Causal layer: blind framework calls, mechanism loop and pharmacological reversal. a, Blind-call scatter of 371 transcription-factor perturbations (A-axis shift vs identity cost); the four experimentally validated rejuvenating perturbations (CRI-STAT3, CRI-ZFX, CRA-E2F3, CRA-EZH2; stars) all fall in the safe window (4/4 concordance). b, Bootstrap 95% CIs of the A-shift exclude zero for all four (1,000 resamples); label-permutation P = 0.001-0.006. c, Mechanism loop: safe TFs suppress the interferon axis relative to non-resetting TFs (MWU p = 3.8e-4); MHC-II is not TF-differentiated (p = 0.47); CRI-STAT3 shows the strongest suppression of the framework-nominated target axis among all 371 perturbations (-0.215). d, LINCS L1000 reversal ranking is dominated by p38alpha/MAPK14 inhibitors (4/4 in the top 12; hypergeometric p = 2.2e-6) and the JAK1/2 inhibitor ruxolitinib; rapalogs drift in the aging direction (negative control) and top reversals are shallow (median connectivity about -0.08 SD)."
];
const figFiles = ["main_fig1_decoupling.png", "main_fig2_sm_anchor.png",
  "main_fig3_oskm_reset.png", "main_fig4_escape_discriminant.png",
  "main_fig5_intervention_map.png", "main_fig6_human_validation.png",
  "main_fig7_causal_layer.png"];

const edFiles = ["ED_fig1.png", "ED_fig2.png", "ED_fig3.png", "ED_fig4.png",
  "ED_fig5.png", "ED_fig6.png", "ED_fig7.png", "ED_fig8.png", "ED_fig9.png",
  "ED_fig10.png", "fig_blindtest_wholebody.png"];
const edCaptions = [
"Extended Data Fig. 1 | GSE224438 cohort QC and cell-type signature overview. a, Quality-controlled cells of the SVZ reprogramming cohort coloured by condition (a) and cell type (b); b, frozen brain aging-signature and pathway module scores by condition.",
"Extended Data Fig. 2 | M/A axis construction internals. a, Correlation structure of latent dimensions with developmental stage and age; b, A-axis (A1) trajectory across age in the kidney training cohort.",
"Extended Data Fig. 3 | scATAC regulatory layer. a, LSI trajectory of chromatin accessibility across age; b, motif-level enrichment of closing vs identity peaks: no single TF family drives closing (family-level BH-q > 0.5), an honest negative.",
"Extended Data Fig. 4 | Cross-tissue constraint and threshold sensitivity. a, The kidney A signature does not transfer naïvely to brain cell types (myeloid +0.07, glial/endothelial reverse), motivating organ-matched signatures; b, safety-window threshold scan 0.3-1.0 SD: classification is stable across any threshold in the natural gap (0.43, 0.85 SD).",
"Extended Data Fig. 5 | Bulk-tier interventions I. a, p16-OSK in aged mouse tissues (GSE201710): no A-signature reset in any tissue; b, EZH2 CRISPRa in aged liver: gene-pattern reversal (R_rej = -0.206) without axis-level reset (+0.34 z, old direction) - the two-readout dissociation.",
"Extended Data Fig. 6 | Sustained 4F liver validation and the unified cross-intervention map. a, Sustained hepatic 4F induction: all four liver cell types classified identity-breaking. b, Unified quantitative map across all interventions: identity cost (SD, dataset-internal reference) vs A-axis shift (SD, negative = reset); OSKM pulses, validated TF perturbations and drug reversals occupy the safe/reset quadrant, sustained 4F the identity-break quadrant, and population-level interventions (right panel) form an ordered reset dose ladder - OSKM per-cell-type reset range shown for reference.",
"Extended Data Fig. 7 | Population-tier interventions. a, ITP compound ladder, 8-week cohort and HSC CR cohort (tissue-matched MACA signatures); b, heterochronic parabiosis dual-axis response.",
"Extended Data Fig. 8 | Cross-species replication in human post-mortem brain snRNA-seq (GSE291605, 31 donors, VLPFC 36-94 years): mouse brain signature tracks donor age in microglia (rho = 0.73, p = 2.8e-4) and astrocytes (0.59, p = 4.6e-3); the young-adult-only region shows the expected developmental-range effect, not aging drift.",
"Extended Data Fig. 9 | Signature benchmark and the methylation register. a, Head-to-head comparison against published aging/senescence signatures (SenMayo, MA_RAT_AGING, MACA, Fridman, elastic net) in kidney single cells, brain myeloid and bulk organs; b, paired liver methylome-transcriptome: both registers separate age perfectly but are uncorrelated at the sample level (rho = 0.046, p = 0.86).",
"Extended Data Fig. 10 | Perturb-seq causal layer in full. a, Framework map of 371 TF perturbations (A-shift vs identity cost with safety calls); b, permutation statistics and threshold-grid robustness (nominal vs BH-FDR families); c, axis-level response loop (IFN/MHC-II/target axes for safe vs non-resetting TFs).",
"Extended Data Fig. 11 | Pre-registered blind test in whole-body OSKM cohorts: honest negative replication. a, Within-batch reprogrammed-versus-old median A-score differences per cell type in cohorts 1 and 2 (permutation p, one-sided youngward, labelled): no type reaches the pre-registered reset criterion (all two-sided Mann-Whitney p >= 0.069; median differences <= 0.02 SD); microglia is nominally youngward in both cohorts (perm p = 0.082/0.059). b, Cohort-2 reference separation of young versus old controls is near zero in every type: all 1,871 young cells derive from a single 2020 sequencing lane, confounding age with batch and making normalized shift_to_young numerically unstable. c, Identity costs remain below the 0.5 SD threshold in every cohort-2 type (cohort-1 neuroblast 0.65 is a progenitor-gain reading without a reset to certify) - the blind failure sits on the reset leg, not the identity leg."
];

/* ---------- build children ---------- */
const children = [];
const H1 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun(t)] });
const H2 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun(t)] });

for (const b of blocks) {
  if (b.t === "title") {
    children.push(new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 120, after: 200 },
      children: [new TextRun({ text: b.x, bold: true, size: 32 })] }));
  } else if (b.t === "running") {
    children.push(new Paragraph({ alignment: AlignmentType.CENTER, spacing: { after: 300 },
      children: [new TextRun({ text: "Running title: " + b.x, italics: true, size: 22 })] }));
    children.push(new Paragraph({ alignment: AlignmentType.CENTER, spacing: { after: 200 },
      children: [new TextRun({ text: "[Authors and affiliations to be completed at submission]", italics: true, size: 20, color: "888888" })] }));
  } else if (b.t === "abstract") {
    if (!b.x) continue;
    children.push(H1("Abstract"));
    children.push(para(b.x, { alignment: AlignmentType.JUSTIFIED, spacing: { after: 240 } }));
  } else if (b.t === "h1") {
    children.push(H1(b.x));
  } else if (b.t === "h2") {
    children.push(H2(b.x));
  } else if (b.t === "p") {
    children.push(para(b.x, { alignment: AlignmentType.JUSTIFIED, spacing: { after: 160 } }));
  } else if (b.t === "bullet") {
    children.push(new Paragraph({ numbering: { reference: "bullets", level: 0 },
      children: inlineRuns(b.x) }));
  } else if (b.t === "ref") {
    children.push(new Paragraph({ indent: { left: 480, hanging: 480 }, spacing: { after: 80 },
      children: inlineRuns(b.x) }));
  }
}

/* figures after references */
children.push(H1("Figure captions"));
for (let i = 0; i < figFiles.length; i++) {
  const p = path.join(FIG, figFiles[i]);
  const { w, h } = pngSize(p);
  const width = 620, height = Math.round(620 * h / w);
  children.push(new Paragraph({
    alignment: AlignmentType.CENTER, spacing: { before: 200, after: 60 },
    children: [new ImageRun({ type: "png", data: fs.readFileSync(p),
      transformation: { width, height },
      altText: { title: "Figure " + (i + 1), description: "Main figure " + (i + 1), name: "Fig" + (i + 1) } })] }));
  children.push(para(captions[i], { alignment: AlignmentType.JUSTIFIED, spacing: { after: 240 } },
    { size: 20 }));
}

/* Extended Data figures and captions */
children.push(H1("Extended Data figure captions"));
for (let i = 0; i < edFiles.length; i++) {
  const p = path.join(FIG, edFiles[i]);
  const { w, h } = pngSize(p);
  const width = 620, height = Math.round(620 * h / w);
  children.push(new Paragraph({
    alignment: AlignmentType.CENTER, spacing: { before: 200, after: 60 },
    children: [new ImageRun({ type: "png", data: fs.readFileSync(p),
      transformation: { width, height },
      altText: { title: "ED Fig " + (i + 1), description: "Extended Data figure " + (i + 1), name: "EDFig" + (i + 1) } })] }));
  children.push(para(edCaptions[i], { alignment: AlignmentType.JUSTIFIED, spacing: { after: 240 } },
    { size: 20 }));
}

/* ---------- Supplementary Table 1 (robustness summary) ---------- */
const { Table, TableRow, TableCell, WidthType } = require("docx");
const suppCsv = fs.readFileSync(path.join(ROOT, "results", "robustness_summary.csv"), "utf8")
  .trim().split(/\r?\n/).map(r => r.split(",").map(c => c.replace(/^"|"$/g, "")));
children.push(H1("Supplementary Table 1. Robustness summary of all main conclusions"));
children.push(para("Each row: dataset, sample size, statistical test, effect size, permutation/CI uncertainty and sensitivity notes, with the source results file. Full methods in the corresponding Methods sections.", { spacing: { after: 120 } }, { size: 20 }));
const header = new TableRow({ tableHeader: true,
  children: suppCsv[0].map(c => new TableCell({
    children: [para(c, {}, { size: 18, bold: true })] })) });
const bodyRows = suppCsv.slice(1).map(r => new TableRow({
  children: r.map(c => new TableCell({
    children: [para(c, {}, { size: 18 })] })) }));
children.push(new Table({
  width: { size: 100, type: WidthType.PERCENTAGE },
  rows: [header, ...bodyRows] }));
children.push(para("", { spacing: { after: 120 } }));

/* ---------- document ---------- */
const doc = new Document({
  styles: { default: { document: { run: { font: "Arial", size: 24 } } },
    paragraphStyles: [
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 28, bold: true, font: "Arial" },
        paragraph: { spacing: { before: 280, after: 160 }, outlineLevel: 0, keepNext: false, keepLines: false } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 24, bold: true, italics: true, font: "Arial" },
        paragraph: { spacing: { before: 220, after: 120 }, outlineLevel: 1, keepNext: false, keepLines: false } },
    ] },
  numbering: { config: [
    { reference: "bullets", levels: [{ level: 0, format: LevelFormat.BULLET, text: "-",
      alignment: AlignmentType.LEFT, style: { paragraph: { indent: { left: 720, hanging: 360 } } } }] },
  ] },
  sections: [{
    properties: { page: { size: { width: 12240, height: 15840 },
      margin: { top: 1440, right: 1440, bottom: 1440, left: 1440 } } },
    headers: { default: new Header({ children: [new Paragraph({ alignment: AlignmentType.RIGHT,
      children: [new TextRun({ text: "Manuscript draft - Nature Aging submission (not for review)", italics: true, size: 18, color: "888888" })] })] }) },
    footers: { default: new Footer({ children: [new Paragraph({ alignment: AlignmentType.CENTER,
      children: [new TextRun({ children: [PageNumber.CURRENT], size: 18 })] })] }) },
    children,
  }],
});

Packer.toBuffer(doc).then(buf => {
  const out = path.join(ROOT, "docs", "paper_nature_aging_submission.docx");
  fs.writeFileSync(out, buf);
  console.log("saved", out, buf.length, "bytes");
});
