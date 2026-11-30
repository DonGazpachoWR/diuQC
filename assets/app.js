/*
 * app.js
 *
 * Behaviour of the diuQC website: theme and menu, the board of tiles
 * of the example reports, the explorer of the checks (guide figures),
 * the example cards, the reference-panel strip chart and the quick
 * start. All data come from assets/data/site-data.js, which
 * _build/make_data.py writes from one commit of the package.
 *
 * Version: 1.0
 * Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
 * Date: 2026-11-30
 */
"use strict";

const SITE = window.DIUQC_SITE;

// Label and icon of every status, as in the report.
const STATUS = {
  red: { label: "Problem", icon: "✕" },
  amber: { label: "Check", icon: "!" },
  unusual: { label: "Unusual", icon: "◆" },
  green: { label: "Typical", icon: "✓" },
  grey: { label: "Not run", icon: "–" },
};

// Readable names of the reference families.
const FAMILIES = {
  cal_liver: "Simulated · liver",
  cal_plac: "Simulated · placenta",
  cal_gtex: "Simulated · GTEx",
  dlpfc: "Human DLPFC",
  mbrain: "Mouse brain",
  jetzinger: "Jetzinger",
  nagura: "Nagura",
  gtex_lung: "GTEx lung",
  gtex_muscleskeletal: "GTEx muscle",
};

// Colour role and short name of every example.
const EXAMPLE_STYLE = {
  dlpfc: { cls: "a", short: "DLPFC", varName: "--series-a" },
  mbrain: { cls: "b", short: "Mouse brain", varName: "--series-b" },
};

// Line icons of the checks (24 x 24, drawn with currentColor).
const ICONS = {
  design: '<rect x="3" y="3" width="7" height="7" rx="1.5"/><rect x="14" y="3" width="7" height="7" rx="1.5"/><rect x="3" y="14" width="7" height="7" rx="1.5"/><path d="M14 17.5h7M17.5 14v7"/>',
  depth: '<path d="M12 3 3 8l9 5 9-5-9-5z"/><path d="m3 12.5 9 5 9-5"/><path d="m3 17 9 5 9-5"/>',
  variance: '<path d="M3 20c3 0 4-14 9-14s6 14 9 14"/><path d="M8 20c1.5 0 2-8 4-8s2.5 8 4 8" opacity=".55"/>',
  structure: '<circle cx="6.5" cy="8" r="2"/><circle cx="9" cy="12.5" r="2"/><circle cx="15" cy="15" r="2"/><circle cx="18" cy="10.5" r="2"/><path d="M3 21h18M3 21V3"/>',
  outliers: '<circle cx="7" cy="14" r="1.6"/><circle cx="10" cy="11" r="1.6"/><circle cx="12" cy="15" r="1.6"/><circle cx="9" cy="17" r="1.6"/><circle cx="19" cy="5" r="2.2"/><path d="m17 7-2.5 2.5" stroke-dasharray="2 2"/>',
  genetic: '<path d="M7 3c0 6 10 6 10 12s-10 6-10 6"/><path d="M17 3c0 6-10 6-10 12s10 6 10 6"/><path d="M8.5 6.5h7M8.5 17.5h7"/>',
  quantifier: '<path d="M4 9h16M4 15h16"/><circle cx="12" cy="4" r="1.5"/><circle cx="12" cy="20" r="1.5"/>',
  calibration: '<path d="M3 21h18"/><rect x="4" y="8" width="3" height="13"/><rect x="9" y="14" width="3" height="7"/><rect x="14" y="15" width="3" height="6"/><rect x="19" y="15" width="2" height="6"/>',
  density: '<path d="M3 20c4 0 5-15 9-15s5 15 9 15"/><path d="M12 5v15" stroke-dasharray="2 2"/>',
};

/**
 * Build an element with attributes and children.
 * @param {string} tag Tag name.
 * @param {Object} attrs Attributes; "text" sets textContent, "html"
 *   sets innerHTML of trusted markup.
 * @param {Array<Node|string>} children Children to append.
 * @returns {HTMLElement} The element.
 */
function el(tag, attrs = {}, children = []) {
  const node = document.createElement(tag);
  for (const [key, value] of Object.entries(attrs)) {
    if (key === "text") node.textContent = value;
    else if (key === "html") node.innerHTML = value;
    else node.setAttribute(key, value);
  }
  for (const child of children) node.append(child);
  return node;
}

/**
 * Status chip as in the report.
 * @param {string} status One of the keys of STATUS.
 * @returns {HTMLElement} The chip.
 */
function chip(status) {
  const info = STATUS[status] || STATUS.grey;
  return el("span", { class: "chip", "data-status": status,
                      text: `${info.icon} ${info.label}` });
}

/**
 * Format a metric value compactly.
 * @param {number} value Value.
 * @returns {string} Thousands with separators, else 3 significant digits.
 */
function fmt(value) {
  let result;
  if (!Number.isFinite(value)) result = "–";
  else if (Math.abs(value) >= 1000) result = Math.round(value).toLocaleString("en");
  else result = String(Number(value.toPrecision(3)));
  return result;
}

/* ---------- Theme, menu, navigation, reveal ---------- */

function setupChrome() {
  const root = document.documentElement;
  document.getElementById("theme-btn").addEventListener("click", () => {
    const dark = root.dataset.theme
      ? root.dataset.theme === "dark"
      : matchMedia("(prefers-color-scheme: dark)").matches;
    root.dataset.theme = dark ? "light" : "dark";
    try { localStorage.setItem("diuqc-theme", root.dataset.theme); }
    catch (error) { /* storage may be blocked */ }
    drawStrip();
  });
  const menu = document.getElementById("menu-btn");
  const links = document.getElementById("nav-links");
  menu.addEventListener("click", () => {
    const open = links.classList.toggle("open");
    menu.setAttribute("aria-expanded", String(open));
  });
  links.addEventListener("click", () => {
    links.classList.remove("open");
    menu.setAttribute("aria-expanded", "false");
  });
  const anchors = [...links.querySelectorAll("a")];
  const spy = new IntersectionObserver((entries) => {
    for (const entry of entries) {
      if (entry.isIntersecting) {
        for (const a of anchors) {
          a.classList.toggle("active", a.hash === `#${entry.target.id}`);
        }
      }
    }
  }, { rootMargin: "-45% 0px -50% 0px" });
  for (const a of anchors) {
    const target = document.querySelector(a.hash);
    if (target) spy.observe(target);
  }
  const reveal = new IntersectionObserver((entries) => {
    for (const entry of entries) {
      if (entry.isIntersecting) {
        entry.target.classList.add("in");
        reveal.unobserve(entry.target);
      }
    }
  }, { threshold: 0.12 });
  document.querySelectorAll(".reveal").forEach((node) => reveal.observe(node));
  document.getElementById("build-info").textContent =
    `diuQC ${SITE.version} · commit ${SITE.commit} · built ${SITE.built}`;
}

/* ---------- Board of tiles ---------- */

/**
 * Show the tiles of one example, revealed one after the other.
 * @param {Object} example Entry of SITE.examples.
 */
function showBoard(example) {
  const tiles = document.getElementById("tiles");
  document.getElementById("board-title").firstChild.textContent =
    `${example.name} `;
  document.getElementById("board-sub").textContent =
    `${example.title} · long reads · ${example.samples} samples, 5 vs 5`;
  document.getElementById("board-link").href = example.report;
  document.getElementById("hero-report").href = example.report;
  document.getElementById("board-note").textContent =
    `${example.red} red and ${example.amber} amber fixed checks; ` +
    `${example.findings.length} findings.`;
  // New nodes restart the CSS animation that reveals them in turn.
  tiles.replaceChildren(...example.tiles.map((tile, i) => el("div", {
    class: "tile", "data-status": tile.status, style: `--i:${i}`,
  }, [
    el("h4", { text: tile.title }),
    chip(tile.status),
    el("div", { class: "val", text: tile.line }),
  ])));
  for (const button of document.querySelectorAll("#board-seg button")) {
    button.setAttribute("aria-pressed", String(button.dataset.key === example.key));
  }
}

function setupBoard() {
  const seg = document.getElementById("board-seg");
  for (const example of SITE.examples) {
    const button = el("button", { type: "button", "data-key": example.key,
                                  text: EXAMPLE_STYLE[example.key].short });
    button.addEventListener("click", () => showBoard(example));
    seg.append(button);
  }
  showBoard(SITE.examples.find((e) => e.key === "mbrain") || SITE.examples[0]);
}

/* ---------- Explorer of the checks ---------- */

const explorerState = { anchor: null, example: 0, verdict: "good" };

/**
 * Render the panel of the selected check.
 */
function renderModule() {
  const chapter = SITE.guide.find((c) => c.anchor === explorerState.anchor);
  const example = chapter.examples[explorerState.example];
  const panel = document.getElementById("mod-panel");
  const good = explorerState.verdict === "good";
  const head = el("div", { class: "ex-head" });
  const left = el("div", { class: "ex-tabs" });
  if (chapter.examples.length > 1) {
    const seg = el("div", { class: "seg", role: "group",
                            "aria-label": "Figure of the check" });
    chapter.examples.forEach((ex, i) => {
      const button = el("button", { type: "button",
                                    "aria-pressed": String(i === explorerState.example),
                                    text: `Figure ${i + 1}` });
      button.addEventListener("click", () => {
        explorerState.example = i;
        renderModule();
      });
      seg.append(button);
    });
    left.append(seg);
  }
  left.append(el("h4", { text: example.title }));
  const verdict = el("div", { class: "seg verdict", role: "group",
                              "aria-label": "Expected or warning sign" });
  for (const [key, label] of [["good", "✓ Expected"], ["bad", "✕ Warning sign"]]) {
    const button = el("button", { type: "button", "data-v": key,
                                  "aria-pressed": String(explorerState.verdict === key),
                                  text: label });
    button.addEventListener("click", () => {
      explorerState.verdict = key;
      updateVerdict(panel, example);
    });
    verdict.append(button);
  }
  head.append(left, verdict);
  const figure = el("div", { class: "figure" }, [
    el("img", { src: example.imgGood, alt: `${example.title}: expected`,
                class: good ? "" : "hidden", "data-v": "good" }),
    el("img", { src: example.imgBad, alt: `${example.title}: warning sign`,
                class: good ? "hidden" : "", "data-v": "bad" }),
  ]);
  const text = el("div", { class: `verdict-text ${explorerState.verdict}` });
  const guideLink = el("a", { href: `guide/index.html#${chapter.anchor}`,
                              text: "This chapter in the reading guide →" });
  const reportLink = el("a", { href: `${SITE.examples[1].report}#${chapter.anchor}`,
                               text: "The same section in a real report →" });
  panel.replaceChildren(el("div", { class: "card" }, [
    el("span", { class: "eyebrow", text: "Check" }),
    el("h3", { text: chapter.title, style: "font-size:1.5rem" }),
    el("div", { class: "plain", html: "" }, [
      el("b", { text: "In plain words. " }), chapter.plain,
    ]),
    head, figure, text,
    el("p", { class: "todo" }, [el("b", { text: "What to do: " }), example.action]),
    el("div", { class: "mod-foot" }, [guideLink, reportLink]),
  ]));
  updateVerdict(panel, example);
}

/**
 * Show the expected or the warning-sign half of the current figure.
 * @param {HTMLElement} panel Panel of the check.
 * @param {Object} example Example of the guide.
 */
function updateVerdict(panel, example) {
  const verdict = explorerState.verdict;
  for (const img of panel.querySelectorAll(".figure img")) {
    img.classList.toggle("hidden", img.dataset.v !== verdict);
  }
  for (const button of panel.querySelectorAll(".verdict button")) {
    button.setAttribute("aria-pressed", String(button.dataset.v === verdict));
  }
  const box = panel.querySelector(".verdict-text");
  box.className = `verdict-text ${verdict}`;
  box.replaceChildren(
    el("strong", { text: verdict === "good" ? "✓ Expected" : "✕ Warning sign" }),
    verdict === "good" ? example.good : example.bad);
}

function setupExplorer() {
  const list = document.getElementById("mod-list");
  for (const chapter of SITE.guide) {
    const button = el("button", {
      class: "mod-btn", role: "tab", type: "button",
      "aria-selected": "false", "data-anchor": chapter.anchor,
      html: `<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round">${ICONS[chapter.anchor] || ""}</svg>`,
    });
    button.append(chapter.title);
    button.addEventListener("click", () => selectModule(chapter.anchor));
    list.append(button);
  }
  selectModule(SITE.guide[0].anchor);
}

/**
 * Select a check in the explorer.
 * @param {string} anchor Anchor of the chapter.
 */
function selectModule(anchor) {
  explorerState.anchor = anchor;
  explorerState.example = 0;
  explorerState.verdict = "good";
  for (const button of document.querySelectorAll(".mod-btn")) {
    button.setAttribute("aria-selected", String(button.dataset.anchor === anchor));
  }
  renderModule();
}

/* ---------- Example cards ---------- */

const LINK_ICON = '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><path d="M14 3h7v7M10 14 21 3M21 14v7H3V3h7"/></svg>';
const DOWN_ICON = '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><path d="M12 3v12m0 0-5-5m5 5 5-5M4 21h16"/></svg>';

function setupExamples() {
  const box = document.getElementById("example-cards");
  for (const example of SITE.examples) {
    const counts = {};
    for (const tile of example.tiles) counts[tile.status] = (counts[tile.status] || 0) + 1;
    const countChips = ["red", "amber", "unusual", "green", "grey"]
      .filter((s) => counts[s])
      .map((s) => {
        const node = chip(s);
        node.textContent += ` · ${counts[s]}`;
        return node;
      });
    const findings = el("ul", { class: "findings" }, example.findings.map((f) =>
      el("li", {}, [chip(f.level), el("details", {}, [
        el("summary", { text: f.title }),
        el("p", { text: `${f.evidence} ${f.meaning}` }),
        ...(f.action ? [el("p", {}, [el("b", { text: "What to do: " }), f.action])] : []),
      ])])));
    const links = el("div", { class: "links" }, [
      el("a", { class: "pill-link", href: example.report, html: `${LINK_ICON}HTML report` }),
      el("a", { class: "pill-link", href: example.markdown, text: "Markdown" }),
      el("a", { class: "pill-link", href: example.features, text: "qc_features.tsv" }),
      el("a", { class: "pill-link", href: example.download, html: `${DOWN_ICON}Input (.tar.gz)` }),
    ]);
    box.append(el("article", { class: "card example reveal in" }, [
      el("a", { class: "shot", href: example.report,
                "aria-label": `Open the report of ${example.title}` }, [
        el("img", { src: example.shot, alt: `First screen of the diuQC report of ${example.name}`,
                    loading: "lazy", width: "1120", height: "704" }),
        el("span", { text: "Open the report ↗" }),
      ]),
      el("div", { class: "example-body" }, [
        el("div", {}, [
          el("h3", { text: example.title }),
          el("code", { text: example.name }),
        ]),
        el("p", { text: example.story, style: "margin:0;color:var(--ink-2)" }),
        el("div", { class: "meta" }, [
          el("span", {}, [el("b", { text: "Platform " }), example.platform]),
          el("span", {}, [el("b", { text: "Source " }),
                          el("a", { href: example.url, text: example.source })]),
          el("span", {}, [el("b", { text: "Covariates " }),
                          example.covariates.join(", ") || "none"]),
          el("span", {}, [el("b", { text: "Compared with " }),
                          `${example.partitions} long-read partitions`]),
        ]),
        el("div", { class: "counts" }, countChips),
        findings,
        links,
      ]),
    ]));
  }
}

/* ---------- Reference panel ---------- */

const refState = { metric: "tie_genes", reads: "long", exclude: true };

/**
 * Mid-rank percentile, as in diuqc.flags.percentile.
 * @param {number} value Value.
 * @param {number[]} pool Reference values.
 * @returns {number} Percentage of the pool below the value, ties half.
 */
function percentile(value, pool) {
  let below = 0;
  let equal = 0;
  for (const v of pool) {
    if (v < value) below += 1;
    else if (v === value) equal += 1;
  }
  return (100 * (below + 0.5 * equal)) / pool.length;
}

/**
 * Quantile of sorted values (linear interpolation).
 * @param {number[]} sorted Sorted values.
 * @param {number} q Level in [0, 1].
 * @returns {number} The quantile.
 */
function quantile(sorted, q) {
  const pos = (sorted.length - 1) * q;
  const lo = Math.floor(pos);
  const hi = Math.ceil(pos);
  return sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo);
}

/**
 * Deterministic jitter in [-1, 1] for the i-th dot of a row.
 * @param {number} i Index.
 * @returns {number} Offset.
 */
function jitter(i) {
  const x = Math.sin(i * 12.9898 + 78.233) * 43758.5453;
  return (x - Math.floor(x)) * 2 - 1;
}

function svgNode(tag, attrs) {
  const node = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [key, value] of Object.entries(attrs)) node.setAttribute(key, value);
  return node;
}

/**
 * Draw the strip chart and the readout of the selected metric.
 */
function drawStrip() {
  const svg = document.getElementById("strip");
  if (!svg) return;
  const panel = SITE.reference.panel[refState.reads];
  const meta = SITE.reference.metrics.find((m) => m.key === refState.metric);
  const byFamily = panel.values[refState.metric] || {};
  const families = panel.families.filter((f) => byFamily[f]);
  const pooled = families.flatMap((f) => byFamily[f]).sort((a, b) => a - b);
  const showExamples = refState.reads === "long";
  const marks = showExamples
    ? SITE.examples.flatMap((e) => (e.values[refState.metric] || []).map((v) => ({
        example: e, scope: v.scope, value: v.value })))
    : [];
  const all = pooled.concat(marks.map((m) => m.value));
  const min = Math.min(...all);
  const max = Math.max(...all);
  const log = min > 0 && max / min > 30;
  const width = svg.clientWidth || 700;
  const left = Math.min(150, width * 0.3);
  const right = 18;
  const rowH = 34;
  const top = 26;
  const height = top + rowH * families.length + 34;
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  svg.setAttribute("height", height);
  const tx = (v) => {
    const a = log ? Math.log10(min) : min;
    const b = log ? Math.log10(max) : max;
    const x = log ? Math.log10(v) : v;
    return left + ((x - a) / (b - a || 1)) * (width - left - right);
  };
  svg.replaceChildren();
  const ticks = log ? logTicks(min, max) : linearTicks(min, max);
  for (const t of ticks) {
    svg.append(svgNode("line", { class: "grid", x1: tx(t), x2: tx(t), y1: top - 6,
                                 y2: top + rowH * families.length }));
    const label = svgNode("text", { x: tx(t), y: height - 12, "text-anchor": "middle" });
    label.textContent = fmt(t);
    svg.append(label);
  }
  const band = svgNode("rect", {
    class: "band", x: tx(quantile(pooled, 0.05)), y: top - 6,
    width: Math.max(2, tx(quantile(pooled, 0.95)) - tx(quantile(pooled, 0.05))),
    height: rowH * families.length + 6, rx: 6 });
  svg.append(band);
  const ownFamilies = refState.exclude && showExamples
    ? new Set(SITE.examples.map((e) => e.family)) : new Set();
  families.forEach((family, row) => {
    const cy = top + rowH * row + rowH / 2;
    const name = svgNode("text", { class: "fam", x: left - 12, y: cy + 4, "text-anchor": "end" });
    name.textContent = FAMILIES[family] || family;
    svg.append(name);
    byFamily[family].forEach((v, i) => {
      svg.append(svgNode("circle", {
        class: ownFamilies.has(family) ? "dot own" : "dot",
        cx: tx(v), cy: cy + jitter(i + row * 997) * (rowH * 0.3), r: 3.2,
        "data-tip": `${FAMILIES[family] || family}: ${fmt(v)}` }));
    });
  });
  for (const mark of marks) {
    const style = EXAMPLE_STYLE[mark.example.key];
    const x = tx(mark.value);
    svg.append(svgNode("line", { class: `rule-${style.cls}`, x1: x, x2: x, y1: top - 10,
                                 y2: top + rowH * families.length }));
    const scope = mark.scope.startsWith("group:") ? ` (${mark.scope.slice(6)})` : "";
    const tip = `${style.short}${scope}: ${fmt(mark.value)}`;
    svg.append(svgNode("path", { class: `mk mk-${style.cls}`,
                                 d: `M${x} ${top - 18} l7 8 -7 8 -7 -8z`, "data-tip": tip }));
    svg.append(svgNode("rect", { class: "hit", x: x - 7, y: top - 18, width: 14,
                                 height: rowH * families.length + 18, "data-tip": tip }));
  }
  document.getElementById("chart-title").textContent = meta.name;
  document.getElementById("chart-sub").textContent =
    `${meta.measures} ${panel.partitions} ${refState.reads}-read partitions` +
    `${log ? "; log scale" : ""}.`;
  const legend = document.getElementById("strip-legend");
  legend.replaceChildren(
    el("span", {}, [el("i", { style: "background:var(--dot)" }), "one reference partition"]),
    el("span", {}, [el("i", { style: "background:var(--band);border-radius:3px" }), "central 90 %"]),
    ...(showExamples ? SITE.examples.map((e) => el("span", {}, [
      el("i", { style: `background:var(${EXAMPLE_STYLE[e.key].varName})` }),
      `${EXAMPLE_STYLE[e.key].short}`])) : []));
  drawReadout(byFamily, families, showExamples);
}

/**
 * Cards with the percentile of every example.
 * @param {Object} byFamily Values per family.
 * @param {string[]} families Families with values.
 * @param {boolean} showExamples Whether the examples apply.
 */
function drawReadout(byFamily, families, showExamples) {
  const box = document.getElementById("readout");
  if (!showExamples) {
    box.replaceChildren(el("div", { class: "card" }, [
      el("p", { style: "margin:0", text: "Both examples are long-read datasets, so " +
        "they are placed only on the long-read panel. Short reads have their own " +
        "panel: GTEx lung and muscle and simulations calibrated on GTEx." })]));
    return;
  }
  box.replaceChildren(...SITE.examples.map((example) => {
    const style = EXAMPLE_STYLE[example.key];
    const pool = families
      .filter((f) => !(refState.exclude && f === example.family))
      .flatMap((f) => byFamily[f]);
    const values = example.values[refState.metric] || [];
    const rows = values.map((v) => {
      const p = percentile(v.value, pool);
      const where = p > 95 ? "above the 95th percentile"
        : p < 5 ? "below the 5th percentile" : "inside the central 90 %";
      const scope = v.scope.startsWith("group:") ? `Condition ${v.scope.slice(6)}` : "Dataset";
      return { p, scope, value: v.value, where };
    });
    const worst = rows.reduce((a, b) => (Math.abs(b.p - 50) > Math.abs(a.p - 50) ? b : a),
                              rows[0] || { p: NaN });
    return el("div", { class: "card" }, [
      el("div", { class: "ro-name" }, [
        el("i", { style: `background:var(${style.varName})` }), style.short]),
      el("div", { class: "pct" }, [
        Number.isFinite(worst.p) ? ordinal(Math.round(worst.p)) : "–",
        el("small", { text: Number.isFinite(worst.p) ? "percentile" : "" })]),
      ...rows.map((r) => el("div", { class: "ro-line",
                                     text: `${r.scope}: ${fmt(r.value)}, ${r.where}` })),
      el("div", { class: "ro-line muted",
                  text: refState.exclude
                    ? `Among ${pool.length} values, without ${FAMILIES[example.family]}.`
                    : `Among ${pool.length} values, ${FAMILIES[example.family]} included.` }),
    ]);
  }));
}

/**
 * Number with its English ordinal suffix.
 * @param {number} n Whole number.
 * @returns {string} For example 1st, 22nd, 98th.
 */
function ordinal(n) {
  const tens = n % 100;
  const suffix = tens >= 11 && tens <= 13 ? "th"
    : ({ 1: "st", 2: "nd", 3: "rd" }[n % 10] || "th");
  return `${n}${suffix}`;
}

function linearTicks(min, max) {
  const span = max - min || 1;
  const step = 10 ** Math.floor(Math.log10(span / 4));
  const nice = [1, 2, 2.5, 5, 10].map((m) => m * step).find((s) => span / s <= 6);
  const out = [];
  for (let t = Math.ceil(min / nice) * nice; t <= max + 1e-12; t += nice) {
    out.push(Number(t.toPrecision(6)));
  }
  return out;
}

function logTicks(min, max) {
  const out = [];
  for (let e = Math.floor(Math.log10(min)); e <= Math.ceil(Math.log10(max)); e += 1) {
    for (const m of [1, 3]) {
      const t = m * 10 ** e;
      if (t >= min && t <= max) out.push(t);
    }
  }
  return out;
}

function setupReference() {
  const select = document.getElementById("metric-select");
  for (const metric of SITE.reference.metrics) {
    const module = SITE.modules.find((m) => SITE.guide.some((g) => g.anchor === m.key) &&
      metricModule(metric.key) === m.key);
    select.append(el("option", { value: metric.key,
                                 text: `${module ? module.title + " · " : ""}${metric.name}` }));
  }
  select.value = refState.metric;
  select.addEventListener("change", () => { refState.metric = select.value; drawStrip(); });
  for (const button of document.querySelectorAll("#reads-seg button")) {
    button.addEventListener("click", () => {
      refState.reads = button.dataset.reads;
      for (const b of document.querySelectorAll("#reads-seg button")) {
        b.setAttribute("aria-pressed", String(b === button));
      }
      drawStrip();
    });
  }
  const exclude = document.getElementById("exclude");
  exclude.addEventListener("change", () => { refState.exclude = exclude.checked; drawStrip(); });
  const tooltip = document.getElementById("tooltip");
  const svg = document.getElementById("strip");
  svg.addEventListener("pointermove", (event) => {
    const tip = event.target.getAttribute && event.target.getAttribute("data-tip");
    tooltip.style.opacity = tip ? "1" : "0";
    if (tip) {
      tooltip.textContent = tip;
      tooltip.style.left = `${event.clientX + 12}px`;
      tooltip.style.top = `${event.clientY + 12}px`;
    }
  });
  svg.addEventListener("pointerleave", () => { tooltip.style.opacity = "0"; });
  let resizeTimer = null;
  addEventListener("resize", () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(drawStrip, 120);
  });
  drawStrip();
}

/**
 * Module of a metric of the explorer.
 * @param {string} metric Metric key.
 * @returns {string} Module key.
 */
function metricModule(metric) {
  const map = {
    saturation_75: "depth", universe_mean1: "depth", depth_q50: "depth",
    rho_q50_d1: "variance", disp_outlier_share: "variance",
    pc1_excess: "structure", loo_top: "outliers", bimodal_share: "genetic",
    tie_genes: "quantifier", null_excess: "calibration", sigma_max: "density",
  };
  return map[metric] || "";
}

/* ---------- Quick start ---------- */

const FILES = {
  counts: {
    head: ["transcript", "mouse03_cerebellum", "mouse11_cerebellum", "mouse13_cerebellum", "…"],
    rows: [["tx.1", "19", "81", "101", "…"], ["tx.2", "25", "37", "68", "…"],
           ["tx.3", "500", "592", "1342", "…"]],
    note: "Transcripts × samples, index column transcript; integer or fractional counts.",
  },
  design: {
    head: ["sample", "condition", "sex", "mouse"],
    rows: [["mouse03_cerebellum", "A", "M", "mouse03"], ["mouse11_cerebellum", "A", "F", "mouse11"],
           ["mouse01_cerebellum", "B", "M", "mouse01"]],
    note: "One row per sample; every column after condition is a covariate (batch, sex, donor…). At least two samples per condition.",
  },
  meta: {
    head: ["transcript", "gene", "length", "structural_category"],
    rows: [["tx.1", "gene.21", "…", "…"], ["tx.2", "gene.20", "…", "…"], ["tx.3", "gene.102", "…", "…"]],
    note: "transcript and gene are required; length, structural_category (SQANTI3) and exons turn on extra long-read checks.",
  },
};

function showFile(key) {
  const file = FILES[key];
  const table = document.getElementById("file-table");
  table.replaceChildren(
    el("thead", {}, [el("tr", {}, file.head.map((h) => el("th", { text: h })))]),
    el("tbody", {}, file.rows.map((r) => el("tr", {}, r.map((c) => el("td", { text: c }))))));
  document.getElementById("file-note").textContent = file.note;
  for (const button of document.querySelectorAll("#file-seg button")) {
    button.setAttribute("aria-pressed", String(button.dataset.file === key));
  }
}

function setupQuickStart() {
  for (const button of document.querySelectorAll("#file-seg button")) {
    button.addEventListener("click", () => showFile(button.dataset.file));
  }
  showFile("counts");
  for (const button of document.querySelectorAll(".copy")) {
    button.addEventListener("click", async () => {
      const text = button.parentElement.querySelector("code").innerText
        .split("\n").filter((line) => !line.startsWith("#")).join("\n").trim();
      try {
        await navigator.clipboard.writeText(text);
        button.textContent = "Copied";
      } catch (error) {
        button.textContent = "Select and copy";
      }
      setTimeout(() => { button.textContent = "Copy"; }, 1600);
    });
  }
}

setupChrome();
setupBoard();
setupExplorer();
setupExamples();
setupReference();
setupQuickStart();
