# Static HTML/CSS/JS text assets for the interactive topoplot dashboards
# (plot_gamlss_topoplot(interactive = TRUE) and
# plot_gamlss_topoplots(interactive = TRUE); see R/topoplot_html.R). Pure
# literal string constants, no R logic - kept in their own file so
# topoplot_html.R stays readable as logic, mirroring the existing .parula64
# "module-level data constant" pattern in R/topoplot.R.
#
# The JavaScript is split into three constants so the single-map and
# multi-map pages share one implementation of everything algorithmic:
#   .topoplot_html_js_core   - TopoCore: parula LUT, IDW field, head-outline
#                              and marker SVG builders, colorbar, formatting,
#                              tooltip engine, theme toggle. Page-agnostic.
#   .topoplot_html_js_single - the single-map app (consumes TOPO_DATA).
#   .topoplot_html_js_multi  - the multi-map app (consumes TOPO_MULTI):
#                              map multi-select, statistic and column
#                              controls, one panel card per map.
# R pastes core + the page's app together into the skeleton's
# ___GAMLSSTFCE_DASHBOARD_JS___ placeholder.
#
# All constants are written as R raw strings (`r"-----(...)-----"`,
# available since R 4.0.0 - this package's minimum supported version) so the
# CSS/JS/HTML content below can use ordinary single AND double quotes freely,
# with no R-level escaping. Any literal Unicode glyph still needs to be
# spelled as a JS `\uXXXX` escape or an HTML numeric entity rather than
# pasted directly, to keep this .R source file itself pure ASCII (R CMD
# check's "found non-ASCII strings" NOTE looks at source-file bytes, which is
# orthogonal to raw-string quoting and not solved by it).

# A tiny inline theme-restoring script runs synchronously very early in
# <head> (before <style>/<body>), so a previously toggled dark/light
# preference from localStorage is applied before first paint - avoiding a
# flash of the wrong theme. The big placeholder-substituted CSS/JS/data are
# further down, near the closing </body>.
.topoplot_html_skeleton <- r"-----(<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<script>
(function () {
  try {
    var saved = localStorage.getItem("gamlsstfce-topo-theme");
    if (saved === "dark" || saved === "light") {
      document.documentElement.setAttribute("data-theme", saved);
    }
  } catch (e) {
    /* localStorage can be restricted on file:// origins; ignore. */
  }
})();
</script>
<title>___GAMLSSTFCE_PAGE_TITLE___</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=Space+Grotesk:wght@400;500;600;700&family=Inter:wght@400;500;600;700&display=swap" rel="stylesheet">
<style>
___GAMLSSTFCE_THEME_CSS___
</style>
</head>
<body>
<div class="topo-app">
  <header class="topo-header">
    <div class="topo-header-text">
      <p class="topo-eyebrow" id="topoEyebrow">___GAMLSSTFCE_EYEBROW_HTML___</p>
      <h1 class="topo-title" id="topoTitle">___GAMLSSTFCE_TITLE_HTML___</h1>
    </div>
    <button type="button" class="topo-theme-toggle" id="topoThemeToggle" aria-label="Toggle dark and light theme">
      <span id="topoThemeIcon">&#9728;</span>
    </button>
  </header>

  <div class="topo-pill-group" id="topoFeaturePills" role="group" aria-label="Statistic to display"></div>

  <div class="topo-panel">
    <div class="topo-stage" id="topoStage">
      <canvas class="topo-canvas" id="topoCanvas"></canvas>
      <svg class="topo-svg" id="topoSvg"></svg>
    </div>

    <div class="topo-cbar-wrap">
      <canvas class="topo-cbar-canvas" id="topoCbarCanvas"></canvas>
      <div class="topo-cbar-labels">
        <span id="topoCbarLo"></span>
        <span class="topo-cbar-title" id="topoCbarLabel"></span>
        <span id="topoCbarHi"></span>
      </div>
    </div>

    <div class="topo-legend">
      <span class="topo-legend-item"><span class="topo-swatch topo-swatch-fill"></span>raw-significant</span>
      <span class="topo-legend-item"><span class="topo-swatch topo-swatch-ring"></span>TFCE-significant</span>
    </div>

    <p class="topo-counts" id="topoCounts"></p>
  </div>

  <footer class="topo-footer">___GAMLSSTFCE_FOOTER_HTML___</footer>
</div>

<div class="topo-tooltip" id="topoTooltip"></div>

<script>
var TOPO_DATA = ___GAMLSSTFCE_TOPO_DATA_JSON___;
___GAMLSSTFCE_DASHBOARD_JS___
</script>
</body>
</html>
)-----"

# Multi-map skeleton: same head/theming as the single page, a wider app
# container, three control groups (which maps to show, which statistic
# drives every visible map, how many grid columns), and an empty grid the
# app JS fills with one card per map.
.topoplot_html_multi_skeleton <- r"-----(<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<script>
(function () {
  try {
    var saved = localStorage.getItem("gamlsstfce-topo-theme");
    if (saved === "dark" || saved === "light") {
      document.documentElement.setAttribute("data-theme", saved);
    }
  } catch (e) {
    /* localStorage can be restricted on file:// origins; ignore. */
  }
})();
</script>
<title>___GAMLSSTFCE_PAGE_TITLE___</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=Space+Grotesk:wght@400;500;600;700&family=Inter:wght@400;500;600;700&display=swap" rel="stylesheet">
<style>
___GAMLSSTFCE_THEME_CSS___
</style>
</head>
<body>
<div class="topo-app topo-app-wide">
  <header class="topo-header">
    <div class="topo-header-text">
      <p class="topo-eyebrow" id="topoEyebrow">___GAMLSSTFCE_EYEBROW_HTML___</p>
      <h1 class="topo-title" id="topoTitle">___GAMLSSTFCE_TITLE_HTML___</h1>
    </div>
    <button type="button" class="topo-theme-toggle" id="topoThemeToggle" aria-label="Toggle dark and light theme">
      <span id="topoThemeIcon">&#9728;</span>
    </button>
  </header>

  <div class="topo-controls">
    <div class="topo-control">
      <span class="topo-control-label">Maps</span>
      <div class="topo-pill-group" id="topoMapPills" role="group" aria-label="Maps to display"></div>
    </div>
    <div class="topo-control" id="topoFeatureControl">
      <span class="topo-control-label">Statistic</span>
      <div class="topo-pill-group" id="topoFeaturePills" role="group" aria-label="Statistic to display"></div>
    </div>
    <div class="topo-control">
      <span class="topo-control-label">Columns</span>
      <div class="topo-pill-group" id="topoColumnPills" role="group" aria-label="Grid columns"></div>
    </div>
  </div>

  <div class="topo-legend topo-legend-top">
    <span class="topo-legend-item"><span class="topo-swatch topo-swatch-fill"></span>raw-significant</span>
    <span class="topo-legend-item"><span class="topo-swatch topo-swatch-ring"></span>TFCE-significant</span>
  </div>

  <div class="topo-grid" id="topoGrid" data-cols="auto"></div>

  <footer class="topo-footer">___GAMLSSTFCE_FOOTER_HTML___</footer>
</div>

<div class="topo-tooltip" id="topoTooltip"></div>

<script>
var TOPO_MULTI = ___GAMLSSTFCE_TOPO_DATA_JSON___;
___GAMLSSTFCE_DASHBOARD_JS___
</script>
</body>
</html>
)-----"

.topoplot_html_css <- r"-----(
*, *::before, *::after { box-sizing: border-box; }
html, body { margin: 0; padding: 0; }

:root {
  --font-display: "Space Grotesk", var(--font-body), sans-serif;
  --font-body: "Inter", system-ui, -apple-system, "Segoe UI", sans-serif;

  /* Light mode (default token set on bare :root). */
  --bg: #fbfbf8;
  --bg-soft: #f3f3ee;
  --surface: #ffffff;
  --surface-2: #f6f6f1;
  --border: rgba(11, 11, 13, 0.1);
  --border-strong: rgba(11, 11, 13, 0.2);
  --text: #16161a;
  --text-muted: rgba(22, 22, 26, 0.72);
  --text-dim: rgba(22, 22, 26, 0.62);
  --accent: #556d00;
  --accent-ink: #ffffff;
  --accent-soft: rgba(85, 109, 0, 0.1);
  --accent-line: rgba(85, 109, 0, 0.32);
  --accent-glow: rgba(85, 109, 0, 0.16);
}

/* Dark mode: OS preference, unless an explicit light override is set. */
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) {
    --bg: #0b0b0d;
    --bg-soft: #101014;
    --surface: #141419;
    --surface-2: #1b1b22;
    --border: rgba(255, 255, 255, 0.09);
    --border-strong: rgba(255, 255, 255, 0.16);
    --text: #f4f4f5;
    --text-muted: rgba(244, 244, 245, 0.72);
    --text-dim: rgba(244, 244, 245, 0.55);
    --accent: #cdfb43;
    --accent-ink: #0b0b0d;
    --accent-soft: rgba(205, 251, 67, 0.14);
    --accent-line: rgba(205, 251, 67, 0.35);
    --accent-glow: rgba(205, 251, 67, 0.22);
  }
}

/* Dark mode: explicit manual toggle wins over the OS preference either way. */
:root[data-theme="dark"] {
  --bg: #0b0b0d;
  --bg-soft: #101014;
  --surface: #141419;
  --surface-2: #1b1b22;
  --border: rgba(255, 255, 255, 0.09);
  --border-strong: rgba(255, 255, 255, 0.16);
  --text: #f4f4f5;
  --text-muted: rgba(244, 244, 245, 0.72);
  --text-dim: rgba(244, 244, 245, 0.55);
  --accent: #cdfb43;
  --accent-ink: #0b0b0d;
  --accent-soft: rgba(205, 251, 67, 0.14);
  --accent-line: rgba(205, 251, 67, 0.35);
  --accent-glow: rgba(205, 251, 67, 0.22);
}

body {
  background: var(--bg);
  color: var(--text);
  font-family: var(--font-body);
  font-size: 0.92rem;
  line-height: 1.55;
  letter-spacing: -0.005em;
  -webkit-font-smoothing: antialiased;
  min-height: 100vh;
}

h1, h2, h3, h4 {
  font-family: var(--font-display);
  font-weight: 600;
  line-height: 1.15;
  letter-spacing: -0.02em;
  margin: 0;
}

.topo-app {
  max-width: 620px;
  margin: 0 auto;
  padding: 2rem 1.25rem 3rem 1.25rem;
}
.topo-app-wide { max-width: 1280px; }

.topo-header {
  display: flex;
  align-items: flex-start;
  justify-content: space-between;
  gap: 1rem;
  margin-bottom: 1.25rem;
}

/* Space Grotesk, uppercase, wide tracking, small - the recurring "eyebrow"
   pattern for short label-like UI text, scaled down from a marketing page's
   sizing to suit a compact utility dashboard. */
.topo-eyebrow {
  font-family: var(--font-display);
  font-size: 0.7rem;
  font-weight: 600;
  letter-spacing: 0.1em;
  text-transform: uppercase;
  color: var(--text-dim);
  margin: 0 0 0.35rem 0;
}
.topo-eyebrow:empty { display: none; }

.topo-title { font-size: 1.45rem; }

.topo-theme-toggle {
  flex-shrink: 0;
  width: 2.25rem;
  height: 2.25rem;
  border-radius: 999px;
  border: 1px solid var(--border-strong);
  background: var(--surface);
  color: var(--text);
  font-size: 1.05rem;
  cursor: pointer;
  display: flex;
  align-items: center;
  justify-content: center;
  transition: border-color 0.15s ease, background 0.15s ease;
}
.topo-theme-toggle:hover {
  border-color: var(--accent-line);
  background: var(--accent-soft);
}

.topo-pill-group {
  display: flex;
  flex-wrap: wrap;
  gap: 0.4rem;
  margin-bottom: 1.25rem;
}

.topo-pill {
  font-family: var(--font-display);
  font-size: 0.7rem;
  font-weight: 600;
  letter-spacing: 0.05em;
  text-transform: uppercase;
  color: var(--text-muted);
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: 999px;
  padding: 0.4rem 0.85rem;
  cursor: pointer;
  transition: background 0.15s ease, border-color 0.15s ease, color 0.15s ease;
}
.topo-pill:hover { border-color: var(--accent-line); color: var(--text); }
.topo-pill.active {
  background: var(--accent);
  border-color: var(--accent);
  color: var(--accent-ink);
}

.topo-panel {
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: 18px;
  padding: 1.25rem;
}

.topo-stage {
  position: relative;
  width: 100%;
  aspect-ratio: 420 / 440;
  margin: 0 auto;
}
.topo-canvas { position: absolute; }
.topo-svg { position: absolute; inset: 0; width: 100%; height: 100%; }
.topo-el { cursor: pointer; }

.topo-cbar-wrap { max-width: 280px; margin: 1rem auto 0 auto; }
.topo-cbar-canvas {
  display: block;
  width: 100%;
  height: 12px;
  border-radius: 4px;
  border: 1px solid var(--border-strong);
}
.topo-cbar-labels {
  display: flex;
  justify-content: space-between;
  align-items: baseline;
  gap: 0.5rem;
  margin-top: 0.3rem;
  font-size: 0.68rem;
  color: var(--text-muted);
}
.topo-cbar-title { color: var(--text-dim); text-align: center; flex: 1; }

.topo-legend {
  display: flex;
  flex-wrap: wrap;
  justify-content: center;
  gap: 0.35rem 0.9rem;
  margin-top: 0.7rem;
  font-size: 0.7rem;
  color: var(--text-muted);
}
.topo-legend-top { margin: 0 0 1rem 0; justify-content: flex-start; }
.topo-legend-item { display: inline-flex; align-items: center; gap: 0.35rem; }
.topo-swatch {
  width: 10px;
  height: 10px;
  border-radius: 50%;
  display: inline-block;
  border: 1px solid var(--border-strong);
}
.topo-swatch-fill { background: #c98500; }
/* The marker itself is a literal white ring drawn on the colored field (see
   the marker builder in the JS), always visible there regardless of theme.
   Pure white would vanish on this legend swatch's near-white light-theme
   background, so the legend copy alone gets a themed border for
   legibility - a cosmetic concession, not a change to the actual marker. */
.topo-swatch-ring { background: #ffffff; border: 2px solid var(--border-strong); }

.topo-counts {
  margin: 0.6rem 0 0 0;
  font-size: 0.74rem;
  color: var(--text-muted);
  text-align: center;
}

/* ---- Multi-map dashboard ---- */
.topo-controls {
  display: flex;
  flex-direction: column;
  gap: 0.35rem;
  margin-bottom: 0.75rem;
}
.topo-control-label {
  font-family: var(--font-display);
  font-size: 0.68rem;
  font-weight: 600;
  letter-spacing: 0.12em;
  text-transform: uppercase;
  color: var(--text-dim);
  display: block;
  margin-bottom: 0.4rem;
}
.topo-controls .topo-pill-group { margin-bottom: 0.5rem; }

.topo-grid {
  display: grid;
  gap: 1rem;
  grid-template-columns: repeat(auto-fill, minmax(290px, 1fr));
}
.topo-grid[data-cols="1"] { grid-template-columns: 1fr; }
.topo-grid[data-cols="2"] { grid-template-columns: repeat(2, minmax(0, 1fr)); }
.topo-grid[data-cols="3"] { grid-template-columns: repeat(3, minmax(0, 1fr)); }
.topo-grid[data-cols="4"] { grid-template-columns: repeat(4, minmax(0, 1fr)); }

.topo-map-card {
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: 16px;
  padding: 1rem;
}
.topo-map-title {
  font-size: 0.95rem;
  margin: 0 0 0.6rem 0;
  text-align: center;
}
.topo-map-card .topo-cbar-wrap { max-width: 240px; margin-top: 0.7rem; }
.topo-map-card .topo-counts { font-size: 0.68rem; }

.topo-footer {
  margin-top: 1.5rem;
  font-size: 0.7rem;
  color: var(--text-dim);
  text-align: center;
}
.topo-footer a {
  color: var(--accent);
  text-decoration: underline;
  text-decoration-color: var(--accent-line);
}
.topo-footer a:hover { text-decoration-color: var(--accent); }

.topo-tooltip {
  position: fixed;
  z-index: 999;
  min-width: 230px;
  max-width: 290px;
  background: var(--surface);
  border: 1px solid var(--border-strong);
  border-radius: 12px;
  box-shadow: 0 14px 40px rgba(0, 0, 0, 0.28);
  padding: 0.7rem 0.85rem;
  font-size: 0.74rem;
  color: var(--text);
  pointer-events: none;
  opacity: 0;
  transition: opacity 0.1s ease;
}
.topo-tooltip.visible { opacity: 1; }
.topo-tooltip.pinned { pointer-events: auto; border-color: var(--accent-line); }

.tt-head { display: flex; align-items: baseline; gap: 0.5rem; margin-bottom: 0.4rem; }
.tt-head strong { font-family: var(--font-display); font-size: 0.9rem; color: var(--text); }
.tt-head span { color: var(--text-dim); font-size: 0.66rem; flex: 1; }
.tt-close {
  background: var(--surface-2);
  color: var(--text);
  border: none;
  border-radius: 50%;
  width: 20px;
  height: 20px;
  font-size: 0.85rem;
  line-height: 1;
  cursor: pointer;
  flex-shrink: 0;
}
.tt-grp { margin: 0.45rem 0 0 0; padding-top: 0.4rem; border-top: 1px solid var(--border); }
.tt-grp h4 {
  font-family: var(--font-display);
  margin: 0 0 0.25rem 0;
  font-size: 0.62rem;
  font-weight: 700;
  letter-spacing: 0.07em;
  text-transform: uppercase;
  color: var(--text-dim);
}
.tt-row { display: flex; align-items: baseline; gap: 0.5rem; padding: 0.08rem 0; }
.tt-row span { color: var(--text-muted); flex: 1; }
.tt-row b { color: var(--text); font-weight: 600; font-variant-numeric: tabular-nums; }
.tt-sig {
  font-size: 0.6rem;
  font-weight: 700;
  padding: 0.06rem 0.4rem;
  border-radius: 999px;
  margin-left: 0.3rem;
}
.tt-sig.yes { color: var(--accent); background: var(--accent-soft); border: 1px solid var(--accent-line); }
.tt-sig.no { color: var(--text-dim); background: var(--surface-2); border: 1px solid var(--border); }
.tt-na { color: var(--text-dim); font-size: 0.64rem; margin-left: 0.3rem; }
.tt-pending { color: var(--text-dim); font-style: italic; padding: 0.15rem 0; }
.tt-hint { margin-top: 0.4rem; font-size: 0.6rem; color: var(--text-dim); text-align: center; }

@media (max-width: 480px) {
  .topo-app { padding: 1.25rem 0.85rem 2rem 0.85rem; }
  .topo-title { font-size: 1.25rem; }
}
)-----"

# TopoCore: everything algorithmic and page-agnostic, shared verbatim by the
# single-map and multi-map dashboards so the two can never drift apart.
.topoplot_html_js_core <- r"-----(
var TopoCore = (function () {
  "use strict";

  var SVGNS = "http://www.w3.org/2000/svg";

  /* Same head-disc geometry as topoplot_layout()/draw_head_outline() on the
     R side: head circle radius 1, nose apex at y = 1.105, ears at
     x = +/-1.066. */
  var GEOM = { W: 420, H: 440, CX: 210, CY: 220, R: 150,
               GRID_N: 160, HALF: 1.05, RIM: 1.02, POWER: 3 };

  /* MATLAB parula colormap, 64 RGB control points in [0,1] - the same
     values as gamlssTFCE's R-side parula_palette(), piecewise-linearly
     interpolated the same way colorRampPalette(space = "rgb") does. */
  var PARULA = [
    [0.2081, 0.1663, 0.5292], [0.2116, 0.1898, 0.5777],
    [0.2123, 0.2138, 0.6270], [0.2081, 0.2386, 0.6771],
    [0.1959, 0.2645, 0.7279], [0.1707, 0.2919, 0.7792],
    [0.1253, 0.3242, 0.8303], [0.0591, 0.3598, 0.8683],
    [0.0117, 0.3875, 0.8820], [0.0060, 0.4086, 0.8828],
    [0.0165, 0.4266, 0.8786], [0.0329, 0.4430, 0.8720],
    [0.0498, 0.4586, 0.8641], [0.0629, 0.4737, 0.8554],
    [0.0723, 0.4887, 0.8467], [0.0779, 0.5040, 0.8384],
    [0.0793, 0.5200, 0.8312], [0.0749, 0.5375, 0.8263],
    [0.0641, 0.5570, 0.8240], [0.0488, 0.5772, 0.8228],
    [0.0343, 0.5966, 0.8199], [0.0265, 0.6137, 0.8135],
    [0.0239, 0.6287, 0.8038], [0.0231, 0.6418, 0.7913],
    [0.0228, 0.6535, 0.7768], [0.0267, 0.6642, 0.7607],
    [0.0384, 0.6743, 0.7436], [0.0590, 0.6838, 0.7254],
    [0.0843, 0.6928, 0.7062], [0.1133, 0.7015, 0.6859],
    [0.1453, 0.7098, 0.6646], [0.1801, 0.7177, 0.6424],
    [0.2178, 0.7250, 0.6193], [0.2586, 0.7317, 0.5954],
    [0.3022, 0.7376, 0.5712], [0.3482, 0.7424, 0.5473],
    [0.3953, 0.7459, 0.5244], [0.4420, 0.7481, 0.5033],
    [0.4871, 0.7491, 0.4840], [0.5300, 0.7491, 0.4661],
    [0.5709, 0.7485, 0.4494], [0.6099, 0.7473, 0.4337],
    [0.6473, 0.7456, 0.4188], [0.6834, 0.7435, 0.4044],
    [0.7184, 0.7411, 0.3905], [0.7525, 0.7384, 0.3768],
    [0.7858, 0.7356, 0.3633], [0.8185, 0.7327, 0.3498],
    [0.8507, 0.7299, 0.3360], [0.8824, 0.7274, 0.3217],
    [0.9139, 0.7258, 0.3063], [0.9450, 0.7261, 0.2886],
    [0.9739, 0.7314, 0.2666], [0.9938, 0.7455, 0.2403],
    [0.9990, 0.7653, 0.2164], [0.9955, 0.7861, 0.1967],
    [0.9880, 0.8066, 0.1794], [0.9789, 0.8271, 0.1633],
    [0.9697, 0.8481, 0.1475], [0.9626, 0.8705, 0.1309],
    [0.9589, 0.8949, 0.1132], [0.9598, 0.9218, 0.0948],
    [0.9661, 0.9514, 0.0755], [0.9763, 0.9831, 0.0538]
  ];

  function clamp(v, lo, hi) { return Math.max(lo, Math.min(hi, v)); }

  function parulaColor(f) {
    var t = clamp(f, 0, 1) * (PARULA.length - 1);
    var i = Math.floor(t), fr = t - i;
    var a = PARULA[i], b = PARULA[Math.min(i + 1, PARULA.length - 1)];
    return [
      Math.round(255 * (a[0] + (b[0] - a[0]) * fr)),
      Math.round(255 * (a[1] + (b[1] - a[1]) * fr)),
      Math.round(255 * (a[2] + (b[2] - a[2]) * fr))
    ];
  }

  function toSvg(x, y) { return { x: GEOM.CX + x * GEOM.R, y: GEOM.CY - y * GEOM.R }; }

  function escapeHtml(s) {
    return String(s)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  /* Port of topoplot_idw_field() (R/topoplot.R): same grid convention (row
     0 = top of the head, gy descending from +half to -half; column 0 =
     -half), same exact-hit rule (a later finite electrode at d^2 < 1e-9
     overwrites an earlier one - ascending electrode order here reproduces
     R's which(..., arr.ind = TRUE) overwrite order without relying on
     IEEE Inf/NaN cancellation), same alpha fade (1 inside the head circle,
     linear fade to 0 at the rim, computed for every grid point regardless
     of whether z is finite there). `electrodes` only needs x/y per entry. */
  function computeField(electrodes, values) {
    var n = GEOM.GRID_N;
    var step = (2 * GEOM.HALF) / (n - 1);
    var finiteIdx = [];
    var e;
    for (e = 0; e < electrodes.length; e++) {
      if (Number.isFinite(values[e])) finiteIdx.push(e);
    }

    var z = new Float64Array(n * n);
    var alpha = new Float64Array(n * n);

    for (var r = 0; r < n; r++) {
      var py = GEOM.HALF - r * step;
      for (var c = 0; c < n; c++) {
        var px = -GEOM.HALF + c * step;
        var k = r * n + c;
        var rpix = Math.hypot(px, py);

        if (finiteIdx.length === 0) {
          z[k] = NaN;
        } else {
          var wsum = 0, wvsum = 0, hit = null;
          for (var fi = 0; fi < finiteIdx.length; fi++) {
            var ei = finiteIdx[fi];
            var dx = px - electrodes[ei].x, dy = py - electrodes[ei].y;
            var d2 = dx * dx + dy * dy;
            if (d2 < 1e-9) { hit = values[ei]; continue; }
            var w = Math.pow(d2, -GEOM.POWER / 2);
            wsum += w; wvsum += w * values[ei];
          }
          z[k] = hit !== null ? hit : (wvsum / wsum);
        }

        if (rpix > GEOM.RIM) {
          z[k] = NaN;
          alpha[k] = 0;
        } else if (rpix <= 1) {
          alpha[k] = 1;
        } else {
          alpha[k] = clamp(1 - (rpix - 1) / (GEOM.RIM - 1), 0, 1);
        }
      }
    }
    return { z: z, alpha: alpha, n: n };
  }

  /* Same zlim fallback rules as plot_topoplot()'s R-side default: a
     p-value field is always [0, 1] with a mark at 0.05; anything else uses
     the finite range of the values, with hi bumped to lo + 1 if the range
     is degenerate (one distinct finite value), and [0, 1] if there are no
     finite values at all. */
  function featureRange(def, values) {
    if (def.pField) return { lo: 0, hi: 1, mark: def.mark };
    var finite = values.filter(Number.isFinite);
    if (finite.length === 0) return { lo: 0, hi: 1, mark: null };
    var lo = Math.min.apply(null, finite);
    var hi = Math.max.apply(null, finite);
    if (hi <= lo) hi = lo + 1;
    return { lo: lo, hi: hi, mark: null };
  }

  function drawField(canvas, field, lo, hi) {
    var n = field.n;
    canvas.width = n;
    canvas.height = n;
    var ctx = canvas.getContext("2d");
    var img = ctx.createImageData(n, n);
    var range = (hi - lo) || 1;
    for (var k = 0; k < n * n; k++) {
      var o = k * 4;
      if (field.alpha[k] <= 0 || !Number.isFinite(field.z[k])) {
        img.data[o + 3] = 0;
        continue;
      }
      var f = clamp((field.z[k] - lo) / range, 0, 1);
      var rgb = parulaColor(f);
      img.data[o] = rgb[0];
      img.data[o + 1] = rgb[1];
      img.data[o + 2] = rgb[2];
      img.data[o + 3] = Math.round(255 * field.alpha[k]);
    }
    ctx.putImageData(img, 0, 0);
  }

  function drawColorbar(canvas, lo, hi, mark) {
    var w = 256, h = 12;
    canvas.width = w;
    canvas.height = h;
    var ctx = canvas.getContext("2d");
    var img = ctx.createImageData(w, h);
    for (var x = 0; x < w; x++) {
      var rgb = parulaColor(x / (w - 1));
      for (var y = 0; y < h; y++) {
        var o = (y * w + x) * 4;
        img.data[o] = rgb[0];
        img.data[o + 1] = rgb[1];
        img.data[o + 2] = rgb[2];
        img.data[o + 3] = 255;
      }
    }
    ctx.putImageData(img, 0, 0);
    if (mark !== null && mark !== undefined && hi > lo) {
      var px = Math.round(((mark - lo) / (hi - lo)) * (w - 1));
      ctx.fillStyle = "rgba(15,23,42,0.9)";
      ctx.fillRect(Math.max(0, px - 1), 0, 2, h);
    }
  }

  function fmtNum(v) {
    if (v === null || v === undefined || !Number.isFinite(v)) return "\u2014";
    return String(Number(v.toPrecision(4)));
  }
  function fmtP(v) {
    if (v === null || v === undefined || !Number.isFinite(v)) return "\u2014";
    if (v > 0 && v < 0.001) return v.toExponential(2);
    return String(Number(v.toPrecision(3)));
  }
  function fmtPct(v) {
    if (v === null || v === undefined || !Number.isFinite(v)) return "\u2014";
    return String(Number((100 * v).toPrecision(3))) + "%";
  }
  function sigChip(flag) {
    if (flag === null || flag === undefined) return "<span class=\"tt-na\">n/a</span>";
    return flag
      ? "<span class=\"tt-sig yes\">significant</span>"
      : "<span class=\"tt-sig no\">n.s.</span>";
  }

  /* Tooltip content per electrode. Groups whose key is absent from the
     tooltip payload are skipped entirely (numeric-vector maps); a key that
     is present but null renders as a muted "not computed" note (a result
     object the caller did not supply). */
  function tooltipHtml(e, subtitle, pinned) {
    var t = e.tooltip || {};
    var blocks = "";

    if ("raw" in t) {
      var rawBlock = t.raw
        ? "<div class=\"tt-row\"><span>Observed LRT" +
          (t.raw.df !== null && t.raw.df !== undefined ? " (df " + t.raw.df + ")" : "") +
          "</span><b>" + fmtNum(t.raw.lrt) + "</b></div>" +
          "<div class=\"tt-row\"><span>p-value</span><b>" + fmtP(t.raw.p) + "</b>" +
          sigChip(t.raw.significant) + "</div>"
        : "<div class=\"tt-pending\">Not computed for this map.</div>";
      blocks += "<div class=\"tt-grp\"><h4>Raw (uncorrected)</h4>" + rawBlock + "</div>";
    }

    if ("tfce" in t) {
      var tfceBlock = t.tfce
        ? "<div class=\"tt-row\"><span>TFCE score</span><b>" + fmtNum(t.tfce.tfceScore) + "</b></div>" +
          "<div class=\"tt-row\"><span>Corrected p</span><b>" + fmtP(t.tfce.p) + "</b>" +
          sigChip(t.tfce.significant) + "</div>"
        : "<div class=\"tt-pending\">Not computed for this map.</div>";
      blocks += "<div class=\"tt-grp\"><h4>TFCE (corrected)</h4>" + tfceBlock + "</div>";
    }

    if (t.fit) {
      var famLabel = t.fit.familyLabel == null ? "\u2014" : escapeHtml(t.fit.familyLabel);
      var famExtra = (t.fit.family != null && t.fit.familyLabel != null &&
                      t.fit.familyLabel !== t.fit.family)
        ? " (" + escapeHtml(t.fit.family) + ")"
        : "";
      blocks +=
        "<div class=\"tt-grp\"><h4>GAMLSS fit</h4>" +
        "<div class=\"tt-row\"><span>Family</span><b>" + famLabel + famExtra + "</b></div>" +
        "<div class=\"tt-row\"><span>GAIC</span><b>" + fmtNum(t.fit.gaic) + "</b></div>" +
        "<div class=\"tt-row\"><span>Worm-plot outliers</span><b>" + fmtPct(t.fit.wpOut) + "</b></div>" +
        "<div class=\"tt-row\"><span>Tail residual</span><b>" + fmtNum(t.fit.tailResidual) + "</b></div>" +
        "</div>";
    }

    if ("value" in t) {
      blocks +=
        "<div class=\"tt-grp\"><h4>Value</h4>" +
        "<div class=\"tt-row\"><span>value</span><b>" + fmtNum(t.value) + "</b></div>" +
        "</div>";
    }

    return (
      "<div class=\"tt-head\">" +
      "<strong>" + escapeHtml(e.label) + "</strong>" +
      "<span>" + escapeHtml(subtitle) + "</span>" +
      (pinned ? "<button type=\"button\" class=\"tt-close\" aria-label=\"Close\">&times;</button>" : "") +
      "</div>" +
      blocks +
      (pinned ? "" : "<div class=\"tt-hint\">Click to pin</div>")
    );
  }

  /* Shared tooltip engine: one floating element, hover to preview, click to
     pin (Escape / outside click / close button unpins). attach() wires one
     hoverable target to one electrode; `key` must be unique per target
     across every map on the page. */
  function makeTooltipController(tooltipEl) {
    var pinnedKey = null;

    function position(x, y) {
      var rect = tooltipEl.getBoundingClientRect();
      var px = x + 16, py = y + 14;
      if (px + rect.width > window.innerWidth - 10) px = x - rect.width - 16;
      if (py + rect.height > window.innerHeight - 10) py = y - rect.height - 14;
      tooltipEl.style.left = Math.max(8, px) + "px";
      tooltipEl.style.top = Math.max(8, py) + "px";
    }
    function hide() {
      tooltipEl.classList.remove("visible", "pinned");
    }
    function unpin() {
      pinnedKey = null;
      hide();
    }
    function show(elec, subtitle, pinned, x, y) {
      tooltipEl.innerHTML = tooltipHtml(elec, subtitle, pinned);
      tooltipEl.classList.toggle("pinned", pinned);
      tooltipEl.classList.add("visible");
      position(x, y);
      if (pinned) {
        var closeBtn = tooltipEl.querySelector(".tt-close");
        if (closeBtn) closeBtn.addEventListener("click", unpin);
      }
    }

    document.addEventListener("mousemove", function (ev) {
      if (pinnedKey === null && tooltipEl.classList.contains("visible")) {
        position(ev.clientX, ev.clientY);
      }
    });
    document.addEventListener("keydown", function (ev) {
      if (ev.key === "Escape" && pinnedKey !== null) unpin();
    });
    document.addEventListener("click", function (ev) {
      if (pinnedKey !== null &&
          !ev.target.closest(".topo-el") &&
          !ev.target.closest("#topoTooltip")) {
        unpin();
      }
    });

    return {
      attach: function (target, elec, subtitle, key) {
        target.addEventListener("mouseenter", function (ev) {
          if (pinnedKey === null) show(elec, subtitle, false, ev.clientX, ev.clientY);
        });
        target.addEventListener("mouseleave", function () {
          if (pinnedKey === null) hide();
        });
        target.addEventListener("click", function (ev) {
          ev.stopPropagation();
          if (pinnedKey === key) { unpin(); return; }
          pinnedKey = key;
          show(elec, subtitle, true, ev.clientX, ev.clientY);
        });
      }
    };
  }

  /* Port of draw_head_outline() (R/topoplot.R): a circle of radius 1, a
     3-point nose at +/-10 degrees with an apex at y = 1.105, and two
     31-point-sampled ear half-ellipses over t in [-pi/2, pi/2] at
     (+/-(1 + 0.066 cos t), 0.145 sin t) - the same literal constants and
     the same point count as the R version, so the shape matches exactly. */
  function buildHeadOutlineSvg(svg) {
    var stroke = "var(--text-dim)";

    var circle = document.createElementNS(SVGNS, "circle");
    circle.setAttribute("cx", GEOM.CX);
    circle.setAttribute("cy", GEOM.CY);
    circle.setAttribute("r", GEOM.R);
    circle.setAttribute("fill", "none");
    circle.setAttribute("stroke", stroke);
    circle.setAttribute("stroke-width", 2);
    svg.appendChild(circle);

    var noseTh = (10 * Math.PI) / 180;
    var nx = Math.sin(noseTh), ny = Math.cos(noseTh);
    var p1 = toSvg(-nx, ny), p2 = toSvg(0, 1.105), p3 = toSvg(nx, ny);
    var nose = document.createElementNS(SVGNS, "polyline");
    nose.setAttribute("points", p1.x + "," + p1.y + " " + p2.x + "," + p2.y + " " + p3.x + "," + p3.y);
    nose.setAttribute("fill", "none");
    nose.setAttribute("stroke", stroke);
    nose.setAttribute("stroke-width", 2);
    nose.setAttribute("stroke-linejoin", "round");
    nose.setAttribute("stroke-linecap", "round");
    svg.appendChild(nose);

    [-1, 1].forEach(function (side) {
      var pts = [];
      for (var i = 0; i <= 30; i++) {
        var t = -Math.PI / 2 + i * (Math.PI / 30);
        var ex = side * (1 + 0.066 * Math.cos(t)), ey = 0.145 * Math.sin(t);
        var p = toSvg(ex, ey);
        pts.push(p.x + "," + p.y);
      }
      var ear = document.createElementNS(SVGNS, "polyline");
      ear.setAttribute("points", pts.join(" "));
      ear.setAttribute("fill", "none");
      ear.setAttribute("stroke", stroke);
      ear.setAttribute("stroke-width", 2);
      ear.setAttribute("stroke-linecap", "round");
      svg.appendChild(ear);
    });
  }

  /* Amber fill = raw-significant, white ring = TFCE-significant - fixed
     per electrode regardless of the selected feature, exactly like the
     static plot_gamlss_topoplot()'s filled/ringed arguments. Rings are
     drawn first (under the dots), then plain/amber dots on top.
     `attach(dotG, i)` is called for every electrode's hover group so the
     caller can wire it to the tooltip engine. */
  function buildMarkersSvg(svg, electrodes, attach) {
    var group = document.createElementNS(SVGNS, "g");

    electrodes.forEach(function (e) {
      if (!e.ringed) return;
      var p = toSvg(e.x, e.y);
      var ring = document.createElementNS(SVGNS, "circle");
      ring.setAttribute("cx", p.x);
      ring.setAttribute("cy", p.y);
      ring.setAttribute("r", 7);
      ring.setAttribute("fill", "none");
      ring.setAttribute("stroke", "#ffffff");
      ring.setAttribute("stroke-width", 2);
      ring.setAttribute("pointer-events", "none");
      group.appendChild(ring);
    });

    electrodes.forEach(function (e, i) {
      var p = toSvg(e.x, e.y);
      var dotG = document.createElementNS(SVGNS, "g");
      dotG.setAttribute("class", "topo-el");

      var dot = document.createElementNS(SVGNS, "circle");
      dot.setAttribute("cx", p.x);
      dot.setAttribute("cy", p.y);
      dot.setAttribute("r", e.filled ? 5 : 3.6);
      dot.setAttribute("fill", e.filled ? "#c98500" : "#0f172a");
      dot.setAttribute("stroke", e.filled ? "rgba(255,255,255,0.9)" : "rgba(255,255,255,0.6)");
      dot.setAttribute("stroke-width", e.filled ? 1.3 : 0.9);
      dotG.appendChild(dot);

      var hit = document.createElementNS(SVGNS, "circle");
      hit.setAttribute("cx", p.x);
      hit.setAttribute("cy", p.y);
      hit.setAttribute("r", 11);
      hit.setAttribute("fill", "transparent");
      dotG.appendChild(hit);

      attach(dotG, i);
      group.appendChild(dotG);
    });

    svg.appendChild(group);
  }

  /* Position the canvas raster over the same R-space region ([-half, half])
     the SVG head outline is drawn in, as a percentage of the stage, so the
     two layers stay pixel-aligned as the panel is resized. */
  function positionCanvas(canvasEl) {
    var leftPct = (100 * (GEOM.CX - GEOM.HALF * GEOM.R)) / GEOM.W;
    var topPct = (100 * (GEOM.CY - GEOM.HALF * GEOM.R)) / GEOM.H;
    var wPct = (100 * (2 * GEOM.HALF * GEOM.R)) / GEOM.W;
    var hPct = (100 * (2 * GEOM.HALF * GEOM.R)) / GEOM.H;
    canvasEl.style.left = leftPct + "%";
    canvasEl.style.top = topPct + "%";
    canvasEl.style.width = wPct + "%";
    canvasEl.style.height = hPct + "%";
  }

  /* Dark/light toggle: defaults to the OS preference (pure CSS handles the
     initial state), a manual click sets an explicit data-theme override and
     persists it (storage can be restricted on file:// origins, hence the
     try/catch). */
  function initTheme(toggleEl, iconEl) {
    function isDarkActive() {
      var attr = document.documentElement.getAttribute("data-theme");
      if (attr === "dark") return true;
      if (attr === "light") return false;
      return window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches;
    }
    function updateIcon() {
      iconEl.innerHTML = isDarkActive() ? "&#9789;" : "&#9728;";
    }
    toggleEl.addEventListener("click", function () {
      var next = isDarkActive() ? "light" : "dark";
      document.documentElement.setAttribute("data-theme", next);
      try {
        localStorage.setItem("gamlsstfce-topo-theme", next);
      } catch (e) {
        /* localStorage can be restricted on file:// origins; ignore. */
      }
      updateIcon();
    });
    updateIcon();
    if (window.matchMedia) {
      window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", updateIcon);
    }
  }

  return {
    SVGNS: SVGNS, GEOM: GEOM,
    clamp: clamp, parulaColor: parulaColor, toSvg: toSvg,
    escapeHtml: escapeHtml, computeField: computeField,
    featureRange: featureRange, drawField: drawField,
    drawColorbar: drawColorbar,
    fmtNum: fmtNum, fmtP: fmtP, fmtPct: fmtPct, sigChip: sigChip,
    tooltipHtml: tooltipHtml, makeTooltipController: makeTooltipController,
    buildHeadOutlineSvg: buildHeadOutlineSvg,
    buildMarkersSvg: buildMarkersSvg, positionCanvas: positionCanvas,
    initTheme: initTheme
  };
})();
)-----"

# Single-map app: one stage, one colorbar, one feature-pill row.
.topoplot_html_js_single <- r"-----(
(function () {
  "use strict";

  var C = TopoCore;
  var data = TOPO_DATA;
  var electrodes = data.electrodes;
  var state = { feature: data.defaultFeature };

  var canvasEl = document.getElementById("topoCanvas");
  var svgEl = document.getElementById("topoSvg");
  var cbarCanvasEl = document.getElementById("topoCbarCanvas");

  var tooltip = C.makeTooltipController(document.getElementById("topoTooltip"));

  svgEl.setAttribute("viewBox", "0 0 " + C.GEOM.W + " " + C.GEOM.H);
  C.buildHeadOutlineSvg(svgEl);
  C.buildMarkersSvg(svgEl, electrodes, function (dotG, i) {
    tooltip.attach(dotG, electrodes[i],
      "electrode " + electrodes[i].id, "s:" + i);
  });
  C.positionCanvas(canvasEl);

  var pillEls = [];
  (function buildFeaturePills() {
    var wrap = document.getElementById("topoFeaturePills");
    data.features.forEach(function (f) {
      var btn = document.createElement("button");
      btn.type = "button";
      btn.className = "topo-pill" + (f.key === state.feature ? " active" : "");
      btn.textContent = f.label;
      btn.setAttribute("data-key", f.key);
      btn.addEventListener("click", function () {
        state.feature = f.key;
        pillEls.forEach(function (b) {
          b.classList.toggle("active", b.getAttribute("data-key") === f.key);
        });
        renderField();
      });
      wrap.appendChild(btn);
      pillEls.push(btn);
    });
  })();

  function renderField() {
    var def = null;
    for (var i = 0; i < data.features.length; i++) {
      if (data.features[i].key === state.feature) { def = data.features[i]; break; }
    }
    if (!def) def = data.features[0];

    var values = electrodes.map(function (e) { return e.values[def.key]; });
    var range = C.featureRange(def, values);
    var field = C.computeField(electrodes, values);
    C.drawField(canvasEl, field, range.lo, range.hi);
    C.drawColorbar(cbarCanvasEl, range.lo, range.hi, range.mark);

    document.getElementById("topoCbarLo").textContent = C.fmtNum(range.lo);
    document.getElementById("topoCbarHi").textContent = C.fmtNum(range.hi);
    document.getElementById("topoCbarLabel").textContent =
      def.label + (range.mark !== null ? (", tick at " + C.fmtNum(range.mark)) : "");
  }

  renderField();
  document.getElementById("topoCounts").textContent = data.meta.annotation || "";
  C.initTheme(document.getElementById("topoThemeToggle"),
              document.getElementById("topoThemeIcon"));
})();
)-----"

# Multi-map app: one card per map in a CSS grid, plus three control rows -
# Maps (multi-select toggles: any subset of maps can be shown at once),
# Statistic (Auto = each map's own default, or one statistic applied to
# every map that has it; same-label statistics such as the raw and TFCE
# runs' observed LRT are merged into one pill), and Columns (Auto packs
# responsively, 1-4 force a fixed grid).
.topoplot_html_js_multi <- r"-----(
(function () {
  "use strict";

  var C = TopoCore;
  var data = TOPO_MULTI;

  var grid = document.getElementById("topoGrid");
  var tooltip = C.makeTooltipController(document.getElementById("topoTooltip"));
  var state = { feature: "auto", cols: "auto" };

  var panels = data.panels.map(function (p, pi) {
    return {
      def: p,
      index: pi,
      visible: true,
      electrodes: p.electrodes.map(function (pe, i) {
        var b = data.base[i];
        return { id: b.id, label: b.label, x: b.x, y: b.y,
                 values: pe.values, filled: pe.filled, ringed: pe.ringed,
                 tooltip: pe.tooltip };
      }),
      ui: null
    };
  });

  function findFeature(panel, key) {
    for (var i = 0; i < panel.def.features.length; i++) {
      if (panel.def.features[i].key === key) return panel.def.features[i];
    }
    return null;
  }

  /* Statistic pills are grouped by label (the raw and TFCE runs both call
     their likelihood-ratio field "observed LRT" under different keys), so
     one pill can drive every map that has any of the group's keys. */
  var featureGroups = (function () {
    var groups = [], byLabel = {};
    panels.forEach(function (p) {
      p.def.features.forEach(function (f) {
        var g = byLabel[f.label];
        if (!g) {
          g = { label: f.label, keys: [] };
          byLabel[f.label] = g;
          groups.push(g);
        }
        if (g.keys.indexOf(f.key) < 0) g.keys.push(f.key);
      });
    });
    return groups;
  })();

  function activeFeature(panel) {
    if (state.feature !== "auto") {
      for (var gi = 0; gi < featureGroups.length; gi++) {
        if (featureGroups[gi].label !== state.feature) continue;
        for (var ki = 0; ki < featureGroups[gi].keys.length; ki++) {
          var f = findFeature(panel, featureGroups[gi].keys[ki]);
          if (f) return f;
        }
      }
    }
    return findFeature(panel, panel.def.defaultFeature) || panel.def.features[0];
  }

  function buildPanel(panel) {
    var card = document.createElement("div");
    card.className = "topo-map-card";

    var h = document.createElement("h3");
    h.className = "topo-map-title";
    h.textContent = panel.def.title;
    card.appendChild(h);

    var stage = document.createElement("div");
    stage.className = "topo-stage";
    var canvas = document.createElement("canvas");
    canvas.className = "topo-canvas";
    var svg = document.createElementNS(C.SVGNS, "svg");
    svg.setAttribute("class", "topo-svg");
    svg.setAttribute("viewBox", "0 0 " + C.GEOM.W + " " + C.GEOM.H);
    stage.appendChild(canvas);
    stage.appendChild(svg);
    card.appendChild(stage);

    var wrap = document.createElement("div");
    wrap.className = "topo-cbar-wrap";
    var cbar = document.createElement("canvas");
    cbar.className = "topo-cbar-canvas";
    var labels = document.createElement("div");
    labels.className = "topo-cbar-labels";
    var lo = document.createElement("span");
    var lab = document.createElement("span");
    lab.className = "topo-cbar-title";
    var hi = document.createElement("span");
    labels.appendChild(lo);
    labels.appendChild(lab);
    labels.appendChild(hi);
    wrap.appendChild(cbar);
    wrap.appendChild(labels);
    card.appendChild(wrap);

    if (panel.def.annotation) {
      var ann = document.createElement("p");
      ann.className = "topo-counts";
      ann.textContent = panel.def.annotation;
      card.appendChild(ann);
    }

    C.buildHeadOutlineSvg(svg);
    C.buildMarkersSvg(svg, panel.electrodes, function (dotG, i) {
      tooltip.attach(dotG, panel.electrodes[i],
        "electrode " + panel.electrodes[i].id + " \u00b7 " + panel.def.title,
        panel.index + ":" + i);
    });
    C.positionCanvas(canvas);

    grid.appendChild(card);
    panel.ui = { card: card, canvas: canvas, cbar: cbar, lo: lo, hi: hi, lab: lab };
  }

  function renderPanel(panel) {
    var def = activeFeature(panel);
    var values = panel.electrodes.map(function (e) { return e.values[def.key]; });
    var range = C.featureRange(def, values);
    var field = C.computeField(panel.electrodes, values);
    C.drawField(panel.ui.canvas, field, range.lo, range.hi);
    C.drawColorbar(panel.ui.cbar, range.lo, range.hi, range.mark);
    panel.ui.lo.textContent = C.fmtNum(range.lo);
    panel.ui.hi.textContent = C.fmtNum(range.hi);
    panel.ui.lab.textContent =
      def.label + (range.mark !== null ? (", tick at " + C.fmtNum(range.mark)) : "");
  }

  function renderVisibility() {
    panels.forEach(function (p) {
      p.ui.card.style.display = p.visible ? "" : "none";
    });
  }

  (function buildMapPills() {
    var wrap = document.getElementById("topoMapPills");
    panels.forEach(function (p) {
      var btn = document.createElement("button");
      btn.type = "button";
      btn.className = "topo-pill active";
      btn.textContent = p.def.title;
      btn.addEventListener("click", function () {
        p.visible = !p.visible;
        btn.classList.toggle("active", p.visible);
        renderVisibility();
      });
      wrap.appendChild(btn);
    });
  })();

  (function buildFeaturePills() {
    if (featureGroups.length <= 1) {
      document.getElementById("topoFeatureControl").style.display = "none";
      return;
    }
    var wrap = document.getElementById("topoFeaturePills");
    var defs = [{ label: "Auto (per map)", auto: true }].concat(featureGroups);
    var pillEls = [];
    defs.forEach(function (g) {
      var value = g.auto ? "auto" : g.label;
      var btn = document.createElement("button");
      btn.type = "button";
      btn.className = "topo-pill" + (value === state.feature ? " active" : "");
      btn.textContent = g.label;
      btn.setAttribute("data-key", value);
      btn.addEventListener("click", function () {
        state.feature = value;
        pillEls.forEach(function (b) {
          b.classList.toggle("active", b.getAttribute("data-key") === value);
        });
        panels.forEach(renderPanel);
      });
      wrap.appendChild(btn);
      pillEls.push(btn);
    });
  })();

  (function buildColumnPills() {
    var wrap = document.getElementById("topoColumnPills");
    var pillEls = [];
    ["auto", "1", "2", "3", "4"].forEach(function (v) {
      var btn = document.createElement("button");
      btn.type = "button";
      btn.className = "topo-pill" + (v === state.cols ? " active" : "");
      btn.textContent = v === "auto" ? "Auto" : v;
      btn.setAttribute("data-key", v);
      btn.addEventListener("click", function () {
        state.cols = v;
        pillEls.forEach(function (b) {
          b.classList.toggle("active", b.getAttribute("data-key") === v);
        });
        grid.setAttribute("data-cols", v);
      });
      wrap.appendChild(btn);
      pillEls.push(btn);
    });
  })();

  panels.forEach(buildPanel);
  panels.forEach(renderPanel);
  renderVisibility();
  C.initTheme(document.getElementById("topoThemeToggle"),
              document.getElementById("topoThemeIcon"));
})();
)-----"

.topoplot_html_footer <- r"-----(Generated by <a href="https://github.com/GabrielRPalma/gamlssTFCE" target="_blank" rel="noopener">gamlssTFCE</a>.)-----"
