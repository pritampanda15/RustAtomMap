//! Self-contained, Apple-HIG-inspired interactive HTML5/SVG RBFE Perturbation Network Studio
//! with draggable/zoomable graph, side-by-side 2D core/dummy molecular diff inspector,
//! thermodynamic cycle highlighter, and interactive "Feed into RustFEP" pipeline builder.

use crate::network::PerturbationNetwork;

/// Generate a standalone interactive Apple-HIG HTML dashboard for a planned `PerturbationNetwork`.
pub fn generate_html_report(net: &PerturbationNetwork) -> String {
    let data_json = serde_json::to_string(net).unwrap_or_else(|_| "{}".to_string());
    let m = &net.metrics;

    format!(
        r##"<!DOCTYPE html>
<html lang="en" data-theme="light">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>RustAtomMap — RBFE Perturbation Studio</title>
<style>
  :root, [data-theme="light"] {{
    --bg: #f5f5f7;
    --surface: #ffffff;
    --surface-2: #fbfbfd;
    --surface-glass: rgba(255, 255, 255, 0.78);
    --surface-pill: rgba(0, 0, 0, 0.045);
    --canvas-bg: radial-gradient(circle at 50% 42%, #ffffff 0%, #f1f3f8 100%);
    --border: rgba(0, 0, 0, 0.08);
    --border-strong: rgba(0, 0, 0, 0.14);
    --text: #1d1d1f;
    --text-2: #515154;
    --muted: #86868b;
    --blue: #0071e3;
    --blue-soft: rgba(0, 113, 227, 0.10);
    --green: #248a3d;
    --green-bright: #34c759;
    --green-soft: rgba(52, 199, 89, 0.14);
    --orange: #c96a00;
    --orange-bright: #ff9f0a;
    --orange-soft: rgba(255, 159, 10, 0.15);
    --red: #d70015;
    --red-bright: #ff3b30;
    --red-soft: rgba(255, 59, 48, 0.13);
    --purple: #8944ab;
    --purple-bright: #af52de;
    --purple-soft: rgba(175, 82, 222, 0.14);
    --code-bg: #1c1c1e;
    --code-text: #f5f5f7;
    --shadow-sm: 0 1px 3px rgba(0, 0, 0, 0.04), 0 1px 2px rgba(0, 0, 0, 0.03);
    --shadow-md: 0 8px 28px rgba(0, 0, 0, 0.06), 0 1px 3px rgba(0, 0, 0, 0.04);
    --node-fill: #ffffff;
    --node-stroke: #1d1d1f;
  }}

  [data-theme="dark"] {{
    --bg: #000000;
    --surface: #1c1c1e;
    --surface-2: #242426;
    --surface-glass: rgba(28, 28, 30, 0.78);
    --surface-pill: rgba(255, 255, 255, 0.08);
    --canvas-bg: radial-gradient(circle at 50% 42%, #1a1b20 0%, #0d0e12 100%);
    --border: rgba(255, 255, 255, 0.10);
    --border-strong: rgba(255, 255, 255, 0.18);
    --text: #f5f5f7;
    --text-2: #d1d1d6;
    --muted: #8e8e93;
    --blue: #2997ff;
    --blue-soft: rgba(41, 151, 255, 0.16);
    --green: #30d158;
    --green-bright: #30d158;
    --green-soft: rgba(48, 209, 88, 0.18);
    --orange: #ff9f0a;
    --orange-bright: #ff9f0a;
    --orange-soft: rgba(255, 159, 10, 0.18);
    --red: #ff453a;
    --red-bright: #ff453a;
    --red-soft: rgba(255, 69, 58, 0.18);
    --purple: #bf5af2;
    --purple-bright: #bf5af2;
    --purple-soft: rgba(191, 90, 242, 0.18);
    --code-bg: #111113;
    --code-text: #f5f5f7;
    --shadow-sm: 0 2px 6px rgba(0, 0, 0, 0.35);
    --shadow-md: 0 12px 32px rgba(0, 0, 0, 0.50);
    --node-fill: #2c2c2e;
    --node-stroke: #f5f5f7;
  }}

  * {{ box-sizing: border-box; margin: 0; padding: 0; }}

  body {{
    font-family: -apple-system, BlinkMacSystemFont, "SF Pro Text", "SF Pro Display", "Helvetica Neue", system-ui, sans-serif;
    background: var(--bg);
    color: var(--text);
    line-height: 1.48;
    -webkit-font-smoothing: antialiased;
    -moz-osx-font-smoothing: grayscale;
    transition: background 0.25s ease, color 0.25s ease;
  }}

  .mono, .num {{ font-variant-numeric: tabular-nums; }}
  .mono {{ font-family: "SF Mono", ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace; }}

  /* Sticky Apple frosted-glass navigation bar */
  .topbar {{
    position: sticky;
    top: 0;
    z-index: 40;
    background: var(--surface-glass);
    backdrop-filter: saturate(180%) blur(22px);
    -webkit-backdrop-filter: saturate(180%) blur(22px);
    border-bottom: 1px solid var(--border);
    padding: 12px 28px;
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 16px;
    flex-wrap: wrap;
  }}

  .brand {{
    display: flex;
    align-items: center;
    gap: 11px;
  }}
  .brand-icon {{
    width: 34px;
    height: 34px;
    border-radius: 9px;
    background: linear-gradient(145deg, #0071e3 0%, #5856d6 100%);
    display: grid;
    place-items: center;
    color: #fff;
    font-weight: 700;
    font-size: 15px;
    letter-spacing: -0.04em;
    box-shadow: 0 2px 8px rgba(0, 113, 227, 0.28);
  }}
  .brand-title {{
    font-size: 1.05rem;
    font-weight: 650;
    letter-spacing: -0.02em;
  }}
  .brand-sub {{
    font-size: 0.74rem;
    color: var(--muted);
    margin-top: -1px;
  }}

  /* Apple segmented control */
  .segmented {{
    display: inline-flex;
    background: var(--surface-pill);
    padding: 3px;
    border-radius: 10px;
    gap: 2px;
  }}
  .seg-btn {{
    border: none;
    background: transparent;
    color: var(--text-2);
    font: inherit;
    font-size: 0.82rem;
    font-weight: 550;
    padding: 6px 14px;
    border-radius: 7.5px;
    cursor: pointer;
    transition: all 0.18s ease;
  }}
  .seg-btn.active {{
    background: var(--surface);
    color: var(--text);
    box-shadow: 0 1px 4px rgba(0, 0, 0, 0.10);
  }}
  .seg-btn:hover:not(.active) {{ color: var(--text); }}

  .top-actions {{
    display: flex;
    align-items: center;
    gap: 10px;
  }}

  .btn {{
    border: 1px solid var(--border);
    background: var(--surface);
    color: var(--text);
    font: inherit;
    font-size: 0.81rem;
    font-weight: 550;
    padding: 7px 14px;
    border-radius: 999px;
    cursor: pointer;
    display: inline-flex;
    align-items: center;
    gap: 6px;
    transition: all 0.16s ease;
    text-decoration: none;
  }}
  .btn:hover {{ border-color: var(--border-strong); transform: translateY(-0.5px); }}
  .btn-primary {{
    background: var(--blue);
    border-color: var(--blue);
    color: #fff;
  }}
  .btn-primary:hover {{ filter: brightness(1.06); border-color: var(--blue); }}
  .btn-sm {{ padding: 5px 11px; font-size: 0.76rem; }}

  /* Main Container */
  .container {{
    max-width: 1440px;
    margin: 0 auto;
    padding: 22px 28px 48px;
  }}

  /* KPI Strip */
  .kpi-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(185px, 1fr));
    gap: 14px;
    margin-bottom: 22px;
  }}
  .kpi {{
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 16px;
    padding: 15px 18px;
    box-shadow: var(--shadow-sm);
  }}
  .kpi-label {{
    font-size: 0.72rem;
    font-weight: 600;
    color: var(--muted);
    letter-spacing: 0.02em;
    text-transform: uppercase;
  }}
  .kpi-val {{
    font-size: 1.48rem;
    font-weight: 700;
    letter-spacing: -0.025em;
    margin-top: 3px;
  }}
  .kpi-sub {{
    font-size: 0.75rem;
    color: var(--muted);
    margin-top: 2px;
  }}

  /* Views */
  .view {{ display: none; }}
  .view.active {{ display: block; animation: fadeIn 0.2s ease; }}
  @keyframes fadeIn {{ from {{ opacity: 0; transform: translateY(4px); }} to {{ opacity: 1; transform: translateY(0); }} }}

  /* Split Network Workspace */
  .workspace {{
    display: grid;
    grid-template-columns: minmax(0, 1.38fr) minmax(380px, 1fr);
    gap: 18px;
    align-items: start;
  }}
  @media (max-width: 1120px) {{ .workspace {{ grid-template-columns: 1fr; }} }}

  .card {{
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 18px;
    box-shadow: var(--shadow-md);
    overflow: hidden;
  }}
  .card-header {{
    padding: 15px 18px;
    border-bottom: 1px solid var(--border);
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 12px;
    flex-wrap: wrap;
  }}
  .card-title {{
    font-size: 0.95rem;
    font-weight: 650;
    letter-spacing: -0.015em;
  }}
  .card-body {{ padding: 18px; }}

  /* Graph Stage */
  .stage-wrap {{
    position: relative;
    background: var(--canvas-bg);
    height: 575px;
    overflow: hidden;
    user-select: none;
  }}
  #net-svg {{
    width: 100%;
    height: 100%;
    display: block;
    cursor: grab;
  }}
  #net-svg.panning {{ cursor: grabbing; }}

  .hud-top {{
    position: absolute;
    top: 14px;
    left: 14px;
    right: 14px;
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 10px;
    pointer-events: none;
    flex-wrap: wrap;
  }}
  .hud-group {{
    pointer-events: auto;
    display: inline-flex;
    align-items: center;
    gap: 6px;
    background: var(--surface-glass);
    backdrop-filter: blur(16px) saturate(180%);
    -webkit-backdrop-filter: blur(16px) saturate(180%);
    border: 1px solid var(--border);
    border-radius: 12px;
    padding: 5px 8px;
    box-shadow: var(--shadow-sm);
  }}
  .hud-input {{
    border: none;
    background: transparent;
    color: var(--text);
    font: inherit;
    font-size: 0.80rem;
    outline: none;
    width: 155px;
    padding: 3px 6px;
  }}
  .hud-select {{
    border: none;
    background: transparent;
    color: var(--text);
    font: inherit;
    font-size: 0.78rem;
    font-weight: 550;
    outline: none;
    cursor: pointer;
    padding: 3px 4px;
  }}
  .hud-icon-btn {{
    width: 28px;
    height: 28px;
    border-radius: 8px;
    border: none;
    background: transparent;
    color: var(--text);
    font-size: 0.92rem;
    font-weight: 600;
    cursor: pointer;
    display: grid;
    place-items: center;
  }}
  .hud-icon-btn:hover {{ background: var(--surface-pill); }}

  .stage-footer {{
    padding: 12px 18px;
    border-top: 1px solid var(--border);
    background: var(--surface-2);
  }}
  .legend {{
    display: flex;
    align-items: center;
    gap: 16px;
    flex-wrap: wrap;
    font-size: 0.75rem;
    color: var(--text-2);
  }}
  .dot {{
    width: 9px;
    height: 9px;
    border-radius: 50%;
    display: inline-block;
    margin-right: 5px;
    vertical-align: middle;
  }}

  .cycle-strip {{
    margin-top: 10px;
    display: flex;
    align-items: center;
    gap: 7px;
    overflow-x: auto;
    padding-bottom: 2px;
  }}
  .cycle-pill {{
    flex: 0 0 auto;
    border: 1px solid var(--border);
    background: var(--surface);
    color: var(--text-2);
    font: inherit;
    font-size: 0.73rem;
    font-weight: 550;
    padding: 4px 10px;
    border-radius: 999px;
    cursor: pointer;
    transition: all 0.16s ease;
  }}
  .cycle-pill:hover {{ border-color: var(--purple-bright); color: var(--purple); }}
  .cycle-pill.active {{
    background: var(--purple-soft);
    border-color: var(--purple-bright);
    color: var(--purple);
  }}

  /* Molecular Diff Viewer inside Inspector */
  .mol-diff-grid {{
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 10px;
    margin-bottom: 14px;
  }}
  .mol-box {{
    background: var(--surface-2);
    border: 1px solid var(--border);
    border-radius: 14px;
    padding: 10px;
    position: relative;
  }}
  .mol-box-head {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    margin-bottom: 4px;
    font-size: 0.76rem;
    font-weight: 600;
  }}
  .mol-svg {{
    width: 100%;
    height: 175px;
    display: block;
  }}

  .pill {{
    display: inline-flex;
    align-items: center;
    gap: 4px;
    padding: 3px 9px;
    border-radius: 999px;
    font-size: 0.73rem;
    font-weight: 600;
  }}
  .pill-green {{ background: var(--green-soft); color: var(--green); }}
  .pill-orange {{ background: var(--orange-soft); color: var(--orange); }}
  .pill-red {{ background: var(--red-soft); color: var(--red); }}
  .pill-blue {{ background: var(--blue-soft); color: var(--blue); }}
  .pill-purple {{ background: var(--purple-soft); color: var(--purple); }}

  .stat-grid {{
    display: grid;
    grid-template-columns: repeat(2, 1fr);
    gap: 8px;
    margin-bottom: 14px;
  }}
  .stat-cell {{
    background: var(--surface-2);
    border: 1px solid var(--border);
    border-radius: 11px;
    padding: 8px 11px;
  }}
  .stat-cell .k {{ font-size: 0.70rem; color: var(--muted); font-weight: 550; }}
  .stat-cell .v {{ font-size: 0.90rem; font-weight: 650; margin-top: 1px; }}

  .code-block {{
    position: relative;
    background: var(--code-bg);
    color: var(--code-text);
    border-radius: 12px;
    padding: 13px 15px;
    font-size: 0.76rem;
    line-height: 1.55;
    overflow-x: auto;
    border: 1px solid rgba(255, 255, 255, 0.08);
  }}
  .copy-btn {{
    position: absolute;
    top: 9px;
    right: 9px;
    border: 1px solid rgba(255, 255, 255, 0.16);
    background: rgba(255, 255, 255, 0.10);
    color: #fff;
    font: inherit;
    font-size: 0.71rem;
    font-weight: 600;
    padding: 4px 10px;
    border-radius: 7px;
    cursor: pointer;
    backdrop-filter: blur(8px);
  }}
  .copy-btn:hover {{ background: rgba(255, 255, 255, 0.20); }}

  /* Table */
  .table-wrap {{ overflow-x: auto; max-height: 540px; overflow-y: auto; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.83rem; }}
  th {{
    text-align: left;
    padding: 11px 14px;
    font-size: 0.72rem;
    font-weight: 650;
    color: var(--muted);
    text-transform: uppercase;
    letter-spacing: 0.03em;
    border-bottom: 1px solid var(--border);
    position: sticky;
    top: 0;
    background: var(--surface);
    cursor: pointer;
    user-select: none;
  }}
  td {{ padding: 11px 14px; border-bottom: 1px solid var(--border); }}
  tr.edge-row {{ transition: background 0.12s ease; cursor: pointer; }}
  tr.edge-row:hover {{ background: var(--blue-soft); }}

  /* RustFEP Pipeline View */
  .pipeline-hero {{
    background: linear-gradient(135deg, rgba(0, 113, 227, 0.08) 0%, rgba(175, 82, 222, 0.08) 100%);
    border: 1px solid var(--border);
    border-radius: 18px;
    padding: 22px 24px;
    margin-bottom: 18px;
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 16px;
  }}
  .stepper {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(260px, 1fr));
    gap: 14px;
    margin-bottom: 18px;
  }}
  .step-card {{
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 16px;
    padding: 16px 18px;
    box-shadow: var(--shadow-sm);
  }}
  .step-num {{
    width: 24px;
    height: 24px;
    border-radius: 50%;
    background: var(--blue);
    color: #fff;
    font-size: 0.76rem;
    font-weight: 700;
    display: inline-grid;
    place-items: center;
    margin-right: 8px;
  }}
  .step-title {{ font-size: 0.92rem; font-weight: 650; display: flex; align-items: center; margin-bottom: 6px; }}
  .step-desc {{ font-size: 0.80rem; color: var(--text-2); margin-bottom: 10px; }}

  /* Edge flow animation for highlighted cycle */
  @keyframes dashFlow {{ to {{ stroke-dashoffset: -28; }} }}
  .cycle-edge-anim {{ stroke-dasharray: 8 6; animation: dashFlow 0.9s linear infinite; }}
</style>
</head>
<body>

<header class="topbar">
  <div class="brand">
    <div class="brand-icon">AM</div>
    <div>
      <div class="brand-title">RustAtomMap</div>
      <div class="brand-sub">3D-Aware McSplit Studio &middot; Built for RustFEP</div>
    </div>
  </div>

  <nav class="segmented" role="tablist" aria-label="Workspace views">
    <button class="seg-btn active" data-view="network" onclick="switchView('network')">Network Explorer</button>
    <button class="seg-btn" data-view="table" onclick="switchView('table')">Edges &amp; Cycles</button>
    <button class="seg-btn" data-view="rustfep" onclick="switchView('rustfep')">Feed into RustFEP</button>
  </nav>

  <div class="top-actions">
    <div class="segmented" aria-label="Appearance">
      <button class="seg-btn active" id="theme-light" onclick="setTheme('light')">Light</button>
      <button class="seg-btn" id="theme-dark" onclick="setTheme('dark')">Dark</button>
    </div>
    <button class="btn btn-primary" onclick="downloadRustFepEdgesJson()">Export RustFEP JSON</button>
  </div>
</header>

<main class="container">
  <!-- Apple-clean KPI strip -->
  <section class="kpi-grid">
    <div class="kpi">
      <div class="kpi-label">Congeneric Series</div>
      <div class="kpi-val num">{n_lig} <span style="font-size:0.88rem;font-weight:500;color:var(--muted);">ligands</span></div>
      <div class="kpi-sub num">{n_pairs} all-pairs 3D MCS evaluated</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Perturbation Graph</div>
      <div class="kpi-val num">{n_edges} <span style="font-size:0.88rem;font-weight:500;color:var(--muted);">edges</span></div>
      <div class="kpi-sub num">{n_cycles} closed cycles &middot; {bridges} bridges &middot; {strategy:?}</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">A-Optimal Precision</div>
      <div class="kpi-val num">{rms_sig:.3} <span style="font-size:0.82rem;font-weight:500;color:var(--muted);">kcal/mol</span></div>
      <div class="kpi-sub num">RMS ligand &sigma; &middot; max {max_sig:.3} kcal/mol</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Core Similarity</div>
      <div class="kpi-val num">{mean_sim:.3}</div>
      <div class="kpi-sub num">Min {min_sim:.3} &middot; avg {mean_dum:.1} heavy dummies</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">3D Safety Guards</div>
      <div class="kpi-val num">{rmsd:.3} <span style="font-size:0.85rem;font-weight:500;color:var(--muted);">&Aring;</span></div>
      <div class="kpi-sub num">{rbreaks} ring breaks &middot; {chiral} chiral flips &middot; {qchg} &Delta;Q</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Solve Time</div>
      <div class="kpi-val num">{total_ms:.2} <span style="font-size:0.85rem;font-weight:500;color:var(--muted);">ms</span></div>
      <div class="kpi-sub num">MCS {mcs_ms:.2} ms + Graph {net_ms:.2} ms</div>
    </div>
  </section>

  <!-- VIEW 1: NETWORK EXPLORER -->
  <section id="view-network" class="view active">
    <div class="workspace">
      <div class="card">
        <div class="card-header">
          <div>
            <div class="card-title">Interactive Perturbation Network</div>
            <div style="font-size:0.75rem;color:var(--muted);">Drag nodes &middot; Scroll to zoom &middot; Click any edge for 2D core/dummy diff &amp; RustFEP commands</div>
          </div>
          <span class="pill pill-blue num">deg {min_deg}–{max_deg} &middot; diam {diam}</span>
        </div>

        <div class="stage-wrap" id="stage-wrap">
          <div class="hud-top">
            <div class="hud-group">
              <input id="node-search" class="hud-input" type="search" placeholder="Find ligand…" oninput="renderGraph()" />
              <select id="edge-label-mode" class="hud-select" onchange="renderGraph()">
                <option value="sim">Labels: Similarity</option>
                <option value="dum">Labels: Dummies</option>
                <option value="sig">Labels: Pred. σ</option>
                <option value="win">Labels: λ-Windows</option>
                <option value="none">Labels: Off</option>
              </select>
            </div>
            <div class="hud-group">
              <button class="hud-icon-btn" title="Zoom out" onclick="zoomBy(0.84)">&minus;</button>
              <button class="hud-icon-btn" title="Fit view" onclick="resetView()" style="width:auto;padding:0 8px;font-size:0.75rem;">Fit</button>
              <button class="hud-icon-btn" title="Zoom in" onclick="zoomBy(1.18)">+</button>
            </div>
          </div>
          <svg id="net-svg" viewBox="0 0 920 580"></svg>
        </div>

        <div class="stage-footer">
          <div class="legend">
            <span><i class="dot" style="background:var(--green-bright)"></i>High (&ge; 0.70)</span>
            <span><i class="dot" style="background:var(--orange-bright)"></i>Moderate (0.45–0.70)</span>
            <span><i class="dot" style="background:var(--red-bright)"></i>Hard (&lt; 0.45)</span>
            <span><i class="dot" style="background:var(--purple-bright)"></i>Selected Cycle</span>
            <span style="color:var(--muted);">Solid = MST &middot; Dashed = Cycle Closure</span>
          </div>
          <div class="cycle-strip" id="cycle-strip"></div>
        </div>
      </div>

      <!-- Inspector Sheet -->
      <aside class="card" id="inspector-card">
        <div class="card-header">
          <div class="card-title" id="insp-title">Edge Mapping Inspector</div>
          <div id="insp-badges" style="display:flex;gap:6px;flex-wrap:wrap;"></div>
        </div>
        <div class="card-body" id="inspector-body"></div>
      </aside>
    </div>
  </section>

  <!-- VIEW 2: EDGES & CYCLES TABLE -->
  <section id="view-table" class="view">
    <div class="card" style="margin-bottom:18px;">
      <div class="card-header">
        <div>
          <div class="card-title">Planned Perturbation Edges ({n_edges})</div>
          <div style="font-size:0.75rem;color:var(--muted);">Click any edge to inspect its 2D core/dummy atom mapping on the graph</div>
        </div>
        <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
          <input id="table-filter" class="btn btn-sm" style="width:200px;cursor:text;" placeholder="Filter ligands or role…" oninput="renderTable()" />
          <button class="btn btn-sm" onclick="downloadRustFepEdgesCsv()">Download CSV</button>
        </div>
      </div>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th onclick="sortEdges('ligand_a')">Ligand A</th>
              <th onclick="sortEdges('ligand_b')">Ligand B</th>
              <th onclick="sortEdges('role')">Role</th>
              <th onclick="sortEdges('similarity')">Similarity</th>
              <th onclick="sortEdges('sigma')">Pred. &sigma; (kcal/mol)</th>
              <th onclick="sortEdges('core')">Core (Heavy + H)</th>
              <th onclick="sortEdges('dummies')">Heavy Dummies</th>
              <th onclick="sortEdges('rmsd')">3D RMSD (&Aring;)</th>
              <th onclick="sortEdges('windows')">Rec. &lambda;-Win</th>
            </tr>
          </thead>
          <tbody id="edge-tbody"></tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-header">
        <div class="card-title">Fundamental Thermodynamic Cycle Basis ({n_cycles} Closed Loops)</div>
        <span style="font-size:0.75rem;color:var(--muted);">Click any cycle to highlight it interactively on the perturbation network</span>
      </div>
      <div class="card-body" id="cycles-grid" style="display:flex;flex-wrap:wrap;gap:8px;"></div>
    </div>
  </section>

  <!-- VIEW 3: FEED INTO RUSTFEP -->
  <section id="view-rustfep" class="view">
    <div class="pipeline-hero">
      <div>
        <div style="display:flex;align-items:center;gap:8px;margin-bottom:4px;">
          <span class="pill pill-blue">Direct RustFEP Integration</span>
          <span class="pill pill-green">Zero Python/RDKit Bottleneck</span>
        </div>
        <h2 style="font-size:1.30rem;font-weight:700;letter-spacing:-0.02em;">Feed This Network Directly Into RustFEP</h2>
        <p style="font-size:0.86rem;color:var(--text-2);max-width:740px;margin-top:4px;">
          RustAtomMap emits exact 1-based PMX <span class="mono">pairs1.dat</span> mappings (replacing slow <span class="mono">pmx atomMapping</span>) and
          schema-matched <span class="mono">rustfep_edges.json</span> manifests consumed directly by
          <a href="https://github.com/pritampanda15/RustFEP" target="_blank" style="color:var(--blue);font-weight:600;text-decoration:none;">RustFEP</a>&rsquo;s
          <span class="mono">split-itp</span>, closed-loop <span class="mono">run</span>, and Weighted MLE <span class="mono">network</span> solver.
        </p>
      </div>
      <div style="display:flex;gap:8px;flex-wrap:wrap;">
        <button class="btn btn-primary" onclick="downloadRustFepEdgesJson()">Download rustfep_edges.json</button>
        <button class="btn" onclick="downloadRustFepEdgesCsv()">Download CSV</button>
        <button class="btn" onclick="downloadDot()">Download .dot</button>
      </div>
    </div>

    <div class="card" style="margin-bottom:18px;">
      <div class="card-header">
        <div class="card-title">Interactive Edge Command Generator</div>
        <div style="display:flex;align-items:center;gap:8px;">
          <span style="font-size:0.78rem;color:var(--muted);">Target Edge:</span>
          <select id="rustfep-edge-select" class="btn btn-sm" onchange="selectEdgeFromPipeline(this.value)"></select>
        </div>
      </div>
      <div class="card-body">
        <div class="stepper" id="rustfep-stepper"></div>
        <div style="margin-top:6px;">
          <div style="font-size:0.82rem;font-weight:650;margin-bottom:8px;">Drop-In <span class="mono">rustfep_edges.json</span> Preview (Compatible with <span class="mono">rustfep network</span>)</div>
          <div class="code-block mono" id="rustfep-json-preview"></div>
        </div>
      </div>
    </div>
  </section>
</main>

<script>
const NET = {data_json};

// Application state
const state = {{
  selectedEdge: 0,
  selectedNode: null,
  selectedCycle: null,
  zoom: 1.0,
  panX: 0,
  panY: 0,
  nodePos: NET.ligands.map(l => [l.layout_xy[0] * 780 + 70, l.layout_xy[1] * 450 + 75]),
  sortKey: 'similarity',
  sortAsc: false,
}};

const svg = document.getElementById('net-svg');
const NS = 'http://www.w3.org/2000/svg';

function switchView(name) {{
  document.querySelectorAll('.view').forEach(v => v.classList.remove('active'));
  document.getElementById('view-' + name).classList.add('active');
  document.querySelectorAll('nav .seg-btn').forEach(b => b.classList.toggle('active', b.dataset.view === name));
}}

function setTheme(theme) {{
  document.documentElement.setAttribute('data-theme', theme);
  document.getElementById('theme-light').classList.toggle('active', theme === 'light');
  document.getElementById('theme-dark').classList.toggle('active', theme === 'dark');
  renderGraph();
  if (state.selectedEdge !== null) renderEdgeInspector(state.selectedEdge);
}}

function simColor(s) {{
  if (s >= 0.70) return 'var(--green-bright)';
  if (s >= 0.45) return 'var(--orange-bright)';
  return 'var(--red-bright)';
}}
function simPill(s) {{
  if (s >= 0.70) return 'pill pill-green';
  if (s >= 0.45) return 'pill pill-orange';
  return 'pill pill-red';
}}

function zoomBy(factor) {{
  state.zoom = Math.max(0.45, Math.min(3.0, state.zoom * factor));
  renderGraph();
}}
function resetView() {{
  state.zoom = 1.0; state.panX = 0; state.panY = 0;
  state.nodePos = NET.ligands.map(l => [l.layout_xy[0] * 780 + 70, l.layout_xy[1] * 450 + 75]);
  renderGraph();
}}

// Check if edge belongs to currently highlighted cycle
function edgeInCycle(edge, cycleIdx) {{
  if (cycleIdx === null || !NET.cycles[cycleIdx]) return false;
  const cyc = NET.cycles[cycleIdx];
  for (let i = 0; i < cyc.length; i++) {{
    const a = cyc[i], b = cyc[(i + 1) % cyc.length];
    if ((edge.ligand_a === a && edge.ligand_b === b) || (edge.ligand_a === b && edge.ligand_b === a)) {{
      return true;
    }}
  }}
  return false;
}}

function renderGraph() {{
  svg.innerHTML = '';
  const query = (document.getElementById('node-search').value || '').trim().toLowerCase();
  const lblMode = document.getElementById('edge-label-mode').value;

  const root = document.createElementNS(NS, 'g');
  root.setAttribute('transform', `translate(${{state.panX + 460 * (1 - state.zoom)}}, ${{state.panY + 290 * (1 - state.zoom)}}) scale(${{state.zoom}})`);
  svg.appendChild(root);

  const cycleNodes = state.selectedCycle !== null ? new Set(NET.cycles[state.selectedCycle]) : null;

  // Draw edges
  NET.edges.forEach((e, idx) => {{
    const p1 = state.nodePos[e.idx_a], p2 = state.nodePos[e.idx_b];
    const isSel = state.selectedEdge === idx;
    const inCyc = edgeInCycle(e, state.selectedCycle);
    const incNode = state.selectedNode !== null && (e.idx_a === state.selectedNode || e.idx_b === state.selectedNode);
    const dimmed = (cycleNodes && !inCyc) || (state.selectedNode !== null && !incNode);

    const g = document.createElementNS(NS, 'g');
    g.style.cursor = 'pointer';

    // Invisible wide hit target for effortless clicking
    const hit = document.createElementNS(NS, 'line');
    hit.setAttribute('x1', p1[0]); hit.setAttribute('y1', p1[1]);
    hit.setAttribute('x2', p2[0]); hit.setAttribute('y2', p2[1]);
    hit.setAttribute('stroke', 'transparent');
    hit.setAttribute('stroke-width', '14');
    g.appendChild(hit);

    // Selection halo
    if (isSel) {{
      const halo = document.createElementNS(NS, 'line');
      halo.setAttribute('x1', p1[0]); halo.setAttribute('y1', p1[1]);
      halo.setAttribute('x2', p2[0]); halo.setAttribute('y2', p2[1]);
      halo.setAttribute('stroke', 'var(--blue)');
      halo.setAttribute('stroke-width', '8');
      halo.setAttribute('stroke-opacity', '0.24');
      halo.setAttribute('stroke-linecap', 'round');
      g.appendChild(halo);
    }}

    const line = document.createElementNS(NS, 'line');
    line.setAttribute('x1', p1[0]); line.setAttribute('y1', p1[1]);
    line.setAttribute('x2', p2[0]); line.setAttribute('y2', p2[1]);
    line.setAttribute('stroke', inCyc ? 'var(--purple-bright)' : (isSel ? 'var(--blue)' : simColor(e.score.similarity)));
    line.setAttribute('stroke-width', isSel || inCyc ? '3.4' : (1.7 + 2.0 * e.score.similarity).toFixed(2));
    line.setAttribute('stroke-opacity', dimmed ? '0.16' : '0.88');
    line.setAttribute('stroke-linecap', 'round');
    if (inCyc) {{
      line.setAttribute('class', 'cycle-edge-anim');
    }} else if (e.role !== 'mst' && e.role !== 'radial_spoke') {{
      line.setAttribute('stroke-dasharray', '5 4');
    }}
    g.appendChild(line);

    if (lblMode !== 'none' && !dimmed) {{
      const mx = (p1[0] + p2[0]) / 2, my = (p1[1] + p2[1]) / 2;
      const txt = lblMode === 'sim' ? e.score.similarity.toFixed(2)
        : lblMode === 'dum' ? `${{e.score.total_heavy_dummies}}d`
        : lblMode === 'sig' ? `σ${{e.score.predicted_sigma_kcal.toFixed(2)}}`
        : `${{e.score.recommended_windows}}w`;

      const pillBg = document.createElementNS(NS, 'rect');
      const w = txt.length * 6.2 + 10;
      pillBg.setAttribute('x', mx - w / 2); pillBg.setAttribute('y', my - 9);
      pillBg.setAttribute('width', w); pillBg.setAttribute('height', 16);
      pillBg.setAttribute('rx', 8);
      pillBg.setAttribute('fill', 'var(--surface)');
      pillBg.setAttribute('stroke', isSel ? 'var(--blue)' : 'var(--border)');
      pillBg.setAttribute('stroke-width', '1');
      g.appendChild(pillBg);

      const t = document.createElementNS(NS, 'text');
      t.setAttribute('x', mx); t.setAttribute('y', my + 2.5);
      t.setAttribute('text-anchor', 'middle');
      t.setAttribute('fill', isSel ? 'var(--blue)' : 'var(--text-2)');
      t.setAttribute('font-size', '9.5');
      t.setAttribute('font-weight', '600');
      t.textContent = txt;
      g.appendChild(t);
    }}

    g.addEventListener('click', (ev) => {{
      ev.stopPropagation();
      state.selectedEdge = idx;
      state.selectedNode = null;
      renderGraph();
      renderEdgeInspector(idx);
      syncPipelineSelect(idx);
    }});
    root.appendChild(g);
  }});

  // Draw ligand nodes
  NET.ligands.forEach((l, i) => {{
    const [x, y] = state.nodePos[i];
    const matchesSearch = query && l.name.toLowerCase().includes(query);
    const inCyc = cycleNodes ? cycleNodes.has(l.name) : false;
    const isSelNode = state.selectedNode === i;
    const selEdge = state.selectedEdge !== null ? NET.edges[state.selectedEdge] : null;
    const onSelEdge = selEdge && (selEdge.idx_a === i || selEdge.idx_b === i);
    const dimmed = (cycleNodes && !inCyc) || (query && !matchesSearch);

    const r = Math.min(26, 17 + l.degree * 1.15);
    const g = document.createElementNS(NS, 'g');
    g.style.cursor = 'grab';
    g.setAttribute('opacity', dimmed ? '0.26' : '1');

    if (onSelEdge || isSelNode || matchesSearch || inCyc) {{
      const ring = document.createElementNS(NS, 'circle');
      ring.setAttribute('cx', x); ring.setAttribute('cy', y); ring.setAttribute('r', r + 5);
      ring.setAttribute('fill', inCyc ? 'var(--purple-soft)' : 'var(--blue-soft)');
      g.appendChild(ring);
    }}

    const c = document.createElementNS(NS, 'circle');
    c.setAttribute('cx', x); c.setAttribute('cy', y); c.setAttribute('r', r);
    c.setAttribute('fill', 'var(--node-fill)');
    c.setAttribute('stroke', inCyc ? 'var(--purple-bright)' : (onSelEdge || isSelNode || matchesSearch ? 'var(--blue)' : 'var(--border-strong)'));
    c.setAttribute('stroke-width', onSelEdge || isSelNode || inCyc ? '2.4' : '1.5');
    c.style.filter = 'drop-shadow(0 2px 5px rgba(0,0,0,0.08))';
    g.appendChild(c);

    const lbl = document.createElementNS(NS, 'text');
    lbl.setAttribute('x', x); lbl.setAttribute('y', y + 3.5);
    lbl.setAttribute('text-anchor', 'middle');
    lbl.setAttribute('fill', 'var(--text)');
    lbl.setAttribute('font-size', l.name.length > 7 ? '9.5' : '10.8');
    lbl.setAttribute('font-weight', '650');
    lbl.textContent = l.name;
    g.appendChild(lbl);

    // Node dragging
    g.addEventListener('mousedown', (ev) => {{
      ev.stopPropagation();
      const startX = ev.clientX, startY = ev.clientY;
      const orig = [...state.nodePos[i]];
      let dragged = false;
      const onMove = (me) => {{
        const dx = (me.clientX - startX) / state.zoom;
        const dy = (me.clientY - startY) / state.zoom;
        if (Math.hypot(dx, dy) > 3) dragged = true;
        state.nodePos[i] = [orig[0] + dx, orig[1] + dy];
        renderGraph();
      }};
      const onUp = () => {{
        window.removeEventListener('mousemove', onMove);
        window.removeEventListener('mouseup', onUp);
        if (!dragged) {{
          state.selectedNode = state.selectedNode === i ? null : i;
          renderGraph();
          if (state.selectedNode !== null) renderNodeInspector(i);
          else if (state.selectedEdge !== null) renderEdgeInspector(state.selectedEdge);
        }}
      }};
      window.addEventListener('mousemove', onMove);
      window.addEventListener('mouseup', onUp);
    }});

    root.appendChild(g);
  }});
}}

// Pan & scroll zoom on SVG stage
svg.addEventListener('mousedown', (ev) => {{
  if (ev.target !== svg) return;
  svg.classList.add('panning');
  const sx = ev.clientX, sy = ev.clientY;
  const ox = state.panX, oy = state.panY;
  const onMove = (me) => {{
    state.panX = ox + (me.clientX - sx);
    state.panY = oy + (me.clientY - sy);
    renderGraph();
  }};
  const onUp = () => {{
    svg.classList.remove('panning');
    window.removeEventListener('mousemove', onMove);
    window.removeEventListener('mouseup', onUp);
  }};
  window.addEventListener('mousemove', onMove);
  window.addEventListener('mouseup', onUp);
}});
svg.addEventListener('wheel', (ev) => {{
  ev.preventDefault();
  zoomBy(ev.deltaY < 0 ? 1.10 : 0.90);
}}, {{ passive: false }});

// Side-by-side 2D PCA molecular diff SVG renderer
function buildMolDiffSvg(lig, mappedSet, partnerMap, transmutedSet, side) {{
  const st = lig.structure_2d;
  if (!st || !st.atoms.length) return '<div style="padding:20px;color:var(--muted);font-size:0.75rem;">No 2D preview</div>';
  const posByIdx = new Map();
  const elemByIdx = new Map();
  const W = 220, H = 175;
  st.atoms.forEach(a => {{
    posByIdx.set(a.idx, [a.xy[0] * (W - 24) + 12, a.xy[1] * (H - 20) + 10]);
    elemByIdx.set(a.idx, a.elem);
  }});

  const dummyColor = side === 'A' ? 'var(--red-bright)' : 'var(--orange-bright)';
  let parts = [];

  // Bonds first
  st.bonds.forEach(b => {{
    const p1 = posByIdx.get(b.u), p2 = posByIdx.get(b.v);
    if (!p1 || !p2) return;
    const bothCore = mappedSet.has(b.u) && mappedSet.has(b.v);
    const col = bothCore ? 'var(--green-bright)' : dummyColor;
    const sw = bothCore ? (b.order === 2 ? 3.2 : 2.5) : 2.0;
    const op = bothCore ? '0.92' : '0.82';
    const dash = b.order === 4 ? '4 2.5' : (!bothCore ? '3 2' : '');
    parts.push(`<line x1="${{p1[0].toFixed(1)}}" y1="${{p1[1].toFixed(1)}}" x2="${{p2[0].toFixed(1)}}" y2="${{p2[1].toFixed(1)}}" stroke="${{col}}" stroke-width="${{sw}}" stroke-opacity="${{op}}" stroke-linecap="round" ${{dash ? `stroke-dasharray="${{dash}}"` : ''}} />`);
  }});

  // Heavy atoms
  st.atoms.forEach(a => {{
    const [x, y] = posByIdx.get(a.idx);
    const isCore = mappedSet.has(a.idx);
    const isTrans = transmutedSet.has(a.idx);
    const fill = isTrans ? 'var(--blue)' : (isCore ? 'var(--green)' : dummyColor);
    const r = a.elem === 'C' ? (isCore ? 3.6 : 4.2) : 6.6;
    const partner = partnerMap.get(a.idx);
    const tip = isCore
      ? `${{a.elem}}${{a.idx + 1}} (mapped &harr; atom #${{partner + 1}}${{isTrans ? ', element swap' : ''}})`
      : `${{a.elem}}${{a.idx + 1}} (${{side === 'A' ? 'vanishing dummy' : 'appearing dummy'}})`;

    if (isTrans) {{
      parts.push(`<circle cx="${{x.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="9.5" fill="var(--blue-soft)" />`);
    }}
    parts.push(`<g><title>${{tip}}</title><circle cx="${{x.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="${{r}}" fill="${{fill}}" stroke="var(--surface)" stroke-width="1.2" />`);
    if (a.elem !== 'C') {{
      parts.push(`<text x="${{x.toFixed(1)}}" y="${{(y + 2.6).toFixed(1)}}" text-anchor="middle" fill="#fff" font-size="7.2" font-weight="700">${{a.elem}}</text>`);
    }}
    parts.push('</g>');
  }});

  return `<svg class="mol-svg" viewBox="0 0 ${{W}} ${{H}}">${{parts.join('')}}</svg>`;
}}

function renderEdgeInspector(idx) {{
  const e = NET.edges[idx];
  const m = e.mapping;
  const s = e.score;
  const ligA = NET.ligands[e.idx_a];
  const ligB = NET.ligands[e.idx_b];

  document.getElementById('insp-title').innerHTML = `${{e.ligand_a}} &rarr; ${{e.ligand_b}}`;
  document.getElementById('insp-badges').innerHTML = `
    <span class="${{simPill(s.similarity)}} num">S = ${{s.similarity.toFixed(3)}}</span>
    <span class="pill pill-blue">${{e.role}}</span>
  `;

  const mappedA = new Set(), mappedB = new Set();
  const mapA2B = new Map(), mapB2A = new Map();
  const elemA = new Map(ligA.structure_2d.atoms.map(a => [a.idx, a.elem]));
  const elemB = new Map(ligB.structure_2d.atoms.map(a => [a.idx, a.elem]));
  const transA = new Set(), transB = new Set();

  m.heavy_pairs.forEach(([a, b]) => {{
    mappedA.add(a); mappedB.add(b);
    mapA2B.set(a, b); mapB2A.set(b, a);
    if (elemA.get(a) !== elemB.get(b)) {{ transA.add(a); transB.add(b); }}
  }});

  const svgA = buildMolDiffSvg(ligA, mappedA, mapA2B, transA, 'A');
  const svgB = buildMolDiffSvg(ligB, mappedB, mapB2A, transB, 'B');
  const pmxPreview = m.pairs.slice(0, 14).map(p => `${{p[0] + 1}} ${{p[1] + 1}}`).join('\n')
    + (m.pairs.length > 14 ? `\n… (+${{m.pairs.length - 14}} more mapped atoms)` : '');

  document.getElementById('inspector-body').innerHTML = `
    <div class="mol-diff-grid">
      <div class="mol-box">
        <div class="mol-box-head">
          <span>${{e.ligand_a}}</span>
          <span style="color:var(--red);font-size:0.70rem;">&minus;${{m.n_heavy_dummy_a}} dummy</span>
        </div>
        ${{svgA}}
      </div>
      <div class="mol-box">
        <div class="mol-box-head">
          <span>${{e.ligand_b}}</span>
          <span style="color:var(--orange);font-size:0.70rem;">+${{m.n_heavy_dummy_b}} dummy</span>
        </div>
        ${{svgB}}
      </div>
    </div>

    <div style="display:flex;gap:12px;flex-wrap:wrap;font-size:0.72rem;color:var(--muted);margin-bottom:12px;">
      <span><i class="dot" style="background:var(--green-bright)"></i>MCS Core (${{m.n_heavy_mapped}})</span>
      <span><i class="dot" style="background:var(--blue)"></i>Element Swap (${{m.n_element_changes}})</span>
      <span><i class="dot" style="background:var(--red-bright)"></i>Vanishing A</span>
      <span><i class="dot" style="background:var(--orange-bright)"></i>Appearing B</span>
    </div>

    <div class="stat-grid">
      <div class="stat-cell"><div class="k">Predicted Edge &sigma;</div><div class="v num">${{s.predicted_sigma_kcal.toFixed(3)}} kcal/mol</div></div>
      <div class="stat-cell"><div class="k">Recommended &lambda;-Windows</div><div class="v num">${{s.recommended_windows}} windows</div></div>
      <div class="stat-cell"><div class="k">Mapped Atoms</div><div class="v num">${{m.n_heavy_mapped}} heavy + ${{m.n_hydrogen_mapped}} H</div></div>
      <div class="stat-cell"><div class="k">3D Core RMSD</div><div class="v num">${{m.heavy_rmsd_3d.toFixed(3)}} &Aring; <span style="font-weight:400;color:var(--muted);">(max ${{m.max_heavy_dist_3d.toFixed(2)}})</span></div></div>
      <div class="stat-cell"><div class="k">Safety Checks</div><div class="v num" style="color:var(--green);">${{m.n_ring_breaks}} ring breaks &middot; ${{m.n_chiral_inversions}} flips</div></div>
      <div class="stat-cell"><div class="k">McSplit Search</div><div class="v num">${{m.search_nodes}} nodes (${{m.proven_optimal ? 'exact' : 'capped'}})</div></div>
    </div>

    <div style="display:flex;gap:8px;flex-wrap:wrap;margin-bottom:12px;">
      <button class="btn btn-primary btn-sm" onclick="switchView('rustfep');syncPipelineSelect(${{idx}});">Feed Edge to RustFEP &rarr;</button>
      <button class="btn btn-sm" onclick="downloadPmxPairs(${{idx}})">Download pairs1.dat</button>
    </div>

    <div style="font-size:0.74rem;font-weight:600;color:var(--muted);margin-bottom:6px;">PMX 1-based <span class="mono">pairs1.dat</span> (${{m.pairs.length}} pairs)</div>
    <div class="code-block mono" style="padding:10px 12px;font-size:0.74rem;">${{pmxPreview}}</div>
  `;
}}

function renderNodeInspector(nodeIdx) {{
  const l = NET.ligands[nodeIdx];
  const inc = NET.edges.map((e, idx) => ({{ e, idx }})).filter(x => x.e.idx_a === nodeIdx || x.e.idx_b === nodeIdx);
  document.getElementById('insp-title').textContent = `Ligand: ${{l.name}}`;
  document.getElementById('insp-badges').innerHTML = `
    <span class="pill pill-blue">${{l.formula}}</span>
    <span class="pill pill-green">deg ${{l.degree}}</span>
  `;

  const allCore = new Set(l.structure_2d.atoms.map(a => a.idx));
  const selfSvg = buildMolDiffSvg(l, allCore, new Map(), new Set(), 'A');

  document.getElementById('inspector-body').innerHTML = `
    <div class="mol-box" style="margin-bottom:14px;">
      <div class="mol-box-head"><span>${{l.name}} (3D Principal Plane Projection)</span><span style="color:var(--muted);">Q = ${{l.net_charge >= 0 ? '+' : ''}}${{l.net_charge}}</span></div>
      ${{selfSvg}}
    </div>
    <div class="stat-grid">
      <div class="stat-cell"><div class="k">Predicted MLE &sigma;</div><div class="v num">${{l.predicted_mle_sigma_kcal.toFixed(3)}} kcal/mol</div></div>
      <div class="stat-cell"><div class="k">Atoms / Heavy / Rings</div><div class="v num">${{l.n_atoms}} / ${{l.n_heavy_atoms}} / ${{l.n_rings}}</div></div>
      <div class="stat-cell"><div class="k">Network Degree</div><div class="v num">${{l.degree}} incident edges</div></div>
      <div class="stat-cell"><div class="k">Experimental &Delta;G</div><div class="v num">${{l.exp_dg_kcal !== null ? l.exp_dg_kcal.toFixed(2) + ' kcal/mol' : '—'}}</div></div>
    </div>
    <div style="font-size:0.76rem;font-weight:650;color:var(--muted);margin-bottom:8px;">Incident Perturbation Edges (click to inspect)</div>
    <div style="display:flex;flex-direction:column;gap:6px;">
      ${{inc.map(({{ e, idx }}) => `
        <button class="btn" style="justify-content:space-between;border-radius:11px;" onclick="state.selectedEdge=${{idx}};state.selectedNode=null;renderGraph();renderEdgeInspector(${{idx}});syncPipelineSelect(${{idx}});">
          <span>${{e.ligand_a}} &rarr; ${{e.ligand_b}}</span>
          <span class="${{simPill(e.score.similarity)}} num">S = ${{e.score.similarity.toFixed(2)}}</span>
        </button>
      `).join('')}}
    </div>
  `;
}}

function renderCycles() {{
  const strip = document.getElementById('cycle-strip');
  const grid = document.getElementById('cycles-grid');
  if (!NET.cycles.length) {{
    strip.innerHTML = '<span style="font-size:0.74rem;color:var(--muted);">Spanning tree (no closed cycles)</span>';
    grid.innerHTML = '<span style="font-size:0.84rem;color:var(--muted);">No closed cycles in this network.</span>';
    return;
  }}

  const clearBtn = `<button class="cycle-pill ${{state.selectedCycle === null ? 'active' : ''}}" onclick="selectCycle(null)">All Edges</button>`;
  const pills = NET.cycles.map((c, i) =>
    `<button class="cycle-pill ${{state.selectedCycle === i ? 'active' : ''}}" onclick="selectCycle(${{i}})">Cycle ${{i + 1}} (${{c.length}})</button>`
  ).join('');
  strip.innerHTML = clearBtn + pills;

  grid.innerHTML = NET.cycles.map((c, i) => `
    <button class="cycle-pill ${{state.selectedCycle === i ? 'active' : ''}}" style="padding:7px 13px;font-size:0.78rem;" onclick="selectCycle(${{i}});switchView('network');">
      <strong>C${{i + 1}} (${{c.length}}):</strong> ${{c.join(' &rarr; ')}} &rarr; ${{c[0]}}
    </button>
  `).join('');
}}

function selectCycle(idx) {{
  state.selectedCycle = state.selectedCycle === idx ? null : idx;
  renderCycles();
  renderGraph();
}}

function sortEdges(key) {{
  if (state.sortKey === key) state.sortAsc = !state.sortAsc;
  else {{ state.sortKey = key; state.sortAsc = key === 'ligand_a' || key === 'ligand_b' || key === 'role'; }}
  renderTable();
}}

function renderTable() {{
  const filter = (document.getElementById('table-filter').value || '').trim().toLowerCase();
  const rows = NET.edges.map((e, idx) => ({{ e, idx }})).filter(({{ e }}) =>
    !filter || e.ligand_a.toLowerCase().includes(filter) || e.ligand_b.toLowerCase().includes(filter) || e.role.toLowerCase().includes(filter)
  );
  const valOf = (e, k) => ({{
    ligand_a: e.ligand_a, ligand_b: e.ligand_b, role: e.role,
    similarity: e.score.similarity, sigma: e.score.predicted_sigma_kcal,
    core: e.mapping.n_heavy_mapped, dummies: e.score.total_heavy_dummies,
    rmsd: e.mapping.heavy_rmsd_3d, windows: e.score.recommended_windows,
  }})[k];
  rows.sort((a, b) => {{
    const va = valOf(a.e, state.sortKey), vb = valOf(b.e, state.sortKey);
    const cmp = typeof va === 'string' ? va.localeCompare(vb) : va - vb;
    return state.sortAsc ? cmp : -cmp;
  }});

  document.getElementById('edge-tbody').innerHTML = rows.map(({{ e, idx }}) => `
    <tr class="edge-row" onclick="state.selectedEdge=${{idx}};state.selectedNode=null;switchView('network');renderGraph();renderEdgeInspector(${{idx}});syncPipelineSelect(${{idx}});">
      <td><strong>${{e.ligand_a}}</strong></td>
      <td><strong>${{e.ligand_b}}</strong></td>
      <td><span class="pill pill-blue">${{e.role}}</span></td>
      <td><span class="${{simPill(e.score.similarity)}} num">${{e.score.similarity.toFixed(3)}}</span></td>
      <td class="num">${{e.score.predicted_sigma_kcal.toFixed(3)}}</td>
      <td class="num">${{e.mapping.n_heavy_mapped}} (+${{e.mapping.n_hydrogen_mapped}} H)</td>
      <td class="num">${{e.score.total_heavy_dummies}} (${{e.mapping.n_heavy_dummy_a}}+${{e.mapping.n_heavy_dummy_b}})</td>
      <td class="num">${{e.mapping.heavy_rmsd_3d.toFixed(3)}}</td>
      <td class="num">${{e.score.recommended_windows}}</td>
    </tr>
  `).join('');
}}

// Interactive "Feed into RustFEP" Pipeline Panel
function initPipeline() {{
  const sel = document.getElementById('rustfep-edge-select');
  sel.innerHTML = NET.edges.map((e, i) =>
    `<option value="${{i}}">${{e.ligand_a}} &rarr; ${{e.ligand_b}} (S=${{e.score.similarity.toFixed(2)}}, ${{e.score.recommended_windows}} win)</option>`
  ).join('');
  renderPipelineForEdge(0);
}}

function syncPipelineSelect(idx) {{
  document.getElementById('rustfep-edge-select').value = String(idx);
  renderPipelineForEdge(idx);
}}
function selectEdgeFromPipeline(val) {{
  const idx = parseInt(val, 10) || 0;
  state.selectedEdge = idx;
  renderPipelineForEdge(idx);
  renderEdgeInspector(idx);
  renderGraph();
}}

function renderPipelineForEdge(idx) {{
  const e = NET.edges[idx] || NET.edges[0];
  if (!e) return;
  const edgeDir = `${{e.ligand_a}}__${{e.ligand_b}}`;
  const steps = [
    {{
      n: 1,
      title: 'Generate Campaign & PMX Maps',
      desc: 'Run RustAtomMap once on your aligned SDF/MOL2 series to generate all N(N-1)/2 3D-MCS maps and the A-optimal graph.',
      cmd: `rustatommap network ligands.sdf \\\n  --strategy a-optimal --redundancy 1.5 \\\n  --out-dir campaign --html campaign/report.html`
    }},
    {{
      n: 2,
      title: 'Build Hybrid Topology (No Slow pmx atomMapping)',
      desc: `Feed RustAtomMap's 1-based pairs1.dat for ${{e.ligand_a}} → ${{e.ligand_b}} directly into pmx ligandHybrid.`,
      cmd: `pmx ligandHybrid \\\n  -i1 ${{e.ligand_a}}.pdb -i2 ${{e.ligand_b}}.pdb \\\n  -itp1 ${{e.ligand_a}}.itp -itp2 ${{e.ligand_b}}.itp \\\n  -pairs campaign/pmx_mappings/${{edgeDir}}/pairs1.dat \\\n  -oA mergedA.pdb -oB mergedB.pdb -oitp merged.itp`
    }},
    {{
      n: 3,
      title: 'Split ITP & Launch Closed-Loop RustFEP',
      desc: `Eliminate charged-dummy blowups with rustfep split-itp, then launch adaptive GROMACS FEP (${{e.score.recommended_windows}} recommended λ-windows).`,
      cmd: `rustfep split-itp merged.itp --out-dir edges/${{edgeDir}}/legs\nrustfep run \\\n  --top edges/${{edgeDir}}/topol.top --gro edges/${{edgeDir}}/start.gro \\\n  --workdir edges/${{edgeDir}}/fep_run --mode adaptive \\\n  --pilot-windows ${{e.score.recommended_windows}} --target-overlap 0.15 --target-sigma 0.20`
    }},
    {{
      n: 4,
      title: 'Global Weighted MLE & Cycle Closure',
      desc: 'Populate ddg_kcal & sigma_kcal from rustfep analyze into rustfep_edges.json and solve all thermodynamic cycles.',
      cmd: `rustfep network campaign/rustfep_edges.json \\\n  --cycle-threshold 1.0 \\\n  --json campaign/mle_results.json`
    }},
  ];

  window._pipelineCmds = steps.map(s => s.cmd);
  document.getElementById('rustfep-stepper').innerHTML = steps.map((st, si) => `
    <div class="step-card">
      <div class="step-title"><span class="step-num">${{st.n}}</span>${{st.title}}</div>
      <div class="step-desc">${{st.desc}}</div>
      <div class="code-block mono" style="padding-top:34px;">
        <button class="copy-btn" onclick="copyText(this, window._pipelineCmds[${{si}}])">Copy</button>
        <pre style="margin:0;white-space:pre-wrap;">${{st.cmd}}</pre>
      </div>
    </div>
  `).join('');

  const stubs = NET.edges.slice(0, 6).map(ed => ({{
    ligand_a: ed.ligand_a,
    ligand_b: ed.ligand_b,
    ddg_kcal: 0.0,
    sigma_kcal: Number(ed.score.predicted_sigma_kcal.toFixed(4)),
  }}));
  const jsonText = JSON.stringify(stubs, null, 2) + (NET.edges.length > 6 ? `\n// … +${{NET.edges.length - 6}} additional PerturbationEdge entries` : '');
  document.getElementById('rustfep-json-preview').innerHTML = `
    <button class="copy-btn" onclick="copyRustFepJson(this)">Copy Full JSON</button>
    <pre style="margin:0;">${{jsonText}}</pre>
  `;
}}

function copyText(btn, text) {{
  navigator.clipboard.writeText(text).then(() => {{
    const orig = btn.textContent;
    btn.textContent = 'Copied ✓';
    setTimeout(() => btn.textContent = orig, 1400);
  }});
}}
function copyRustFepJson(btn) {{
  const stubs = NET.edges.map(ed => ({{
    ligand_a: ed.ligand_a, ligand_b: ed.ligand_b, ddg_kcal: 0.0,
    sigma_kcal: Number(ed.score.predicted_sigma_kcal.toFixed(4)),
  }}));
  copyText(btn, JSON.stringify(stubs, null, 2));
}}

function triggerDownload(filename, content, mime) {{
  const blob = new Blob([content], {{ type: mime }});
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url; a.download = filename; a.click();
  setTimeout(() => URL.revokeObjectURL(url), 500);
}}

function downloadRustFepEdgesJson() {{
  const stubs = NET.edges.map(ed => ({{
    ligand_a: ed.ligand_a, ligand_b: ed.ligand_b, ddg_kcal: 0.0,
    sigma_kcal: Number(ed.score.predicted_sigma_kcal.toFixed(4)),
  }}));
  triggerDownload('rustfep_edges.json', JSON.stringify(stubs, null, 2), 'application/json');
}}

function downloadRustFepEdgesCsv() {{
  const hdr = 'ligand_a,ligand_b,ddg_kcal,sigma_kcal,similarity,heavy_mapped,heavy_dummies,heavy_rmsd_3d,recommended_windows,role\n';
  const body = NET.edges.map(e =>
    `${{e.ligand_a}},${{e.ligand_b}},0.0000,${{e.score.predicted_sigma_kcal.toFixed(4)}},${{e.score.similarity.toFixed(4)}},${{e.mapping.n_heavy_mapped}},${{e.score.total_heavy_dummies}},${{e.mapping.heavy_rmsd_3d.toFixed(4)}},${{e.score.recommended_windows}},${{e.role}}`
  ).join('\n');
  triggerDownload('rustfep_edges.csv', hdr + body + '\n', 'text/csv');
}}

function downloadPmxPairs(idx) {{
  const e = NET.edges[idx];
  const txt = e.mapping.pairs.map(p => `${{p[0] + 1}} ${{p[1] + 1}}`).join('\n') + '\n';
  triggerDownload(`${{e.ligand_a}}__${{e.ligand_b}}_pairs1.dat`, txt, 'text/plain');
}}

function downloadDot() {{
  let lines = ['graph RBFE_Perturbation_Network {{', '  layout=neato;', '  overlap=false;'];
  NET.edges.forEach(e => lines.push(`  "${{e.ligand_a}}" -- "${{e.ligand_b}}" [label="S=${{e.score.similarity.toFixed(2)}}"];`));
  lines.push('}}');
  triggerDownload('network.dot', lines.join('\n') + '\n', 'text/vnd.graphviz');
}}

// Initialize
renderCycles();
renderGraph();
renderTable();
initPipeline();
if (NET.edges.length > 0) renderEdgeInspector(0);
</script>
</body>
</html>"##,
        strategy = net.strategy,
        n_lig = m.n_ligands,
        n_pairs = m.n_all_pairs_evaluated,
        n_edges = m.n_edges,
        n_cycles = m.n_fundamental_cycles,
        bridges = m.n_bridge_edges,
        min_deg = m.min_degree,
        max_deg = m.max_degree,
        diam = m.diameter,
        mean_sim = m.mean_similarity,
        min_sim = m.min_similarity,
        mean_dum = m.mean_heavy_dummies,
        rms_sig = m.rms_predicted_ligand_sigma_kcal,
        max_sig = m.max_predicted_ligand_sigma_kcal,
        rmsd = m.mean_heavy_rmsd_3d,
        rbreaks = m.n_ring_breaking_edges,
        chiral = m.n_chiral_inversion_edges,
        qchg = m.n_charge_changing_edges,
        total_ms = m.mcs_elapsed_ms + m.network_elapsed_ms,
        mcs_ms = m.mcs_elapsed_ms,
        net_ms = m.network_elapsed_ms,
        data_json = data_json,
    )
}
