# Copyright 2026 Contributors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Unit and interactive UI verification tests for dashboard HTML generation and DESIGN.md compliance."""

import json
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from xml.etree import ElementTree as ET

_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / "scripts", _root / "skills" / "gtex_databasee_visualize" / "scripts", _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))

import generate_dashboard
import run_pipeline


class TestGenerateDashboard(unittest.TestCase):

    def setUp(self):
        fixtures_dir = _root / "sample_data"
        with open(fixtures_dir / "tnf_gene.json", encoding="utf-8") as f:
            self.gene_data = json.load(f)
        with open(fixtures_dir / "tnf_median_expression.json", encoding="utf-8") as f:
            self.expr_data = json.load(f)
        with open(fixtures_dir / "tnf_eqtls.json", encoding="utf-8") as f:
            self.eqtl_data = json.load(f)
        self.ontology = generate_dashboard.load_ontology()
        self.payload = generate_dashboard.assemble_dashboard_payload(
            self.gene_data, self.expr_data, eqtl_data=self.eqtl_data, ontology=self.ontology
        )
        self.html = generate_dashboard.generate_dashboard_html(self.payload)

    def test_dashboard_payload_and_html(self):
        self.assertEqual(self.payload["metadata"]["gene_symbol"], "TNF")
        self.assertEqual(self.payload["metrics"]["total_tissues"], 54)
        self.assertEqual(self.payload["metrics"]["total_eqtls"], 18)
        self.assertIn(self.payload["system_theme"], ("light", "dark"))
        self.assertIn(self.payload["metadata"]["system_theme"], ("light", "dark"))

        self.assertIn('id="physics-viewport"', self.html)
        self.assertIn('id="structural-3d-canvas"', self.html)
        self.assertIn('id="gtex-dashboard-data"', self.html)
        self.assertIn("The GTEx Consortium", self.html)
        self.assertIn("post-mortem adult human donor tissues", self.html)
        self.assertIn("TNF", self.html)
        self.assertIn("rs1800629", self.html)

    def test_design_md_typography_and_color_tokens(self):
        """Verify strict compliance with DESIGN.md Section 1, 3, 4, and 5 tokens."""
        # 1. Typography: DM Sans, Instrument Serif, IBM Plex Mono, tabular-nums; no Inter or Roboto
        self.assertIn("DM Sans", self.html)
        self.assertIn("Instrument Serif", self.html)
        self.assertIn("IBM Plex Mono", self.html)
        self.assertIn("tabular-nums", self.html)
        self.assertNotIn("Roboto", self.html)
        self.assertNotIn("Inter,", self.html)

        # 2. Light Mode Exact Tokens (Section 3)
        for token in ["#FAFAF9", "#FFFFFF", "#E7E5E4", "#1C1917", "#787774"]:
            self.assertIn(token, self.html, f"Missing Light Mode token {token}")

        # 3. Dark Mode Exact Tokens (Section 3)
        for token in ["#0D0E11", "#16171D", "#292A30", "#ECE8E2", "#9A9895"]:
            self.assertIn(token, self.html, f"Missing Dark Mode token {token}")

        # 4. Semantic Data Visualization Palette (Section 5)
        for token in ["#0D9488", "#D97706", "#4F46E5", "#059669", "#E11D48"]:
            self.assertIn(token, self.html, f"Missing semantic palette token {token}")

        # 5. Required Component Titles (Section 4)
        self.assertIn("Interactive Relationship Node Map", self.html)
        self.assertIn("Structural Data Diagram", self.html)

    def test_three_icon_theme_selector_structure(self):
        """Verify the three textless SVG icon theme buttons specified in DESIGN.md Section 3."""
        expected_buttons = [
            ("theme-btn-light", "Light Theme", "light"),
            ("theme-btn-dark", "Dark Theme", "dark"),
            ("theme-btn-system", "System Theme", "system"),
        ]
        for btn_id, label, mode in expected_buttons:
            pattern = rf'<button[^>]*id="{btn_id}"[^>]*>(.*?)</button>'
            match = re.search(pattern, self.html, re.DOTALL)
            self.assertIsNotNone(match, f"Button #{btn_id} not found")
            full_tag_match = re.search(rf'<button[^>]*id="{btn_id}"[^>]*>', self.html)
            tag_str = full_tag_match.group(0)
            self.assertIn(f'title="{label}"', tag_str)
            self.assertIn(f'aria-label="{label}"', tag_str)
            self.assertIn(f'data-theme-mode="{mode}"', tag_str)
            self.assertIn("aria-pressed=", tag_str)

            inner_html = match.group(1).strip()
            self.assertTrue(inner_html.startswith("<svg") and inner_html.endswith("</svg>"),
                            f"Button #{btn_id} must contain only an SVG icon")
            svg_elem = ET.fromstring(inner_html)
            text_content = "".join(svg_elem.itertext()).strip()
            self.assertEqual(text_content, "", f"Button #{btn_id} must be textless")

    def test_javascript_syntax_validity(self):
        """Verify that JavaScript inside the dashboard HTML has zero syntax errors."""
        script_pattern = r"<script(?![^>]*src=)([^>]*)>(.*?)</script>"
        matches = re.findall(script_pattern, self.html, re.DOTALL)
        self.assertGreaterEqual(len(matches), 2)

        node_bin = shutil.which("node")
        for attrs, script_content in matches:
            if 'type="application/json"' in attrs:
                parsed = json.loads(script_content.strip())
                self.assertIn("metadata", parsed)
            else:
                if node_bin:
                    cmd = [node_bin, "-e", f"new Function({json.dumps(script_content)})"]
                    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
                    self.assertEqual(res.returncode, 0, f"JavaScript syntax error: {res.stderr}")

    def test_interactive_ui_and_data_fidelity_in_node_dom_harness(self):
        """Execute full interactive UI verification in a headless Node DOM/Canvas harness."""
        node_bin = shutil.which("node")
        if not node_bin:
            self.skipTest("Node.js not available for interactive DOM execution")

        harness_js = r"""
const fs = require("fs");
const html = fs.readFileSync(process.argv[2], "utf8");

// Extract JSON island and main executable script
const jsonMatch = html.match(/<script id="gtex-dashboard-data" type="application\/json">\s*([\s\S]*?)\s*<\/script>/);
const scriptMatches = [...html.matchAll(/<script(?![^>]*type="application\/json")[^>]*>([\s\S]*?)<\/script>/g)];
if (!jsonMatch || scriptMatches.length === 0) {
  throw new Error("Failed to extract scripts from dashboard.html");
}
const rawJson = jsonMatch[1];
const appJs = scriptMatches[scriptMatches.length - 1][1];

// Build lightweight interactive DOM & Canvas mock environment
const elements = {};
const storage = {};
let mediaMatchesDark = false;
const mediaListeners = [];

function makeClassList(initial = []) {
  const set = new Set(initial);
  return {
    add: (...cls) => cls.forEach(c => set.add(c)),
    remove: (...cls) => cls.forEach(c => set.delete(c)),
    contains: (c) => set.has(c),
    toArray: () => Array.from(set)
  };
}

function getEl(id) {
  if (!elements[id]) {
    elements[id] = {
      id,
      textContent: "",
      innerHTML: "",
      value: "",
      className: "",
      style: {},
      width: 820,
      height: 480,
      attrs: {},
      listeners: {},
      children: [],
      classList: makeClassList(),
      setAttribute(k, v) { this.attrs[k] = String(v); },
      getAttribute(k) { return this.attrs[k] || null; },
      addEventListener(ev, fn) {
        this.listeners[ev] = this.listeners[ev] || [];
        this.listeners[ev].push(fn);
      },
      appendChild(child) {
        this.children.push(child);
        this.innerHTML += (child.innerHTML || "");
      },
      removeChild() {},
      click() {},
      getBoundingClientRect() { return { left: 0, top: 0, width: 1000, height: 580 }; },
      getContext(type) {
        if (type === "2d") {
          return {
            fillStyle: "",
            strokeStyle: "",
            lineWidth: 1,
            font: "",
            ops: [],
            fillRect(x, y, w, h) { this.ops.push(["fillRect", this.fillStyle]); },
            beginPath() {},
            moveTo() {},
            lineTo() {},
            stroke() { this.ops.push(["stroke", this.strokeStyle]); },
            arc(x, y, r) { this.ops.push(["arc", x, y, r, this.fillStyle]); },
            fill() {},
            fillText(txt) { this.ops.push(["fillText", txt]); }
          };
        }
        return null;
      }
    };
  }
  return elements[id];
}

// Seed initial elements from HTML IDs
const idRegex = /id="([^"]+)"/g;
let m;
while ((m = idRegex.exec(html)) !== null) {
  getEl(m[1]);
}
getEl("gtex-dashboard-data").textContent = rawJson;
getEl("table-dataset-select").value = "expression";
getEl("table-search").value = "";
getEl("physics-organ-filter").value = "ALL";

const docRoot = {
  classList: makeClassList(["dark"]),
  attrs: { "data-theme": "dark" },
  setAttribute(k, v) { this.attrs[k] = String(v); },
  getAttribute(k) { return this.attrs[k] || null; }
};

global.window = {
  scrollX: 0,
  scrollY: 0,
  location: { protocol: "file:" },
  listeners: {},
  addEventListener(ev, fn) {
    this.listeners[ev] = this.listeners[ev] || [];
    this.listeners[ev].push(fn);
  },
  scrollTo(x, y) {
    this.scrollX = x;
    this.scrollY = y;
  },
  matchMedia(query) {
    return {
      matches: mediaMatchesDark,
      media: query,
      addEventListener(ev, fn) { mediaListeners.push(fn); }
    };
  }
};

global.localStorage = {
  getItem(k) { return storage[k] || null; },
  setItem(k, v) { storage[k] = String(v); }
};

global.requestAnimationFrame = () => 1;
global.cancelAnimationFrame = () => {};

global.document = {
  documentElement: docRoot,
  body: getEl("body"),
  getElementById(id) { return getEl(id); },
  createElement(tag) { return getEl("created_" + tag + "_" + Math.random()); }
};

// Execute dashboard script
const runner = new Function(appJs + `
  return {
    getState: () => ({
      currentTab,
      currentScale,
      currentSort,
      themeMode,
      isDarkMode,
      physicsNodesCount: physicsNodes.length,
      physicsEdgesCount: physicsEdges.length,
      physicsZoom,
      structuralNodesCount: structuralNodes.length,
      structuralBondsCount: structuralBonds.length,
      structuralZoom,
      structuralRotY
    }),
    setThemeMode,
    switchTab,
    setScale,
    setSort,
    filterPhysicsOrgan,
    zoomPhysicsViewport,
    togglePhysicsSimulation,
    resetPhysicsNetwork,
    zoomStructural3D,
    toggleStructuralProjectionMode,
    resetStructural3D,
    renderTable,
    exportCSV,
    updateDashboardData,
    onViewportMouseMove
  };
`);

const api = runner();

// 1. Verify Initial Render & Expression Atlas (Linear vs Log2, Sorting)
const exprContainer = getEl("expression-chart-container");
if (!exprContainer.innerHTML.includes("Whole Blood") || !exprContainer.innerHTML.includes("48.50")) {
  throw new Error("Initial linear expression chart missing Whole Blood 48.50 TPM");
}
if (!exprContainer.innerHTML.includes("#0D9488") || !exprContainer.innerHTML.includes("#E11D48")) {
  throw new Error("Expression chart missing semantic palette colors");
}

api.setScale("log2");
if (!exprContainer.innerHTML.includes("log2(TPM + 1)") || !exprContainer.innerHTML.includes("5.63")) {
  throw new Error("Log2 scale toggle did not update chart values to 5.63");
}
api.setScale("linear");

api.setSort("alpha");
const firstAlphaIdx = exprContainer.innerHTML.indexOf("Adipose - Subcutaneous");
const wholeBloodIdx = exprContainer.innerHTML.indexOf("Whole Blood");
if (firstAlphaIdx === -1 || firstAlphaIdx > wholeBloodIdx) {
  throw new Error("Alphabetical sort did not place Adipose - Subcutaneous before Whole Blood");
}
api.setSort("organ");
api.setSort("value");

// 2. Verify Three-Icon Theme Selector & OS matchMedia Tracking
api.setThemeMode("light");
if (!getEl("theme-btn-light").classList.contains("active") || getEl("theme-btn-light").getAttribute("aria-pressed") !== "true") {
  throw new Error("Light theme button not marked active/pressed");
}
if (getEl("theme-btn-dark").getAttribute("aria-pressed") !== "false") {
  throw new Error("Dark theme button should have aria-pressed=false in light mode");
}
if (docRoot.getAttribute("data-theme") !== "light" || !exprContainer.innerHTML.includes("#E7E5E4")) {
  throw new Error("Light mode did not apply #E7E5E4 gridlines");
}

api.setThemeMode("dark");
if (!getEl("theme-btn-dark").classList.contains("active") || docRoot.getAttribute("data-theme") !== "dark" || !exprContainer.innerHTML.includes("#292A30")) {
  throw new Error("Dark mode did not apply #292A30 gridlines");
}

api.setThemeMode("system");
if (!getEl("theme-btn-system").classList.contains("active")) {
  throw new Error("System theme button not active");
}
mediaMatchesDark = true;
mediaListeners.forEach(fn => fn({ matches: true }));
if (docRoot.getAttribute("data-theme") !== "dark") {
  throw new Error("System matchMedia listener failed to switch to dark");
}
mediaMatchesDark = false;
mediaListeners.forEach(fn => fn({ matches: false }));
if (docRoot.getAttribute("data-theme") !== "light") {
  throw new Error("System matchMedia listener failed to switch to light");
}

// 3. Verify Interactive Relationship Node Map (Physics Tab)
api.switchTab("physics");
const stPhysics = api.getState();
if (stPhysics.physicsNodesCount !== 63 || stPhysics.physicsEdgesCount !== 54) {
  throw new Error("Expected 63 physics nodes (9 hubs + 54 tissues) and 54 edges, got " + stPhysics.physicsNodesCount);
}
api.filterPhysicsOrgan("Hemic / Immune");
const vpHtml = getEl("physics-viewport").innerHTML;
if (!vpHtml.includes('fill-opacity="0.15"')) {
  throw new Error("Organ filter did not dim non-matching nodes");
}
api.filterPhysicsOrgan("ALL");
api.zoomPhysicsViewport(1.25);
if (Math.abs(api.getState().physicsZoom - 1.25) > 0.01) {
  throw new Error("Physics zoom did not update");
}
api.resetPhysicsNetwork();
if (Math.abs(api.getState().physicsZoom - 1.0) > 0.01) {
  throw new Error("Physics reset did not restore zoom=1.0");
}

// 4. Verify 3D Structural Data Diagram (WebGL + Software Projection Fallback)
api.switchTab("structural");
const st3D = api.getState();
if (st3D.structuralNodesCount !== 51 || st3D.structuralBondsCount !== 50) {
  throw new Error("Expected 51 3D structural nodes (24 backbone + 18 eQTLs + 9 organs), got " + st3D.structuralNodesCount);
}
api.zoomStructural3D(1.2);
if (Math.abs(api.getState().structuralZoom - 1.2) > 0.01) {
  throw new Error("3D zoom did not update");
}
api.toggleStructuralProjectionMode();
api.resetStructural3D();
if (Math.abs(api.getState().structuralZoom - 1.0) > 0.01) {
  throw new Error("3D reset did not restore zoom=1.0");
}

// 5. Verify Organ System Matrix & Breakdown
api.switchTab("organs");
const heatmapHtml = getEl("organ-heatmap-container").innerHTML;
if (!heatmapHtml.includes("Hemic / Immune") || !heatmapHtml.includes("45.30 TPM")) {
  throw new Error("Organ concentration matrix missing Hemic / Immune 45.30 TPM");
}

// 6. Verify cis-eQTL Volcano Plot
api.switchTab("eqtls");
const eqtlHtml = getEl("eqtl-volcano-container").innerHTML;
if (!eqtlHtml.includes("rs1800629") || !eqtlHtml.includes("Significance Threshold (p = 1e-5)")) {
  throw new Error("Volcano plot missing lead variant rs1800629 or threshold line");
}

// 7. Verify Tabular Explorer, Search & CSV Export
api.switchTab("table");
const tbody = getEl("table-tbody");
if (!tbody.innerHTML.includes("Whole Blood") || !tbody.innerHTML.includes("48.50")) {
  throw new Error("Expression table missing Whole Blood");
}
getEl("table-search").value = "Spleen";
api.renderTable();
if (!tbody.innerHTML.includes("Spleen") || tbody.innerHTML.includes("Whole Blood")) {
  throw new Error("Table search for Spleen did not filter rows accurately");
}
getEl("table-search").value = "";
getEl("table-dataset-select").value = "eqtls";
api.renderTable();
if (!tbody.innerHTML.includes("rs1800629") || !tbody.innerHTML.includes("LEAD")) {
  throw new Error("eQTL table view missing lead variant rs1800629");
}
const csvOut = api.exportCSV();
if (!csvOut.includes("Variant_ID,rsID,Tissue") || !csvOut.includes("rs1800629")) {
  throw new Error("CSV export did not produce valid eQTL CSV records");
}

// 8. Verify Incremental State Update Preserves Viewport & Scroll
global.window.scrollTo(0, 420);
api.zoomStructural3D(1.35);
const rotBefore = api.getState().structuralRotY;
api.updateDashboardData({
  metadata: {
    gene_symbol: "TP53",
    gencode_id: "ENSG00000141510.16",
    gene_name: "tumor protein p53",
    gene_type: "protein_coding",
    chromosome: "chr17",
    start: 7661779,
    end: 7687550,
    strand: "-",
    dataset: "gtex_v10",
    gencode_version: "v39",
    generated_at: "2026-10-23T18:00:00Z"
  },
  metrics: {
    tau_index: 0.412,
    specificity_category: "Ubiquitous / Broadly Expressed",
    dynamic_ratio: 3.4,
    max_tpm: 62.8,
    top_tissue: "Skin - Sun Exposed (Lower leg)",
    active_tissue_count: 54,
    total_tissues: 54,
    total_eqtls: 18,
    top_lead_variant: "rs1800629"
  }
});
if (getEl("header-gene-symbol").textContent !== "TP53" || getEl("kpi-max-tpm").textContent !== "62.8") {
  throw new Error("updateDashboardData did not update header or KPI DOM elements");
}
if (global.window.scrollY !== 420 || Math.abs(api.getState().structuralZoom - 1.35) > 0.01 || api.getState().structuralRotY !== rotBefore) {
  throw new Error("updateDashboardData failed to preserve scroll position or 3D camera state");
}

console.log("ALL_UI_INTERACTIONS_VERIFIED");
"""

        with tempfile.TemporaryDirectory() as tmpdir:
            html_file = pathlib.Path(tmpdir) / "dashboard.html"
            js_file = pathlib.Path(tmpdir) / "harness.js"
            html_file.write_text(self.html, encoding="utf-8")
            js_file.write_text(harness_js, encoding="utf-8")

            res = subprocess.run(
                [node_bin, str(js_file), str(html_file)],
                capture_output=True,
                text=True,
                check=False
            )
            self.assertEqual(res.returncode, 0, f"Interactive UI verification failed:\nSTDOUT: {res.stdout}\nSTDERR: {res.stderr}")
            self.assertIn("ALL_UI_INTERACTIONS_VERIFIED", res.stdout)

    def test_skill_pipeline_outputs_reflect_inputs(self):
        """Verify that running the agent plugin skill with different inputs updates dashboard.html accordingly."""
        with tempfile.TemporaryDirectory() as tmpdir_region:
            # 1. Regional chromosomal query
            res_region = run_pipeline.run_pipeline(
                region="chr17:7000000-7100000",
                tissue="Esophagus - Muscularis",
                mock=True,
                output_dir=tmpdir_region
            )
            dash_region = (pathlib.Path(tmpdir_region) / "dashboard.html").read_text(encoding="utf-8")
            self.assertEqual(res_region["gene_symbol"], "chr17:7000000-7100000")
            self.assertIn("chr17:7000000-7100000", dash_region)
            self.assertIn("REGIONAL_QUERY", dash_region)

        with tempfile.TemporaryDirectory() as tmpdir_tnf:
            # 2. Full 54-tissue gene query (also restores workspace root dashboard.html to TNF)
            res_tnf = run_pipeline.run_pipeline(
                gene="TNF",
                mock=True,
                output_dir=tmpdir_tnf
            )
            dash_html = (pathlib.Path(tmpdir_tnf) / "dashboard.html").read_text(encoding="utf-8")
            self.assertEqual(res_tnf["gene_symbol"], "TNF")
            self.assertIn("ENSG00000232810.2", dash_html)
            self.assertIn("Whole Blood", dash_html)


if __name__ == "__main__":
    unittest.main()
