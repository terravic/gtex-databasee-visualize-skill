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
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
from xml.etree import ElementTree as ET

_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / "scripts", _root / "skills" / "gtex_databasee_visualize" / "scripts", _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))

import generate_dashboard
import run_pipeline
import visualize_expression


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
        # Isolate from ambient host OS theme environment
        with mock.patch.object(generate_dashboard, "detect_host_system_theme", return_value="dark"):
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

function seedEl(id) {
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

function getEl(id) {
  return elements[id] || null;
}

// Seed initial elements from HTML IDs (do not auto-create nonexistent IDs on lookup)
const idRegex = /id="([^"]+)"/g;
let m;
while ((m = idRegex.exec(html)) !== null) {
  seedEl(m[1]);
}
seedEl("body");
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

let sseOpenedUrls = [];
global.EventSource = function(url) {
  sseOpenedUrls.push(url);
  return { addEventListener() {}, close() {} };
};

let revokedUrls = [];
global.Blob = function(parts, opts) { this.parts = parts; this.opts = opts; };
global.URL = {
  createObjectURL() { return "blob:mock-1"; },
  revokeObjectURL(u) { revokedUrls.push(u); }
};

global.window = {
  scrollX: 0,
  scrollY: 0,
  location: { protocol: "https:" },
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
  createElement(tag) { return seedEl("created_" + tag + "_" + Math.random()); }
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
if (!csvOut.includes('"-0.47"')) {
  throw new Error("CSV export should not corrupt valid negative numbers");
}
if (revokedUrls.length === 0) {
  throw new Error("CSV export did not revoke Blob URL");
}
if (sseOpenedUrls.length !== 0) {
  throw new Error("initLiveSSE should not make unsolicited /events requests without data-sse-url");
}

// 8. Verify Incremental State Update Preserves Viewport, Scroll, Nested Keys & Updates Tau Badge
global.window.scrollTo(0, 420);
api.zoomStructural3D(1.35);
const rotBefore = api.getState().structuralRotY;
api.updateDashboardData({
  metadata: {
    gene_symbol: "TP53",
    gencode_id: "ENSG00000141510.16"
  },
  metrics: {
    tau_index: 0.412,
    specificity_category: "Ubiquitous / Broadly Expressed",
    max_tpm: 62.8
  }
});
if (getEl("header-gene-symbol").textContent !== "TP53" || getEl("kpi-max-tpm").textContent !== "62.8") {
  throw new Error("updateDashboardData did not update header or KPI DOM elements");
}
if (getEl("header-dataset").textContent !== "gtex_v10") {
  throw new Error("updateDashboardData shallow-wiped omitted nested metadata keys");
}
if (!getEl("header-tau-badge").className.includes("status-nominal")) {
  throw new Error("updateDashboardData did not update Tau severity badge class");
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
        """Verify that running the skill with different inputs updates isolated outputs without mutating repo root dashboard.html."""
        root_dashboard = _root / "dashboard.html"
        before_bytes = root_dashboard.read_bytes() if root_dashboard.exists() else None

        with tempfile.TemporaryDirectory() as tmpdir_region:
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
            # Confirm no TNF chr6 contamination in regional output
            self.assertNotIn("ENSG00000232810.2", dash_region)
            self.assertNotIn("rs1800629", dash_region)

        with tempfile.TemporaryDirectory() as tmpdir_tnf:
            res_tnf = run_pipeline.run_pipeline(
                gene="TNF",
                mock=True,
                output_dir=tmpdir_tnf
            )
            dash_html = (pathlib.Path(tmpdir_tnf) / "dashboard.html").read_text(encoding="utf-8")
            self.assertEqual(res_tnf["gene_symbol"], "TNF")
            self.assertIn("ENSG00000232810.2", dash_html)
            self.assertIn("Whole Blood", dash_html)

        if before_bytes is not None:
            self.assertEqual(root_dashboard.read_bytes(), before_bytes)

    def test_xss_json_breakout_and_template_placeholder_collision(self):
        malicious_gene = {
            "data": [{
                "geneSymbol": '<img src=x onerror=alert(1)>',
                "gencodeId": "ENSG000001.1",
                "description": '</script><script>alert("XSS")</script>',
                "geneType": "protein_coding",
                "chromosome": "chr6",
                "start": 100,
                "end": 200,
                "strand": "+",
            }]
        }
        malicious_expr = {
            "data": [{"tissueSiteDetailId": '=CMD("calc"), "quoted"<script>x</script>', "median": 12.5}],
            "requested_tissues": ['=CMD("calc"), "quoted"<script>x</script>'],
        }
        malicious_eqtl = {
            "data": [{
                "variantId": "chr6_150_C_T_b38",
                "snpId": '"><svg onload=alert(2)>',
                "tissueSiteDetailId": "Whole_Blood",
                "pValue": 1e-9,
                "nes": 0.4,
            }]
        }
        with mock.patch.object(generate_dashboard, "detect_host_system_theme", return_value="dark"):
            payload = generate_dashboard.assemble_dashboard_payload(
                malicious_gene, malicious_expr, eqtl_data=malicious_eqtl, ontology=self.ontology
            )
        html_out = generate_dashboard.generate_dashboard_html(
            payload,
            title='</title><script>alert(3)</script> __GENE_SYMBOL__',
        )

        # 1. JSON island must not break out of </script> and must parse back intact
        json_match = re.search(
            r'<script id="gtex-dashboard-data" type="application/json">\s*([\s\S]*?)\s*</script>',
            html_out,
        )
        self.assertIsNotNone(json_match)
        self.assertNotIn("</script>", json_match.group(1))
        parsed = json.loads(json_match.group(1))
        self.assertEqual(parsed["metadata"]["gene_name"], '</script><script>alert("XSS")</script>')

        # 2. Title & H1 must be HTML-escaped and not expand __GENE_SYMBOL__ inside title
        title_match = re.search(r"<title>(.*?)</title>", html_out, re.DOTALL)
        self.assertIsNotNone(title_match)
        self.assertIn("&lt;/title&gt;&lt;script&gt;alert(3)&lt;/script&gt; __GENE_SYMBOL__", title_match.group(1))
        self.assertNotIn("<script>alert(3)", html_out)
        self.assertNotIn("<img src=x onerror=alert(1)>", html_out)

        # 3. Verify client-side JS escaping & CSV formula/quote neutralization in Node
        node_bin = shutil.which("node")
        if node_bin:
            xss_probe_js = r"""
const fs = require("fs");
const html = fs.readFileSync(process.argv[2], "utf8");
const jsonMatch = html.match(/<script id="gtex-dashboard-data" type="application\/json">\s*([\s\S]*?)\s*<\/script>/);
const scriptMatches = [...html.matchAll(/<script(?![^>]*type="application\/json")[^>]*>([\s\S]*?)<\/script>/g)];
const appJs = scriptMatches[scriptMatches.length - 1][1];
const elements = {};
function mk(id) {
  elements[id] = {
    id, textContent: "", innerHTML: "", value: "", className: "", style: {}, width: 820, height: 480,
    attrs: {}, children: [],
    classList: { add() {}, remove() {}, contains() { return false; } },
    setAttribute(k, v) { this.attrs[k] = String(v); },
    getAttribute(k) { return this.attrs[k] || null; },
    addEventListener() {},
    appendChild(c) { this.children.push(c); this.innerHTML += (c.innerHTML || ""); },
    removeChild() {}, click() {},
    getBoundingClientRect() { return { left: 0, top: 0, width: 1000, height: 580 }; },
    getContext() { return null; }
  };
  return elements[id];
}
const idRe = /id="([^"]+)"/g;
let m;
while ((m = idRe.exec(html)) !== null) mk(m[1]);
mk("body");
elements["gtex-dashboard-data"].textContent = jsonMatch[1];
elements["table-dataset-select"].value = "expression";
global.window = { scrollX: 0, scrollY: 0, location: { protocol: "file:" }, addEventListener() {}, scrollTo() {} };
global.localStorage = { getItem() { return null; }, setItem() {} };
global.requestAnimationFrame = () => 1;
global.cancelAnimationFrame = () => {};
global.document = {
  documentElement: { classList: { add() {}, remove() {} }, setAttribute() {}, getAttribute() { return null; } },
  body: elements["body"],
  getElementById(id) { return elements[id] || null; },
  createElement(tag) { return mk("c_" + tag + "_" + Math.random()); }
};
const api = new Function(appJs + "; return { exportCSV, renderTable };")();
const exprHtml = elements["expression-chart-container"].innerHTML;
const eqtlHtml = elements["eqtl-volcano-container"].innerHTML;
const tableHtml = elements["table-tbody"].innerHTML;
if (exprHtml.includes("<script>") || tableHtml.includes("<script>") || eqtlHtml.includes("<svg onload")) {
  throw new Error("Unescaped HTML/SVG injection detected in client-side renderers");
}
const csv = api.exportCSV();
if (!csv.includes("\"'=CMD(\"\"calc\"\"), \"\"quoted\"\"")) {
  throw new Error("CSV formula/quote escaping failed: " + csv);
}
console.log("XSS_AND_CSV_SAFE");
"""
            with tempfile.TemporaryDirectory() as tmpdir:
                html_file = pathlib.Path(tmpdir) / "xss.html"
                js_file = pathlib.Path(tmpdir) / "probe.js"
                html_file.write_text(html_out, encoding="utf-8")
                js_file.write_text(xss_probe_js, encoding="utf-8")
                res = subprocess.run([node_bin, str(js_file), str(html_file)], capture_output=True, text=True, check=False)
                self.assertEqual(res.returncode, 0, f"Node XSS/CSV probe failed:\n{res.stdout}\n{res.stderr}")
                self.assertIn("XSS_AND_CSV_SAFE", res.stdout)

    def test_nan_negative_tpm_and_analytics_parity(self):
        with self.assertRaises(ValueError):
            generate_dashboard.assemble_dashboard_payload(
                self.gene_data,
                {"data": [{"tissueSiteDetailId": "Whole_Blood", "median": float("nan")}]},
                ontology=self.ontology,
            )
        with self.assertRaises(ValueError):
            generate_dashboard.assemble_dashboard_payload(
                self.gene_data,
                {"data": [{"tissueSiteDetailId": "Whole_Blood", "median": -2.0}]},
                ontology=self.ontology,
            )

        bad_payload = json.loads(json.dumps(self.payload))
        bad_payload["metrics"]["tau_index"] = float("nan")
        with self.assertRaises(ValueError):
            generate_dashboard.generate_dashboard_html(bad_payload)

        # Analytics parity with visualize_expression including unknown tissues
        records_with_unknown = [
            {"tissueSiteDetailId": "Whole_Blood", "median": 0.1},
            {"tissueSiteDetailId": "Custom_Novel_Tissue", "median": 5.0},
        ]
        ve = visualize_expression.process_expression_data(records_with_unknown, self.ontology, gene_symbol="TNF")
        with mock.patch.object(generate_dashboard, "detect_host_system_theme", return_value="dark"):
            gd = generate_dashboard.assemble_dashboard_payload(
                self.gene_data, {"data": records_with_unknown}, ontology=self.ontology
            )
        self.assertEqual(ve["metrics"]["total_tissues"], gd["metrics"]["total_tissues"])
        self.assertEqual(ve["metrics"]["max_tpm"], gd["metrics"]["max_tpm"])
        self.assertEqual(ve["metrics"]["tau_index"], gd["metrics"]["tau_index"])

    def test_cli_fails_closed_on_missing_eqtl_and_reads_utf8_bom(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = pathlib.Path(tmpdir)
            gene_bom = tmp / "gene.json"
            expr_bom = tmp / "expr.json"
            gene_bom.write_bytes(b"\xef\xbb\xbf" + (_root / "sample_data" / "tnf_gene.json").read_bytes())
            expr_bom.write_bytes(b"\xef\xbb\xbf" + (_root / "sample_data" / "tnf_median_expression.json").read_bytes())

            # Nonexistent --eqtl_json must fail closed and not write output
            missing_out = tmp / "should_not_exist.html"
            proc_bad = subprocess.run(
                [
                    sys.executable,
                    str(_root / "scripts" / "generate_dashboard.py"),
                    "--gene_json", str(gene_bom),
                    "--expression_json", str(expr_bom),
                    "--eqtl_json", str(tmp / "missing_eqtl.json"),
                    "-o", str(missing_out),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertNotEqual(proc_bad.returncode, 0)
            self.assertFalse(missing_out.exists())

            # Nonexistent --region_eqtl_json must also fail closed
            proc_bad_reg = subprocess.run(
                [
                    sys.executable,
                    str(_root / "scripts" / "generate_dashboard.py"),
                    "--gene_json", str(gene_bom),
                    "--expression_json", str(expr_bom),
                    "--region_eqtl_json", str(tmp / "missing_region.json"),
                    "-o", str(missing_out),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertNotEqual(proc_bad_reg.returncode, 0)
            self.assertFalse(missing_out.exists())

            # Valid BOM inputs succeed
            ok_out = tmp / "bom_dashboard.html"
            proc_ok = subprocess.run(
                [
                    sys.executable,
                    str(_root / "scripts" / "generate_dashboard.py"),
                    "--gene_json", str(gene_bom),
                    "--expression_json", str(expr_bom),
                    "-o", str(ok_out),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc_ok.returncode, 0, proc_ok.stderr)
            self.assertTrue(ok_out.exists())

    def test_load_ontology_fails_closed_when_missing(self):
        with mock.patch.object(pathlib.Path, "exists", return_value=False):
            with self.assertRaises(FileNotFoundError):
                generate_dashboard.load_ontology()

    def test_detect_host_system_theme_kdeglobals_parses_section_not_substring(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fake_home = pathlib.Path(tmpdir)
            kde_cfg = fake_home / ".config" / "kdeglobals"
            kde_cfg.parent.mkdir(parents=True)
            kde_cfg.write_text(
                "# dark theme comment should not force dark mode\n[General]\nColorScheme=BreezeLight\n",
                encoding="utf-8",
            )
            with (
                mock.patch.object(sys, "platform", "linux"),
                mock.patch.dict(os.environ, {"GTK_THEME": ""}, clear=False),
                mock.patch("subprocess.run", side_effect=FileNotFoundError("no gsettings")),
                mock.patch.object(pathlib.Path, "home", return_value=fake_home),
            ):
                self.assertEqual(generate_dashboard.detect_host_system_theme(), "light")
                kde_cfg.write_text("[General]\nColorScheme=BreezeDark\n", encoding="utf-8")
                self.assertEqual(generate_dashboard.detect_host_system_theme(), "dark")

    def test_detect_kde_theme_returns_none_on_malformed_ini_or_invalid_utf8(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fake_home = pathlib.Path(tmpdir)
            kde_cfg = fake_home / ".config" / "kdeglobals"
            kde_cfg.parent.mkdir(parents=True)

            with (
                mock.patch.object(sys, "platform", "linux"),
                mock.patch.dict(os.environ, {"GTK_THEME": ""}, clear=False),
                mock.patch("subprocess.run", side_effect=FileNotFoundError("no gsettings")),
                mock.patch.object(pathlib.Path, "home", return_value=fake_home),
            ):
                # MissingSectionHeaderError from malformed INI
                kde_cfg.write_text("ColorScheme=BreezeLight\nnot a section header\n", encoding="utf-8")
                self.assertIsNone(generate_dashboard._detect_kde_theme())
                self.assertEqual(generate_dashboard.detect_host_system_theme(), "dark")

                # Invalid UTF-8 bytes
                kde_cfg.write_bytes(b"\xff\xfe\x00\x80[General]\nColorScheme=BreezeLight\n")
                self.assertIsNone(generate_dashboard._detect_kde_theme())
                self.assertEqual(generate_dashboard.detect_host_system_theme(), "dark")

    def test_committed_dashboards_stay_hardened_against_xss_sse_and_csv_injection(self):
        """Regression test ensuring tracked HTML dashboards stay synced with XSS/SSE/CSV hardening."""
        node_bin = shutil.which("node")
        probe_js = r"""
const fs = require("fs");
const html = fs.readFileSync(process.argv[2], "utf8");
const jsonMatch = html.match(/<script id="gtex-dashboard-data" type="application\/json">\s*([\s\S]*?)\s*<\/script>/);
const scriptMatches = [...html.matchAll(/<script(?![^>]*type="application\/json")[^>]*>([\s\S]*?)<\/script>/g)];
const appJs = scriptMatches[scriptMatches.length - 1][1];
const elements = {};
function mk(id) {
  elements[id] = {
    id, textContent: "", innerHTML: "", value: "", className: "", style: {}, width: 820, height: 480,
    attrs: {}, children: [],
    classList: { add() {}, remove() {}, contains() { return false; } },
    setAttribute(k, v) { this.attrs[k] = String(v); },
    getAttribute(k) { return this.attrs[k] || null; },
    addEventListener() {},
    appendChild(c) { this.children.push(c); this.innerHTML += (c.innerHTML || ""); },
    removeChild() {}, click() {},
    getBoundingClientRect() { return { left: 0, top: 0, width: 1000, height: 580 }; },
    getContext() { return null; }
  };
  return elements[id];
}
const idRe = /id="([^"]+)"/g;
let m;
while ((m = idRe.exec(html)) !== null) mk(m[1]);
mk("body");
elements["gtex-dashboard-data"].textContent = jsonMatch[1];
elements["table-dataset-select"].value = "expression";
const openedSse = [];
global.EventSource = function(url) { openedSse.push(url); return { addEventListener() {}, close() {} }; };
global.window = { scrollX: 0, scrollY: 0, location: { protocol: "https:" }, addEventListener() {}, scrollTo() {} };
global.localStorage = { getItem() { return null; }, setItem() {} };
global.requestAnimationFrame = () => 1;
global.cancelAnimationFrame = () => {};
global.document = {
  documentElement: { classList: { add() {}, remove() {} }, setAttribute() {}, getAttribute() { return null; } },
  body: elements["body"],
  getElementById(id) { return elements[id] || null; },
  createElement(tag) { return mk("c_" + tag + "_" + Math.random()); }
};
const api = new Function(appJs + "; return { updateDashboardData, switchTab, exportCSV };")();
if (openedSse.length !== 0) {
  throw new Error("Unsolicited EventSource opened: " + JSON.stringify(openedSse));
}
api.updateDashboardData({
  expression: [{
    tissue_id: '"><img src=x onerror=alert(1)>',
    tissue_name: '=CMD("calc")<script>alert(1)</script>',
    organ_system: '<b>Immune</b>',
    median_tpm: 10.0,
    log2_tpm: 3.4594,
    rank: 1
  }],
  organ_systems: [{
    name: '<svg onload=alert(2)>',
    median_tpm: 10.0,
    max_tpm: 10.0,
    tissue_count: 1,
    tissues: ['<script>alert(3)</script>']
  }],
  eqtls: [{
    variant_id: 'chr6_1_C_T_b38',
    rs_id: '"><svg onload=alert(4)>',
    tissue_name: '<img src=x onerror=alert(5)>',
    chromosome: 'chr6',
    position: 1,
    p_value: 1e-9,
    neg_log10_p_value: 9.0,
    nes: 0.5,
    tss_distance: 10,
    is_lead: true
  }]
});
["expression", "organs", "eqtls", "table"].forEach(tab => api.switchTab(tab));
const sinks = [
  elements["expression-chart-container"].innerHTML,
  elements["organ-heatmap-container"].innerHTML,
  elements["organ-systems-grid"].innerHTML,
  elements["eqtl-volcano-container"].innerHTML,
  elements["table-tbody"].innerHTML
].join("\n");
if (sinks.includes("<script>") || sinks.includes("<img src=x") || sinks.includes("<svg onload")) {
  throw new Error("Unescaped XSS sink in committed dashboard HTML");
}
const csv = api.exportCSV();
if (!csv.includes("\"'=CMD(\"\"calc\"\")")) {
  throw new Error("CSV formula neutralization missing in committed dashboard HTML");
}
console.log("COMMITTED_DASHBOARD_HARDENED");
"""
        for dash_path in (_root / "dashboard.html", _root / "output" / "test_run" / "dashboard.html"):
            self.assertTrue(dash_path.exists(), f"Missing committed dashboard: {dash_path}")
            content = dash_path.read_text(encoding="utf-8")
            self.assertIn("function escapeHtml(", content, f"Missing escapeHtml in {dash_path}")
            self.assertIn("function csvCell(", content, f"Missing csvCell in {dash_path}")
            self.assertNotIn('|| "/events"', content, f"Legacy unsolicited /events SSE fallback in {dash_path}")
            if node_bin:
                with tempfile.TemporaryDirectory() as tmpdir:
                    js_file = pathlib.Path(tmpdir) / "probe.js"
                    js_file.write_text(probe_js, encoding="utf-8")
                    res = subprocess.run(
                        [node_bin, str(js_file), str(dash_path)],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(res.returncode, 0, f"Hardening check failed for {dash_path}:\n{res.stderr}")
                    self.assertIn("COMMITTED_DASHBOARD_HARDENED", res.stdout)

    def test_invalid_system_theme_gene_coords_and_directory_json_arg_fail_closed(self):
        with self.assertRaises(ValueError):
            generate_dashboard.assemble_dashboard_payload(
                self.gene_data, self.expr_data, ontology=self.ontology, system_theme="neon"
            )
        bad_gene = {"data": [{"geneSymbol": "TNF", "gencodeId": "ENSG1.1", "start": True, "end": 100}]}
        with self.assertRaises(ValueError):
            generate_dashboard.assemble_dashboard_payload(bad_gene, self.expr_data, ontology=self.ontology)

        with tempfile.TemporaryDirectory() as tmpdir:
            with self.assertRaises(ValueError):
                generate_dashboard._load_json_arg("   ", "--gene_json")
            with self.assertRaises(IsADirectoryError):
                generate_dashboard._load_json_arg(tmpdir, "--gene_json")

    def test_ui_state_aria_sse_error_frontmost_3d_hover_and_windows_csv_filename(self):
        node_bin = shutil.which("node")
        if not node_bin:
            self.skipTest("Node.js not available for interactive DOM execution")

        # Verify ARIA attributes exist in generated HTML
        self.assertIn('role="tablist"', self.html)
        self.assertIn('role="tab"', self.html)
        self.assertIn('role="tabpanel"', self.html)
        self.assertIn('aria-label="Filter table rows"', self.html)
        self.assertIn('aria-label="Select table dataset"', self.html)

        probe_js = r"""
const fs = require("fs");
const html = fs.readFileSync(process.argv[2], "utf8");
const jsonMatch = html.match(/<script id="gtex-dashboard-data" type="application\/json">\s*([\s\S]*?)\s*<\/script>/);
const scriptMatches = [...html.matchAll(/<script(?![^>]*type="application\/json")[^>]*>([\s\S]*?)<\/script>/g)];
const appJs = scriptMatches[scriptMatches.length - 1][1];

const elements = {};
const createdLinks = [];
function makeClassList(initial = []) {
  const set = new Set(initial);
  return {
    add: (...cls) => cls.forEach(c => set.add(c)),
    remove: (...cls) => cls.forEach(c => set.delete(c)),
    contains: (c) => set.has(c)
  };
}
function mk(id) {
  elements[id] = {
    id, textContent: "", innerHTML: "", value: "", className: "", style: {}, width: 820, height: 480,
    attrs: {}, children: [], classList: makeClassList(),
    setAttribute(k, v) { this.attrs[k] = String(v); },
    getAttribute(k) { return this.attrs[k] || null; },
    addEventListener() {},
    appendChild(c) { this.children.push(c); this.innerHTML += (c.innerHTML || ""); },
    removeChild() {}, click() {},
    getBoundingClientRect() { return { left: 0, top: 0, width: 820, height: 480 }; },
    getContext() { return null; }
  };
  return elements[id];
}
const idRe = /id="([^"]+)"/g;
let m;
while ((m = idRe.exec(html)) !== null) mk(m[1]);
mk("body");
elements["gtex-dashboard-data"].textContent = jsonMatch[1];
elements["table-dataset-select"].value = "expression";
elements["physics-organ-filter"].value = "ALL";

const sseHandlers = {};
let sseClosed = false;
global.EventSource = function(url) {
  return {
    addEventListener(ev, fn) { sseHandlers[ev] = fn; },
    close() { sseClosed = true; }
  };
};
global.Blob = function(parts, opts) { this.parts = parts; this.opts = opts; };
global.URL = { createObjectURL() { return "blob:1"; }, revokeObjectURL() {} };
global.window = { scrollX: 0, scrollY: 0, location: { protocol: "https:" }, addEventListener() {}, scrollTo() {} };
global.localStorage = { getItem() { return null; }, setItem() {} };
global.requestAnimationFrame = () => 1;
global.cancelAnimationFrame = () => {};
const docRoot = {
  classList: makeClassList(["dark"]),
  attrs: { "data-theme": "dark", "data-sse-url": "/events" },
  setAttribute(k, v) { this.attrs[k] = String(v); },
  getAttribute(k) { return this.attrs[k] || null; }
};
global.document = {
  documentElement: docRoot,
  body: elements["body"],
  getElementById(id) { return elements[id] || null; },
  createElement(tag) {
    const el = mk("c_" + tag + "_" + Math.random());
    if (tag === "a") createdLinks.push(el);
    return el;
  }
};

const api = new Function(appJs + `
  return {
    switchTab, filterPhysicsOrgan, updateDashboardData, exportCSV, handleStructuralHover,
    getState: () => ({
      selectedOrganFilter,
      physicsNodes,
      structuralProjectedPoints,
      lastHoveredStructuralNode
    }),
    setProjected: (pts) => { structuralProjectedPoints = pts; }
  };
`)();

// 1. SSE open -> connected badge, SSE error -> closes & reverts badge to STANDALONE_READY
sseHandlers.open();
if (elements["header-sse-badge"].textContent !== "MODE: LIVE_SSE_CONNECTED") {
  throw new Error("SSE open did not set connected badge");
}
sseHandlers.error();
if (!sseClosed || elements["header-sse-badge"].textContent !== "MODE: STANDALONE_READY") {
  throw new Error("SSE error did not close source and revert badge");
}

// 2. Tab aria-selected updates cleanly
api.switchTab("physics");
if (elements["tab-btn-physics"].getAttribute("aria-selected") !== "true" ||
    elements["tab-btn-expression"].getAttribute("aria-selected") !== "false") {
  throw new Error("switchTab did not update aria-selected");
}

// 3. updateDashboardData rebuilds physics topology when tissues/organs change & resets stale filter
api.filterPhysicsOrgan("Hemic / Immune");
api.updateDashboardData({
  metadata: { gene_symbol: "chr17:7000000-7100000" },
  metrics: { max_tpm: undefined, active_tissue_count: undefined, total_tissues: undefined },
  expression: [{ tissue_id: "Liver", tissue_name: " =CMD(1)", organ_system: "Digestive / Gastrointestinal", median_tpm: 12.0, log2_tpm: 3.7, rank: 1 }],
  organ_systems: [{ name: "Digestive / Gastrointestinal", median_tpm: 12.0, max_tpm: 12.0, tissue_count: 1, tissues: ["Liver"] }]
});
const stAfter = api.getState();
if (stAfter.selectedOrganFilter !== "ALL") {
  throw new Error("Stale selectedOrganFilter was not reset to ALL: " + stAfter.selectedOrganFilter);
}
if (stAfter.physicsNodes.length !== 2) {
  throw new Error("Physics topology did not rebuild for updated organ/tissue set: " + stAfter.physicsNodes.length);
}
if (elements["kpi-top-tissue-sub"].textContent.includes("undefined") ||
    elements["kpi-active-tissues"].textContent.includes("undefined")) {
  throw new Error("Partial metrics update rendered literal undefined");
}

// 4. CSV download filename strips Windows-illegal ':' and neutralizes leading-whitespace formula
const csv = api.exportCSV();
if (!csv.includes("\"' =CMD(1)\"")) {
  throw new Error("Leading-whitespace formula cell not neutralized: " + csv);
}
const dlName = createdLinks[createdLinks.length - 1].getAttribute("download");
if (dlName.includes(":")) {
  throw new Error("Download filename contains Windows-illegal colon: " + dlName);
}

// 5. 3D hover selects frontmost (smallest z) overlapping node, not insertion-order back node
api.switchTab("structural");
api.setProjected([
  { sx: 100, sy: 100, z: 50, r: 8, node: { id: "back", label: "Back Backbone", detail: "back", color: "#0D9488" } },
  { sx: 100, sy: 100, z: -20, r: 8, node: { id: "front", label: "Front Lead eQTL", detail: "front", color: "#059669" } }
]);
api.handleStructuralHover({ clientX: 100, clientY: 100 });
if (!api.getState().lastHoveredStructuralNode || api.getState().lastHoveredStructuralNode.id !== "front") {
  throw new Error("handleStructuralHover picked back node instead of frontmost z node");
}

console.log("P1_P2_UI_CHECKS_PASSED");
"""
        with tempfile.TemporaryDirectory() as tmpdir:
            html_file = pathlib.Path(tmpdir) / "dash.html"
            js_file = pathlib.Path(tmpdir) / "probe.js"
            html_file.write_text(self.html, encoding="utf-8")
            js_file.write_text(probe_js, encoding="utf-8")
            res = subprocess.run(
                [node_bin, str(js_file), str(html_file)],
                capture_output=True,
                text=True,
                encoding="utf-8",
                check=False,
            )
            self.assertEqual(res.returncode, 0, f"UI P1/P2 probe failed:\nSTDOUT: {res.stdout}\nSTDERR: {res.stderr}")
            self.assertIn("P1_P2_UI_CHECKS_PASSED", res.stdout)

    def test_webgl_structural_rendering_and_dom_hardening_in_node_harness(self):
        """Verify WebGL structural helpers, safe DOM construction, and null-prototype tab guards."""
        node_bin = shutil.which("node")
        if not node_bin:
            self.skipTest("Node.js not available for interactive DOM execution")

        probe_js = r"""
const fs = require("fs");
const html = fs.readFileSync(process.argv[2], "utf8");
const jsonMatch = html.match(/<script id="gtex-dashboard-data" type="application\/json">\s*([\s\S]*?)\s*<\/script>/);
const scriptMatches = [...html.matchAll(/<script(?![^>]*type="application\/json")[^>]*>([\s\S]*?)<\/script>/g)];
const appJs = scriptMatches[scriptMatches.length - 1][1];

const elements = {};
const glCalls = {
  drawArrays: [],
  vertexAttribPointer: [],
  bufferData: [],
  uniform1f: []
};
const ctx2dOps = {
  drawImage: [],
  fillRect: 0,
  stroke: 0,
  arc: 0,
  fillText: []
};

function makeMockWebGLContext() {
  return {
    VERTEX_SHADER: 0x8b31,
    FRAGMENT_SHADER: 0x8b30,
    COMPILE_STATUS: 0x8b81,
    LINK_STATUS: 0x8b82,
    ARRAY_BUFFER: 0x8892,
    DYNAMIC_DRAW: 0x88e8,
    FLOAT: 0x1406,
    LINES: 0x0001,
    POINTS: 0x0000,
    DEPTH_TEST: 0x0b71,
    LEQUAL: 0x0203,
    BLEND: 0x0be2,
    SRC_ALPHA: 0x0302,
    ONE_MINUS_SRC_ALPHA: 0x0303,
    COLOR_BUFFER_BIT: 0x4000,
    DEPTH_BUFFER_BIT: 0x0100,
    createShader(type) { return { type }; },
    shaderSource() {},
    compileShader() {},
    getShaderParameter() { return true; },
    createProgram() { return {}; },
    attachShader() {},
    linkProgram() {},
    getProgramParameter() { return true; },
    createBuffer() { return {}; },
    getAttribLocation(prog, name) { return { aPos: 0, aColor: 1, aSize: 2 }[name]; },
    getUniformLocation(prog, name) { return name; },
    viewport() {},
    clearColor() {},
    enable() {},
    depthFunc() {},
    blendFunc() {},
    clear() {},
    useProgram() {},
    bindBuffer() {},
    bufferData(target, data, usage) {
      glCalls.bufferData.push({ target, length: data.length, values: Array.from(data), usage });
    },
    enableVertexAttribArray() {},
    vertexAttribPointer(loc, size, type, normalized, stride, offset) {
      glCalls.vertexAttribPointer.push({ loc, size, type, normalized, stride, offset });
    },
    uniform1f(loc, val) {
      glCalls.uniform1f.push({ loc, val });
    },
    drawArrays(mode, first, count) {
      glCalls.drawArrays.push({ mode, first, count });
    }
  };
}

function makeClassList(initial = []) {
  const set = new Set(initial);
  return {
    add: (...cls) => cls.forEach(c => set.add(c)),
    remove: (...cls) => cls.forEach(c => set.delete(c)),
    contains: (c) => set.has(c)
  };
}

function mk(id, tag = "div") {
  let _text = "";
  const el = {
    id,
    tagName: tag.toUpperCase(),
    innerHTML: "",
    value: "",
    selected: false,
    className: "",
    style: {},
    width: 820,
    height: 480,
    attrs: {},
    children: [],
    classList: makeClassList(),
    get textContent() { return _text; },
    set textContent(val) {
      _text = String(val);
      this.children = [];
    },
    setAttribute(k, v) { this.attrs[k] = String(v); },
    getAttribute(k) { return this.attrs[k] || null; },
    addEventListener() {},
    appendChild(child) { this.children.push(child); return child; },
    removeChild() {},
    click() {},
    getBoundingClientRect() { return { left: 0, top: 0, width: 820, height: 480 }; },
    getContext(type) {
      if (type === "2d") {
        return {
          fillStyle: "",
          strokeStyle: "",
          lineWidth: 1,
          font: "",
          drawImage(src, x, y, w, h) { ctx2dOps.drawImage.push({ src, x, y, w, h }); },
          fillRect() { ctx2dOps.fillRect += 1; },
          beginPath() {},
          moveTo() {},
          lineTo() {},
          stroke() { ctx2dOps.stroke += 1; },
          arc() { ctx2dOps.arc += 1; },
          fill() {},
          fillText(txt) { ctx2dOps.fillText.push(txt); }
        };
      }
      if (type === "webgl" || type === "experimental-webgl") {
        return makeMockWebGLContext();
      }
      return null;
    }
  };
  elements[id] = el;
  return el;
}

function flattenText(node) {
  if (!node) return "";
  if (node.children && node.children.length > 0) {
    return node.children.map(flattenText).join("");
  }
  return node.textContent || "";
}

const idRe = /id="([^"]+)"/g;
let m;
while ((m = idRe.exec(html)) !== null) mk(m[1]);
mk("body", "body");
elements["gtex-dashboard-data"].textContent = jsonMatch[1];
elements["table-dataset-select"].value = "expression";
elements["physics-organ-filter"].value = "ALL";

global.window = { scrollX: 0, scrollY: 0, location: { protocol: "https:" }, addEventListener() {}, scrollTo() {} };
global.localStorage = { getItem() { return null; }, setItem() {} };
global.requestAnimationFrame = () => 1;
global.cancelAnimationFrame = () => {};
global.document = {
  documentElement: { classList: makeClassList(["dark"]), attrs: { "data-theme": "dark" }, setAttribute(k, v) { this.attrs[k] = String(v); }, getAttribute(k) { return this.attrs[k] || null; } },
  body: elements["body"],
  getElementById(id) { return elements[id] || null; },
  createElement(tag) { return mk("c_" + tag + "_" + Math.random(), tag); }
};

const api = new Function(appJs + `
  return {
    switchTab,
    renderTabView,
    toggleStructuralProjectionMode,
    updateStructuralSummaryDom,
    populateOrganFilterDropdown,
    updateDashboardData,
    getState: () => ({
      currentTab,
      structuralWebGLAvailable,
      structuralUseWebGL,
      structuralNodesCount: structuralNodes.length,
      structuralBondsCount: structuralBonds.length,
      TAB_RENDERERS,
      dirtyTabs
    })
  };
`)();

// 1. Verify WebGL structural rendering path & compositing onto 2D canvas
api.switchTab("structural");
let st = api.getState();
if (!st.structuralWebGLAvailable || !st.structuralUseWebGL) {
  throw new Error("Expected WebGL structural mode to be available and active");
}
if (elements["structural-renderer-badge"].textContent !== "RENDERER: WEBGL_HARDWARE + 3D_PROJECTION") {
  throw new Error("Unexpected WebGL renderer badge: " + elements["structural-renderer-badge"].textContent);
}
// initStructural3D draws once and then starts structuralLoop (which renders an initial auto-rotate frame)
const expectedFrames = 2;
if (glCalls.drawArrays.length !== expectedFrames * 2) {
  throw new Error("Expected " + (expectedFrames * 2) + " WebGL drawArrays calls, got " + glCalls.drawArrays.length);
}
for (let f = 0; f < expectedFrames; f++) {
  const linesCall = glCalls.drawArrays[f * 2];
  const pointsCall = glCalls.drawArrays[f * 2 + 1];
  if (linesCall.mode !== 0x0001 || linesCall.count !== st.structuralBondsCount * 2) {
    throw new Error("Unexpected gl.LINES drawArrays call: " + JSON.stringify(linesCall));
  }
  if (pointsCall.mode !== 0x0000 || pointsCall.count !== st.structuralNodesCount) {
    throw new Error("Unexpected gl.POINTS drawArrays call: " + JSON.stringify(pointsCall));
  }
}
if (glCalls.bufferData.length !== expectedFrames * 2 ||
    glCalls.bufferData[0].length !== st.structuralBondsCount * 2 * 7 ||
    glCalls.bufferData[1].length !== st.structuralNodesCount * 7) {
  throw new Error("Unexpected WebGL bufferData float lengths");
}
for (const batch of glCalls.bufferData) {
  for (let i = 0; i < batch.values.length; i += 7) {
    const z = batch.values[i + 2];
    if (!Number.isFinite(batch.values[i]) || !Number.isFinite(batch.values[i + 1]) || z < -0.99 || z > 0.99) {
      throw new Error("Invalid NDC vertex written by writeNdcVertex");
    }
  }
}
const attribSlice = glCalls.vertexAttribPointer.slice(0, 3);
if (attribSlice[0].stride !== 28 || attribSlice[0].offset !== 0 ||
    attribSlice[1].stride !== 28 || attribSlice[1].offset !== 12 ||
    attribSlice[2].stride !== 28 || attribSlice[2].offset !== 24) {
  throw new Error("Unexpected vertexAttribPointer stride/offsets: " + JSON.stringify(attribSlice));
}
if (glCalls.uniform1f.length !== expectedFrames * 4) {
  throw new Error("Expected " + (expectedFrames * 4) + " uniform1f calls, got " + glCalls.uniform1f.length);
}
for (let f = 0; f < expectedFrames; f++) {
  const base = f * 4;
  const uLineMode = glCalls.uniform1f[base];
  const uLineAlpha = glCalls.uniform1f[base + 1];
  const uPtMode = glCalls.uniform1f[base + 2];
  const uPtAlpha = glCalls.uniform1f[base + 3];
  if (uLineMode.loc !== "uPointMode" || uLineMode.val !== 0.0 ||
      uLineAlpha.loc !== "uAlpha" || Math.abs(uLineAlpha.val - 0.45) > 1e-6 ||
      uPtMode.loc !== "uPointMode" || uPtMode.val !== 1.0 ||
      uPtAlpha.loc !== "uAlpha" || uPtAlpha.val !== 1.0) {
    throw new Error("Unexpected WebGL uniform1f sequence: " + JSON.stringify(glCalls.uniform1f.slice(base, base + 4)));
  }
}
if (ctx2dOps.drawImage.length !== expectedFrames || ctx2dOps.drawImage[0].w !== 820 || ctx2dOps.drawImage[0].h !== 480) {
  throw new Error("Expected tryCompositeWebGLFrame to composite onto 2D canvas via drawImage");
}
if (!ctx2dOps.fillText.some(t => t.includes("WEBGL"))) {
  throw new Error("Expected WebGL HUD indicator in 2D canvas overlay");
}

// 2. Toggle WebGL off -> clean fallback to 2D software renderer
const drawsBeforeFallback = glCalls.drawArrays.length;
const compositesBeforeFallback = ctx2dOps.drawImage.length;
const fillRectsBeforeFallback = ctx2dOps.fillRect;
const strokesBeforeFallback = ctx2dOps.stroke;
const arcsBeforeFallback = ctx2dOps.arc;
api.toggleStructuralProjectionMode();
st = api.getState();
if (st.structuralUseWebGL !== false) {
  throw new Error("Expected structuralUseWebGL=false after toggle");
}
if (elements["structural-renderer-badge"].textContent !== "RENDERER: SOFTWARE_3D_FALLBACK") {
  throw new Error("Unexpected fallback badge: " + elements["structural-renderer-badge"].textContent);
}
if (glCalls.drawArrays.length !== drawsBeforeFallback || ctx2dOps.drawImage.length !== compositesBeforeFallback) {
  throw new Error("WebGL draw/composite should not execute when toggled off");
}
if (ctx2dOps.fillRect <= fillRectsBeforeFallback ||
    ctx2dOps.stroke < strokesBeforeFallback + st.structuralBondsCount + st.structuralNodesCount ||
    ctx2dOps.arc < arcsBeforeFallback + st.structuralNodesCount) {
  throw new Error("2D software fallback did not draw background, bonds, and nodes");
}
if (!ctx2dOps.fillText.some(t => t.includes("SOFTWARE_3D"))) {
  throw new Error("Expected SOFTWARE_3D HUD indicator when WebGL toggled off");
}

// Toggle WebGL back on -> WebGL compositing resumes
api.toggleStructuralProjectionMode();
if (glCalls.drawArrays.length !== drawsBeforeFallback + 2 || ctx2dOps.drawImage.length !== compositesBeforeFallback + 1) {
  throw new Error("WebGL rendering did not resume after toggling back on");
}

// 3. Safe DOM construction & input validation in updateStructuralSummaryDom and populateOrganFilterDropdown
api.updateStructuralSummaryDom(
  { chromosome: '<img src=x onerror=alert(1)>', start: 10, end: 20, strand: '+' },
  '<script>alert(1)</script>',
  NaN
);
const summaryEl = elements["structural-locus-summary"];
if (summaryEl.innerHTML !== "") {
  throw new Error("updateStructuralSummaryDom must not assign innerHTML");
}
if (summaryEl.children.length !== 3) {
  throw new Error("Expected 3 summary DOM rows, got " + summaryEl.children.length);
}
const rowTexts = summaryEl.children.map(flattenText);
if (!rowTexts[0].includes("<img src=x onerror=alert(1)>:10-20 (+)")) {
  throw new Error("Unexpected locus summary row text: " + rowTexts[0]);
}
if (!rowTexts[1].includes("0 cis-eQTLs, 0 Organ Anchors")) {
  throw new Error("Non-numeric counts were not coerced to 0: " + rowTexts[1]);
}
// Verify non-scalar / Symbol / whitespace count values fail closed to 0 without throwing
api.updateStructuralSummaryDom(
  { chromosome: "chr6", start: 1, end: 2, strand: "+" },
  [5],
  { valueOf: () => 9 }
);
if (!summaryEl.children.map(flattenText)[1].includes("0 cis-eQTLs, 0 Organ Anchors")) {
  throw new Error("Array/object count values were not rejected to 0");
}
api.updateStructuralSummaryDom(
  { chromosome: "chr6", start: 1, end: 2, strand: "+" },
  Symbol("bad"),
  "   "
);
if (!summaryEl.children.map(flattenText)[1].includes("0 cis-eQTLs, 0 Organ Anchors")) {
  throw new Error("Symbol/whitespace count values were not rejected to 0");
}

api.updateDashboardData({
  organ_systems: [{ name: '</option><script>alert(2)</script>', median_tpm: 1.0, max_tpm: 1.0, tissue_count: 'bad', tissues: [] }]
});
const selectEl = elements["physics-organ-filter"];
if (selectEl.innerHTML !== "") {
  throw new Error("populateOrganFilterDropdown must not assign innerHTML");
}
if (selectEl.children.length !== 2 || selectEl.children[1].tagName !== "OPTION") {
  throw new Error("Expected 2 option DOM nodes in physics-organ-filter");
}
if (selectEl.children[1].value !== '</option><script>alert(2)</script>' ||
    selectEl.children[1].textContent !== '</option><script>alert(2)</script> (0)') {
  throw new Error("Unexpected option node content: " + selectEl.children[1].textContent);
}

// 4. Null-prototype TAB_RENDERERS / dirtyTabs and key validation in switchTab / renderTabView
st = api.getState();
if (Object.getPrototypeOf(st.TAB_RENDERERS) !== null || Object.getPrototypeOf(st.dirtyTabs) !== null) {
  throw new Error("TAB_RENDERERS and dirtyTabs must be null-prototype objects");
}
api.switchTab("organs");
const expectedTabs = ["expression", "physics", "structural", "organs", "eqtls", "table"];
const invalidKeys = ["toString", "constructor", "__proto__", "unknown_tab"];
invalidKeys.forEach(badKey => {
  api.switchTab(badKey);
  api.renderTabView(badKey);
});
st = api.getState();
if (st.currentTab !== "organs") {
  throw new Error("Invalid tabId mutated currentTab: " + st.currentTab);
}
const actualKeys = Object.keys(st.dirtyTabs);
if (actualKeys.length !== expectedTabs.length ||
    expectedTabs.some(k => !actualKeys.includes(k)) ||
    invalidKeys.some(k => k in st.dirtyTabs)) {
  throw new Error("Invalid tabId polluted dirtyTabs: " + JSON.stringify(actualKeys));
}

console.log("WEBGL_AND_DOM_HARDENING_VERIFIED");
"""
        with tempfile.TemporaryDirectory() as tmpdir:
            html_file = pathlib.Path(tmpdir) / "webgl_dash.html"
            js_file = pathlib.Path(tmpdir) / "webgl_probe.js"
            html_file.write_text(self.html, encoding="utf-8")
            js_file.write_text(probe_js, encoding="utf-8")
            res = subprocess.run(
                [node_bin, str(js_file), str(html_file)],
                capture_output=True,
                text=True,
                encoding="utf-8",
                check=False,
            )
            self.assertEqual(res.returncode, 0, f"WebGL/DOM probe failed:\nSTDOUT: {res.stdout}\nSTDERR: {res.stderr}")
            self.assertIn("WEBGL_AND_DOM_HARDENING_VERIFIED", res.stdout)


if __name__ == "__main__":
    unittest.main()
