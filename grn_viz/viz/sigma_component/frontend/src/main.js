import "./styles.css";

import Graph from "graphology";
import forceAtlas2 from "graphology-layout-forceatlas2";
import Sigma from "sigma";
import { createEdgeArrowProgram } from "sigma/rendering";
import { createEdgeCurveProgram } from "@sigma/edge-curve";
import { createEdgeBarProgram } from "./edgeBarProgram.js";

// --- Minimal Streamlit Component v1 postMessage bridge (no extra deps) ---
function sendToStreamlit(type, data = {}) {
  window.parent.postMessage(
    {
      isStreamlitMessage: true,
      type,
      ...data,
    },
    "*"
  );
}

let eventSeq = 0;
function emitValue(payload) {
  eventSeq += 1;
  sendToStreamlit("streamlit:setComponentValue", {
    value: { ...payload, seq: eventSeq },
    dataType: "json",
  });
}

// --- DOM references ---
const rootEl = document.getElementById("grn-root");
const containerEl = document.getElementById("sigma-container");
const tooltipEl = document.getElementById("grn-tooltip");
const statusEl = document.getElementById("grn-status");
const searchEl = document.getElementById("grn-search");
const fa2Btn = document.getElementById("btn-fa2");
const zoomInBtn = document.getElementById("btn-zoom-in");
const zoomOutBtn = document.getElementById("btn-zoom-out");
const fitBtn = document.getElementById("btn-fit");
const clearBtn = document.getElementById("btn-clear");

const legActEl = document.getElementById("leg-act");
const legInhEl = document.getElementById("leg-inh");
const legUnkEl = document.getElementById("leg-unk");
const legConfEl = document.getElementById("leg-conf");

// --- State ---
let graph = new Graph({ multi: true, allowSelfLoops: true, type: "directed" });
let renderer = null;
let fa2Timer = null;
let lastGraphSignature = "";
let hoveredNode = null;
let hoveredEdge = null;
let selectedNode = null;
let selectedEdgePair = null; // [source, target]
let isDarkTheme = false;

const edgeProgramClasses = {
  arrow: createEdgeArrowProgram({
    lengthToThicknessRatio: 2.6,
    widenessToThicknessRatio: 2.0,
  }),
  bar: createEdgeBarProgram({
    lengthToThicknessRatio: 0.9,
    widenessToThicknessRatio: 3.6,
  }),
  unknown: createEdgeArrowProgram({
    lengthToThicknessRatio: 1.5,
    widenessToThicknessRatio: 1.2,
  }),
  curved_arrow: createEdgeCurveProgram({
    arrowHead: {
      extremity: "target",
      lengthToThicknessRatio: 2.5,
      widenessToThicknessRatio: 2.0,
    },
  }),
  curved_bar: createEdgeCurveProgram({
    arrowHead: {
      extremity: "target",
      lengthToThicknessRatio: 0.85,
      widenessToThicknessRatio: 3.6,
    },
  }),
  curved_unknown: createEdgeCurveProgram({
    arrowHead: null,
  }),
};

function applyTheme(theme) {
  if (!theme) return;
  isDarkTheme = theme.base === "dark";
  const r = document.documentElement.style;
  if (theme.backgroundColor) r.setProperty("--grn-bg", theme.backgroundColor);
  if (theme.secondaryBackgroundColor) r.setProperty("--grn-surface", theme.secondaryBackgroundColor);
  if (theme.textColor) r.setProperty("--grn-text", theme.textColor);
  if (theme.primaryColor) r.setProperty("--grn-accent", theme.primaryColor);
  r.setProperty("--grn-border", isDarkTheme ? "#334155" : "#e2e8f0");
  r.setProperty("--grn-muted", isDarkTheme ? "#cbd5e1" : "#475569");
}

function updateLegendColors(colors) {
  if (!colors) return;
  if (colors.activation) legActEl.style.background = colors.activation;
  if (colors.inhibition) {
    legInhEl.style.background = colors.inhibition;
    legInhEl.style.borderRightColor = colors.inhibition;
  }
  if (colors.unknown) legUnkEl.style.background = colors.unknown;
  if (colors.conflict_act && colors.conflict_inh) {
    legConfEl.style.background = `linear-gradient(90deg, ${colors.conflict_act} 50%, ${colors.conflict_inh} 50%)`;
  }
}

function dimColor() {
  return isDarkTheme ? "#334155" : "#e2e8f0";
}

function stopFA2() {
  if (fa2Timer !== null) {
    window.clearInterval(fa2Timer);
    fa2Timer = null;
  }
  fa2Btn.classList.remove("active");
  fa2Btn.textContent = "ForceAtlas2";
}

function startFA2() {
  if (graph.order < 2) return;
  stopFA2();
  fa2Btn.classList.add("active");
  fa2Btn.textContent = "Stop Layout";
  let ticks = 0;
  const maxTicks = 120;
  const inferred = forceAtlas2.inferSettings(graph);
  const settings = {
    ...inferred,
    barnesHutOptimize: graph.order > 120,
    scalingRatio: Math.max(2, inferred.scalingRatio || 4),
    gravity: 1.0,
    slowDown: 4,
  };
  fa2Timer = window.setInterval(() => {
    forceAtlas2.assign(graph, { iterations: 2, settings });
    ticks += 1;
    if (ticks >= maxTicks) {
      stopFA2();
    }
  }, 30);
}

function showTooltip(text, x, y) {
  tooltipEl.textContent = text;
  tooltipEl.hidden = false;
  const rect = rootEl.getBoundingClientRect();
  const clampedX = Math.min(Math.max(10, x + 14), rect.width - 260);
  const clampedY = Math.min(Math.max(52, y + 48), rect.height - 120);
  tooltipEl.style.left = `${clampedX}px`;
  tooltipEl.style.top = `${clampedY}px`;
}

function hideTooltip() {
  tooltipEl.hidden = true;
}

function buildRenderer() {
  if (renderer) {
    renderer.kill();
    renderer = null;
  }

  renderer = new Sigma(graph, containerEl, {
    allowInvalidContainer: true,
    enableEdgeEvents: true,
    renderEdgeLabels: false,
    labelDensity: 0.14,
    labelGridCellSize: 80,
    labelRenderedSizeThreshold: 6,
    labelColor: { color: isDarkTheme ? "#f1f5f9" : "#0f172a" },
    defaultEdgeColor: "#94a3b8",
    edgeProgramClasses,
    nodeReducer(node, data) {
      const res = { ...data };
      const activeTerm = searchEl.value.trim().toUpperCase();
      if (activeTerm && node.toUpperCase().includes(activeTerm)) {
        res.highlighted = true;
        res.zIndex = 2;
        return res;
      }

      if (hoveredNode) {
        if (node === hoveredNode || graph.areNeighbors(node, hoveredNode)) {
          res.zIndex = 2;
          res.highlighted = node === hoveredNode;
        } else {
          res.color = dimColor();
          res.label = "";
        }
        return res;
      }

      if (hoveredEdge && graph.hasEdge(hoveredEdge)) {
        const src = graph.source(hoveredEdge);
        const tgt = graph.target(hoveredEdge);
        if (node === src || node === tgt) {
          res.zIndex = 2;
          res.highlighted = true;
        } else {
          res.color = dimColor();
          res.label = "";
        }
        return res;
      }

      if (selectedNode && node === selectedNode) {
        res.highlighted = true;
        res.zIndex = 2;
      } else if (
        selectedEdgePair &&
        (node === selectedEdgePair[0] || node === selectedEdgePair[1])
      ) {
        res.highlighted = true;
        res.zIndex = 2;
      }
      return res;
    },
    edgeReducer(edge, data) {
      const res = { ...data };
      if (hoveredNode) {
        const src = graph.source(edge);
        const tgt = graph.target(edge);
        if (src !== hoveredNode && tgt !== hoveredNode) {
          res.color = dimColor();
          res.hidden = graph.size > 400;
        } else {
          res.zIndex = 2;
        }
        return res;
      }
      if (hoveredEdge) {
        if (edge === hoveredEdge) {
          res.size = (data.size || 1.8) + 1.4;
          res.zIndex = 3;
        } else {
          res.color = dimColor();
          res.hidden = graph.size > 500;
        }
        return res;
      }
      if (
        selectedEdgePair &&
        data.pair_source === selectedEdgePair[0] &&
        data.pair_target === selectedEdgePair[1]
      ) {
        res.size = Math.max((data.size || 1.8) + 1.2, 3.0);
        res.zIndex = 3;
      }
      return res;
    },
  });

  renderer.on("enterNode", ({ node, event }) => {
    hoveredNode = node;
    const d = graph.getNodeAttributes(node);
    showTooltip(
      `${node}\nType: ${d.molecule_type}\nIn: ${d.in_degree} | Out: ${d.out_degree}`,
      event.x,
      event.y
    );
    renderer.refresh();
  });

  renderer.on("leaveNode", () => {
    hoveredNode = null;
    hideTooltip();
    renderer.refresh();
  });

  renderer.on("enterEdge", ({ edge, event }) => {
    hoveredEdge = edge;
    const d = graph.getEdgeAttributes(edge);
    const conflictNote = d.has_conflict ? " [CONFLICT]" : "";
    showTooltip(
      `${d.pair_source} -> ${d.pair_target}${conflictNote}\nConsensus: ${d.consensus}\nCounts (+/-/0): ${d.activation_count}/${d.inhibition_count}/${d.unknown_count}\nDBs: ${(d.databases || []).join(", ")}\nRefs: ${d.ref_count} (click to inspect)`,
      event.x,
      event.y
    );
    renderer.refresh();
  });

  renderer.on("leaveEdge", () => {
    hoveredEdge = null;
    hideTooltip();
    renderer.refresh();
  });

  renderer.on("clickEdge", ({ edge }) => {
    const d = graph.getEdgeAttributes(edge);
    selectedNode = null;
    selectedEdgePair = [d.pair_source, d.pair_target];
    renderer.refresh();
    emitValue({
      event: "edge_click",
      source: d.pair_source,
      target: d.pair_target,
    });
  });

  renderer.on("clickNode", ({ node }) => {
    selectedNode = node;
    selectedEdgePair = null;
    renderer.refresh();
    emitValue({
      event: "node_click",
      node,
    });
  });

  renderer.on("clickStage", () => {
    if (selectedNode || selectedEdgePair) {
      selectedNode = null;
      selectedEdgePair = null;
      renderer.refresh();
      emitValue({ event: "clear" });
    }
  });
}

function loadPayload(payload) {
  updateLegendColors(payload.colors);
  selectedNode = null;
  selectedEdgePair = null;

  const nodes = payload.nodes || [];
  const edges = payload.edges || [];
  const sig = `${payload.layout}:${payload.palette}:${nodes.length}:${edges.length}:${nodes
    .slice(0, 8)
    .map((n) => n.key)
    .join(",")}:${edges
    .slice(0, 8)
    .map((e) => e.key)
    .join(",")}`;

  // Sync external selection highlights and node colors (e.g. TF activity overlay)
  // without resetting camera or ForceAtlas2 positions.
  for (const n of nodes) {
    if (n.is_selected) selectedNode = n.key;
    if (graph.hasNode(n.key) && n.color) {
      graph.setNodeAttribute(n.key, "color", n.color);
    }
  }
  for (const e of edges) {
    if (e.is_selected) selectedEdgePair = [e.pair_source, e.pair_target];
  }

  if (sig === lastGraphSignature && renderer) {
    renderer.refresh();
    return;
  }

  stopFA2();
  lastGraphSignature = sig;
  graph = new Graph({ multi: true, allowSelfLoops: true, type: "directed" });

  for (const n of nodes) {
    if (!graph.hasNode(n.key)) {
      graph.addNode(n.key, {
        label: n.label,
        x: n.x,
        y: n.y,
        size: n.size,
        color: n.color,
        molecule_type: n.molecule_type,
        in_degree: n.in_degree,
        out_degree: n.out_degree,
      });
    }
  }

  for (const e of edges) {
    if (graph.hasNode(e.source) && graph.hasNode(e.target) && !graph.hasEdge(e.key)) {
      graph.addEdgeWithKey(e.key, e.source, e.target, {
        type: e.type,
        curvature: e.curvature || 0,
        color: e.color,
        size: e.size,
        pair_source: e.pair_source,
        pair_target: e.pair_target,
        consensus: e.consensus,
        has_conflict: e.has_conflict,
        activation_count: e.activation_count,
        inhibition_count: e.inhibition_count,
        unknown_count: e.unknown_count,
        databases: e.databases,
        ref_count: e.ref_count,
        sign_role: e.sign_role,
      });
    }
  }

  statusEl.textContent = `${payload.visible_nodes || graph.order} nodes · ${
    payload.visible_edges || graph.size
  } pairs${payload.truncated ? " (truncated)" : ""}`;

  buildRenderer();
}

// --- Toolbar listeners ---
fa2Btn.addEventListener("click", () => {
  if (fa2Timer !== null) {
    stopFA2();
  } else {
    startFA2();
  }
});

zoomInBtn.addEventListener("click", () => {
  renderer?.getCamera().animatedZoom({ duration: 220 });
});

zoomOutBtn.addEventListener("click", () => {
  renderer?.getCamera().animatedUnzoom({ duration: 220 });
});

fitBtn.addEventListener("click", () => {
  renderer?.getCamera().animatedReset({ duration: 250 });
});

clearBtn.addEventListener("click", () => {
  searchEl.value = "";
  selectedNode = null;
  selectedEdgePair = null;
  hoveredNode = null;
  hoveredEdge = null;
  hideTooltip();
  renderer?.refresh();
  emitValue({ event: "clear" });
});

searchEl.addEventListener("input", () => {
  const q = searchEl.value.trim().toUpperCase();
  renderer?.refresh();
  if (q && renderer) {
    const match = graph.nodes().find((n) => n.toUpperCase() === q)
      || graph.nodes().find((n) => n.toUpperCase().includes(q));
    if (match) {
      const pos = renderer.getNodeDisplayData(match);
      if (pos) {
        renderer.getCamera().animate({ x: pos.x, y: pos.y, ratio: 0.45 }, { duration: 300 });
      }
    }
  }
});

// --- Streamlit lifecycle ---
window.addEventListener("message", (event) => {
  if (!event.data || event.data.type !== "streamlit:render") return;
  const args = event.data.args || {};
  applyTheme(event.data.theme);
  const height = Number(args.height) || 640;
  rootEl.style.height = `${height}px`;
  if (args.payload) {
    loadPayload(args.payload);
  }
  sendToStreamlit("streamlit:setFrameHeight", { height: height + 6 });
});

sendToStreamlit("streamlit:componentReady", { apiVersion: 1 });
sendToStreamlit("streamlit:setFrameHeight", { height: 646 });
