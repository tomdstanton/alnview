// Unified vanilla JS MSA engine powering both AnyWidget (marimo) and standalone HTML files.

const PALETTES = {
  zappo: {
    aa: {
      A: "rgba(59,130,246,0.28)", I: "rgba(59,130,246,0.28)", L: "rgba(59,130,246,0.28)",
      M: "rgba(59,130,246,0.28)", F: "rgba(59,130,246,0.28)", W: "rgba(59,130,246,0.28)",
      V: "rgba(59,130,246,0.28)",
      K: "rgba(249,115,22,0.32)", R: "rgba(249,115,22,0.32)", H: "rgba(249,115,22,0.32)",
      D: "rgba(168,85,247,0.30)", E: "rgba(168,85,247,0.30)",
      S: "rgba(16,185,129,0.28)", T: "rgba(16,185,129,0.28)", N: "rgba(16,185,129,0.28)",
      Q: "rgba(16,185,129,0.28)",
      C: "rgba(234,179,8,0.34)", G: "rgba(234,179,8,0.34)", P: "rgba(234,179,8,0.34)",
      Y: "rgba(20,184,166,0.32)",
    },
    nt: {
      A: "rgba(16,185,129,0.30)",
      C: "rgba(59,130,246,0.30)",
      G: "rgba(234,179,8,0.32)",
      T: "rgba(239,68,68,0.30)",
      U: "rgba(239,68,68,0.30)",
    },
  },
  clustal: {
    aa: {
      A: "rgba(96,165,250,0.32)", I: "rgba(96,165,250,0.32)", L: "rgba(96,165,250,0.32)",
      M: "rgba(96,165,250,0.32)", F: "rgba(96,165,250,0.32)", W: "rgba(96,165,250,0.32)",
      V: "rgba(96,165,250,0.32)", C: "rgba(244,114,182,0.32)",
      K: "rgba(239,68,68,0.32)", R: "rgba(239,68,68,0.32)",
      E: "rgba(192,132,252,0.32)", D: "rgba(192,132,252,0.32)",
      N: "rgba(34,197,94,0.30)", Q: "rgba(34,197,94,0.30)", S: "rgba(34,197,94,0.30)",
      T: "rgba(34,197,94,0.30)",
      G: "rgba(251,146,60,0.34)", P: "rgba(250,204,21,0.36)",
      H: "rgba(45,212,191,0.32)", Y: "rgba(45,212,191,0.32)",
    },
    nt: {
      A: "rgba(34,197,94,0.30)", C: "rgba(59,130,246,0.30)",
      G: "rgba(245,158,11,0.32)", T: "rgba(239,68,68,0.30)", U: "rgba(239,68,68,0.30)",
    },
  },
  hydrophobicity: {
    aa: {
      I: "rgba(239,68,68,0.38)", V: "rgba(239,68,68,0.35)", L: "rgba(239,68,68,0.32)",
      F: "rgba(249,115,22,0.32)", C: "rgba(249,115,22,0.28)", M: "rgba(245,158,11,0.28)",
      A: "rgba(234,179,8,0.25)", G: "rgba(148,163,184,0.18)", T: "rgba(56,189,248,0.20)",
      S: "rgba(56,189,248,0.22)", W: "rgba(56,189,248,0.22)", Y: "rgba(59,130,246,0.24)",
      P: "rgba(59,130,246,0.26)", H: "rgba(59,130,246,0.30)", E: "rgba(37,99,235,0.32)",
      Q: "rgba(37,99,235,0.32)", D: "rgba(37,99,235,0.34)", N: "rgba(37,99,235,0.34)",
      K: "rgba(29,78,216,0.36)", R: "rgba(29,78,216,0.38)",
    },
    nt: {
      G: "rgba(239,68,68,0.30)", C: "rgba(249,115,22,0.28)",
      A: "rgba(59,130,246,0.28)", T: "rgba(56,189,248,0.28)", U: "rgba(56,189,248,0.28)",
    },
  },
  mismatch: { aa: {}, nt: {} },
  none: { aa: {}, nt: {} },
};

function esc(str) {
  return String(str ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function computeConsensusAndConservation(seqs, width) {
  const cons = new Array(width);
  const stats = new Array(width);
  for (let c = 0; c < width; c++) {
    const counts = new Map();
    let nonGap = 0;
    for (let r = 0; r < seqs.length; r++) {
      const ch = seqs[r]?.[c] || "-";
      if (ch !== "-" && ch !== ".") {
        nonGap++;
        counts.set(ch, (counts.get(ch) || 0) + 1);
      }
    }
    if (nonGap === 0) {
      cons[c] = "-";
      stats[c] = { frac: 0, modal: "-", breakdown: "all gaps" };
      continue;
    }
    const sorted = [...counts.entries()].sort((a, b) => b[1] - a[1]);
    cons[c] = sorted[0][0];
    const frac = sorted[0][1] / seqs.length;
    const breakdown = sorted
      .slice(0, 3)
      .map(([k, v]) => `${k}:${v}`)
      .join(", ");
    stats[c] = { frac, modal: sorted[0][0], breakdown };
  }
  return { consensus: cons.join(""), stats };
}

function ungappedPosAt(seq, colIdx) {
  if (!seq || colIdx < 0 || colIdx >= seq.length || seq[colIdx] === "-" || seq[colIdx] === ".") {
    return null;
  }
  let n = 0;
  for (let i = 0; i <= colIdx; i++) {
    if (seq[i] !== "-" && seq[i] !== ".") n++;
  }
  return n;
}

function createStoreFromModel(model) {
  return {
    get: (k) => model.get(k),
    setMany: (patch) => {
      for (const [k, v] of Object.entries(patch)) {
        model.set(k, v);
      }
      model.save_changes();
    },
    on: (key, cb) => model.on(`change:${key}`, cb),
  };
}

function createLocalStore(initial) {
  const state = { ...initial };
  const listeners = new Map();
  return {
    get: (k) => state[k],
    setMany: (patch) => {
      const changed = [];
      for (const [k, v] of Object.entries(patch)) {
        state[k] = v;
        changed.push(k);
      }
      for (const k of changed) {
        for (const fn of listeners.get(k) || []) fn();
      }
    },
    on: (key, cb) => {
      if (!listeners.has(key)) listeners.set(key, []);
      listeners.get(key).push(cb);
    },
  };
}

function mountViewer(el, store) {
  el.innerHTML = "";
  const root = document.createElement("div");
  root.className = "sqv-root";

  const toolbar = document.createElement("div");
  toolbar.className = "sqv-toolbar";

  const scrollBox = document.createElement("div");
  scrollBox.className = "sqv-scroll";

  const tooltip = document.createElement("div");
  tooltip.className = "sqv-tooltip";

  root.appendChild(toolbar);
  root.appendChild(scrollBox);
  root.appendChild(tooltip);
  el.appendChild(root);

  let lastClickedRowIdx = -1;
  let dragStartCol = null;
  let copyTimer = null;
  let copyLabel = "Copy FASTA";
  let cachedComputed = null;

  function activeMolecule(payload) {
    const req = store.get("molecule");
    const hasAa = Boolean(payload?.refAa);
    const hasNt = Boolean(payload?.refNt);
    if (req === "aa" && hasAa) return "aa";
    if (req === "nt" && hasNt) return "nt";
    return hasAa ? "aa" : "nt";
  }

  function resolveAlignmentView() {
    const payload = store.get("payload") || { rows: [] };
    const mol = activeMolecule(payload);
    const rows = payload.rows || [];
    const rawSeqs = rows.map((r) => (mol === "aa" ? r.aa : r.nt) || "");
    const pinnedRefSeq = (mol === "aa" ? payload.refAa : payload.refNt) || rawSeqs[0] || "";
    const width = pinnedRefSeq.length;
    const { consensus, stats } = computeConsensusAndConservation(
      rawSeqs.length ? rawSeqs : [pinnedRefSeq],
      width
    );

    const refChoice = store.get("reference_id") || "__pinned__";
    let refLabel = payload.refId || "reference";
    let refSeq = pinnedRefSeq;
    if (refChoice === "__consensus__") {
      refLabel = "Consensus";
      refSeq = consensus;
    } else if (refChoice !== "__pinned__") {
      const idx = rows.findIndex((r) => r.id === refChoice);
      if (idx >= 0) {
        refLabel = rows[idx].id;
        refSeq = rawSeqs[idx];
      }
    }

    const q = (store.get("search_query") || "").trim().toLowerCase();
    const visible = [];
    for (let i = 0; i < rows.length; i++) {
      const r = rows[i];
      const seq = rawSeqs[i];
      if (!q) {
        visible.push({ row: r, seq });
      } else {
        const hay = `${r.id} ${(r.badges || []).join(" ")} ${r.variants || ""} ${seq}`.toLowerCase();
        if (hay.includes(q)) visible.push({ row: r, seq });
      }
    }

    cachedComputed = { payload, mol, width, refChoice, refLabel, refSeq, stats, visible, totalRows: rows.length };
    return cachedComputed;
  }

  function renderSeqCells(seq, refSeq, isRef, mol, diffOnly, paletteName, colRange) {
    const palGroup = PALETTES[paletteName] || PALETTES.zappo;
    const pal = mol === "aa" ? palGroup.aa : palGroup.nt;
    const L = refSeq.length;
    const [cLo, cHi] = colRange.length === 2 ? colRange : [-1, -1];
    const parts = new Array(L);

    for (let i = 0; i < L; i++) {
      const ch = seq[i] || "-";
      const rCh = refSeq[i] || "-";
      const col1 = i + 1;
      const colSel = col1 >= cLo && col1 <= cHi ? " is-col-sel" : "";

      if (ch === "-" || ch === ".") {
        parts[i] = `<span class="sqv-c is-gap${colSel}" data-c="${i}">${ch}</span>`;
      } else if (ch === "*") {
        const isPremature = i < L - 1;
        const style = isPremature
          ? "background:rgba(220,38,38,0.86);color:#fff;font-weight:700;"
          : "background:rgba(100,116,139,0.26);";
        parts[i] = `<span class="sqv-c${colSel}" data-c="${i}" style="${style}">*</span>`;
      } else if (!isRef && diffOnly && ch === rCh) {
        parts[i] = `<span class="sqv-c is-dot${colSel}" data-c="${i}">·</span>`;
      } else {
        const isVar = !isRef && ch !== rCh;
        let bg = "";
        if (paletteName === "mismatch") {
          bg = isVar ? "rgba(245,158,11,0.36)" : "";
        } else if (paletteName !== "none") {
          bg = pal[ch.toUpperCase()] || "rgba(148,163,184,0.20)";
        }
        const style = bg ? ` style="background:${bg};"` : "";
        parts[i] = `<span class="sqv-c${isVar ? " is-var" : ""}${colSel}" data-c="${i}"${style}>${esc(ch)}</span>`;
      }
    }
    return parts.join("");
  }

  function renderToolbar(view) {
    const { payload, mol, width, refChoice, visible, totalRows } = view;
    const hasBothMol = Boolean(payload?.refAa && payload?.refNt);
    const diffOnly = Boolean(store.get("diff_only"));
    const paletteName = store.get("palette") || "zappo";
    const selIds = store.get("selected_ids") || [];
    const selCols = store.get("selected_cols") || [];
    const query = store.get("search_query") || "";

    const refOptions = [
      `<option value="__pinned__"${refChoice === "__pinned__" ? " selected" : ""}>Pinned (${esc(payload.refId || "ref")})</option>`,
      `<option value="__consensus__"${refChoice === "__consensus__" ? " selected" : ""}>Consensus</option>`,
      ...(payload.rows || []).slice(0, 200).map(
        (r) => `<option value="${esc(r.id)}"${refChoice === r.id ? " selected" : ""}>${esc(r.id)}</option>`
      ),
    ].join("");

    toolbar.innerHTML = `
      ${
        hasBothMol
          ? `<div class="sqv-seg" role="group" aria-label="Molecule">
               <button type="button" data-act="mol-aa" class="${mol === "aa" ? "is-active" : ""}">AA</button>
               <button type="button" data-act="mol-nt" class="${mol === "nt" ? "is-active" : ""}">NT</button>
             </div>`
          : ""
      }
      <div class="sqv-seg" role="group" aria-label="Display mode">
        <button type="button" data-act="mode-diff" class="${diffOnly ? "is-active" : ""}">Diff (·)</button>
        <button type="button" data-act="mode-full" class="${!diffOnly ? "is-active" : ""}">Full</button>
      </div>
      <label class="sqv-field">Ref
        <select class="sqv-select" data-act="ref-select">${refOptions}</select>
      </label>
      <label class="sqv-field">Colors
        <select class="sqv-select" data-act="pal-select">
          <option value="zappo"${paletteName === "zappo" ? " selected" : ""}>Zappo</option>
          <option value="clustal"${paletteName === "clustal" ? " selected" : ""}>Clustal</option>
          <option value="hydrophobicity"${paletteName === "hydrophobicity" ? " selected" : ""}>Hydrophobicity</option>
          <option value="mismatch"${paletteName === "mismatch" ? " selected" : ""}>Mismatch only</option>
          <option value="none"${paletteName === "none" ? " selected" : ""}>Monochrome</option>
        </select>
      </label>
      <input type="search" class="sqv-input" data-act="search" placeholder="Filter ID / motif / fs…" value="${esc(query)}" />
      <button type="button" class="sqv-btn" data-act="copy-fasta">${esc(copyLabel)}</button>
      ${selIds.length ? `<button type="button" class="sqv-pill" data-act="clear-rows" title="Clear selected rows">${selIds.length} seqs ×</button>` : ""}
      ${selCols.length === 2 ? `<button type="button" class="sqv-pill" data-act="clear-cols" title="Clear selected columns">Cols ${selCols[0]}–${selCols[1]} ×</button>` : ""}
      <span class="sqv-stats">${visible.length}/${totalRows} seqs · ${width} ${mol === "aa" ? "aa" : "bp"}</span>
    `;
  }

  function renderGrid(view) {
    const { payload, mol, width, refChoice, refLabel, refSeq, stats, visible } = view;
    const diffOnly = Boolean(store.get("diff_only"));
    const paletteName = store.get("palette") || "zappo";
    const selSet = new Set(store.get("selected_ids") || []);
    const selCols = store.get("selected_cols") || [];
    const maxH = store.get("max_height") || 520;
    scrollBox.style.maxHeight = `${maxH}px`;

    // Position ruler cells (tick marks at 1 and multiples of 10)
    const rulerMarks = new Array(width).fill(" ");
    for (let pos = 1; pos <= width; pos++) {
      if (pos === 1 || pos % 10 === 0) {
        const s = String(pos);
        if (pos - 1 + s.length <= width) {
          for (let k = 0; k < s.length; k++) rulerMarks[pos - 1 + k] = s[k];
        }
      }
    }
    const [cLo, cHi] = selCols.length === 2 ? selCols : [-1, -1];
    const rulerSpans = rulerMarks
      .map((ch, i) => {
        const hi = i + 1 >= cLo && i + 1 <= cHi ? " is-col-sel" : "";
        return `<span class="sqv-c${hi}" data-c="${i}">${ch === " " ? "&nbsp;" : ch}</span>`;
      })
      .join("");

    const consBars = stats
      .map((st, i) => {
        const hPct = Math.max(8, Math.round(st.frac * 100));
        const hi = i + 1 >= cLo && i + 1 <= cHi ? " is-col-sel" : "";
        return `<span class="sqv-cbar-wrap${hi}" data-c="${i}"><span class="sqv-cbar" style="height:${hPct}%;"></span></span>`;
      })
      .join("");

    const metaLabel = payload.metaLabel || "";
    const bodyRows = visible
      .map(({ row, seq }, vIdx) => {
        const isSel = selSet.has(row.id);
        const isPinned = refChoice === row.id;
        const badgesHtml = (row.badges || [])
          .map((b) => `<span class="sqv-badge">${esc(b)}</span>`)
          .join("");
        return `<tr class="sqv-row${isSel ? " is-selected" : ""}" data-row-id="${esc(row.id)}" data-vidx="${vIdx}">
          <td class="sqv-sticky-left">
            <div class="sqv-id-wrap">
              <span class="sqv-id-main">
                <button type="button" class="sqv-pin${isPinned ? " is-ref" : ""}" data-pin-id="${esc(row.id)}" title="Set ${esc(row.id)} as reference">📌</button>
                <span class="sqv-row-label">${esc(row.id)}</span>
                ${badgesHtml}
              </span>
              ${row.meta ? `<span class="sqv-meta">${esc(row.meta)}</span>` : ""}
            </div>
          </td>
          <td class="sqv-seq-td">${renderSeqCells(seq, refSeq, false, mol, diffOnly, paletteName, selCols)}</td>
        </tr>`;
      })
      .join("");

    scrollBox.innerHTML = `
      <table class="sqv-table">
        <thead>
          <tr class="sqv-ruler-row" data-header-drag="1">
            <td class="sqv-sticky-left">
              <div class="sqv-id-wrap">
                <span>Position</span>
                <span class="sqv-meta">${esc(metaLabel)}</span>
              </div>
            </td>
            <td class="sqv-seq-td">${rulerSpans}</td>
          </tr>
          <tr class="sqv-cons-row" data-header-drag="1">
            <td class="sqv-sticky-left">
              <div class="sqv-id-wrap">
                <span class="sqv-meta">Conservation</span>
                <span class="sqv-meta">drag cols</span>
              </div>
            </td>
            <td class="sqv-seq-td">${consBars}</td>
          </tr>
          <tr class="sqv-ref-row" data-is-ref-row="1">
            <td class="sqv-sticky-left">
              <div class="sqv-id-wrap">
                <span>${esc(refLabel)}</span>
                <span class="sqv-meta">ref</span>
              </div>
            </td>
            <td class="sqv-seq-td">${renderSeqCells(refSeq, refSeq, true, mol, diffOnly, paletteName, selCols)}</td>
          </tr>
        </thead>
        <tbody>${bodyRows}</tbody>
      </table>
    `;
  }

  function updateAll({ preserveSearchFocus = false } = {}) {
    const view = resolveAlignmentView();
    if (!preserveSearchFocus) {
      renderToolbar(view);
    } else {
      const statsEl = toolbar.querySelector(".sqv-stats");
      if (statsEl) {
        statsEl.textContent = `${view.visible.length}/${view.totalRows} seqs · ${view.width} ${view.mol === "aa" ? "aa" : "bp"}`;
      }
    }
    renderGrid(view);
  }

  // Toolbar interactions
  toolbar.addEventListener("click", (e) => {
    const btn = e.target.closest("button[data-act]");
    if (!btn) return;
    const act = btn.dataset.act;
    if (act === "mol-aa") store.setMany({ molecule: "aa", selected_cols: [] });
    else if (act === "mol-nt") store.setMany({ molecule: "nt", selected_cols: [] });
    else if (act === "mode-diff") store.setMany({ diff_only: true });
    else if (act === "mode-full") store.setMany({ diff_only: false });
    else if (act === "clear-rows") store.setMany({ selected_ids: [] });
    else if (act === "clear-cols") store.setMany({ selected_cols: [] });
    else if (act === "copy-fasta") {
      const view = cachedComputed || resolveAlignmentView();
      const selSet = new Set(store.get("selected_ids") || []);
      const chosen = selSet.size ? view.visible.filter((v) => selSet.has(v.row.id)) : view.visible;
      const selCols = store.get("selected_cols") || [];
      const [lo, hi] = selCols.length === 2 ? [selCols[0] - 1, selCols[1]] : [0, view.width];
      const fasta = chosen
        .map(({ row, seq }) => `>${row.id}${selCols.length === 2 ? `:${selCols[0]}-${selCols[1]}` : ""}\n${seq.slice(lo, hi)}`)
        .join("\n");
      if (navigator.clipboard?.writeText) {
        navigator.clipboard.writeText(fasta);
      }
      copyLabel = `Copied ${chosen.length}!`;
      renderToolbar(view);
      clearTimeout(copyTimer);
      copyTimer = setTimeout(() => {
        copyLabel = "Copy FASTA";
        renderToolbar(cachedComputed || resolveAlignmentView());
      }, 1400);
    }
  });

  toolbar.addEventListener("change", (e) => {
    const act = e.target.dataset.act;
    if (act === "ref-select") store.setMany({ reference_id: e.target.value });
    else if (act === "pal-select") store.setMany({ palette: e.target.value });
  });

  toolbar.addEventListener("input", (e) => {
    if (e.target.dataset.act === "search") {
      store.setMany({ search_query: e.target.value });
    }
  });

  // Row click & reference pin interactions
  scrollBox.addEventListener("click", (e) => {
    const pinBtn = e.target.closest("button[data-pin-id]");
    if (pinBtn) {
      e.stopPropagation();
      const pid = pinBtn.dataset.pinId;
      const next = store.get("reference_id") === pid ? "__pinned__" : pid;
      store.setMany({ reference_id: next });
      return;
    }

    const tr = e.target.closest("tr.sqv-row");
    if (!tr || !cachedComputed) return;
    const rowId = tr.dataset.rowId;
    const vIdx = Number(tr.dataset.vidx);
    const cur = new Set(store.get("selected_ids") || []);

    if (e.shiftKey && lastClickedRowIdx >= 0) {
      const [a, b] = [Math.min(lastClickedRowIdx, vIdx), Math.max(lastClickedRowIdx, vIdx)];
      for (let i = a; i <= b; i++) {
        if (cachedComputed.visible[i]) cur.add(cachedComputed.visible[i].row.id);
      }
    } else if (e.metaKey || e.ctrlKey) {
      if (cur.has(rowId)) cur.delete(rowId);
      else cur.add(rowId);
      lastClickedRowIdx = vIdx;
    } else {
      if (cur.size === 1 && cur.has(rowId)) {
        cur.clear();
      } else {
        cur.clear();
        cur.add(rowId);
      }
      lastClickedRowIdx = vIdx;
    }
    store.setMany({ selected_ids: [...cur] });
  });

  // Column range drag selection on ruler / conservation rows
  scrollBox.addEventListener("mousedown", (e) => {
    const hdr = e.target.closest("tr[data-header-drag]");
    const cell = e.target.closest("[data-c]");
    if (!hdr || !cell) return;
    dragStartCol = Number(cell.dataset.c) + 1;
    store.setMany({ selected_cols: [dragStartCol, dragStartCol] });
  });

  window.addEventListener("mousemove", (e) => {
    if (dragStartCol === null) return;
    const cell = e.target?.closest?.("[data-c]");
    if (!cell) return;
    const curCol = Number(cell.dataset.c) + 1;
    const range = [Math.min(dragStartCol, curCol), Math.max(dragStartCol, curCol)];
    const prev = store.get("selected_cols") || [];
    if (prev[0] !== range[0] || prev[1] !== range[1]) {
      store.setMany({ selected_cols: range });
    }
  });

  window.addEventListener("mouseup", () => {
    dragStartCol = null;
  });

  // Rich hover tooltip (residue coordinates, ref -> alt, conservation)
  scrollBox.addEventListener("mousemove", (e) => {
    const cell = e.target.closest("[data-c]");
    if (!cell || !cachedComputed) {
      tooltip.style.display = "none";
      return;
    }
    const col0 = Number(cell.dataset.c);
    const col1 = col0 + 1;
    const { refLabel, refSeq, stats } = cachedComputed;
    const consInfo = stats[col0];

    if (cell.classList.contains("sqv-cbar-wrap") || e.target.closest("tr.sqv-cons-row")) {
      tooltip.innerHTML = `<div><strong>Col ${col1}</strong> · ${(consInfo.frac * 100).toFixed(1)}% conserved</div>
                           <div style="opacity:0.8;">Modal: ${esc(consInfo.modal)} (${esc(consInfo.breakdown)})</div>`;
    } else {
      const tr = cell.closest("tr.sqv-row");
      if (!tr) {
        const refUngapped = ungappedPosAt(refSeq, col0);
        tooltip.innerHTML = `<div><strong>${esc(refLabel)}</strong> (ref) · Col ${col1}${refUngapped ? ` (pos ${refUngapped})` : ""}</div>
                             <div style="opacity:0.85;">Residue: <strong>${esc(refSeq[col0] || "-")}</strong> · ${(consInfo.frac * 100).toFixed(0)}% conserved</div>`;
      } else {
        const vEntry = cachedComputed.visible[Number(tr.dataset.vidx)];
        if (!vEntry) return;
        const seq = vEntry.seq;
        const ch = seq[col0] || "-";
        const rCh = refSeq[col0] || "-";
        const uPos = ungappedPosAt(seq, col0);
        const rPos = ungappedPosAt(refSeq, col0);
        const status =
          ch === rCh
            ? "match"
            : ch === "-"
              ? `del (${rCh}${rPos || col1}del)`
              : rCh === "-"
                ? `ins (${ch})`
                : `${rCh}${rPos || col1}${ch}`;
        tooltip.innerHTML = `<div><strong>${esc(vEntry.row.id)}</strong> · Col ${col1}${uPos ? ` (pos ${uPos})` : " (gap)"}</div>
                             <div>${esc(refLabel)}: <strong>${esc(rCh)}</strong> → <strong>${esc(ch)}</strong> <span style="opacity:0.8;">(${esc(status)})</span></div>
                             ${vEntry.row.variants ? `<div style="opacity:0.72;font-size:10.5px;">Variants: ${esc(vEntry.row.variants)}</div>` : ""}`;
      }
    }

    tooltip.style.display = "block";
    tooltip.style.left = `${Math.min(e.clientX + 14, window.innerWidth - 320)}px`;
    tooltip.style.top = `${Math.min(e.clientY + 14, window.innerHeight - 90)}px`;
  });

  scrollBox.addEventListener("mouseleave", () => {
    tooltip.style.display = "none";
  });

  for (const key of ["payload", "molecule", "diff_only", "palette", "reference_id", "max_height", "selected_ids", "selected_cols"]) {
    store.on(key, () => updateAll({ preserveSearchFocus: false }));
  }
  store.on("search_query", () => updateAll({ preserveSearchFocus: true }));

  updateAll();
}

export function mountStandalone(el, initialConfig) {
  const store = createLocalStore(initialConfig);
  mountViewer(el, store);
}

function render({ model, el }) {
  const store = createStoreFromModel(model);
  mountViewer(el, store);
}

export default { render };
