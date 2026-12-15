/**
 * KloroBarkod — UI Controller, UPGMA Phylogeny Canvas & Distance Heatmap Renderer
 */
(() => {
  const { PRESETS, parseMultiFasta, analyzeBarcodes } = window.BarcodeEngine;

  const state = {
    result: null,
    model: "k2p"
  };

  const el = {
    presetSelect: document.getElementById("presetSelect"),
    btnLoadSample: document.getElementById("btnLoadSample"),
    taxaCountBadge: document.getElementById("taxaCountBadge"),
    fastaInput: document.getElementById("fastaInput"),
    queryLenBadge: document.getElementById("queryLenBadge"),
    queryInput: document.getElementById("queryInput"),
    modelSelect: document.getElementById("modelSelect"),
    inputAlert: document.getElementById("inputAlert"),
    btnAnalyze: document.getElementById("btnAnalyze"),
    bestMatchBadge: document.getElementById("bestMatchBadge"),
    queryMatchList: document.getElementById("queryMatchList"),
    kpiTaxaLen: document.getElementById("kpiTaxaLen"),
    kpiGC: document.getElementById("kpiGC"),
    kpiVarSites: document.getElementById("kpiVarSites"),
    kpiParsimony: document.getElementById("kpiParsimony"),
    kpiMeanDist: document.getElementById("kpiMeanDist"),
    kpiTiTv: document.getElementById("kpiTiTv"),
    kpiBestQuery: document.getElementById("kpiBestQuery"),
    kpiQueryModelLbl: document.getElementById("kpiQueryModelLbl"),
    kpiQueryIdent: document.getElementById("kpiQueryIdent"),
    treeCanvas: document.getElementById("treeCanvas"),
    matrixModelBadge: document.getElementById("matrixModelBadge"),
    distMatrixWrap: document.getElementById("distMatrixWrap"),
    newickOut: document.getElementById("newickOut"),
    snpStrip: document.getElementById("snpStrip"),
    btnExportPNG: document.getElementById("btnExportPNG"),
    btnExportCSV: document.getElementById("btnExportCSV"),
    btnExportNWK: document.getElementById("btnExportNWK")
  };

  function loadPreset(key) {
    const p = PRESETS[key] || PRESETS.lamiaceae_rbcl;
    el.fastaInput.value = p.fasta;
    el.queryInput.value = p.query || "";
    runAnalysis();
  }

  function runAnalysis() {
    const entries = parseMultiFasta(el.fastaInput.value);
    const queryEntries = parseMultiFasta(el.queryInput.value);
    const query = queryEntries.length ? queryEntries[0] : null;
    const model = el.modelSelect.value;
    state.model = model;

    el.taxaCountBadge.textContent = `${entries.length} takson`;
    el.queryLenBadge.textContent = query ? `${query.seq.length} bp` : "Opsiyonel";

    if (entries.length < 3) {
      el.inputAlert.textContent = "Filogenetik ağaç için en az 3 hizalı bitki barkod sekansı (Multi-FASTA) girin.";
      el.inputAlert.classList.remove("hidden");
      return;
    }
    el.inputAlert.classList.add("hidden");

    const res = analyzeBarcodes(entries, model, query);
    state.result = res;
    if (!res) return;

    // KPIs
    el.kpiTaxaLen.textContent = `${res.taxa.length} tür · ${res.alignedLen} bp`;
    el.kpiGC.textContent = `Ortalama GC: ${res.avgGC.toFixed(1)}%`;
    el.kpiVarSites.textContent = `${res.variableSites.length} / ${res.alignedLen} (${((res.variableSites.length / res.alignedLen) * 100).toFixed(1)}%)`;
    el.kpiParsimony.textContent = `Parsimoni bilgi verici: ${res.parsimonyCount}`;
    el.kpiMeanDist.textContent = res.meanDist.toFixed(4);
    el.kpiTiTv.textContent = `Ortalama Ti/Tv: ${res.tiTvRatio.toFixed(2)}`;

    if (res.queryMatches.length > 0) {
      const top = res.queryMatches[0];
      el.kpiBestQuery.textContent = top.name.split("_(")[0].replace(/_/g, " ");
      el.kpiQueryIdent.textContent = `Özdeşlik: ${top.identityPct.toFixed(2)}% (d=${top.dist.toFixed(4)})`;
      el.bestMatchBadge.textContent = `${top.identityPct.toFixed(1)}% eşleşme`;
    } else {
      el.kpiBestQuery.textContent = "Sorgu yok";
      el.kpiQueryIdent.textContent = "Soldan sekans yapıştırın";
      el.bestMatchBadge.textContent = "—";
    }

    const modelLabel = model === "pdist" ? "p-dist" : model.toUpperCase();
    el.kpiQueryModelLbl.textContent = `Sorgu En Yakın Tür (${modelLabel})`;
    el.matrixModelBadge.textContent = modelLabel;
    el.newickOut.textContent = res.newick;

    renderQueryMatches(res.queryMatches);
    renderUPGMATree(res);
    renderDistanceMatrix(res);
    renderSnpStrip(res);
  }

  function renderQueryMatches(matches) {
    if (!matches.length) {
      el.queryMatchList.innerHTML = `<div style="font-size:0.78rem;color:var(--muted);padding:4px;">Tür tanımlaması için sol panele bilinmeyen bir barkod sekansı yapıştırın.</div>`;
      return;
    }
    el.queryMatchList.innerHTML = matches.slice(0, 6).map((m, idx) => `
      <div class="match-item ${idx === 0 ? "top-match" : ""}">
        <span class="match-name">${escapeHtml(m.name.replace(/_/g, " "))}</span>
        <div class="match-metrics">
          <div><strong>${m.identityPct.toFixed(2)}%</strong> özdeşlik</div>
          <div>d=${m.dist.toFixed(4)} (${m.ti} Ti / ${m.tv} Tv)</div>
        </div>
      </div>
    `).join("");
  }

  function renderUPGMATree(res) {
    const canvas = el.treeCanvas;
    const ctx = canvas.getContext("2d");
    const W = canvas.width;
    const H = canvas.height;

    ctx.fillStyle = "#07100c";
    ctx.fillRect(0, 0, W, H);

    const leaves = [];
    function collectLeaves(node) {
      if (!node) return;
      if (!node.left && !node.right) {
        leaves.push(node);
      } else {
        collectLeaves(node.left);
        collectLeaves(node.right);
      }
    }
    collectLeaves(res.tree);

    const n = leaves.length;
    const maxHeight = Math.max(1e-4, res.tree.height);
    const pad = { left: 28, right: 275, top: 30, bottom: 42 };
    const treeW = W - pad.left - pad.right;
    const treeH = H - pad.top - pad.bottom;

    const xOfHeight = (h) => pad.left + ((maxHeight - h) / maxHeight) * treeW;

    let leafIdx = 0;
    function assignCoords(node) {
      if (!node.left && !node.right) {
        const y = pad.top + ((leafIdx + 0.5) / n) * treeH;
        leafIdx++;
        node._x = xOfHeight(0);
        node._y = y;
        return;
      }
      assignCoords(node.left);
      assignCoords(node.right);
      node._x = xOfHeight(node.height);
      node._y = (node.left._y + node.right._y) / 2;
    }
    assignCoords(res.tree);

    // Subtle vertical height gridlines
    ctx.strokeStyle = "#13291f";
    ctx.lineWidth = 1;
    for (let i = 0; i <= 4; i++) {
      const h = (i / 4) * maxHeight;
      const gx = xOfHeight(h);
      ctx.beginPath(); ctx.moveTo(gx, pad.top); ctx.lineTo(gx, pad.top + treeH); ctx.stroke();
    }

    function drawNode(node) {
      if (!node.left && !node.right) {
        ctx.fillStyle = "#4ade80";
        ctx.beginPath();
        ctx.arc(node._x, node._y, 3.6, 0, Math.PI * 2);
        ctx.fill();

        ctx.fillStyle = "#e7f5ee";
        ctx.font = "italic 600 11.5px Segoe UI, sans-serif";
        ctx.textAlign = "left";
        ctx.fillText(node.name.replace(/_/g, " "), node._x + 10, node._y + 4);
        return;
      }
      // Horizontal branches to children
      ctx.strokeStyle = "#38bdf8";
      ctx.lineWidth = 2.0;
      ctx.beginPath();
      ctx.moveTo(node._x, node.left._y);
      ctx.lineTo(node.left._x, node.left._y);
      ctx.moveTo(node._x, node.right._y);
      ctx.lineTo(node.right._x, node.right._y);
      // Vertical connector bar
      ctx.moveTo(node._x, node.left._y);
      ctx.lineTo(node._x, node.right._y);
      ctx.stroke();

      ctx.fillStyle = "#fbbf24";
      ctx.beginPath();
      ctx.arc(node._x, node._y, 3, 0, Math.PI * 2);
      ctx.fill();

      drawNode(node.left);
      drawNode(node.right);
    }
    drawNode(res.tree);

    // Scale bar at bottom
    const scaleDist = Math.max(0.005, Number((maxHeight / 3).toPrecision(1)));
    const barPx = (scaleDist / maxHeight) * treeW;
    const sy = H - 18;
    ctx.strokeStyle = "#fbbf24";
    ctx.lineWidth = 2.2;
    ctx.beginPath();
    ctx.moveTo(pad.left, sy);
    ctx.lineTo(pad.left + barPx, sy);
    ctx.moveTo(pad.left, sy - 4);
    ctx.lineTo(pad.left, sy + 4);
    ctx.moveTo(pad.left + barPx, sy - 4);
    ctx.lineTo(pad.left + barPx, sy + 4);
    ctx.stroke();

    ctx.fillStyle = "#fbbf24";
    ctx.font = "600 10.5px Consolas, monospace";
    ctx.textAlign = "left";
    ctx.fillText(`Ölçek: ${scaleDist} (${state.model.toUpperCase()} ikame/bölge)`, pad.left + barPx + 10, sy + 3.5);
  }

  function renderDistanceMatrix(res) {
    const n = res.taxa.length;
    let maxD = 0;
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        if (res.matrix[i][j] > maxD) maxD = res.matrix[i][j];
      }
    }
    maxD = Math.max(1e-4, maxD);

    const shortName = (s) => s.split("_(")[0].replace(/_/g, " ").slice(0, 14);

    let html = `<table class="dist-table"><thead><tr><th>Takson</th>`;
    for (let j = 0; j < n; j++) html += `<th>T${j + 1}</th>`;
    html += `</tr></thead><tbody>`;

    for (let i = 0; i < n; i++) {
      html += `<tr><th style="text-align:left;">T${i + 1} · ${escapeHtml(shortName(res.taxa[i].name))}</th>`;
      for (let j = 0; j < n; j++) {
        if (i === j) {
          html += `<td style="background:#08110d;color:#475569;">0.000</td>`;
        } else {
          const d = res.matrix[i][j];
          const norm = Math.min(1, d / maxD);
          const bg = `rgba(${Math.round(34 + norm * 210)}, ${Math.round(197 - norm * 110)}, ${Math.round(94 + (1 - norm) * 60)}, 0.24)`;
          const det = res.details[i][j];
          const title = `${res.taxa[i].name} vs ${res.taxa[j].name} | d=${d.toFixed(4)} | Özdeşlik=${det.identityPct.toFixed(1)}% | Ti=${det.ti}, Tv=${det.tv}`;
          html += `<td style="background:${bg};" title="${escapeHtml(title)}">${d.toFixed(3)}</td>`;
        }
      }
      html += `</tr>`;
    }
    html += `</tbody></table>`;
    el.distMatrixWrap.innerHTML = html;
  }

  function renderSnpStrip(res) {
    const vars = res.variableSites.slice(0, 24);
    if (!vars.length) {
      el.snpStrip.textContent = "Değişken nükleotid pozisyonu bulunamadı.";
      return;
    }
    const headerNums = "Pozisyon:     " + vars.map(v => String(v.pos).padStart(4, " ")).join("");
    const rows = res.taxa.map((t, idx) => {
      const label = t.name.split("_(")[0].replace(/_/g, " ").slice(0, 12).padEnd(13, " ");
      const refBases = vars.map((v, k) => {
        const b = v.bases[idx];
        const ref = v.bases[0];
        const ch = idx > 0 && b === ref ? "." : b;
        return `   ${ch}`;
      }).join("");
      return `${label} ${refBases}`;
    });
    el.snpStrip.textContent = [headerNums, ...rows].join("\n");
  }

  function escapeHtml(s) {
    return String(s).replace(/[&<>"']/g, ch => (
      { "&": "&amp;", "<": "&lt;", ">": "&gt;", "\"": "&quot;", "'": "&#39;" }[ch]
    ));
  }

  function downloadFile(content, filename, mime) {
    const blob = new Blob([content], { type: mime });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  }

  el.btnExportCSV.addEventListener("click", () => {
    const res = state.result;
    if (!res) return;
    let csv = `Taxon,${res.taxa.map(t => `"${t.name}"`).join(",")}\n`;
    res.taxa.forEach((t, i) => {
      csv += `"${t.name}",${res.matrix[i].map(d => d.toFixed(5)).join(",")}\n`;
    });
    downloadFile(csv, `klorobarkod_${el.presetSelect.value}_${state.model}.csv`, "text/csv;charset=utf-8");
  });

  el.btnExportNWK.addEventListener("click", () => {
    if (!state.result) return;
    downloadFile(state.result.newick + "\n", `klorobarkod_${el.presetSelect.value}.nwk`, "text/plain;charset=utf-8");
  });

  el.btnExportPNG.addEventListener("click", () => {
    const link = document.createElement("a");
    link.download = `klorobarkod_${el.presetSelect.value}_upgma.png`;
    link.href = el.treeCanvas.toDataURL("image/png");
    document.body.appendChild(link);
    link.click();
    link.remove();
  });

  el.btnLoadSample.addEventListener("click", () => loadPreset(el.presetSelect.value));
  el.presetSelect.addEventListener("change", () => loadPreset(el.presetSelect.value));
  el.modelSelect.addEventListener("change", runAnalysis);
  el.btnAnalyze.addEventListener("click", runAnalysis);

  // Initial load
  loadPreset("lamiaceae_rbcl");
})();
