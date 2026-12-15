/**
 * KloroBarkod — Plant DNA Barcoding (rbcL / matK / ITS2), K2P / JC69 & UPGMA Phylogenetics Engine
 */

const BarcodeEngine = (() => {
  const PURINES = new Set(["A", "G"]);
  const PYRIMIDINES = new Set(["C", "T"]);

  function parseMultiFasta(raw) {
    const lines = String(raw || "").split(/\r?\n/);
    const entries = [];
    let current = null;

    for (const line of lines) {
      const t = line.trim();
      if (!t) continue;
      if (t.startsWith(">")) {
        if (current) entries.push(current);
        current = { name: t.slice(1).trim() || `Takson_${entries.length + 1}`, seq: "" };
      } else if (current) {
        current.seq += t.toUpperCase().replace(/U/g, "T").replace(/[^ATGCN-]/g, "");
      } else {
        current = { name: "Sorgu_Ornegi", seq: t.toUpperCase().replace(/U/g, "T").replace(/[^ATGCN-]/g, "") };
      }
    }
    if (current && current.seq.length > 0) entries.push(current);
    return entries.filter(e => e.seq.length > 0);
  }

  function calcGC(seq) {
    let gc = 0, valid = 0;
    for (let i = 0; i < seq.length; i++) {
      const b = seq[i];
      if (b === "A" || b === "T" || b === "G" || b === "C") {
        valid++;
        if (b === "G" || b === "C") gc++;
      }
    }
    return valid ? (gc / valid) * 100 : 0;
  }

  /**
   * Computes pairwise evolutionary distance (K2P, JC69, or raw p-distance) and Ti/Tv counts.
   */
  function pairwiseStats(seqA, seqB, model = "k2p") {
    const L = Math.min(seqA.length, seqB.length);
    let valid = 0, ti = 0, tv = 0, identical = 0;

    for (let i = 0; i < L; i++) {
      const a = seqA[i];
      const b = seqB[i];
      if (!"ATGC".includes(a) || !"ATGC".includes(b)) continue;
      valid++;
      if (a === b) {
        identical++;
      } else {
        const sameClass = (PURINES.has(a) && PURINES.has(b)) || (PYRIMIDINES.has(a) && PYRIMIDINES.has(b));
        if (sameClass) ti++;
        else tv++;
      }
    }

    if (valid === 0) return { dist: 0, pDist: 0, identityPct: 100, ti: 0, tv: 0, valid: 0 };

    const P = ti / valid; // transition proportion
    const Q = tv / valid; // transversion proportion
    const pDist = (ti + tv) / valid;
    const identityPct = (identical / valid) * 100;

    let dist = pDist;
    if (model === "k2p") {
      const t1 = 1 - 2 * P - Q;
      const t2 = 1 - 2 * Q;
      if (t1 > 0.01 && t2 > 0.01) {
        dist = -0.5 * Math.log(t1) - 0.25 * Math.log(t2);
      } else {
        dist = 1.5; // saturation cap
      }
    } else if (model === "jc69") {
      const t = 1 - (4 / 3) * pDist;
      dist = t > 0.01 ? -0.75 * Math.log(t) : 1.5;
    }

    return { dist: Math.max(0, dist), pDist, identityPct, ti, tv, valid };
  }

  /**
   * Exact UPGMA ultrametric hierarchical clustering
   */
  function buildUPGMA(taxa, distMatrix) {
    const n = taxa.length;
    if (n === 0) return null;
    if (n === 1) return { name: taxa[0].name, height: 0, size: 1, left: null, right: null };

    let clusters = taxa.map((t, i) => ({
      id: i,
      name: t.name,
      height: 0,
      size: 1,
      left: null,
      right: null
    }));

    // Mutable distance lookup between active cluster ids
    const dMap = new Map();
    const key = (a, b) => (a < b ? `${a}_${b}` : `${b}_${a}`);
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        dMap.set(key(i, j), distMatrix[i][j]);
      }
    }

    let nextId = n;
    while (clusters.length > 1) {
      let bestI = 0, bestJ = 1, bestD = Infinity;
      for (let i = 0; i < clusters.length; i++) {
        for (let j = i + 1; j < clusters.length; j++) {
          const d = dMap.get(key(clusters[i].id, clusters[j].id));
          if (d < bestD) {
            bestD = d;
            bestI = i;
            bestJ = j;
          }
        }
      }

      const cA = clusters[bestI];
      const cB = clusters[bestJ];
      const newH = bestD / 2;
      const merged = {
        id: nextId++,
        name: null,
        height: newH,
        size: cA.size + cB.size,
        left: { ...cA, branchLen: Math.max(0, newH - cA.height) },
        right: { ...cB, branchLen: Math.max(0, newH - cB.height) }
      };

      const remaining = clusters.filter((_, idx) => idx !== bestI && idx !== bestJ);
      for (const cK of remaining) {
        const dAK = dMap.get(key(cA.id, cK.id));
        const dBK = dMap.get(key(cB.id, cK.id));
        const dNew = (dAK * cA.size + dBK * cB.size) / (cA.size + cB.size);
        dMap.set(key(merged.id, cK.id), dNew);
      }
      clusters = [...remaining, merged];
    }

    return clusters[0];
  }

  function toNewick(node) {
    if (!node) return "";
    if (!node.left && !node.right) {
      const safe = node.name.replace(/[:(),;\s]+/g, "_");
      return node.branchLen !== undefined ? `${safe}:${node.branchLen.toFixed(4)}` : safe;
    }
    const inner = `(${toNewick(node.left)},${toNewick(node.right)})`;
    return node.branchLen !== undefined ? `${inner}:${node.branchLen.toFixed(4)}` : `${inner};`;
  }

  function analyzeBarcodes(entries, model = "k2p", queryEntry = null) {
    const n = entries.length;
    if (n < 2) return null;

    const alignedLen = Math.min(...entries.map(e => e.seq.length));
    const trimmed = entries.map(e => ({ name: e.name, seq: e.seq.slice(0, alignedLen) }));

    // Variable & parsimony-informative sites
    const variableSites = [];
    let parsimonyCount = 0;
    for (let pos = 0; pos < alignedLen; pos++) {
      const counts = {};
      for (const t of trimmed) {
        const b = t.seq[pos];
        if ("ATGC".includes(b)) counts[b] = (counts[b] || 0) + 1;
      }
      const alleles = Object.keys(counts);
      if (alleles.length >= 2) {
        const bases = trimmed.map(t => t.seq[pos]);
        variableSites.push({ pos: pos + 1, bases });
        const multiCount = Object.values(counts).filter(c => c >= 2).length;
        if (multiCount >= 2) parsimonyCount++;
      }
    }

    // Pairwise matrix
    const matrix = Array.from({ length: n }, () => new Array(n).fill(0));
    const details = Array.from({ length: n }, () => new Array(n).fill(null));
    let distSum = 0, pairCount = 0, tiSum = 0, tvSum = 0;

    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        const st = pairwiseStats(trimmed[i].seq, trimmed[j].seq, model);
        matrix[i][j] = st.dist;
        matrix[j][i] = st.dist;
        details[i][j] = st;
        details[j][i] = st;
        distSum += st.dist;
        tiSum += st.ti;
        tvSum += st.tv;
        pairCount++;
      }
    }

    const avgGC = trimmed.reduce((acc, t) => acc + calcGC(t.seq), 0) / n;
    const tree = buildUPGMA(trimmed, matrix);
    const newick = toNewick(tree);

    // Optional Query Best-Close-Match ranking
    let queryMatches = [];
    if (queryEntry && queryEntry.seq.length >= 15) {
      queryMatches = trimmed.map(ref => {
        const st = pairwiseStats(queryEntry.seq, ref.seq, model);
        return { name: ref.name, ...st };
      }).sort((a, b) => a.dist - b.dist || b.identityPct - a.identityPct);
    }

    return {
      taxa: trimmed,
      alignedLen,
      avgGC,
      variableSites,
      parsimonyCount,
      matrix,
      details,
      meanDist: pairCount ? distSum / pairCount : 0,
      tiTvRatio: tvSum > 0 ? tiSum / tvSum : tiSum,
      tree,
      newick,
      queryMatches
    };
  }

  // Deterministic phylogenetic clade sequence generator (realistic barcode evolution + Ti/Tv bias ~ 2.2)
  function evolve(seq, seed, count) {
    const arr = seq.split("");
    let st = seed >>> 0;
    const tiMap = { A: "G", G: "A", C: "T", T: "C" };
    const tvMap = { A: ["C", "T"], G: ["C", "T"], C: ["A", "G"], T: ["A", "G"] };
    for (let k = 0; k < count; k++) {
      st = (Math.imul(1664525, st) + 1013904223) >>> 0;
      const pos = st % arr.length;
      st = (Math.imul(1664525, st) + 1013904223) >>> 0;
      const b = arr[pos];
      if (!tiMap[b]) continue;
      if ((st % 10) < 7) arr[pos] = tiMap[b]; // Transition bias
      else arr[pos] = tvMap[b][st % 2];       // Transversion
    }
    return arr.join("");
  }

  const RBCL_BASE =
    "ATGTCACCACAAACAGAGACTAAAGCAAGTGTTGGATTCAAAGCTGGTGTTAAAGAGTACAAATTGACTTATTATACTCCTGAATATGAAACCAAAGATACTGATATCTTGGCAGCATTCCGAGTAACTCCTCAACCTGGAGTTCCACCTGAAGAAGCAGGGGCCGCGGTAGCTGCCGAATCTTCTACTGGTACATGGACAACTGTGTGGACCGATGGACTTACCAGTCTTGATCGTTACAAAGGACGATGCTACCACATCGAGCCCGTTGCTGGAGAAGAAAATCAATATATTGCTTATGTAGCTTACCCTTTAGACCTTTTTGAAGAAGGTTCTGTTACTAACATGTTTACTTCCATTGTGGGTAACGTATTTGGGTTCAAAGCCCTGCGTGCTCTACGTCTGGAAGATCTGCGAATCCCTCCTGCTTATATTAAAACTTTCCAAGGTCCGCCTCATGGGATCCAAGTTGAAAGAGATAAATTGAACAAGTATGGCCGTCCCCTGTTGGGATGTACTATTAAACCTAAATTGGGGTTATCCGCTAAGAACTACGGTAGAGCAGTTTATGAATGTCTTCGCGGTGGACTTGATTTTACCAAAGATGATGAGAACGTGAACTCCCAACCATTTATGCGTTGGAGAGATCGTTTCTTATTTTGTGCCGAAGCACTTTATAAAGCACAGGCTGAAACAGGTGAAATCAAAGGGCATTACTTGAATGCTACTGCAGGTACATGCGAAGAAATGATCAAAAGAGCTGTATTTGCA";

  const MATK_BASE =
    "ATGGAGGAATTACAAGGATATTTAGAAAAAGATAGATCTCGACAACAGGACTTCCTATATCCACTTATCTTTCGGGAGTATATTTATGCGCTTGCTTATGATCATGGTTTAAATAGATCGATTTTGGTTGAAAATGTTGGTTATGACAATAAATCAAGTTTATTAATTGTGAAACGTCTAATTATTCGAATGTATCAACAGAATCATTTGATTATTTCTGCTAATGATTCTAACCAAAATCAATTTGTTGGGCACAACAAGAATTTTTATTCTCAAATGATATCAGAGGGTTTTGCAGTCTTTGTGGAAATTCCATTTTCTCTACGATTAATATCTTCTCTTGAAGGAAAAGAAATAGTAAAATCTCATAATTTACGGTCAATTCATTCAATATTTCCTTTTTTAGAAGACAAATTTTTACATTTAAATTATGTGTCAGATATACGAATACCCCATCCCATCCATCTGGAAATCCTGGTTCAAACCCTTCGCTATTGGGTAAAAGATGCCTCTTCTTTGCATTTATTGCGATTCTTTCTCCACGAGTATTGGAATTGGAATAGTCTTATTACTCCAAAGAAAGCCATTTCTATTTTTTCAAAAAGAAATCCAAGATTATTCTTGTTCCTATATAATTCTCATGTATGTGAATACGAATCCATCTTCCTTTTTCTACGTAACCAATCTTCTCATTTACGATCAACATCTTCTGGAGTCCTTCTTGAGCGAATCTATTTCTATGGAAAAGTGGAACATCTTGTAGAAGTCTTT";

  const ITS2_BASE =
    "GCATCGATGAAGAACGTAGCGAAATGCGATACTTGGTGTGAATTGCAGAATCCCGTGAACCATCGAGTCTTTGAACGCAAGTTGCGCCCGAAGCCTTAGGCCGAGGGCACGTCTGCCTGGGTGTCACGCATCGTTGCCCCCCCAAACCCCTCTCGGGGGTGGACGGGGCGAAGGCGGATATTGGCCTCCCGTGCGCTCGCCTCGCGGTTGGCCCAAATGCGAGTCCCCGGGCGACGCACGCCGCGGCGATTGGTGGTTGAAAAGACCCTCGAGCTCGTGTCGTGCGCCCGCCCGTCGAGGCTCGATGACCCTCTTCGTAGACCCCAGGTCAGGCGGGGCTACCCGCTGAGTTTAAGCATATCAATAAGCGGAGGAAAAGAAACTTACCAGGATTCCCCTAGTAACGGCGAGCGAACCGGGAACAGCCCAGCTTGAGAATCGGGCGGCCTCGCCGTCCGAATTGTAGTCTGGAGAAGCGTCCTCAGCGACGGACCGGGCCCAAGTCCCCTGGAAAGGGGCGCCGGAGAGGGTGAGAGCCCCGTCGTGCCCGGACCCTGTCGCACCACGAGGCGCTGTCTACGAGTCGGGTTGTTTGGGAATGCAGCCCAAAGCGGGTGGTAAACTCCATCTAAGGCTAAATACCGGCACGAGACCGATAGCGAACAAGTACCGTGAGGGAAAGATGAAAAGAACTTTGAAAAGAGAGTTAAACAGTACGTGAAATTGTTGAAAGGG";

  // Build authentic nested clades for each plant family
  const LAM_ORIGANUM_ANC = evolve(RBCL_BASE, 101, 14);
  const LAM_SALVIA_ANC = evolve(RBCL_BASE, 202, 16);
  const LAM_MENTHA_ANC = evolve(LAM_ORIGANUM_ANC, 303, 7);

  const POA_TRITICUM_ANC = evolve(MATK_BASE, 404, 15);
  const POA_PANICUM_ANC = evolve(MATK_BASE, 505, 42);

  const SOL_SOLANUM_ANC = evolve(ITS2_BASE, 606, 18);
  const SOL_NICOTIANA_ANC = evolve(ITS2_BASE, 707, 45);

  const PRESETS = {
    lamiaceae_rbcl: {
      name: "Akdeniz / Anadolu Lamiaceae (rbcL, 8 tür)",
      fasta: [
        `>Origanum_onites_(Kekik)\n${evolve(LAM_MENTHA_ANC, 11, 4)}`,
        `>Thymus_vulgaris_(Kekik_2)\n${evolve(LAM_MENTHA_ANC, 12, 6)}`,
        `>Mentha_piperita_(Nane)\n${evolve(LAM_MENTHA_ANC, 13, 9)}`,
        `>Salvia_officinalis_(Adacayi)\n${evolve(LAM_SALVIA_ANC, 14, 5)}`,
        `>Rosmarinus_officinalis_(Biberiye)\n${evolve(LAM_SALVIA_ANC, 15, 8)}`,
        `>Lavandula_angustifolia_(Lavanta)\n${evolve(LAM_ORIGANUM_ANC, 16, 18)}`,
        `>Ocimum_basilicum_(Feslegen)\n${evolve(LAM_ORIGANUM_ANC, 17, 22)}`,
        `>Arabidopsis_thaliana_(Dis_Grup)\n${evolve(RBCL_BASE, 18, 65)}`
      ].join("\n"),
      query: `>Bilinmeyen_Anadolu_Origanum_Ornegi\n${evolve(evolve(LAM_MENTHA_ANC, 11, 4), 99, 2)}`
    },
    poaceae_matk: {
      name: "Poaceae Tahıllar (matK, 7 tür)",
      fasta: [
        `>Triticum_aestivum_(Ekmeklik_Bugday)\n${evolve(POA_TRITICUM_ANC, 21, 3)}`,
        `>Triticum_durum_(Makarnalik_Bugday)\n${evolve(POA_TRITICUM_ANC, 22, 4)}`,
        `>Secale_cereale_(Cavdar)\n${evolve(POA_TRITICUM_ANC, 23, 11)}`,
        `>Hordeum_vulgare_(Arpa)\n${evolve(POA_TRITICUM_ANC, 24, 15)}`,
        `>Oryza_sativa_(Pirinç)\n${evolve(MATK_BASE, 25, 36)}`,
        `>Zea_mays_(Misir)\n${evolve(POA_PANICUM_ANC, 26, 14)}`,
        `>Sorghum_bicolor_(Sorgum)\n${evolve(POA_PANICUM_ANC, 27, 16)}`
      ].join("\n"),
      query: `>Bilinmeyen_Tahil_Ornegi\n${evolve(evolve(POA_TRITICUM_ANC, 21, 3), 88, 2)}`
    },
    solanaceae_its2: {
      name: "Solanaceae Türleri (ITS2, 7 tür)",
      fasta: [
        `>Solanum_lycopersicum_(Domates)\n${evolve(SOL_SOLANUM_ANC, 31, 6)}`,
        `>Solanum_tuberosum_(Patates)\n${evolve(SOL_SOLANUM_ANC, 32, 8)}`,
        `>Solanum_melongena_(Patlican)\n${evolve(SOL_SOLANUM_ANC, 33, 14)}`,
        `>Capsicum_annuum_(Biber)\n${evolve(SOL_SOLANUM_ANC, 34, 25)}`,
        `>Atropa_belladonna_(Guzelavrat_Otu)\n${evolve(SOL_SOLANUM_ANC, 35, 32)}`,
        `>Nicotiana_tabacum_(Tutun)\n${evolve(SOL_NICOTIANA_ANC, 36, 10)}`,
        `>Petunia_hybrida_(Petunya)\n${evolve(SOL_NICOTIANA_ANC, 37, 26)}`
      ].join("\n"),
      query: `>Bilinmeyen_Solanum_Ornegi\n${evolve(evolve(SOL_SOLANUM_ANC, 31, 6), 77, 3)}`
    }
  };

  return {
    PRESETS,
    parseMultiFasta,
    analyzeBarcodes
  };
})();

if (typeof window !== "undefined") {
  window.BarcodeEngine = BarcodeEngine;
}
