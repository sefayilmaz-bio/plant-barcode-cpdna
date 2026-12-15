# KloroBarkod — Plant DNA Barcoding (`rbcL` / `matK` / `ITS2`), K2P Distance & UPGMA Phylogenetics

**Live Demo:** [https://sefayilmaz-bio.github.io/plant-barcode-cpdna/](https://sefayilmaz-bio.github.io/plant-barcode-cpdna/)

KloroBarkod is a client-side plant molecular systematics and DNA barcoding studio for analyzing plastid (`rbcL`, `matK`) and nuclear (`ITS2`) barcode alignments, computing Kimura 2-Parameter (K2P) and Jukes–Cantor (JC69) evolutionary distances, constructing ultrametric UPGMA phylogenetic trees with Newick output, and identifying unknown plant specimens via Best-Close-Match ranking.

---

## Features

- **Botanical Multi-FASTA Barcode Datasets**:
  - Mediterranean / Anatolian *Lamiaceae* (`rbcL`, 8 species + *Arabidopsis thaliana* outgroup)
  - *Poaceae* Cereal Crops (`matK`, 7 species spanning Pooideae, Oryzoideae, and Panicoideae)
  - *Solanaceae* Crops & Medicinal Plants (`ITS2`, 7 species)
- **Evolutionary Distance Models**:
  - **Kimura 2-Parameter (K2P, 1980)** — CBOL Plant Working Group DNA barcoding standard distinguishing transitions ($T_i$) and transversions ($T_v$).
  - **Jukes–Cantor (JC69)** and **Raw $p$-distance**.
- **UPGMA Phylogenetic Tree & Newick Export**: Renders an interactive ultrametric dendrogram on HTML5 Canvas with branch-length scale bar and standard `.nwk` Newick export.
- **Query Specimen Identification (Best-Close-Match)**: Paste any unknown barcode sequence to rank reference taxa by K2P distance, percent identity, and $T_i / T_v$ counts.
- **Polymorphic Site Inspector & Heatmap Matrix**: Highlights variable vs. parsimony-informative sites and renders a color-scaled pairwise evolutionary distance matrix.
- **One-Click Exports**: Download pairwise distance matrix as `CSV`, phylogenetic tree as `Newick (.nwk)`, and dendrogram as `PNG`.

---

## Scientific Methodology & Equations

### 1. Kimura 2-Parameter (K2P, 1980) Distance

Let $P = T_i / L_{\text{valid}}$ be the proportion of transitions ($\text{A}\leftrightarrow\text{G}$, $\text{C}\leftrightarrow\text{T}$) and $Q = T_v / L_{\text{valid}}$ be the proportion of transversions across $L_{\text{valid}}$ ungapped sites:

$$d_{\text{K2P}} = -\frac{1}{2}\ln(1 - 2P - Q) - \frac{1}{4}\ln(1 - 2Q)$$

### 2. Jukes–Cantor (JC69) & UPGMA Clustering

With total mismatch proportion $p = (T_i + T_v)/L_{\text{valid}}$:

$$d_{\text{JC69}} = -\frac{3}{4}\ln\!\left(1 - \frac{4}{3}p\right)$$

UPGMA iteratively merges the closest cluster pair $(A, B)$ at ultrametric node height $h_{AB} = d(A, B)/2$ and updates distances to every remaining cluster $K$ weighted by cluster cardinality:

$$d(A \cup B, K) = \frac{|A|\,d(A, K) + |B|\,d(B, K)}{|A| + |B|}$$

---

## Running Locally

Open `index.html` in a browser or serve locally:

```bash
python -m http.server 8000
```

## License & Copyright

**All Rights Reserved — Copyright © 2026 Sefa Yılmaz (`@sefayilmaz-bio`).**

See the [LICENSE](./LICENSE) file for full terms. Source code and live demos are publicly viewable strictly for portfolio review and educational inspection; copying, modifying, redistributing, or commercial/non-commercial reuse without prior written permission from the copyright holder is prohibited.
