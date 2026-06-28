# RNA-seq Differential Expression Analysis
### Dexamethasone Treatment in Human Airway Smooth Muscle Cells

**Tools:** R, DESeq2, ggplot2, pheatmap, EnhancedVolcano  
**Data:** [airway R/Bioconductor package](https://bioconductor.org/packages/release/data/experiment/html/airway.html) — Himes et al. (2014), *PLOS ONE*

---

## Overview

This project performs a complete RNA-seq differential expression analysis comparing dexamethasone-treated vs. untreated human airway smooth muscle cells. Dexamethasone is a glucocorticoid used to treat asthma and inflammatory conditions; identifying which genes respond to treatment is a key step in understanding its mechanism of action.

The full pipeline covers data loading, filtering, normalization, statistical modeling, and visualization.

---

## Dataset

- **Source:** Himes et al. (2014), *PLOS ONE* — [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)
- **Samples:** 8 total (4 treated, 4 untreated)
- **Organism:** *Homo sapiens*
- **Cell type:** Human airway smooth muscle (HASM) cells
- **Comparison:** Dexamethasone-treated (`trt`) vs. untreated (`untrt`)

---

## Methods

### 1. Data Loading
Data loaded directly from the `airway` Bioconductor package, which contains raw RNA-seq read counts aligned to the human genome.

### 2. Filtering
Low-count genes removed: kept genes with ≥ 10 counts in at least 3 samples.  
- Genes before filtering: 63,677  
- Genes after filtering: 16,596

### 3. Differential Expression (DESeq2)
- Model design: `~ cell + dex` (controlling for cell line)
- Size factor estimation, dispersion estimation, negative binomial Wald test
- Significance threshold: adjusted p-value < 0.05, |log₂ fold change| > 1

### 4. Visualization
- **Volcano plot** — genome-wide view of fold change vs. significance
- **Heatmap** — expression patterns of top 30 DEGs across all samples
- **PCA plot** — sample clustering by treatment group

---

## Results

| Metric | Value |
|--------|-------|
| Total genes tested | 16,596 |
| Upregulated (padj < 0.05, log₂FC > 1) | 2,201 |
| Downregulated (padj < 0.05, log₂FC < -1) | 1,898 |
| Total significant DEGs | 1,000 (padj < 0.05, \|log₂FC\| > 1) |

### Volcano Plot
Red points = significant DEGs (padj < 0.05 and |log₂FC| > 1)

![Volcano Plot](volcano_plot.png)

### Heatmap — Top 30 DEGs
Samples cluster cleanly by treatment group, confirming a strong transcriptional response to dexamethasone.

![Heatmap](heatmap_top30_DEGs.png)

### PCA Plot
PC1 (48% variance) separates treated from untreated samples, showing treatment is the dominant source of variation.

![PCA](PCA_plot.png)

---

## How to Reproduce

**Install dependencies:**
```r
install.packages("BiocManager")
BiocManager::install(c("DESeq2", "airway", "EnhancedVolcano", "pheatmap"))
install.packages(c("ggplot2", "dplyr"))
```

**Run the analysis:**
```r
source("deseq2_analysis.R")
```

---

## Repository Structure

```
rnaseq-differential-expression/
├── deseq2_analysis.R              # Full analysis script
├── volcano_plot.png               # Volcano plot
├── heatmap_top30_DEGs.png         # Heatmap of top 30 DEGs
├── PCA_plot.png                   # PCA of samples
├── DESeq2_results_significant.csv # Significant DEGs table
└── README.md
```

---

## Reference

Himes BE, Jiang X, Wagner P, Hu R, Wang Q, Klanderman B, Whitaker RM, Duan Q, Lasky-Su J, Nikolos C, Jester W, Johnson M, Abad R, Sobczak K, Bhambri A, Weiss ST, Tantisira KG, Kohane IS. (2014). *RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells.* PLOS ONE, 9(6):e99625.
