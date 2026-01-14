# LTF-MMP8-inflammation-analysis
Code for bioinformatics analysis of LTF and MMP8 in systemic inflammation and lung injury
**"Integrative Bioinformatics and Machine Learning Reveal an Association of LTF and MMP8 with Systemic Inflammation and Lung Injury"**

## Quick Links
- **Data**: GSE32707 from GEO database
- **Contact**: thx1245@sina.com

## Code Files
The R scripts should be run in numerical order:

### 1. Data Processing & DEG Analysis
1. `data_preprocessing.R` - Data preprocessing for GSE32707 dataset
2. `normalize and DEG analysis.R` - Data normalization and differential expression analysis
3. `DEG_GO.R` - Gene Ontology enrichment analysis of DEGs
4. `DEG_KEGG.R` - KEGG pathway enrichment analysis of DEGs
5. `DEG_DO.R` - Disease Ontology enrichment analysis of DEGs

### 2. WGCNA & Feature Selection
6. `GEO_WGCNA.R` - Weighted gene co-expression network analysis
7. `venn (GEO_grey and DEG).R` - Identify overlapping genes between modules and DEGs
8. `Feature gene selection using LASSO regression.R` - LASSO regression for feature selection
9. `testDiff and ROC.R` - Statistical testing and ROC curve analysis

### 3. Immune Infiltration Analysis
10. `GEOimmune.CIBERSORT.R` - CIBERSORT analysis for immune cell deconvolution
11. `GEOimmune.run.R` - Running immune infiltration analysis
12. `immune cell infiltration analysis in disease (Stacked bar plot and box plot).R` - Visualization of immune cell infiltration
13. `Association between immune infiltration and gene expression.R` - Association analysis between immune infiltration and gene expression
14. `Immune function correlation analysis.R` - Analysis of immune function correlations
15. `gene_immune_correlation_calculation.R` - Correlation calculation between genes and immune cells
16. `gene_immune_correlation_plot.R` - Visualization of gene-immune correlations

### 4. Functional Enrichment Analysis
17. `GSEA_GO.R` - Gene Set Enrichment Analysis for GO terms
18. `GSEA_KEGG.R` - Gene Set Enrichment Analysis for KEGG pathways
19. `GSVA analysis.R` - Gene Set Variation Analysis

## Requirements
Key R packages: limma, WGCNA, ggplot2, glmnet, clusterProfiler, CIBERSORT, ggpubr, ggExtra

17. `Association between immune infiltration and gene expression.R`

## Citation
Please cite our paper if you use this code.

## License
MIT License
