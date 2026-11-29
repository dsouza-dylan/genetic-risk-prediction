# Genetic Risk Prediction

Seven notebooks on the 1000 Genomes EUR reference panel: 

**Part 1** maps cis-eQTLs (±500 kb) in Geuvadis LCL expression, builds an expression PRS evaluated with cross-validation against a permutation null, visualizes an example locus with LD and a LocusZoom plot, and tests cis-eQTLs for enrichment in B-cell open chromatin (ENCODE ATAC-seq).

**Part 2** builds a GWAS-based polygenic risk score for height using clumping + thresholding at seven p-value cutoffs, then extends it to UK Biobank height and type 2 diabetes using published summary statistics.


## Setup

Requires **Python 3.11+** and **plink2**.

```bash
pip install -r requirements.txt
```

Download plink2 from <https://www.cog-genomics.org/plink/2.0/> and place it at `tools/plink2` (or `tools/plink2.exe` on Windows).

The LocusZoom figure in `cis_eqtl_visualization.ipynb` is drawn by `cis_eqtl_locuszoom.R`, which requires **R** with the `locuszoomr` and `EnsDb.Hsapiens.v75` (Bioconductor) packages.


## Run

```bash
cd analysis
jupyter lab
```

Run the notebooks in order:
`data_wrangling.ipynb` → `cis_eqtl_discovery.ipynb` → `expression_prs.ipynb` → `gwas_prs.ipynb` → `multi_trait_prs.ipynb` → `cis_eqtl_visualization.ipynb` → `genomic_annotation.ipynb`

For the LocusZoom figure, run `Rscript cis_eqtl_locuszoom.R` from `analysis/` after `cis_eqtl_visualization.ipynb`, then rerun its last cell.


## AI and human contribution
Claude Code (Opus 5.5) was used to improve the code readability, notebook structure, as well as for drafting helper functions. These outputs were human-verified at every iteration, and the committed pieces of code reflect a byproduct of pair-programming with Claude Code, wherein the author set direction through prompts and iteratively refined Claude's suggestions through review and in-notebook testing. All analytical choices, such as gene selection, methodological decisions, and repository architecture were made by the author.