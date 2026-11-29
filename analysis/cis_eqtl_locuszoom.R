suppressMessages({
  library(locuszoomr)
  library(EnsDb.Hsapiens.v75)
})

out_dir <- "../output/cis_eqtl_visualization"
d <- read.csv(file.path(out_dir, "ENSG00000100376_ld_annotated.csv"))

loc <- locus(data = d, gene = "FAM118A", flank = 5e5,
             ens_db = "EnsDb.Hsapiens.v75",
             chrom = "chr", pos = "pos", p = "pval", labs = "snp",
             LD = "r2", index_snp = "rs104664")

png(file.path(out_dir, "FAM118A_locuszoomr.png"), width = 2400, height = 1600, res = 250)
locus_plot(loc, labels = "index", filter_gene_biotype = "protein_coding", pcutoff = 0.05 / 175584)
dev.off()
cat("Saved to", file.path(out_dir, "FAM118A_locuszoomr.png"), "\n")
