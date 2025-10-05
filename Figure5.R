library(ClusterGVis)

data("HSMM")
data("BEAM_res")
data("sig_gene_names")

# Make a heatmap
df <- plot_multiple_branches_heatmap2(HSMM[row.names(subset(BEAM_res,qval < 0.1)),],
                                      branches = c(1,3,4,5),
                                      num_clusters = 4,
                                      cores = 1,
                                      use_gene_short_name = T,
                                      show_rownames = T)

# Do enrichment analysis for each cluster
library(org.Hs.eg.db)
enrich <- enrichCluster(object = df,
                        OrgDb = org.Hs.eg.db,
                        type = "BP",
                        organism = "hsa",
                        pvalueCutoff = 0.5,
                        topn = 5,
                        seed = 5201314)

markGenes = sample(unique(df$wide.res$gene),25,replace = F)

# Plot
pdf('branch-monocle2.pdf',height = 9,width = 16,onefile = F)
visCluster(object = df,
           plot.type = "both",
           column_names_rot = 45,
           show_row_dend = F,
           markGenes = markGenes,
           markGenes.side = "left",
           annoTerm.data = enrich,
           go.col = rep(jjAnno::useMyCol("calm",n = 4),each = 5),
           add.bar = T,
           line.side = "left")
dev.off()
