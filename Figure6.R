# BiocManager::install("monocle")
# BiocManager::install("HSMMSingleCell")
# BiocManager::install("tidyverse")
library(monocle)
library(tidyverse)
library(HSMMSingleCell)

data(HSMM_expr_matrix)
data(HSMM_gene_annotation)
data(HSMM_sample_sheet)

pd <- new("AnnotatedDataFrame", data = HSMM_sample_sheet)
fd <- new("AnnotatedDataFrame", data = HSMM_gene_annotation)

# First create a CellDataSet from the relative expression levels
HSMM <- newCellDataSet(as.matrix(HSMM_expr_matrix),
                       phenoData = pd,
                       featureData = fd,
                       lowerDetectionLimit=0.1,
                       expressionFamily=tobit(Lower=0.1))

# Next, use it to estimate RNA counts
rpc_matrix <- relative2abs(HSMM, method = "num_genes")

# Now, make a new CellDataSet using the RNA counts
HSMM <- newCellDataSet(as(as.matrix(rpc_matrix), "sparseMatrix"),
                       phenoData = pd,
                       featureData = fd,
                       lowerDetectionLimit=0.5,
                       expressionFamily=negbinomial.size())

HSMM <- estimateSizeFactors(HSMM)
HSMM <- estimateDispersions(HSMM)

HSMM <- detectGenes(HSMM, min_expr = 0.1)
expressed_genes <- row.names(subset(fData(HSMM), num_cells_expressed >= 10))
diff_test_res <- differentialGeneTest(HSMM[expressed_genes,], fullModelFormulaStr = "~Media")
ordering_genes <- row.names (subset(diff_test_res, qval < 0.01))

HSMM <- setOrderingFilter(HSMM, ordering_genes)

HSMM <- reduceDimension(HSMM, max_components = 2,
                        method = 'DDRTree')

HSMM <- orderCells(HSMM, root_state = 1)

diff_test_res <- differentialGeneTest(HSMM,fullModelFormulaStr = "~sm.ns(Pseudotime)")

sig_gene_names <- row.names(subset(diff_test_res, qval < 0.05))

# BEAM analysis
BEAM_res <- BEAM(HSMM, branch_point = 1, cores = 1)

# Plot
plot_genes_branched_heatmap(HSMM[row.names(subset(BEAM_res, qval < 1e-4)),],
                            branch_point = 1,
                            num_clusters = 4,
                            cores = 1,
                            use_gene_short_name = T,
                            show_rownames = T)

# Multiple branches analysis
plot_multiple_branches_heatmap(HSMM[row.names(subset(BEAM_res, qval < 1e-4)),],
                               branches = c(1,3,4,5),
                               num_clusters = 4,
                               cores = 1,
                               use_gene_short_name = T,
                               show_rownames = T)

# ==============================================================================

library(SeuratData)
library(Seurat)
library(ClusterGVis)
library(org.Hs.eg.db)
library(dplyr)
library(ggplot2)

# InstallData("pbmc3k")
data("pbmc3k.final")
pbmc <- UpdateSeuratObject(object = pbmc3k.final)

pbmc.markers.all <- Seurat::FindAllMarkers(pbmc,
                                           only.pos = TRUE,
                                           min.pct = 0.25,
                                           logfc.threshold = 0.25)
unique(pbmc.markers.all$cluster)

# Get top 10 genes
pbmc.markers <- pbmc.markers.all %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(n = 4, wt = avg_log2FC) |>
  dplyr::filter(cluster %in% c("CD8 T", "B", "NK", "DC"))


# Prepare data from seurat object
st.data <- prepareDataFromscRNA(object = pbmc,
                                diffData = pbmc.markers,
                                showAverage = TRUE)

wide <- st.data$wide.res
wide <- wide[,c("CD8 T", "B", "NK", "DC", "gene" ,"cluster" )]
st.data$wide.res <- wide

long <- st.data$long.res
long <- subset(long, cell_type %in% c("CD8 T", "B", "NK", "DC"))
st.data$long.res <- long


# Loop to plot
lapply(unique(pbmc.markers$cluster), function(x){
  tmp <- pbmc.markers |> dplyr::filter(cluster == x) |>
    head(2)

  # Plot
  p <-
    Seurat::FeaturePlot(object = pbmc,
                        features = tmp$gene,
                        cols = c("grey90","#CC3333"),
                        ncol = 2) &
    theme_bw() &
    theme(aspect.ratio = 1,
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank(),
          plot.title = element_text(face = "italic")) &
    xlab("UMAP 1") & ylab("UMAP 2")

  return(p)
}) -> gglist

# Assign names
names(gglist) <- paste("C",1:4,sep = "")

# Insert the scatter plot
pdf('sc_ggplot2.pdf',height = 8,width = 10,onefile = F)
visCluster(object = st.data,
           plot.type = "both",
           line.side = "left",
           sample.col = RColorBrewer::brewer.pal(4,"Set2"),
           column_names_rot = 45,
           markGenes = pbmc.markers$gene,
           cluster.order = c(1:4),
           ggplot.panel.arg = c(4,1,10,"grey90",NA),
           gglist = gglist)
dev.off()

# ============================================================
# Do enrichment for each cluster
enrich <- enrichCluster(object = st.data,
                        OrgDb = org.Hs.eg.db,
                        type = "BP",
                        organism = "hsa",
                        pvalueCutoff = 0.5,
                        topn = 4,
                        seed = 5201314)

enrich.KEGG <- enrichCluster(object = st.data,
                             OrgDb = org.Hs.eg.db,
                             type = "KEGG",
                             organism = "hsa",
                             pvalueCutoff = 0.9,
                             topn = 4,
                             seed = 5201314)


palette = c("Grays","Light","Grays","Blues2","Blues3","Purples2","Purples3","Reds2","Reds3","Greens2")

# Loop
lapply(seq_along(unique(enrich$group)), function(x){
  # go plot
  tmp <- enrich |> dplyr::filter(group == unique(enrich$group)[x]) |>
    dplyr::arrange(desc(pvalue))

  tmp$Description <- factor(tmp$Description,levels = tmp$Description)

  # Plot
  p <-
    ggplot(tmp) +
    geom_col(aes(x = -log10(pvalue),y = Description,fill = -log10(pvalue)),
             width = 0.5,color = "black",
             show.legend = F) +
    # geom_line(aes(x = log10(ratio),y = as.numeric(Description)),color = "grey50") +
    # geom_point(aes(x = log10(ratio),y = Description),size = 3,color = "orange") +
    theme_bw() +
    scale_y_discrete(position = "right",
                     labels = function(x) stringr::str_wrap(x, width = 40)) +
    # scale_x_continuous(sec.axis = sec_axis(~.,name = "Log10(Ratio)")) +
    colorspace::scale_fill_binned_sequential(palette = palette[x]) +
    ylab("") + xlab("-Log10(P value)") +
    theme(axis.text = element_text(color = "black"))

  tmp.kg <- enrich.KEGG |> dplyr::filter(group == unique(enrich.KEGG$group)[x]) |>
    dplyr::arrange(desc(pvalue))

  tmp.kg$Description <- factor(tmp.kg$Description,levels = tmp.kg$Description)

  # Plot
  pk <-
    ggplot(tmp.kg) +
    geom_segment(aes(x = 0,xend = -log10(pvalue),y = Description,yend = Description),
                 lty = "dashed",linewidth = 0.55) +
    geom_point(aes(x = -log10(pvalue),y = Description),color = "black",size = 5) +
    theme_bw() +
    scale_y_discrete(position = "right",
                     labels = function(x) stringr::str_wrap(x, width = 40)) +
    colorspace::scale_color_binned_sequential(palette = palette[x],
                                              name = "-Log10(P value)") +
    ylab("") + xlab("-Log10(P value)") +
    theme(axis.text = element_text(color = "black"))

  # Combine
  cb <- cowplot::plot_grid(plotlist = list(p,pk))

  return(cb)
}) -> gglist

#Assign names
names(gglist) <- paste("C",1:4,sep = "")

# Insert bar plot
pdf('sc_ggplot_gokegg2.pdf',height = 10,width = 15,onefile = F)
visCluster(object = st.data,
         plot.type = "both",
         line.side = "left",
         sample.col = RColorBrewer::brewer.pal(4,"Set2"),
         column_names_rot = 45,
         markGenes = pbmc.markers$gene,
         cluster.order = c(1:4),
         ggplot.panel.arg = c(5,0.5,22,"grey90",NA),
         gglist = gglist)
dev.off()
