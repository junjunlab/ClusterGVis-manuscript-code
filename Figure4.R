library(SeuratData)
library(Seurat)
library(ClusterGVis)
library(org.Hs.eg.db)

# InstallData("pbmc3k")
data("pbmc3k.final")
pbmc <- UpdateSeuratObject(object = pbmc3k.final)

pbmc.markers.all <- Seurat::FindAllMarkers(pbmc,
                                           only.pos = TRUE,
                                           min.pct = 0.25,
                                           logfc.threshold = 0.25)

# Get top 10 marker genes
pbmc.markers <- pbmc.markers.all %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(n = 20, wt = avg_log2FC)

# Prepare data from seurat object
st.data <- prepareDataFromscRNA(object = pbmc,
                                diffData = pbmc.markers,
                                showAverage = TRUE)

# Add gene name
MarkGenes <- unique(pbmc.markers$gene)[sample(1:length(unique(pbmc.markers$gene)),40,
                                              replace = F)]


# Do enrichment analysis for each cluster
enrich <- enrichCluster(object = st.data,
                        OrgDb = org.Hs.eg.db,
                        type = "BP",
                        organism = "hsa",
                        pvalueCutoff = 0.5,
                        topn = 5,
                        seed = 5201314)

# Add bar plot
pdf('sc.pdf',height = 12,width = 14,onefile = F)
visCluster(object = st.data,
           plot.type = "both",
           column_names_rot = 45,
           show_row_dend = F,
           markGenes = markGenes,
           markGenes.side = "left",
           annoTerm.data = enrich,
           line.side = "left",
           cluster.order = c(1:9),
           go.col = rep(jjAnno::useMyCol("stallion",n = 9),each = 5),
           add.bar = T)
dev.off()

# Filter top significant marker genes
pbmc.markers1 <- pbmc.markers.all %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(n = 6, wt = avg_log2FC)

# Retain duplicate genes in multiple clusters
st.data <- prepareDataFromscRNA(object = pbmc,
                                diffData = pbmc.markers1,
                                showAverage = FALSE)

# Add GO annotation
pdf('sc_allcells.pdf',height = 12,width = 16,onefile = F)
visCluster(object = st.data,
           plot.type = "both",
           column_title_rot = 45,
           markGenes = unique(pbmc.markers1$gene),
           markGenes.side = "left",
           annoTerm.data = enrich,
           # show_column_names = F,
           line.side = "left",
           cluster.order = c(1:9),
           go.col = rep(jjAnno::useMyCol("stallion",n = 9),each = 5),
           add.bar = T)
dev.off()
