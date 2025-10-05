library(ClusterGVis)
library(org.Mm.eg.db)

# Load data
data(exps)

# Use mfuzz method for clustering
cm <- clusterData(obj = exps,
                  cluster.method = "mfuzz",
                  cluster.num = 6)

# GO enrichment for clusters
enrich.go <- enrichCluster(object = cm,
                           OrgDb = org.Mm.eg.db,
                           type = "BP",
                           pvalueCutoff = 0.05,
                           topn = 5
)

# KEGG enrichment for clusters
enrich.kegg <- enrichCluster(object = cm,
                             OrgDb = org.Mm.eg.db,
                             type = "KEGG",
                             organism = "mmu",
                             pvalueCutoff = 0.05,
                             topn = 5,
                             seed = 5201314)

# Add gene name
markGenes = rownames(exps)[sample(1:nrow(exps),30,replace = F)]

# Change plot style
pdf('gokeggbar.pdf',height = 10,width = 23,onefile = F)
visCluster(object = cm,
           plot.type = "both",
           column_names_rot = 45,
           show_row_dend = F,
           markGenes = markGenes,
           markGenes.side = "left",
           annoTerm.data = enrich.go,
           go.col = rep(jjAnno::useMyCol("calm",n = 6),each = 5),
           add.bar = T,
           by.go = "anno_block",
           annoKegg.data = enrich.kegg,
           kegg.col = rep(jjAnno::useMyCol("stallion",n = 6),each = 5),
           add.kegg.bar = T,
           by.kegg = "anno_block",
           word_wrap = F,add_new_line = F,
           line.side = "left",
           sample.group = rep(c("sample1","sample2","sample3"),each = 2))
dev.off()
