if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")


BiocManager::install("tximport")


BiocManager::install("clusterProfiler")
BiocManager::install("AnnotationHub")
BiocManager::install("ggplot2")
BiocManager::install("dplyr")
BiocManager::install("RColorBrewer")
BiocManager::install("tibble")
BiocManager::install("tidyr")
BiocManager::install("scales")
BiocManager::install("ashr")
BiocManager::install("enrichplot")



library("clusterProfiler")
library("AnnotationHub")
library("ggplot2")
library("dplyr")
library("RColorBrewer")
library("tibble")
library("tidyr")
library("scales")
library("ashr")











BiocManager::install("readr")
BiocManager::install("DESeq2")
BiocManager::install("apeglm")
BiocManager::install("txdbmaker")
BiocManager::install("AnnotationDbi")
BiocManager::install("pheatmap")
BiocManager::install("tximport")


library("tximport")
library("readr")
library("DESeq2")
library("apeglm")
library("txdbmaker")
library("AnnotationDbi")
library("pheatmap")

txdb <- makeTxDbFromGFF(file = "/Users/harikamandava/Desktop/Biol504L/DGE_Analysis/Drosophila.Genome.gtf", format = "gtf")
k <- keys(txdb, keytype = "TXNAME")
tx2gene <- select(txdb, keys = k, columns = "GENEID", keytype = "TXNAME")
head(tx2gene)
write.csv(tx2gene, file = "/Users/harikamandava/Desktop/Biol504L/DGE_Analysis/Drosophila.Genome.gtf", row.names = FALSE)

tx2gene <- read.csv("/Users/harikamandava/Desktop/Biol504L/DGE_Analysis/Drosophila.Genome.gtf")

dir <- "/Users/harikamandava/Desktop/Biol504L/DGE_Analysis/"
samples <- read.csv(file.path(dir, "DGE.Drosophila.Metadata.csv"))

head(samples)
quant_files <- file.path(dir, samples$quant_folder, "quant.sf")
head(quant_files)

txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene)
samples$group <- factor(paste(samples$Geographic.Location, samples$Temperature, sep = "_"))
samples$group
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ group)
View(counts(dds))
rld = rlog(dds, blind = TRUE)
plotPCA(rld, intgroup = 'Temperature')
plotPCA(rld, intgroup = c('Temperature', 'Geographic.Location'))
meta <- data.frame(samples$Temperature, samples$Geographic.Location, row.names = colnames(txi$counts))
# converts the dataframe to a matrix
rld_mat <- assay(rld)

# generates the pairwise correlation matrix from the raw matrix
rld_corr <- cor(rld_mat)
pheatmap(rld_corr, annotation = meta)

good_rows <- rowSums(counts(dds)) >= 10
dds <- dds[good_rows,]

dds <- DESeq(dds)
resultsNames(dds)
result_maine_21C_29C <- results(dds, contrast = c("group", "Maine_29C", "Maine_21C"), alpha = 0.05)
summary(result_maine_21C_29C)
res_maine_21_29_apeglm <- lfcShrink(dds, coef = "group_Maine_29C_vs_Maine_21C", type = 'apeglm', res = result_maine_21C_29C)
summary(result_maine_21C_29C)
plotMA(result_maine_21C_29C, ylim=c(-2,2))
plotMA(res_maine_21_29_apeglm, ylim=c(-2,2))
out_csv <- file.path(dir,"Maine.21C_29C.DEG.csv")
write.csv(as.data.frame(res_maine_21_29_apeglm), file = out_csv)

dds$group <- relevel(dds$group, ref = "Maine_21C")
dds <- DESeq(dds)

result_maine_21C_29C_ashr <- lfcShrink(dds, contrast=c("group", "Maine_29C", "Maine_21C"), type = 'ashr', alpha = 0.05)

summary(result_maine_21C_29C_ashr)

samples$sample_name <- paste(samples$Geographic.Location, samples$Temperature, samples$Replicate, sep = "_")

colnames(dds) <- samples$sample_name

normalized_counts <- counts(dds, normalized=T) %>%
  data.frame() %>%
  rownames_to_column(var="gene") %>%
  as_tibble()

head(normalized_counts)
heat_colors <- rev(brewer.pal(6, "RdYlBu"))
pheatmap(normalized_counts[2:13],
         color = heat_colors,
         cluster_rows = T,
         cluster_cols = T,
         show_rownames = F,
         border_color = NA,
         fontsize = 10,
         scale = "row",
         treeheight_row = 0,
         height = 20)

res_df <- as.data.frame(result_maine_21C_29C_ashr) %>%
  tibble::rownames_to_column("gene")

res_df <- res_df %>% filter(!is.na(padj))

res_df <- res_df %>%
  mutate(diffexpressed = case_when(
    log2FoldChange > 1 & padj < 0.05 ~ "UP",
    log2FoldChange < -1 & padj < 0.05 ~ "DOWN",
    TRUE ~ "NOT"
  ))

head(res_df)

ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = diffexpressed)) + # plots the points and colors them based on their "type" of expression
  geom_point(alpha = 0.6, size = 1.5) + xlim(-2, 2) + # defines the size and opacity (alpha) of the points. alpha is NOT the p-value
  scale_color_manual(values = c("DOWN" = "blue", "NOT" = "grey", "UP" = "red")) + # manually setting the colors for our DEGs
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") + # makes the x-axis log2-fold change lines at x = -1 and x = 1
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") + # makes the y-axis adjusted p-value line
  theme_minimal() + # keeps the plot less crowded
  labs(x = "log2 Fold Change",
       y = "-log10 Adjusted p-value",
       color = "Expression") # labeles the axes and legend

write.csv(result_maine_21C_29C_ashr, file.path(dir, "Maine_21C_29C.DGE.csv"), row.names = FALSE)

write.csv(normalized_counts, file.path(dir, "Dmel_NormCounts.DGE.csv"), row.names = FALSE)

save(dds, file = file.path(dir, "Dmel.DDS.rda"))

ah <- AnnotationHub()
query(ah, c("Drosophila melanogaster", "OrgDb"))
org_db <- ah[["AH121952"]]

sig_degs <- res_df %>% filter(diffexpressed != "NOT")
only_up_degs <- res_df %>% filter(diffexpressed == "UP")
only_down_degs <- res_df %>% filter(diffexpressed == "DOWN")

all_gene_names <- c(res_df$gene)
sig_deg_names <- c(sig_degs$gene)
sig_up_names <- c(only_up_degs$gene)
sig_down_names <- c(only_down_degs$gene)

clean_sig_deg_names <- unlist(lapply(sig_deg_names, function(x) gsub("Dmel_", "", x)))
clean_uni_names <- unlist(lapply(all_gene_names, function(x) gsub("Dmel_", "", x)))
clean_sig_up_names <- unlist(lapply(sig_up_names, function(x) gsub("Dmel_", "", x)))
clean_sig_down_names <- unlist(lapply(sig_down_names, function(x) gsub("Dmel_", "", x)))

ego <- enrichGO(
  gene = clean_sig_deg_names,
  universe = clean_uni_names,
  OrgDb = org_db,
  keyType = "FLYBASECG", # adjust keyType based on your input IDs
  ont = "BP", # BP: Biological Process, MF: Molecular Function, CC: Cellular Component, ALL: get all of them!
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = TRUE)

sig_up_ego <- enrichGO(
  gene = clean_sig_up_names,
  universe = clean_uni_names,
  OrgDb = org_db,
  keyType = "FLYBASECG", # adjust keyType based on your input IDs
  ont = "ALL", # BP: Biological Process, MF: Molecular Function, CC: Cellular Component, ALL: get all of them!
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = TRUE)

sig_down_ego <- enrichGO(
  gene = clean_sig_down_names,
  universe = clean_uni_names,
  OrgDb = org_db,
  keyType = "FLYBASECG", # adjust keyType based on your input IDs
  ont = "BP", # BP: Biological Process, MF: Molecular Function, CC: Cellular Component, ALL: get all of them!
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = TRUE)


dotplot(ego, showCategory=50)

goa_summary <- data.frame(ego)
up_goa_summary <- data.frame(sig_up_ego)
down_goa_summary <- data.frame(sig_down_ego)

write.csv(goa_summary, file.path(dir, "Maine_21C_29C.All_DEGs.GOEnrichment.csv"))
write.csv(up_goa_summary, file.path(dir, "Maine_21C_29C.UpReg_DEGs.GOEnrichment.csv"))
write.csv(up_goa_summary, file.path(dir, "Maine_21C_29C.DownReg_DEGs.GOEnrichment.csv"))

ego_sim <- enrichplot::pairwise_termsim(ego)
emapplot(ego_sim, showCategory = 50)

p_facet <- barplot(
  sig_up_ego,
  x = "Count",
  showCategory = 15,
  split = "ONTOLOGY") +
  aes(fill = ONTOLOGY) +
  scale_fill_brewer(palette = "Set2") +
  enrichplot::autofacet(by = "row", scales = "free")

p_facet + scale_y_discrete()