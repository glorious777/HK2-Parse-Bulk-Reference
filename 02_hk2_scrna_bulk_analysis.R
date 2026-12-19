
```{r}
library(Seurat)
library(harmony)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

setwd("/Users/c1563616/Desktop/WKRU/scsnRNAseq_Data_Analysis/HK2_RNA_seq_raw_data")

# ==============================================================================
# 1. SINGLE-CELL PARSE EVERCODE PROCESSING, HARMONY INTEGRATION & CELL CYCLE
# ==============================================================================
seurat_obj <- readRDS("AllSamples.combinedNew1pcaFC_UMAP.rds")

# Subset to the 3 baseline HK-2 replicates (s1, s2, s3) & apply QC filters
hk2 <- subset(seurat_obj, subset = orig.ident %in% c("s1", "s2", "s3"))
hk2_clean <- subset(hk2, subset = nFeature_RNA >= 500 & nFeature_RNA <= 8000 & percent.mt < 10)

# Normalize, find variable features, scale, and run PCA
hk2_clean <- NormalizeData(hk2_clean)
hk2_clean <- FindVariableFeatures(hk2_clean, nfeatures = 2000)
hk2_clean <- ScaleData(hk2_clean)
hk2_clean <- RunPCA(hk2_clean, npcs = 30)

# Score canonical S and G2/M cell-cycle phases
s.genes <- cc.genes.updated.2019$s.genes
g2m.genes <- cc.genes.updated.2019$g2m.genes
hk2_clean <- CellCycleScoring(hk2_clean, s.features = s.genes, g2m.features = g2m.genes, set.ident = FALSE)

# Run Harmony batch correction across replicates and cluster
hk2_clean <- RunHarmony(hk2_clean, group.by.vars = "orig.ident", verbose = FALSE)
hk2_clean <- RunUMAP(hk2_clean, reduction = "harmony", dims = 1:20, reduction.name = "umap_harmony")
hk2_clean <- FindNeighbors(hk2_clean, reduction = "harmony", dims = 1:20)
hk2_clean <- FindClusters(hk2_clean, resolution = 0.4)

# Identify positive marker genes per cluster
markers <- FindAllMarkers(hk2_clean, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers, file = "HK2_Parse_3Reps_ClusterMarkers.csv", row.names = FALSE)

# ==============================================================================
# 2. BULK SALMON QUANTIFICATION SUMMARIZATION & PSEUDOBULK CORRELATION
# ==============================================================================
gtf_lines <- readLines("ref/Homo_sapiens.GRCh38.113.gtf.gz")
tx_lines <- gtf_lines[grepl("\ttranscript\t", gtf_lines)]

tx2gene <- data.frame(
  transcript_id = sub('.*transcript_id "([^"]+)".*', '\\1', tx_lines),
  gene_name     = sub('.*gene_name "([^"]+)".*', '\\1', tx_lines),
  stringsAsFactors = FALSE
) %>%
  filter(!grepl(";", gene_name) & gene_name != "") %>%
  distinct()

samples <- c("Unknown_BF358-01T0001", "Unknown_BF358-01T0002", "Unknown_BF358-01T0003")
bulk_list <- lapply(seq_along(samples), function(i) {
  qf <- read.delim(file.path("salmon_out", samples[i], "quant.sf"), stringsAsFactors = FALSE)
  qf$transcript_id <- sub("\\..*", "", qf$Name)
  qf %>%
    inner_join(tx2gene, by = "transcript_id") %>%
    group_by(gene_name) %>%
    summarise(counts = sum(NumReads), .groups = "drop") %>%
    rename(!!paste0("Bulk_Rep", i) := counts)
})

bulk_df <- Reduce(function(x, y) full_join(x, y, by = "gene_name"), bulk_list)
bulk_df[is.na(bulk_df)] <- 0
bulk_counts <- as.matrix(bulk_df[, -1])
rownames(bulk_counts) <- bulk_df$gene_name
saveRDS(bulk_counts, file = "HK2_Bulk_3Reps_hg38_counts.rds")

# Aggregate Parse scRNA-seq replicates into pseudobulk counts & correlate
pb_counts <- as.matrix(AggregateExpression(hk2_clean, group.by = "orig.ident", assays = "RNA", slot = "counts")$RNA)

shared_genes <- intersect(rownames(bulk_counts), rownames(pb_counts))
bulk_cpm <- sweep(bulk_counts[shared_genes, ], 2, colSums(bulk_counts[shared_genes, ]), "/") * 1e6
pb_cpm   <- sweep(pb_counts[shared_genes, ], 2, colSums(pb_counts[shared_genes, ]), "/") * 1e6

bulk_mean_log <- log2(rowMeans(bulk_cpm) + 1)
pb_mean_log   <- log2(rowMeans(pb_cpm) + 1)

cor_pearson  <- cor(bulk_mean_log, pb_mean_log, method = "pearson")
cor_spearman <- cor(bulk_mean_log, pb_mean_log, method = "spearman")

# ==============================================================================
# 3. lncRNA BIOTYPE EXTRACTION & MARKER IDENTIFICATION
# ==============================================================================
gene_lines <- gtf_lines[grepl("\tgene\t", gtf_lines)]
biotype_df <- data.frame(
  gene_id      = sub('.*gene_id "([^"]+)".*', '\\1', gene_lines),
  gene_name    = ifelse(grepl('gene_name "', gene_lines),
                        sub('.*gene_name "([^"]+)".*', '\\1', gene_lines),
                        sub('.*gene_id "([^"]+)".*', '\\1', gene_lines)),
  gene_biotype = sub('.*gene_biotype "([^"]+)".*', '\\1', gene_lines),
  stringsAsFactors = FALSE
) %>% distinct()

lnc_genes <- biotype_df %>% filter(gene_biotype == "lncRNA") %>% pull(gene_name) %>% unique()
lnc_markers <- markers %>%
  filter(gene %in% lnc_genes & p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  slice_max(n = 3, order_by = avg_log2FC)

# ==============================================================================
# 4. FUNCTIONAL PATHWAY & KPMP HUMAN KIDNEY PROXIMAL TUBULE SCORING
# ==============================================================================
pathway_sets <- list(
  "Morphogenetic / Axon-Guidance" = c("SOX6", "ROBO2", "LSAMP", "AUTS2", "SLIT2", "SEMA3A"),
  "Ribosome & Biosynthesis"       = c("RPL13", "RPS7", "RPLP1", "RPS18", "EEF1A1", "NPM1"),
  "Stress & Prostaglandin"        = c("HSPB1", "HSPA1A", "PTGDS", "NQO1", "TXNRD1", "GPX4"),
  "DNA Replication (S-Phase)"     = c("CCNE2", "ASF1B", "MYBL2", "TCF19", "DSCC1", "PCNA", "MCM5"),
  "Mitotic Spindle (G2/M)"        = c("CDC20", "KIF20A", "PLK1", "NEK2", "CDCA3", "BUB1", "AURKA"),
  "Core Histone Burst"            = c("H3C4", "H2BC10", "H2BC13", "H3C10", "H2AC6", "H4C3")
)
hk2_clean <- AddModuleScore(hk2_clean, features = pathway_sets, name = "Pathway_")

kpmp_pt_signatures <- list(
  "Healthy_PT_Differentiated" = c("LRP2", "CUBN", "SLC34A1", "SLC13A3", "SLC22A6", "SLC22A8", "GPX3", "ALDOB", "MIOX", "PDZK1"),
  "Injured_Adaptive_aPT"      = c("VCAM1", "HAVCR1", "PROM1", "DCDC2", "ITGB6", "TPM1", "VIM", "SOX9", "CD24", "KRT7", "MMP7"),
  "Cycling_PT_Proliferative"  = c("MKI67", "TOP2A", "CENPF", "BIRC5", "UBE2C", "PLK1", "CDC20", "PCNA")
)
hk2_clean <- AddModuleScore(hk2_clean, features = kpmp_pt_signatures, name = "KPMP_")

saveRDS(hk2_clean, file = "HK2_Parse_3Reps_Harmony_Annotated.rds")

# ==============================================================================
# 5. EXPORT PUBLICATION FIGURES 1–4 (300 DPI)
# ==============================================================================

# --- FIGURE 1 ---
p1a <- VlnPlot(hk2_clean, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
               group.by = "orig.ident", pt.size = 0, ncol = 3)

p1b <- DimPlot(hk2_clean, reduction = "umap_harmony", group.by = "orig.ident", shuffle = TRUE) +
  ggtitle("Harmony Integration (n = 3 Replicates)") + theme_classic()

plot_df <- data.frame(
  gene = shared_genes,
  Bulk_log2CPM = bulk_mean_log,
  Parse_scRNA_log2CPM = pb_mean_log
)
highlight_genes <- c("SOX6", "ROBO2", "PTGDS", "HSPB1", "RPL13", "CEP128", "CCNE2", "MYBL2", "PLK1", "CDC20", "H3C4")
plot_df$label <- ifelse(plot_df$gene %in% highlight_genes, plot_df$gene, "")

p1c <- ggplot(plot_df, aes(x = Bulk_log2CPM, y = Parse_scRNA_log2CPM)) +
  geom_point(alpha = 0.25, size = 0.8, color = "#2B5C8F") +
  geom_smooth(method = "lm", color = "#D95F02", se = FALSE, linewidth = 0.8) +
  geom_text_repel(aes(label = label), size = 3, fontface = "bold",
                  max.overlaps = Inf, box.padding = 0.4, min.segment.length = 0) +
  annotate("text", x = 0.5, y = max(plot_df$Parse_scRNA_log2CPM) * 0.93,
           label = sprintf("Pearson r = %.3f\nSpearman rho = %.3f\nn = %d shared genes",
                           cor_pearson, cor_spearman, length(shared_genes)),
           hjust = 0, size = 3.5, fontface = "bold") +
  theme_classic() +
  labs(title = "Bulk vs. Parse Pseudobulk", x = "Bulk log2(CPM + 1)", y = "Parse Pseudobulk log2(CPM + 1)")

fig1 <- (p1a) / (p1b | p1c)
ggsave("Figure1_QC_and_Bulk_Concordance.png", fig1, width = 11, height = 8.5, dpi = 300)

# --- FIGURE 2 ---
p2a <- DimPlot(hk2_clean, reduction = "umap_harmony", label = TRUE, repel = TRUE) +
  ggtitle("HK-2 Subpopulations (14,655 cells)") + theme_classic()

p2b <- DimPlot(hk2_clean, reduction = "umap_harmony", group.by = "Phase") +
  ggtitle("Canonical Cell-Cycle Phase") + theme_classic()

top_genes <- c("LSAMP", "SOX6", "ROBO2", "PTGDS", "RPL13", "HSPB1",
               "RASEF", "CENPE", "CEP128", "CCNE2", "ASF1B", "MYBL2",
               "CDC20", "KIF20A", "PLK1", "H3C4", "H2BC10")
p2c <- DotPlot(hk2_clean, features = top_genes) + RotatedAxis() +
  ggtitle("Subpopulation Signature Markers")

fig2 <- (p2a | p2b) / p2c
ggsave("Figure2_HK2_Subpopulations_and_Markers.png", fig2, width = 11, height = 9, dpi = 300)

# --- FIGURE 3 ---
prop_df <- as.data.frame(table(Cluster = Idents(hk2_clean), Replicate = hk2_clean$orig.ident)) %>%
  group_by(Replicate) %>%
  mutate(Proportion = Freq / sum(Freq) * 100)

p3a <- ggplot(prop_df, aes(x = Replicate, y = Proportion, fill = Cluster)) +
  geom_bar(stat = "identity", width = 0.65, color = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(Proportion >= 5, sprintf("%.1f%%", Proportion), "")),
            position = position_stack(vjust = 0.5), size = 3, fontface = "bold", color = "white") +
  theme_classic(base_size = 12) +
  labs(title = "A. Subpopulation Proportions Across Replicates",
       x = "Parse Evercode Replicate", y = "Percentage of Cells (%)", fill = "Cluster")

score_cols <- paste0("Pathway_", seq_along(pathway_sets))
names(score_cols) <- names(pathway_sets)

score_df <- hk2_clean@meta.data %>%
  select(seurat_clusters, all_of(score_cols)) %>%
  group_by(seurat_clusters) %>%
  summarise(across(everything(), mean), .groups = "drop")

score_long <- pivot_longer(score_df, cols = -seurat_clusters,
                           names_to = "Pathway", values_to = "MeanScore") %>%
  mutate(
    Pathway = recode(Pathway, !!!setNames(names(score_cols), score_cols)),
    Pathway = factor(Pathway, levels = rev(names(pathway_sets)))
  )

p3b <- ggplot(score_long, aes(x = seurat_clusters, y = Pathway, fill = MeanScore)) +
  geom_tile(color = "white", linewidth = 0.6) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0) +
  theme_classic(base_size = 12) +
  labs(title = "B. Functional Pathway Activity by Cluster",
       x = "HK-2 Subpopulation (Cluster)", y = NULL, fill = "Mean Module\nScore") +
  theme(axis.text.y = element_text(face = "bold"))

fig3 <- p3a | p3b + plot_layout(widths = c(1, 1.35))
ggsave("Figure3_Replicate_Proportions_and_Pathways.png", fig3, width = 11.5, height = 5, dpi = 300)

# --- FIGURE 4 ---
p4a <- FeaturePlot(hk2_clean, features = "KPMP_1", reduction = "umap_harmony",
                   cols = c("lightgrey", "#B2182B")) +
  ggtitle("A. Healthy Differentiated PT") + theme_classic(base_size = 11)

p4b <- FeaturePlot(hk2_clean, features = "KPMP_2", reduction = "umap_harmony",
                   cols = c("lightgrey", "#B2182B")) +
  ggtitle("B. Adaptive / Injury-Repair PT (aPT)") + theme_classic(base_size = 11)

p4c <- FeaturePlot(hk2_clean, features = "KPMP_3", reduction = "umap_harmony",
                   cols = c("lightgrey", "#B2182B")) +
  ggtitle("C. Cycling PT (cycPT)") + theme_classic(base_size = 11)

kpmp_genes_ordered <- c("LRP2", "CUBN", "SLC34A1", "GPX3", "MIOX",
                        "VCAM1", "HAVCR1", "PROM1", "VIM", "SOX9", "TPM1", "KRT7",
                        "MKI67", "TOP2A", "CENPF", "PLK1", "CDC20")
kpmp_genes_present <- intersect(kpmp_genes_ordered, rownames(hk2_clean))

p4d <- DotPlot(hk2_clean, features = kpmp_genes_present) +
  RotatedAxis() +
  scale_color_gradient(low = "lightgrey", high = "#B2182B") +
  ggtitle("D. Individual KPMP Reference Marker Expression Across HK-2 Subpopulations") +
  labs(x = "Canonical Human KPMP Proximal Tubule Markers", y = "HK-2 Cluster") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"))

fig4 <- (p4a | p4b | p4c) / p4d + plot_layout(heights = c(1, 1.15))
ggsave("Figure4_KPMP_Human_Kidney_Mapping.png", fig4, width = 12, height = 8.5, dpi = 300)

```

