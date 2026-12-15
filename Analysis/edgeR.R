library(edgeR)
library(limma)
library(dplyr)
library(ggplot2)
library(Seurat)
library(SeuratObject)
library(tidyr)
library(patchwork)

merged_obj = readRDS("C:/Users/Laura Roca/Documents/tesi/all_done_annotated_w_TCR.rds")

#merge same donor identifier for same disease patients, but create 2 different identifiers for 
#donors with UCI and UCnI in order to separate UC as 2 different groups (UC Inflamed and UC non Inflamed)
merged_obj$sample <- dplyr::case_when(
  merged_obj$disease %in% c("UC Inflamed", "UC Non-Inflamed") ~ merged_obj$orig.ident,
  TRUE ~ merged_obj$Donor
)

##renamed to avoid space conflicts in MakeContrasts
merged_obj$group <- dplyr::case_when(
  merged_obj$disease == "Healthy Control" ~ "Healthy",
  merged_obj$disease == "CPI Colitis" ~ "CPI_colitis",
  merged_obj$disease == "CPI Control" ~ "CPI_no_colitis",
  merged_obj$disease == "UC Inflamed" ~ "UC_inflamed",
  merged_obj$disease == "UC Non-Inflamed" ~ "UC_no_inflamed",
  merged_obj$disease == "UC" ~ "UC",
  TRUE ~ NA_character_
)
#generate pseudo-bulk samples 
y <- Seurat2PB(
  merged_obj,
  sample = "sample",
  cluster = "final_labels"
)

dim(y)
head(colnames(y), 20)
head(y$samples, 10)

##add disease information matching by patient
donor_disease <- unique(merged_obj@meta.data[, c("sample", "group")])

y$samples$disease <- donor_disease$group[
  match(y$samples$sample, donor_disease$sample)
]

#some checks 
head(y$samples, 10)
table(y$samples$disease)
table(y$samples$cluster, y$samples$disease)
table(y$samples$cluster)

#threshold for library size of the samples maybe change/add
#keep.samples <-y$samples$lib.size>5e4
#y <-y[, keep.samples]

#creates a list of cluster names to perform the differential expression analysis 
#between cell clusters
cluster_names <- c(unique(merged_obj$final_labels))
contaminants <- c("Plasma/B-cell contaminant / doublet-prone", "Plasma/B-cell contaminant / doublet rich", "NK-like cytotoxic lymphocytes")
cluster_names <- cluster_names[!cluster_names %in% contaminants]

#function to get significant differentailly expressed genes
get_sig_genes <- function(df, fdr_cutoff = 0.05, logfc_cutoff = 1) {
  rownames(df)[df$FDR < fdr_cutoff & abs(df$logFC) > logfc_cutoff]
}

# Define all pairwise comparisons here once
comparisons <- list(
  CPIcol_vs_Healthy_1   = c("CPI_colitis", "Healthy"),
  CPInocol_vs_Healthy_2 = c("CPI_no_colitis", "Healthy"),
  UCI_vs_Healthy_3      = c("UC_inflamed", "Healthy"),
  CPInocol_vs_CPIcol_4  = c("CPI_no_colitis", "CPI_colitis"),
  CPIcol_vs_UCI_5       = c("CPI_colitis", "UC_inflamed"),
  CPInocol_vs_UCI_6     = c("CPI_no_colitis", "UC_inflamed"),
  UCnI_vs_Healthy_7     = c("UC_no_inflamed", "Healthy"),
  CPIcol_vs_UCnI_8      = c("CPI_colitis", "UC_no_inflamed"),
  CPInocol_vs_UCnI_9    = c("CPI_no_colitis", "UC_no_inflamed")
)


# Define the overlaps you want to see
overlap_pairs <- list(
  Overlap_4_2 = c("CPInocol_vs_CPIcol_4", "CPInocol_vs_Healthy_2"),
  Overlap_4_3 = c("CPInocol_vs_Healthy_2", "UCI_vs_Healthy_3"),
  Overlap_4_5 = c("CPInocol_vs_CPIcol_4", "CPIcol_vs_UCI_5")
)

de_summary_list <- list()

#store edgeR test objects for further analysis 
de_test_list <- list()

#within each cluster how do disease groups differ
for (cluster_name in cluster_names) {
  message("Processing ", cluster_name)
  
  y_cluster <- y[, y$samples$cluster == cluster_name]
  
  disease_counts <- table(y_cluster$samples$disease)
  
  # groups required for THIS set of comparisons
  required_groups <- unique(unlist(comparisons))
  
  if (!all(required_groups %in% names(disease_counts))) {
    message("Skipping ", cluster_name, ": missing one or more groups")
    next
  }
  
  if (any(disease_counts[required_groups] < 2)) {
    message("Skipping ", cluster_name, ": one or more groups have < 2 samples")
    next
  }
  
  y_cluster$samples$disease <- factor(y_cluster$samples$disease)
  y_cluster$samples$disease <- relevel(y_cluster$samples$disease, ref = "Healthy")
  
  design_cluster <- model.matrix(~ disease, data = y_cluster$samples)
  
  # filter lowly expressed genes
  keep <- filterByExpr(y_cluster, design_cluster)
  y_cluster <- y_cluster[keep, , keep.lib.sizes = FALSE]
  
  y_cluster <- calcNormFactors(y_cluster)
  y_cluster <- estimateDisp(y_cluster, design_cluster)
  fit_cluster <- glmQLFit(y_cluster, design_cluster)
  
  # store all DE test objects for this cluster
  test_list <- list()
  sig_list <- list()
  
  for (comp_name in names(comparisons)) {
    grp1 <- comparisons[[comp_name]][1]
    grp2 <- comparisons[[comp_name]][2]
    
    # If grp2 is the reference level, can use coef directly
    if (grp2 == levels(y_cluster$samples$disease)[1]) {
      coef_name <- paste0("disease", grp1)
      
      qlf <- glmQLFTest(fit_cluster, coef = coef_name)
      
    } else {
      contrast_vec <- makeContrasts(
        contrasts = paste0("disease", grp1, " - disease", grp2),
        levels = design_cluster
      )
      
      qlf <- glmQLFTest(fit_cluster, contrast = contrast_vec)
    }
    
    # save test object 
    test_list[[comp_name]] <- qlf
    
    # keep temporary table only for de_summary
    res <- topTags(qlf, n = Inf)$table[, c("logFC", "FDR"), drop = FALSE]
    sig_list[[comp_name]] <- get_sig_genes(res)
  }
  
  # build one summary row dynamically
  summary_row <- list(cluster = cluster_name)
  
  # counts per comparison
  for (comp_name in names(sig_list)) {
    summary_row[[comp_name]] <- length(sig_list[[comp_name]])
  }
  
  # overlaps
  for (ov_name in names(overlap_pairs)) {
    c1 <- overlap_pairs[[ov_name]][1]
    c2 <- overlap_pairs[[ov_name]][2]
    summary_row[[ov_name]] <- length(intersect(sig_list[[c1]], sig_list[[c2]]))
  }
  
  de_summary_list[[cluster_name]] <- as.data.frame(summary_row, stringsAsFactors = FALSE)
  de_test_list[[cluster_name]] <- test_list
}

de_summary <- bind_rows(de_summary_list)
de_summary

saveRDS(de_summary, "de_summary.rds")
saveRDS(de_test_list, "de_test_list.rds")

# ----------------------------
# Plotting
# ----------------------------



metric_order <- c(names(comparisons), names(overlap_pairs))


de_plot_df <- de_summary %>%
  pivot_longer(
    cols = -cluster,
    names_to = "metric",
    values_to = "count"
  )



metric_labels <- c(
  CPIcol_vs_Healthy_1   = "1 CPI colitis\nvs Healthy Control",
  CPInocol_vs_Healthy_2 = "2 CPI control\nvs Healthy Control",
  UCI_vs_Healthy_3      = "3 UC inflamed\nvs Healthy Control",
  CPInocol_vs_CPIcol_4 = "4 CPI control\nvs CPI colitis",
  CPIcol_vs_UCI_5     = "5 CPI colitis\nvs UC inflamed",
  CPInocol_vs_UCI_6     = "6 CPI control\nvs UC inflamed",
  UCnI_vs_Healthy_7     = " 7 UC non-inflamed\nvs Healthy Control",
  CPIcol_vs_UCnI_8      = "8 CPI colitis\nvs UC non-inflamed",
  CPInocol_vs_UCnI_9    = "9 CPI contorl\nvs UC non-inflamed",
  Overlap_4_2         = "Overlap\n4-2",
  Overlap_4_3         = "Overlap\n4-3",
  Overlap_4_5         = "Overlap\n4-5"
)

de_plot_df$metric <- factor(
  de_plot_df$metric,
  levels = metric_order,
  labels = metric_labels[metric_order]
)


de_plot_df$cluster <- factor(de_plot_df$cluster, levels = rev(cluster_names))

right_plot <- ggplot(de_plot_df, aes(x = metric, y = cluster, fill = count)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = count), size = 3) +
  scale_fill_gradient(low = "#fff5f0", high = "#cb181d") +
  labs(x = NULL, y = NULL, fill = "Gene\ncount") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 60, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5)
  ) +
  ggtitle("Differential expression summary by cluster")


group_colors <- c(
  "Healthy Control" = "#1B9E77",
  "CPI Colitis" = "#6A3D9A",
  "CPI Control" = "#377EB8",
  "UC" =  "#FF7F00",
  "UC Inflamed" = "#E41A1C",
  "UC Non-Inflamed" = "#E6AB02" 
)


composition_left <- merged_obj@meta.data %>%
  select(disease, final_labels) %>%
  filter(final_labels %in% cluster_names) %>%
  count(final_labels, disease, name = "n_cells") %>%
  group_by(final_labels) %>%
  mutate(prop_in_cluster = n_cells / sum(n_cells)) %>%
  ungroup() %>%
  rename(cluster = final_labels)

composition_left$cluster <- factor(
  composition_left$cluster,
  levels = rev(cluster_names)
)

left_plot <- ggplot(composition_left, aes(x = prop_in_cluster, y = cluster, fill = disease)) +
  geom_col(width = 0.85, position = "stack") +
  scale_fill_manual(values = group_colors, drop = FALSE) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    legend.position = "left"
  )



combined_plot <- left_plot + right_plot + plot_layout(widths = c(1.2, 2.2))

png(filename = "DE_summary.png", width = 16000, height = 8000, units = "px", res = 600)
combined_plot
dev.off()


BiocManager::install(c("AnnotationDbi", "org.Hs.eg.db"))
BiocManager::install("GO.db")
library(org.Hs.eg.db)
library(AnnotationDbi)

# choose one cluster and one comparison
cluster_name <- "Baseline CD8/cytotoxic T cells"
comp_name <- "CPIcol_vs_Healthy_1"

# get the saved edgeR test object
qlf <- de_test_list[[cluster_name]][[comp_name]]

# map rownames(qlf) -> Entrez IDs
# this assumes rownames(qlf) are gene SYMBOLS
entrez_ids <- mapIds(
  org.Hs.eg.db,
  keys = rownames(qlf),
  keytype = "SYMBOL",
  column = "ENTREZID",
  multiVals = "first"
)


# keep only genes that mapped
keep_entrez <- !is.na(entrez_ids)
qlf_entrez <- qlf[keep_entrez, ]
entrez_ids <- unname(entrez_ids[keep_entrez])

# GO enrichment
go_res <- goana(
  qlf_entrez,
  geneid = entrez_ids,
  species = "Hs"
)

# KEGG enrichment
kegg_res <- kegga(
  qlf_entrez,
  geneid = entrez_ids,
  species = "Hs"
)

# inspect top GO terms
topGO(go_res, ont = "BP", sort = "up", number = 20)
topGO(go_res, ont = "BP", sort = "down", number = 20)

# inspect top KEGG pathways
topKEGG(kegg_res, sort = "up", number = 20)
topKEGG(kegg_res, sort = "down", number = 20)