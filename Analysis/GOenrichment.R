library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(ggplot2)

go_high_results <- list()

cluster_to_inspect <- "Immediate-early activated T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)
cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))


high_gene_symbols <- cluster_high_genes$gene

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


#run GO


go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)


as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )


go_high_results[[cluster_to_inspect]] <- go_high

go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

##########

cluster_to_inspect <- "Activated IL7R+ TCF7+ memory/helper T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))



high_gene_symbols <- cluster_high_genes$gene

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)


as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )


go_high_results[[cluster_to_inspect]] <- go_high

go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

##########

cluster_to_inspect <- "Naive / central-memory-like T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))



high_gene_symbols <- cluster_high_genes$gene

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)



as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

go_high_results[[cluster_to_inspect]] <- go_high

go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

##########

cluster_to_inspect <- "Activated CD4/helper effector T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))

cluster_low_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Lower in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))


high_gene_symbols <- cluster_high_genes$gene
low_gene_symbols <- cluster_low_genes$gene

#high
mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)



as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

go_high_results[[cluster_to_inspect]] <- go_high

go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

#low
mapped_low_symbol <- bitr(
  low_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_low <- setdiff(low_gene_symbols, mapped_low_symbol$SYMBOL)

mapped_low_alias <- bitr(
  failed_low,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_low_final <- dplyr::bind_rows(
  mapped_low_symbol,
  mapped_low_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_low <- enrichGO(
  gene          = mapped_low_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)



as.data.frame(go_low) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

## 0 results

dotplot(go_low, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Lower in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )
###########


cluster_to_inspect <- "GZMK+ EOMES+ effector-memory cytotoxic T cells."

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))


high_gene_symbols <- cluster_high_genes$gene

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)



as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

go_high_results[[cluster_to_inspect]] <- go_high

go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

##########

cluster_to_inspect <- "Th17-like / mucosal type-17 CD4 T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))



high_gene_symbols <- cluster_high_genes$gene

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)



as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

go_high_results[[cluster_to_inspect]] <- go_high

go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )
#########

cluster_to_inspect <- "Treg"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))



high_gene_symbols <- cluster_high_genes$gene

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)



as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

go_high_results[[cluster_to_inspect]] <- go_high

go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

###########NEXT CLUSTER

###create background

cluster_to_inspect <- "Baseline CD8/cytotoxic T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)



cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))

cluster_low_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Lower in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))


high_gene_symbols <- cluster_high_genes$gene
low_gene_symbols <- cluster_low_genes$gene


#run GO

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)



mapped_low_symbol <- bitr(
  low_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)


go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)


as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

## 0 results

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

go_high_results[[cluster_to_inspect]] <- go_high

go_low <- enrichGO(
  gene          = mapped_low_symbol$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)


as.data.frame(go_low) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

#0 results

dotplot(go_low, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Lower in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

######### NEXT CLUSTER

cluster_to_inspect <- "CXCL13+ PDCD1+ Tfh/Tph-like helper T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))


high_gene_symbols <- cluster_high_genes$gene

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)


as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

go_high_results[[cluster_to_inspect]] <- go_high

go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

###############

#########

cluster_to_inspect <- "CXCL13+ PDCD1+ Tfh/Tph-like helper T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))


high_gene_symbols <- cluster_high_genes$gene

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)


as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

go_high_results[[cluster_to_inspect]] <- go_high

go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

######## NEXT CLUSTER

cluster_to_inspect <- "Cycling CD8/cytotoxic T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))

cluster_low_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Lower in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))


high_gene_symbols <- cluster_high_genes$gene
low_gene_symbols <- cluster_low_genes$gene


#run GO

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)



as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

go_high_results[[cluster_to_inspect]] <- go_high


go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

mapped_low_symbol <- bitr(
  low_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

go_low <- enrichGO(
  gene          = mapped_low_symbol$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)


as.data.frame(go_low) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_low, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Lower in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )


go_low_simplified <- simplify(
  go_low,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_low_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, lower:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

######### NEXT CLUSTER

cluster_to_inspect <- "TNFRSF9+ GZMB+ highly activated cytotoxic T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))


high_gene_symbols <- cluster_high_genes$gene

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)


as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

go_high_results[[cluster_to_inspect]] <- go_high

go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

######### NEXT CLUSTER

cluster_to_inspect <- "Activated cytotoxic TRM-like T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))


cluster_low_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Lower in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))


high_gene_symbols <- cluster_high_genes$gene
low_gene_symbols <- cluster_low_genes$gene

#high

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)


as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

dotplot(go_high, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Higher in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

go_high_results[[cluster_to_inspect]] <- go_high

go_high_simplified <- simplify(
  go_high,
  cutoff = 0.7,        # semantic similarity threshold; lower = more aggressive collapsing
  by = "p.adjust",     # keep the representative term with the best p.adjust
  select_fun = min,    # min p.adjust = most significant
  measure = "Wang",    # semantic similarity measure; Wang is default and works well for BP
  semData = NULL       # will be computed automatically
)

dotplot(go_high_simplified, showCategory = 20) +
  ggtitle(paste("Simplified, higher:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

#low
mapped_low_symbol <- bitr(
  low_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_low <- setdiff(low_gene_symbols, mapped_low_symbol$SYMBOL)

mapped_low_alias <- bitr(
  failed_low,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_low_final <- dplyr::bind_rows(
  mapped_low_symbol,
  mapped_low_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_low <- enrichGO(
  gene          = mapped_low_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)



as.data.frame(go_low) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

# 0 results

dotplot(go_low, showCategory = 15) +
  ggtitle(paste("GO BP enrichment - Lower in CPI colitis:", cluster_to_inspect))+
  theme(
    axis.text.y = element_text(size = 7),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
  )

######### NEXT CLUSTER

cluster_to_inspect <- "gammadelta-like / unconventional T cells"

res_background <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

universe_symbols <- rownames(res_background)

length(universe_symbols)

res4 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPInocol_vs_CPIcol_4"]],
  n = Inf
)$table

res5 <- topTags(
  de_test_list[[cluster_to_inspect]][["CPIcol_vs_UCI_5"]],
  n = Inf
)$table

setequal(rownames(res4), rownames(res5))

mapped_universe <- bitr(
  universe_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed <- setdiff(universe_symbols, mapped_universe$SYMBOL)

mapped_high_alias <- bitr(
  failed,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_universe_final <- dplyr::bind_rows(
  mapped_universe,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)


cluster_cpi_genes <- cpi_colitis_specific_genes_strict %>%
  dplyr::filter(cluster == cluster_to_inspect)

cluster_high_genes <- cluster_cpi_genes %>%
  dplyr::filter(CPI_colitis_direction == "Higher in CPI colitis") %>%
  dplyr::arrange(dplyr::desc(combined_abs_logFC))


high_gene_symbols <- cluster_high_genes$gene

mapped_high_symbol <- bitr(
  high_gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

failed_high <- setdiff(high_gene_symbols, mapped_high_symbol$SYMBOL)

mapped_high_alias <- bitr(
  failed_high,
  fromType = "ALIAS",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_high_final <- dplyr::bind_rows(
  mapped_high_symbol,
  mapped_high_alias
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

go_high <- enrichGO(
  gene          = mapped_high_final$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  universe      = mapped_universe_final$ENTREZID,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE)


as.data.frame(go_high) %>%
  dplyr::select(Description, GeneRatio, p.adjust, Count, geneID) %>%
  dplyr::arrange(p.adjust)

#### 0 results


