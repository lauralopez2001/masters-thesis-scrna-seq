library(dplyr)

overlap_4_5_full_directional_df <- dplyr::bind_rows(
  #get results from every cluster from comparison 4 and 5
  lapply(names(de_test_list), function(cluster_name) {
    
    res4 <- topTags(
      de_test_list[[cluster_name]][["CPInocol_vs_CPIcol_4"]],
      n = Inf
    )$table
    
    res5 <- topTags(
      de_test_list[[cluster_name]][["CPIcol_vs_UCI_5"]],
      n = Inf
    )$table
    
    common_genes <- intersect(rownames(res4), rownames(res5))
    
    data.frame(
      cluster = cluster_name,
      gene = common_genes,
      
      logFC_CPInocol_vs_CPIcol = res4[common_genes, "logFC"],
      FDR_CPInocol_vs_CPIcol   = res4[common_genes, "FDR"],
      
      logFC_CPIcol_vs_UCI = res5[common_genes, "logFC"],
      FDR_CPIcol_vs_UCI   = res5[common_genes, "FDR"],
      
      stringsAsFactors = FALSE
    )
  })
) %>%
  dplyr::mutate(
    #name diference focusing on the sign of the comparison relevant to the base
    sig_comp4 = FDR_CPInocol_vs_CPIcol < 0.05 & abs(logFC_CPInocol_vs_CPIcol) > 1,
    sig_comp5 = FDR_CPIcol_vs_UCI < 0.05 & abs(logFC_CPIcol_vs_UCI) > 1,
    significant_in_both = sig_comp4 & sig_comp5,
    
    #sign of expression in comparison 4
    direction_comp4 = dplyr::case_when(
      logFC_CPInocol_vs_CPIcol > 0 ~ "CPI control > CPI colitis",
      logFC_CPInocol_vs_CPIcol < 0 ~ "CPI colitis > CPI control",
      TRUE ~ "No difference"
    ),
    #sign of expression in comparison 5 
    direction_comp5 = dplyr::case_when(
      logFC_CPIcol_vs_UCI > 0 ~ "CPI colitis > UC inflamed",
      logFC_CPIcol_vs_UCI < 0 ~ "UC inflamed > CPI colitis",
      TRUE ~ "No difference"
    ),
    
    #sign in the overlap
    directional_pattern = dplyr::case_when(
      
      logFC_CPInocol_vs_CPIcol < 0 &
        logFC_CPIcol_vs_UCI > 0 ~
        "Highest in CPI colitis",
      
      logFC_CPInocol_vs_CPIcol > 0 &
        logFC_CPIcol_vs_UCI < 0 ~
        "Lowest in CPI colitis",
      
      logFC_CPInocol_vs_CPIcol > 0 &
        logFC_CPIcol_vs_UCI > 0 ~
        "Intermediate: CPI control > CPI colitis > UC inflamed",
      
      logFC_CPInocol_vs_CPIcol < 0 &
        logFC_CPIcol_vs_UCI < 0 ~
        "Intermediate: UC inflamed > CPI colitis > CPI control",
      
      TRUE ~ "No clear pattern"
    ),
    
    strength_pattern = dplyr::case_when(
      significant_in_both ~ "Strong: significant in both",
      sig_comp4 & !sig_comp5 ~ "Only significant vs CPI control",
      !sig_comp4 & sig_comp5 ~ "Only significant vs UC inflamed",
      TRUE ~ "Not significant"
    ),
    
    combined_abs_logFC = abs(logFC_CPInocol_vs_CPIcol) + abs(logFC_CPIcol_vs_UCI)
  )

#TEST 1
#Get genes relevant specifically for CPI colitis 
cpi_colitis_high_genes <- overlap_4_5_full_directional_df %>%
  dplyr::filter(
    logFC_CPInocol_vs_CPIcol < 0,
    logFC_CPIcol_vs_UCI > 0
  ) %>%
  dplyr::mutate(
    CPI_colitis_pattern = "High in CPI colitis vs CPI control and UCI"
  )
cpi_colitis_low_genes <- overlap_4_5_full_directional_df %>%
  dplyr::filter(
    logFC_CPInocol_vs_CPIcol > 0,
    logFC_CPIcol_vs_UCI < 0
  ) %>%
  dplyr::mutate(
    CPI_colitis_pattern = "Low in CPI colitis vs CPI control and UCI"
  )

cpi_colitis_specific_genes <- dplyr::bind_rows(
  cpi_colitis_high_genes %>%
    dplyr::mutate(CPI_colitis_direction = "Higher in CPI colitis"),
  
  cpi_colitis_low_genes %>%
    dplyr::mutate(CPI_colitis_direction = "Lower in CPI colitis")
)

cpi_colitis_specific_genes <- cpi_colitis_specific_genes %>%
  dplyr::mutate(
    combined_abs_logFC = abs(logFC_CPInocol_vs_CPIcol) + abs(logFC_CPIcol_vs_UCI)
  ) %>%
  dplyr::arrange(
    cluster,
    CPI_colitis_direction,
    dplyr::desc(combined_abs_logFC)
  )

cpi_colitis_specific_genes %>%
  dplyr::count(cluster, CPI_colitis_direction, sort = TRUE)


###strict significance threshold

cpi_colitis_high_genes_strict <- overlap_4_5_full_directional_df %>%
  dplyr::filter(
    FDR_CPInocol_vs_CPIcol < 0.05,
    FDR_CPIcol_vs_UCI < 0.05,
    logFC_CPInocol_vs_CPIcol < -1,
    logFC_CPIcol_vs_UCI > 1
  ) %>%
  dplyr::mutate(
    CPI_colitis_pattern = "High in CPI colitis vs CPI control and UCI"
  )

cpi_colitis_low_genes_strict <- overlap_4_5_full_directional_df %>%
  dplyr::filter(
    FDR_CPInocol_vs_CPIcol < 0.05,
    FDR_CPIcol_vs_UCI < 0.05,
    logFC_CPInocol_vs_CPIcol > 1,
    logFC_CPIcol_vs_UCI < -1
  ) %>%
  dplyr::mutate(
    CPI_colitis_pattern = "Low in CPI colitis vs CPI control and UCI"
  )

cpi_colitis_specific_genes_strict <- dplyr::bind_rows(
  cpi_colitis_high_genes_strict %>%
    dplyr::mutate(CPI_colitis_direction = "Higher in CPI colitis"),
  
  cpi_colitis_low_genes_strict %>%
    dplyr::mutate(CPI_colitis_direction = "Lower in CPI colitis")
)

cpi_colitis_specific_genes_strict <- cpi_colitis_specific_genes_strict %>%
  dplyr::mutate(
    combined_abs_logFC = abs(logFC_CPInocol_vs_CPIcol) + abs(logFC_CPIcol_vs_UCI)
  ) %>%
  dplyr::arrange(
    cluster,
    CPI_colitis_direction,
    dplyr::desc(combined_abs_logFC)
  )

cpi_colitis_specific_genes_strict %>%
  dplyr::count(cluster, CPI_colitis_direction, sort = TRUE)



