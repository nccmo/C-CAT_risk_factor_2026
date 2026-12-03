edgeR_limmavoom <- function(matA, matB, gene_symbols = NULL) {
  
  counts <- cbind(matA, matB)
  group <- factor(c(rep("A", ncol(matA)), rep("B", ncol(matB))))
  rownames(counts) <- rownames(matA)
  dge0 <- DGEList(counts = counts)
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)

  keep <- filterByExpr(dge0)
  dge0 <- dge0[keep, , keep.lib.sizes=FALSE]

  dge <- calcNormFactors(dge0, method = "TMM")
  v <- voom(dge, design = design, plot = TRUE)

  fit0 <- lmFit(object = v, design = design)
  cont <- makeContrasts(A_vs_B = A - B, levels = design)
  fit1 <- contrasts.fit(fit0, cont)
  fit2 <- eBayes(fit1)
  df_res <- topTable(fit2, coef = "A_vs_B", number = Inf, sort.by = "P") %>%
    rownames_to_column("entrezgene_id") %>%
    as_tibble() %>%
    left_join(df_gene_map_mm, by = "entrezgene_id") %>%
    dplyr::select(entrezgene_id, mgi_symbol, logFC, t, P.Value, adj.P.Val, AveExpr, everything()) %>%
    dplyr::rename(
      baseMean = AveExpr,
      log2FoldChange = logFC,
      stat = t,
      pvalue = P.Value,
      padj = adj.P.Val
    ) %>%
    arrange(stat)
  return(df_res)
}

msigdb_dir_mm <- "ref/msigdb/msigdb_v2026.1.Mm/"
gmt_hallmark_mm <- "mh.all.v2026.1.Mm.entrez.gmt"
ls_hallmark_mm <- gmtPathways(fs::path(msigdb_dir_mm, gmt_hallmark_mm))

cellcycle_pathways_mm <- c(
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_MYC_TARGETS_V2"
)
inflammation_pathways_mm <- c(
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE"
)
stopifnot(all(c(cellcycle_pathways_mm, inflammation_pathways_mm) %in% names(ls_hallmark_mm)))

cellcycle_label_cand <- ls_hallmark_mm[cellcycle_pathways_mm] %>%
  unlist() %>% unname() %>% unique()
inflammation_label_cand <- ls_hallmark_mm[inflammation_pathways_mm] %>%
  unlist() %>% unname() %>% unique()

PlotVolcanoP <- function(df_res, title, compare, logFC_cap = 2.5, logfc_threshold = 0.5, p_threshold = 0.01,
                         label_genes = TRUE, point_size = 1.5, point_stroke = 0.5) {

  compare <- match.arg(compare, c("Smoking", "RNF43"))

  df_plot <- df_res %>%
    mutate(
      diffexpressed = case_when(
        log2FoldChange >= logfc_threshold & pvalue < p_threshold  ~ "UP",
        log2FoldChange <= -logfc_threshold & pvalue < p_threshold ~ "DOWN",
        TRUE ~ "NO"
      )
    ) %>% 
    mutate(log2FoldChange = case_when(
      log2FoldChange > logFC_cap ~ logFC_cap,
      log2FoldChange < -logFC_cap ~ -logFC_cap,
      TRUE ~ log2FoldChange
    )) %>%
    mutate(log10p = -log10(pvalue)) %>% 
    mutate(log10p = if_else(log10p > 5, 5, log10p)) 

  if (compare == "Smoking") {
      df_label <- df_plot %>%
        filter((diffexpressed == "UP" &  entrezgene_id %in% inflammation_label_cand) | (diffexpressed == "DOWN" &  entrezgene_id %in% cellcycle_label_cand))
  } else {
      df_label <- df_plot %>%
        filter((diffexpressed == "DOWN" &  entrezgene_id %in% inflammation_label_cand) | (diffexpressed == "UP" &  entrezgene_id %in% cellcycle_label_cand))
  }

  n_up <- sum(df_plot$diffexpressed == "UP")
  n_down <- sum(df_plot$diffexpressed == "DOWN")

  x_breaks <- sort(unique(c(-logFC_cap, seq(-floor(logFC_cap), floor(logFC_cap)), logFC_cap)))
  x_labels <- as.character(x_breaks)

  y_breaks <- 0:5
  y_labels <- as.character(y_breaks)

  p <- df_plot %>%
    ggplot(aes(x = log2FoldChange, y = log10p)) +
    geom_point(aes(color = diffexpressed), alpha = 0.6, size = point_size, shape = 16, stroke = point_stroke) +
    geom_hline(yintercept = -log10(p_threshold), linetype = "dashed", color = "gray50") +
    geom_vline(xintercept = c(-logfc_threshold, logfc_threshold), linetype = "dashed", color = "gray50") +
    scale_color_manual(values = c("UP" = "red", "DOWN" = "blue", "NO" = "grey")) +
    scale_x_continuous(limits = c(-logFC_cap, logFC_cap), breaks = x_breaks, labels = x_labels) +
    scale_y_continuous(limits = c(0, 5), breaks = y_breaks, labels = y_labels) +
    annotate("text", x = (logfc_threshold + logFC_cap) / 2, y = 4.7, label = str_glue("{n_up} genes"), color = "red", size = 4) +
    annotate("text", x = -(logfc_threshold + logFC_cap) / 2, y = 4.7, label = str_glue("{n_down} genes"), color = "blue", size = 4) +
    (if (label_genes) {
      geom_text_repel(
        data = df_label,
        aes(label = mgi_symbol),
        size = 3.5,
        box.padding = 1.2,
        nudge_y = 0.3,
        point.size = 0,
        point.padding = grid::unit(0.1, "pt"),
        min.segment.length = 0,
        segment.color = "black",
        segment.size = 0.3,
        max.overlaps = Inf
      )
    } else NULL) +
    labs(
      title = str_glue("{title}"),
      subtitle = str_glue("Cutoff: |logFC| >= {logfc_threshold} & P < {p_threshold}"),
      x = expression(log[2](fold~change)),
      y = expression(-log[10](italic(P)~value))
    ) +
    theme(aspect.ratio = 1)
  return(p)
}

msigdb_dir <- msigdb_dir_mm
msigdbs <- gmt_hallmark_mm

performGSEA <- function(genelist) {
  res <- list()
  for (gmt in msigdbs) {
    loginfo("MSigDB analysis for %s", gmt)
    gs <- fgsea(
      pathways = gmtPathways(fs::path(msigdb_dir, gmt)),
      stats = genelist,
      eps = 0,
      scoreType = "std",
      gseaParam = 0,
    )
    res[[gmt]] <- as_tibble(gs) %>%
      mutate(
        gmt = gmt,
        .before = 1
      ) %>%
      mutate(leadingEdge = map_chr(leadingEdge, ~ str_c(.x, collapse = ";"))) %>%
      arrange(padj)
  }
  return(res)
}

MakeEnrichmentPlot <- function(pathway, df_hallmark, stats, ls_geneset) {
  geneset <- ls_geneset[[pathway]]
  n <- length(stats)
  xlim_common <- c(0, n + 1)
  border_lwd <- 0.5
  
  pathway2 <- df_hallmark %>%
    filter(pathway == !!pathway) %>%
    pull(pathway2)
  nes_val <- df_hallmark %>%
    filter(pathway == !!pathway) %>%
    pull(NES)
  pval <- df_hallmark %>%
    filter(pathway == !!pathway) %>%
    pull(pval)
  qval <- df_hallmark %>%
    filter(pathway == !!pathway) %>%
    pull(padj)
  
  p_es <- plotEnrichment(
    pathway = geneset,
    stats = stats,
    gseaParam = 0
  )
  p_es$layers <- Filter(function(l) {
    !inherits(l$geom, "GeomSegment") &&
      !(inherits(l$geom, "GeomHline") && identical(l$aes_params$colour, "red"))
  }, p_es$layers)
  
  p_es <- p_es +
    labs(
      title = str_glue("{pathway2}"),
      subtitle = str_glue("NES={round(nes_val, 2)}, pval={signif(pval, 2)}, qval={signif(qval, 2)}"),
      x = NULL,
      y = "Enrichment Score"
    ) +
    scale_x_continuous(limits = xlim_common, expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    annotate("segment", x = -Inf, xend = Inf, y = Inf, yend = Inf, linewidth = border_lwd) +
    annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf, linewidth = border_lwd) +
    annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf, linewidth = border_lwd) +
    theme(
      plot.title = element_text(size = 14),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(5.5, 5.5, 0, 5.5)
    )
  
  df_hit <- tibble(x = sort(match(geneset, names(stats))))
  p_hit <- df_hit %>%
    ggplot(aes(x = x, y = 1)) +
    geom_linerange(aes(ymin = 0, ymax = 1), linewidth = 0.25) +
    labs(x = NULL) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin = margin(0, 5.5, 0, 5.5)
    ) +
    scale_x_continuous(limits = xlim_common, expand = c(0, 0)) +
    scale_y_continuous(NULL, breaks = NULL, expand = c(0, 0)) +
    annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf, linewidth = border_lwd) +
    annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf, linewidth = border_lwd)
  
  df_rank <- tibble(
    x = seq_along(stats),
    y = stats
  )
  p_rank <- df_rank %>%
    ggplot(aes(x = x, y = y)) +
    geom_area() +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    labs(
      x = "Rank in ordered gene list",
      y = "Ranking\nmetric"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      plot.margin = margin(0, 5.5, 5.5, 5.5),
      axis.ticks = element_line(colour = "black", linewidth = 0.3)
    ) +
    scale_x_continuous(
      limits = xlim_common, expand = c(0, 0),
      breaks = c(0, 5000, 10000)
    ) +
    scale_y_continuous(expand = c(0, 0)) +
    annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf, linewidth = border_lwd) +
    annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf, linewidth = border_lwd) +
    annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf, linewidth = border_lwd)
  
  return(p_es / p_hit / p_rank + plot_layout(heights = c(2, 1, 2)))
}

.mm_entrez <- as.character(AnnotationDbi::keys(org.Mm.eg.db, keytype = "ENTREZID"))
.mm_symbol_list <- AnnotationDbi::mapIds(
  org.Mm.eg.db,
  keys = .mm_entrez,
  keytype = "ENTREZID",
  column = "SYMBOL",
  multiVals = "list"
)
.mm_symbol_list <- lapply(.mm_symbol_list, function(x) {
  x <- as.character(x)
  unique(x[!is.na(x) & nzchar(x)])
})

df_gene_map_mm <- tibble::tibble(
  entrezgene_id = .mm_entrez,
  mgi_symbol = vapply(.mm_symbol_list[.mm_entrez],
                      function(x) if (length(x) == 1L) x else NA_character_,
                      character(1))
)

if (anyNA(df_gene_map_mm$mgi_symbol)) {
  message(sprintf("org.Mm.eg.db: symbol が一意に決まらない entrez を %d 件 NA にしました",
                  sum(is.na(df_gene_map_mm$mgi_symbol))))
}
