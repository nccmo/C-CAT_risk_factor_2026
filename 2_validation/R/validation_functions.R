ReadGACRatioCalls <- function(path, genes) {
    input <- file(path, open = "rt")
    on.exit(close(input))
    header <- strsplit(readLines(input, n = 1L), "\t", fixed = TRUE)[[1]]
    stopifnot(identical(header[c(1L, 2L, 10L)], c("sample", "gene", "median")))
    pattern <- paste0("^[^\t]+\t(", paste(genes, collapse = "|"), ")\t")

    chunks <- list()
    repeat {
        lines <- readLines(input, n = 500000L)
        if (length(lines) == 0L) break
        fields <- strsplit(grep(pattern, lines, value = TRUE), "\t", fixed = TRUE)
        fields <- fields[lengths(fields) >= 10L]
        if (length(fields) == 0L) next
        chunks[[length(chunks) + 1L]] <- tibble(
            sample = vapply(fields, `[[`, character(1), 1L),
            gene = vapply(fields, `[[`, character(1), 2L),
            median = as.numeric(vapply(fields, `[[`, character(1), 10L))
        )
    }

    bind_rows(tibble(sample = character(), gene = character(), median = double()), bind_rows(chunks)) %>%
        filter(is.finite(median)) %>%
        group_by(sample, gene) %>%
        summarise(amp = any(median >= 4), .groups = "drop")
}

PerformFisherAlteration <- function(df_cases, alt_cases, gene_symbol, cancertype) {
    df_summary <- df_cases %>%
        filter(smoking_status_2groups %in% c("Never", "Ever")) %>%
        mutate(
            alt_status = factor(if_else(Tumor_Sample_Barcode %in% alt_cases, "Alt", "WT"),
                                levels = c("WT", "Alt")),
            smoking_status_2groups = factor(smoking_status_2groups, levels = c("Never", "Ever"))
        )
    mat <- xtabs(~ alt_status + smoking_status_2groups, data = df_summary)
    res <- fisher.test(mat)
    tibble(gene_symbol = gene_symbol, cancertype = cancertype,
           n_alt_ever = unname(mat["Alt", "Ever"]), n_wt_ever = unname(mat["WT", "Ever"]),
           n_alt_never = unname(mat["Alt", "Never"]), n_wt_never = unname(mat["WT", "Never"]),
           p_fisher = res$p.value, OR_fisher = unname(res$estimate))
}

EmptyValidationResults <- function() {
    tibble(gene_symbol = character(), cancertype = character(),
           n_alt_ever = integer(), n_wt_ever = integer(),
           n_alt_never = integer(), n_wt_never = integer(),
           p_fisher = double(), OR_fisher = double())
}

PlotValidation <- function(df_results, low_frequency_limit = 0.2) {
ls_plots <- vector("list", length = nrow(df_results))
for (i in seq_len(nrow(df_results))) {
    cancertype_tmp <- df_results$cancertype[i]
    gene_symbol_tmp <- df_results$gene_symbol[i]
    df_res_tmp <- df_results[i, ]
    if (!is.na(df_res_tmp$p_fisher)) {
        p_value_tmp <- formatC(df_res_tmp$p_fisher, format = "g", digits = 2, flag = "#")
        OR_tmp <- formatC(df_res_tmp$OR_fisher, format = "g", digits = 2, flag = "#")
        plot_title_tmp <- str_glue("{cancertype_tmp} - {gene_symbol_tmp}")
        plot_subtitle_tmp <- str_glue("(P = {p_value_tmp}, OR = {OR_tmp})")
        df_plot_tmp <- tibble(
            smoking_status_2groups = c("Ever", "Never"),
            frac = c(df_res_tmp$n_alt_ever / (df_res_tmp$n_alt_ever + df_res_tmp$n_wt_ever),
                     df_res_tmp$n_alt_never / (df_res_tmp$n_alt_never + df_res_tmp$n_wt_never)),
            mut_samples = c(df_res_tmp$n_alt_ever, df_res_tmp$n_alt_never),
            num_samples = c(df_res_tmp$n_alt_ever + df_res_tmp$n_wt_ever, df_res_tmp$n_alt_never + df_res_tmp$n_wt_never)
        )
        ylimit <- if (max(df_plot_tmp$frac) < low_frequency_limit) {
            low_frequency_limit
        } else if (max(df_plot_tmp$frac) < 0.5) {
            0.5
        } else {1}  

        p <- df_plot_tmp %>% 
          mutate(smoking_status_2groups = factor(smoking_status_2groups, levels = c("Never", "Ever"))) %>%
          ggplot(aes(x = smoking_status_2groups, y = frac, fill = smoking_status_2groups)) +
            geom_bar(stat = "identity") +
            geom_text(aes(label = str_glue("({mut_samples}/{num_samples})")), vjust = -0.5) +
            scale_y_continuous(limits = c(0, ylimit), expand = c(0, 0), breaks = seq(0, ylimit, 0.1)) +
            scale_fill_manual(values = Smoking2groups_colors) +
            labs(x = "", y = "Fraction of altered cases",
                 title = plot_title_tmp,
                 subtitle = plot_subtitle_tmp) +
            theme(aspect.ratio = 3/2,
                  legend.position = "none")
        ls_plots[[i]] <- p
    } else {
        ls_plots[[i]] <- ggplot() + 
            labs(title = str_glue("{cancertype_tmp} - {gene_symbol_tmp} (No data)")) +
            theme_void()
    }
}

    return(ls_plots)
}

PerformFisher <- function(df_case_tmp, df_mut_tmp, gene_symbol, mycancertype) {
    mut_cases <- df_mut_tmp %>%
        filter(vep_Hugo_Symbol == gene_symbol) %>%
        pull(Tumor_Sample_Barcode) %>%
        unique()
    PerformFisherAlteration(df_case_tmp, mut_cases, gene_symbol, mycancertype)
}

GetSignificantMutationGenes <- function(cancertype_filter) {
    read_tsv("../v8_submission/result/table/analysis/mutation/driver_mutation_enrichment_multivariate.tsv",
             show_col_types = FALSE) %>%
        mutate(is_sig_label = case_when(
            qval_all_smoking_multivar_alcsmkage < 0.05 & OR_smoking_multivar_alcsmkage >= 2^(1/2) ~ "ever",
            qval_all_smoking_multivar_alcsmkage < 0.05 & OR_smoking_multivar_alcsmkage < 1/2^(1/2) ~ "never",
            TRUE ~ "not_sig"
        )) %>%
        filter(is_sig_label != "not_sig", cancertype %in% cancertype_filter) %>%
        pull(Gene) %>%
        unique()
}

GetSignificantFusionGenes <- function(cancertype_filter) {
    read_tsv("../v8_submission/result/table/analysis/fusion/driver_fusion_enrichment_multivariate.tsv",
             show_col_types = FALSE) %>%
        mutate(is_sig_label = case_when(
            qval_all_smoking_multivar_alcsmkage < 0.05 & OR_smoking_multivar_alcsmkage >= 2^0.5 ~ "ever",
            qval_all_smoking_multivar_alcsmkage < 0.05 & OR_smoking_multivar_alcsmkage < 1/2^0.5 ~ "never",
            TRUE ~ "not_sig"
        )) %>%
        filter(is_sig_label != "not_sig", cancertype %in% cancertype_filter) %>%
        pull(gene) %>%
        unique()
}

AddMutationStatusColumns <- function(df, genes, df_mut_source) {
    if (length(genes) == 0) return(df)
    df_flags <- purrr::map_dfc(genes, function(g) {
        alt_samples <- df_mut_source %>%
            filter(vep_Hugo_Symbol == g) %>%
            pull(Tumor_Sample_Barcode) %>%
            unique()
        tibble(!!str_glue("{g}_mut") := df$Tumor_Sample_Barcode %in% alt_samples)
    })
    dplyr::bind_cols(df, df_flags)
}

AddFusionStatusColumns <- function(df, genes, df_fusion_source,
                                    patient_col = "Patient_Barcode", avail_col = "RNAseq_avail") {
    if (length(genes) == 0) return(df)
    df_flags <- purrr::map_dfc(genes, function(g) {
        alt_patients <- df_fusion_source %>%
            filter(Gene_A == g | Gene_B == g) %>%
            pull(SampleID) %>%
            str_sub(1, 12) %>%
            unique()
        tibble(!!str_glue("{g}_fusion") := if_else(df[[avail_col]],
                                                     df[[patient_col]] %in% alt_patients,
                                                     NA))
    })
    dplyr::bind_cols(df, df_flags)
}

CombineSurvplotWithTable <- function(p_surv, xlimit, break_by = xlimit / 4, table_height = 0.25) {
  if (is.null(p_surv$table)) {
    return(p_surv$plot)
  }

  x_scale <- scale_x_continuous(breaks = seq(0, xlimit, by = break_by),
                                expand = c(0, 0))

  side_margin <- margin(t = 5.5, r = 20, b = 5.5, l = 20)

  p_main <- p_surv$plot
  p_main$theme$aspect.ratio <- NULL
  p_main <- suppressMessages(p_main + x_scale + coord_cartesian(xlim = c(0, xlimit))) +
    theme(plot.margin = side_margin)

  y_scale <- p_surv$table$scales$get_scales("y")
  strata_labels <- if (!is.null(y_scale) && is.character(y_scale$labels)) {
    scale_y_discrete(breaks = y_scale$breaks,
                     labels = sub("^[^=]*=", "", y_scale$labels))
  } else {
    NULL
  }

  p_table <- suppressMessages(
    p_surv$table +
      x_scale +
      strata_labels +
      labs(title = "Number at risk", x = NULL, y = NULL) +
      theme(
        plot.title = element_text(size = 10),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line = element_blank(),
        axis.ticks.y = element_blank(),
        plot.margin = side_margin
      ) +
      coord_cartesian(xlim = c(0, xlimit), clip = "off")
  )

  if (!is.null(p_table$theme$axis.text.y)) {
    p_table$theme$axis.text.y$margin <- margin(r = 12)
  }

  patchwork::wrap_plots(
    p_main, p_table,
    ncol = 1,
    heights = c(1 - table_height, table_height)
  )
}
