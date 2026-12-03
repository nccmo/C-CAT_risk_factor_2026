SmokingAssociatedTSGs <- function(
    mycancertypes,
    sig_path = "result/table/analysis/mutation/significant_up_mutation_combinations.tsv",
    bailey_path = "ref/Bailey_Cell_2018/1-s2.0-S009286741830237X-mmc1.xlsx") {

  if (!file.exists(sig_path)) {
    stop(str_glue(
      "有意な組み合わせの表が見つかりません: {sig_path}\n",
      "  3_analysis/2_mutation/5_driver_enrichment_plot.Rmd を先に knit してください。"
    ))
  }
  if (!file.exists(bailey_path)) {
    stop(str_glue("Bailey Cell 2018 の supplementary が見つかりません: {bailey_path}"))
  }

  bailey_symbol_updates <- c(
    "WHSC1" = "NSD2"
  )

  tsg_symbols <- readxl::read_xlsx(
      bailey_path,
      sheet = "Table S1",
      range = readxl::cell_limits(c(4, 1), c(NA, 12))
    ) %>%
    dplyr::select(Gene, prediction = `Tumor suppressor or oncogene prediction (by 20/20+)`) %>%
    filter(!is.na(Gene), prediction %in% c("tsg", "possible tsg")) %>%
    mutate(Gene = dplyr::coalesce(unname(bailey_symbol_updates[Gene]), Gene)) %>%
    pull(Gene) %>%
    unique()

  genes_sig <- read_tsv(sig_path, na = "", show_col_types = FALSE) %>%
    filter(cancertype %in% mycancertypes, is_sig_label == "Ever") %>%
    arrange(qval_all_smoking_multivar_alcsmkage) %>%
    pull(Gene) %>%
    unique()

  res <- genes_sig[genes_sig %in% tsg_symbols]

  if (length(res) == 0) {
    stop(str_glue(
      "{str_c(mycancertypes, collapse = '/')} で有意な TSG が 1 つもありません ",
      "(有意な遺伝子 {length(genes_sig)} 件: {str_c(genes_sig, collapse = ', ')})。",
      "5_driver_enrichment_plot.Rmd の出力か Bailey の参照を確認してください。"
    ))
  }
  res
}
