attach_astk <- function(p_val) {
  if (is.nan(p_val)) {
    return("NaN")
  } else if (p_val < 0.001) {
    return(str_glue("{signif(p_val, 3)}***"))
  } else if (p_val < 0.01) {
    return(str_glue("{signif(p_val, 3)}**"))
  } else if (p_val < 0.05) {
    return(str_glue("{signif(p_val, 3)}*"))
  } else if (p_val >= 0.05) {
    return(as.character(signif(p_val, 3)))
  }
}

read_refmismatch_keys <- function(path) {
  if (!file.exists(path)) {
    stop("refmismatch.tsv が見つかりません: ", path, "\n",
         "  SHIROKANE の result/<project>/dataprep/ から持ち帰ってください。\n",
         "  2026-11-17 より前の dataprep.sh で注釈した結果にはこのファイルが無い。\n",
         "  その場合は dataprep.sh だけ流し直せば生成される (VEP/ANNOVAR の再実行は不要)。")
  }
  read_tsv(path, col_types = cols(.default = "c")) %>%
    pull(ANNOVARINFO) %>%
    str_remove("^ANNOVARINFO=") %>%
    unique()
}

drop_ref_mismatch <- function(df, path, key_col = "MUTKEY") {
  keys <- read_refmismatch_keys(path)
  n_before <- nrow(df)
  out <- df %>% filter(!(.data[[key_col]] %in% keys))
  message("REF_MISMATCH 除外: ", n_before - nrow(out), " 行",
          "  (refmismatch.tsv のキー ", length(keys), " 件)",
          " -> 残り ", nrow(out), " 行")
  out
}
