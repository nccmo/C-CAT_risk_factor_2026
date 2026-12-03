SURV_COVARIATES <- c("Age", "PS_group")

SMOKING_PALETTE <- c("#66C2A5", "#FC8D62")
ALCOHOL_PALETTE <- c("#8DA0CB", "#A6D854")

NaCoxRow <- function(note = NA_character_) {
  tibble(
    hr_coxph           = NA_real_,
    hr_coxph_conf_low  = NA_real_,
    hr_coxph_conf_high = NA_real_,
    pval_coxph         = NA_real_,
    n_model            = NA_integer_,
    n_event            = NA_integer_,
    note               = note
  )
}

TidyCoxph <- function(fit, term = NULL) {
  d <- broom::tidy(fit, conf.int = TRUE)
  i <- if (is.null(term)) 1L else match(term, d$term)

  if (is.na(i)) {
    return(NaCoxRow(note = str_glue("term not found: {term}")))
  }

  tibble(
    hr_coxph           = exp(d$estimate[i]),
    hr_coxph_conf_low  = exp(d$conf.low[i]),
    hr_coxph_conf_high = exp(d$conf.high[i]),
    pval_coxph         = d$p.value[i],
    n_model            = as.integer(fit$n),
    n_event            = as.integer(fit$nevent),
    note               = NA_character_
  )
}

TidyCoxphf <- function(fit, term = NULL) {
  s  <- summary(fit)
  nm <- names(s$coefficients)
  i  <- if (is.null(term)) 1L else match(term, nm)

  if (is.na(i)) {
    return(NaCoxRow(note = str_glue("term not found (coxphf): {term}")))
  }

  tibble(
    hr_coxph           = exp(s$coefficients[[i]]),
    hr_coxph_conf_low  = s$ci.lower[[i]],
    hr_coxph_conf_high = s$ci.upper[[i]],
    pval_coxph         = s$prob[[i]],
    n_model            = as.integer(fit$n),
    n_event            = NA_integer_,
    note               = "coxphf (complete separation)"
  )
}

SafeCoxFit <- function(formula, mydf, term = NULL) {
  warn <- NULL

  fit <- tryCatch(
    withCallingHandlers(
      coxph(formula, data = as.data.frame(mydf)),
      warning = function(w) {
        warn <<- conditionMessage(w)
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) structure(list(msg = conditionMessage(e)), class = "cox_failed")
  )

  if (inherits(fit, "cox_failed")) {
    return(list(fit = NULL, stat = NaCoxRow(note = fit$msg)))
  }

  if (!is.null(warn) && grepl("coefficient may be infinite", warn)) {
    message("Complete separation detected -> using coxphf")
    fit <- coxphf(formula, data = as.data.frame(mydf))
    return(list(fit = fit, stat = TidyCoxphf(fit, term)))
  }

  list(fit = fit, stat = TidyCoxph(fit, term))
}

CombineSurvplotWithTable <- function(p_surv, xlimit, table_height = 0.25) {
  if (is.null(p_surv$table)) {
    return(p_surv$plot)
  }

  x_scale <- scale_x_continuous(breaks = seq(0, xlimit, by = xlimit / 4),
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
      scale_x_continuous(breaks = seq(0, xlimit, by = xlimit / 4),
                         limits = c(0, xlimit), expand = c(0, 0)) +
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

FormatHrCaption <- function(label, s) {
  if (is.na(s$hr_coxph)) {
    return(str_glue("{label}: not estimable"))
  }
  str_glue(
    "{label}: HR {sprintf('%.2f', s$hr_coxph)} ",
    "({sprintf('%.2f', s$hr_coxph_conf_low)}-{sprintf('%.2f', s$hr_coxph_conf_high)}), ",
    "P = {attach_astk(s$pval_coxph)}"
  )
}

DrawSurvCore <- function(fit_km, mydata, palette, xlimit, mytitle,
                         subtitle, caption, table_height = 0.25,
                         risk_break_by = xlimit / 4) {

  p_surv <- ggsurvplot(
    fit_km,
    data          = as.data.frame(mydata),
    pval          = FALSE,
    risk.table    = TRUE,
    title         = mytitle,
    subtitle      = subtitle,
    caption       = caption,
    font.subtitle = c(size = 12),
    font.caption  = c(size = 12),
    xlim          = c(0, xlimit),
    break.x.by    = risk_break_by,
    palette       = palette,
    censor        = FALSE,
    xlab          = "Months",
    ylab          = "OS probability",
    legend        = "none"
  )

  p_surv$plot <- suppressMessages(
    p_surv$plot + scale_y_continuous(limits = c(0, 1), expand = c(0, 0))
  )

  CombineSurvplotWithTable(p_surv, xlimit, table_height)
}

FitSurvSmoking <- function(mydf, cancertype, covariates = SURV_COVARIATES) {
  df <- mydf %>%
    mutate(
      smoking_group = factor(smoking_group, levels = c("Never", "Ever")),
      alcohol_group         = factor(alcohol_group,         levels = c("FALSE", "TRUE"))
    )

  fml <- reformulate(
    c("smoking_group", "alcohol_group", covariates),
    response = quote(Surv(OS_months, OS))
  )

  res <- SafeCoxFit(fml, df, term = "smoking_groupEver")

  summary_row <- bind_cols(
    tibble(
      cancertype = cancertype,
      term       = "smoking",
      sample_num = nrow(df),
      ever_num   = sum(df$smoking_group == "Ever",  na.rm = TRUE),
      never_num  = sum(df$smoking_group == "Never", na.rm = TRUE)
    ),
    res$stat
  ) %>%
    select(cancertype, term, sample_num, ever_num, never_num,
           hr_coxph, hr_coxph_conf_low, hr_coxph_conf_high, pval_coxph,
           everything())

  structure(
    list(
      cancertype = cancertype,
      exposure   = "smoking",
      data       = df,
      formula    = fml,
      fit_cox    = res$fit,
      fit_km     = survfit(Surv(OS_months, OS) ~ smoking_group,
                           data = as.data.frame(df)),
      summary    = summary_row
    ),
    class = c("surv_smoking", "surv_fit_result")
  )
}

DrawSurvSmoking <- function(res, xlimit = 24, mytitle = res$cancertype,
                            table_height = 0.25, risk_break_by = xlimit / 4) {
  s <- res$summary
  DrawSurvCore(
    fit_km       = res$fit_km,
    mydata       = res$data,
    palette      = SMOKING_PALETTE,
    xlimit       = xlimit,
    mytitle      = mytitle,
    subtitle     = str_glue("Ever: {s$ever_num}, Never: {s$never_num}"),
    caption      = FormatHrCaption("Ever vs Never", s),
    table_height = table_height,
    risk_break_by = risk_break_by
  )
}

FitSurvAlcohol <- function(mydf, cancertype, covariates = SURV_COVARIATES) {
  df <- mydf %>%
    mutate(
      alcohol_group         = factor(alcohol_group,         levels = c("FALSE", "TRUE")),
      smoking_group = factor(smoking_group, levels = c("Never", "Ever"))
    )

  fml <- reformulate(
    c("alcohol_group", "smoking_group", covariates),
    response = quote(Surv(OS_months, OS))
  )

  res <- SafeCoxFit(fml, df, term = "alcohol_groupTRUE")

  summary_row <- bind_cols(
    tibble(
      cancertype = cancertype,
      term       = "alcohol",
      sample_num = nrow(df),
      true_num   = sum(df$alcohol_group == "TRUE",  na.rm = TRUE),
      false_num  = sum(df$alcohol_group == "FALSE", na.rm = TRUE)
    ),
    res$stat
  ) %>%
    select(cancertype, term, sample_num, true_num, false_num,
           hr_coxph, hr_coxph_conf_low, hr_coxph_conf_high, pval_coxph,
           everything())

  structure(
    list(
      cancertype = cancertype,
      exposure   = "alcohol",
      data       = df,
      formula    = fml,
      fit_cox    = res$fit,
      fit_km     = survfit(Surv(OS_months, OS) ~ alcohol_group,
                           data = as.data.frame(df)),
      summary    = summary_row
    ),
    class = c("surv_alcohol", "surv_fit_result")
  )
}

DrawSurvAlcohol <- function(res, xlimit = 24, mytitle = res$cancertype,
                            table_height = 0.25, risk_break_by = xlimit / 4) {
  s <- res$summary
  DrawSurvCore(
    fit_km       = res$fit_km,
    mydata       = res$data,
    palette      = ALCOHOL_PALETTE,
    xlimit       = xlimit,
    mytitle      = mytitle,
    subtitle     = str_glue("TRUE: {s$true_num}, FALSE: {s$false_num}"),
    caption      = FormatHrCaption("TRUE vs FALSE", s),
    table_height = table_height,
    risk_break_by = risk_break_by
  )
}

SubsetCancer <- function(mydf, cancertype, cancer_col = "cancertype_CCAT") {
  if (identical(cancertype, "All")) {
    return(mydf)
  }
  mydf %>% filter(.data[[cancer_col]] == cancertype)
}

ListFailedFits <- function(df_res) {
  if (!"note" %in% names(df_res)) return(df_res[0, ])
  df_res %>% filter(!is.na(note))
}
