create_exonstructure <- function(refgene) {
  exon_structure <- tibble(
    exonStarts = refgene$exonStarts %>% str_remove(",$") %>% str_split(",") %>% .[[1]] %>% as.numeric(),
    exonEnds = refgene$exonEnds %>% str_remove(",$") %>% str_split(",") %>% .[[1]] %>% as.numeric(),
    strand = refgene$strand
  )
  exon_structure

  exon_structure2 <- exon_structure %>%
    mutate(
      cdsStart = refgene$cdsStart,
      cdsEnd = refgene$cdsEnd
    ) %>%
    mutate(
      txStartExon = exonStarts < cdsStart & cdsStart < exonEnds,
      txEndExon = exonStarts < cdsEnd & cdsEnd < exonEnds,
      is_5utr = exonEnds < cdsStart,
      is_3utr = cdsEnd < exonStarts
    ) %>%
    mutate(length_cds = case_when(
      is_5utr ~ 0,
      is_3utr ~ 0,
      txStartExon ~ if_else(strand == "+", exonEnds - cdsStart, exonEnds - cdsStart - 3),
      txEndExon ~ if_else(strand == "+", cdsEnd - exonStarts - 3, cdsEnd - exonStarts),
      TRUE ~ exonEnds - exonStarts
    )) %>%
    mutate(prev_end = lag(exonEnds)) %>%
    return()
  exon_structure2

  if (refgene$strand == "-") {
    exon_structure2 <- exon_structure2 %>% arrange(-exonStarts)
  }

  exon_structure3 <- exon_structure2 %>%
    mutate(
      cum_length = cumsum(length_cds),
      cum_aa_end = cum_length / 3
    ) %>%
    rowid_to_column() %>%
    filter(!is_5utr, !is_3utr) %>%
    mutate(cum_aa_start = lag(cum_aa_end, default = 0))

  exon_structure3

  return(exon_structure3)
}

write_lolliplot <- function(gene, dataset, exon_structure3, refseq_id, cohort, pdf_name) {

  Gene_Name <- gene
  dat_Gene <- dataset
  Gene_Domain <- read.table(str_glue("data/domainlist/{Gene_Name}.txt"),
    sep = "\t", comment = "#",
    header = TRUE,
    stringsAsFactors = FALSE
  )

  Gene_accession <- Gene_Domain$Domain_Name[1]
  Gene_Length <- Gene_Domain$End[1]

  dat_Gene$AAChange_Ac <- str_replace(dat_Gene$vep_HGVSp_Short, "^p\\.[A-Za-z*]+", "") %>%
    str_replace("[A-Za-z]+$", "") %>%
    str_extract("^[0-9]+")

  Mut_Type <- c(
    "Frame_Shift_Ins", "Frame_Shift_Del", "In_Frame_Ins", "In_Frame_Del",
    "Missense_Mutation", "Nonsense_Mutation",
    "Splice_Site", "Nonstop_Mutation"
  )

  Mut_Col <- c(
    "firebrick1", "firebrick1", "yellow1", "yellow1",
    "steelblue3", "darkgoldenrod1",
    "violet", "lightgoldenrod1"
  )

  Mut_Num <- NULL

  for (m in 1:length(Mut_Type)) {
    
    Mut_Pos.m <- as.numeric(as.character(dat_Gene$AAChange_Ac[dat_Gene$vep_Variant_Classification == Mut_Type[m]]))
    Mut_Num.m <- rep(0, (Gene_Length + 1))
    for (i in seq_along(Mut_Pos.m)) {
      Mut_Num.m[Mut_Pos.m[i]] <- Mut_Num.m[Mut_Pos.m[i]] + 1
    }
    Mut_Num <- cbind(Mut_Num, Mut_Num.m)
  }
  colnames(Mut_Num) <- Mut_Type
  Mut_Num_Total <- rowSums(Mut_Num)

  y_max <- max(Mut_Num) + 1

  pdf(file = pdf_name, width = 25, height = 10)

  my_xlim <- c(0, 200)
  my_ylim <- c(-15, 50)
  my_cex <- 2
  my_sp <- 0.03
  plot(0, 2,
    cex = 0, xlim = my_xlim, ylim = my_ylim, xlab = str_glue("{Gene_Name} ({refseq_id}, {Gene_Length}aa)"),
    ylab = "", cex.lab = 2, axes = FALSE, main = cohort, cex.main = 2
  )

  tick_x_num <- floor(Gene_Length / 50)
  axis_x_pos <- c(0, 200)
  axis_x_lab <- c(0, Gene_Length)
  for (i in seq_len(tick_x_num)) {
    axis_x_pos <- c(axis_x_pos, i * 50 * 200 / Gene_Length)
    axis_x_lab <- c(axis_x_lab, i * 50)
  }
  axis(1, at = axis_x_pos, labels = axis_x_lab, pos = -8, lwd = 1.5, cex.axis = 1.5)

  tick_y_num <- floor(y_max / 20)
  axis_y_pos <- c(0, 50)
  axis_y_lab <- c(0, y_max)
  for (i in seq_len(tick_y_num)) {
    axis_y_pos <- c(axis_y_pos, i * 20 * 50 / y_max)
    axis_y_lab <- c(axis_y_lab, i * 20)
  }
  axis(2, at = axis_y_pos, labels = axis_y_lab, pos = -3, lwd = 1.5, cex.axis = 1.5)

  rect(0, -5, 200, 0)
  rect(Gene_Domain[-1,]$Start*200/Gene_Length, -5, Gene_Domain[-1,]$End*200/Gene_Length, 0,
      col = (Gene_Domain[-1, 4]), lwd = 1)
  text (Gene_Domain[-1,]$Start*100/Gene_Length + Gene_Domain[-1,]$End*100/Gene_Length, -2.5,
       Gene_Domain[-1,]$Domain_Name, col = "black", cex = my_cex)

  if (exon_structure3 %>% nrow() > 2) {
    segments(
      x0 = exon_structure3[-1, ]$cum_aa_start * 200 / Gene_Length, y0 = -100,
      y1 = -5, lty = 2, lwd = 0.5
    )
  }

  exon_number <- exon_structure3$rowid
  exon_position <- exon_structure3 %>%
    transmute((cum_aa_start + cum_aa_end) * 0.5) %>%
    .[[1]]

  text(exon_position / Gene_Length * 200,
    -15,
    cex = 1.5,
    labels = exon_number
  )

  for (i in 1:Gene_Length) {
    if (Mut_Num_Total[i] > 0) {
      par(new = T)
      rect((i - 0.1) * 200 / Gene_Length, 0, (i + 0.1) * 200 / Gene_Length, 50 * max(Mut_Num[i, ]) / y_max,
        col = "black",
        border = NA, xlim = my_xlim, ylim = my_ylim
      )
      my_col <- NULL

      for (m in 1:length(Mut_Type)) {
        my_col <- c(my_col, rep(Mut_Col[m], Mut_Num[i, m]))
        par(new = T)
        if (Mut_Num[i, m] > 0) {
          plot(i * 200 / Gene_Length, 50 * Mut_Num[i, m] / y_max,
            xlim = my_xlim, ylim = my_ylim, xlab = "", ylab = "", axes = FALSE,
            cex = my_cex, pch = 21, col = "black", bg = Mut_Col[m]
          )
        }
      }
    }
  }
  dev.off()
}

lolliplot_categories <- function() {
  list(
    levels = c(
      "In-frame indel", "Frameshift indel", "Splice site SNV",
      "Nonsense SNV", "Missense SNV", "Translation start site",
      "Nonstop SNV"
    ),
    colors = c(
      "In-frame indel"   = "yellow1",
      "Frameshift indel" = "firebrick1",
      "Splice site SNV"  = "violet",
      "Nonsense SNV"     = "darkgoldenrod1",
      "Missense SNV"     = "steelblue3",
      "Translation start site" = "yellow3",
      "Nonstop SNV"      = "lightgoldenrod1"
    ),
    map = c(
      In_Frame_Ins      = "In-frame indel",
      In_Frame_Del      = "In-frame indel",
      Frame_Shift_Ins   = "Frameshift indel",
      Frame_Shift_Del   = "Frameshift indel",
      Splice_Site       = "Splice site SNV",
      Nonsense_Mutation = "Nonsense SNV",
      Missense_Mutation = "Missense SNV",
      Translation_Start_Site = "Translation start site",
      Nonstop_Mutation  = "Nonstop SNV"
    )
  )
}

count_mut_by_position <- function(dataset, gene_length, categories,
                                  panel_label = "") {
  cls <- as.character(dataset$vep_Variant_Classification)
  hgvsp <- as.character(dataset$vep_HGVSp_Short)

  aa_chr <- sub("^p\\.[A-Za-z*]+", "", hgvsp)
  aa_chr <- sub("[A-Za-z]+$", "", aa_chr)
  aa <- rep(NA_real_, length(aa_chr))
  has_num <- grepl("^[0-9]+", aa_chr)
  aa[has_num] <- as.numeric(sub("^([0-9]+).*$", "\\1", aa_chr[has_num]))

  cat_of <- unname(categories$map[cls])

  start_lost_na <- !is.na(cat_of) & cat_of == "Translation start site" & is.na(aa)
  if (any(start_lost_na)) {
    aa[start_lost_na] <- 1
    message(sprintf(
      "[%s] aa 位置が取れない start-lost %d 件を aa = 1 として描画",
      panel_label, sum(start_lost_na)
    ))
  }

  unmapped <- sort(unique(cls[is.na(cat_of) & !is.na(cls)]))
  if (length(unmapped) > 0) {
    warning(sprintf(
      "[%s] 未対応の vep_Variant_Classification を %d 件除外: %s",
      panel_label, sum(is.na(cat_of) & !is.na(cls)),
      paste(unmapped, collapse = ", ")
    ), call. = FALSE)
  }

  bad_pos <- !is.na(cat_of) & (is.na(aa) | aa < 1 | aa > gene_length)
  if (any(bad_pos)) {
    warning(sprintf(
      "[%s] aa 位置が 1..%d の範囲外または欠測の変異を %d 件除外（位置: %s）",
      panel_label, gene_length, sum(bad_pos),
      paste(sort(unique(aa[bad_pos])), collapse = ", ")
    ), call. = FALSE)
  }

  keep <- !is.na(cat_of) & !is.na(aa) & aa >= 1 & aa <= gene_length
  tb <- table(
    factor(aa[keep], levels = seq_len(gene_length)),
    factor(cat_of[keep], levels = categories$levels)
  )
  matrix(as.integer(tb),
    nrow = gene_length, ncol = length(categories$levels),
    dimnames = list(NULL, categories$levels)
  )
}

write_lolliplot_mirror <- function(gene,
                                   dataset_top,
                                   dataset_bottom,
                                   refseq_id,
                                   pdf_name,
                                   label_top = "Top",
                                   label_bottom = "Bottom",
                                   domain_dir = "data/domainlist",
                                   exon_structure = NULL,
                                   show_exon = FALSE,
                                   show_legend = TRUE,
                                   y_scale = c("panel", "common"),
                                   x_shrink = 1,
                                   keep_all_x_ticks = FALSE,
                                   pdf_width = 6.85,
                                   pdf_height = 1.95,
                                   pointsize = 6,
                                   point_cex = 1.7,
                                   legend_cex = 1,
                                   legend_x = NULL,
                                   legend_y = NULL,
                                   stick_lwd = 0.5,
                                   box_lwd = 0.6,
                                   mar = c(0.2, 3.5, 0.2, 7.8),
                                   y_title_line = 2.6,
                                   x_tick_by = NULL) {
  y_scale <- match.arg(y_scale)
  stopifnot(!show_exon || !is.null(exon_structure))

  categories <- lolliplot_categories()

  gene_domain <- read.table(file.path(domain_dir, paste0(gene, ".txt")),
    sep = "\t", comment.char = "#", header = TRUE, stringsAsFactors = FALSE
  )
  gene_length <- gene_domain$End[1]
  domains <- gene_domain[-1, , drop = FALSE]

  mat_top <- count_mut_by_position(dataset_top, gene_length, categories, label_top)
  mat_bot <- count_mut_by_position(dataset_bottom, gene_length, categories, label_bottom)
  max_top <- max(mat_top, 0)
  max_bot <- max(mat_bot, 0)

  tk <- pretty(c(0, max(max_top, max_bot, 1)), n = 3)
  step <- max(1, round(tk[2] - tk[1]))
  ymax_top <- max(step, ceiling(max_top / step) * step)
  ymax_bot <- max(step, ceiling(max_bot / step) * step)
  ticks_top <- seq(0, ymax_top, by = step)
  ticks_bot <- seq(0, ymax_bot, by = step)

  if (y_scale == "panel") {
    u_top <- 1
    u_bot <- 1
  } else {
    u_top <- ymax_top / max(ymax_top, ymax_bot)
    u_bot <- ymax_bot / max(ymax_top, ymax_bot)
  }
  half <- 0.09

  base_top <- half + u_top
  base_bot <- -(half + u_bot)

  y_lab_top <- base_top + 0.18
  y_hi <- base_top + 0.26
  y_lab_bot <- base_bot - 0.11
  y_exon <- base_bot - 0.33
  y_axis1 <- base_bot - (if (show_exon) 0.45 else 0.23)
  y_lo <- y_axis1 - 0.15

  if (is.null(x_tick_by)) {
    px <- pretty(c(0, gene_length), n = 8)
    x_tick_by <- px[2] - px[1]
  }
  x_ticks <- seq(0, gene_length, by = x_tick_by)
  x_ticks <- x_ticks[x_ticks < gene_length * 0.97]

  y_of <- function(count, upper) {
    if (upper) half + count / ymax_top * u_top else -half - count / ymax_bot * u_bot
  }

  if (x_shrink != 1) {
    mar_in_lr <- (mar[2] + mar[4]) * pointsize * 1.2 / 72
    pdf_width <- mar_in_lr + (pdf_width - mar_in_lr) * x_shrink
  }

  pdf(file = pdf_name, width = pdf_width, height = pdf_height, pointsize = pointsize)
  on.exit(dev.off(), add = TRUE)
  op <- par(mar = mar, lwd = box_lwd, xpd = NA, xaxs = "i", yaxs = "i")
  on.exit(par(op), add = TRUE)

  plot(0, 0,
    type = "n", xlim = c(0, gene_length), ylim = c(y_lo, y_hi),
    xlab = "", ylab = "", axes = FALSE
  )

  text(gene_length * 0.46, y_lab_top,
    bquote(italic(.(gene)) ~ .(paste0("(", refseq_id, ")"))),
    adj = c(0.5, 0.5), cex = 1
  )
  x_lab <- -0.025 * gene_length
  text(x_lab, y_lab_top, label_top, adj = c(0, 0.5), cex = 1)
  text(x_lab, y_lab_bot, label_bottom, adj = c(0, 0.5), cex = 1)

  axis(2,
    at = c(y_of(rev(ticks_bot), FALSE), y_of(ticks_top, TRUE)),
    labels = c(rev(ticks_bot), ticks_top),
    pos = -0.014 * gene_length, lwd = box_lwd, las = 1,
    cex.axis = 1, tcl = -0.25, mgp = c(3, 0.35, 0)
  )
  mtext("Number of mutations",
    side = 2, line = y_title_line, cex = 1, at = (base_top + base_bot) / 2
  )

  end_lab <- paste0(gene_length, " (amino acids)")
  end_left <- gene_length - strwidth(end_lab, cex = 1) / 2
  if (!keep_all_x_ticks) {
    x_ticks <- x_ticks[x_ticks + strwidth(as.character(x_ticks), cex = 1) / 2 <
      end_left - 1.5 * strwidth("m", cex = 1)]
  }
  axis(1,
    at = c(x_ticks, gene_length),
    labels = c(x_ticks, end_lab),
    pos = y_axis1, lwd = box_lwd, cex.axis = 1, tcl = -0.25, mgp = c(3, 0.30, 0),
    gap.axis = if (keep_all_x_ticks) -1 else NA
  )

  draw_panel <- function(mat, upper) {
    pos <- which(rowSums(mat) > 0)
    if (length(pos) == 0) {
      return(invisible(NULL))
    }
    segments(
      x0 = pos, y0 = y_of(0, upper),
      x1 = pos, y1 = y_of(apply(mat[pos, , drop = FALSE], 1, max), upper),
      lwd = stick_lwd, col = "black"
    )
    for (m in rev(seq_along(categories$levels))) {
      nm <- categories$levels[m]
      idx <- which(mat[, nm] > 0)
      if (length(idx) == 0) next
      points(idx, y_of(mat[idx, nm], upper),
        pch = 21, cex = point_cex, lwd = stick_lwd,
        col = "black", bg = unname(categories$colors[nm])
      )
    }
  }
  draw_panel(mat_top, TRUE)
  draw_panel(mat_bot, FALSE)

  rect(0, -half, gene_length, half, border = "black", col = "white", lwd = box_lwd)
  if (nrow(domains) > 0) {
    rect(domains$Start, -half, domains$End, half,
      col = domains$Color, border = "black", lwd = box_lwd
    )
    nmv <- domains$Domain_Name
    grp <- cumsum(c(TRUE, nmv[-1] != nmv[-length(nmv)]))
    lab <- data.frame(
      name = unname(tapply(nmv, grp, function(x) x[1])),
      start = as.numeric(unname(tapply(domains$Start, grp, min))),
      end = as.numeric(unname(tapply(domains$End, grp, max))),
      stringsAsFactors = FALSE
    )

    gap <- 0.012 * gene_length
    occupied <- list()
    busy <- function(a, b) {
      for (o in occupied) if (a < o[2] && b > o[1]) return(TRUE)
      FALSE
    }

    inside_ok <- rep(FALSE, nrow(lab))
    for (k in seq_len(nrow(lab))) {
      w <- strwidth(lab$name[k], cex = 1)
      if (w <= (lab$end[k] - lab$start[k]) * 0.9) {
        cx <- (lab$start[k] + lab$end[k]) / 2
        text(cx, 0, lab$name[k], cex = 1)
        occupied[[length(occupied) + 1]] <- c(cx - w / 2, cx + w / 2)
        inside_ok[k] <- TRUE
      }
    }

    skipped <- character(0)
    for (k in rev(seq_len(nrow(lab)))) {
      if (inside_ok[k]) next
      nm <- lab$name[k]
      w <- strwidth(nm, cex = 1)
      x1 <- lab$start[k] - gap
      x0 <- x1 - w
      side <- "left"
      if (x0 < 0 || busy(x0 - gap * 0.5, x1 + gap * 0.5)) {
        x0 <- lab$end[k] + gap
        x1 <- x0 + w
        side <- "right"
      }
      if (x1 > gene_length || busy(x0 - gap * 0.5, x1 + gap * 0.5)) {
        skipped <- c(nm, skipped)
        next
      }
      if (side == "left") {
        text(x1, 0, nm, adj = c(1, 0.5), cex = 1)
        segments(x1 + gap * 0.3, 0, lab$start[k], 0, lwd = box_lwd)
      } else {
        text(x0, 0, nm, adj = c(0, 0.5), cex = 1)
        segments(lab$end[k], 0, x0 - gap * 0.3, 0, lwd = box_lwd)
      }
      occupied[[length(occupied) + 1]] <- c(x0, x1)
    }
    if (length(skipped) > 0) {
      message(sprintf(
        "[%s] 場所が足りずラベルを省いたドメイン: %s",
        gene, paste(skipped, collapse = ", ")
      ))
    }
  }

  if (show_exon && nrow(exon_structure) > 2) {
    bnd <- exon_structure$cum_aa_start[-1]
    segments(x0 = bnd, y0 = -half, x1 = bnd, y1 = half, lty = 2, lwd = 0.4)
    text((exon_structure$cum_aa_start + exon_structure$cum_aa_end) / 2,
      y_exon,
      labels = exon_structure$rowid, cex = 0.85
    )
  }

  if (show_legend) {
    present <- categories$levels[colSums(mat_top) + colSums(mat_bot) > 0]
    if (length(present) > 0) {
      legend(
        x = if (is.null(legend_x)) gene_length * 0.955 else legend_x,
        y = if (is.null(legend_y)) y_axis1 + 0.16 else legend_y,
        xjust = 0, yjust = 0,
        legend = present, pch = 21, pt.cex = point_cex, pt.lwd = stick_lwd,
        col = "black", pt.bg = unname(categories$colors[present]),
        bty = "n", cex = legend_cex, y.intersp = 1.1, x.intersp = 0.8
      )
    }
  }

  invisible(list(
    gene_length = gene_length,
    max_top = max_top, max_bot = max_bot,
    ymax_top = ymax_top, ymax_bot = ymax_bot, step = step,
    pdf_width = pdf_width
  ))
}
