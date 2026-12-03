left_join2 <- function(x,y, by = NULL){
  tmp <- nrow(x)
  output <- x %>% 
    left_join(y, by = by)
  if (nrow(output) != tmp){
    stop("something wrong")
  }
  return(output)
}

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
