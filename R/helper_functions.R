#' Internal helper for enrichment network plots
#'
#' @keywords helper functions


make_sample_pallete<-function(samples){
  samples<-unique(as.character(samples))
  n<-length(samples)
  base_cols<-ggsci::pal_aaas()(10)
  if(n>length(base_cols)){
    cols<-grDevices::colorRampPalette(base_cols)(n)
  }else{
    cols<-base_cols[seq_len(n)]
  }
  setNames(cols, samples)
}

theme_pub <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      axis.line         = element_line(linewidth = 0.4, color = "black"),
      axis.ticks        = element_line(linewidth = 0.4, color = "black"),
      axis.text         = element_text(size = base_size - 1, color = "black"),
      axis.title        = element_text(size = base_size, face = "bold"),
      strip.background  = element_blank(),
      strip.text        = element_text(size = base_size, face = "bold"),
      legend.key.size   = unit(0.4, "cm"),
      legend.text       = element_text(size = base_size - 2),
      legend.title      = element_text(size = base_size - 1, face = "bold"),
      plot.title        = element_text(size = base_size + 1, face = "bold", hjust = 0),
      plot.subtitle     = element_text(size = base_size - 1, color = "grey40", hjust = 0),
      panel.spacing     = unit(0.6, "lines")
    )
}

mean_rollup_og<- function(d, samples, peptide_col){

  mat<-d%>%dplyr::select(Sample,all_of(peptide_col),value)%>%
    tidyr::pivot_wider(names_from=Peptide.Modified.Sequence, values_from=value)%>%
    tibble::column_to_rownames("Sample")%>%
    as.matrix()
  mat<-mat[samples,,drop=F]
  if(ncol(mat)>1){
    estimate<-log2(rowMeans(mat,na.rm = T))
    method<-"mean_multiple_peptides"
  }else if(ncol(mat)==1){
    estimate<-log2(mat[,1])
    method<-"mean_single_peptide"
  }else{
    estimate=setNames(rep(NA_real_,length(samples)),samples)
    method<-"no_peptide"
  }

  estimate[!is.finite(estimate)]<-NA_real_
  return(list(estimate=estimate,method=method))
}

tmp_rollup<-function(d,samples, peptide_col,min_tmp_detection){

  peptide_support<-d%>%group_by(.data[[peptide_col]])%>%
    summarise(n_detected=sum(status=="detected"),.groups = "drop")

  mat<-d%>%mutate(log2_value=log2(value))%>%dplyr::select(Sample,Peptide.Modified.Sequence,log2_value)%>%
    tidyr::pivot_wider(names_from=all_of(peptide_col), values_from=log2_value)%>%
    tibble::column_to_rownames("Sample")%>%
    as.matrix()

  mat<-mat[samples,,drop=F]
  mat<-mat[,colSums(!is.na(mat))>0,drop=F] #Dropping peptides with no quant at all

  if(ncol(mat)==0){
    return(list(estimate=setNames(rep(NA_real_,length(samples)),samples),
                method="no_quantitative_peptide"))
  }
  if (ncol(mat)==1){
    return(list(estimate=mat[,1], method="single_peptide"))
  }

  tmp_names<-peptide_support%>%filter(n_detected>=min_tmp_detection)%>%
    pull(all_of(peptide_col))
  tmp_names<-intersect(tmp_names, colnames(mat))

  if(length(tmp_names)==0){
    return(list(estimate=setNames(rep(NA_real_,length(samples)),samples),
                method="tmp_sparse_peptides"))
  }
  if(length(tmp_names)==1){
    return(list(estimate=mat[,tmp_names],
                method="single_usable_peptide"))
  }
  mat_tmp<-mat[,tmp_names,drop=F]

  warn_msg <- NULL
  fit <- withCallingHandlers(
    tryCatch(stats::medpolish(mat_tmp, na.rm = TRUE, trace.iter = FALSE),
             error = function(e) NULL),
    warning = function(w) {
      warn_msg <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    }
  )


  if (is.null(fit) || !any(is.finite(fit$overall + fit$row))) {
    estimate <- apply(mat_tmp, 1, median, na.rm = TRUE)
    estimate[!is.finite(estimate)] <- NA_real_
    return(list(estimate = estimate, method = "median_log2_fallback"))
  }

  estimate <- fit$overall + fit$row
  n_obs <- rowSums(!is.na(mat_tmp))
  estimate[n_obs == 0] <- NA_real_
  return(list(estimate = estimate,
              method = if (is.null(warn_msg)) "median_polish" else "median_polish_warned"))

}

calculate_fc_to_median <- function(y.df, id_cols,
                                   center_by = c("kinase", "sample"),
                                   complete_ref = TRUE,type = c("complete","observed","imputed"),
                                   value_name = "median_log2FC") {
  center_by<-match.arg(center_by)
  type<-match.arg(type)

  # Separate metadata and abundance columns
  meta<- y.df[, id_cols, drop = FALSE]
  abundance_cols<-setdiff(names(y.df), id_cols)
  df<- as.matrix(y.df[, abundance_cols, drop = FALSE])

  if(center_by=="kinase"){
    row_medians <- apply(df, 1, median, na.rm = TRUE)
    fc_matrix <- sweep(df, MARGIN = 1,STATS = row_medians,FUN = "-")
  }else{
    if(type=="imputed"){
      print(paste0("Sample-median centering skipped for imputed data"))
      return(NULL)
    }

    ref <- if (complete_ref) stats::complete.cases(df) else rep(TRUE, nrow(df))
    if (sum(ref) == 0) stop("No features with complete sample coverage to compute sample medians.")
    print(paste0("Sample medians computed on ", sum(ref), " of ", nrow(df), " features."))
    centers <- apply(df[ref, , drop = FALSE], 2, median, na.rm = TRUE)
    fc_matrix <- sweep(df, MARGIN = 2, STATS = centers, FUN = "-")
  }

  dplyr::bind_cols(meta, as.data.frame(fc_matrix, check.names = FALSE)) %>%
    tidyr::pivot_longer(cols = -all_of(id_cols),
                        names_to  = "Sample",
                        values_to = value_name)
}


calculate_fc_to_all <- function(y.df, id_cols) {

  meta <- y.df[, id_cols, drop = FALSE]
  df <- y.df[, setdiff(names(y.df), id_cols), drop = FALSE]

  results <- lapply(colnames(df), function(ref_col) {
    fc_matrix <- sweep(as.matrix(df), 1, df[[ref_col]], FUN = "-")
    cbind(as.data.frame(fc_matrix, check.names = FALSE),
          reference = paste0("FC to ", ref_col),meta)
  })

  do.call(rbind, results)
}


