#' Identifies missing values and outputs what kind of missing value they are.
#'
#' Identifies nature of missing values and deletes peptides with bad quality data
#'
#' @param filtered_df filtered df from cleanup function
#' @param type One of two options: pre or post filtering
#' @param outdir out directory
#' @param min_tmp_detected Minimum of peptides to detect for TMP rollup later
#' @keywords Skyline assess missingness
#' @examples
#' missingness(filtered_df, type = "pre", outdir="kinome_outputs",min_tmp_detected=2)
#' @import tidyverse pheatmap svglite
#' @export
#'
missingness<-function(filtered_df, type = c("pre","post"), outdir="kinome_outputs",min_tmp_detected=2){

  dir.create(outdir, recursive = T, showWarnings = F)
  type<-match.arg(type)
  status<-filtered_df%>%dplyr::select(Peptide.Modified.Sequence,Sample,status)%>%
    tidyr::pivot_wider(names_from = Sample, values_from = status)

  print(table(filtered_df$status))
  #By Sample
  missing_by_sample <- filtered_df %>%group_by(Sample) %>%
    summarise(n = n(),
              detected=sum(status=="detected"),
              below_lloq= sum(status == "below_lloq"),
              qc_removed= sum(status == "qc_removed"),
              bad_standard = sum(status == "not_triggered"),
              missing_unknown=sum(status=="missing_unknown"),
              percent_missing = 100 * mean(status != "detected"),
              detected_fraction=mean(status=="detected"),
              .groups = "drop")

  print(missing_by_sample)

  # By peptide
  missing_by_peptide <- filtered_df %>%
    group_by(Peptide.Modified.Sequence, Protein.Name) %>%
    summarise(n_samples = n(),
              detected=sum(status=="detected"),
              below_lloq= sum(status == "below_lloq"),
              qc_removed= sum(status == "qc_removed"),
              bad_standard = sum(status == "not_triggered"),
              missing_unknown=sum(status=="missing_unknown"),
              detected_fraction = mean(status == "detected"),
              below_lloq_fraction=mean(status=="below_lloq"),
              .groups = "drop") %>%
    arrange(detected_fraction)%>%
    mutate(detection_class=case_when(detected_fraction==1 ~"complete",
                                     detected_fraction>=0.5 ~"well_detected",
                                     detected>= 2 ~"sparse",
                                     detected==1~"singleton",
                                     TRUE~"never_detected"),
           tmp_candidate=detected>=min_tmp_detected)

  print(filter(missing_by_peptide, detected_fraction < 1))

  # How many peptides each protein has
  peptides_per_protein <- filtered_df %>% distinct(Protein.Name, Peptide.Modified.Sequence) %>%
    count(Protein.Name, name = "n_peptides")

  print(peptides_per_protein)


  write.csv(missing_by_sample,  file.path(outdir, paste0(type,"_missingness_by_sample.csv")),  row.names = FALSE)
  write.csv(missing_by_peptide, file.path(outdir, paste0(type,"_missingness_by_peptide.csv")), row.names = FALSE)
  write.csv(peptides_per_protein, file.path(outdir, paste0(type,"_peptides_per_protein.csv")), row.names = FALSE)
  status_tab <- as.data.frame(table(filtered_df$status), stringsAsFactors = FALSE)
  names(status_tab) <- c("Status", "Observations")

  save_table_png(status_tab,
                 file.path(outdir, paste0(type, "_status_counts.png")),
                 title = paste0("Peptide-sample observations by status (", type, "-filter)"))

  save_table_png(missing_by_sample,
                 file.path(outdir, paste0(type, "_missingness_by_sample.png")),
                 title = paste0("Missingness by sample (", type, "-filter)"))

  save_table_png(count(peptides_per_protein, n_peptides),
                 file.path(outdir, paste0(type, "_peptides_per_protein.png")),
                 title = paste0("Peptides per protein (", type, "-filter)"))


  if(type=="pre"){
    status<-filtered_df%>%dplyr::select(Peptide.Modified.Sequence,Sample,status)%>%
      tidyr::pivot_wider(names_from = Sample, values_from = status)%>%
      tibble::column_to_rownames("Peptide.Modified.Sequence") %>% as.matrix()

    missing_mat <- (status != "detected") * 1

    svg(file.path(outdir, "Heatmap of missing values pre-filtered.svg"), width = 7, height = 10)
    pheatmap(missing_mat,
             color = c("grey30", "maroon"), legend = FALSE,
             cluster_rows=TRUE,
             cluster_cols=TRUE,
             border_color = "black",
             show_colnames = TRUE,
             show_rownames = F,
             cellwidth = 16,
             cellheight = 2,
             treeheight_row = 12,
             treeheight_col = 12,
             angle_col = 45)

    dev.off()

  }else{
    #Checking missingness distribution
    status_filtered<-filtered_df%>%dplyr::select(Peptide.Modified.Sequence,Sample,status)%>%
      tidyr::pivot_wider(names_from = Sample, values_from = status)%>%
      tibble::column_to_rownames("Peptide.Modified.Sequence") %>% as.matrix()

    missing_mat <- (status_filtered!="detected")*1

    svg(file.path(outdir, "Heatmap of missing values post-filtered.svg"), width = 7, height = 10)
    pheatmap(missing_mat,
             color = c("grey30", "maroon"), legend = FALSE,
             cluster_rows=TRUE,
             cluster_cols=TRUE,
             border_color = "black",
             show_colnames = TRUE,
             show_rownames = F,
             cellwidth = 16,
             cellheight = 2,
             treeheight_row = 12,
             treeheight_col = 12,
             angle_col = 45)

    dev.off()


    svg(file.path(outdir, "Heatmap of missing values post-filtered samples.svg"), width = 7, height = 20)
    pheatmap(missing_mat,
             color = c("grey30", "maroon"), legend = FALSE,
             cluster_rows=TRUE,
             cluster_cols=TRUE,
             border_color = "black",
             show_colnames = TRUE,
             fontsize_row = 4,
             cellwidth = 16,
             cellheight = 5,
             treeheight_row = 12,
             treeheight_col = 12,
             angle_col = 45)

    dev.off()
  }

  list(by_sample = missing_by_sample,
       by_peptide = missing_by_peptide,
       peptides_per_protein=peptides_per_protein)
}
