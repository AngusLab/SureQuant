#' Imputing missing values via 1 of 3 methods: imputation of 0.5 standard deviations below the lowest value; complete case only peptides; keeping all peptides with at least 1 observed value, but no imputation
#'
#' @param df Filtered df, lacking bad peptides and samples. Annotated by missing samples.
#' @param missing_by_peptide2 output of filtered and missingness function (by_peptide_)
#' @param min_detection Number of samples needed to be detected to be kept for imputation
#' @param outdir Out directory
#' @param type Type of method
#' @param method Type of method
#' @param mnar_sd_multiplier Number of standard deviations below the LOD
#' @keywords Imputation
#' @examples
#' imputation(df,missing_by_peptide2,min_detection=1, outdir="kinome_output", type="imputed",method="mnar",mnar_sd_multiplier=0.5)
#' @import tidyverse svglite
#' @export

imputation<-function(df,missing_by_peptide2,min_detection=1, outdir="kinome_output", type=c("imputed","complete","observed"),
                     method=c( "mnar", "complete","observed"),mnar_sd_multiplier=0.5){

  method<-match.arg(method)
  type<-match.arg(type)

  dir.create(outdir, recursive = T, showWarnings = F)
  type_dir<-file.path(outdir, type)
  dir.create(type_dir, recursive = T, showWarnings = F)


  keep_peptides <- missing_by_peptide2 %>%filter(detected >= min_detection) %>%
    pull(Peptide.Modified.Sequence)
  print(paste0("Peptides kept: ", length(keep_peptides), " of ", nrow(missing_by_peptide2)))
  filtered_keep<-df %>%filter(Peptide.Modified.Sequence %in% keep_peptides)

  if(method=="observed"){
    peptide_values<-filtered_keep%>%mutate(value=case_when(status=="detected"~fmol_per_ug),
                                        impute_value=NA_real_,
                                        was_imputed=F)
    write.csv(peptide_values,file.path(type_dir, "Femtomole_per_ug_observed.csv"), row.names = FALSE)
    return(list(peptide_values=peptide_values,
                type=type,
                type_dir=type_dir))
  }
  if(method=="complete"){
    complete_peptides <- missing_by_peptide2 %>% filter(detected_fraction == 1) %>%
      pull(Peptide.Modified.Sequence)

    peptide_values <- filtered_keep %>% filter(Peptide.Modified.Sequence %in% complete_peptides) %>%
      mutate(value =fmol_per_ug,
             impute_value=NA_real_,
             was_imputed = F)
    write.csv(peptide_values,file.path(type_dir, "Femtomole_per_ug_complete_case.csv"), row.names = FALSE)
    return(list(peptide_values=peptide_values,
                       type=type,
                       type_dir=type_dir))
  }

  peptide_sd <-filtered_keep %>% filter(status == "detected",!is.na(fmol_per_ug),fmol_per_ug > 0)%>%
    group_by(Peptide.Modified.Sequence) %>%
    summarise(n_detected = n(),
              lowest_detected_fmol_per_ug = min(fmol_per_ug),
              sd_log2 = if (n() > 1) sd(log2(fmol_per_ug))else NA_real_,
              .groups = "drop")


  #fallback sd
  fallback_sd<-median(peptide_sd$sd_log2[is.finite(peptide_sd$sd_log2)&
                                           peptide_sd$sd_log2>0], na.rm = T)

  #Combining fallback with peptide sd
  peptide_values<-filtered_keep%>%left_join(peptide_sd,by="Peptide.Modified.Sequence")%>%
    mutate(sd_log2 = if_else(is.na(sd_log2) | sd_log2==0, fallback_sd,sd_log2))%>%
    mutate(impute_value=case_when(!is.na(lowest_detected_fmol_per_ug)& lowest_detected_fmol_per_ug>0~
                                    2^(log2(lowest_detected_fmol_per_ug) - mnar_sd_multiplier * sd_log2),
                                  TRUE~NA_real_),
           value=case_when(status=="detected"~fmol_per_ug,
                           status=="below_lloq"~impute_value,
                           TRUE~NA_real_),
           was_imputed=status=="below_lloq" & !is.na(impute_value))

  write.csv(peptide_values, file.path(type_dir, "Femtomole_per_ug_imputed.csv"),row.names = FALSE)
  return(list(peptide_values=peptide_values,
              type=type,
              type_dir=type_dir))

}

