#' Calculating the relative protein abundance from the peptides detected and passing QC.
#' Either a mean of the peptides or TMP
#' @param imputation_output Output from imputations function. Can be any of the 3.
#' @param min_tmp_detection Min number of peptides for TMP to run
#' @param placeholder String in front of numbers.
#' @param protein_col Protein Column
#' @param peptide_col Peptide column
#' @keywords Protein Rollup
#' @details The two roll-ups are not the same estimator on the same scale. The mean
#'   averages linear fmol/ug across whichever peptides are present in a sample and then
#'   takes log2, so the peptide set contributing to it can differ between samples. TMP
#'   fits Tukey median polish to log2 values across peptides detected in at least
#'   `min_tmp_detection` samples, which holds the peptide set fixed. Disagreement between
#'   them in the correlation panel usually means the peptide composition is changing.
#' @examples
#' rollup_protein()
#' @import stringr tidyverse ggsci ggplot2 svglite
#' @export
#'
rollup_protein<-function(imputation_output, min_tmp_detection=2, placeholder="^S",
                         protein_col="Protein.Name",peptide_col = "Peptide.Modified.Sequence"){

  imputed_test=imputation_output$peptide_values
  type=imputation_output$type
  type_dir=imputation_output$type_dir

  samples <- unique(imputed_test$Sample)
  sample_palette<-make_sample_pallete(samples)

  #Log transforming peptide values
  plot<-list(NULL)
  combined<-imputed_test%>%group_by(across(all_of(protein_col)))%>%
    group_modify(function(d,key){

      result_mean<-mean_rollup_og(d, samples, peptide_col)
      result_tmp<-tmp_rollup(d, samples, peptide_col,min_tmp_detection)

      qc<-d%>%group_by(Sample)%>%
        summarise(n_peptides_total=n_distinct(.data[[peptide_col]]),
                  detected=sum(status=="detected"),
                  below_lloq= sum(status == "below_lloq"),
                  qc_removed= sum(status == "qc_removed"),
                  not_triggered = sum(status == "not_triggered"),
                  missing_unknown=sum(status=="missing_unknown"),
                  imputed=sum(was_imputed,na.rm=T),
                  .groups = "drop")

      tibble(Sample=samples,
             log2_abundance_tmp=as.numeric(result_tmp$estimate[samples]),
             rollup_method_tmp=result_tmp$method,
             log2_abundance_mean=as.numeric(result_mean$estimate[samples]),
             rollup_method_mean=result_mean$method)%>%
        left_join(qc,by="Sample")%>%
        mutate(fraction_imputed=imputed/n_peptides_total)
    })%>%ungroup()


  #PLOTS
  tmp_results<-combined%>%dplyr::select(-c(log2_abundance_mean,rollup_method_mean))
  mean_results<-combined%>%dplyr::select(-c(log2_abundance_tmp,rollup_method_tmp))

  proteins<-unique(imputed_test[[protein_col]])
  # protein.name<- sub(".*\\|(.*)_.*", "\\1", protein.name)
  plot_list<-vector("list", length(proteins))
  names(plot_list)<-proteins

  peptide_plots<-vector("list", length(proteins))
  names(peptide_plots)<-proteins

  for (i in seq_along(proteins)){

    peptide_sub<-imputed_test%>%filter(.data[[protein_col]]==proteins[i])
    protein_sub<-combined%>%filter(.data[[protein_col]]==proteins[i])

    protein.name<- unique(peptide_sub[[protein_col]])
    protein.name<- sub(".*\\|(.*)_.*", "\\1", protein.name)

    peptide_sub<-peptide_sub%>%mutate(variable=sub(placeholder, "", Sample))
    peptide_sub<-peptide_sub[order(as.numeric(as.character(peptide_sub$variable))), ]
    sample_levels<- unique(as.vector(peptide_sub$variable))
    peptide_sub<- peptide_sub%>%mutate(variable = factor(variable, levels = sample_levels))

    missing_points<-peptide_sub%>%filter(is.na(value))


    peptide_plot<- ggplot(peptide_sub, aes(x = variable, y = log2(value)))+
      geom_boxplot(aes(group=variable, fill=Sample), na.rm=T)+
      geom_point(aes(shape=.data[[peptide_col]],color=Sample) ,alpha=0.6,na.rm=T)+
      geom_point(data=missing_points, aes(x=variable), y=0, shape=4, size=3,inherit.aes = F)+
      theme_pub()+
      ggtitle(paste0(protein.name, " Peptide Abundance"))+
      labs(subtitle = "Log2(Peptide Femtomole Abundance) | x denotes missing peptide")+
      xlab("Sample ID")+
      ylab ("Amount")+
      guides(fill = "none",color="none")+
      scale_color_manual(values = sample_palette) +
      scale_fill_manual(values = sample_palette)

    good<-complete.cases(protein_sub$log2_abundance_mean, protein_sub$log2_abundance_tmp)
    if(sum(good)>=3){

      cor_spearman<- cor(protein_sub$log2_abundance_tmp[good],protein_sub$log2_abundance_mean[good],
                         method = "spearman")
      cor_pear<- cor(protein_sub$log2_abundance_tmp[good],protein_sub$log2_abundance_mean[good],
                     method = "pearson")
      subtitle <- paste0("Spearman Rho: ", round(cor_spearman,2), " | Pearson Rho: ",
                         round(cor_pear,2))

    }else{
      subtitle <-"Insufficient paired observation for correlation"
    }
    correlation_sub<-protein_sub[good,]

    correlation<- ggplot(correlation_sub, aes(x=log2_abundance_tmp, y = log2_abundance_mean))+
      geom_point(aes(color = Sample), size=4)+
      xlab("log2 Protein Abundance (TMP)")+
      ylab("log2 Protein Abundance (Mean)")+
      labs(title = "Correlation between TMP and mean Protein Rollup",
           subtitle = subtitle,
           caption = "Mean: log2 of the arithmetic mean of linear fmol/\u00b5g across peptides.\nTMP: Tukey median polish on log2 peptide values.")+
      theme_pub()+ guides( color="none")+
      scale_color_manual(values = sample_palette) +
      ggrepel::geom_label_repel(aes(label=Sample))

    if(sum(good)>=3){
      correlation<-correlation+geom_smooth(method=lm,formula = y ~ x,
                                           se=FALSE, color="grey40", linetype = "dashed")
    }

    #Combing plots
    title<-cowplot::ggdraw()+
      cowplot::draw_label(paste0(protein.name, " Peptide and Protein Abundances"),
                          fontface="bold", x=0, hjust=0)+
      theme(plot.margin = margin(0,0,0,7))

    plot_row<-cowplot::plot_grid(peptide_plot, correlation,ncol=1, rel_heights = c(1.2, 1))
    final_plot<-cowplot::plot_grid(title,plot_row, ncol=1,rel_heights = c(0.08, 1))
    plot_list[[i]]<-final_plot
    peptide_plots[[i]]<-peptide_plot

  }

  pdf(file.path(type_dir,paste0(type,"_QC_plots.pdf")))
  for (i in seq_along(plot_list)) {
    print(plot_list[[i]])
  }
  dev.off()

  pdf(file.path(type_dir,paste0(type,"_peptide_plots.pdf")))
  for (i in seq_along(peptide_plots)) {
    print(peptide_plots[[i]])
  }
  dev.off()


  #Writing csvs -
  write.csv(tmp_results%>%dplyr::select(all_of(protein_col),log2_abundance_tmp, Sample)%>%
              tidyr::pivot_wider(names_from=all_of(protein_col), values_from=log2_abundance_tmp),
            file.path(type_dir, paste0(type,"_TMP_log2_protein_abundance.csv")),row.names = FALSE)

  write.csv(mean_results%>%dplyr::select(all_of(protein_col),log2_abundance_mean, Sample)%>%
              tidyr::pivot_wider(names_from=all_of(protein_col), values_from=log2_abundance_mean),
            file.path(type_dir, paste0(type,"_mean_log2_protein_abundance.csv")),row.names = FALSE)

  write.csv(combined,file.path(type_dir, paste0(type,"_combined_protein_abundance.csv")),row.names = FALSE)
  # Peptide log2
  peptide_log2<-imputed_test%>%mutate(log2_value=log2(value))%>%
    dplyr::select(all_of(protein_col), all_of(peptide_col), Sample, log2_value)%>%
    tidyr::pivot_wider(names_from =Sample, values_from = log2_value)%>%
    as.data.frame(check.names = FALSE)


  write.csv(peptide_log2, file.path(type_dir, paste0(type,"_log2_peptide.csv")),row.names = FALSE)
  write.csv(imputed_test,file.path(type_dir, paste0(type,"_peptide_quantification_QC.csv")),row.names = FALSE)


  list(tmp=tmp_results,
       mean=mean_results,
       combined=combined,
       peptide_log2=peptide_log2,
       type_dir=type_dir,
       protein_col=protein_col,
       peptide_col=peptide_col,
       type=type)

}


