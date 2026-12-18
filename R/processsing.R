#' Taking input from rollup protein and normalizing. Creating a PCA plot
#'
#' @param rollup_output Output from rollup_protein function
#' @param subtype Type of Mean
#' @param fc_all If you want FC to all the samples. Probs not.
#' @keywords Normalization and running PCA. Running both kinome and sample median centering
#' @examples
#' processing(rollup_output, subtype="mean",fc_all=F)
#' @import stringr tidyverse ggsci ggplot2 svglite RColorBrewer
#' @export
#'

processing<-function(rollup_output, subtype=c("mean","tmp"),fc_all=F){

  type_dir=rollup_output$type_dir
  peptide_log2=rollup_output$peptide_log2
  protein_col=rollup_output$protein_col
  peptide_col=rollup_output$peptide_col
  type=rollup_output$type
  subtype<-match.arg(subtype)
  type_dir<- file.path(type_dir, subtype)
  dir.create(outdir, recursive = T, showWarnings = F)

  if(subtype=="mean") x<-rollup_output$mean else x<-rollup_output$tmp

  abundance_col<-grep("^log2_abundance", names(x), value = T)

  x<-x%>%dplyr::select(all_of(protein_col), Sample, all_of(abundance_col))%>%
    tidyr::pivot_wider(names_from = Sample, values_from = all_of(abundance_col))
  sample_cols<-setdiff(names(x), protein_col)
  sample_palette <- make_sample_pallete(sample_cols)

  if(fc_all){
    fc_peptide <- calculate_fc_to_all(peptide_log2, id_cols = c(protein_col,peptide_col))
    write.csv(fc_peptide,file.path(type_dir, paste0(type, "_peptide_fc_to_all.csv")),
              row.names = FALSE)
    fc_protein <- calculate_fc_to_all(x,id_cols = protein_col)
    write.csv(fc_protein,file.path(type_dir, paste0(type, "_protein_fc_to_all.csv")),
              row.names = FALSE)


  }
  results<-list()

  norm_methods <- list(
    kinase_median = list(center_by = "kinase", value_name = "median_log2FC"),
    sample_median = list(center_by = "sample", value_name = "sample_median_log2FC"))

  for(norm in names(norm_methods)){

    center_by<-norm_methods[[norm]]$center_by
    value_name<-norm_methods[[norm]]$value_name
    out<-function(suffix) file.path(type_dir,paste0(type,"_",norm,"_",suffix))
    median_centered_protein<-calculate_fc_to_median(x, id_cols=protein_col,
                                                    center_by = center_by,
                                                    complete_ref = TRUE,type = type,value_name = value_name)
    if (is.null(median_centered_protein)) {
      print(paste0("Skipping ", norm, " for type = ", type, ". Whelp."))
      next
    }
    median_centered_peptide <- calculate_fc_to_median(peptide_log2, id_cols = c(protein_col, peptide_col),
                                                      center_by = center_by,
                                                      complete_ref = TRUE, type = type, value_name = value_name)

    surequant.2 <- median_centered_protein%>%
      dplyr::select(all_of(c(protein_col, "Sample", value_name)))%>%
      tidyr::pivot_wider(names_from = all_of(protein_col), values_from = all_of(value_name))%>%
      tibble::column_to_rownames(var = "Sample")%>%
      as.data.frame(check.names=F)

    protein_matrix<-if(center_by=="kinase"){ t(as.matrix(tibble::column_to_rownames(x, protein_col))) }else{as.matrix(surequant.2)}

    complete_proteins<-colSums(is.na(protein_matrix))==0
    pca_matrix<-protein_matrix[,complete_proteins,drop=F]
    #Removing proteins with 0 variance
    protein_sd<-apply(pca_matrix,2,sd)
    zero_variance <- !is.finite(protein_sd) | protein_sd == 0
    pca_matrix<-pca_matrix[,!zero_variance,drop=F]

    print(paste0("PCA using ",ncol(pca_matrix)," of ", ncol(protein_matrix)," proteins with complete sample coverage."))

    pca_surequant<- prcomp(pca_matrix,center=T,scale. = T)

    pca.scores.df<- as.data.frame(pca_surequant$x)
    pca.scores.df$Sample<- rownames(pca.scores.df)
    sample_palette<-make_sample_pallete(pca.scores.df$Sample)

    var_explained <- (pca_surequant$sdev^2) / sum(pca_surequant$sdev^2)
    percentVar <- round(100 * var_explained, 1)
    #Cluster
    f<- ggplot(pca.scores.df, aes(x = PC1, y = PC2, label = Sample ))+
      geom_point(shape = 21, size = 4, aes(color = Sample, fill = Sample))+
      theme_pub()+
      scale_color_manual(values = sample_palette) +
      scale_fill_manual(values = sample_palette)+
      ggtitle(paste0("SureQuant PCA", type, " ", subtype, " (", norm, ")"))+
      ggrepel::geom_label_repel()+
      labs(x = paste0("PC1 (", percentVar[1], "% variance)"),
        y = paste0("PC2 (", percentVar[2], "% variance)"))

    ggsave(out("PCA_PC1_PC2.svg"), f, device = "svg", width = 7, height = 6)
    ggsave(out("PCA_PC1_PC2.png"), f, device = "png", width = 7, height = 6)

    #Gloabl sample-intensity stats. Calculated on pre- protein median-centering
    sample_intensity<-data.frame(Sample=sample_cols,
                                 median_log2_abundance=apply(x[,sample_cols,drop=F],2,median, na.rm=T),
                                 stringsAsFactors = F)%>%
      left_join(pca.scores.df%>%dplyr::select(Sample, PC1), by="Sample")


    #Spearman correlation between on sample-median centered abundance and PC1
    intensity_pc1<-cor.test(sample_intensity$median_log2_abundance,sample_intensity$PC1,
                            method="spearman",exact=F)
    intensity_pc1_test<-data.frame(comparison="median_log2_abundance_vs_PC1_spearman_rho",
                                   statistic=round(unname(intensity_pc1$estimate),3),
                                   p_value=round(intensity_pc1$p.value,3))

    instensity_plot<-ggplot(sample_intensity,aes(PC1,median_log2_abundance, label=Sample))+
      geom_point(shape = 21, size = 4, aes(color = Sample, fill = Sample))+
      scale_color_manual(values = sample_palette) +
      scale_fill_manual(values = sample_palette)+
      theme_pub()+
      ggrepel::geom_label_repel()+
      guides(fill="none", color="none")+
      stat_smooth(method="lm",formula = y ~ x,geom = "smooth", color="black", linetype="dashed", se=F)+
      labs(title=paste0("Global sample intensity:",type," ", subtype," (", norm, ")"),
           y="Median log2 Kinase Abundance",
           subtitle=paste0("Spearman rho: ", intensity_pc1_test[,2], " | p-value: ", intensity_pc1_test[,3]))

    ggsave(out("global_sample_intensity.png"),instensity_plot,device="png", width = 7, height = 6)

    p2 <- ggplot(median_centered_protein, aes(x=.data[[value_name]], group=Sample, fill=Sample)) +
      geom_density(adjust=1.5, alpha=.2) +
      scale_color_manual(values=sample_palette)+
      theme_pub()+
      labs(title = paste0("Protein abundance density: ", type, " ", subtype, " (", norm, ")"),
           x = "log2 abundance")

    ggsave(out("protein_density.svg"), p2, device= "svg", width = 10, height = 6)
    ggsave(out("protein_density.pdf"),p2, device= "pdf", width = 10, height = 6)


    #Writing csvs
    write.csv(median_centered_protein, out("protein_centered.csv"),row.names = FALSE)
    write.csv(median_centered_peptide,out("peptide_centered.csv"),row.names = FALSE)
    write.csv(cbind(Sample = rownames(surequant.2), surequant.2),out("sample_by_protein_matrix.csv"),row.names = FALSE)

    write.csv(pca.scores.df,out("PCA_scores.csv"),row.names = FALSE)
    write.csv(sample_intensity,out("sample_intensity.csv"),row.names = FALSE)

    results[[norm]] <- list(
      centered_protein = median_centered_protein,
      centered_peptide = median_centered_peptide,
      surequant.2 = surequant.2,
      pca= pca_surequant,
      pca_scores= pca.scores.df,
      intensity = sample_intensity,
      intensity_test = intensity_pc1_test,
      n_pca_proteins= ncol(pca_matrix)
    )

  }

  return(list(
    type = type,
    subtype = subtype,
    type_dir= type_dir,
    norms= results
  ))

}
