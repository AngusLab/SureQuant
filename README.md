#SureQuant

Package for processing, cleaning, normalzing, and imputing IS-PRM derived data
This package takes in reports from Skyline. It uses annotations to get rid of bad peptides and bad samples per peptides.
Peptides are imputed using 0.5 standard deviation below the LOD of that peptide. And only if it's not due to poor quality.
You can either impute, only use complete case peptides, or keep allllll the observations. So everything is NA. 
Protein roll up is conducted via mean or TMP. Both are compared.

To install in R, pleas run:

```{r}
devtools::install_github("AngusLab/SureQuant")
library(surequant)
```


Here is how to run:

```{r}
#Make sure that it cleaned up correctly, then run:
filtered_list<- surequant_cleanup(df)
filtered_df<-filtered_list[[1]]
error_df<-filtered_list[[2]]

#Go back to Skyline and fix anything in error_df. Repeat until error_df is 0. 
write.csv(filtered_df,  file.path(outdir, "initial_surequant_raw.csv"),  row.names = FALSE)


#Assess missingness:

missing_stats<- missingness(filtered_df, type = "pre", outdir = "kinome_output")
missing_by_sample<-missing_stats[[1]]
missing_by_peptide<-missing_stats[[2]]
peptides_per_protein<-missing_stats[[3]]

#Inspecting bad samples, looking to see if the outliers also have a global downward shift

filtered_df%>%filter(status=="detected")%>%
  group_by(Sample)%>%
  summarise(n=n(),
            quantile25=quantile(fmol_per_ug,0.25),
            median_fmol=median(fmol_per_ug),
            .groups="drop")

# Remove bad samples. This is on a case by case basis:

removed_samples <- missing_by_sample %>%
  filter(percent_missing > 35) %>%
  pull(Sample)

# Removing bad samples
filtered<-filtered_df%>%filter(!Sample %in% removed_samples)

missing_stats2<- missingness(filtered, type = "post", outdir = "kinome_output")
missing_by_sample2<-missing_stats2[[1]]
missing_by_peptide2<-missing_stats2[[2]]
peptides_per_protein2<-missing_stats2[[3]]


#Imputed -- below lloq get mnar value
imputed_results<-imputation(filtered, missing_by_peptide2,outdir="kinome_output", type="imputed",
                       method="mnar",mnar_sd_multiplier=0.5)


#Complete case
complete_results<-imputation(filtered,missing_by_peptide2,outdir="kinome_output", type="complete",
                       method="complete")


#Observed --> Not imputed, but keeping NAs
observed_results<-imputation(filtered,missing_by_peptide2,outdir="kinome_output", type="observed",
                        method="observed")
                        
#Protein Roll up:

imputed_rollup <- rollup_protein(imputed_results, min_tmp_detection = 2, 
                                 placeholder="^S",
                                 protein_col = "Protein.Name", 
                                 peptide_col = "Peptide.Modified.Sequence")

observed_rollup <- rollup_protein(observed_results, min_tmp_detection = 2, 
                                  placeholder="^S",
                                  protein_col = "Protein.Name", 
                                  peptide_col = "Peptide.Modified.Sequence")

complete_rollup <- rollup_protein(complete_results, min_tmp_detection = 2, 
                                  placeholder="^S",
                                  protein_col = "Protein.Name", 
                                  peptide_col = "Peptide.Modified.Sequence")

# Generating final boxplots and PCA plots for each (6 total):

#Imputed - mean and tmp
imputed_mean_process<-processing(imputed_rollup, subtype = "mean")

imputed_tmp_process<-processing(imputed_rollup, subtype = "tmp")

#Complete case - mean and tmp
complete_case_mean_process<-processing(complete_rollup, subtype = "mean")

complete_case_tmp_process<-processing(complete_rollup, subtype = "tmp")

#Observed - mean and tmp
observed_mean_process<-processing(observed_rollup, subtype = "mean")

observed_tmp_process<-processing(observed_rollup,subtype = "tmp")
                      
```
