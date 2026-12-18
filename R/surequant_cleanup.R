#' Cleaning Skyline output into a useable df.
#'
#' Identifies nature of missing values and deletes peptides with bad quality data
#'
#' @param df Skyline output
#' @keywords Skyline cleanup
#' @examples
#' surequant_cleanup()
#' @import tidyverse AnnotationDbi org.Hs.eg.db
#' @export

surequant_cleanup<- function(df){


  size<- nrow(df)
  drop_whole_peptide<-c("NE","ME","NE'","NES","NE HPE","HPE","QUESTIONABLE",
                        "QUESTIONABLE HPE", "SHIFTED", "QUESTIONABLE AND PPM", "PPM",
                        "NE AND PPM", "SCANS","SCAN")

  df_2<- df%>%mutate(Peptide.Note=toupper(Peptide.Note),
                     Sample=toupper(Sample),
                     Ratio=suppressWarnings(as.numeric(as.character(RatioLightToHeavy))))%>%
    filter(!Peptide.Note %in% drop_whole_peptide)

  new_size<- size-nrow(df_2)

  print(paste0("Number of rows removed by whole peptide notes: ",new_size, " out of ", size, " rows."))

  #One row per peptide, one column per sample.
  wide <- df_2 %>%dplyr::select(Peptide.Modified.Sequence, Protein.Name, Peptide.Note, Sample, RatioLightToHeavy) %>%
    tidyr::pivot_wider(names_from = Sample, values_from = RatioLightToHeavy)

  samples <- intersect(unique(df_2$Sample), names(wide))

  toMatch <- c("QUESTIONABLE", "!PPM", "SCANS", "SCAN", "NES", "PPM", "PPN", "PM", "NE")
  pattern <- paste0(toMatch, collapse = "|")
  flags    <- data.frame(Peptide.Modified.Sequence = character(), Sample = character(),flag_type=character())
  error_df <- data.frame(Peptide.Modified.Sequence = character(), Peptide.Note = character(),
                         unmatched = character())

  for(i in seq_len(nrow(wide))){
    notes <- str_split(wide$Peptide.Note[i], ",")[[1]]
    notes <- notes[grepl(pattern, notes)]

    if (length(notes) == 0) next

    reps<- gsub(" ", "", gsub(pattern, "", notes))
    flag_type<-case_when(grepl("NES", notes)~"bad_standard",
                         grepl("NE", notes)~"endogenous_missing",
                         TRUE~"qc_removed")
    hit <- reps %in% samples
    miss<- reps[!hit]
    if (any(hit)) flags<-rbind(flags,data.frame(Peptide.Modified.Sequence=wide$Peptide.Modified.Sequence[i],
                                                Sample=reps[hit],flag_type=flag_type[hit]))

    if (length(miss)) error_df <- rbind(error_df, data.frame(Peptide.Modified.Sequence = wide$Peptide.Modified.Sequence[i],
                                                             Peptide.Note = wide$Peptide.Note[i],
                                                             unmatched = paste(miss, collapse = ";")))

  }

  #Marking if bad peptide
  flags<-flags%>%group_by(Peptide.Modified.Sequence,Sample)%>%
    summarise(flag_status=case_when(any(flag_type=="bad_standard")~"not_triggered",
                                    any(flag_type=="qc_removed")~"qc_removed",
                                    any(flag_type=="endogenous_missing")~"below_lloq",
                                    TRUE~NA_character_), .groups = "drop")

  if(nrow(error_df)) warning(nrow(error_df), " had flags that don't match a sample name. See errors.")

  final<- wide%>%dplyr::select(-Peptide.Note)%>%
    tidyr::pivot_longer(all_of(samples), names_to="Sample", values_to="Ratio")%>%
    left_join(flags, by = c("Peptide.Modified.Sequence", "Sample"))%>%
    mutate(Ratio=as.numeric(Ratio))%>%
    mutate(fmol_per_ug=25*Ratio,
           status=case_when(flag_status == "not_triggered" ~"not_triggered",
                            flag_status == "qc_removed" ~"qc_removed",
                            flag_status == "below_lloq" ~"below_lloq",
                            !is.na(fmol_per_ug) & fmol_per_ug > 0 ~ "detected",
                            !is.na(fmol_per_ug) & fmol_per_ug <= 0 ~ "below_lloq",
                            !is.na(flag_status)~flag_status,
                            TRUE~"missing_unknown"),
           fmol_per_ug=if_else(status=="detected", fmol_per_ug, NA_real_))%>%
    dplyr::select(Peptide.Modified.Sequence, Protein.Name, Sample, fmol_per_ug, status)


  print(table(final$status))

  mapping <- data.frame(Original = unique(final$Protein.Name),stringsAsFactors = FALSE)

  mapping <- mapping %>%
    mutate(UniProt = stringr::str_split_fixed(Original, "\\|", 3)[, 2],
           Protein_name= sub(".*\\|(.*)_.*", "\\1", Original),
           Gene = as.character(AnnotationDbi::mapIds(org.Hs.eg.db,keys = UniProt,keytype = "UNIPROT",
                                      column = "SYMBOL",multiVals = "first")),
           Gene = ifelse(Gene == "NULL", Protein_name, Gene),
           Gene = ifelse(is.na(Gene), Protein_name,Gene),
           Gene=make.unique(Gene))


  final$Protein.Accession<-final$Protein.Name
  final$Protein.Name<-mapping$Gene[match(final$Protein.Name, mapping$Original)]

  return(list("filtered"=final,
              "error"=error_df,
              mapping=mapping))

}



