library("dplyr")

#Import data
r8 = readr::read_tsv("data_tables/dataset_metadata_r8.tsv")
r8_beta = readr::read_tsv("data_tables/dataset_metadata_r8_beta.tsv")

#Find newly added datasets
added = dplyr::filter(r8, study_label %in% c("GTEx_v10", "MAGE", "IBDverse"))

r8_beta_new = dplyr::bind_rows(r8_beta, added) %>%
  dplyr::arrange(study_id, dataset_id)
write.table(r8_beta_new, "data_tables/dataset_metadata_r8_beta.tsv", quote = F, row.names = F, sep = "\t")

#Update GTEx_v10 sample_size
gtex_v10 = dplyr::filter(r8, study_label == "GTEx_v10")

gtex_v10_ss = readr::read_tsv("data_tables/gtex_v10_sample_size.tsv") %>% 
  dplyr::left_join(dplyr::select(gtex_v10, dataset_id, sample_group)) %>%
  dplyr::select(-dataset_id)
gtex_v10_updated_ss = dplyr::select(gtex_v10, -sample_size) %>% 
  dplyr::left_join(gtex_v10_ss) %>% 
  dplyr::select(study_id,dataset_id,study_label,sample_group, tissue_id, tissue_label, condition_label, sample_size, everything())
write.table(gtex_v10_updated_ss, "data_tables/gtex_v10_update_sample_sizes.tsv", sep = "\t", quote = F, row.names = F)