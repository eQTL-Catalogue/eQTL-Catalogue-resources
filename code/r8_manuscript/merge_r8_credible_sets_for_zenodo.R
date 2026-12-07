library("dplyr")

#Import data
r8 = readr::read_tsv("data_tables/dataset_metadata_r8.tsv")

#Merge credible sets by quantification method
file_names = list.files("big_data/all_cs/", full.names = T)
ds_names = list.files("big_data/all_cs") %>% stringr::str_remove(".credible_sets.parquet")
file_list = setNames(as.list(file_names), ds_names)

#Import ge credible sets
ge_cs_meta = dplyr::filter(r8, quant_method %in% c("ge","microarray","aptamer"))
ge_cs = purrr::map_df(file_list[ge_cs_meta$dataset_id], ~arrow::read_parquet(.) %>% dplyr::select(-r2, -median_tpm) %>%
                        dplyr::distinct(), .id = "dataset_id")

ge_cs_sorted = dplyr::arrange(ge_cs, chromosome, position, dataset_id, molecular_trait_id) %>%
  dplyr::mutate(cs_id = paste0(dataset_id, "_", cs_id))
arrow::write_parquet(ge_cs_sorted, "big_data/cs_by_quant/eQTL_Catalogue_r8_cs_ge_071226.parquet")

#Leafcutter
ge_cs_meta = dplyr::filter(r8, quant_method == "leafcutter")
ge_cs = purrr::map_df(file_list[ge_cs_meta$dataset_id], ~arrow::read_parquet(.) %>% dplyr::select(-r2, -median_tpm) %>%
                        dplyr::distinct(), .id = "dataset_id")

ge_cs_sorted = dplyr::arrange(ge_cs, chromosome, position, dataset_id, molecular_trait_id) %>%
  dplyr::mutate(cs_id = paste0(dataset_id, "_", cs_id))
arrow::write_parquet(ge_cs_sorted, "big_data/cs_by_quant/eQTL_Catalogue_r8_cs_leafcutter_071226.parquet")

#MAJIQ
ge_cs_meta = dplyr::filter(r8, quant_method == "majiq")
ge_cs = purrr::map_df(file_list[ge_cs_meta$dataset_id], ~arrow::read_parquet(.) %>% dplyr::select(-r2, -median_tpm) %>%
                        dplyr::distinct(), .id = "dataset_id")

ge_cs_sorted = dplyr::arrange(ge_cs, chromosome, position, dataset_id, molecular_trait_id) %>%
  dplyr::mutate(cs_id = paste0(dataset_id, "_", cs_id))
arrow::write_parquet(ge_cs_sorted, "big_data/cs_by_quant/eQTL_Catalogue_r8_cs_majiq_071226.parquet")

#Exon
ge_cs_meta = dplyr::filter(r8, quant_method == "exon")
ge_cs = purrr::map_df(file_list[ge_cs_meta$dataset_id], ~arrow::read_parquet(.) %>% dplyr::select(-r2, -median_tpm) %>%
                        dplyr::distinct(), .id = "dataset_id")

ge_cs_sorted = dplyr::arrange(ge_cs, chromosome, position, dataset_id, molecular_trait_id) %>%
  dplyr::mutate(cs_id = paste0(dataset_id, "_", cs_id))
arrow::write_parquet(ge_cs_sorted, "big_data/cs_by_quant/eQTL_Catalogue_r8_cs_exon_071226.parquet")

#Tx
ge_cs_meta = dplyr::filter(r8, quant_method == "tx")
ge_cs = purrr::map_df(file_list[ge_cs_meta$dataset_id], ~arrow::read_parquet(.) %>% dplyr::select(-r2, -median_tpm) %>%
                        dplyr::distinct(), .id = "dataset_id")

ge_cs_sorted = dplyr::arrange(ge_cs, chromosome, position, dataset_id, molecular_trait_id) %>%
  dplyr::mutate(cs_id = paste0(dataset_id, "_", cs_id))
arrow::write_parquet(ge_cs_sorted, "big_data/cs_by_quant/eQTL_Catalogue_r8_cs_tx_071226.parquet")

#Txrev
ge_cs_meta = dplyr::filter(r8, quant_method == "txrev")
ge_cs = purrr::map_df(file_list[ge_cs_meta$dataset_id], ~arrow::read_parquet(.) %>% dplyr::select(-r2, -median_tpm) %>%
                        dplyr::distinct(), .id = "dataset_id")

ge_cs_sorted = dplyr::arrange(ge_cs, chromosome, position, dataset_id, molecular_trait_id) %>%
  dplyr::mutate(cs_id = paste0(dataset_id, "_", cs_id))
arrow::write_parquet(ge_cs_sorted, "big_data/cs_by_quant/eQTL_Catalogue_r8_cs_txrev_071226.parquet")


