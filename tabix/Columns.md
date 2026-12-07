# Column names of the nominal eQTL summary statistics files (*.all.tsv.gz)

* **variant** - The variant ID (chromosome_position_ref_alt) e.g. chr19_226776_C_T. Based on GRCh38 coordinates and reference genome. The chromosome, position, ref and alt values should exactly match same fields in the summary statistics file, with 'chr' prefix added to the chromosome number. 
* **r2** - Optional imputation quality score from the imputation software, can be replaced with NA if not available.
* **pvalue** - Nominal p-value of association between the variant and the molecular trait.
* **molecular_trait_object_id** - For phenotypes with multiple correlated alternatives (multiple alternative transcripts or exons within a gene, multple alternative promoters in txrevise, multiple alternative intons in Leafcutter), this defines the level at which the phenotypes were aggregated. Permutation p-values are calculated accross this set of alternatives.  
* **molecular_trait_id** - ID of the molecular trait used for QTL mapping. Depending on the quantification method used, this can be either a gene id, exon id, transcript id or a txrevise promoter, splicing or 3'end event id. Examples: ENST00000356937, ENSG00000008128.  
* **maf** - Minor allele frequency within a QTL mapping context (e.g. cell type or tissues within a study).
* **gene_id** - Ensembl gene ID of the molecular trait. 
* **median_tpm** - Median transcripts per million (TPM) expression value of the gene. Can be replaced with NA if not availble (e.g. in microarray  studies).
* **beta** - Regression coefficient from the linear model.
* **se** - Standard error of the beta.
* **an** - Total number of alleles. For autosomal variants, this is usually two times the sample size. Conversly, for autosomal variants, sample size is equal to an/2.
* **ac** - Count of the alternative allele. 
* **ma_samples** - Number of samples carrying at least one copy of the minor allele.
* **chromosome** - GRCh38 chromosome name of the variant (e.g. 1,2,3 ...,X).
* **position** - GRCh38 position of the variant.
* **ref** - GRCh38 reference allele.
* **alt** - GRCh38 alternative allele (also the effect allele).
* **type** - Type of the genetic variant; SNP, INDEL or OTHER.
* **rsid** - The dbSNP v151 rsid of the variant. If the same variant has multiple rsids then these should be split over multiple rows so that all of the other values are duplicated.

# Column names of the permutation p-value files (*.permuted.tsv.gz)

* **molecular_trait_object_id** - For phenotypes with multiple correlated alternatives (multiple alternative transcripts or exons within a gene, multple alternative promoters in txrevise, multiple alternative intons in Leafcutter), this defines the level at which the phenotypes were aggregated. Permutation p-values are calculated accross this set of alternatives.
* **molecular_trait_id** - ID of the molecular trait used for QTL mapping. Depending on the quantification method used, this can be either a gene id, exon id, transcript id or a txrevise promoter, splicing or 3'end event id. Examples: ENST00000356937, ENSG00000008128. 
* **n_traits** - The number of molecular traits over which permutation p-values were calculated (e.g. the number of transcripts per gene). Note that the permutations are performed accross all molecular traits within the same molecular trait object (e.g. all transcripts of a gene) and the results are reported for the most significant variant and molecular trait pair. 
* **n_variants** - number of genetic variants tested within the cis region of the molecular trait.
* **variant** - The variant ID (chromosome_position_ref_alt) e.g. chr19_226776_C_T. Based on GRCh38 coordinates and reference genome. The chromosome, position, ref and alt values should exactly match same fields in the summary statistics file, with 'chr' prefix added to the chromosome number.
* **chromosome** - GRCh38 chromosome name of the variant (e.g. 1,2,3 ...,X).
* **position** - GRCh38 position of the variant.
* **pvalue** - Nominal p-value of association between the variant and the molecular trait.
* **beta** - Regression coefficient from the linear model.
* **p_perm** - Empirical p-value calculated from 1000 permutations.
* **p_beta** - Estimated empirical p-value based on the beta distribution. This is the column that you want to use for filtering the results. See the FastQTL [paper](http://dx.doi.org/10.1093/bioinformatics/btv722) for more details. 

# Column names of the fine mapped credible set files from SuSiE (*.credible_sets.parquet)

Each row corresponds to one variant within one credible set. As in the nominal summary statistics files, variants with multiple rsids are split over multiple rows with all other values duplicated. Remove duplicate rows (by cs_id and variant) before counting the variants in a credible set or summing their PIPs.

* **molecular_trait_id** - ID of the molecular trait used for QTL mapping. Depending on the quantification method used, this can be either a gene id, exon id, transcript id or a txrevise promoter, splicing or 3'end event id. Examples: ENST00000356937, ENSG00000008128.
* **chromosome** - GRCh38 chromosome name of the variant (e.g. 1,2,3 ...,X).
* **position** - GRCh38 position of the variant.
* **ref** - GRCh38 reference allele.
* **alt** - GRCh38 alternative allele (also the effect allele).
* **variant** - The variant ID (chromosome_position_ref_alt) e.g. chr19_226776_C_T. Based on GRCh38 coordinates and reference genome. The chromosome, position, ref and alt values should exactly match same fields in the summary statistics file, with 'chr' prefix added to the chromosome number.
* **ma_samples** - Number of samples carrying at least one copy of the minor allele.
* **maf** - Minor allele frequency within a QTL mapping context (e.g. cell type or tissues within a study).
* **pvalue** - Nominal p-value of association between the variant and the molecular trait.
* **beta** - Regression coefficient from the linear model.
* **se** - Standard error of the beta.
* **type** - Type of the genetic variant; SNP, INDEL or OTHER.
* **ac** - Count of the alternative allele.
* **r2** - Optional imputation quality score from the imputation software, can be replaced with NA if not available. Stored as a string.
* **molecular_trait_object_id** - For phenotypes with multiple correlated alternatives (multiple alternative transcripts or exons within a gene, multiple alternative promoters in txrevise, multiple alternative introns in Leafcutter), this defines the level at which the phenotypes were aggregated.
* **gene_id** - Ensembl gene ID of the molecular trait.
* **median_tpm** - Median transcripts per million (TPM) expression value of the gene. Can be replaced with NA if not available (e.g. in microarray studies).
* **rsid** - The dbSNP v151 rsid of the variant. Can be NA if the variant has no rsid. If the same variant has multiple rsids then these are split over multiple rows so that all of the other values are duplicated.
* **cs_id** - Unique ID for each credible set within a dataset, in the format {molecular_trait_id}_L{n}, where L{n} is the index of the credible set for that molecular trait (e.g. ENSG00000215014_L1).
* **cs_size** - Credible set size (number of unique variants in the credible set).
* **pip** - Posterior inclusion probability of the variant.
* **z** - Univariate z-score for the variant.
* **cs_min_r2** - Minimal LD (r2) between any two variants in the credible set.
* **region** - Coordinates of the fine mapped region, in the format chromosome:start-end (e.g. chr1:574102-2574102).
