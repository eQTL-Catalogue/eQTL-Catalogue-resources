# Column names of the nominal eQTL summary statistics files (*.all.parquet and *.cc.parquet)

There are two types of nominal summary statistics files with the same columns: *.all.parquet contains all tested variant–molecular trait pairs and *.cc.parquet is a filtered version of *.all.parquet that contains summary statistics only for the molecular traits that had at least one credible set from fine mapping (see below). Molecular traits without any significant association signal in the region are excluded. *.all.parquet files are only available for datasets with the ge, microarray and aptamer quantification methods; datasets with other quantification methods (exon, tx, txrev, leafcutter, majiq) only have *.cc.parquet files.

* **molecular_trait_id** - ID of the molecular trait used for QTL mapping. Depending on the quantification method used, this can be either a gene id, exon id, transcript id or a txrevise promoter, splicing or 3'end event id. Examples: ENST00000356937, ENSG00000008128.
* **chromosome** - GRCh38 chromosome name of the variant (e.g. 1,2,3 ...,X).
* **position** - GRCh38 position of the variant.
* **ref** - GRCh38 reference allele.
* **alt** - GRCh38 alternative allele (also the effect allele).
* **variant** - The variant ID (chromosome_position_ref_alt) e.g. chr19_226776_C_T. Based on GRCh38 coordinates and reference genome. The chromosome, position, ref and alt values should exactly match the same fields in the summary statistics file, with 'chr' prefix added to the chromosome number.
* **ma_samples** - Number of samples carrying at least one copy of the minor allele.
* **maf** - Minor allele frequency within a QTL mapping context (e.g. cell type or tissues within a study). Calculated from imputed genotype dosages, whereas ac and an are based on rounded (discrete) genotypes, so maf can differ from the allele frequency implied by ac and an. On chromosome X, maf is calculated as if all samples were diploid (out of two times the sample size), whereas an counts a single allele for each male.
* **pvalue** - Nominal p-value of association between the variant and the molecular trait.
* **beta** - Regression coefficient from the linear model.
* **se** - Standard error of the beta.
* **type** - Type of the genetic variant; SNP, INDEL or OTHER.
* **ac** - Count of the alternative allele, based on rounded (discrete) genotypes.
* **an** - Total number of alleles, based on rounded (discrete) genotypes. For autosomal variants, this is usually two times the sample size. Conversely, for autosomal variants, sample size is equal to an/2. On chromosome X, males carry a single allele, so an is lower than two times the sample size (e.g. 127 instead of 168 in a study of 84 individuals).
* **r2** - Optional imputation quality score from the imputation software, can be replaced with NA if not available. In most datasets, only variants with r2 > 0.4 are included. Stored as a string.
* **molecular_trait_object_id** - For phenotypes with multiple correlated alternatives (multiple alternative transcripts or exons within a gene, multiple alternative promoters in txrevise, multiple alternative introns in Leafcutter), this defines the level at which the phenotypes were aggregated. Permutation p-values are calculated across this set of alternatives.
* **gene_id** - Ensembl gene ID of the molecular trait.
* **median_tpm** - Median transcripts per million (TPM) expression value of the gene. Can be replaced with NA if not available (e.g. in microarray studies).
* **rsid** - The dbSNP v151 rsid of the variant. Can be NA if the variant has no rsid. If the same variant has multiple rsids then these are split over multiple rows so that all of the other values are duplicated.

# Column names of the permutation p-value files (*.permuted.parquet)

* **molecular_trait_object_id** - For phenotypes with multiple correlated alternatives (multiple alternative transcripts or exons within a gene, multiple alternative promoters in txrevise, multiple alternative introns in Leafcutter), this defines the level at which the phenotypes were aggregated. Permutation p-values are calculated across this set of alternatives.
* **molecular_trait_id** - ID of the molecular trait used for QTL mapping. Depending on the quantification method used, this can be either a gene id, exon id, transcript id or a txrevise promoter, splicing or 3'end event id. Examples: ENST00000356937, ENSG00000008128. 
* **n_traits** - The number of molecular traits over which permutation p-values were calculated (e.g. the number of transcripts per gene). Note that the permutations are performed across all molecular traits within the same molecular trait object (e.g. all transcripts of a gene) and the results are reported for the most significant variant and molecular trait pair. 
* **n_variants** - Number of genetic variants tested within the cis region of the molecular trait.
* **variant** - The variant ID (chromosome_position_ref_alt) e.g. chr19_226776_C_T. Based on GRCh38 coordinates and reference genome. The chromosome, position, ref and alt values should exactly match the same fields in the summary statistics file, with 'chr' prefix added to the chromosome number.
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
* **variant** - The variant ID (chromosome_position_ref_alt) e.g. chr19_226776_C_T. Based on GRCh38 coordinates and reference genome. The chromosome, position, ref and alt values should exactly match the same fields in the summary statistics file, with 'chr' prefix added to the chromosome number.
* **ma_samples** - Number of samples carrying at least one copy of the minor allele.
* **maf** - Minor allele frequency within a QTL mapping context (e.g. cell type or tissues within a study). Calculated from imputed genotype dosages, whereas ac is based on rounded (discrete) genotypes, so maf can differ from the allele frequency implied by ac. On chromosome X, maf is calculated as if all samples were diploid (out of two times the sample size).
* **pvalue** - Nominal p-value of association between the variant and the molecular trait.
* **beta** - Regression coefficient from the linear model.
* **se** - Standard error of the beta.
* **type** - Type of the genetic variant; SNP, INDEL or OTHER.
* **ac** - Count of the alternative allele, based on rounded (discrete) genotypes.
* **r2** - Optional imputation quality score from the imputation software, can be replaced with NA if not available. In most datasets, only variants with r2 > 0.4 are included. Stored as a string.
* **molecular_trait_object_id** - For phenotypes with multiple correlated alternatives (multiple alternative transcripts or exons within a gene, multiple alternative promoters in txrevise, multiple alternative introns in Leafcutter), this defines the level at which the phenotypes were aggregated.
* **gene_id** - Ensembl gene ID of the molecular trait.
* **median_tpm** - Median transcripts per million (TPM) expression value of the gene. Can be replaced with NA if not available (e.g. in microarray studies).
* **rsid** - The dbSNP v151 rsid of the variant. Can be NA if the variant has no rsid. If the same variant has multiple rsids then these are split over multiple rows so that all of the other values are duplicated.
* **cs_id** - Unique ID for each credible set within a dataset, in the format {molecular_trait_id}_L{n}, where L{n} is the index of the credible set for that molecular trait (e.g. ENSG00000215014_L1).
* **cs_size** - Credible set size (number of unique variants in the credible set).
* **pip** - Posterior probability that the variant is the causal variant of this credible set's single effect (the SuSiE alpha of effect L{n} in cs_id). This is not the overall posterior inclusion probability across all effects, which can be higher if the variant also contributes to other effects. It can be recalculated from the corresponding lbf_variable{n} column in the *.lbf_variable.parquet files.
* **z** - Univariate z-score for the variant.
* **cs_min_r2** - Minimal LD (r2) between any two variants in the credible set.
* **region** - Coordinates of the fine mapped region, in the format chromosome:start-end (e.g. chr1:574102-2574102).

# Column names of the SuSiE log Bayes factor files (*.lbf_variable.parquet)

Each row corresponds to one variant within the fine mapped region of one molecular trait. The files contain all variants in the fine mapped region, for the molecular traits that had at least one credible set. SuSiE is run with up to 10 single effects, and each one has its own log Bayes factor column.

* **molecular_trait_id** - ID of the molecular trait used for QTL mapping. Depending on the quantification method used, this can be either a gene id, exon id, transcript id or a txrevise promoter, splicing or 3'end event id. Examples: ENST00000356937, ENSG00000008128.
* **region** - Coordinates of the fine mapped region, in the format chromosome:start-end (e.g. chr1:574102-2574102). Same as the region column in the credible set files.
* **variant** - The variant ID (chromosome_position_ref_alt) e.g. chr19_226776_C_T. Based on GRCh38 coordinates and reference genome. The chromosome, position, ref and alt values should exactly match the same fields in the summary statistics file, with 'chr' prefix added to the chromosome number.
* **chromosome** - GRCh38 chromosome name of the variant (e.g. 1,2,3 ...,X).
* **position** - GRCh38 position of the variant.
* **lbf_variable1** ... **lbf_variable10** - Natural log Bayes factor of the variant for each of the 10 SuSiE single effects (L1 to L10). The posterior probability of a variant within effect k can be calculated as exp(lbf_variable{k}) divided by the sum of exp(lbf_variable{k}) over all variants in the region; this equals the pip column of credible set {molecular_trait_id}_L{k} in the credible set files. Effects that were not used by SuSiE have lbf_variable{k} = 0 for all variants in the region. Credible sets are only reported for some of the effects, so not every effect with non-zero values has a corresponding credible set.
