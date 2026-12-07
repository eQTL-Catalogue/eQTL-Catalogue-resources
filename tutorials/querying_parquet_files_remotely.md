# Querying eQTL Catalogue Parquet files without downloading them

The eQTL Catalogue summary statistics and fine mapping results are stored as Parquet files on the EBI FTP server. The nominal summary statistics files are large (e.g. 5.5 GB for QTD000414), but you rarely need all of them. With [DuckDB](https://duckdb.org) you can query a file directly over HTTP and download only the part you need, such as all associations in a window around a variant. Extracting a ±200 kb window from the 5.5 GB file takes a few seconds.

This guide shows how to do this in Python, R and the DuckDB command-line tool, using the ±200 kb window around chr22_39263768_C_T in the QTD000414 dataset (Quach_2016, monocytes stimulated with LPS) as the example.

## How it works

The Parquet files are sorted by chromosome and position and divided into blocks of rows ("row groups"). The end of each file contains an index with the smallest and largest position in each block. DuckDB reads that index first, works out which blocks can contain the requested region, and downloads only those blocks (and only the columns you select), using HTTP range requests. For the example query, 2 of the 1,536 blocks in the file are downloaded.

## Finding the file URL

Files are organised by study ID and dataset ID:

| File | URL |
|---|---|
| Nominal summary statistics, all traits | `http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/{study_id}/{dataset_id}/{dataset_id}.all.parquet` |
| Nominal summary statistics, traits with a credible set | `http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/{study_id}/{dataset_id}/{dataset_id}.cc.parquet` |
| Permutation p-values | `http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/{study_id}/{dataset_id}/{dataset_id}.permuted.parquet` |
| SuSiE credible sets | `http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/susie/{study_id}/{dataset_id}/{dataset_id}.credible_sets.parquet` |
| SuSiE log Bayes factors | `http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/susie/{study_id}/{dataset_id}/{dataset_id}.lbf_variable.parquet` |

The study ID for each dataset is in the `study_id` column of the dataset metadata table ([dataset_metadata_r8.tsv](https://github.com/eQTL-Catalogue/eQTL-Catalogue-resources/blob/master/data_tables/dataset_metadata_r8.tsv)). For example, QTD000414 belongs to study QTS000024.

`*.all.parquet` files are only available for datasets with the `ge`, `microarray` and `aptamer` quantification methods. For other quantification methods, use `*.cc.parquet`, which contains the same columns for the molecular traits that had at least one credible set.

## Python

Install DuckDB and pandas:

```bash
pip install duckdb pandas
```

```python
import duckdb

con = duckdb.connect()
con.execute("INSTALL httpfs; LOAD httpfs;")

url = ("http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/"
       "QTS000024/QTD000414/QTD000414.all.parquet")

# Variant of interest and window size
chromosome = "22"
position = 39263768
window = 200_000

df = con.execute(
    f"""
    SELECT *
    FROM read_parquet('{url}')
    WHERE chromosome = ?
      AND position BETWEEN ? AND ?
    """,
    [chromosome, position - window, position + window],
).df()

print(df.shape)
print(df.head())

# Save to a tab-separated file
df.to_csv("QTD000414_chr22_39263768_200kb.tsv", sep="\t", index=False)

# Columns and types, without reading any data
print(con.execute(f"DESCRIBE SELECT * FROM read_parquet('{url}')").df())

# All associations for a single variant, sorted by p-value
lead = con.execute(
    f"""
    SELECT molecular_trait_id, gene_id, pvalue, beta, se, maf
    FROM read_parquet('{url}')
    WHERE chromosome = '22' AND position = 39263768
      AND variant = 'chr22_39263768_C_T'
    ORDER BY pvalue
    """
).df()
print(lead.head())
```

## R

Install the DuckDB package:

```r
install.packages("duckdb")
```

```r
library(DBI)
library(duckdb)

con <- dbConnect(duckdb())
dbExecute(con, "INSTALL httpfs; LOAD httpfs;")

url <- paste0("http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/",
              "QTS000024/QTD000414/QTD000414.all.parquet")

# Variant of interest and window size
chromosome <- "22"
position <- 39263768
window <- 200000

df <- dbGetQuery(con,
  sprintf("SELECT *
           FROM read_parquet('%s')
           WHERE chromosome = ?
             AND position BETWEEN ? AND ?", url),
  params = list(chromosome, position - window, position + window))

dim(df)
head(df)

# Save to a tab-separated file
write.table(df, "QTD000414_chr22_39263768_200kb.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

# Columns and types, without reading any data
dbGetQuery(con, sprintf("DESCRIBE SELECT * FROM read_parquet('%s')", url))

# All associations for a single variant, sorted by p-value
lead <- dbGetQuery(con, sprintf(
  "SELECT molecular_trait_id, gene_id, pvalue, beta, se, maf
   FROM read_parquet('%s')
   WHERE chromosome = '22' AND position = 39263768
     AND variant = 'chr22_39263768_C_T'
   ORDER BY pvalue", url))
head(lead)

dbDisconnect(con, shutdown = TRUE)
```

## Command line

Download the DuckDB command-line tool from the [DuckDB installation page](https://duckdb.org/docs/installation/) (or install it with a package manager, e.g. `brew install duckdb` on macOS).

Save the window to a tab-separated file:

```bash
duckdb -c "
INSTALL httpfs;
LOAD httpfs;
COPY (
    SELECT *
    FROM read_parquet('http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/QTS000024/QTD000414/QTD000414.all.parquet')
    WHERE chromosome = '22'
      AND position BETWEEN 39263768 - 200000 AND 39263768 + 200000
) TO 'QTD000414_chr22_39263768_200kb.tsv' (HEADER, DELIMITER '\t');"
```

Show the strongest associations for a single variant:

```bash
URL='http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/QTS000024/QTD000414/QTD000414.all.parquet'

duckdb -c "
SELECT molecular_trait_id, pvalue, beta, se
FROM read_parquet('$URL')
WHERE chromosome = '22' AND position = 39263768
  AND variant = 'chr22_39263768_C_T'
ORDER BY pvalue
LIMIT 5;"
```

List the columns and their types:

```bash
duckdb -c "DESCRIBE SELECT * FROM read_parquet('$URL');"
```

## Tips

- **Filter on both `chromosome` and `position`.** `chromosome` is stored as text without a `chr` prefix (`'22'`, `'X'`), and `position` is a GRCh38 integer position. A filter on `position` alone matches that range on every chromosome.
- **Filtering on a variant ID alone is also fast.** Because the rows are sorted by position, each block covers a narrow range of `variant` IDs, so `WHERE variant = 'chr22_39263768_C_T'` also skips almost all blocks (about 2 seconds for QTD000414).
- **Querying a single molecular trait works, but adding the region is faster.** A query on `molecular_trait_id` alone has to read the `molecular_trait_id` column of most blocks (about 10 seconds for QTD000414), whereas adding the trait's cis region (±1 Mb around the gene) brings this down to about 2 seconds.
- **Select only the columns you need.** `SELECT variant, molecular_trait_id, pvalue, beta, se` downloads less data than `SELECT *`.
- **The same queries work on the other files.** The `*.cc.parquet`, `*.credible_sets.parquet` and `*.lbf_variable.parquet` files also have `chromosome` and `position` columns and are sorted the same way. The credible set and permutation files are small, so they can also simply be downloaded in full.
- **Ignore the progress bar's time estimate.** DuckDB's progress bar may estimate several minutes, because it assumes the whole file will be read; the query usually finishes in seconds. Run `SET enable_progress_bar = false;` to turn it off.
- **Speed depends on your connection** to the EBI FTP server. The examples above took 2–8 seconds each on a typical connection.
