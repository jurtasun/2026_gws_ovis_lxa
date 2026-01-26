ovis_lxa_gwas_eqlt/
│
├── 00_config/
│   ├── sample_annot.tsv          # Sample IDs, sex, batch, covariates
│   ├── phenotype.tsv             # Traits / phenotypes
│   ├── contrasts.tsv             # Trait contrasts / models
│   └── genome.yaml               # Reference genome, build, ploidy
│
├── 01_scripts/
│   ├── 00_validate_samples.py    # Check sample/phenotype consistency
│   ├── 01_genotype_qc.q          # Variant & sample QC
│   ├── 02_relatedness_pca.q      # PCA, kinship, population structure
│   ├── 03_filter_variants.q      # MAF, missingness, HWE filtering
│   ├── 04_association_test.q     # GWAS (linear / mixed models)
│   ├── 05_multiple_testing.q     # Bonferroni / FDR correction
│   ├── 06_manhattan_plots.R      # Manhattan & QQ plots
│   └── 07_summary_tables.py      # Lead SNPs, loci summaries
│
├── 02_data/
│   ├── raw/
│   │   └── genotypes/
│   │       ├── cohort.vcf.gz     # Input VCF / BCF
│   │       └── cohort.bim/fam/bed
│   │
│   ├── qc/
│   │   ├── samples_pass.tsv
│   │   └── variants_pass.tsv
│   │
│   ├── filtered/
│   │   └── genotypes/
│   │       └── cohort.filtered.vcf.gz
│   │
│   └── association/
│       ├── per_trait/
│       └── per_chromosome/
│
├── 03_qc/
│   ├── sample_qc/
│   │   ├── missingness.tsv
│   │   ├── heterozygosity.tsv
│   │   └── sex_check.tsv
│   │
│   ├── variant_qc/
│   │   ├── maf_distribution.tsv
│   │   └── hwe_stats.tsv
│   │
│   └── population_structure/
│       ├── pca.eigenvec
│       └── kinship_matrix.tsv
│
├── results_gwas/
│   ├── summary_statistics.tsv
│   ├── significant_loci.tsv
│   ├── manhattan.png
│   └── qqplot.png
│
└── work/                         # Temporary files / scratch

