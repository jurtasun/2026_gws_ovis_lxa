## Variant Calling: summary

### 08 - Haplotype Caller

- Each sample is processed independently. GATK re-assembles reads locally around candidate variant sites using a de Bruijn graph

- Rather than just looking at the raw pileup, it reconstructs what haplotypes (combinations of variants) are most likely present. It then re-aligns reads against those candidate haplotypes and uses a pair-HMM algorithm to compute the likelihood of each genotype.

- Output is a GVCF rather than a plain VCF, meaning every position in the genome is recorded, not just variant sites, which is essential for distinguishing "this sample is homozygous reference here" from "this sample had no coverage here".

### 09 - Joint Genotyping

- `GenomicsDBImport`: consolidates all per-sample GVCFs into a database structure (GenomicsDB) organised by genomic interval. This is purely a data consolidation step, no genotyping happens here, but it makes the next step efficient by grouping all sample data by position.

- `GenotypeGVCFs`: reads from the database and performs the actual joint genotyping. For each site it combines the genotype likelihoods across all samples simultaneously, which gives much better power to call rare variants (a weak signal in one sample is supported by absence in others) and to correctly assign genotypes at sites where some samples are homozygous reference.

### 10 - Variant Filtering

- `SelectVariants`: splits SNPs and indels into separate files because they have different error profiles and need different thresholds. Mixing them would mean either over-filtering one or under-filtering the other.

- `VariantFiltration` (SNPs): applies thresholds on quality metrics: QD (quality normalised by depth, low = poor evidence), FS (strand bias, high = one strand dominates which suggests artefact), MQ (mapping quality of reads supporting the variant), MQRankSum and ReadPosRankSum (comparing ref vs alt reads — if alt reads systematically have worse mapping or cluster at read ends, likely artefact).

- `VariantFiltration` (indels): same idea but looser thresholds on fewer metrics because indels are noisier by nature and the same strict thresholds would remove too many real variants.

- `bcftools` concat: merges the filtered SNP and indel VCFs back into one, then indexes it for fast random access downstream.
