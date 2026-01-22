ovis_lxa_spades_assembly/
│
├── 00_config/
│   ├── sample_manifest.tsv       # FASTQ pairs and library IDs
│   ├── assembly_params.yaml      # k-mers, memory, threads
│   └── genome_expectation.yaml   # Expected genome size, ploidy
│
├── 01_scripts/
│   ├── 00_validate_fastqs.py     # Check pairing, compression, checksums
│   ├── 01_fastqc_raw.q           # QC on raw FASTQ
│   ├── 02_adapter_trim.q         # Optional trimming
│   ├── 03_fastqc_clean.q         # QC after trimming
│   ├── 04_spades.q               # De novo assembly
│   ├── 05_map_reads_back.q       # Read-to-contig mapping
│   ├── 06_quast.q                # Assembly contiguity metrics
│   ├── 07_busco.q                # Gene completeness
│   └── 08_summary_report.py      # Assembly statistics table
│
├── 02_data/
│   ├── raw/
│   │   └── fastq/
│   │
│   ├── clean/
│   │   └── fastq/
│   │
│   ├── assembly/
│   │   ├── contigs.fasta
│   │   ├── scaffolds.fasta
│   │   └── assembly_graph.fastg
│   │
│   └── mapping/
│       └── bam/
│
├── 03_qc/
│   ├── fastqc/
│   │   ├── raw/
│   │   └── clean/
│   │
│   ├── assembly_metrics/
│   │   ├── contig_lengths.tsv
│   │   ├── n50_l50.tsv
│   │   └── gc_content.tsv
│   │
│   ├── completeness/
│   │   └── busco_summary.tsv
│   │
│   └── read_support/
│       ├── coverage.tsv
│       └── mapping_rate.tsv
│
├── results/
│   ├── final_assembly.fasta
│   └── assembly_report.pdf
│
└── work/                         # SPAdes temp / scratch

