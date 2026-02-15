20260213

	Reference genomes:

		All Ovis Aries releases
		https://www.ncbi.nlm.nih.gov/datasets/genome/?taxon=9940

		NCBI datasets site gives a packaged, metadata-rich download, often bundled in a zip with reports and annotation
		NCBI File Transfer Protocol (FTP) site provides direct, file-level access to the exact .fna.gz FASTA, common for HPC workflows

		ARS-UI_Ramb_v2.0 (RefSeq curated (GCF) assembly)
		https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_016772045.1/
		https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/016/772/045/GCF_016772045.1_ARS-UI_Ramb_v2.0/
		
		ARS-UI_Ramb_v3.0 (RefSeq curated (GCF) assembly)
		https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_016772045.2/
		https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/016/772/045/GCF_016772045.2_ARS-UI_Ramb_v3.0/

		Verify concatenation worked
		zgrep "^>" ARS-UI_Ramb_v2.0.fa.gz | wc -l
		zgrep "^>" ARS-UI_Ramb_v3.0.fa.gz | wc -l

		Explore difference [...]
		
	Build indeces:

		Get compute node with --pty allocates pseudo-terminal, interactive session instead of batch mode
		srun --mem=40G --cpus-per-task=8 --pty bash

	Aligners:

		bwa forces more to fit/map
		bowtie2 maps less agressively, more reads end up in unmapped

