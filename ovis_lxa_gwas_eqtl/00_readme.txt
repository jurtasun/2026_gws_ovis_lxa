ovis_lxa_gwas_eqlt/



20260221


    Generate a sourmash comparison matrix:

        # Compute pairwise similarity matrix from all sourmash signatures
        sourmash compare *.sig -o sourmash_compare.npz

        # Generate a heatmap plot from the similarity matrix
        sourmash plot sourmash_compare.npz

        # Export similarity matrix as CSV for MultiQC / downstream analysis
        sourmash compare *.sig --csv sourmash_compare.csv


    Check permissions and extra file attributes

        xattr filename; xattr *q
        chmod -R 777 file.q # everyone can read, write, execute permissions 
        chmod -R 755 file.sh # owner can read, write, execute; group and others can read, execute
        chmod -R 640 file.txt # owner can read, write; group can read; others have no access


    Prepare for VC: Check allignment and deduplication results

        # Define BAM path for convenience
        BAM=../2_data/aligned/bwa_ARS-UI_Ramb_v3.0_markdup/OV-BEZ3615_S60.sorted.markdup.bam

        # Check read groups (SM tag required for joint calling)
        samtools view -H $BAM | grep ^@RG

        # Confirm duplicates were properly marked
        grep duplicate ../2_data/aligned/bwa_ARS-UI_Ramb_v3.0_markdup/OV-BEZ3615_S60.markdup.flagstat.txt

        # Run flagstat on compute node (avoid heavy I/O on login node)
        srun -c 4 --mem=4G --time=00:10:00 samtools flagstat $BAM

        # Count reads with mapping quality ≥ 20 (usable reads)
        samtools view -c -q 20 $BAM

        # Count total aligned reads
        samtools view -c $BAM

		
    Prepare for VC: Uncompress fasta and prepare dictionary

        # Navigate to the reference genome directory
        cd ../2_data/reference_genomes/Ovis_aries/ARS-UI_Ramb_v3.0/sequence/

        # Uncompress the reference FASTA (GATK requires uncompressed .fa)
        gunzip ARS-UI_Ramb_v3.0.fa.gz

        # Generate FASTA index (.fai) required by GATK and samtools
        samtools faidx ARS-UI_Ramb_v3.0.fa

        # Load GATK module
        module load gatk

        # Create sequence dictionary (.dict) required by GATK
        gatk CreateSequenceDictionary -R ARS-UI_Ramb_v3.0.fa
