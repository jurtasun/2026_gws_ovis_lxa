"""
Create nf-core compatible sample sheet for paired-end WGS data.

Expected output format:
sample,fastq_1,fastq_2

Multiple lanes per sample are comma-separated.
"""

# Import libraries
import os
import csv
import pdb

# Set input / output paths
input_dir = "/home/jurtasun/mnt/storage/bioinformatics/users/jurtasun/external/2026/2026_gws_ovis_lxa/2_data/fastq_raw"
output_csv = "sample_annot.csv"
paired_files = {}

# Loop through files in input directory
for file_name in os.listdir(input_dir):
        
        # Path to raw data
        file_path = os.path.join(input_dir, file_name)

        # Check if file name contains R1
        if "_R1_" in file_name:

            sample_name = file_name.split("_R1_")[0]
            # For multi-lane data, sample_name parsing needs to drop lane info (e.g. _L001)

            if sample_name not in paired_files:
                paired_files[sample_name] = {"R1": None, "R2": None}

            paired_files[sample_name]["R1"] = file_path
            # Multi-lane variant:
            # paired_files[sample_name]["R1"].append(file_path)

        # Check if file name contains R2
        elif "_R2_" in file_name:

            sample_name = file_name.split("_R2_")[0]
            # For multi-lane data, sample_name parsing needs to drop lane info (e.g. _L001)

            if sample_name not in paired_files:
                paired_files[sample_name] = {"R1": None, "R2": None}

            paired_files[sample_name]["R2"] = file_path
            # Multi-lane variant:
            # paired_files[sample_name]["R2"].append(file_path)

# Write paired file information output csv
with open(output_csv, mode = "w", newline = "") as csv_file:

    # Prepare sample annotation with nf-core expected column names
    writer = csv.writer(csv_file)
    writer.writerow(["sample", "fastq_1", "fastq_2"])

    # Write paired file information
    for sample_name, paths in sorted(paired_files.items()):
        writer.writerow([
            sample_name,
            paths.get("R1", ""),
            paths.get("R2", "")
        ])
        # Multi-lane CSV example (commented):
        # OV-BEZ3615,
        # /path/OV-BEZ3615_L001_R1.fastq.gz,/path/OV-BEZ3615_L002_R1.fastq.gz,
        # /path/OV-BEZ3615_L001_R2.fastq.gz,/path/OV-BEZ3615_L002_R2.fastq.gz

print(f"Sample annotation saved at:\n{output_csv}")

