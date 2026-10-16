### Libraries
import gzip
import json

# Define threshold and counters.
score_threshold = 0.8
n_total = 0
n_selected = 0

# Get input and output files.
input_file = "variants_phen_score.jsonl.gz"
output_file = f"variants_phen_score_{score_threshold}.jsonl.gz"

# Read and write one variant at a time to avoid high memory usage.
with gzip.open(input_file, "rt") as file_in, gzip.open(output_file, "wt") as file_out:

    for line in file_in:
        # Read line, one line on jsonl is one complete variant.
        variant = json.loads(line)
        phen_score = variant["Phen_score"]
        n_total += 1

        # Keep variants over the Phen_score threshold.
        if phen_score is not None and (phen_score > score_threshold or phen_score < -score_threshold):
            json.dump(variant, file_out)
            file_out.write("\n")
            n_selected += 1

print(f"Total variants: {n_total}")
print(f"Selected variants: {n_selected}")
print(f"Output file: {output_file}")
# Use the fllowing command, the number should match the n_selected value.
#zcat variants_phen_score_0.8.jsonl.gz | wc -l