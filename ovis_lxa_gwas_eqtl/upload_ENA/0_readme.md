# ENA submission: 2026_gws_ovis_lxa (WGS, Ovis aries, 22 animals, 44 FASTQ, ~1.33 TB)

Raw data: `../2_data/fastq_raw/`  (OV-BEZ*_R1/R2_001.fastq.gz + fastqs_checksum.md5)
Repository: ENA (EMBL-EBI). Mirrored automatically to NCBI SRA and DDBJ.
Accession to cite in the paper: PRJEB... (study)



## 1. ENA account .............................................................

Webin Portal: https://www.ebi.ac.uk/ena/submit/webin/

Login: Webin-77930
Password: ena_Final94



## 2. Check file integrity (MD5) ..............................................

The checksum (MD5) is a 32-character fingerprint computed from every byte of the file when it was produced; any change or truncation gives a different value.
Generate `fastqs_checksum.md5`: one line per FASTQ, "<checksum>  <file name>".

```bash
cd ../2_data/fastq_raw
sbatch -p cpu --job-name=md5chk --mem=1G --time=12:00:00 --output=md5chk.log --wrap="md5sum -c fastqs_checksum.md5"
```

Here `md5sum -c` reads each line of the .md5 file, recomputes the checksum of that FASTQ from its current contents, and compares it with the stored value.
Match = "<file>: OK"; mismatch = "<file>: FAILED" (file corrupted or incomplete). (`nice` max 6 h, so use `cpu`; takes ~1.5 h for 1.33 TB.)

```bash
grep -c ": OK" md5chk.log # must be 44
mv md5chk.log ../../upload_ENA/ # keep it out of the upload folder
```


## 3. Register study (project) ................................................

Webin Portal > Register Study: title, abstract, release date (private until publication).
-> gives PRJEB... immediately (cite in the paper).

Study Name: Latxa_WGS_2026_Marengo
Short descriptive title: Whole-genome sequencing of 22 Latxa dairy sheep with divergent milk yield.
Detailed study abstract: Whole-genome sequencing (Illumina paired-end) of 22 Latxa dairy ewes (Ovis aries) from a commercial dairy farm in Navarra, Spain, selected for differing milk yields. This study contains the raw paired-end FASTQ files for all 22 animals. Reads were aligned to the ARS-UI_Ramb_v3.0 sheep reference genome.

TYPE	ACCESSION	ALIAS
PROJECT	PRJEB132954	b4ef7e14-7b9b-4753-bf95-d491de6f51f7
SUBMISSION	ERA37916330	SUBMISSION-31-12-2026-08:58:30:347

TYPE	ACCESSION	ALIAS
SAMPLE	ERS33302208	OV-BEZ3615
SAMPLE	ERS33302209	OV-BEZ3616
SAMPLE	ERS33302210	OV-BEZ3617
SAMPLE	ERS33302211	OV-BEZ3627
SAMPLE	ERS33302212	OV-BEZ3633
SAMPLE	ERS33302213	OV-BEZ3669
SAMPLE	ERS33302214	OV-BEZ3670
SAMPLE	ERS33302215	OV-BEZ3671
SAMPLE	ERS33302216	OV-BEZ3672
SAMPLE	ERS33302217	OV-BEZ3673
SAMPLE	ERS33302218	OV-BEZ3674
SAMPLE	ERS33302219	OV-BEZ3675
SAMPLE	ERS33302220	OV-BEZ3676
SAMPLE	ERS33302221	OV-BEZ3677
SAMPLE	ERS33302222	OV-BEZ3678
SAMPLE	ERS33302223	OV-BEZ3679
SAMPLE	ERS33302224	OV-BEZ3680
SAMPLE	ERS33302225	OV-BEZ3681
SAMPLE	ERS33302226	OV-BEZ3682
SAMPLE	ERS33302227	OV-BEZ3683
SAMPLE	ERS33302228	OV-BEZ4136
SAMPLE	ERS33302229	OV-BEZ4137
SUBMISSION	ERA37916333	ena-SUBMISSION-TAB-31-12-2026-09:20:39:186-2905


## 4. Register samples (one per animal) .......................................

Webin Portal > Register Samples > Download spreadsheet > checklist ERC000011 (ENA default).
- tax_id 9940, scientific_name Ovis aries, sample_alias OV-BEZ3615 ...
- mandatory: collection date, geographic location (country); use "not collected" if unknown
- recommended: breed, sex, tissue
- keep the first 3 header rows; upload the filled sheet.
Guide: https://ena-docs.readthedocs.io/en/latest/submit/samples/interactive.html



## 5. Upload FASTQs (from the HPC, inside screen; ~1 night) ...................

```bash
screen -S ena
cd ../2_data/fastq_raw
lftp -u "Webin-XXXXX" webin2.ebi.ac.uk -e '
mirror --reverse --continue --parallel=6 --no-perms --include-glob "*.fastq.gz" . .; bye'
```
Ctrl+A D to detach, screen -r ena to return. If interrupted, rerun the same command (--continue resumes).


## 6. Register reads
Webin Portal > Submit Reads > Download spreadsheet > "Paired FASTQ".
One row per animal: sample, study (PRJEB), instrument_model, library_strategy WGS,
library_source GENOMIC, library_selection RANDOM, library_layout PAIRED,
forward/reverse file names + MD5s (from fastqs_checksum.md5).
Guide: https://ena-docs.readthedocs.io/en/latest/submit/reads/interactive.html
-> ENA validates the files; ERX/ERR accessions assigned. Data stays private until the release date.
