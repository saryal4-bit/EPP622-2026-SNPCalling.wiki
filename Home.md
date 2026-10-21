# Lab Notebook Wiki — SNP Calling 

Your Name: - Somnath Aryal

Server: - saryal4@sphinx.ag.utk.edu

Repository URL: -https://github.com/saryal4-bit/EPP622-2026-SNPCalling/wiki

## Setup

Creating directories and symbolically linking reads and reference files.

```bash
mkdir test2
cd test2
mkdir reads ref
cd reads
ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*fastq.gz /lustre/isaac24/proj/UTK0505/saryal4/test2/reads
ln -s /lustre/isaac24/proj/UTK0505/test2/ref/* /lustre/isaac24/proj/UTK0505/saryal4/test2/ref
```
Setting up Conda Environment (which was done previously)

```bash
conda create --name snps bioconda::fastqc bioconda::multiqc bioconda::bwa-mem2 bioconda::fastp bioconda::samtools bioconda::bcftools
```

## Step 1: Quality Control (FastQC + MultiQC)

### Commands

Setting up directory and environment for FastQC
```bash
conda activate snps
mkdir 01_fastqc
cd 01_fastqc/
```
Runnning Loop to check the quality of reads using FastQC.
```bash
for file in ../reads/*fastq.gz
do
    fastqc -t 2  -o . $file
done
```

Using MultiQC to complile the FastQC results and using secure copy to send it to my computer.
```bash
multiqc -n multiqc_pretrimming . 

scp saryal4@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/saryal4/test2/01_fastqc/multiqc_pretrimming.html .

```

MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```bash
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This gives the total reads, then the total bases, then the average read length for each file.


### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/saryal4/test2/01_fastqc/multiqc_pretrimming.html`

One sample has adapter and polyG issues, one sample has low quality, one sample has low coverage, and one is problem free. Label each sample below with its quality issues.
For each sample, report R1 + R2.

| Sample | Total reads | Total bases | Quality issues? |
| --- | --- | --- | --- |
| A | 1609300| 241395000 | Problem Free|
| B | 321860| 48279000 | Low Coverage|
| C | 1609300| 241395000| Adapter and PolyG issues|
| D | 1609300| 241395000| Low Quality |

## Step 2: Read Trimming and Filtering (fastp)

### Commands
Making directories
```bash
mkdir 02_fastp
cd 02_fastp/
ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*fastq.gz /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/
mkdir fastp_trimmed
```
For loop for FastP
```bash
nano fastp.sh

for R1 in *_R1.fastq.gz
do
    basename=$(echo "$R1" | sed 's/_R1.fastq.gz//')
    echo $R1
    echo $basename
    fastp   --in1 ${basename}_R1.fastq.gz \
        --out1 fastp_trimmed/${basename}_R1.trimmed.fastq.gz \
        --in2 ${basename}_R2.fastq.gz \
        --out2 fastp_trimmed/${basename}_R2.trimmed.fastq.gz \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --thread 2 \
        --json ${basename}.fastp.json \
        --html ${basename}.fastp.html
done

```
Doing Multiqc for the trimmed reads

```bash
cd fastp_trimmed/
nano fastqc.sh

for file in *fastq.gz
do
    fastqc -t 2  -o . $file
done

bash fastqc.sh

multiqc -n multiqc_posttrimming .

scp saryal4@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/multiqc_posttrimming.html .
```

MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers, i used this:

```bash
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This gives the total reads, then the total bases, then the average read length for each file.


### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/multiqc_posttrimming.html`

For each sample, report R1 + R2.

| Sample | Reads before | Reads after | Mean length before | Mean length after |
| --- | --- | --- | --- | --- |
| A | 1609300| 1609300 | 150 | 150 |
| B | 321860| 321860| 150| 150|
| C | 1609300 | 1577258| 150 | 125.85|
| D | 1609300| 1609300 | 150| 150|

## Step 3: Alignment (bwa-mem2 + samtools)

### Commands

Making directories for bwamem2
```bash
mkdir 03_bwamem2
cd 03_bwamem2
```
Linking Reference and Trimmed files
```bash
ln -s /lustre/isaac24/proj/UTK0505/test2/ref/* .
ln -s /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/*trimmed.fastq.gz .
```
Making bash file to run the bwamem2
```bash
nano bwamem2.sh

for R1 in ../02_fastp/fastp_trimmed/*_R1.trimmed.fastq.gz
do
    # Get R2 name by switching R1 with R2, retaining the full path
    R2="${R1/_R1/_R2}"

    # Find the short sample name - no path
    # first, extract the filename from a full file path.
    # The ## tells Bash to find the longest possible match from
    # the beginning of the string and delete it.
    # The */ matches any text ending with a forward slash.
    SAMPLE="${R1##*/}"
    # second, remove _R1.trimmed.fastq.gz from the file name
    SAMPLE="${SAMPLE%_R1.trimmed.fastq.gz}"

    echo "$R1"
    echo "$R2"
    echo "$SAMPLE"

    bwa-mem2 mem \
        sacCer3.fa \
        -t 2 \
        $R1 \
        $R2 \
      | samtools sort \
        -@ 2 \
        -o $SAMPLE.sorted.bam \
        -

    ## Build an index
    samtools index "$SAMPLE.sorted.bam"

done 

bash bwamem2.sh
```
Checking Stats to make sure tha mapping worked
```bash
nano stats.sh

for bamfile in *bam
do
	# The ${VAR%pattern} syntax removes "pattern" from the END of the value.
	SAMPLE=${bamfile%.sorted.bam}
	echo $SAMPLE

	samtools stats -@ 2 $bamfile > $SAMPLE.stats.txt
	samtools flagstat -@ 2 $bamfile > $SAMPLE.flagstat.txt
	samtools coverage $bamfile > $SAMPLE.coverage.txt

done
```

Creating MultiQC Report

```bash
multiqc -n multiqc_postmapping .
scp saryal4@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/saryal4/test2/03_bwamem2/multiqc_postmapping.html .
```


### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/saryal4/test2/03_bwamem2/multiqc_postmapping.html`

| Sample | % mapped | % properly paired | Mean depth |
| --- | --- | --- | --- |
| A | 100| 100| 20.0x|
| B | 100| 100| 4.0x|
| C | 100| 100| 16.4x|
| D | 100| 100| 19.1x|

## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

Comments 
Making Directories
```bash
mkdir 04_bcftools
cd 04_bcftools
```
Making one bam file for all four samples
```bash
ls ../03_bwamem2/*bam > bam_list.txt
```
Running the bcftools

```bash
bcftools mpileup \
  -Ou \
  -q 5 \
  -b bam_list.txt \
  -f /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa \
  -a AD,ADF,ADR,DP,SP | \
bcftools call \
  -m \
  -v \
  -Oz \
  -o test2.raw.vcf.gz 

```

Stats for bcftools 
```bash
bcftools stats  test2.raw.vcf.gz  > test2.raw.stats.txt
```

### Results

bcftools stats report path and name: `/lustre/isaac24/proj/UTK0505/saryal4/test2/04_bcftools/test2.raw.stats.txt`

## Step 5: Filtering (bcftools filter)

### Commands

I am going to try a gentle filtering and more stingent filtering. 

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site level mapping quality (root mean square) of less than 40

```bash
#filtering gentle
bcftools filter -e 'QUAL<20 || INFO/DP<5' -o test2_gentle_filter.vcf.gz test2.raw.vcf.gz
#filtering stringent
bcftools filter -e 'QUAL<30 || INFO/DP<10 || MQ<40' -o test2_stringent_filter.vcf.gz test2.raw.vcf.gz
```

```bash
# bcftools stats on gentle
bcftools stats test2_gentle_filter.vcf.gz > test2_gentle_filter.stats.txt
# bcftools stats on stringent
bcftools stats test2_stringent_filter.vcf.gz > test2_stringent_filter.stats.txt
```

Extracting SNP numbers from each files
```bash
grep '^SN' test2.raw.stats.txt
grep '^SN' test2_gentle_filter.stats.txt
grep '^SN' test2_stringent_filter.stats.txt
```

### Results

bcftools stats report path and name for gentle filtering: `/lustre/isaac24/proj/UTK0505/saryal4/test2/04_bcftools/test2_gentle_filter.stats.txt`

bcftools stats report path and name for stringent filtering: `/lustre/isaac24/proj/UTK0505/saryal4/test2/04_bcftools/test2_stringent_filter.stats.txt`

| VCF | number of SNPs |
| --- | --- |
| raw | 4920|
| gentle | 4869|
| stringent | 4774|

## Step 6: Evaluation Against the Truth Set

### Commands

Linked to the provided evaluate_snps_v4.py and truth_snps.vcf. To find the precision, recall and F1 for gently filtered and stringently filtered SNP sets following steps were performed:

Making directories and linking files
```bash
mkdir 05_truth_set
cd 05_truth_set
ln -s /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf 
ln -s /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py 
mkdir gentle_filter_results
mkdir stringent_filter_results
mkdir raw_results
```
For Gently Filtered Samples
```bash
python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf --calls ../04_bcftools/test2_gentle_filter.vcf.gz \
    --all-samples --tag strict --outdir gentle_filter_results
```
For Stringent filtered Samples
```bash
python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf --calls ../04_bcftools/test2_stringent_filter.vcf.gz  \
    --all-samples --tag strict --outdir stringent_filter_results
```
For Raw VCF files
```bash
python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf --calls ../04_bcftools/test2.raw.vcf.gz  \
    --all-samples --tag strict --outdir raw_results
```

## Directory structure

From `test2` directory that holds all my analysis, here is the directory structure:

```

/lustre/isaac24/proj/UTK0505/saryal4/test2$ tree
.
├── 01_fastqc
│   ├── Sample_A_R1_fastqc.html
│   ├── Sample_A_R1_fastqc.zip
│   ├── Sample_A_R2_fastqc.html
│   ├── Sample_A_R2_fastqc.zip
│   ├── Sample_B_R1_fastqc.html
│   ├── Sample_B_R1_fastqc.zip
│   ├── Sample_B_R2_fastqc.html
│   ├── Sample_B_R2_fastqc.zip
│   ├── Sample_C_R1_fastqc.html
│   ├── Sample_C_R1_fastqc.zip
│   ├── Sample_C_R2_fastqc.html
│   ├── Sample_C_R2_fastqc.zip
│   ├── Sample_D_R1_fastqc.html
│   ├── Sample_D_R1_fastqc.zip
│   ├── Sample_D_R2_fastqc.html
│   ├── Sample_D_R2_fastqc.zip
│   ├── multiqc_pretrimming.html
│   └── multiqc_pretrimming_data
│       ├── fastqc-status-check-heatmap.txt
│       ├── fastqc_adapter_content_plot.txt
│       ├── fastqc_overrepresented_sequences_plot.txt
│       ├── fastqc_per_base_n_content_plot.txt
│       ├── fastqc_per_base_sequence_quality_plot.txt
│       ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│       ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│       ├── fastqc_per_sequence_quality_scores_plot.txt
│       ├── fastqc_sequence_counts_plot.txt
│       ├── fastqc_sequence_duplication_levels_plot.txt
│       ├── fastqc_top_overrepresented_sequences_table.txt
│       ├── llms-full.txt
│       ├── multiqc.log
│       ├── multiqc.parquet
│       ├── multiqc_citations.txt
│       ├── multiqc_data.json
│       ├── multiqc_fastqc.txt
│       ├── multiqc_general_stats.txt
│       ├── multiqc_software_versions.txt
│       └── multiqc_sources.txt
├── 02_fastp
│   ├── Sample_A.fastp.html
│   ├── Sample_A.fastp.json
│   ├── Sample_A_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R1.fastq.gz
│   ├── Sample_A_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R2.fastq.gz
│   ├── Sample_B.fastp.html
│   ├── Sample_B.fastp.json
│   ├── Sample_B_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R1.fastq.gz
│   ├── Sample_B_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R2.fastq.gz
│   ├── Sample_C.fastp.html
│   ├── Sample_C.fastp.json
│   ├── Sample_C_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R1.fastq.gz
│   ├── Sample_C_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R2.fastq.gz
│   ├── Sample_D.fastp.html
│   ├── Sample_D.fastp.json
│   ├── Sample_D_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R1.fastq.gz
│   ├── Sample_D_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R2.fastq.gz
│   ├── fastp.sh
│   └── fastp_trimmed
│       ├── Sample_A_R1.trimmed.fastq.gz
│       ├── Sample_A_R1.trimmed_fastqc.html
│       ├── Sample_A_R1.trimmed_fastqc.zip
│       ├── Sample_A_R2.trimmed.fastq.gz
│       ├── Sample_A_R2.trimmed_fastqc.html
│       ├── Sample_A_R2.trimmed_fastqc.zip
│       ├── Sample_B_R1.trimmed.fastq.gz
│       ├── Sample_B_R1.trimmed_fastqc.html
│       ├── Sample_B_R1.trimmed_fastqc.zip
│       ├── Sample_B_R2.trimmed.fastq.gz
│       ├── Sample_B_R2.trimmed_fastqc.html
│       ├── Sample_B_R2.trimmed_fastqc.zip
│       ├── Sample_C_R1.trimmed.fastq.gz
│       ├── Sample_C_R1.trimmed_fastqc.html
│       ├── Sample_C_R1.trimmed_fastqc.zip
│       ├── Sample_C_R2.trimmed.fastq.gz
│       ├── Sample_C_R2.trimmed_fastqc.html
│       ├── Sample_C_R2.trimmed_fastqc.zip
│       ├── Sample_D_R1.trimmed.fastq.gz
│       ├── Sample_D_R1.trimmed_fastqc.html
│       ├── Sample_D_R1.trimmed_fastqc.zip
│       ├── Sample_D_R2.trimmed.fastq.gz
│       ├── Sample_D_R2.trimmed_fastqc.html
│       ├── Sample_D_R2.trimmed_fastqc.zip
│       ├── fastqc.sh
│       ├── multiqc_posttrimming.html
│       └── multiqc_posttrimming_data
│           ├── fastqc-status-check-heatmap.txt
│           ├── fastqc_adapter_content_plot.txt
│           ├── fastqc_per_base_n_content_plot.txt
│           ├── fastqc_per_base_sequence_quality_plot.txt
│           ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│           ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│           ├── fastqc_per_sequence_quality_scores_plot.txt
│           ├── fastqc_sequence_counts_plot.txt
│           ├── fastqc_sequence_duplication_levels_plot.txt
│           ├── fastqc_sequence_length_distribution_plot.txt
│           ├── llms-full.txt
│           ├── multiqc.log
│           ├── multiqc.parquet
│           ├── multiqc_citations.txt
│           ├── multiqc_data.json
│           ├── multiqc_fastqc.txt
│           ├── multiqc_general_stats.txt
│           ├── multiqc_software_versions.txt
│           └── multiqc_sources.txt
├── 03_bwamem2
│   ├── Sample_A.coverage.txt
│   ├── Sample_A.flagstat.txt
│   ├── Sample_A.sorted.bam
│   ├── Sample_A.sorted.bam.bai
│   ├── Sample_A.stats.txt
│   ├── Sample_A_R1.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/Sample_A_R1.trimmed.fastq.gz
│   ├── Sample_A_R2.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/Sample_A_R2.trimmed.fastq.gz
│   ├── Sample_B.coverage.txt
│   ├── Sample_B.flagstat.txt
│   ├── Sample_B.sorted.bam
│   ├── Sample_B.sorted.bam.bai
│   ├── Sample_B.stats.txt
│   ├── Sample_B_R1.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/Sample_B_R1.trimmed.fastq.gz
│   ├── Sample_B_R2.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/Sample_B_R2.trimmed.fastq.gz
│   ├── Sample_C.coverage.txt
│   ├── Sample_C.flagstat.txt
│   ├── Sample_C.sorted.bam
│   ├── Sample_C.sorted.bam.bai
│   ├── Sample_C.stats.txt
│   ├── Sample_C_R1.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/Sample_C_R1.trimmed.fastq.gz
│   ├── Sample_C_R2.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/Sample_C_R2.trimmed.fastq.gz
│   ├── Sample_D.coverage.txt
│   ├── Sample_D.flagstat.txt
│   ├── Sample_D.sorted.bam
│   ├── Sample_D.sorted.bam.bai
│   ├── Sample_D.stats.txt
│   ├── Sample_D_R1.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/Sample_D_R1.trimmed.fastq.gz
│   ├── Sample_D_R2.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/Sample_D_R2.trimmed.fastq.gz
│   ├── bwamem2.sh
│   ├── multiqc_postmapping.html
│   ├── multiqc_postmapping_data
│   │   ├── llms-full.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc_samtools_coverage.txt
│   │   ├── multiqc_samtools_flagstat.txt
│   │   ├── multiqc_samtools_stats.txt
│   │   ├── multiqc_software_versions.txt
│   │   ├── multiqc_sources.txt
│   │   ├── samtools-coverage-table.txt
│   │   ├── samtools-coverage_BQ.txt
│   │   ├── samtools-coverage_Bases.txt
│   │   ├── samtools-coverage_Coverage.txt
│   │   ├── samtools-coverage_MQ.txt
│   │   ├── samtools-coverage_Mean_depth.txt
│   │   ├── samtools-coverage_Reads.txt
│   │   ├── samtools-flagstat-pct-table.txt
│   │   ├── samtools-flagstat-table.txt
│   │   ├── samtools-stats-dp.txt
│   │   ├── samtools_alignment_plot.txt
│   │   └── samtools_insert_size.txt
│   ├── sacCer3.fa -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa
│   ├── sacCer3.fa.0123 -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.0123
│   ├── sacCer3.fa.amb -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.amb
│   ├── sacCer3.fa.ann -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.ann
│   ├── sacCer3.fa.bwt.2bit.64 -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.bwt.2bit.64
│   ├── sacCer3.fa.fai -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.fai
│   ├── sacCer3.fa.pac -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.pac
│   └── stats.sh
├── 04_bcftools
│   ├── bam_list.txt
│   ├── test2.raw.stats.txt
│   ├── test2.raw.vcf.gz
│   ├── test2_gentle_filter.stats.txt
│   ├── test2_gentle_filter.vcf.gz
│   ├── test2_stringent_filter.stats.txt
│   └── test2_stringent_filter.vcf.gz
├── 05_truth_set
│   ├── evaluate_snps_v4.py -> /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py
│   ├── gentle_filter_results
│   │   ├── Sample_A_strict_false_negatives.tsv
│   │   ├── Sample_A_strict_false_positives.tsv
│   │   ├── Sample_A_strict_genotype_confusion.tsv
│   │   ├── Sample_B_strict_false_negatives.tsv
│   │   ├── Sample_B_strict_false_positives.tsv
│   │   ├── Sample_B_strict_genotype_confusion.tsv
│   │   ├── Sample_C_strict_false_negatives.tsv
│   │   ├── Sample_C_strict_false_positives.tsv
│   │   ├── Sample_C_strict_genotype_confusion.tsv
│   │   ├── Sample_D_strict_false_negatives.tsv
│   │   ├── Sample_D_strict_false_positives.tsv
│   │   ├── Sample_D_strict_genotype_confusion.tsv
│   │   └── summary_all_runs.tsv
│   ├── raw_results
│   │   ├── Sample_A_strict_false_negatives.tsv
│   │   ├── Sample_A_strict_false_positives.tsv
│   │   ├── Sample_A_strict_genotype_confusion.tsv
│   │   ├── Sample_B_strict_false_negatives.tsv
│   │   ├── Sample_B_strict_false_positives.tsv
│   │   ├── Sample_B_strict_genotype_confusion.tsv
│   │   ├── Sample_C_strict_false_negatives.tsv
│   │   ├── Sample_C_strict_false_positives.tsv
│   │   ├── Sample_C_strict_genotype_confusion.tsv
│   │   ├── Sample_D_strict_false_negatives.tsv
│   │   ├── Sample_D_strict_false_positives.tsv
│   │   ├── Sample_D_strict_genotype_confusion.tsv
│   │   └── summary_all_runs.tsv
│   ├── stringent_filter_results
│   │   ├── Sample_A_strict_false_negatives.tsv
│   │   ├── Sample_A_strict_false_positives.tsv
│   │   ├── Sample_A_strict_genotype_confusion.tsv
│   │   ├── Sample_B_strict_false_negatives.tsv
│   │   ├── Sample_B_strict_false_positives.tsv
│   │   ├── Sample_B_strict_genotype_confusion.tsv
│   │   ├── Sample_C_strict_false_negatives.tsv
│   │   ├── Sample_C_strict_false_positives.tsv
│   │   ├── Sample_C_strict_genotype_confusion.tsv
│   │   ├── Sample_D_strict_false_negatives.tsv
│   │   ├── Sample_D_strict_false_positives.tsv
│   │   ├── Sample_D_strict_genotype_confusion.tsv
│   │   └── summary_all_runs.tsv
│   └── truth_snps.vcf -> /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf
├── reads
│   ├── Sample_A_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R1.fastq.gz
│   ├── Sample_A_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R2.fastq.gz
│   ├── Sample_B_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R1.fastq.gz
│   ├── Sample_B_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R2.fastq.gz
│   ├── Sample_C_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R1.fastq.gz
│   ├── Sample_C_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R2.fastq.gz
│   ├── Sample_D_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R1.fastq.gz
│   └── Sample_D_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R2.fastq.gz
└── ref
    ├── sacCer3.fa -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa
    ├── sacCer3.fa.0123 -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.0123
    ├── sacCer3.fa.amb -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.amb
    ├── sacCer3.fa.ann -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.ann
    ├── sacCer3.fa.bwt.2bit.64 -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.bwt.2bit.64
    ├── sacCer3.fa.fai -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.fai
    └── sacCer3.fa.pac -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.pac

14 directories, 223 files
```

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | raw | 4875| 0| 125| 1.000 | 0.975| 0.9873|
| A | gentle | 4864| 0| 136 | 1.00 | 0.9728| 0.9862|
| A | strict | 4772| 0| 228| 1| 0.9544| 0.9767|
| B | raw | 4422| 23| 578| 0.9948| 0.8844| 0.9364 |
| B | gentle | 4419| 0| 581 | 1.00| 0.8838| 0.9383 |
| B | strict | 4347| 0| 653| 1| 0.8694| 0.9301|
| C | raw | 4871| 2| 129| 0.9996| 0.9742| 0.9867|
| C | gentle | 4865 | 0 | 135 | 1.00 | 0.9730 | 0.9863 |
| C | strict | 4772 | 0| 228 | 1 | 0.9544 | 0.9767 |
| D | raw |4859| 15| 141| 0.9969 | 0.9718 | 0.9842 |
| D | gentle | 4851| 1 | 149 | 0.9998 | 0.9702| 0.9848|
| D | strict | 4761| 0 | 239| 1 | 0.9522| 0.9755|

## Assignment Analysis - Questions to answer

Minimum one paragraph each.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

Sample A,C, and D had 1609300 reads before trimming and after trimming only sampple C had reads decresed to 1577258 reads. But, samples B had way less reads as it had 321860 reads before and after trimming. The total number of reads showed most impact on mapping depth in SNP calling pipepline as Sample B has on.y 4.0x depth whereas sample A had 20.0x, sample C had 16.4x and sample D had 19.1x depth. This means having more reads in sample would help to get more depth in mapping, which will help to increase the SNP discovery because it would differentiate between sequencing errors or true SNPs. This means that having less reads in sample B which lead to having less mapping depth may have missed true SNPs.

Similarly, according to read quality, the FastQC followed by MultiQC report showed that sample A was problem-free, sample B has low coverage, sample C had adapter Contamination and poly-G issue, sample D had low-qualities. In sample C, after trimming for polyG and adapter, the number of reads were decreaseda as discussed before. If the reads are contaminated with adapter or poly-G, they may lead to false SNPs calling if they are not trimmed in quality control. Similarly, low coverage of sample B may have missed the true SNPs as discussed previously. Sample D had low qualities which decreases the confidence to say that identified SNPs are true or not.



> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives.

Merits of filtering: One of the most important merit of filtering is to remove the low confidence SNPs to avoid false positives due to issues like low read quality, low coverage etc
Drawbacks of filtering: Filtering may increase the number of false neagative SNPs which might lead to miss the important SNPs that we are looking for. 

In the above chart, sample B has 23 false positives, sample C had 2 false positives and sample D had 15 false positives in raw files. But, when we did the gentle filtering the false positive was decreased to 0 for sample B, 0 for sample C and 1 for sample D. Similarly, stringent filtering removed all false positives from both samples. This means the filtering would decrease the number of false positives which can be interpreted in a way that filtering is important to avoid calling a SNPs when there is no SNP. 

But as we discussed above, every filter might be able to remove the true SNPs as well. As seen in the above chart, false negatives were increased from 125 to 136 and 228 with gentle and stringent filtering of sample A. That means filtering might also increase the chance of wrongly classifying a true SNPs as negative for SNPs. 

Filtering outcome were also depended on the sample's reads and quality. As we can see, that with the gentle filtering the F1 value of sample B was increased from 0.9364 to 0.9383. This may be due to the fact that sample B had less coverage. Similarly F1 value of sample D was slightly increased from gentle filtering from 0.9842 to 0.9848. This because fo the fact that sample D had low quality issues which lead to removal of false positive which were due to low quality errors in the read. But in case of sample C, it's raw call was almost similar to that of sample A, this might be due to removal of polyG and adapter contamination at FastP level. But, the stringent filtering lost true SNPs in almost all cases. 

Hence, to conclude, filtering is an important part of this pipelin whereas we have to be carful to use them. We can use filter in those situation where false positive are costly and the sample contains low-confident SNPs calls. Similarly, we can avoid using filter when our goal is to find each and every SNPs in the samples or the reads are high quality ones. Hence, the filtering should be used according to our goal of the experiment or research and the nature of reads. 

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

FALSE NEGATIVE 1
Details:
* Sample: A
* Chromosome: NC_001136.10
* Location: 534,644

<img width="1081" height="826" alt="False Negative Sample A" src="https://github.com/user-attachments/assets/902ce6cd-7a0c-4412-bbf9-80561c4228f7" />

Location:
<img width="696" height="31" alt="false negative from Sample A location" src="https://github.com/user-attachments/assets/27822327-0083-46e6-9d27-982c166403cc" />

Cause of FN: In this case, only 7 reads show the alternate allele out of 19 reads which is less than 50%. This may be the reason that the pipeline could not detect it and showed as having no SNPs. 

FALSE NEGATIVE 2:
* Sample: D
* Chromosome: NC_001133.9
* Location:160,949

<img width="1462" height="768" alt="Sample D false negative " src="https://github.com/user-attachments/assets/63f73376-7f4b-494e-8ea6-8940b90376cb" />

Location:
<img width="693" height="82" alt="False Negative location sample D" src="https://github.com/user-attachments/assets/05afc4a9-d6e4-4ff8-8730-da91e6d111f4" />

Cause of FN: The cause of this False Negative is lack of alternate allelle in the reads from sample D. All the reads shown in the picture have G at that location, and none of them have A (which is alternate allele). Hence, the pipeline was unable to call SNP in this location. But, if we see in Sample C row, 3 of the reads have alternate alllele. 

FALSE POSITIVE 1: 
* Sample: B
* Chromosome: NC_001143.9
* Location: 407,802

<img width="1470" height="775" alt="false positve sample B" src="https://github.com/user-attachments/assets/7dc8ee5b-1ef1-4fe3-9a65-1b559faa400d" />

Location:
<img width="429" height="29" alt="fasle positive sample B location" src="https://github.com/user-attachments/assets/078bdc6e-1291-49aa-b985-6dbc7993b02f" />

Cause of FP: This might be due to the low coverage of Sample B reads. There is only read in sample B row which is calling that false postive. But, in the same screentshot if we see the sample A, all reads match to the reference which is no SNPs in that position. In this position Sample B was called 0/1 with quality of 4.2 and depth of 1 which will be removed when we apply filter (either gentle or stringent).


FASLE POSITIVE 2:
* Sample: C
* Chromosome:NC_001140.6
* Location:213,873

<img width="1470" height="799" alt="false postive sample C" src="https://github.com/user-attachments/assets/1fedaeef-0b77-41b4-88a0-d9b79c0d6cc7" />

Location:
<img width="447" height="134" alt="fasle postive sample C location" src="https://github.com/user-attachments/assets/3717533c-8713-4de3-b503-ff6233ee242c" />

Cause of FP: This might be due to the random sequencing error. I extracted this false positve from raw vcf file data. Since, there was no filter to remove low quality SNPs in the vcf file, pipelin called it as a SNP which when compared to truth set data is a false positive. This SNP have quality of only 4.6 and depth of 1, which means it would be discarded by both gentle and stringent filtering.

## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used: Claude Opus 5 (Anthropic) — top-tier model of the Claude lineup, optimized for long multi-step coding, research, and professional/scientific work

Date generated: 16 September 2026, 06:44 PM UTC (18:44 UTC) 

Exact prompt: Write a complete short-read Single Nucleotide Polymorphism (SNP) calling pipeline for a haploid fungal genome, starting from paired FASTQ file and ending at a filtered Variant Call Format (VCF). Give me detailed information regarding model used for the generation of code, also exact prompt that I am giving you and the date and time. Give the final file in .md format.

Minimum one paragraph each.

> Three things it got right.

* In the AI pipeline, the reads were checked for quality, polyG, adapter contamination, and quality score using FastP which we also did in this lab. 
* Another point it got right was using bwa-mem2 for alignemnt of reads with reference which was similar to our pipeline. 
* After the mapping, it also used samstools to check the quality of mapping using stats, flagstat and coverage. 

One of the most important things that I liked apart from the tools was it's organization of the reads, results and directories.

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

* I would like to learn more about the steps that it suggested to do after Fastp as Kraken2/Fast screen to do the screening of conatamination. I am interested to learn how to remove conatmination if there are any without removing our reads which are really important.

* Another step that i didnot understand was using gatk for duplicate marking after alignment to reference genome using bwa-mem2. I am interested to learn what are the duplicated in alignment and what would happen if we don't remove them? Also, how these tool removes them.

* Most important thing that I want to learn is difference between using gatk and bcftools mpileup fro the purpose of variant calling. In th AI version, it used gatk for variant callling along with few other steps before reaching to bcf filters which we also performed. 

> How specifically would you assess the results of this pipeline for accuracy?

To assess the results of this pipeline for accuracy, I will run the whole pipline as we did in this project separately. After getting the SNPs, I will used the truth set for calculating the False Positives (FP), False Neagatives (FN), precision, accuracy, F1 and recall. These stats would help me to assess if the AI version pipeline is better in calling the true SNPs or not. 


> What did the labs teach you that turned out to matter for evaluating the AI-generated code?

The work that we did in lab showed that read depth, quality, and filtering have great impact in SNP calling in different ways. For example, the bad quality of reads will lead to less or low confident SNP calls which may or maynot be able to get fixed by filtering as in sample B having low coverage and sample D having low quality reads. Also, in this lab what i learned is each step should be based on the what type of sample you have. As sample C had polyG issues, we had to include the polyG trimming option in FastP codes. This has significantly taught me that, each command or filter or tools that we use should be checked for options and appropriate option according the input should be chosen. Along with that, we need to decide the filtering technique based on our goal and sample nature. We shouldnot use all default values in all cases. 
Hence, this knowledge will help me to check what each tools are doing in AI pipeline. I can also check the threshold and techniques that AI is keeping in code which might be the generalized version. We may need specific requirement for different cases. So, i would check each tools and flags that AI pipeline is using and try to find out th optimum way for my samples. 

> What is the value of learning about a computational genomics task before using AI for it — or is there none?

So, when i learned about each steps, I was much confident about my codes as compared to AI generated codes. AI generated codes always feel like more complicated ones, and I wont be too confident. When you learn about each steps beforehand, we can assess if AI generated codes are actually doing the steps according to out sample type and condition rather than just generalizing the things. Similarly, doing the each steps separately like in this lab would help to find the mistakes after each steps as we do multiQC in almost all steps or we check that stats. This was missing in the AI's version which was prepared to run at once. Hence, doing each steps turn by turn, I would be able to things much faster and in efficient way. 