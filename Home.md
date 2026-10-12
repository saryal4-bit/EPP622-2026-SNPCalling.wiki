# Lab Notebook Wiki — Template

**Instructions:** Copy each the template to your own github wiki. You are welcome to break into multiple pages if that makes it easier for you, just keep all the sections.

**Every command must be copy-pasteable and complete.** Not `ran fastp on the samples`. The actual command, with the actual arguments, in a formatted code block.

**Each command needs a comment.** What are you running and why? No need to be too long, but something like "Running FastQC to check the quality of the reads."

Your Name: - Somnath Aryal

Server: -

Repository URL: -

## Setup

Create directory and symbolically link provided files.

```bash
mkdir test2
cd test2
mkdir reads ref
cd reads
ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*fastq.gz /lustre/isaac24/proj/UTK0505/saryal4/test2/reads
ln -s /lustre/isaac24/proj/UTK0505/test2/ref/* /lustre/isaac24/proj/UTK0505/saryal4/test2/ref
```

## Step 1: Quality Control (FastQC + MultiQC)

### Commands

Comments 
Setting up directory and environment for FastQC
```
conda activate snps
mkdir 01_fastqc
cd 01_fastqc/
```
Runnning Loop to check the quality of reads using FastQC.
```
for file in ../reads/*fastq.gz
do
    fastqc -t 2  -o . $file
done
```

Using MultiQC to complile the FastQC results and using secure copy to send it to my computer.
```
multiqc -n multiqc_pretrimming . 

scp saryal4@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/saryal4/test2/01_fastqc/multiqc_pretrimming.html .

```

MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This gives the total reads, then the total bases, then the average read length for each file.

../reads/Sample_A_R1.fastq.gz  804650  120697500  150.0
../reads/Sample_A_R2.fastq.gz  804650  120697500  150.0
../reads/Sample_B_R1.fastq.gz  160930  24139500   150.0
../reads/Sample_B_R2.fastq.gz  160930  24139500   150.0
../reads/Sample_C_R1.fastq.gz  804650  120697500  150.0
../reads/Sample_C_R2.fastq.gz  804650  120697500  150.0
../reads/Sample_D_R1.fastq.gz  804650  120697500  150.0
../reads/Sample_D_R2.fastq.gz  804650  120697500  150.0

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/saryal4/test2/01_fastqc/multiqc_pretrimming.html`

One sample has adapter and polyG issues, one sample has low quality, one sample has low coverage, and one is problem free. Label each sample below with its quality issues.
For each sample, report R1 + R2.

| Sample | Total reads | Total bases | Quality issues? |
| --- | --- | --- | --- |
| A | \- 1609300| \- 241395000 | \- Problem Free|
| B | \- 321860| \- 48279000 | \- Low Coverage|
| C | \- 1609300| \- 241395000| \- Adapter and PolyG issues|
| D | \- 1609300| \- 241395000| \- Low Quality |

## Step 2: Read Trimming and Filtering (fastp)

WARNING: Because these reads are simulated, fastp fails to identify that they need poly-G tail trimming. Turn that on with a flag.

ADVICE: Its easier to compare the reads pre and post trimming if you run multiqc on the results of fastqc of the trimmed files (and do not use the .json files from fastp).

### Commands

Comments 
Making directories
```
mkdir 02_fastp
cd 02_fastp/
ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*fastq.gz /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/
mkdir fastp_trimmed
```
For loop for FastP
```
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

```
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

MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This gives the total reads, then the total bases, then the average read length for each file.

Sample_A_R1.trimmed.fastq.gz  804650  120685966  150.0
Sample_A_R2.trimmed.fastq.gz  804650  120685945  150.0
Sample_B_R1.trimmed.fastq.gz  160930  24138101   150.0
Sample_B_R2.trimmed.fastq.gz  160930  24138092   150.0
Sample_C_R1.trimmed.fastq.gz  788629  99262858   125.9
Sample_C_R2.trimmed.fastq.gz  788629  99240549   125.8
Sample_D_R1.trimmed.fastq.gz  804650  120667096  150.0
Sample_D_R2.trimmed.fastq.gz  804650  120667024  150.0

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/multiqc_posttrimming.html`

For each sample, report R1 + R2.

| Sample | Reads before | Reads after | Mean length before | Mean length after |
| --- | --- | --- | --- | --- |
| A | \- 1609300| \-1609300 | \-150 | \-150 |
| B | \- 321860| \- 321860| \- 150| \- 150|
| C | \-1609300 | \- 1577258| \-150 | \- 125.85|
| D | \- 1609300| \- 1609300 \- 150| \- 150|

## Step 3: Alignment (bwa-mem2 + samtools)

### Commands

Making directories for bwamem2
```
mkdir 03_bwamem2
cd 03_bwamem2
```
Linking Reference and Trimmed files
```
ln -s /lustre/isaac24/proj/UTK0505/test2/ref/* .
ln -s /lustre/isaac24/proj/UTK0505/saryal4/test2/02_fastp/fastp_trimmed/*trimmed.fastq.gz .
```
Making bash file to run the bwamem2
```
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
```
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

```
multiqc -n multiqc_postmapping .
scp saryal4@login.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/saryal4/test2/03_bwamem2/multiqc_postmapping.html .

```


### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/saryal4/test2/03_bwamem2/multiqc_postmapping.html`

| Sample | % mapped | % properly paired | Mean depth |
| --- | --- | --- | --- |
| A | \- 100| \- 100| \- 20.0x|
| B | \- 100| \- 100| \- 4.0x|
| C | \- 100| \- 100| \- 16.4x|
| D | \- 100| \- 100| \- 19.1x|

## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

Comments 
Making Directories
```
mkdir 04_bcftools
cd 04_bcftools
```
Making one bam file for all four samples
```
ls ../03_bwamem2/*bam > bam_list.txt
```
Running the bcftools

```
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
```
bcftools stats  test2.raw.vcf.gz  > test2.raw.stats.txt
```

### Results

bcftools stats report path and name: `/lustre/isaac24/proj/UTK0505/saryal4/test2/04_bcftools/test2.raw.stats.txt`

## Step 5: Filtering (bcftools filter)

### Commands

I am going to try a gentle filtering and more stingent filtering. (WARNING: These are different filters than what we have seen in class.)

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
```
grep '^SN' test2.raw.stats.txt
grep '^SN' test2_gentle_filter.stats.txt
grep '^SN' test2_stringent_filter.stats.txt
```

### Results

bcftools stats report path and name for gentle filtering: `/lustre/isaac24/proj/UTK0505/saryal4/test2/04_bcftools/test2_gentle_filter.stats.txt`

bcftools stats report path and name for stringent filtering: `/lustre/isaac24/proj/UTK0505/saryal4/test2/04_bcftools/test2_stringent_filter.stats.txt`

| VCF | number of SNPs |
| --- | --- |
| raw | \- 4920|
| gentle | \- 4869|
| stringent | \- 4774|

## Step 6: Evaluation Against the Truth Set

### Commands

Link to the provided evaluate_snps_v4.py and truth_snps.vcf. Find the precision, recall and F1 for gently filtered and stringently filtered SNP sets.

Example of how to run evaluate_snps_v4.py:

```bash
python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf --calls <yourvcffile> \
    --all-samples --tag strict --outdir outdir
```

```
code
```

## Directory structure

From `this folder` that holds all my analysis, here is the directory structure (paste the output of: `tree .`):

```
#output of tree command:
```

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | raw | \- | \- | \- | \- | \- | \- |
| A | gentle | \- | \- | \- | \- | \- | \- |
| A | strict | \- | \- | \- | \- | \- | \- |
| B | raw | \- | \- | \- | \- | \- | \- |
| B | gentle | \- | \- | \- | \- | \- | \- |
| B | strict | \- | \- | \- | \- | \- | \- |
| C | raw | \- | \- | \- | \- | \- | \- |
| C | gentle | \- | \- | \- | \- | \- | \- |
| C | strict | \- | \- | \- | \- | \- | \- |
| D | raw | \- | \- | \- | \- | \- | \- |
| D | gentle | \- | \- | \- | \- | \- | \- |
| D | strict | \- | \- | \- | \- | \- | \- |

## Assignment Analysis - Questions to answer

Minimum one paragraph each.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives.

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used:

Date generated:

Exact prompt:

Minimum one paragraph each.

> Three things it got right.

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

> How specifically would you assess the results of this pipeline for accuracy?

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?

> What is the value of learning about a computational genomics task before using AI for it — or is there none?