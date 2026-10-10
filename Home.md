# Lab Notebook Wiki — Test 2: SNP Calling and Evaluation

**Your Name:** Eshita Shahanaz  
**Server:** UTK ISAAC (SSH: `login.isaac.tennessee.edu`)  
**Repository URL:** https://github.com/eshaa007/eshaa007  
**Wiki URL:** https://github.com/eshaa007/eshaa007/wiki  
**Working directory:** `/lustre/isaac24/proj/UTK0505/eshahana/test2`

**Study:** Four paired-end simulated *Saccharomyces cerevisiae* datasets (Samples A–D) were examined for raw read quality, trimming effects, alignment quality, SNP calling, and agreement with a known SNP truth set. The methods below follow the uploaded `test2.sh`, and the data tables follow the uploaded MultiQC reports and evaluation summaries.

## Setup

The provided FASTQ reads, reference, and evaluation files were already organized as `reads/`, `ref/`, and `check/` within the working directory. The following complete commands establish the working folders and, if executed, make symbolic links to the input folders in `00_input_links/` without altering the originals. The analysis itself uses the original `reads/`, `ref/`, and `check/` paths.

```bash
# Enter the Test 2 project folder containing the supplied data.
cd /lustre/isaac24/proj/UTK0505/eshahana/test2
# Create folders for the analysis and a separate set of input links.
mkdir -p 00_input_links 01_fastqc/pretrim 02_fastp/trimmed 03_bwamem2 \
  04_variant_calling_bcftools 04.5_retain_snps 05_filtering_bcftools \
  06_evaluation 07_final_report_2
# Link each input folder to the existing provided files without moving them.
ln -sfn "$PWD/reads" 00_input_links/reads
ln -sfn "$PWD/ref" 00_input_links/ref
ln -sfn "$PWD/check" 00_input_links/check
# Confirm the inputs and reference genome are present.
ls -l reads/ ref/ check/
```

## Step 1: Quality Control (FastQC + MultiQC)

### Commands

```bash
# Work in the directory holding the original sequencing files.
cd /lustre/isaac24/proj/UTK0505/eshahana/test2
# Assess read quality for R1 and R2 files from all four samples.
fastqc -t 4 -o 01_fastqc/pretrim reads/*_R1.fastq.gz reads/*_R2.fastq.gz
# Combine the raw FastQC results into one report for comparison.
multiqc 01_fastqc/pretrim -n raw_multiqc_report.html -o 01_fastqc/
# Count reads, bases, and mean length in each original FASTQ file.
for f in reads/*.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n",r,b,b/r}'
done | column -t
```

### Results

**MultiQC report path and name:** `/lustre/isaac24/proj/UTK0505/eshahana/test2/01_fastqc/raw_multiqc_report.html` (name expected from `test2.sh`; confirm against the file on ISAAC).

Read counts and bases below are for **R1 + R2 combined**.

| Sample | Total reads | Total bases | Quality issues? |
| --- | ---: | ---: | --- |
| A | 1,609,300 | 241,395,000 | Problem-free / good-quality baseline |
| B | 321,860 | 48,279,000 | Low read quantity and low coverage |
| C | 1,609,300 | 241,395,000 | Adapter and poly-G contamination |
| D | 1,609,300 | 241,395,000 | Poor base-call quality |

**Interpretation:** Samples A, C, and D contained equal numbers of 150-bp reads, whereas Sample B had only one-fifth as many reads. The FastQC plots identified Sample C as the contamination-affected dataset and Sample D as the poor-quality dataset. Sample A provided the cleanest initial reads. Read quantity and base quality were evaluated separately because they can affect SNP detection in different ways.

## Step 2: Read Trimming and Filtering (fastp)

### Commands

```bash
# Enter the project directory and apply paired-read trimming to Samples A–D.
cd /lustre/isaac24/proj/UTK0505/eshahana/test2
for R1 in reads/*_R1.fastq.gz; do
  # Identify each sample and locate its paired R2 FASTQ file.
  SAMPLE=$(basename "$R1" _R1.fastq.gz)
  R2="reads/${SAMPLE}_R2.fastq.gz"
  # Remove detected adapters and explicitly trim poly-G tails in the simulated reads.
  fastp --in1 "$R1" --in2 "$R2" \
    --out1 "02_fastp/trimmed/${SAMPLE}_R1.trimmed.fastq.gz" \
    --out2 "02_fastp/trimmed/${SAMPLE}_R2.trimmed.fastq.gz" \
    --detect_adapter_for_pe --trim_poly_g --thread 4 \
    --json "02_fastp/trimmed/${SAMPLE}.fastp.json" \
    --html "02_fastp/trimmed/${SAMPLE}.fastp.html"
done
# Reassess the trimmed FASTQ files with FastQC (not a second trimming step).
fastqc -t 4 -o 02_fastp/ 02_fastp/trimmed/*.fastq.gz
# Summarize the post-trimming QC files in MultiQC.
multiqc 02_fastp/ -n trimmed_multiqc_report.html -o 02_fastp/
# Directly measure read totals, base totals, and exact read lengths after trimming.
for f in 02_fastp/trimmed/*.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n",r,b,b/r}'
done | column -t
```

### Results

**MultiQC report path and name:** `/lustre/isaac24/proj/UTK0505/eshahana/test2/02_fastp/trimmed_multiqc_report.html` (name expected from `test2.sh`; confirm against ISAAC).

| Sample | Reads before (R1+R2) | Reads after (R1+R2) | Mean length before | Mean length after |
| --- | ---: | ---: | ---: | ---: |
| A | 1,609,300 | 1,609,300 | 150 bp | ≈149.99 bp |
| B | 321,860 | 321,860 | 150 bp | ≈149.99 bp |
| C | 1,609,300 | 1,577,258 | 150 bp | ≈125.85 bp |
| D | 1,609,300 | 1,609,300 | 150 bp | ≈149.96 bp |

*Post-trimming mean lengths are estimates derived from retained-base and read totals in the uploaded fastp MultiQC data; they are not direct measurements from the trimmed FASTQs. The last command above provides exact means if the instructor requires them.*

Sample C retained **98.01% of reads** but only **82.23% of bases**, and approximately **38.58% of reads** underwent adapter trimming. The retained Q30-base proportions were A 90.66%, B 90.66%, C 91.03%, and D 16.59%.

**Interpretation:** The explicit `--trim_poly_g` option was used because the reads were simulated and automatic poly-G detection was unreliable. Sample C lost the largest proportion of bases, consistent with substantial adapter/poly-G trimming. Samples A and B remained almost unchanged. Sample D retained most reads but continued to show low base quality, demonstrating that adapter trimming did not correct its principal quality problem.

## Step 3: Alignment (bwa-mem2 + samtools)

### Commands

```bash
# Move into the alignment-output folder.
cd /lustre/isaac24/proj/UTK0505/eshahana/test2/03_bwamem2
# Ensure a failed alignment/sorting pipeline is reported by the shell.
set -o pipefail
for sample in Sample_{A..D}; do
  # Align each sample's trimmed paired reads, identifying reads by sample name.
  bwa-mem2 mem -t 4 \
    -R "@RG\tID:${sample}\tSM:${sample}\tPL:ILLUMINA" \
    ../ref/sacCer3.fa \
    ../02_fastp/trimmed/${sample}_R1.trimmed.fastq.gz \
    ../02_fastp/trimmed/${sample}_R2.trimmed.fastq.gz \
  | samtools sort -@ 4 -o ${sample}.sorted.bam -
  # Index each sorted BAM for genomic-position lookup in samtools and JBrowse.
  samtools index ${sample}.sorted.bam
  # Summarize mapping percentage and paired-read alignment.
  samtools flagstat ${sample}.sorted.bam > ${sample}.flagstat.txt
  # Record additional alignment and mismatch statistics.
  samtools stats ${sample}.sorted.bam > ${sample}.stats.txt
  # Record per-reference coverage and depth.
  samtools coverage ${sample}.sorted.bam > ${sample}.coverage.txt
done
# Combine the samtools alignment reports into a single MultiQC report.
multiqc . -n alignment_multiqc_report.html
```

### Results

**MultiQC report path and name:** `/lustre/isaac24/proj/UTK0505/eshahana/test2/03_bwamem2/alignment_multiqc_report.html` (name expected from `test2.sh`; confirm against ISAAC).

| Sample | % mapped | % properly paired | Mean depth |
| --- | ---: | ---: | ---: |
| A | 100.00 | 100.00 | 20.00× |
| B | 100.00 | 100.00 | 4.00× |
| C | 100.00 | 100.00 | 16.44× |
| D | 100.00 | 100.00 | 19.13× |

*Percentages are rounded. Depth values are the coverage summaries in the uploaded MultiQC report.*

**Interpretation:** Nearly all reads mapped in every sample, but depth differed substantially. Sample B averaged only 4× depth and covered approximately 98.08% of the reference, increasing the risk of missing one allele at heterozygous positions. Sample D had approximately 19.13× depth but an alignment error rate of 4.23%, much higher than the 0.22–0.23% observed for A–C. High mapping percentages therefore did not guarantee reliable genotype calls.

## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

```bash
# Enter the bcftools analysis folder.
cd /lustre/isaac24/proj/UTK0505/eshahana/test2/04_variant_calling_bcftools
# List the four newly sorted BAM files for joint variant calling.
ls ../03_bwamem2/*.sorted.bam > bam_list.txt
# Generate genotype evidence and call variable sites in the four samples.
# -q 5 limits read inclusion by mapping quality; -a retains allele/strand/depth fields.
bcftools mpileup -Ou -q 5 -b bam_list.txt -f ../ref/sacCer3.fa \
  -a AD,ADF,ADR,DP,SP | \
bcftools call -m -v -Oz -o test_2_data.raw.vcf.gz
# Index and summarize the raw jointly called VCF.
bcftools index test_2_data.raw.vcf.gz
bcftools stats test_2_data.raw.vcf.gz > test_2_data.raw.stats.txt
# Retain SNP records in a separately indexed VCF.
cd ../04.5_retain_snps
bcftools view -v snps -Oz -o test_2_data.raw_snps.vcf.gz \
  ../04_variant_calling_bcftools/test_2_data.raw.vcf.gz
# Index and summarize the retained SNP VCF.
bcftools index test_2_data.raw_snps.vcf.gz
bcftools stats test_2_data.raw_snps.vcf.gz > test_2_data.raw_snps.stats.txt
```

### Results

**bcftools stats report path and name:** `/lustre/isaac24/proj/UTK0505/eshahana/test2/04_variant_calling_bcftools/test_2_data.raw.stats.txt` (reported in `test2.sh`).  
**SNP-only statistics:** `/lustre/isaac24/proj/UTK0505/eshahana/test2/04.5_retain_snps/test_2_data.raw_snps.stats.txt` (reported in `test2.sh`).

Joint variant calling produced **4,920 SNP records**, no indel records, and a transition/transversion (Ts/Tv) ratio of approximately **2.02**. The SNP-only selection retained all 4,920 records.

**Interpretation:** `bcftools mpileup` used aligned reads to summarize genomic evidence, while `bcftools call -m -v` called variant positions. The `AD`, `ADF`, `ADR`, `DP`, and `SP` fields were retained for genotype and quality evaluation. Selecting SNPs did not change the record count because the initial calls already consisted of SNPs. Joint VCF record counts do not equal correctly detected SNPs within each sample.

## Step 5: Filtering (bcftools filter)

### Commands

The two thresholds below are the requirements from the professor's **Test 2 Wiki template**, and they match the expressions in `test2.sh`. Filtering operated on **sites in the joint VCF**, not directly on individual FASTQ reads.

- **Gentle:** retain QUAL ≥20 and INFO/DP ≥5.
- **Stringent:** retain QUAL ≥30, INFO/DP ≥10, and INFO/MQ ≥40 (the assignment specifies site-level root-mean-square mapping quality).

```bash
# Move to the filtering folder containing the output VCFs.
cd /lustre/isaac24/proj/UTK0505/eshahana/test2/05_filtering_bcftools
# Gentle filtering: exclude SNP sites below QUAL 20 or total site depth 5.
bcftools filter -i 'QUAL>=20 && INFO/DP>=5' -Oz \
  -o test_2.gentle_filtered.vcf.gz \
  ../04.5_retain_snps/test_2_data.raw_snps.vcf.gz
# Index and summarize gentle-filtered calls.
bcftools index test_2.gentle_filtered.vcf.gz
bcftools stats test_2.gentle_filtered.vcf.gz > test_2.gentle_filtered.stats.txt
# Stringent filtering: additionally require site MQ at least 40.
bcftools filter -i 'QUAL>=30 && INFO/DP>=10 && INFO/MQ>=40' -Oz \
  -o test_2.stringent_filtered.vcf.gz \
  ../04.5_retain_snps/test_2_data.raw_snps.vcf.gz
# Index and summarize stringent-filtered calls.
bcftools index test_2.stringent_filtered.vcf.gz
bcftools stats test_2.stringent_filtered.vcf.gz > test_2.stringent_filtered.stats.txt
```

### Results

**bcftools stats report path and name for gentle filtering:** `/lustre/isaac24/proj/UTK0505/eshahana/test2/05_filtering_bcftools/test_2.gentle_filtered.stats.txt`  
**bcftools stats report path and name for stringent filtering:** `/lustre/isaac24/proj/UTK0505/eshahana/test2/05_filtering_bcftools/test_2.stringent_filtered.stats.txt`

| VCF | Number of SNPs |
| --- | ---: |
| Raw | 4,920 |
| Gentle | 4,869 |
| Stringent | 4,774 |

**Interpretation:** The gentle filter excluded 51 SNP records, whereas the stringent filter excluded 146. The stringent set also required an MQ cutoff, so it retained fewer sites. Filtering increased precision for some samples but also removed true SNPs, reducing recall. `INFO/DP` represents depth across the jointly called site, so a site can pass even when Sample B has inadequate per-sample depth.

**MQ annotation note:** The VCF printed `MQ should be declared as Type=Float` and defined INFO/MQ as an *average* mapping-quality value of Integer type. The rubric requests *root-mean-square* mapping quality. The uploaded results show that `INFO/MQ>=40` was applied, but the annotation's precise definition has not been independently verified as RMS; this should be recorded as a limitation rather than assumed equivalent.

## Step 6: Evaluation Against the Truth Set

### Commands

The provided `evaluate_snps_v4.py` and `truth_snps.vcf` are in the `check/` directory:

- Script: `check/evaluate_snps_v4.py`
- Truth set: `check/truth_snps.vcf`

```bash
# Enter the evaluation folder and compare the raw SNP calls with the truth set.
cd /lustre/isaac24/proj/UTK0505/eshahana/test2/06_evaluation
python3 ../check/evaluate_snps_v4.py \
  --truth ../check/truth_snps.vcf \
  --calls ../04.5_retain_snps/test_2_data.raw_snps.vcf.gz \
  --all-samples --tag raw --outdir truth_v_raw
# Evaluate SNPs passing the gentle site-level filter.
python3 ../check/evaluate_snps_v4.py \
  --truth ../check/truth_snps.vcf \
  --calls ../05_filtering_bcftools/test_2.gentle_filtered.vcf.gz \
  --all-samples --tag gentle --outdir truth_v_gentle
# Evaluate SNPs passing the stringent site-level filter.
python3 ../check/evaluate_snps_v4.py \
  --truth ../check/truth_snps.vcf \
  --calls ../05_filtering_bcftools/test_2.stringent_filtered.vcf.gz \
  --all-samples --tag stringent --outdir truth_v_stringent
```

*The gentle and stringent evaluation commands are documented in `test2.sh`; the raw-evaluation command is included here to reproduce the `truth_v_raw` results shown in the terminal.*

## Directory structure

Main analysis folder: `/lustre/isaac24/proj/UTK0505/eshahana/test2`.

```bash
# From the project folder, print the actual directory structure for the assignment.
cd /lustre/isaac24/proj/UTK0505/eshahana/test2
# Record the complete tree and save it for copying into this Wiki section.
tree . > 07_final_report_2/directory_tree.txt
# Display the recorded tree in your terminal for copying.
cat 07_final_report_2/directory_tree.txt
```

```text
[INSERT ACTUAL OUTPUT OF tree . FROM ISAAC HERE — not included in the uploads]
```

### Results

Each sample was evaluated against **5,000 truth SNPs** (2,954 heterozygous and 2,046 homozygous genotypes). TP is a correctly detected SNP, FP is an incorrect SNP call, FN is a missed true SNP, precision is TP/(TP+FP), recall is TP/(TP+FN), and F1 summarizes precision and recall.

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | raw | 4875 | 0 | 125 | 1.0000 | 0.9750 | 0.9873 |
| A | gentle | 4864 | 0 | 136 | 1.0000 | 0.9728 | 0.9862 |
| A | strict | 4772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| B | raw | 4422 | 23 | 578 | 0.9948 | 0.8844 | 0.9364 |
| B | gentle | 4419 | 0 | 581 | 1.0000 | 0.8838 | 0.9383 |
| B | strict | 4347 | 0 | 653 | 1.0000 | 0.8694 | 0.9301 |
| C | raw | 4871 | 2 | 129 | 0.9996 | 0.9742 | 0.9867 |
| C | gentle | 4865 | 0 | 135 | 1.0000 | 0.9730 | 0.9863 |
| C | strict | 4772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| D | raw | 4859 | 15 | 141 | 0.9969 | 0.9718 | 0.9842 |
| D | gentle | 4851 | 1 | 149 | 0.9998 | 0.9702 | 0.9848 |
| D | strict | 4761 | 0 | 239 | 1.0000 | 0.9522 | 0.9755 |

**Evaluation summary paths:**

- `06_evaluation/truth_v_raw/summary_all_runs.tsv`
- `06_evaluation/truth_v_gentle/summary_all_runs.tsv`
- `06_evaluation/truth_v_stringent/summary_all_runs.tsv`

**Brief interpretation:** Sample B had the lowest recall and F1 under all three conditions. Gentle filtering slightly improved F1 for Samples B and D, but not A or C. Stringent filtering removed every reported FP while increasing FN counts for all samples. These results show that higher stringency improves precision but can reduce sensitivity to real variants.

## Assignment Analysis - Questions to answer

### How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

Sample A combined a large number of reads with good base quality and achieved the highest raw F1 score (0.9873). Sample B had only 321,860 reads, resulting in approximately 4× coverage and lower recall (0.8844), especially at heterozygous sites. Sample C began with adapter/poly-G contamination, but trimming removed unwanted bases and its raw recall remained high (0.9742). Sample D had many reads and approximately 19× coverage but poor base quality and a high alignment error rate (4.23%). Thus, read quantity affects whether each allele is sampled, while read quality affects confidence in the nucleotide observations.

### What are the relative merits and drawbacks of filtering? When is it good or bad?

Filtering is useful when low-quality variants contribute false positives, but excessive filtering can discard genuine SNPs. In Sample B, gentle filtering removed 23 false positives while losing only three true-positive calls, increasing F1 from 0.9364 to 0.9383. Sample D showed a similar, smaller gain. In contrast, stringent filtering eliminated all false positives but lowered recall and F1 in every sample, including the clean Sample A. Because the joint VCF filters sites across all four samples, stringent filtering may remove well-supported variants in one sample due to site-wide thresholds, making the choice a trade-off between precision and recall.

### Investigate two false negatives and two false positives in JBrowse

The four examples below were selected from `06_evaluation/truth_v_raw/` for Sample B. The viewer used the matching `sacCer3.fa` reference and `03_bwamem2/Sample_B.sorted.bam` alignment file. The observations describe the evidence visible in the screenshots and the genotypes/depths confirmed in the VCF; they do not claim a uniquely proven biological mechanism for each error.

**False positive 1 — Sample B; `NC_001136.10:139214` (T→A).** The caller reported genotype 0/1, QUAL 3.4, and depth 6. JBrowse showed two A mismatches among the aligned reads. This site was classified as a false positive by the truth-set comparison. Its low variant quality and limited depth suggest uncertain variant support, although the exact read-level cause cannot be confirmed from the screenshot alone.

![Sample B false positive at 139214](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test2_images/Sample_B_FP1_139214.png)

**False positive 2 — Sample B; `NC_001136.10:1072495` (A→T).** The caller reported genotype 0/1, QUAL 4.2, and depth 1. The JBrowse view showed a single T mismatch at the selected site. Such limited coverage makes the heterozygous call unreliable and provides a plausible explanation for the false-positive result. This screenshot supports a low-depth interpretation rather than a definite claim about base quality.

![Sample B false positive at 1072495](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test2_images/Sample_B_FP2_1072495.png)

**False negative 1 — Sample B; `NC_001133.9:8027` (truth A/G).** The truth-set genotype was heterozygous (0/1), whereas Sample B was called 0/0. The VCF reported DP=3 and AD=3,0, so the genotype evidence contained three reference-supporting bases and no alternate G support. The JBrowse view of the target region did not show an obvious alternate-base call. This pattern is consistent with allelic dropout from low sequencing depth.

![Sample B false negative at 8027](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test2_images/Sample_B_FN1_8027.png)

**False negative 2 — Sample B; `NC_001133.9:23715` (truth A/G).** The truth was 0/1 but Sample B was called 0/0 with DP=2 and AD=2,0. Neither contributing base supported alternate G, making the true heterozygote difficult to detect. The mismatch appearing farther right in the broader JBrowse image is at a different site and should not be attributed to position 23715. The low depth is consistent with allelic dropout and the false-negative result.

![Sample B false negative at 23715](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test2_images/Sample_B_FN2_23715.png)

## AI Analysis - Pipeline Audit

**Model used:** GPT-5.6 Sol  
**Date generated:** 2026-09-16  
**Exact prompt:** “Write me a complete short-read SNP calling pipeline for a haploid fungal genome, starting from paired FASTQ and ending at a filtered VCF.”  
**Original AI-generated output:** [`ESHITA_ai.md`](https://github.com/eshaa007/eshaa007/blob/main/ESHITA_ai.md) (this link will work after that file is uploaded to the GitHub repository).

### Three things it got right

The AI-generated pipeline included three appropriate components. First, it used fastp for read trimming, an appropriate tool for addressing adapters and low-quality sequence. Second, it included BWA-MEM2 alignment followed by sorting and indexing of BAM files, allowing reliable downstream access to alignments. Third, it selected SNPs and produced a compressed, indexed VCF for subsequent analysis. These steps were consistent with the overall task, although the exact parameters still needed to be checked against the dataset.

### Three things to understand or verify before using it

The AI pipeline assumed the fungus was haploid and used GATK `--sample-ploidy 1`, but the Test 2 truth set contains heterozygous 0/1 genotypes. I would need to confirm the appropriate genotype model before using it for this exercise. The fastp section omitted explicit `--trim_poly_g`, which was important for the simulated Sample C data. Finally, the GATK hard filters used QD, FS, SOR, MQRankSum, and other annotations that need to be generated and validated before applying their cutoffs. These are three reasons why the AI code cannot simply be run unchanged.

### How specifically would you assess the results of this pipeline for accuracy?

I would first evaluate raw and trimmed read-quality plots and check mapping rates, sequencing depth, and mismatch statistics after alignment. I would then compare the called genotypes against the 5,000-SNP truth set using the instructor's evaluator. For each sample, I would record true positives, false positives, false negatives, precision, recall, F1, and genotype concordance. Finally, I would examine selected disagreement sites in JBrowse. Because the AI proposed a different caller and haploid settings, I cannot assume its accuracy matches the bcftools results without independently running and testing that workflow.

### What did the labs teach you that mattered for evaluating AI-generated code?

The labs showed why understanding the input data matters before selecting a command. Sample C needed explicit poly-G trimming, Sample B demonstrated the effects of limited coverage, and Sample D demonstrated that high mapping rates do not guarantee good base quality. The exercise also clarified the difference between total site depth (`INFO/DP`) and per-sample genotype depth (`FORMAT/DP`). The MQ header warning further demonstrated that filter annotations must be checked rather than assumed to have the correct meaning or format.

### What is the value of understanding computational genomics before using AI?

AI can organize steps and suggest commands, but a pipeline must be evaluated using biological knowledge and measured results. Without an understanding of ploidy, coverage, genotype likelihoods, and quality annotations, it would be difficult to identify a plausible but inappropriate parameter. The comparison of gentle and stringent filters also showed that removing more calls can reduce true-SNP recovery. Learning the concepts first therefore makes AI more useful as a drafting tool while leaving important scientific decisions open to independent verification.

---

**Reproducibility note:** The Markdown report contains the relevant methods and results; large FASTQ, BAM, and VCF files remain on ISAAC. MultiQC HTML reports and TSV summaries are identified above. The three consolidated CSV files are optional working tables; their results are already represented in the Wiki and they are not separate template sections.

