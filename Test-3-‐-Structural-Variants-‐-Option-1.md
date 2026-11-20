# EPP622 Test 3 — Option 1: Structural Variants

**Name:** Eshita Shahanaz  
**Server:** UTK ISAAC, project UTK0505  
**GitHub repository:** https://github.com/eshaa007/eshaa007/wiki/Test-3-%E2%80%90-Structural-Variants-%E2%80%90-Option-1  
**Test 3 directory:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3`  
**Class directory:** `/lustre/isaac24/proj/UTK0505/eshahana/module_3`

## Objective

I compared structural variants (SVs) called from CherBrave3 long reads after alignment to chromosome 9 alone and to the complete *AppSpring* reference genome. The test reused the trimmed reads from class; fastplong was not repeated. I evaluated BAM alignment statistics, called SVs with cuteSV, summarized the VCFs with bcftools, and compared chromosome 9 calls between the two reference strategies.

## Step 1. Input and reference verification

```bash
# Set directories and confirm the previously trimmed read file and the full reference.
BASE=/lustre/isaac24/proj/UTK0505/eshahana/Test_3
LAB=/lustre/isaac24/proj/UTK0505/eshahana/module_3
REF="$BASE/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta"
READS="$BASE/01_fastplong/CherBrave3.trimmed.fq.gz"
ls -lh "$READS" "$REF"
```

**Trimmed reads:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/01_fastplong/CherBrave3.trimmed.fq.gz`  
**Whole-genome reference:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta`

The uploaded class fastplong script created `CherBrave3.trimmed.fq.gz` with `--thread 10`. In accordance with Test 3 instructions, I reused the trimmed reads rather than running fastplong again.

## Step 2. Align CherBrave3 reads to the whole genome

I aligned the previously trimmed CherBrave3 reads to the complete *AppSpring* reference using minimap2 with the `map-hifi` preset. I sorted and indexed the BAM and generated mapping and coverage statistics with samtools. The following SLURM script documents the workflow with my project paths and output directory.

```bash
#!/bin/bash
#SBATCH --job-name=minimap2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=10:00:00
#SBATCH --mem=60G
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=eshahana@vols.utk.edu

# Stop if a command fails, including any command in the mapping pipeline.
set -euo pipefail

# Activate the environment containing minimap2 and samtools.
eval "$(conda shell.bash hook)"
conda activate svs

# Define the whole-genome reference and write BAM outputs to 02_minimap2.
BASE_DIR="/lustre/isaac24/proj/UTK0505/eshahana/Test_3"
REF="$BASE_DIR/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta"
OUT="$BASE_DIR/02_minimap2"
mkdir -p "$OUT"
cd "$OUT"

# Index the full reference FASTA for sequence retrieval and mapping.
samtools faidx "$REF"
minimap2 -d "$BASE_DIR/reference_genome/AppSpring_1.0.0_Hap1.Chr.mmi" "$REF"

# Map the previously trimmed reads, then sort, index, and summarize the BAM.
for FASTQ in "$BASE_DIR"/01_fastplong/*trimmed.fq.gz; do
    SAMPLE="${FASTQ##*/}"
    SAMPLE="${SAMPLE%.trimmed.fq.gz}"

    minimap2 -a -x map-hifi -t 7 "$REF" "$FASTQ" | \
      samtools sort -@ 7 -m 6G -O BAM -o "$OUT/${SAMPLE}.bam" -

    samtools index "$OUT/${SAMPLE}.bam"
    samtools stats "$OUT/${SAMPLE}.bam" > "$OUT/${SAMPLE}.stats.txt"
    samtools coverage "$OUT/${SAMPLE}.bam" > "$OUT/${SAMPLE}.coverage.txt"
done
```

**Test 3 BAM statistics:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/02_minimap2/CherBrave3.stats.txt`  
**Test 3 coverage:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/02_minimap2/CherBrave3.coverage.txt`  
**Class chromosome 9 BAM statistics:** `/lustre/isaac24/proj/UTK0505/eshahana/module_3/02_minimap2/CherBrave3.stats.txt`  
**Class coverage:** `/lustre/isaac24/proj/UTK0505/eshahana/module_3/02_minimap2/CherBrave3.coverage.txt`

### BAM validation and results

All three BAMs passed `samtools quickcheck`. The class `CherBrave3.bam` and `CherBrave3.Chr9_12Mb.bam` each contain **one @SQ reference entry**, `AppSpring_1.0.0_Hap1_Chr09` (length 96,476,405 bp). The Test 3 `CherBrave3.bam` contains **11 reference sequences**. The original class minimap2 script points to `AppSpring_Hap1_Chr9.fasta`, confirming the restricted-reference workflow. The class `run_cutesv.sh` also points to the same chromosome 9 reference.

| BAM statistic | Class: Chr9-only reference | Test 3: whole-genome reference |
|---|---:|---:|
| Total reads (excluding secondary/supplementary) | 2,172,689 | 2,172,689 |
| Mapped reads | 1,947,086 | 2,170,659 |
| Mapped (%) | **89.62%** | **99.91%** |
| Unmapped reads | 225,603 | 2,030 |
| samtools mismatch-based error rate | **12.35%** | **4.92%** |
| Average read length | 14,866 bp | 14,866 bp |
| Reference sequences in BAM header | 1 | 11 |

**Interpretation:** Mapping to the whole genome increased mapped reads from 89.62% to 99.91% and reduced the reported mismatch-based error rate from 12.35% to 4.92%. These are red flags for chromosome-restricted mapping: reads from elsewhere may be unmapped or placed in an incorrect similar region. The lower whole-genome error rate supports improved reference representation, although alignment statistics cannot prove that every read was placed correctly.

## Step 3. Call structural variants with cuteSV

I used cuteSV to call structural variants from the sorted whole-genome BAM. The insertion/deletion clustering arguments match those in my Test 3 `cutesv.sh`. This SLURM version explicitly writes the VCF and temporary files to `03_cutesv`.

```bash
#!/bin/bash
#SBATCH --job-name=cutesv
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=24:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=eshahana@vols.utk.edu

# Stop if a command fails.
set -euo pipefail

# Activate the environment containing cuteSV.
eval "$(conda shell.bash hook)"
conda activate svs

# Use the whole-genome reference and keep cuteSV results in 03_cutesv.
BASE_DIR="/lustre/isaac24/proj/UTK0505/eshahana/Test_3"
REF="$BASE_DIR/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta"
OUT="$BASE_DIR/03_cutesv"
mkdir -p "$OUT"
cd "$OUT"

# Call SVs from each whole-genome BAM, using a separate working directory.
for BAM in "$BASE_DIR"/02_minimap2/*.bam; do
    SAMPLE="${BAM##*/}"
    SAMPLE="${SAMPLE%.bam}"
    mkdir -p "$OUT/${SAMPLE}_workdir"

    cuteSV "$BAM" "$REF" "$OUT/${SAMPLE}.vcf" \
      "$OUT/${SAMPLE}_workdir" \
      --max_cluster_bias_INS 1000 \
      --diff_ratio_merging_INS 0.9 \
      --max_cluster_bias_DEL 1000 \
      --diff_ratio_merging_DEL 0.5 \
      --genotype \
      --threads 8
done
```

**Whole-genome SV VCF:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/03_cutesv/CherBrave3.vcf`  
**Class chromosome 9 SV VCF:** `/lustre/isaac24/proj/UTK0505/eshahana/module_3/03_cutesv/CherBrave3.vcf`

## Step 4. Generate VCF statistics with bcftools

I used `bcftools stats` to summarize the whole-genome cuteSV VCF. I also summarized the class chromosome 9 VCF and chromosome 9 records extracted from the whole-genome VCF to make the required comparison. The reference chromosome is named `AppSpring_1.0.0_Hap1_Chr09` in both call sets.

```bash
# Summarize the existing whole-genome SV VCF without modifying its calls.
BASE=/lustre/isaac24/proj/UTK0505/eshahana/Test_3
LAB=/lustre/isaac24/proj/UTK0505/eshahana/module_3
CMP="$BASE/04_comparison"
mkdir -p "$CMP"
bcftools stats "$BASE/03_cutesv/CherBrave3.vcf" > "$CMP/wholegenome.bcftools.stats.txt"

# Extract chromosome 9 VCF records from whole-genome SV calls.
bcftools view -t AppSpring_1.0.0_Hap1_Chr09 -Ov \
  -o "$CMP/CherBrave3.wholegenome.Chr09.vcf" \
  "$BASE/03_cutesv/CherBrave3.vcf"

# Summarize the two VCFs that will be compared on chromosome 9.
bcftools stats "$LAB/03_cutesv/CherBrave3.vcf" > "$CMP/chr09_class.bcftools.stats.txt"
bcftools stats "$CMP/CherBrave3.wholegenome.Chr09.vcf" > "$CMP/chr09_from_wholegenome.bcftools.stats.txt"
```

**Whole-genome VCF statistics file :** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/04_comparison/wholegenome.bcftools.stats.txt`  
**Class chromosome 9 VCF statistics:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/04_comparison/chr09_class.bcftools.stats.txt`  
**Chromosome 9 from whole-genome VCF statistics:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/04_comparison/chr09_from_wholegenome.bcftools.stats.txt`

The raw whole-genome cuteSV VCF contains **77,886 SV records** based on direct `bcftools view` counting. The three `bcftools stats` files are present on ISAAC; their full output paths are provided above.

## Step 5. Compare chromosome 9 structural-variant calls

I counted SV types directly from the original class cuteSV VCF and the chromosome 9 VCF extracted from the whole-genome analysis. The commands below count the original, unfiltered records using the `SVTYPE` annotation.

```bash
# Count structural-variant records by type in both chromosome 9 call sets.
BASE=/lustre/isaac24/proj/UTK0505/eshahana/Test_3
LAB=/lustre/isaac24/proj/UTK0505/eshahana/module_3
for vcf in \
  "$LAB/03_cutesv/CherBrave3.vcf" \
  "$BASE/04_comparison/CherBrave3.wholegenome.Chr09.vcf"; do
  echo "=== $vcf ==="
  bcftools view -H "$vcf" | wc -l
  bcftools query -f '%INFO/SVTYPE\n' "$vcf" | sort | uniq -c
done
```

**Comparison table path:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/04_comparison/chr9_sv_comparison.tsv`

| SV type | Class: chromosome 9 only | Chromosome 9 after whole-genome alignment |
|---|---:|---:|
| DEL | 15,608 | 3,392 |
| INS | 13,754 | 2,562 |
| DUP | 529 | 10 |
| INV | 204 | 21 |
| BND | 0 | 92 |
| **Total** | **30,095** | **6,077** |

**Interpretation:** Mapping against the complete reference resulted in **24,018 fewer chromosome 9 SV records**, a **79.81% reduction** relative to the chromosome 9-only workflow. The largest absolute reductions occurred in deletions and insertions. Reads from other chromosomes may have mapped to the restricted reference and contributed to additional calls. These are SV records, not individually validated variants. The 92 BND records are breakend calls, which are not directly comparable with a reference containing only chromosome 9. The class cuteSV script did not explicitly use Test 3's `--max_cluster_bias_DEL 1000` option, so differences in calling settings could also contribute.


### SURVIVOR Statistics: Structural Variant Size Distribution

I used SURVIVOR to summarize the structural variants (SVs) by size category and SV type. The tables below present the results for the chromosome 9-only analysis performed in class, the whole-genome analysis, and the chromosome 9 variants identified from whole-genome alignment.

#### 1. Chromosome 9: Class Analysis

**Statistics file:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/04_comparison/chr09_class.survivor.stats.txt`

| SV size | DEL | DUP | INV | INS | TRA | UNK |
|---|---:|---:|---:|---:|---:|---:|
| 0–50 bp | 3,892 | 0 | 3 | 3,836 | 0 | 0 |
| 50–100 bp | 3,110 | 0 | 4 | 3,030 | 0 | 0 |
| 100–1,000 bp | 5,529 | 104 | 57 | 4,115 | 0 | 0 |
| 1,000–10,000 bp | 2,411 | 338 | 73 | 2,712 | 0 | 0 |
| 10,000+ bp | 666 | 87 | 67 | 61 | 0 | 0 |
| **Total** | **15,608** | **529** | **204** | **13,754** | **0** | **0** |

**Total SVs: 30,095**

#### 2. Whole-Genome Analysis

**Statistics file:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/04_comparison/wholegenome.survivor.stats.txt`

| SV size | DEL | DUP | INV | INS | TRA | UNK |
|---|---:|---:|---:|---:|---:|---:|
| 0–50 bp | 14,827 | 0 | 0 | 12,820 | 2,335 | 0 |
| 50–100 bp | 9,141 | 0 | 0 | 8,124 | 0 | 0 |
| 100–1,000 bp | 9,531 | 3 | 103 | 8,421 | 0 | 0 |
| 1,000–10,000 bp | 5,832 | 62 | 96 | 3,871 | 0 | 0 |
| 10,000+ bp | 1,848 | 80 | 127 | 124 | 0 | 0 |
| **Total** | **41,179** | **145** | **326** | **33,360** | **2,335** | **0** |

**Total SVs summarized by SURVIVOR: 77,345**

The original whole-genome cuteSV VCF contains 77,886 records according to direct bcftools counting. The SURVIVOR summary reports 77,345, so these are presented as the totals reported by their respective tools rather than assumed to be identical.

#### 3. Chromosome 9: from Whole-Genome Analysis

**Statistics file:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_3/04_comparison/chr09_from_wholegenome.survivor.stats.txt`

| SV size | DEL | DUP | INV | INS | TRA | UNK |
|---|---:|---:|---:|---:|---:|---:|
| 0–50 bp | 1,217 | 0 | 0 | 996 | 92 | 0 |
| 50–100 bp | 706 | 0 | 0 | 614 | 0 | 0 |
| 100–1,000 bp | 792 | 0 | 5 | 633 | 0 | 0 |
| 1,000–10,000 bp | 512 | 4 | 7 | 307 | 0 | 0 |
| 10,000+ bp | 165 | 6 | 9 | 12 | 0 | 0 |
| **Total** | **3,392** | **10** | **21** | **2,562** | **92** | **0** |

**Total SVs: 6,077**

#### Summary

The chromosome 9-only analysis produced 30,095 SV records, compared with 6,077 chromosome 9 records identified after whole-genome alignment. Both analyses were dominated by deletions and insertions, although the chromosome 9-only analysis contained substantially more records across most size categories. The whole-genome analysis also identified translocation-related records that could not be assessed in the same way using a chromosome 9-only reference.

These results demonstrate that reference genome selection can substantially influence SV detection and interpretation.


## Step 6. Reflection

The chromosome 9-only alignment mapped 89.62% of CherBrave3 reads, compared with 99.91% after whole-genome alignment. Its mismatch-based error rate was also higher (12.35% versus 4.92%). Both measurements warn that a restricted reference may leave reads unmapped or incorrectly position reads originating elsewhere. The class analysis yielded 30,095 chromosome 9 SV calls, whereas whole-genome mapping yielded only 6,077 chromosome 9 records: 15,608 versus 3,392 deletions, 13,754 versus 2,562 insertions, 529 versus 10 duplications, and 204 versus 21 inversions. The whole-genome chromosome 9 subset also included 92 breakend records. This difference suggests that reference choice influences SV discovery, although the cuteSV deletion-clustering settings also differed and individual calls were not validated. A partial reference might be necessary when only one chromosome or a targeted region has been assembled. In that situation, misleading alignments could produce false biological conclusions, so I would carefully inspect mapping evidence and avoid overinterpreting unsupported SV calls.
