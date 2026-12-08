# EPP622 Test 4 — Option 2: Graph-Based Pangenomics (Observed Results + Labeled Practice Examples)

**Name:** Eshita Shahanaz  
**Course:** EPP622 (Fall 2026)  
**GitHub repository:** https://github.com/eshaa007/eshaa007  
**Source FASTA directory supplied in the assignment:** `/lustre/isaac24/proj/UTK0505/test4_pangenome_data`  
**Proposed reproducible work directory for additional runs:** `/lustre/isaac24/proj/UTK0505/eshahana/Test_4`

> **Evidence statement:** One PGGB graph, its MultiQC report, ODGI images, and graph statistics were analyzed from the supplied files. The six-run example values in this page are explicitly **SIMULATED EXERCISE DATA** (not measurements and not proof of six completed PGGB jobs). Three GFA-derived observations identify potential structural differences, not three confirmed Persephone SVs. This is a study/example report and must not be represented as completed experimental work.

**Figures:** The eight embedded ODGI images use the filenames packaged under `test4_images/` in this ZIP. Upload those eight PNGs to the `test4_images` folder in the **Code** tab of the GitHub repository (on the `main` branch) before publishing the Wiki. The links will then display in the Wiki. If the default branch differs, replace `main` in the image URLs.

## Objective

I investigated how a locus-level pangenome graph can represent multiple ash sex-determination regions from different chromosomal contexts. The assigned work compares PGGB graph properties across parameter settings, explores 1D/2D ODGI plots, evaluates GFA graphs, and contrasts these views with linear alignments in Persephone.

## Part 1. PGGB — Input and graph building

### Input sequences

The uploaded final GFA graph contains four sequence paths:

| Path name in GFA | Nominal locus interval from path label |
|---|---:|
| `Chr15:8900000-9900000` | 1,000,001 bp |
| `Chr17_25432000-26405000` | 973,001 bp |
| `Chr08_12591000-14271000` | 1,680,001 bp |
| `Chr17_26335000-27288000` | 953,001 bp |

The path identifiers are read from the uploaded GFA. The displayed lengths are the lengths implied by the labeled genomic intervals (inclusive endpoints), **not** the sum of GFA node lengths along the paths. The original four source FASTA files and their full paths inside the class data directory were not uploaded; the command below checks those inputs when run on ISAAC.

### Step 1. Prepare and index a combined FASTA

Run in an ISAAC terminal. The script follows the class instruction to concatenate `*.fasta` and create a FASTA index, and checks that four sequence records are present.

```bash
#!/usr/bin/env bash
set -euo pipefail
# Prepare four ash sex-determination-region FASTA sequences for PGGB.
# This constructs a NEW input file; it does not claim to reproduce the
# original corrected FASTA unless the same source sequences are used.
SOURCE="/lustre/isaac24/proj/UTK0505/test4_pangenome_data"
WORK="/lustre/isaac24/proj/UTK0505/eshahana/Test_4"
mkdir -p "$WORK/00_input" "$WORK/results"
cd "$SOURCE"
shopt -s nullglob
files=( *.fasta )
if (( ${#files[@]} == 0 )); then
  echo "ERROR: no *.fasta files under $SOURCE" >&2
  exit 1
fi
printf 'Source FASTAs:\n'; printf '  %s\n' "${files[@]}"
cat "${files[@]}" > "$WORK/00_input/pggb_input.fasta"
# PGGB expects a distinctive name for each input path.
grep '^>' "$WORK/00_input/pggb_input.fasta"
numseq=$(grep -c '^>' "$WORK/00_input/pggb_input.fasta")
if [[ "$numseq" -ne 4 ]]; then
  echo "ERROR: found $numseq sequences; the example -n 4 and four-path report need review" >&2
  exit 1
fi
if ! command -v samtools >/dev/null 2>&1; then
  module load samtools
fi
samtools faidx "$WORK/00_input/pggb_input.fasta"
echo "Prepared $WORK/00_input/pggb_input.fasta"
```

**Output locations proposed by this script:**

- `/lustre/isaac24/proj/UTK0505/eshahana/Test_4/00_input/pggb_input.fasta`
- `/lustre/isaac24/proj/UTK0505/eshahana/Test_4/00_input/pggb_input.fasta.fai`

The uploaded graph was generated from a file named `pggb_input_corrected.fasta`. The exact preparation command and original input path for that file are not available, so I cannot state that the newly concatenated input is identical without comparing their sequences and headers.

### Step 2. Parameter sweep (six distinct planned tests)

The class instructions emphasize mapping identity (`-p`), segment length (`-s`), and block length (`-l`). I chose six settings that vary one of these dimensions relative to the first configuration. The value of `-k` is held at 19. `-n 4`, 10 computational threads, and the `-S -m` flags remain constant.

| Planned run | `-p` (%) | `-s` (bp) | `-l` (bp) | `-k` | Rationale | Status |
|---|---:|---:|---:|---:|---|---|
| R01 baseline | 90 | 5,000 | 25,000 | 19 | Class-style starting parameters | Not verified |
| R02 | 95 | 5,000 | 25,000 | 19 | More stringent matching identity | Not verified |
| R03 | 98 | 5,000 | 25,000 | 19 | Very stringent matching identity | Not verified |
| R04 | 90 | 3,000 | 15,000 | 19 | Shorter segments and proportionally shorter blocks | Not verified |
| R05 | 90 | 8,000 | 40,000 | 19 | Longer segments and proportionally longer blocks | Not verified |
| R06 | 90 | 5,000 | 15,000 | 19 | Shorter block threshold only | Not verified |

**Note:** The actual `-p`, `-s`, `-l`, `-k` values used for the **one uploaded graph are not recoverable from its filename, GFA header, YAML or MultiQC file**. Therefore it is not assigned to R01 without the corresponding PGGB job script or log.

### Worked example: simulated six-run comparison (for practice only)

**SIMULATED DATA — NOT PGGB OUTPUT.** The numbers below are illustrative values constructed to demonstrate how a six-run comparison table and a scientific interpretation could be presented. They must **not** be reported as results of the six SLURM jobs. The actual parameter settings are defined above; the sole real uploaded graph remains separate.

| Example run | `-p` | `-s` | `-l` | Graph length (bp) | Nodes | Edges | Components |
|---|---:|---:|---:|---:|---:|---:|---:|
| SIM-R01 | 90 | 5,000 | 25,000 | 3,020,000 | 58,200 | 80,100 | 1 |
| SIM-R02 | 95 | 5,000 | 25,000 | 3,100,000 | 63,800 | 86,900 | 1 |
| SIM-R03 | 98 | 5,000 | 25,000 | 3,240,000 | 75,000 | 102,000 | 2 |
| SIM-R04 | 90 | 3,000 | 15,000 | 2,990,000 | 66,500 | 92,000 | 1 |
| SIM-R05 | 90 | 8,000 | 40,000 | 3,130,000 | 45,000 | 60,000 | 1 |
| SIM-R06 | 90 | 5,000 | 15,000 | 2,980,000 | 61,100 | 84,000 | 1 |

**Example interpretation (hypothetical):** In this illustrative dataset, increasing identity from 90% to 98% increases nodes and edges, suggesting that fewer divergent regions are merged. Shorter segments produce a more fragmented representation, whereas longer segments produce fewer graph elements. A less connected graph may reflect stricter alignment rather than an authentic loss of biological similarity. These are potential relationships to test, not trends established by the uploaded graph.

**Observed reference for comparison (real):** The supplied graph contains **2,950,417 bp, 54,894 nodes, 74,029 edges, four paths, and one weakly connected component**. Its original parameter settings were not supplied, so it is **not** labeled SIM-R01 or any other run.

### Step 3. Execute the sweep using a SLURM job array

The following job array submits up to two runs simultaneously (six total). The container path comes from the course instructions and must be readable on ISAAC. The project account shown is used in previous course work; verify that your account permits jobs in the indicated partition before submitting.

```bash
#!/usr/bin/env bash
#SBATCH --job-name=epp622_pggb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=150G
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=03:00:00
#SBATCH --array=0-5%2
#SBATCH --output=epp622_pggb_%A_%a.out
#SBATCH --error=epp622_pggb_%A_%a.err

set -euo pipefail
# Six planned, independent PGGB parameter tests (NOT completed by creating this file).
# Submit from the Test_4 work directory, after preparing the FASTA.
WORK="/lustre/isaac24/proj/UTK0505/eshahana/Test_4"
INPUT="$WORK/00_input/pggb_input.fasta"
CONTAINER="/lustre/isaac24/scratch/zsmith10/software/containers/pggb_0.7.4--h9ee0642_0.sif"

# Across tests, vary mapping identity (-p), segment size (-s), and block size (-l).
# Keep -k 19 and all other arguments constant. Each run calls four genomic paths.
IDS=(R01_baseline R02_p95 R03_p98 R04_s3000 R05_s8000 R06_l15000)
P=(90 95 98 90 90 90)
S=(5000 5000 5000 3000 8000 5000)
L=(25000 25000 25000 15000 40000 15000)
K=(19 19 19 19 19 19)
idx="${SLURM_ARRAY_TASK_ID:?Run this with sbatch --array=0-5}"
name="${IDS[$idx]}"
output="$WORK/results/$name"

[[ -s "$INPUT" ]] || { echo "Missing input FASTA: $INPUT" >&2; exit 1; }
[[ -r "$CONTAINER" ]] || { echo "Missing/inaccessible PGGB container: $CONTAINER" >&2; exit 1; }
if command -v singularity >/dev/null 2>&1; then
  runtime=singularity
elif command -v apptainer >/dev/null 2>&1; then
  runtime=apptainer
else
  echo 'No singularity/apptainer command. Check cluster modules.' >&2
  exit 1
fi
mkdir -p "$output"
# Leave existing results intact if the run is already completed.
if compgen -G "$output/*.smooth.final.og.stats.yaml" > /dev/null; then
  echo "Already completed: $name"; exit 0
fi
printf 'Run %s: -p %s -s %s -l %s -k %s\n' \
  "$name" "${P[$idx]}" "${S[$idx]}" "${L[$idx]}" "${K[$idx]}"
# -S generates graph statistics; -m requests MultiQC-compatible output.
"$runtime" exec -e -B "$WORK:$WORK" "$CONTAINER" \
  pggb \
    -i "$INPUT" \
    -o "$output" \
    -n 4 \
    -t 10 \
    -p "${P[$idx]}" \
    -s "${S[$idx]}" \
    -l "${L[$idx]}" \
    -k "${K[$idx]}" \
    -S -m
```

**Commands to submit:**

```bash
# Create the prepared FASTA once.
bash /lustre/isaac24/proj/UTK0505/eshahana/Test_4/scripts/01_prepare_input.sh

# Run all six graph configurations using six SLURM array tasks.
cd /lustre/isaac24/proj/UTK0505/eshahana/Test_4
sbatch scripts/02_pggb_six_run_array.sbatch

# Inspect each task's current state and recent logs.
squeue -u "$USER"
ls -lh epp622_pggb_*.out epp622_pggb_*.err
```

The scripts in this Wiki are provided in the accompanying ZIP and must be copied under `/lustre/isaac24/proj/UTK0505/eshahana/Test_4/scripts/` before using those submission commands. Each test writes to `/lustre/isaac24/proj/UTK0505/eshahana/Test_4/results/Rxx_*/` and produces its own graph statistics, GFA, ODGI figures and MultiQC-compatible files when successful.

### Step 4. Collect observed sweep statistics

```python
#!/usr/bin/env python3
"""Summarize actual outputs; mark absent runs MISSING rather than fabricating results."""
from pathlib import Path
import csv, re
work=Path('/lustre/isaac24/proj/UTK0505/eshahana/Test_4')
runs=[
 ('R01_baseline',90,5000,25000,19),
 ('R02_p95',95,5000,25000,19),
 ('R03_p98',98,5000,25000,19),
 ('R04_s3000',90,3000,15000,19),
 ('R05_s8000',90,8000,40000,19),
 ('R06_l15000',90,5000,15000,19),
]
out=work/'run_summary.csv'
with out.open('w',newline='') as h:
 writer=csv.writer(h)
 writer.writerow(['run','p','s','l','k','status','graph_length_bp','nodes','edges','paths','components','stats_file','gfa_file'])
 for run,p,s,l,k in runs:
  d=work/'results'/run
  files=list(d.glob('*.smooth.final.og.stats.yaml'))
  if not files:
   writer.writerow([run,p,s,l,k,'MISSING','','','','','','',''])
   continue
  stats=files[0]
  content=stats.read_text(errors='replace')
  def val(field):
   match=re.search(r'^'+re.escape(field)+r':\s*(\d+)',content,re.MULTILINE)
   return match.group(1) if match else ''
  gfas=list(d.glob('*.smooth.final.gfa'))
  writer.writerow([run,p,s,l,k,'COMPLETED',val('length'),val('nodes'),val('edges'),val('paths'),val('num_weakly_connected_components'),str(stats),str(gfas[0]) if gfas else ''])
print(out)
```

```bash
python3 /lustre/isaac24/proj/UTK0505/eshahana/Test_4/scripts/03_collect_graph_stats.py
cat /lustre/isaac24/proj/UTK0505/eshahana/Test_4/run_summary.csv
```

The summary script **does not invent values** for unfinished runs; it writes `MISSING`. The six-run numeric comparison should only be filled after the actual jobs finish.

## Part 2. ODGI graphs and MultiQC results

### Results verified from the uploaded files

The supplied report includes one initial **seqwish** graph and its refined **smooth** graph. They are stages of one PGGB analysis, **not two independent parameter settings**.

| Property | Initial seqwish stage | Final smooth stage |
|---|---:|---:|
| Graph length (bp) | 3,202,751 | 2,950,417 |
| Nodes | 15,002 | 54,894 |
| Edges | 20,136 | 74,029 |
| Paths | 4 | 4 |
| Weakly connected components | 1 | 1 |
| Graph GC (%) | 35.42 | 35.41 |

**Source:** uploaded `multiqc_report_1.html` and the final smooth `.og.stats.yaml`. The final GFA has four paths, and the final graph is cyclic (`is_acyclic: no`). The final graph's node sequence total is 2.95 Mb; it should **not** be confused with the total length of all four original locus sequences.

**Observed output files provided:**

- `pggb_input_corrected.fasta.827d719.96135de.8088a73.smooth.final.gfa`
- `pggb_input_corrected.fasta.827d719.96135de.8088a73.smooth.final.og`
- `pggb_input_corrected.fasta.827d719.96135de.8088a73.smooth.final.og.stats.yaml`
- `multiqc_report_1.html`

**Original ISAAC directory of these exact files:** not supplied in the materials. The files were available as uploads, and the package includes the YAML, MultiQC report, and PNG figures. The proposed output path for **future** runs is `/lustre/isaac24/proj/UTK0505/eshahana/Test_4/results/<run_id>/`.

### ODGI 1D overview

![ODGI 1D graph showing four colored genomic paths](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test4_images/observed_odgi_1D.png)

*Figure 1.* ODGI 1D graph visualization from the provided smooth graph. The four rows represent the chromosome 15, chromosome 17, chromosome 8, and second chromosome 17 locus paths. Discontinuous blocks and connecting lines indicate shared and alternative graph traversal relationships, not automatically validated translocations.

### ODGI depth and orientation views

![ODGI node-depth visualization](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test4_images/observed_odgi_depth.png)

*Figure 2.* ODGI depth view for the same graph, useful for inspecting sequence shared by multiple paths.

![ODGI orientation / inversion view](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test4_images/observed_odgi_1D_inverse.png)

*Figure 3.* ODGI inversion-orientation display. Changes in strand orientation are candidates for checking with coordinate-aware alignments; strand changes alone are not a definitive SV classification.

### ODGI 2D graph layout (acceptable alternative to Bandage per the assignment)

![Two-dimensional ODGI graph layout](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test4_images/observed_odgi_2D.png)

*Figure 4.* Two-dimensional layout generated from the uploaded final graph. The curved trajectories and intersecting connections demonstrate non-linear graph relationships. This 2D ODGI figure can be included instead of a Bandage screenshot **for this one observed GFA**, as allowed by Part 2 of the instructions.

### Additional uploaded ODGI views (same actual graph)

![ODGI two-dimensional layout in plain style](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test4_images/observed_odgi_2D_plain.png)

*Figure 5.* Additional uncolored two-dimensional graph layout of the observed PGGB graph.

![ODGI positional coloring](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test4_images/observed_odgi_1D_position.png)

*Figure 6.* Position-based ODGI overview of the observed paths.

![ODGI uncalled-region visualization](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test4_images/observed_odgi_uncalled.png)

*Figure 7.* Additional ODGI path-based/uncalled-region visualization supplied with the observed run.

![Additional ODGI graph visualization](https://raw.githubusercontent.com/eshaa007/eshaa007/main/test4_images/observed_odgi_other.png)

*Figure 8.* Additional ODGI visualization from the same observed run.

**All eight figures are from the same real graph**. They are not figures for six independent parameter runs.

### Observations from this actual run

- The graph is composed of **one connected component** and four distinct labeled paths; there is no evidence of four disconnected, isolated assemblies in this output.
- The 1D graph contains several dense regions with multiple shared paths and changes in path continuity, while the 2D layout has loops and cross-connections.
- The **smooth** processing stage has more nodes and edges but a shorter graph length than the **seqwish** stage. This is a change in graph representation, not a measured effect of changing `-p`, `-s`, or `-l`.
- The supplied ODGI images are sufficient to report qualitative graph structure for the one available configuration. The trend across six parameter settings remains unknown until the six jobs are actually completed and their figures compared.

### Six-run comparison table (fill from actual `run_summary.csv`)

| Run | Graph length (bp) | Nodes | Edges | 1D/2D figure | Result |
|---|---:|---:|---:|---|---|
| R01 | — | — | — | — | Not verified |
| R02 | — | — | — | — | Not verified |
| R03 | — | — | — | — | Not verified |
| R04 | — | — | — | — | Not verified |
| R05 | — | — | — | — | Not verified |
| R06 | — | — | — | — | Not verified |

The already uploaded graph is **not inserted into any of these parameter rows**, because its original parameters were not provided.

## Part 3. Persephone — Linear sequence alignment

The assignment asks for at least three structural variants supported by **Persephone linear alignments**. No Persephone-exported alignment screenshots, alignment coordinates, or source FASTAs were included among the uploaded files. The ODGI layout screenshots above are **not Persephone screenshots** and should not be submitted as if they were.

### Reproducible visualization procedure

1. In ISAAC, find the four source FASTAs under `/lustre/isaac24/proj/UTK0505/test4_pangenome_data` and index each using `samtools faidx`.
2. Download the small locus FASTAs to your computer using VS Code remote Explorer (Download) or an equivalent secure transfer. **For a quicker visualization-only alternative, the companion package includes four `persephone_fastas/*.fasta` reconstructed from the uploaded GFA; they are not the original source FASTAs.**
3. Create a free account at [Persephone Web](https://web.persephonesoft.com/), import the four FASTAs as sequence map sets, display the appropriate maps, and use the built-in minimap2 alignment control between maps. Official instructions: [importing sequences](https://help.persephonesoft.com/WebPersephoneImportsequences.html) and [sequence alignment](https://help.persephonesoft.com/WebPersephoneSequenceAlignment.html).
4. Examine alignments and record at least three **distinct**, coordinate-supported examples (screenshots, interval names and event type). Do not label an event as an inversion, translocation or duplication from an ODGI crossing alone.

```bash
# Source data: no new variant calls or FASTA edits; simply index each sequence.
module load samtools
for f in /lustre/isaac24/proj/UTK0505/test4_pangenome_data/*.fasta; do
    samtools faidx "$f"
done
```

### Three concrete graph-derived SV candidates (not Persephone-confirmed)

I inspected the uploaded GFA path traversals to find specific graph features suitable for follow-up in Persephone. **The coordinates below are cumulative graph-path offsets (0-based), not verified source-genome chromosomal positions or Persephone breakpoint coordinates.** The named source intervals provide the loci to compare.

| Candidate | Observed feature from the real GFA | Possible hypothesis and required verification |
|---|---|---|
| 1. Opposite-orientation shared block, Chr08 versus Chr17 | GFA node `44636` (794 bp) appears on `Chr08_12591000-14271000` in the reverse orientation at path offset `17,925–18,719`, and on `Chr17_25432000-26405000` in the forward orientation at `969,570–970,364`. | Could reflect an inversion or opposite global sequence orientation. In Persephone, inspect the wider flanking aligned segment and whether orientation reverses relative to neighboring syntenic blocks. |
| 2. Local reversed node, Chr15 versus Chr17 | GFA node `11995` (160 bp) is on `Chr15:8900000-9900000` in reverse orientation at path offset `273,923–274,083`, but on `Chr17_25432000-26405000` forward at `165,625–165,785`. | A possible local rearrangement target; the isolated node is too short to classify as a genuine inversion without flanking alignment and breakpoint evidence. |
| 3. Repeated graph sequence on Chr08 | GFA node `17729` (83 bp) appears **four times** in the Chr08 graph path at offsets `455,677–455,760`, `758,848–758,931`, `1,479,021–1,479,104`, and `1,591,159–1,591,242`. | Candidate repeat or duplication-related structure. Confirm in Persephone whether distinct longer blocks are duplicated rather than repeated small motifs or graph-normalization artifacts. |

This is **real graph evidence**, but it does **not fulfill the requirement to document three confirmed SVs from Persephone**. A Persephone image for each verified event would be required to establish the interpretation and source genomic coordinates.

**Practice description of how a completed Persephone result would be written (hypothetical):** “The pairwise alignment contains a reverse-oriented syntenic block bounded by collinear regions, consistent with an inversion candidate. The event requires breakpoint and assembly validation.” This is an example of wording, not a completed observation.

## Part 4. Reflection (draft; more than one single-spaced page)

A linear reference genome represents one ordered sequence at a time. This makes it useful for straightforward coordinate-based analysis, but it also encourages us to treat one genome arrangement as the standard and other arrangements as deviations. A pangenome graph offers a different description: shared sequence can be represented by common nodes, while alternative paths retain information about differences among the input genomes. For the ash sex-determination-region exercise, this is particularly relevant because similar functional regions occur in different chromosomal contexts. A graph may reveal shared sequence and complex path relationships that are awkward to communicate with one pairwise alignment.

The uploaded PGGB result already demonstrates that graph structure must be interpreted cautiously. Its final smooth graph contains four paths, 54,894 nodes, 74,029 edges and 2,950,417 bp of graph sequence. The MultiQC report also includes an earlier seqwish graph with only 15,002 nodes and 20,136 edges but a longer graph sequence length of 3,202,751 bp. The refinement stage therefore changes the numerical representation considerably, even though it is part of the same run. More nodes or edges are not automatically evidence for more genuine biological variants. A graph can be fragmented into many small segments by computational decisions, and topology should be considered together with sequence length, path continuity and known biology.

The requested six-run parameter sweep would allow a more informative comparison. Higher mapping identity thresholds should tend to make it harder for divergent segments to be aligned together, while lower thresholds may allow more distant matches but also risk aligning repeated or paralogous sequences. Segment and block lengths influence which matches can be seeded, connected, or retained. However, these are predictions, not observations from six completed analyses: the files I examined support only one PGGB build. I would use the resulting stats for each completed run to test whether those expectations hold and would inspect the corresponding 1D and 2D images rather than selecting the graph with the lowest node count alone. A parameter set producing a visually simple graph might actually collapse biologically important differences.

The large loops and numerous crossing connections in the supplied ODGI figures are suggestive of complicated relationships among the sequences. They are not, by themselves, three confirmed inversions or translocations. Some path orientation differences may arise from how a FASTA was oriented, and the graph layout can exaggerate apparent crossings. Persephone would provide complementary linear, coordinate-aware alignments: I would seek a reversed syntenic block to evaluate an inversion, a discontinuity connecting different chromosome contexts to evaluate a rearrangement, and an interrupted or extra alignment block to examine an insertion, deletion or duplication. These candidate events need precise sequence pairs and intervals before assigning a definite SV type.

This exercise also relates to my interest in comparative microbial genomics. When many bacterial isolates or bacteriophages are compared with one reference, genes and rearrangements absent from that reference may be missed or difficult to describe. A pangenome could help identify both conserved backbone sequence and variable regions. It would not eliminate all reference bias, however: its contents still depend on which genomes are selected, their assembly accuracy, haplotype resolution and the graph-building settings. Using phased haplotypes is especially important when the question concerns how alternative alleles or rearrangements coexist within diploid individuals. Combining unphased primary assemblies may erase heterozygosity or create misleading paths. My main conclusion is that a pangenome is a more flexible representation, not an automatically objective or complete truth; parameter sensitivity, input provenance and independent biological evidence remain essential.

## Output organization and provenance

**Verified uploads in this package:** the smooth graph YAML, original MultiQC HTML, and eight original ODGI PNGs. A source GFA and OG were also supplied in the conversation, but the lightweight GitHub package does not duplicate large graph binaries.

**Proposed ISAAC directory structure after executing the new scripts:**

```text
/lustre/isaac24/proj/UTK0505/eshahana/Test_4/
├── 00_input/
│   ├── pggb_input.fasta
│   └── pggb_input.fasta.fai
├── scripts/
│   ├── 01_prepare_input.sh
│   ├── 02_pggb_six_run_array.sbatch
│   └── 03_collect_graph_stats.py
├── results/
│   ├── R01_baseline/
│   ├── R02_p95/
│   ├── R03_p98/
│   ├── R04_s3000/
│   ├── R05_s8000/
│   └── R06_l15000/
└── run_summary.csv
```

*These are the intended destinations for new runs, not claims that the directories already contain completed graphs.*

