# Understanding GABRB1 Variation: Investigating Stress Response to White-Nose Syndrome in Little Brown Bats

## 1. Project overview

White-nose syndrome (WNS) is a fungal disease of hibernating bats caused by *Pseudogymnoascus destructans* (Pd). This project explores the **GABRB1** gene in the little brown bat (*Myotis lucifugus*) using computational genomic analysis.

The workflow compares a reference GABRB1 DNA sequence with an artificially simulated sequence, identifies nucleotide differences, verifies the reference interval against NCBI, and examines annotated genomic features overlapping the region. Optional modules can screen for Tc1/mariner sequence similarity and explore genotype–survival associations if suitable real bat-level data are supplied.

This is a hypothesis-generating project. It does not show that GABRB1 causes WNS resistance or that changing the gene would protect bats.

## 2. Why GABRB1?

GABRB1 encodes the beta-1 subunit of the GABA-A receptor, which participates in inhibitory neurotransmission in the nervous system. That makes the gene biologically interesting to investigate, but it is **not an established WNS-resistance gene**. WNS primarily affects the skin of hibernating bats, so any connection between GABRB1 variation and disease outcome would need independent evidence.

## 3. Research questions

- Do the reference and simulated-mutant FASTA sequences differ?
- At which sequence positions do differences occur?
- Where do those positions map in the NCBI reference interval?
- Do the differences overlap annotated genomic features?
- Do either sequences show similarity to a supplied Tc1/mariner reference library?
- If suitable observed bat data are available, is genotype associated with survival after accounting for WNS exposure and other variables?

## 4. Repository layout and actual input files

The project is organized as follows:

```text
bioe131_lab10_GABRB1_finalproject/
├── README.md
├── code/
│   └── GABRB1_analysis_revised.py
└── data/
    ├── healthy_GABRB1.fa
    ├── mutant_GABRB1_simulated.fa
    ├── GABRB1.gtf
    └── GABRB1.gff
```

### Required files for the main analysis

| File | Purpose |
|---|---|
| `data/healthy_GABRB1.fa` | Reference/healthy GABRB1 sequence used as the baseline |
| `data/mutant_GABRB1_simulated.fa` | Artificially altered sequence compared with the reference |
| `code/GABRB1_analysis_revised.py` | Python analysis workflow |

### Annotation files

| File | Purpose |
|---|---|
| `data/GABRB1.gtf` | GTF annotation records extracted from the source annotation file for the target scaffold and interval |
| `data/GABRB1.gff` | GFF annotation records extracted from the source annotation file for the target scaffold and interval |

The current Python script retrieves the GenBank reference record from NCBI and uses its GenBank feature annotations for the mutation-to-feature analysis. The local `GABRB1.gtf` and `GABRB1.gff` files are retained as accompanying annotation data; the current script does not parse those two files directly.

The original genome-wide files (`genomic.gbff`, `genomic.gff`, and `genomic.gtf`) are not required in this repository. They are very large and should not be uploaded for this focused gene-region project.

### How the gene-region annotation files were created

The GFF and GTF files were made in the VS Code integrated terminal (the same commands also work in macOS Terminal) by filtering the original genome-wide `genomic.gff` and `genomic.gtf` files for scaffold `NW_005871397.1` and the GABRB1 interval, 24,591–44,495. This used `awk` to select annotation rows overlapping that region; it extracted the relevant rows and did not convert GFF into GTF or vice versa.

The GBFF format is different: the Python workflow retrieves the GenBank (`.gbff`/GenBank-format) record for accession `NW_005871397.1` directly from NCBI and uses its feature annotations. The local GFF/GTF files were not converted into a GBFF file.

For reference, the terminal filtering command used for each source annotation file was:

```bash
awk -F '\t' 'BEGIN {OFS="\t"} /^#/ {print; next} $1=="NW_005871397.1" && $4<=44495 && $5>=24591 {print}' genomic.gtf > GABRB1.gtf

awk -F '\t' 'BEGIN {OFS="\t"} /^#/ {print; next} $1=="NW_005871397.1" && $4<=44495 && $5>=24591 {print}' genomic.gff > GABRB1.gff
```


## 5. How the analysis works

### Step 1: Read the FASTA files

Biopython reads one FASTA record from each input file. The script checks that the sequences contain DNA characters and have the same length. Equal lengths are required for this position-by-position substitution workflow; insertions and deletions require an alignment-based method.

### Step 2: Identify sequence differences

The script compares corresponding bases and records every substitution, including the position within the FASTA sequence and the reference and alternate bases.

### Step 3: Verify the NCBI reference

The script retrieves the nucleotide record for accession `NW_005871397.1` from NCBI and checks whether the healthy FASTA exactly matches the configured interval in either forward or reverse-complement orientation. It stops if the sequence does not match, rather than assigning potentially incorrect genomic coordinates.

The current configured interval is **24,591–44,495 (1-based, inclusive)**, corresponding to 19,905 bases. Confirm the accession, assembly, interval, and sequence provenance before interpreting results.

### Step 4: Map mutations and inspect annotations

After reference verification, the script maps each sequence difference to a genomic coordinate. It retrieves annotated GenBank feature segments overlapping the target interval and reports which features overlap each mutation. An overlap provides genomic context; it does not prove a functional effect.

### Step 5: Optional Tc1/mariner screening

If RepeatMasker and a curated `tc1_mariner_reference.fa` library are available, the script can screen both FASTA sequences. A similarity hit does not prove that an element is intact, active, or mobile. RepeatMasker is off unless enabled in the script settings.

### Step 6: Optional survival association analysis

If a real bat-level dataset named `bat_wns_survival_data.csv` is supplied, the script can fit an exploratory logistic regression. The CSV must contain:

- `survived` — 1 for survived, 0 for did not survive
- `GABRB1_genotype` — observed genotype category
- `WNS_exposed` — 1 for exposed, 0 for not exposed
- `age`
- `sex`
- `population`

Do not invent or simulate biological observations for this analysis. The script applies basic checks, including a minimum of 30 complete records, but that threshold does not establish that a study is adequately powered. An association is not evidence of causation.

## 6. Why use a simulated mutation?

The simulated sequence is a test input that allows the comparison workflow to be checked using a known artificial difference. It is not a naturally observed bat variant and must not be described as evidence of improved survival, disease resistance, or a potential treatment.

## 7. Software requirements

Python 3 is required. Install the main Python packages with:

```bash
python -m pip install biopython pandas statsmodels
```

An internet connection is needed because the script retrieves the GenBank record from NCBI. RepeatMasker is a separate optional program and is needed only for the repeat-screening module.

## 8. How to run the program

From the repository's top-level folder, run:

```bash
python code/GABRB1_analysis_revised.py
```

The script locates the repository's `data/` folder relative to its own location, so it does not depend on a personal computer's absolute folder path. Confirm the accession and interval in the settings near the top of the script before interpreting genomic coordinates.

## 9. Output files

The script writes its results into `data/`:

| Output | Contents |
|---|---|
| `GABRB1_mutation_report.tsv` | Detected substitutions and mapped genomic coordinates |
| `GABRB1_annotations.tsv` | GenBank feature segments overlapping the target interval |
| `GABRB1_mutation_feature_report.tsv` | Mutations joined to overlapping annotation features |
| `tc1_mariner_healthy/` and `tc1_mariner_mutant/` | Optional RepeatMasker output folders |
| `wns_survival_model_predictions.csv` | Optional model estimates for supplied observations |
| `wns_survival_model_summary.txt` | Optional logistic-regression summary and odds ratios |

## 10. Interpreting results responsibly

- A sequence difference is not automatically a disease-associated variant.
- A simulated substitution is not a naturally occurring mutation.
- An annotation overlap does not establish that a mutation changes gene function.
- A repeat-library match does not establish an active transposable element.
- A regression coefficient, odds ratio, or estimated probability is not proof of a causal effect or a guaranteed individual outcome.

## 11. Possible next research steps

- Confirm the reference assembly, accession, interval, and sequence orientation.
- Analyze naturally observed, quality-controlled variants from appropriate bat populations.
- Determine whether candidate variants affect coding sequence, splicing, expression, or protein function.
- Evaluate population structure, sample size, missing data, model assumptions, and confounding in any survival analysis.
- Seek independent replication and biological validation before making claims about WNS resistance.

## 12. Project statement

This project explores GABRB1 variation in the little brown bat (*Myotis lucifugus*) through computational sequence comparison and genomic annotation. It compares a reference sequence with a simulated mutant, verifies the reference interval against NCBI, identifies sequence differences, and examines their genomic context. Optional modules support repeat-sequence screening and exploratory analysis of real survival data. The goal is to demonstrate a reproducible computational workflow and generate research questions—not to claim that GABRB1 explains WNS resistance or that a simulated mutation is a cure.
