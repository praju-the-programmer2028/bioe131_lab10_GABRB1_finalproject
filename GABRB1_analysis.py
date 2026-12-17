#!/usr/bin/env python3
"""
GABRB1 genomic comparison and exploratory White-nose syndrome (WNS) analysis.

This workflow compares a healthy/reference FASTA sequence with a simulated
mutant FASTA sequence, checks the sequence against a specified NCBI genomic
interval, annotates overlapping GenBank features, optionally screens for
Tc1/mariner similarity with RepeatMasker, and optionally models associations
between observed bat genotypes and survival.

Scientific scope:
- Sequence differences are observations about the supplied files.
- A simulated substitution is not a naturally occurring or validated variant.
- A repeat-library match is not proof of an active transposable element.
- Regression estimates associations in the supplied dataset; it does not
  establish that GABRB1 causes WNS resistance or that editing it would treat WNS.

Before interpreting genomic coordinates, verify ACCESSION, REGION_START,
REGION_END, and the sequence orientation below.
"""

# ============================================================
# PROJECT: GABRB1 GENOMIC AND FUNCTIONAL ANALYSIS
# ============================================================
#
# RESEARCH OBJECTIVES
# 1. Compare healthy/reference and simulated-mutant GABRB1 DNA sequences.
# 2. Detect and report nucleotide substitutions and their positions.
# 3. Verify the sequence against an NCBI reference interval before
#    assigning genomic coordinates or interpreting annotations.
# 4. Identify annotated genomic features overlapping the region/mutations.
# 5. Optionally screen both sequences for similarity to Tc1/mariner elements.
# 6. Explore genotype/WNS-exposure/survival associations if real bat-level
#    observations are available.
#
# BIOLOGICAL RATIONALE
# GABRB1 encodes the beta-1 subunit of the GABA-A receptor, which participates
# in inhibitory neurotransmission. This makes it a gene worth investigating
# as a biological hypothesis; it does NOT establish a known causal role in
# white-nose syndrome or prove that a GABRB1 variant changes disease outcome.
#
# IMPORTANT LIMITATIONS
# A simulated mutation does not establish disease resistance or a repair.
# A sequence match to a transposable-element library does not prove activity.
# Survival modeling requires suitable real observations and careful validation.
# ============================================================

# ------------------------------------------------------------
# SECTION 1: IMPORT LIBRARIES
# ------------------------------------------------------------

import csv
import math
import os
import shutil
import subprocess
import urllib.parse
import urllib.request
from io import StringIO
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
import statsmodels.formula.api as smf

# ------------------------------------------------------------
# SECTION 2: PROJECT SETTINGS — CHECK THESE BEFORE RUNNING
# ------------------------------------------------------------

# Folder containing the input FASTA files and the generated project outputs.
# This script is stored in the repository's code/ folder. The input FASTA
# files and generated analysis outputs are stored in the repository's data/ folder.
PROJECT_DIR = Path(__file__).resolve().parents[1] / "data"

# Input sequences: both files should contain one FASTA record for the same
# genomic interval and should use the same orientation.
HEALTHY_FASTA = PROJECT_DIR / "healthy_GABRB1.fa"
MUTANT_FASTA = PROJECT_DIR / "mutant_GABRB1_simulated.fa"

# Optional input files. The repeat library should contain curated
# Tc1/mariner reference sequences; the survival CSV should contain observed
# bat-level data, not simulated values.
TC1_LIBRARY = PROJECT_DIR / "tc1_mariner_reference.fa"
SURVIVAL_CSV = PROJECT_DIR / "bat_wns_survival_data.csv"

# NCBI nucleotide accession and user-supplied interval.
# Coordinates below are 1-based and inclusive.
ACCESSION = "NW_005871397.1"
REGION_START = 24591
REGION_END = 44495

# Set to True only if you want the optional RepeatMasker analysis to run.
RUN_REPEATMASKER = True

# NCBI requests should identify the tool and a contact email when available.
# Add your own email address here; do not use someone else's address.
NCBI_EMAIL = ""

# Output files are written into PROJECT_DIR.
ANNOTATION_TSV = PROJECT_DIR / "GABRB1_annotations.tsv"
MUTATION_TSV = PROJECT_DIR / "GABRB1_mutation_report.tsv"
MUTATION_FEATURE_TSV = PROJECT_DIR / "GABRB1_mutation_feature_report.tsv"
SURVIVAL_PREDICTIONS_CSV = PROJECT_DIR / "wns_survival_model_predictions.csv"
SURVIVAL_MODEL_TXT = PROJECT_DIR / "wns_survival_model_summary.txt"

EXPECTED_REGION_LENGTH = REGION_END - REGION_START + 1

# ------------------------------------------------------------
# SECTION 3: INPUT VALIDATION AND FASTA READING
# ------------------------------------------------------------

def read_single_fasta(file_path):
    """Read one FASTA record and return its record object and uppercase DNA."""
    if not file_path.is_file():
        raise FileNotFoundError(f"Required FASTA file not found: {file_path}")

    try:
        record = SeqIO.read(str(file_path), "fasta")
    except ValueError as exc:
        raise ValueError(
            f"{file_path} must contain exactly one FASTA record."
        ) from exc

    sequence = str(record.seq).upper()

    if not sequence:
        raise ValueError(f"The FASTA sequence is empty: {file_path}")

    invalid = sorted(set(sequence) - set("ACGTN"))
    if invalid:
        raise ValueError(
            f"{file_path} contains unsupported symbols: {invalid}. "
            "This workflow expects DNA bases A, C, G, T, or N."
        )

    return record, sequence


def validate_settings():
    """Check coordinate settings before downloading or interpreting data."""
    if REGION_START < 1 or REGION_END < REGION_START:
        raise ValueError("Check REGION_START and REGION_END.")
    if not ACCESSION:
        raise ValueError("Set the NCBI accession before running the analysis.")


# ------------------------------------------------------------
# SECTION 4: COMPARE HEALTHY AND SIMULATED-MUTANT SEQUENCES
# ------------------------------------------------------------

def compare_sequences(healthy, mutant):
    """
    Report every differing base.

    The returned sequence positions are 1-based. Genomic coordinates are
    assigned later, only after the reference sequence and orientation match.
    """
    if len(healthy) != len(mutant):
        raise ValueError(
            "The FASTA sequences have different lengths. This version of "
            "the workflow is designed for substitutions, not insertions "
            "or deletions, because indels change downstream coordinates."
        )

    rows = []
    for zero_based_index, (ref_base, alt_base) in enumerate(zip(healthy, mutant)):
        if ref_base != alt_base:
            rows.append({
                "sequence_position": zero_based_index + 1,
                "reference_base": ref_base,
                "alternate_base": alt_base,
                "mutation": f"{ref_base}>{alt_base}",
            })
    return rows


# ------------------------------------------------------------
# SECTION 5: DOWNLOAD AND VERIFY THE NCBI REFERENCE
# ------------------------------------------------------------

def fetch_genbank_record(accession):
    """Retrieve the requested nucleotide record and its GenBank annotations."""
    params = {
        "db": "nuccore",
        "id": accession,
        "rettype": "gb",
        "retmode": "text",
        "tool": "GABRB1_WNS_research_project",
    }
    if NCBI_EMAIL.strip():
        params["email"] = NCBI_EMAIL.strip()

    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
        + urllib.parse.urlencode(params)
    )
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "GABRB1-WNS-research-project/1.0"}
    )

    print("\nRetrieving GenBank record from NCBI...")
    with urllib.request.urlopen(request, timeout=60) as response:
        genbank_text = response.read().decode("utf-8")

    record = SeqIO.read(StringIO(genbank_text), "genbank")
    if record.id != accession:
        raise ValueError(
            f"NCBI returned {record.id}, but the requested accession was "
            f"{accession}."
        )
    return record


def verify_reference_orientation(healthy, reference_record):
    """
    Confirm that the FASTA is exactly the stated reference interval.

    Returns 'forward' or 'reverse'. If neither orientation matches exactly,
    coordinate-based annotation stops rather than assigning unreliable
    genomic positions.
    """
    if len(reference_record.seq) < REGION_END:
        raise ValueError(
            "The NCBI record is shorter than REGION_END. Check the accession "
            "and interval coordinates."
        )

    # Python slicing is zero-based and excludes the end, so these bounds
    # retrieve the 1-based inclusive interval REGION_START..REGION_END.
    reference_interval = str(
        reference_record.seq[REGION_START - 1:REGION_END]
    ).upper()

    if len(reference_interval) != EXPECTED_REGION_LENGTH:
        raise ValueError("The extracted NCBI interval has an unexpected length.")

    if len(healthy) != EXPECTED_REGION_LENGTH:
        raise ValueError(
            f"Healthy FASTA length is {len(healthy)}, but the specified "
            f"reference interval should contain {EXPECTED_REGION_LENGTH} bases."
        )

    if healthy == reference_interval:
        return "forward"

    reverse_interval = str(Seq(reference_interval).reverse_complement()).upper()
    if healthy == reverse_interval:
        return "reverse"

    raise ValueError(
        "The healthy FASTA does not exactly match the specified NCBI interval "
        "in either orientation. Do not interpret genomic coordinates yet. "
        "Verify the accession, interval, assembly, FASTA source, and whether "
        "the FASTA contains only this interval."
    )


def add_genomic_coordinates(mutation_rows, orientation):
    """Map 1-based FASTA positions to 1-based genomic coordinates."""
    for row in mutation_rows:
        sequence_position = row["sequence_position"]
        zero_based_index = sequence_position - 1

        if orientation == "forward":
            genomic_position = REGION_START + zero_based_index
        else:
            # In a reverse-complement FASTA, the first base maps to REGION_END.
            genomic_position = REGION_END - zero_based_index

        row["genomic_position"] = genomic_position
        row["reference_orientation"] = orientation
    return mutation_rows


# ------------------------------------------------------------
# SECTION 6: EXTRACT GENBANK FEATURES OVERLAPPING THE INTERVAL
# ------------------------------------------------------------

def extract_overlapping_features(reference_record):
    """
    Return annotated feature segments overlapping the target interval.

    GenBank/Biopython feature locations use zero-based starts and
    end-exclusive ends. The output converts them to 1-based inclusive
    coordinates for easier comparison with standard genomic coordinates.
    """
    rows = []

    for feature in reference_record.features:
        for part in feature.location.parts:
            feature_start = int(part.start) + 1
            feature_end = int(part.end)

            overlap_start = max(feature_start, REGION_START)
            overlap_end = min(feature_end, REGION_END)

            if overlap_start > overlap_end:
                continue

            qualifiers = feature.qualifiers
            rows.append({
                "feature": feature.type,
                "genomic_start": overlap_start,
                "genomic_end": overlap_end,
                "gene": "; ".join(qualifiers.get("gene", [])),
                "product": "; ".join(qualifiers.get("product", [])),
                "protein_id": "; ".join(qualifiers.get("protein_id", [])),
                "note": "; ".join(qualifiers.get("note", [])),
                "strand": part.strand,
            })

    return rows


def write_tsv(rows, output_path, fieldnames):
    """Write dictionaries to a tab-separated results file."""
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def connect_mutations_to_features(mutation_rows, annotation_rows):
    """Identify annotated feature segments containing each mutation."""
    report = []

    for mutation in mutation_rows:
        genomic_position = mutation["genomic_position"]
        matches = [
            feature for feature in annotation_rows
            if feature["genomic_start"] <= genomic_position <= feature["genomic_end"]
        ]

        if not matches:
            report.append({
                **mutation,
                "overlapping_feature": "No annotated feature found",
                "gene": "",
                "product": "",
                "note": "",
            })
            continue

        for feature in matches:
            report.append({
                **mutation,
                "overlapping_feature": feature["feature"],
                "gene": feature["gene"],
                "product": feature["product"],
                "note": feature["note"],
            })

    return report


# ------------------------------------------------------------
# SECTION 7: OPTIONAL TC1/MARINER REPEAT SCREEN
# ------------------------------------------------------------

def run_repeatmasker(sequence_file, label):
    """
    Screen one FASTA against the supplied Tc1/mariner library.

    RepeatMasker reports sequence similarity to library entries. A hit alone
    does not show that an element is intact, mobile, expressed, or functional.
    """
    executable = shutil.which("RepeatMasker")
    if executable is None:
        print("RepeatMasker not found; skipping repeat screening.")
        return None

    if not TC1_LIBRARY.is_file():
        print(f"Tc1/mariner library not found; skipping: {TC1_LIBRARY}")
        return None

    result_dir = PROJECT_DIR / f"tc1_mariner_{label}"
    result_dir.mkdir(parents=True, exist_ok=True)

    command = [
        executable,
        "-lib", str(TC1_LIBRARY),
        "-dir", str(result_dir),
        str(sequence_file),
    ]

    print(f"\nRunning RepeatMasker for {label} sequence...")
    subprocess.run(command, check=True)
    return result_dir


# ------------------------------------------------------------
# SECTION 8: OPTIONAL WNS SURVIVAL ASSOCIATION MODEL
# ------------------------------------------------------------

def analyze_wns_survival(data_file):
    """
    Fit an exploratory logistic regression to observed bat-level data.

    Required columns:
      survived: 1 = survived, 0 = did not survive
      GABRB1_genotype: observed genotype category
      WNS_exposed: 1 = exposed, 0 = not exposed
      age, sex, population: potential adjustment variables

    This model estimates associations conditional on included variables.
    It does not prove causation or predict treatment benefit.
    """
    if not data_file.is_file():
        print("No bat survival CSV found; skipping survival modeling.")
        return None

    data = pd.read_csv(data_file)
    required = [
        "survived", "GABRB1_genotype", "WNS_exposed",
        "age", "sex", "population"
    ]
    missing = [column for column in required if column not in data.columns]
    if missing:
        raise ValueError(f"Survival dataset is missing columns: {missing}")

    data = data.dropna(subset=required).copy()
    if data.empty:
        raise ValueError("No complete records remain after removing missing data.")

    # Convert binary fields explicitly. Reject ambiguous encodings instead
    # of silently treating text labels or other numbers as 0/1.
    for column in ["survived", "WNS_exposed"]:
        numeric = pd.to_numeric(data[column], errors="coerce")
        if numeric.isna().any() or not set(numeric.unique()).issubset({0, 1}):
            raise ValueError(f"{column} must contain only numeric 0 and 1.")
        data[column] = numeric.astype(int)

    if data["survived"].nunique() != 2:
        raise ValueError("Both survival outcomes (0 and 1) are required.")
    if data["WNS_exposed"].nunique() != 2:
        raise ValueError("Both exposed and unexposed bats are required.")

    # A very small dataset can produce unstable estimates. This threshold is
    # a basic safeguard, not a guarantee that the sample is adequately powered.
    if len(data) < 30:
        raise ValueError(
            f"Only {len(data)} complete observations are available. "
            "The script requires at least 30 as a basic screening threshold; "
            "a defensible sample-size analysis may require substantially more."
        )

    formula = (
        "survived ~ C(GABRB1_genotype) * WNS_exposed "
        "+ age + C(sex) + C(population)"
    )

    print("\nFitting exploratory logistic regression...")
    model = smf.logit(formula=formula, data=data).fit(disp=False)

    # Exponentiating log-odds coefficients gives odds ratios. Clip values
    # only to avoid numerical overflow in the displayed calculation.
    odds_ratios = model.params.clip(lower=-700, upper=700).map(math.exp)
    ci = model.conf_int().clip(lower=-700, upper=700).map(math.exp)
    odds_ratio_table = pd.DataFrame({
        "odds_ratio": odds_ratios,
        "ci_lower": ci[0],
        "ci_upper": ci[1],
        "p_value": model.pvalues,
    })

    print(model.summary())
    print("\nOdds ratios and 95% confidence intervals:")
    print(odds_ratio_table)

    data["estimated_survival_probability"] = model.predict(data)
    data["estimated_survival_percentage"] = (
        data["estimated_survival_probability"] * 100
    )
    data.to_csv(SURVIVAL_PREDICTIONS_CSV, index=False)

    with SURVIVAL_MODEL_TXT.open("w", encoding="utf-8") as handle:
        handle.write(str(model.summary()))
        handle.write("\n\nODDS RATIOS AND 95% CONFIDENCE INTERVALS\n")
        handle.write(odds_ratio_table.to_string())

    print(f"\nPredictions saved to: {SURVIVAL_PREDICTIONS_CSV}")
    print(f"Model summary saved to: {SURVIVAL_MODEL_TXT}")
    print(
        "Interpretation reminder: these are model estimates from the supplied "
        "dataset, not proof that genotype causes survival differences."
    )
    return model


# ------------------------------------------------------------
# SECTION 9: RUN THE PROJECT
# ------------------------------------------------------------

def main():
    validate_settings()
    PROJECT_DIR.mkdir(parents=True, exist_ok=True)

    print("Loading healthy and simulated-mutant FASTA files...")
    healthy_record, healthy = read_single_fasta(HEALTHY_FASTA)
    mutant_record, mutant = read_single_fasta(MUTANT_FASTA)

    print(f"Healthy FASTA: {healthy_record.description}")
    print(f"Mutant FASTA:  {mutant_record.description}")
    print(f"Sequence length: {len(healthy):,} bases")

    mutation_rows = compare_sequences(healthy, mutant)
    print(f"\nDetected sequence differences: {len(mutation_rows)}")

    # Retrieve and verify the reference before assigning genomic coordinates.
    reference_record = fetch_genbank_record(ACCESSION)
    orientation = verify_reference_orientation(healthy, reference_record)
    print(f"Reference interval verified ({orientation} orientation).")

    mutation_rows = add_genomic_coordinates(mutation_rows, orientation)

    annotation_rows = extract_overlapping_features(reference_record)
    write_tsv(
        annotation_rows,
        ANNOTATION_TSV,
        [
            "feature", "genomic_start", "genomic_end", "gene",
            "product", "protein_id", "note", "strand"
        ],
    )

    mutation_fields = [
        "sequence_position", "genomic_position", "reference_base",
        "alternate_base", "mutation", "reference_orientation"
    ]
    write_tsv(mutation_rows, MUTATION_TSV, mutation_fields)

    mutation_feature_rows = connect_mutations_to_features(
        mutation_rows, annotation_rows
    )
    write_tsv(
        mutation_feature_rows,
        MUTATION_FEATURE_TSV,
        mutation_fields + [
            "overlapping_feature", "gene", "product", "note"
        ],
    )

    print(f"Mutation report: {MUTATION_TSV}")
    print(f"Genomic annotations: {ANNOTATION_TSV}")
    print(f"Mutation-feature report: {MUTATION_FEATURE_TSV}")

    if RUN_REPEATMASKER:
        healthy_repeat_dir = run_repeatmasker(HEALTHY_FASTA, "healthy")
        mutant_repeat_dir = run_repeatmasker(MUTANT_FASTA, "mutant")
        print(f"Healthy repeat results: {healthy_repeat_dir}")
        print(f"Mutant repeat results: {mutant_repeat_dir}")

    analyze_wns_survival(SURVIVAL_CSV)

    print("\n==============================================")
    print("GABRB1 ANALYSIS FINISHED")
    print("==============================================")
    print(f"Detected substitutions: {len(mutation_rows)}")
    print(f"Overlapping annotation segments: {len(annotation_rows)}")
    print("\nInterpretation limits:")
    print("- Simulated sequence changes are not validated biological variants.")
    print("- Annotation overlap does not establish a functional effect.")
    print("- Repeat similarity does not establish active transposition.")
    print("- Statistical association does not establish causation.")
    print("- No gene repair or treatment efficacy is tested by this script.")


if __name__ == "__main__":
    main()
