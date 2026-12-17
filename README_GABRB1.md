# Understanding GABRB1: A Genomic Investigation of White-Nose Syndrome in Bats

## 1. What is this project about?

White-nose syndrome (WNS) is a serious disease affecting bats, particularly those that hibernate. It is caused by a fungus called *Pseudogymnoascus destructans* (Pd), which grows on bats' skin during hibernation and can disrupt their normal hibernation patterns.

This project looks at a gene called **GABRB1** in the little brown bat (*Myotis lucifugus*). The goal is to explore whether differences in this gene might be worth investigating in relation to how bats respond to white-nose syndrome.

Using Python and genomic data, the program compares DNA sequences, identifies simulated mutations, checks their locations in the genome, and examines nearby genomic features. The project is designed to help generate research questions, not to prove that GABRB1 makes bats resistant to the disease.

## 2. Why study GABRB1?

GABRB1 provides instructions for making part of a receptor involved in communication between nerve cells. Specifically, it encodes the beta-1 subunit of the GABA-A receptor, which plays an important role in inhibitory signaling in the nervous system.

This makes GABRB1 an interesting gene to explore from a biological perspective. However, it is important to be clear that GABRB1 is not currently an established white-nose syndrome resistance gene. The fungus primarily affects the skin, while GABRB1 is involved in nervous-system function.

The project therefore asks whether changes in this gene could offer a useful direction for further investigation, rather than assuming that the gene directly protects bats from infection.

## 3. What questions does the project investigate?

The project focuses on a few main questions:

- Are there differences between the healthy and simulated-mutant GABRB1 DNA sequences?
- Where do these differences occur within the sequence?
- Do any mutations fall within or near known genomic features?
- Do any regions show similarity to a Tc1/mariner transposable-element reference?
- If suitable survival data are available, is GABRB1 genotype associated with survival among bats exposed to WNS?

Together, these questions help organize the genomic analysis and identify areas that may deserve closer study.

## 4. How does the computer program work?

The program follows several steps to examine the DNA sequences.

### Step 1: Read the DNA sequences

The program reads two FASTA files:

- `healthy_GABRB1.fa`
- `GABRB1_simulated_mutant.fa`

It checks that the sequences contain valid DNA characters and that they are the same length.

### Step 2: Find differences

The program compares the sequences one position at a time and records where the DNA bases differ.

For example, if the healthy sequence has an A at a particular position and the simulated mutant has a G, the program records that position as a difference.

This comparison identifies substitutions. Insertions and deletions would require a sequence-alignment approach rather than a simple position-by-position comparison.

### Step 3: Check the reference sequence against NCBI

The program checks the reference sequence against the configured NCBI GenBank accession and genomic interval. It also considers sequence orientation, including the reverse complement.

This step helps confirm that the sequence being analyzed matches the intended genomic region. If the reference cannot be verified, the program stops rather than continuing with potentially incorrect coordinates.

### Step 4: Look for nearby genomic features

Using the GenBank annotations, the program checks whether identified mutations overlap with annotated genes or other genomic features.

This can provide useful context about where a mutation occurs. However, being near or within an annotated feature does not automatically mean that the mutation changes how that feature works.

### Step 5: Screen for Tc1/mariner repeats (optional)

If a suitable reference library is provided, the program can use RepeatMasker to look for regions similar to Tc1/mariner transposable elements.

These elements are DNA sequences that can move or copy themselves within genomes. Finding a similar sequence may be interesting, but it does not establish that the region is an active transposable element.

### Step 6: Explore survival data (optional)

If real bat-level survival data are available, the program can run a logistic regression analysis to explore whether GABRB1 genotype is associated with survival.

The model can also account for other variables, such as WNS exposure, age, sex, and population.

This analysis is only meaningful if the dataset is reliable, sufficiently large, and appropriately structured. An association would not establish that a GABRB1 variant causes improved survival.

## 5. Why use a simulated mutation?

The project uses a simulated mutation to test how the program identifies and reports DNA differences.

This is useful because it allows the analysis to be tested without assuming that a particular mutation has actually been observed in a wild bat population.

The simulated sequence is artificial. It should not be presented as a naturally occurring variant or as evidence that a mutation helps bats survive WNS.

## 6. Could changing GABRB1 help bats survive WNS?

That is an interesting question, but there is not enough evidence to answer it yet.

GABRB1 is involved in nervous-system signaling, while the fungus responsible for WNS primarily damages the skin of hibernating bats. Any connection between the gene and disease survival would therefore need to be investigated carefully.

For example, researchers could examine whether naturally occurring GABRB1 variants are more common in surviving bats, and whether those variants have measurable effects on gene function.

Even if a statistical association were found, additional biological experiments would be needed to understand what it means.

## 7. What files does the program need?

The main analysis requires two FASTA files:

- `healthy_GABRB1.fa` — the reference DNA sequence.
- `GABRB1_simulated_mutant.fa` — the artificially modified sequence used for comparison.

Additional files are only needed for optional analyses:

- `tc1_mariner_reference.fa` — a reference library for the repeat-screening step.
- `bat_wns_survival_data.csv` — bat-level data for the survival analysis.

The survival dataset should include the following columns:

- `survived`
- `GABRB1_genotype`
- `WNS_exposed`
- `age`
- `sex`
- `population`

The program should only run the optional analyses when the corresponding files are available and contain the expected information.

## 8. What software does the project need?

The main program is written in Python and uses:

- **Biopython** for reading and working with DNA sequences.
- **pandas** for organizing and analyzing data.
- **statsmodels** for logistic regression.

RepeatMasker is an additional dependency if the optional Tc1/mariner screening step is used.

## 9. How do you run the program?

Place the required FASTA files in the project directory and make sure the configured reference accession and genomic coordinates are correct.

Install the required Python packages, then run the main Python script from the terminal.

If you want to use the optional analyses, add the corresponding reference library or survival dataset before running the program.

The program should report any missing or incorrectly formatted inputs rather than silently continuing with incomplete data.

## 10. What results does the program generate?

Depending on which analyses are enabled, the program can produce:

- `GABRB1_mutation_report.tsv` — a list of differences between the reference and simulated-mutant sequences.
- `GABRB1_annotations.tsv` — genomic annotations associated with the analyzed region.
- `GABRB1_mutation_feature_report.tsv` — a report connecting mutation positions with nearby genomic features.
- `tc1_mariner_healthy/` and `tc1_mariner_mutant/` — optional RepeatMasker results.
- `wns_survival_model_predictions.csv` — optional survival-model predictions.
- `wns_survival_model_summary.txt` — optional statistical model summary.

The optional output files will only be generated if those analyses are actually run.

## 11. How should you interpret the results?

The results are a starting point for further investigation, not a final biological conclusion.

A DNA difference tells us that two sequences are not identical, but it does not automatically tell us whether the difference matters. Similarly, a mutation overlapping an annotated feature does not prove that it changes gene function.

A repeat-screening match also needs further validation. And a statistical relationship between genotype and survival would show an association, not necessarily a cause-and-effect relationship.

The most important next step is to connect computational findings with biological evidence.

## 12. What could researchers investigate next?

There are several directions in which this project could grow:

- Compare GABRB1 sequences from larger groups of bats, including populations with different WNS survival outcomes.
- Identify naturally occurring variants rather than relying only on simulated mutations.
- Investigate whether any variants affect the structure or function of the GABA-A receptor.
- Study whether GABRB1 variation is associated with other biological traits that could influence survival during hibernation.
- Combine genomic findings with field observations and laboratory studies.

These steps would help determine whether GABRB1 has any meaningful connection to WNS outcomes.

## 13. The bigger picture

White-nose syndrome has had a major impact on bat populations, and understanding why some bats survive while others do not is an important research goal.

This project uses computational genomics to explore one possible piece of that larger question. By comparing DNA sequences, checking genomic annotations, and optionally examining repeat elements and survival data, it creates a structured way to investigate GABRB1.

The project does not claim to have found a genetic solution to WNS. Instead, it demonstrates how computational tools can help researchers examine biological questions, identify patterns, and decide what to investigate next.

---

## Project statement

This project explores the GABRB1 gene in the little brown bat (*Myotis lucifugus*) using computational genomic analysis. It compares a reference DNA sequence with a simulated mutant, identifies sequence differences, examines nearby genomic features, and provides optional tools for repeat screening and survival-data analysis. The broader aim is to explore whether GABRB1 variation could be a useful direction for future research into bat responses to white-nose syndrome.
