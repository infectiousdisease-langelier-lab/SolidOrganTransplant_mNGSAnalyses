# Plasma mNGS in Solid Organ Transplant Recipients

Data and analysis code for:

> Spottiswoode N, Marra PS, Lydon EC, Chu VT, Radakovich N, Rodriguez J, Van Phan H, Langelier CR, Fung M. **Clinical Impact, Diagnostic Performance, and Prognostic Implications of Plasma Metagenomic Next-Generation Sequencing in Solid Organ Transplant Recipients.** Under review at *Clinical Infectious Diseases*. Preprint: medRxiv, https://www.medrxiv.org/content/10.64898/2026.07.02.26357172v1

The study is a retrospective cohort of 145 solid organ transplant (SOT) recipients who had first-instance plasma metagenomic next-generation sequencing (mNGS; Karius, Inc.) at UCSF between January 2017 and January 2025. Two infectious diseases physicians independently reviewed each case, with a third as tiebreaker when needed, to reach consensus on each organism's clinical impact and each patient's final microbiological diagnoses. A GPT-4o large language model was used to score each patient's risk of a POPS (prespecified organisms of presumed significance) diagnosis from a single clinical note.

## Repository contents

| Path | Description |
|---|---|
| `Input/SOT_publication_data.csv` | De-identified patient-level dataset (145 rows, one per patient and test; 67 columns). |
| `SOTStudyAnalysis_v12.R` | Analysis script. Generates the tables, figures and text results listed below. |
| `Outputs/` | Created by the script. |

## Running the analysis

Requirements: R (analyses for the paper used R 4.3.0) and the packages `dplyr`, `tidyr`, `ggplot2`, `ggpattern`, `cowplot`, `stringr`, `svglite`, `broom`, `pROC` and `ggalluvial`.

From the repository root:

```sh
Rscript SOTStudyAnalysis_v12.R
```

The script writes all results to `Outputs/`, including `sessionInfo.txt` with the R and package versions used for that run. Published figures were finalized in Adobe Illustrator (labels, italics, layout), so the raw outputs differ cosmetically from the published versions but contain the same data.

## Outputs

| Output file(s) | Manuscript item |
|---|---|
| `Table2_positive_impact.csv` | Table 2 (except the age row; see below) |
| `Figure1_diagnosis_lollipop.pdf/.svg` | Figure 1 |
| `Figure2_panel_a/b/c.svg` | Figure 2 |
| `Figure3_violin_2panel.pdf/.svg`, `versa_auc_stats.csv` | Figure 3 and AUCs |
| `Figure4_mortality_pathogen_count.pdf/.svg` | Figure 4 |
| `SuppFig2_spiral.svg`, `SuppFig2_spiral_annotations.csv` | Supplementary Figure 2 |
| `impact_by_group.csv`, `impact_by_category.csv`, `impact_polymicrobial_tests.csv` | Supplementary Figure 3 and impact counts in the Results |
| `SuppFig4a_sankey_POPS.svg`, `SuppFig4b_sankey_nonPOPS.svg` | Supplementary Figure 4 |
| `SuppFig5_positive_vs_neutral_panel_a/b/c.svg`, `..._ORs.csv` | Supplementary Figure 5 |
| `SuppFig6_utility_prompt.pdf/.svg` | Supplementary Figure 6 |
| `SuppFig7_mortality_organism_category.pdf/.svg` | Supplementary Figure 7 |
| `SuppTable2_category_sensspec.csv` | Supplementary Table 2 |
| `SuppTable3_pathogen_sensspec.csv` | Supplementary Table 3 |
| `SuppTable4_pops_diagnoses.csv` | Supplementary Table 4 (test columns were completed by chart review) |
| `SuppTable5_both_modality_diagnoses.csv` | Starting list for Supplementary Table 5 (timing columns were completed by chart review) |
| `SuppTable6_positive_impact.csv`, `SuppTable7_negative_impact.csv` | Supplementary Tables 6 and 7 (Details columns were completed by chart review) |
| `mNGS_first_or_only_diagnoses.csv` | mNGS-first and mNGS-only diagnoses (Results) |
| `threshold_avoided_by_impact.csv`, `threshold_avoided_tests_list.csv` | Tests below the 30% GPT-4o threshold (Results) |
| `mortality_icu_adjusted.csv` | ICU-adjusted mortality models (Results) |
| `note_content_subanalysis.csv` | Note-content subanalysis (Results) |

### Not reproducible from this repository

- **Table 2 age row.** Medians and IQRs were computed from exact ages; the public dataset gives age only in 10-year bands.
- **Inter-reviewer agreement (Cohen's kappa).** The initial, pre-consensus reviewer ratings are not included; the dataset contains consensus adjudications only.
- **Supplementary Table 1** (conventional microbiological testing by test indication). It was generated separately from conventional-testing variables that are not included in this release.
- **Supplementary Figures 1 and 3** (flow diagrams) were drawn by hand from the script's counts.

## Cohort subsets used in the analyses

- **All 145 patients:** Figure 1, Figure 4, Supplementary Figures 2 and 7, Supplementary Tables 2–5.
- **141 patients with interpretable clinical impact:** Table 2, Figure 2, Supplementary Figures 3–5, Supplementary Tables 6–7. Impact could not be assessed for SOT9, SOT85, SOT86 and SOT145 (impact columns read "Unable to assess").
- **LLM analyses:** SOT141 had no available clinical note and is excluded. Patients used for prompt engineering are also excluded: SOT57, SOT59, SOT60 and SOT61 for the POPS-diagnosis prompt (Figure 3), and SOT3, SOT57, SOT59 and SOT61 for the clinical-utility prompt (Supplementary Figure 6). This leaves 140 patients for Figure 3A, and 136 for Figure 3B and Supplementary Figure 6 after also removing the four patients without interpretable impact.
- **Diagnostic performance:** SOT116's St. Louis encephalitis virus diagnosis was made by cerebrospinal fluid RNA mNGS (plasma mNGS was negative) and is excluded from Figure 1 and Supplementary Tables 2–3, leaving 133 diagnoses.

## De-identification

The dataset contains no names, medical record numbers, dates or geographic information. Patients are identified only by study IDs (SOT1–SOT145). Age is given in 10-year bands, and all timing is expressed as intervals in days rather than calendar dates.

## Data dictionary

Unless stated otherwise, `NA` means not applicable or not recorded, and Yes/No fields are coded `Yes`/`No`.

### Patient and test characteristics

| Column | Description |
|---|---|
| `Patient ID` | Study identifier (SOT1–SOT145). One test per patient. |
| `Age` | Age band in years (`0-9` to `70-79`). |
| `Sex` | `Male` or `Female`. |
| `Race`, `Ethnicity` | As recorded in the medical record. |
| `Primary Team` | Primary team at the time of testing (e.g. `SOT Team`, `ICU`, `Medicine`, `Outpatient`). |
| `In ICU At Testing` | Patient was in an intensive care unit at the time of testing. Used for the ICU-adjusted mortality models. |
| `Days From Transplant` | Days from most recent organ transplant to the mNGS test (0 = day of transplant). |
| `Organs Transplanted` | Organ(s) transplanted; multi-organ transplants are separated by `/`. |
| `Any Immunosuppression` | Receiving any immunosuppressive medication at the time of testing. |
| `Immunosuppression Types` | Comma-separated: `Tacrolimus`, `Mycophenolate mofetil`, `Prednisone (>20 mg/day)`, `Thymoglobulin (within 3 months)`, `B cell inhibitor (rituximab)`, `Other`. |
| `Any Antibiotics` | Receiving antibiotics at the time of testing. `NA` (not documented) is treated as `No` in the analysis. |
| `ID Recommending Test` | The test was recommended by infectious diseases. |
| `Days From Admission to Test` | Days from hospital admission to testing; used for inpatients only. |
| `Days From Test to Result` | mNGS turnaround time in days, from test order to result. |
| `Clinical Indications` | Indication(s) for testing, comma-separated: `Pneumonia in immunocompromised host`, `High concern for atypical infection`, `CNS infection`, `CNS infection/unable to sample brain bx or LP`, `Deep seated infection`, `Fever of unclear origin`, `Sepsis, does not fit into above categories`, `Neutropenic fever with initial negative workup`, `Culture negative endovascular infection`, `Other`, `Unclear indication from chart review`. Note that one category itself contains a comma; the script matches categories as whole strings. |
| `Length of Stay` | Days in hospital for the index admission. `NA` for the 7 outpatients; the script uses this field to classify tests as inpatient or outpatient. |

### mNGS results and clinical impact

| Column | Description |
|---|---|
| `Test Result` | `Positive` (at least one organism reported) or `Negative`. |
| `Number of Organisms` | Number of organisms reported on the test (`NA` for negative tests). This raw count is used for the mortality analyses. |
| `Organism Types` | Categories of the organisms reported, comma-separated (`Bacteria`, `Fungi`, `DNA virus`, `Parasite`, `Mycobacteria`), with `(POPS)` marking prespecified organisms of presumed significance. |
| `Negative Test Impact` | Clinical impact of a negative test. |
| `Organism 1` … `Organism 10` | Organisms reported on the mNGS test. |
| `Impact 1` … `Impact 10` | Consensus clinical impact of the corresponding organism. An organism can have more than one impact within a category, separated by `;`, but never impacts from different categories (positive, neutral, negative). |
| `Any Positive Impact` | At least one organism on the test had a positive impact. |
| `Positive Impact and/or POPS Organism` | At least one organism had a positive impact or was a POPS organism. |

Impact values:

- **Positive:** `Positive Impact: Change in therapy by mNGS results [include immunosuppression]`; `Positive Impact: Procedure done as a result of testing`; `Positive Impact: Procedure avoided as a result of testing`; `Positive Impact: mNGS resulted in hospital infection prevention intervention`
- **Neutral:** `Neutral Impact: Result showed new organism deemed clinically irrelevant (colonizer, translocation, unrelated to clinical syndrome); no change in management`; `Neutral Impact, result reflected known diagnosis by conventional microbiological testing`; `Neutral impact: negative result; no change in diagnosis or management` (negative tests)
- **Negative:** `Negative Impact, Unnecessary Treatment`; `Negative Impact, Unnecessary diagnostic investigations or invasive procedures`
- `Unable to assess` (the four patients without interpretable impact)

### Final microbiological diagnoses

| Column | Description |
|---|---|
| `Diagnosis 1` … `Diagnosis 5` | Consensus final microbiological diagnoses: organisms detected by any method that contributed to the patient's acute illness at the time of testing. |
| `Diagnosis 1 Method` … `Diagnosis 5 Method` | How each diagnosis was made: `mNGS only`, `CMT only`, `Both (mNGS first)`, `Both (CMT first)` or `Both (simultaneous)`, where CMT is conventional microbiological testing. |

### Outcomes

| Column | Description |
|---|---|
| `Survived Index Hospitalization` | Survived the index hospitalization (`NA` for most outpatients). |
| `30-day Survival` | Alive 30 days after discharge, or 30 days after testing for outpatients. The study's mortality outcome is death in hospital or within this 30-day window. |
| `90-day Survival` | Alive at 90 days (not used in the analyses). |
| `Cause of Mortality` | `Related to infection`, `Not related to infection` or `Unclear`; `NA` for survivors. |

### LLM analysis

| Column | Description |
|---|---|
| `Days from test to note` | Days between the mNGS test and the clinical note given to the LLM (0 = same day; negative = note written before the test). `Not available` for SOT141. |
| `POPS Diagnosis Versa Score 1–3` | Three independent GPT-4o scores (0–100%) for the likelihood of a POPS diagnosis, from the final prompt (Supplementary Appendix 2). GPT-4o was accessed through Versa, UCSF's HIPAA-compliant platform. The analysis uses the median of the three. |
| `Clinical Utility Versa Score 1–3` | As above, for the secondary prompt predicting positive clinical impact (Supplementary Appendix 3). |
| `mNGS mentioned in the note` | The note explicitly mentioned mNGS or Karius testing (extracted by the same LLM). |
| `POPS organism mentioned in the note` | The note named a POPS organism. |
| `Non-POPS organism mentioned in the note` | The note named a non-POPS organism. |

## Notes on the data

- **Organism and diagnosis names are reproduced as entered at chart review,** including variations in spelling, capitalization and specificity (e.g. "E coli", "Bartonella Henselae", "Veillonella spp"). The script standardizes them (`organism_synonyms` and `get_genus()`), and most analyses group organisms at the genus level.
- **POPS organisms** are defined in the Methods and Supplementary Appendix 1. The genera are listed near the top of the classification section of the script and can be extended.
- **SOT33:** the *E. coli* diagnosis was adjudicated as mNGS only, with a neutral impact recorded as "reflected known diagnosis." This reflects reviewer consensus that the clinical syndrome was already known and management did not change.
- **SOT117:** mNGS also reported *Enterococcus faecalis* at a low level. Reviewers judged this to reflect the high-level *E. faecium* detection, so only *E. faecium* is recorded.

## Contact

Natasha Spottiswoode, MD, DPhil, Division of Infectious Diseases, University of California San Francisco: natasha.spottiswoode@ucsf.edu
