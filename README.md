# Predicting the pathogenicity of variants in ataxia genes with machine learning

**Author:** Rodolfo B. · Research study · **Not for clinical use**

People with hereditary ataxia often receive genetic reports with **variants of uncertain significance (VUS)**: genetic changes that nobody can yet call harmful or harmless. This project uses public data and simple, explainable machine learning to help **prioritize which of these variants deserve a closer look by experts**.

> ⚠️ **Important: research use only**
>
> - **Not for clinical use.** Do not use this code, data or predictions to diagnose, rule out or treat any person, or to make medical, reproductive or insurance decisions. Genetic results must be interpreted by a qualified clinical geneticist using current ClinVar records and laboratory reports.
> - **Not expert-reviewed.** The predictions and the ranked VUS lists have **not** been reviewed by clinical specialists. A high score is a **hypothesis for further research**, not evidence that a variant causes disease.
> - **Known limits.** ClinVar labels change over time and can be wrong. Public genetic databases are biased toward people of European ancestry, so results may be less reliable for other populations, including Latin American, African and Asian groups. Repeat-expansion ataxias (e.g., SCA1, SCA2, SCA3/Machado-Joseph, Friedreich) are not covered by this model.
> - **No personal data.** All data are public, aggregated variant-level records; no individual patient information is included.

## Links

- 📊 **Dataset (Kaggle):** [Hereditary Ataxia Gene Variants: ClinVar + gnomAD + AlphaMissense](https://www.kaggle.com/datasets/neurocogniterahealth/hereditary-ataxia-gene-variants-clinvar-gnomad)
- 📓 **Notebook (Kaggle, runs in the browser):** [Ataxia gene variants: predicting pathogenicity](https://www.kaggle.com/code/neurocogniterahealth/ataxia-gene-variants-predicting-pathogenicity)

The data files (about 19 MB) are kept on Kaggle and are not stored in this repository.

## What the study does

1. Collects **48,678 variants** in 37 ataxia-related genes from ClinVar, each labeled by clinical labs as pathogenic, benign or uncertain.
2. Adds clues for each variant: how common it is in the population (gnomAD v4.1), how conserved the position is across 100 species (phyloP), the AlphaMissense score, and the type of change.
3. Trains three models (logistic regression, random forest, XGBoost) on 28 main genes, testing on **genes never seen in training** to avoid over-optimistic results.
4. Explains each prediction with SHAP and ranks the **14,607 uncertain variants**, producing a stricter "consensus" list where our model and AlphaMissense agree.

## Results, stated honestly

| Model | ROC-AUC, all variant types | ROC-AUC, missense only |
|---|---|---|
| Logistic regression | 0.997 | 0.920 |
| Random forest | 0.996 | 0.921 |
| XGBoost | 0.997 | 0.914 |
| AlphaMissense alone (reference) | – | **0.963** |

- The very high score for all variant types comes mostly from easy cases: variants that cut the protein are almost always pathogenic, and common variants are almost always benign.
- For **missense variants** (the hard case), **AlphaMissense alone is stronger** than our small ataxia-only model. Our value is in combining all variant types, explaining each decision, and producing a gene-by-gene priority list.
- Within each gene with enough data, separation is very good (ROC-AUC 0.95 to 1.0).

## Repository contents

| Path | What it is |
|---|---|
| `notebook/ataxia_variant_pathogenicity.ipynb` | Full analysis with outputs (same as the Kaggle notebook) |
| `scripts/` | Scripts used to build the dataset: `s1_clinvar.py` (ClinVar), `s2_gnomad.py` (gnomAD), `s3_am.py` (AlphaMissense), `s4_phylop.py` (conservation), `s5_build.py` (merge and features) |
| `docs/data_dictionary.md` | Description of all 44 columns |

Note: the build scripts use some Portuguese internal labels; the published dataset uses English column names and values.

**To run the notebook:** the easiest way is on Kaggle (link above). Locally, download the CSV from Kaggle and install `pandas numpy matplotlib scikit-learn xgboost shap`.

## Data sources and licenses

- **ClinVar** (NCBI), release of 29 Nov 2026. Public domain. Cite: Landrum et al., *Nucleic Acids Research* 2018.
- **gnomAD v4.1** (Broad Institute). CC0.
- **AlphaMissense** (Google DeepMind). CC BY 4.0. Cite: Cheng et al., *Science* 2023.
- **phyloP 100-way** (UCSC Genome Browser).

Reference genome: GRCh38. Please cite the original sources when reusing.

## License

Code in this repository is released under the [Apache License 2.0](LICENSE). Data remain under the licenses of their original sources listed above.

## Collaboration

Clinicians, geneticists and data scientists who want to review, correct or extend this work are welcome to open an issue here or comment on Kaggle. Contact: **Rodolfo B.**
