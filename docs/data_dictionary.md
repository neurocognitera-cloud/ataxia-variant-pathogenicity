# Hereditary Ataxia Gene Variants: data dictionary

**File:** `ataxia_variants_clinvar.csv` · 48,678 rows (one per variant) · 44 columns
**Built:** 2 Dec 2026 · ClinVar release of 29 Nov 2026 · gnomAD v4.1 (joint exomes + genomes) · AlphaMissense (hg38) · phyloP 100-way (UCSC)
**Reference genome:** GRCh38

## Gene groups (`group`)

| Value | Genes | Use |
|---|---|---|
| `main` | 28 genes: CACNA1A, SACS, POLG, SYNE1, SPG7, SETX, PNPLA6, ANO10, COQ8A, TTPA, ITPR1, AFG3L2, SPTBN2, PRKCG, CAPN1, SNX14, APTX, ELOVL4, KCND3, STUB1, GRID2, FGF14, FXN, TGM6, KCNC3, TTBK2, CWF19L1, ELOVL5 | Training and testing |
| `repeat_expansion` | ATXN1, ATXN2, ATXN3, ATXN7, TBP, RFC1, PPP2R2B, ATXN10 | Context only: these ataxias are caused by DNA repeat expansions, and almost no single-nucleotide variants are classified pathogenic |
| `ATM_separate` | ATM | Separate analysis (most classifications come from cancer testing) |

**Main group counts:**

| Subset | Pathogenic | Benign | Uncertain | Conflicting | Other |
|---|---|---|---|---|---|
| All variants | 3,699 | 13,673 | 14,607 | 2,992 | 532 |
| Missense variants only | 687 | 1,133 | 12,734 | — | — |

**Sanity checks:**
- No pathogenic variant has a population frequency above 1%.
- Median phyloP is 6.0 for pathogenic variants and 0.04 for benign ones.
- For missense variants, median AlphaMissense score is 0.99 for pathogenic and 0.11 for benign.

## Columns

| Column | Description |
|---|---|
| `variant_id` | chrom-pos-ref-alt |
| `clinvar_id` | ClinVar VariationID (ncbi.nlm.nih.gov/clinvar/variation/ID) |
| `gene`, `group`, `inheritance` | Gene symbol; group (above); inheritance: AD (dominant), AR (recessive) or both |
| `chrom`, `pos`, `ref`, `alt` | Genomic position (GRCh38) and alleles |
| `variant_type` | single_nucleotide_variant, Deletion, Duplication, Microsatellite, etc. |
| `hgvs_genomic` | HGVS genomic name |
| `clinvar_clnsig_original` | ClinVar aggregate classification, as published |
| `label` | **Target**: `pathogenic` (pathogenic + likely pathogenic), `benign` (benign + likely benign), `uncertain`, `conflicting`, `other` |
| `clinvar_review_status`, `review_stars` | ClinVar review status and stars (0–4). Use review_stars ≥ 1 for training |
| `consequence` | Most severe molecular consequence (missense_variant, stop_gained, frameshift_variant, splice sites, synonymous, intron, etc.) |
| `is_truncating` | 1 for frameshift, stop gained, canonical splice site or start lost |
| `protein_change`, `aa_ref`, `aa_pos`, `aa_alt` | Missense only: amino acid change and position (from AlphaMissense) |
| `protein_length`, `relative_position` | Protein length and relative position of the change (0 = N-terminus, 1 = C-terminus) |
| `grantham` | Grantham distance between amino acids (0–215; higher = more different) |
| `delta_hydrophobicity` | Change in Kyte-Doolittle hydrophobicity |
| `in_gnomad` | 1 if the variant is observed in gnomAD v4.1 |
| `AF_joint`, `AC_joint`, `nhomalt_joint` | gnomAD allele frequency, allele count and homozygote count (empty = not observed) |
| `AF_grpmax_joint`, `grpmax_joint`, `fafmax_faf95_max_joint` | Highest frequency across genetic ancestry groups, that group, and filtering allele frequency |
| `AF_joint_afr`, `_amr`, `_nfe`, `_eas`, `_sas` | Frequency in African/African American, Admixed American (Latino), non-Finnish European, East Asian and South Asian groups |
| `gnomad_filters` | gnomAD quality filters (empty = PASS) |
| `phylop100`, `phylop100_max` | phyloP conservation, 100 vertebrates (first base / max over the variant's bases; > 2 = highly conserved) |
| `am_pathogenicity`, `am_class` | AlphaMissense score (0–1) and class (likely_benign, ambiguous, likely_pathogenic), missense only |
| `uniprot_id`, `transcript_id` | UniProt and Ensembl transcript IDs |

## Notes
- **Missing values are expected.** Protein and AlphaMissense columns apply only to missense variants. gnomAD columns are empty when a variant was never observed, which is informative in itself.
- **Avoid label leakage.** Do not use `clinvar_clnsig_original`, `clinvar_review_status` or `review_stars` as features.
- **Validate by gene** (grouped cross-validation) to avoid leakage.
- **Research only.** This dataset is not for clinical diagnosis.

## Sources and licenses
- **ClinVar** (NCBI): public data. Cite Landrum et al., NAR 2018 (PMID 29165669).
- **gnomAD v4.1** (Broad Institute): CC0.
- **AlphaMissense** (Google DeepMind): CC BY 4.0. Cite Cheng et al., Science 2023.
- **phyloP 100-way:** UCSC Genome Browser.

This dataset is released under CC BY 4.0 by Rodolfo B.
