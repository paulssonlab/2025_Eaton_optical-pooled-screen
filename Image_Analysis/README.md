# Image_Analysis

This folder contains notebooks for mother machine time-lapse image analysis across multiple experimental datasets (organized by library/run ID). See the associated paper for detailed description of each library.

## Contents

#### GFP Library

- `lDE15/` - **two-variant GFP library (GFPmut2 vs DarkGFP)** used to benchmark end-to-end genotyping accuracy (FISH barcode calling + sequencing lookup).

#### CRISPRi Libraries

- `lDE20/` — **Essentialome-wide mismatch-CRISPRi screen**  pooled sgRNA library imaged in mother machine to quantify growth/morphology dynamics before and after CRISPRi induction.
- `lDE26/` — **HU-mCherry nucleoid-reporter CRISPRi library** selected strong sgRNA library enabling nucleoid phenotyping alongside standard growth/morphology.
- `lDE28/` — Same HU-mCherry CRISPRi library in a **ΔrelA background** (SpoT intact) used to dissect RelA-independent regulation in translation/growth-law phenotypes.
- `lDE30/` — Same HU-mCherry CRISPRi library in a **ΔrelA ΔspoT background** (no (p)ppGpp) used to test which scalings/phenotypes require (p)ppGpp.
- `lDE31/` — **ZapA-sfGFP Z-ring-reporter CRISPRi library**: the `lDE26` sgRNA library (736 sgRNAs, 509 genes, with `NoTarget` controls; barcode table `../Sequencing/lDE26/lDE26_df.tsv`) in a ZapA-sfGFP, cytoplasmic-mKate2Hyb background (cells segmented on the red channel), imaged every 5 min for 10 h with dCas9 induced at 2 h. Notebooks follow `lDE26/`, with `1b_ZRing_Mapping.ipynb` (Z-ring detection and mapping to cells) in place of `1b_Nucleoid_Mapping.ipynb`. Barcode trenches are found on a projection of the FISH channels, which needs TrenchRipper ≥ 1.0.7; Z-ring detection needs TrenchRipper commit `189be2a` or later.

#### Strain Isolates

- `lDE20_Validation/` — **Individually cloned CRISPRi isolates** (derived from library hits) imaged as single strains to validate pooled phenotypes.
- `DE32_Control/` — **Long-term control imaging dataset** (no CRISPRi perturbation) used to confirm stability of measured phenotype distributions over extended imaging.
- `Translation_Depletion_Strains/` — **Targeted translation-perturbation isolates** (initiation/elongation/translocation-related perturbations) used for mechanistic follow-up of size–growth and ribosome/(p)ppGpp-linked phenotypes.
- `lpxK_accA_ppGpp0_Strains/` — **lpxK and accA CRISPRi knockdown isolates in WT, ΔrelA and ΔrelA ΔspoT backgrounds** two runs (lpxK and accA) imaged every 10 min with the knockdown induced at 2 h, processed together to compare growth after knockdown with and without (p)ppGpp. Notebooks follow `Translation_Depletion_Strains/`, with one copy of notebook 3 per headpath; notebook 6 writes the per-measurement tables read by `Figures/Figure_FA1.ipynb`. The accA run keeps only the centre of each field (notebook 1), which needs TrenchRipper commit `73b8ad7` or later.
- `Example_Analysis/` — **Small, self-contained example dataset** intended to demonstrate the analysis workflow end-to-end on a compact subset of data.