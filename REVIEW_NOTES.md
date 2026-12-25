# Review notes (branch `review-fixes`)

Changes and to-dos collected during review, before they are merged or published.

## RNA-seq of knockdown strains added (pipeline, tables and Figure R1)

- **What (2026-12-25):** RNA-seq of ten CRISPRi knockdown strains (DE917–DE926) and two control strains (DE927
  non-targeting guide, DE928 no guide); paired-end Illumina, one library per strain, no replicates.
- **Code:** `Sequencing/RNAseq_Knockdown_Strains/` added: a Snakemake pipeline (salmon 1.10.0, `-l ISR
  --validateMappings`, genome as decoy, one transcript per gene) and `Count_QC_and_Export.ipynb`. Ported from
  `LiLab_Notebooks_wAgents` (`misc/2026-12-23_RNAseq_Analysis`; record in `README.md` there, decisions in
  `BRIEF.md`). Committed 2026-12-25 (`4e877ec`). `samples.tsv` is force-added past the `*.tsv` rule of `.gitignore`.
  The export notebook runs in the `rnaseq` environment (`repros/repro_rnaseq/`): the pipeline's pickles are numpy 2
  and `crispri` cannot read them.
- **Check against an earlier quantification:** the pipeline was run on the reads (15 Slurm jobs). Read pairs and
  mapped pairs are identical in all 12 libraries; counts differ by at most 0.05 reads outside the rRNA genes and 8.6
  reads within them. No call in the figure changes.
- **Reads:** durable copy in `/n/groups/paulsson/de64/nanopore/dev_notebooks/2026-12-23_RNAseq_Knockdown_Strains/`
  (`fastq/`, 24 files, 32.5 GB, md5-checked, and `reference/`), copied from standby.
  The paths at the top of the `Snakefile` are the scratch copy the run used (purged 45 days after last access), as
  in `Marker_Frequency_Analysis`. The run's `logs_slurm/` is not in the repo.
- **Data:** `Data/RNAseq_Knockdown_Strains/` added to the group-folder `Data/` (2026-12-25):
  `Final_RNAseq_Counts.pkl` and `Final_RNAseq_Mapping_Stats.pkl` from the pipeline, `RNAseq_Counts.csv` and
  `RNAseq_Libraries.csv` from the export notebook.
- **Figure:** `Figures/Figure_R1.ipynb` (provisional name). Reads the two CSVs, the genome and the lDE20 clustering
  tables; outputs `2024-11-23_Figure_Notebooks/R1/Volcano_Plots.png` (R1A) and `Depletion_Bars.png` (R1B). The
  notebook is written by `rnaseq_extraction/notebook/build_rnaseq_notebook.py` in the working folder.
- **Analysis decisions (Daniel, 2026-12-25):** the control-noise threshold is taken over the 3,030 tested genes,
  without the rRNA genes: 1.204 log2 (56.6 %); with them it was 1.262 (58.3 %). Targets the libraries do not
  resolve are drawn as hatched bars, by a rule in the notebook (*yfaU*, *ykgE*, *yhcN*, *yejF* in DE919). The
  per-class counts of depleted transcripts are no longer computed.
- **Still to do:**
  - Deposit the reads. The deposit sentence in `README.md` and `Sequencing/README.md` (PRJNA1205775) does not
    cover them yet; check it once they are deposited.
  - Rebuild the Data zip and the Zenodo parts: neither holds `Data/RNAseq_Knockdown_Strains/` (four files).
  - Legend, Methods wording and final figure number. The Methods draft quotes 1.262 (58.3 %); the notebook gives
    1.204 (56.6 %). The deferred wording items are in `BRIEF.md` of the working folder.
  - `README.md`: figure list and the description of `Sequencing/`, once the figure has its number.
  - Cluster names in the figure (Narrow I against II) to be checked when the pieces are assembled.
- **Not checked:** Snakemake was not run from the repo location (the files are identical to those that ran); the
  `rnaseq` environment was not rebuilt from the lockfile.

## lpxK and accA knockdown isolates added (code, tables and Figure FA1B)

- **What (2026-12-20):** two runs of CRISPRi knockdown isolates in WT, ΔrelA and ΔrelA ΔspoT backgrounds: lpxK
  (2023-09-11, Ti5, one headpath per strain, 111 timepoints) and accA (2026-12-15, Ti7, one headpath with the three
  strains in consecutive FOV blocks, 145 timepoints). 10-min frames, mCherry only, no barcodes, no flat field.
- **Code:** `Image_Analysis/lpxK_accA_ppGpp0_Strains/` added: notebooks 1, 2, 3 (one copy per headpath) and 5 as run,
  plus each headpath's `.par` files in `image_processing_parameters/{accA,lpxK_WT,lpxK_relA,lpxK_ppGpp0}/`. Ported
  from `LiLab_Notebooks_wAgents` (`misc/2026-12-18_lpxK_accA_KD_ppGpp0`; every value and its reason is in
  `parameters.txt` there, state in `HANDOFF_2026-12-20.md`). No code change in the port. Committed 2026-12-23 (`af7c52f`).
- **Data (2026-12-21):** `Data/lpxK_accA_Knockdowns/` added to the group-folder `Data/`:
  `lpxK_accA_Timepoints_df.csv` (15,663,605 rows, 2.4 GB) and `lpxK_accA_Growth_df.csv` (12,474,814 rows, 1.5 GB),
  written by the new `6_Figure_Table_Export.ipynb` from the merged tables of notebook 5 on scratch. Id, time,
  measurement and `Condition` columns only, as in `Data/Validation_Imaging/`; growth rates per hour. Every column
  is identical to the scratch table (job 63690537). `Length` is the rescaled one; `Length Rescaling` is the
  trench's factor, so `Length`/`Length Rescaling` is the measured length. The cell-cycle table is not exported.
- **Figure (2026-12-21, replaced 2026-12-23):** the provisional `Figures/Figure_F1.ipynb` ("Supplementary
  Fig. F1") was deleted on 2026-12-23; its panel is now Figure FA1B of `Figures/Figure_FA1.ipynb` (commit
  `64ffec5`, with `Figure_FA2.ipynb`). Reads only the two CSVs; output
  `2024-11-23_Figure_Notebooks/FA1/Knockdown_Timeseries.png`. Median volume growth rate divided by ln 2 and median
  cell length in 40-min bins (a bin is drawn if it holds at least 50 measurements from at least 100 trenches),
  dashed line at 2 h. Decided by Daniel 2026-12-21: rescaled length (all strains start at 4.2 µm
  by construction; unrescaled, ΔrelA ΔspoT starts at 5.3 µm against 4.0–4.1 for WT, so the legend must say so);
  accA induction was at 2 h (confirmed; there is no protocol file).
- **Small zip (2026-12-21):** `~/Data_lpxK_accA_Knockdowns_2026-12-07.zip` (968 MB, the two CSVs under
  `Data/lpxK_accA_Knockdowns/`, sha256 checked against `Data/`), for transfer ahead of the full rebuild.
- **Settings that differ from `Translation_Depletion_Strains`:** notebook 1 keeps only the centre of each accA field
  (x 1443-2653 px), because neighbouring fields overlap; notebook 3 applies no R² cut to the instantaneous growth
  table (the cut overstated slow growth after knockdown) and keeps rates above -0.5 per hour; lpxK segmentation
  uses `Global Threshold` 8 (18 in 2024).
- **Needs TrenchRipper commit `73b8ad7`** (on `master`, 2026-12-20): before it, removing trenches between
  `generate_kymographs` and `post_process` left a stale index in `kymograph/metadata`.
- **Still to do:**
  - Rebuild `Data_2026-12-07.zip`: `Data/` now has 211 files, the zip 209 (it lacks the two CSVs above). The Zenodo
    parts are older still (next sections).
  - Figure legend and final figure number.
  - Late lpxK ΔrelA ΔspoT filaments that reach the edge of the trench crop are dropped by `Border Buffer`, so late
    cell length in that strain is a lower bound.

## lDE31 replaces lDE24 (Z-ring library), to include in the next Zenodo repack

- **What (2026-12-14):** lDE31 is the lDE26 guide library (plasmid library plDE26) in a ZapA-sfGFP,
  `pRpsL-mKate2Hyb` background, imaged 2026-12-07 (395 FOVs, 5-min frames, 10 h, induction at 2 h). It takes lDE24's
  place; unlike lDE24 it has `NoTarget` controls, so notebook 8 keeps its p-values.
- **Code:** `Image_Analysis/lDE31/` added (notebooks 1–6 and 8 as run, plus the run's `.par` files in
  `image_processing_parameters/`); `Image_Analysis/lDE24/` removed. Ported from `LiLab_Notebooks_wAgents`
  (`misc/2026-12-07_lDE31_Image_Analysis`; working notes `misc/2026-12-19_lDE31_Notes/BRIEF.md`). Only code change in
  the port: notebook 1's sequencing table → `../../Sequencing/lDE26/lDE26_df.tsv`. No new sequencing: lDE31 reuses
  lDE26's barcode table.
- **Data:** `Data/lDE31_Imaging/` added to the group-folder `Data/` (2026-12-14):
  `2026-12-07_lDE31_Steady_State_df_Estimators_wStats.{csv,pkl}` and `2023-04-25_sgRNA_Timeseries_df.pkl` (notebook 6
  keeps lDE26's file name), byte for byte from `sync_folder/2026-12-07_lDE31_Run_1/` on scratch.
- **lDE24 removed (2026-12-14):** `Sequencing/lDE24/` deleted from the repo (history and
  `LiLab_Notebooks_wAgents/misc/2022-08-24_snakemake_lDE24` keep it). `Data/lDE24_Sequencing/` and `Data/lDE24_Imaging/`
  (7 files) moved out of `Data/` to `/n/groups/paulsson/de64/lDE24_Data_archive/`, the only durable copy of lDE24's
  final tables.
- **Zip rebuilt (2026-12-14):** `/n/groups/paulsson/de64/Data_2026-12-07.zip` rebuilt from the current `Data/`
  (`zip_data_lDE31.sbatch` in the repack folder, job 62923547; written to a temporary name, checked against `Data/` by
  sha256, then moved into place; log `zipdata_lDE31_62923547.log`). **209 files, 0 missing or mismatched, 0 extra;
  24.71 GB** (the 213 before, minus 7 lDE24, plus 3 lDE31).
- **Still to do:**
  - The 2026-12-03 Zenodo parts (next section) still hold lDE24 and no lDE31; not rebuilt.
  - Z-ring analysis tables (separate work, `misc/2026-12-12_lDE31_ZRing_Exploration`) are to be added later, which
    means another zip rebuild.
- **Pipeline settings that differ from lDE26:** 2304 × 4096 px at 0.115 µm/px (Ti7, 40x), channels `RFP` / `GFP`;
  barcode trenches found on the FISH projection (GFP, Cy5, Cy7; TrenchRipper v1.0.7); barcode calling
  `remove_bit_list=[]`, `hamming_thr=2`; notebook-3 trench offset `offset_x=-4 px`, `offset_y=-5 px`; induction at
  frame 24; dark image subtracted in camera counts. No FOVs excluded for focus (38 of 395 are defocused in RFP; see
  the brief).
- **Not used by any figure yet.**

## Zenodo repack: parts built and verified (2026-12-03), not yet published

- **Parts:** `/n/scratch/groups/hms/sysbio/paulsson/de64/zenodo_repack_2026-12-03/` (scratch: purged 45 days after last
  access). 94 parts `data.tar.zst.part00`–`part93`, 250 MiB each (last 33 MB), 24.41 GB, md5s in `parts.md5`. Same layout
  as the published record: `tar` of `Data/` (rooted at `Data/`, checkpoint copies included as before) → `zstd -3` →
  `split -b 262144000 -d -a 2`. The published parts (91, 23.59 GB) were made at a higher zstd level; same unpacking command.
- **Built by:** `pack.sbatch` in that folder (job 61682071). It streams the parts back through `zstd -dc | tar` and
  checks every file against `Data/` by sha256: **213 files, 0 mismatches, 0 missing.**
- **Contents vs. the published version** (compared with `Data_2026-01-07.zip`, the snapshot it was made from): the 7
  lDE24 files added (now superseded by lDE31, see the section above) and the 2 lDE26 `Raw_Cell_Width_Data` tables changed (segregation columns
  removed, below); the other 204 files unchanged.
- **To publish (Daniel):** `zenodo_new_version.py` in that folder makes a new-version draft of record 18174415, deletes
  the carried-over parts, uploads the 94 new ones and checks each md5 (`ZENODO_TOKEN` from the environment; dry run
  without `--go`; resumable). Then review the draft (add a version note: lDE24 data added, lDE26 segregation columns
  removed) and press Publish. The concept DOI (10.5281/zenodo.14537795) cited in the README stays valid.

## Zenodo repack: why (lDE26 segregation columns removed)

The group-folder copy of the Zenodo data now differs from the published deposit
(doi:10.5281/zenodo.14537795, record 18174415). Re-tar and recompress `Data/` (the deposit is split
`data.tar.zst` parts) and publish a new version of the record.

- **Changed (2026-11-05):** `2024-11-23_Figure_Notebooks/Data/lDE26_Imaging/Raw_Cell_Width_Data.{csv,pkl}` in the
  group folder (`/home/de64/group/de64/CRISPRi_Libraries/dev_notebooks/`).
  - **Removed:** `Segregation time (s)`, `Segregation Length`, `Segregation Volume`, `Segregation Surface Area`,
    `D Period`.
  - **Shapes:** csv 117 → 112 columns, pkl 116 → 111; 41,741 rows.
  - **Everything else unchanged:** the csv fields are byte-identical as text, and the pkl's other columns are equal.
  - **Originals:** kept in `~/lDE26_segregation_fix/original/`.
- **Why:** those columns came from an unpublished segregation analysis (`dev_notebooks/2023-11-01_lDE26_Final/3b_Segregation_Analysis.ipynb`).
  Its join paired bottom-lane cells with the wrong cell, about half of all cells. Details and checks:
  `~/lDE26_segregation_bug.md`.
- **Effect on the paper:** none. The only reader, `Figures/Figure_S13.ipynb`, uses `Mid-Cycle time (s)`,
  `Division: Volume` and `Division: Width`, so it gives the same figure. Notebook 6 has the segregation features
  commented out, and the steady-state estimators don't include them.
- **Old zip archived (2026-12-03):** `Data.zip` next to `Data/` (the 2026-01-07 snapshot, matching the published
  deposit's contents) renamed to `Data_2026-01-07.zip` and kept for now; not rebuilt.
- **Related:** the trenchripper fix for future runs is commit `a7964bd` on branch `review-fixes` of
  paulssonlab/TrenchRipper (not pushed). `projection.py` now relabels masks the way tracking does, so
  Cell Projection ID = Segment Index.
