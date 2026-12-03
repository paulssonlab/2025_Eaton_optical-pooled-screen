# Review notes (branch `review-fixes`)

Changes and to-dos collected during review, before they are merged or published.

## Added: lDE24 (Z-ring library), to include in the Zenodo repack

- **Code (2026-12-03):** `Sequencing/lDE24/` (the lDE26 workflow with a 400 bps `guppy_config`; QC notebook writes
  `lDE24_df.tsv`) and `Image_Analysis/lDE24/` (notebooks 1–6 and 8 adapted from lDE26 with minimal edits, plus
  `image_processing_parameters/`). Ported from `LiLab_Notebooks_wAgents` (`misc/2022-08-24_snakemake_lDE24`,
  `misc/2022-08-19_lDE24_Image_Analysis`; working notes in `misc/2026-11-07_lDE24_Notes/BRIEF.md`).
- **Data:** added to the group-folder `Data/` on 2026-12-03, laid out like lDE26; not yet in the published deposit.
  - `Data/lDE24_Sequencing/`: `output.tsv`, `barcode_counts_dict.pkl`, `lDE24_df.tsv`, and the lDE20 design table
    `2021-04-20_Essential_KO_Lib_df_coords_corrected.tsv` (lDE24 is a sub-library of lDE20; byte-identical to the copy in
    `lDE20_Sequencing/`).
  - `Data/lDE24_Imaging/`: `2022-08-19_lDE24_Steady_State_df_Estimators_wStats.{csv,pkl}` and
    `2023-04-25_sgRNA_Timeseries_df.pkl` (notebook 6 keeps lDE26's file name).
  - All copied byte for byte from the run outputs on scratch (`sync_folder/2022-08-24_lDE24_Nanopore/`,
    `sync_folder/2022-08-19_lDE24_Run_1/`).
- **Pipeline settings that differ from lDE26:** barcode calling `remove_bit_list=[1,15,22,28]`, `hamming_thr=2`
  (kept after an exact-match re-check); notebook-3 trench offset `offset_x=-92 px`; CRISPRi induction at frame 40
  (3-min frames); no `NoTarget`/`OnlyPlasmid` controls, so notebook 8 runs without p-values (`include_pvals=False`).
- **Not used by any figure yet.**

## Zenodo repack: parts built and verified (2026-12-03), not yet published

- **Parts:** `/n/scratch/groups/hms/sysbio/paulsson/de64/zenodo_repack_2026-12-03/` (scratch: purged 45 days after last
  access). 94 parts `data.tar.zst.part00`–`part93`, 250 MiB each (last 33 MB), 24.41 GB, md5s in `parts.md5`. Same layout
  as the published record: `tar` of `Data/` (rooted at `Data/`, checkpoint copies included as before) → `zstd -3` →
  `split -b 262144000 -d -a 2`. The published parts (91, 23.59 GB) were made at a higher zstd level; same unpacking command.
- **Built by:** `pack.sbatch` in that folder (job 61682071). It streams the parts back through `zstd -dc | tar` and
  checks every file against `Data/` by sha256: **213 files, 0 mismatches, 0 missing.**
- **Contents vs. the published version** (compared with `Data_2026-01-07.zip`, the snapshot it was made from): the 7
  lDE24 files added (see "Added: lDE24") and the 2 lDE26 `Raw_Cell_Width_Data` tables changed (segregation columns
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
