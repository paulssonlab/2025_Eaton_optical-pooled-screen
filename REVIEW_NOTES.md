# Review notes (branch `review-fixes`)

Changes and to-dos collected during review, before they are merged or published.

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
