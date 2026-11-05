# Review notes (branch `review-fixes`)

Changes and to-dos collected during review, before they are merged or published.

## To do: Zenodo repack (lDE26 segregation columns removed)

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
- **Still old:** `Data.zip` next to `Data/` (2026-01-07) still holds the original files. Rebuild it too, or
  drop it, when repacking.
- **Related:** the trenchripper fix for future runs is commit `a7964bd` on branch `review-fixes` of
  paulssonlab/TrenchRipper (not pushed). `projection.py` now relabels masks the way tracking does, so
  Cell Projection ID = Segment Index.
