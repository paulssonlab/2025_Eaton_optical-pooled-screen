## Reproducibility: software + OS

This repo uses **micromamba/conda** environments. For each environment YAML in the repository, we record:

- Fully pinned export (includes versions and build strings): `*-conda-env-export.yml`
- Package list (includes versions): `*-conda-list.txt`
- Explicit lockfile (fully pinned, rebuildable): `*-conda-explicit.lock`
- pip freeze (if pip is present): `*-pip-freeze.txt`

### Operating system / platform

- Platform details: `repros/repro_rnaseq/platform.txt`

### Environments discovered in subdirectories

| Env YAML path | Conda env name | Exports |
|---|---:|---|
| `./Sequencing/RNAseq_Knockdown_Strains/environment.yml` | `rnaseq` | ./repros/repro_rnaseq/envs/rnaseq_environment-conda-env-export.yml<br>./repros/repro_rnaseq/envs/rnaseq_environment-conda-list.txt<br>./repros/repro_rnaseq/envs/rnaseq_environment-conda-explicit.lock<br>./repros/repro_rnaseq/envs/rnaseq_environment-pip-freeze.txt |
