# Scaffold mining: K-means clustering and Lipinski filtering

A small, reproducible pipeline for clustering a compound library by physicochemical
descriptors, filtering for drug-likeness (Lipinski's rule of five), and extracting
individual hits for downstream structural work.

This was developed as the compound-library mining stage of a Master's research project
in computational drug discovery, screening known/investigational EGFR kinase inhibitors
and their derivatives (benzimidazole-scaffold library, ~4,800 compounds narrowed to a
shortlist of drug-like hits). The full thesis also included homology modeling, molecular
docking (AutoDock Vina), and molecular dynamics (GROMACS) on the resulting hits against
wild-type and mutant EGFR — those stages used GUI-based tools and aren't represented as
code here. This repository covers the scriptable, descriptor-based mining stage.

## What it does

```
compound library (.sdf)
        |
        v
[1] cluster by MolWt + LogP (K-means)
        |
        v
[2] filter by Lipinski's rule -> visualize clusters
        |
        v
[3] extract a chosen compound -> SMILES, MolBlock, 2D structure image
```

Each stage is a standalone script with a command-line interface, and `run_pipeline.py`
chains all three together.

## Quick start

```bash
pip install -r requirements.txt

# Run the full pipeline on the bundled example library
python run_pipeline.py example_data/example_compounds.sdf results/ \
    --mw-min 50 --mw-max 400 --logp-max 6 --hbd-max 5 --hba-max 8 \
    --extract 1 5
```

This writes `results/clustered.sdf`, `results/lipinski_filtered.csv`,
`results/clusters.png`, and a 2D structure PNG for each compound number passed to
`--extract`.

## Running stages individually

Each stage can be run on its own, which is useful if you want to inspect or hand-tune
the output of one step before moving to the next.

**Stage 1 — cluster a raw compound library:**
```bash
python -m scaffold_mining.stage1_cluster compounds.sdf clustered.sdf -k 3
```

**Stage 2 — filter by Lipinski's rule and plot:**
```bash
python -m scaffold_mining.stage2_lipinski_filter clustered.sdf \
    --mw-min 560 --mw-max 600 --logp-max 2.78 --hbd-max 4 --hba-max 13 \
    --output-csv filtered.csv --output-plot clusters.png
```
By default this keeps the cluster labels assigned in stage 1. Pass `--recluster` if you
want to re-run K-means on just the filtered subset instead (useful if the filtered hits
have their own internal structure worth separating).

**Stage 3 — extract one compound by number:**
```bash
python -m scaffold_mining.stage3_extract clustered.sdf 2608 --output-image hit_2608.png
```

## Choosing Lipinski bounds

The classic rule of five is MW ≤ 500, LogP ≤ 5, HBD ≤ 5, HBA ≤ 10. This pipeline takes
bounds as explicit arguments rather than hardcoding them, since a common real use case is
filtering around a known reference compound's own properties (for example, keeping
derivatives within a window of a lead compound's molecular weight) rather than the
generic rule. Pass whatever bounds suit your reference compound or library.

## Repository structure

```
scaffold_mining/
    io_utils.py              # shared SDF loading + descriptor calculation
    stage1_cluster.py         # K-means clustering by MolWt/LogP
    stage2_lipinski_filter.py # Lipinski filtering + cluster plot
    stage3_extract.py         # per-compound extraction (SMILES/MolBlock/image)
run_pipeline.py                # chains all three stages
example_data/
    example_compounds.sdf      # 10 small known molecules, for trying the pipeline
requirements.txt
```

## Dependencies

- [RDKit](https://www.rdkit.org/)
- NumPy, pandas, scikit-learn, matplotlib, Pillow

## Notes on scope

This pipeline clusters and filters by molecular descriptors only — it does not perform
docking, scoring against a target structure, or any 3D structural analysis. It's a
pre-filtering step meant to narrow a large library down to a manageable, drug-like
shortlist before those downstream structural methods are applied.

## Author

Developed by Hridhya Nair, as part of Master's research in the School of Biotechnology
and Bioinformatics, D. Y. Patil Deemed to be University, Navi Mumbai, under the guidance
of Dr. Pramodkumar P. Gupta.

## Citing this repository

If you use this pipeline, please cite it using the metadata in
[`CITATION.cff`](CITATION.cff) (GitHub renders a "Cite this repository" button on the
repo page automatically once this file is present).

## References

This pipeline implements established cheminformatics methods; please cite the original
sources alongside this repository where relevant:

- Lipinski, C.A., Lombardo, F., Dominy, B.W., Feeney, P.J., 2001. Experimental and
  computational approaches to estimate solubility and permeability in drug discovery and
  development settings. *Adv. Drug Deliv. Rev.* 46, 3-26.
  https://doi.org/10.1016/S0169-409X(00)00129-0
- RDKit: Open-source cheminformatics. https://www.rdkit.org
- Pedregosa, F. et al., 2011. Scikit-learn: Machine Learning in Python. *J. Mach. Learn.
  Res.* 12, 2825-2830.
