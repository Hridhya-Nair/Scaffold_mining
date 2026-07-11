"""
Stage 1 — initial K-means clustering of a compound library.

"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from sklearn.cluster import KMeans

from scaffold_mining.io_utils import MoleculeRecord, load_molecules, write_molecules


def cluster_library(
    records: list[MoleculeRecord],
    n_clusters: int = 3,
    random_state: int = 0,
) -> list[MoleculeRecord]:
    """Cluster molecules by (MolWt, LogP) and return them with cluster set.
    """
    if not records:
        raise ValueError("No molecules to cluster -- check the input SDF.")

    if len(records) < n_clusters:
        raise ValueError(
            f"Cannot form {n_clusters} clusters from only {len(records)} molecules."
        )

    features = np.array([[r.molecular_weight, r.logp] for r in records])

    kmeans = KMeans(n_clusters=n_clusters, n_init=10, random_state=random_state)
    labels = kmeans.fit_predict(features)

    for record, label in zip(records, labels):
        record.cluster = int(label)

    return records


def run(input_sdf: str, output_sdf: str, n_clusters: int = 3, random_state: int = 0) -> None:
    """Load, cluster, and write -- the same three steps as the original script."""
    records = load_molecules(input_sdf)
    cluster_library(records, n_clusters=n_clusters, random_state=random_state)
    write_molecules(records, output_sdf)
    print(f"Clustered {len(records)} compounds into {n_clusters} clusters.")
    print(f"Wrote labelled SDF to {output_sdf}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Stage 1: K-means clustering of a compound library by MolWt/LogP."
    )
    parser.add_argument("input_sdf", type=Path, help="Input SDF file of compounds.")
    parser.add_argument(
        "output_sdf", type=Path, help="Output SDF file with Cluster property added."
    )
    parser.add_argument(
        "-k", "--n-clusters", type=int, default=3, help="Number of clusters (default: 3)."
    )
    parser.add_argument(
        "--random-state", type=int, default=0, help="Random seed for reproducibility (default: 0)."
    )
    args = parser.parse_args()
    run(str(args.input_sdf), str(args.output_sdf), n_clusters=args.n_clusters, random_state=args.random_state)


if __name__ == "__main__":
    main()
