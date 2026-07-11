"""
Stage 2 -- Lipinski-rule filtering and cluster visualisation.

"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

from scaffold_mining.io_utils import load_molecules, passes_lipinski


def filter_by_lipinski(
    records,
    mw_min: float,
    mw_max: float,
    logp_max: float,
    hbd_max: int,
    hba_max: int,
):
    """Returns only the records passing the given Lipinski-style bounds."""
    return [
        r
        for r in records
        if passes_lipinski(r, mw_min, mw_max, logp_max, hbd_max, hba_max)
    ]


def records_to_dataframe(records) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "CompoundNumber": [r.compound_number for r in records],
            "Cluster": [r.cluster for r in records],
            "MolecularWeight": [r.molecular_weight for r in records],
            "LogP": [r.logp for r in records],
            "HBD": [r.hbd for r in records],
            "HBA": [r.hba for r in records],
        }
    )


def recluster(df: pd.DataFrame, n_clusters: int, random_state: int = 0) -> pd.DataFrame:
    """Re-run KMeans on the filtered subset. Opt-in only -- see module docstring."""
    if len(df) < n_clusters:
        raise ValueError(
            f"Cannot form {n_clusters} clusters from only {len(df)} filtered compounds."
        )
    features = df[["MolecularWeight", "LogP", "HBD", "HBA"]].to_numpy()
    kmeans = KMeans(n_clusters=n_clusters, n_init=10, random_state=random_state)
    df = df.copy()
    df["Cluster"] = kmeans.fit_predict(features)
    return df


def plot_clusters(df: pd.DataFrame, output_path: str | Path | None = None, show: bool = True) -> None:
    """Scatter plot of MolWt vs LogP, coloured by cluster, labelled by compound number.
    """
    fig, ax = plt.subplots(figsize=(8, 6))

    unique_clusters = sorted(df["Cluster"].dropna().unique())
    cmap = plt.get_cmap("tab10")

    for i, cluster_label in enumerate(unique_clusters):
        subset = df[df["Cluster"] == cluster_label]
        ax.scatter(
            subset["MolecularWeight"],
            subset["LogP"],
            label=f"Cluster {int(cluster_label)} ({len(subset)} compounds)",
            color=cmap(i % 10),
        )
        for _, row in subset.iterrows():
            ax.annotate(
                int(row["CompoundNumber"]),
                (row["MolecularWeight"], row["LogP"]),
                textcoords="offset points",
                xytext=(0, 5),
                ha="center",
                fontsize=8,
            )

    ax.set_xlabel("Molecular weight")
    ax.set_ylabel("LogP")
    ax.set_title("K-means clustering (Lipinski filtered)")
    ax.legend()
    fig.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=150)
        print(f"Saved plot to {output_path}")
    if show:
        plt.show()
    plt.close(fig)


def run(
    input_sdf: str,
    mw_min: float,
    mw_max: float,
    logp_max: float,
    hbd_max: int,
    hba_max: int,
    output_csv: str | None = None,
    output_plot: str | None = None,
    show_plot: bool = True,
    do_recluster: bool = False,
    n_clusters: int = 3,
    random_state: int = 0,
) -> pd.DataFrame:
    records = load_molecules(input_sdf)

    if any(r.cluster is None for r in records) and not do_recluster:
        print(
            "Warning: some molecules have no Cluster property "
            "(did you run stage1_cluster.py first?). They will appear "
            "with Cluster=None unless you pass --recluster."
        )

    filtered = filter_by_lipinski(records, mw_min, mw_max, logp_max, hbd_max, hba_max)

    if not filtered:
        print("No compounds passed Lipinski's rule with the given bounds.")
        return pd.DataFrame()

    df = records_to_dataframe(filtered)

    if do_recluster:
        df = recluster(df, n_clusters=n_clusters, random_state=random_state)

    for cluster_label, group in df.groupby("Cluster"):
        print(f"Cluster {cluster_label}: {len(group)} compounds")
        print(group[["Cluster", "MolecularWeight", "LogP", "HBD", "HBA", "CompoundNumber"]])
        print()

    if output_csv:
        df.to_csv(output_csv, index=False)
        print(f"Saved filtered table to {output_csv}")

    plot_clusters(df, output_path=output_plot, show=show_plot)
    return df


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Stage 2: Lipinski filtering and cluster visualisation."
    )
    parser.add_argument("input_sdf", type=Path, help="Clustered SDF file from stage 1.")
    parser.add_argument("--mw-min", type=float, required=True, help="Minimum molecular weight.")
    parser.add_argument("--mw-max", type=float, required=True, help="Maximum molecular weight.")
    parser.add_argument("--logp-max", type=float, required=True, help="Maximum LogP.")
    parser.add_argument("--hbd-max", type=int, required=True, help="Maximum H-bond donors.")
    parser.add_argument("--hba-max", type=int, required=True, help="Maximum H-bond acceptors.")
    parser.add_argument("--output-csv", type=str, default=None, help="Optional path to save filtered table as CSV.")
    parser.add_argument("--output-plot", type=str, default=None, help="Optional path to save the scatter plot image.")
    parser.add_argument("--no-show", action="store_true", help="Don't open an interactive plot window.")
    parser.add_argument(
        "--recluster",
        action="store_true",
        help="Re-run KMeans on the filtered subset instead of keeping stage-1 cluster labels.",
    )
    parser.add_argument("-k", "--n-clusters", type=int, default=3, help="Clusters to use if --recluster is set.")
    parser.add_argument("--random-state", type=int, default=0, help="Random seed for --recluster.")
    args = parser.parse_args()

    run(
        input_sdf=str(args.input_sdf),
        mw_min=args.mw_min,
        mw_max=args.mw_max,
        logp_max=args.logp_max,
        hbd_max=args.hbd_max,
        hba_max=args.hba_max,
        output_csv=args.output_csv,
        output_plot=args.output_plot,
        show_plot=not args.no_show,
        do_recluster=args.recluster,
        n_clusters=args.n_clusters,
        random_state=args.random_state,
    )


if __name__ == "__main__":
    main()
