"""
run_pipeline.py -- chain all three scaffold-mining stages in one command.

Each stage also works standalone (see scaffold_mining/stage1_cluster.py,
stage2_lipinski_filter.py, stage3_extract.py) -- this just saves you from
manually passing one stage's output as the next stage's input.

"""

from __future__ import annotations

import argparse
from pathlib import Path

from scaffold_mining.stage1_cluster import run as run_stage1
from scaffold_mining.stage2_lipinski_filter import run as run_stage2
from scaffold_mining.stage3_extract import export_compound


def run_pipeline(
    input_sdf: str,
    output_dir: str,
    n_clusters: int,
    mw_min: float,
    mw_max: float,
    logp_max: float,
    hbd_max: int,
    hba_max: int,
    extract_compounds: list[int] | None,
    random_state: int = 0,
    show_plot: bool = False,
) -> None:
    output_dir_path = Path(output_dir)
    output_dir_path.mkdir(parents=True, exist_ok=True)

    clustered_sdf = output_dir_path / "clustered.sdf"
    filtered_csv = output_dir_path / "lipinski_filtered.csv"
    plot_path = output_dir_path / "clusters.png"

    print("=== Stage 1: clustering ===")
    run_stage1(input_sdf, str(clustered_sdf), n_clusters=n_clusters, random_state=random_state)

    print("\n=== Stage 2: Lipinski filtering ===")
    run_stage2(
        input_sdf=str(clustered_sdf),
        mw_min=mw_min,
        mw_max=mw_max,
        logp_max=logp_max,
        hbd_max=hbd_max,
        hba_max=hba_max,
        output_csv=str(filtered_csv),
        output_plot=str(plot_path),
        show_plot=show_plot,
        do_recluster=False,
    )

    if extract_compounds:
        print("\n=== Stage 3: extracting selected compounds ===")
        for compound_number in extract_compounds:
            image_path = output_dir_path / f"compound_{compound_number}.png"
            try:
                result = export_compound(str(clustered_sdf), compound_number, output_image=image_path)
                print(f"Compound {compound_number}: {result['smiles']} -> {image_path}")
            except ValueError as exc:
                print(exc)

    print(f"\nDone. Outputs in {output_dir_path}/")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run the full scaffold mining pipeline: cluster -> filter -> extract.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("input_sdf", type=Path, help="Input SDF file of compounds.")
    parser.add_argument("output_dir", type=Path, help="Directory to write all outputs into.")
    parser.add_argument("-k", "--n-clusters", type=int, default=3, help="Number of clusters for stage 1.")
    parser.add_argument("--mw-min", type=float, required=True, help="Minimum molecular weight for Lipinski filter.")
    parser.add_argument("--mw-max", type=float, required=True, help="Maximum molecular weight for Lipinski filter.")
    parser.add_argument("--logp-max", type=float, required=True, help="Maximum LogP for Lipinski filter.")
    parser.add_argument("--hbd-max", type=int, required=True, help="Maximum H-bond donors for Lipinski filter.")
    parser.add_argument("--hba-max", type=int, required=True, help="Maximum H-bond acceptors for Lipinski filter.")
    parser.add_argument(
        "--extract",
        type=int,
        nargs="*",
        default=None,
        help="Compound numbers to extract structure images/SMILES for after filtering.",
    )
    parser.add_argument("--random-state", type=int, default=0, help="Random seed for clustering.")
    parser.add_argument("--show-plot", action="store_true", help="Open an interactive plot window.")
    args = parser.parse_args()

    run_pipeline(
        input_sdf=str(args.input_sdf),
        output_dir=str(args.output_dir),
        n_clusters=args.n_clusters,
        mw_min=args.mw_min,
        mw_max=args.mw_max,
        logp_max=args.logp_max,
        hbd_max=args.hbd_max,
        hba_max=args.hba_max,
        extract_compounds=args.extract,
        random_state=args.random_state,
        show_plot=args.show_plot,
    )


if __name__ == "__main__":
    main()
