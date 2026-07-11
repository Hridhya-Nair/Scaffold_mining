"""
Stage 3 -- extract a single compound by its number and export its
SMILES, MolBlock, and a 2D structure image.

"""

from __future__ import annotations

import argparse
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Draw

from scaffold_mining.io_utils import load_molecules


def extract_compound(input_sdf: str, compound_number: int):
    """Return the MoleculeRecord at the given 1-indexed compound number, or None."""
    records = load_molecules(input_sdf)
    for record in records:
        if record.compound_number == compound_number:
            return record
    return None


def export_compound(
    input_sdf: str,
    compound_number: int,
    output_image: str | Path | None = None,
    image_size: tuple[int, int] = (300, 300),
) -> dict:
    """Extract a compound and return its key properties as a dict.

    Also writes a 2D structure PNG unless output_image is None.
    Raises ValueError if the compound number isn't found, rather than
    printing and silently continuing -- callers (including the CLI) decide
    how to handle that.
    """
    record = extract_compound(input_sdf, compound_number)
    if record is None:
        raise ValueError(f"Compound number {compound_number} not found in {input_sdf}.")

    mol = record.mol
    smiles = Chem.MolToSmiles(mol)
    molblock = Chem.MolToMolBlock(mol)

    result = {
        "compound_number": record.compound_number,
        "smiles": smiles,
        "molecular_weight": record.molecular_weight,
        "logp": record.logp,
        "hbd": record.hbd,
        "hba": record.hba,
        "cluster": record.cluster,
        "molblock": molblock,
    }

    if output_image:
        AllChem.Compute2DCoords(mol)
        img = Draw.MolToImage(mol, size=image_size)
        img.save(output_image)
        result["image_path"] = str(output_image)

    return result


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Stage 3: extract a compound's SMILES, MolBlock, and 2D image."
    )
    parser.add_argument("input_sdf", type=Path, help="Clustered/filtered SDF file.")
    parser.add_argument("compound_number", type=int, help="1-indexed compound number to extract.")
    parser.add_argument(
        "--output-image",
        type=str,
        default=None,
        help="Path to save the 2D structure PNG (default: compound_<N>.png).",
    )
    args = parser.parse_args()

    output_image = args.output_image or f"compound_{args.compound_number}.png"

    try:
        result = export_compound(str(args.input_sdf), args.compound_number, output_image=output_image)
    except ValueError as exc:
        print(exc)
        return

    print(f"Compound number {result['compound_number']}:")
    print(f"  SMILES: {result['smiles']}")
    print(f"  Molecular weight: {result['molecular_weight']:.4f} Da")
    print(f"  LogP: {result['logp']:.4f}")
    print(f"  HBD: {result['hbd']}  HBA: {result['hba']}")
    print(f"  Cluster: {result['cluster']}")
    print(f"  Structure image saved to {result.get('image_path')}")


if __name__ == "__main__":
    main()
