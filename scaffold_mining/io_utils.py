"""
Shared I/O and molecular descriptor helpers used by every stage of the
scaffold mining pipeline.

"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Descriptors


@dataclass
class MoleculeRecord:
    """A single molecule plus the descriptors the pipeline cares about.
    """

    compound_number: int
    mol: Chem.Mol
    molecular_weight: float
    logp: float
    hbd: int
    hba: int
    cluster: int | None = None


def load_molecules(sdf_path: str | Path) -> list[MoleculeRecord]:
    """Load every valid molecule from an SDF file and compute descriptors.
    """
    sdf_path = Path(sdf_path)
    if not sdf_path.exists():
        raise FileNotFoundError(f"SDF file not found: {sdf_path}")

    supplier = Chem.SDMolSupplier(str(sdf_path))
    records: list[MoleculeRecord] = []

    for idx, mol in enumerate(supplier, start=1):
        if mol is None:
            continue

        cluster = None
        if mol.HasProp("Cluster"):
            cluster = int(mol.GetProp("Cluster"))

        records.append(
            MoleculeRecord(
                compound_number=idx,
                mol=mol,
                molecular_weight=Descriptors.ExactMolWt(mol),
                logp=Descriptors.MolLogP(mol),
                hbd=Descriptors.NumHDonors(mol),
                hba=Descriptors.NumHAcceptors(mol),
                cluster=cluster,
            )
        )

    return records


def write_molecules(records: list[MoleculeRecord], output_path: str | Path) -> None:
    """Write molecules back out to an SDF file, stamping the Cluster property.
    """
    output_path = Path(output_path)
    writer = Chem.SDWriter(str(output_path))

    for record in records:
        if record.cluster is not None:
            record.mol.SetProp("Cluster", str(record.cluster))
        writer.write(record.mol)

    writer.close()


def passes_lipinski(
    record: MoleculeRecord,
    mw_min: float,
    mw_max: float,
    logp_max: float,
    hbd_max: int,
    hba_max: int,
) -> bool:
    """Check a molecule against a (possibly customised) Lipinski-style filter.
    """
    return (
        mw_min <= record.molecular_weight <= mw_max
        and record.logp <= logp_max
        and record.hbd <= hbd_max
        and record.hba <= hba_max
    )
