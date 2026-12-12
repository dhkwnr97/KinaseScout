"""Build an independent Morgan space for new structures."""

import numpy as np

from .reference import Panel

# Disconnected fragments encountered in the pinned PKIS1 structures.
SPECTATORS = (
    "Cl",
    "[Cl-]",
    "O",
    "[Li+]",
    "O=C(O)C(F)(F)F",
    "O=C(O)C(=O)O",
    "O=C(O)C(O)C(O)C(=O)O",
    r"O=C(O)/C=C\C(=O)O",
    "O=C(O)/C=C/C(=O)O",
    "CS(=O)(=O)O",
    "O=S(=O)(O)O",
)


def morgan(panel: Panel, smiles: str) -> tuple[np.ndarray, np.ndarray, str]:
    if not panel.structures:
        raise ValueError("SMILES input requires the pinned PKIS1 structure file.")
    try:
        from rdkit import Chem, DataStructs, rdBase
        from rdkit.Chem import rdFingerprintGenerator
    except ImportError as err:
        raise ValueError("Install the chem extra for SMILES queries.") from err

    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=2048, includeChirality=True
    )
    spectators = {Chem.CanonSmiles(s) for s in SPECTATORS}

    def fingerprint(smi):
        if len(smi) > 4096 or any(c.isspace() for c in smi):
            raise ValueError("Provide a SMILES string without a name.")
        with rdBase.BlockLogs():
            molecule = Chem.MolFromSmiles(smi)
        if (
            not molecule
            or not molecule.GetNumAtoms()
            or any(a.GetAtomicNum() == 0 for a in molecule.GetAtoms())
        ):
            raise ValueError("Invalid or incomplete molecular structure.")
        parts = Chem.GetMolFrags(molecule, asMols=True)
        parents = [part for part in parts if Chem.MolToSmiles(part) not in spectators]
        if len(parents) != 1 or not any(a.GetAtomicNum() == 6 for a in parents[0].GetAtoms()):
            raise ValueError("Expected one organic parent after removing known counterions.")
        return generator.GetFingerprint(parents[0])

    query = fingerprint(smiles)
    bits = [fingerprint(panel.structures[key]) for key in panel.compounds]
    matrix = np.array([DataStructs.BulkTanimotoSimilarity(fp, bits) for fp in bits])
    weights = np.array(DataStructs.BulkTanimotoSimilarity(query, bits))
    return matrix, weights, f"Morgan radius 2, 2048 bits, chiral, RDKit {rdBase.rdkitVersion}"
