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
    # Stereochemistry explicitly reported for the two ChEMBL source salts.
    "O[C@H]([C@@H](O)C(=O)O)C(=O)O",
    r"O=C(O)/C=C\C(=O)O",
    "O=C(O)/C=C/C(=O)O",
    "CS(=O)(=O)O",
    "O=S(=O)(O)O",
)


def _parse(smi, spectators):
    from rdkit import Chem, rdBase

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
    parents, removed = [], []
    for part in Chem.GetMolFrags(molecule, asMols=True):
        label = Chem.MolToSmiles(part)
        if label in spectators:
            removed.append(label)
        else:
            parents.append(part)
    if len(parents) != 1 or not any(a.GetAtomicNum() == 6 for a in parents[0].GetAtoms()):
        raise ValueError("Expected one organic parent after removing known counterions.")
    return molecule, parents[0], removed


def audit_structure(smiles: str) -> dict:
    """Explicit local audit. Preserve charge, stereochemistry and tautomer selection."""
    from rdkit import Chem, rdBase

    molecule, parent, removed = _parse(smiles, {Chem.CanonSmiles(s) for s in SPECTATORS})
    full = Chem.MolToInchiKey(molecule)
    key = Chem.MolToInchiKey(parent)
    if not full or not key:
        raise ValueError("Could not identify the full structure and parent.")
    centers = Chem.FindMolChiralCenters(parent, includeUnassigned=True)
    return dict(
        smiles=smiles,
        canonical=Chem.MolToSmiles(molecule),
        full_key=full,
        parent=Chem.MolToSmiles(parent),
        parent_key=key,
        connectivity=key[:14],
        removed=removed,
        unassigned_centers=sum(tag == "?" for _, tag in centers),
        method="PKIS1 spectator list v2",
        rdkit=rdBase.rdkitVersion,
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
        _, parent, _ = _parse(smi, spectators)
        return generator.GetFingerprint(parent)

    query = fingerprint(smiles)
    bits = [fingerprint(panel.structures[key]) for key in panel.compounds]
    matrix = np.array([DataStructs.BulkTanimotoSimilarity(fp, bits) for fp in bits])
    weights = np.array(DataStructs.BulkTanimotoSimilarity(query, bits))
    return matrix, weights, f"Morgan radius 2, 2048 bits, chiral, RDKit {rdBase.rdkitVersion}"
