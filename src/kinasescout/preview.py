"""Read-only evidence for the 0.5 research preview. No inference authority."""

from .reference import ACTIVITY, DISTANCE, HASHES, Panel

# Frozen subset of docs/v0.5/construct_grades.csv. No sequences or coordinates.
_AUDIT = {
    "AKT1": ("C", "P31749", "3MVH", "A"),
    "AKT2": ("B", "P31751", "3E87", "B"),
    "Aurora.C": ("C", "Q9UQB9", "6GR8", "A"),
    "BRAF": ("C", "P15056", "4E4X", "A"),
    "CHEK1": ("C", "O14757", "4HYI", "A"),
    "CK1.g1": ("D", "Q9HCP0", "", ""),
    "CK1.g3": ("D", "Q9Y6M4", "", ""),
    "DYRK2": ("D", "Q92630", "", ""),
    "FER": ("D", "P16591", "", ""),
    "GSK3B": ("D", "P49841", "", ""),
    "HIPK1": ("D", "Q86Z02", "", ""),
    "IKKA": ("C", "O15111", "5EBZ", "D"),
    "INSR": ("D", "P06213", "", ""),
    "ITK": ("C", "Q08881", "4KIO", "C"),
    "JAK1": ("D", "P23458", "", ""),
    "JAK2": ("D", "O60674", "", ""),
    "JAK3": ("D", "P52333", "", ""),
    "JNK2": ("D", "P45984", "", ""),
    "KDR": ("C", "P35968", "4AG8", "A"),
    "LYNA": ("D", "P07948", "", ""),
    "LYNB": ("D", "P07948", "", ""),
    "MARK3": ("C", "P27448", "2QNJ", "B"),
    "MELK": ("C", "Q14680", "4BKY", "A"),
    "MET": ("C", "P08581", "4GG5", "A"),
    "MSK1": ("D", "O75582", "", ""),
    "MSK2": ("D", "O75676", "", ""),
    "NEK7": ("C", "Q8TDX7", "6S75", "A"),
    "PIM2": ("C", "Q9P1W9", "2IWI", "B"),
    "PKC.beta1": ("D", "P05771", "", ""),
    "PKC.beta2": ("D", "P05771", "", ""),
    "PKC.eta": ("C", "P24723", "3TXO", "A"),
    "PKC.theta": ("C", "Q04759", "2JED", "A"),
    "PRKG1": ("C", "Q13976", "6C0T", "A"),
    "RON": ("C", "Q04912", "3PLS", "A"),
    "RSK1": ("D", "Q15418", "", ""),
    "RSK2": ("D", "P51812", "", ""),
    "RSK3": ("D", "Q15349", "", ""),
    "RSK4": ("D", "Q9UK32", "", ""),
    "SGK1": ("D", "O00141", "", ""),
    "SPHK1": ("D", "Q9NYA1", "", ""),
    "SPHK2": ("D", "Q9NRA0", "", ""),
    "TRKC": ("C", "Q16288", "4YMJ", "B"),
    "TXK": ("D", "P42681", "", ""),
    "TYK2": ("D", "P29597", "", ""),
}


def decision() -> dict:
    """No independent approval keys exist in this release, for any input."""
    return dict(
        status="HOLD",
        reason="No independent cohort or approved structures",
        atlas_id=None,
        probability=None,
    )


def evidence(panel: Panel, picks: list[str]) -> dict:
    """Report only audited picks from the matching PKIS1 snapshot."""
    if panel.version != "pkis1-p0" or any(
        panel.hashes.get(k) != HASHES[k] for k in (ACTIVITY, DISTANCE)
    ):
        return {}
    return _annotations(picks)


# The verified manifest pins the underlying assay, compound and measurement files.
REVIEW_MANIFEST = "2ebec4fbb32d323ac0896497b44b26d6afb707cf1b2abe639900a6c202942e86"


def review_evidence(meta: dict, manifest: str | None, picks: list[str]) -> dict:
    if meta["panel_id"] != "pkis1-review" or manifest != REVIEW_MANIFEST or "AKT1" not in picks:
        return {}
    return _annotations(["AKT1"])


def _annotations(picks: list[str]) -> dict:
    result = {}
    for name in picks:
        if name in _AUDIT:
            grade, uid, pdb, chain = _AUDIT[name]
            result[name] = dict(
                grade=grade,
                uniprot=uid,
                pdb=pdb or None,
                chain=chain or None,
                used_for_ranking=False,
            )
    if "AKT1" in result:
        result["AKT1"].update(
            certificate=dict(
                source="Millipore CoA matched to PKIS Nanosyn panel row 8",
                catalog="14-276",
                lot="25446AU",
                lot_match=True,
                construct="Full-length human AKT1, N-terminal His6 and rTEV site",
                host="Sf21",
                activation="GST-MAPKAP-K2 and PDK1",
                recombinant_length=508,
                canonical_matches=480,
                canonical_length=480,
                sequence_basis="Declared sequence and translated CDS, P31749 sequence version 2",
                residue_478="Gly in both certificate and P31749",
                ms_coverage_pct=53,
                independent_review="pending",
            ),
            template=dict(
                reference="P31749",
                segment=[144, 480],
                differences=["S473D", "G478S"],
                exact_construct=False,
            ),
            summary=(
                "PKIS1 AKT1, Millipore 14-276 lot 25446AU matches the assay record. "
                "The declared full-length AKT1 sequence matches P31749 at 480/480 residues "
                "(53% mass spectrometry coverage). PDB 3MVH chain A covers the AKT1 segment "
                "144–480 with S473D and G478S relative to P31749. "
                "This is a partial structural example only. Grade C remains pending independent review."
            ),
        )
    return result
