"""Canonical sequence proxy. Strictly match pocket as an ordered subsequence."""

import json

import numpy as np
import torch
from Bio.Align import PairwiseAligner
from prepare import PREP, D
from transformers import EsmModel, EsmTokenizer

from kinasescout.pockets import AA
from kinasescout.research.esm import pool
from kinasescout.research.inputs import read_table, save, sha, table

torch.set_num_threads(3)
aligner = PairwiseAligner()
aligner.match_score = 3
aligner.mismatch_score = -1000
aligner.open_gap_score = -2
aligner.extend_gap_score = -0.01
aligner.open_insertion_score = -1000
aligner.end_gap_score = 0
proteins = {
    r["primaryAccession"]: r
    for p in D.glob("domains*.json")
    for r in json.loads(p.read_bytes())["results"]
    if r["organism"]["taxonId"] == 9606
}
model = (
    EsmModel.from_pretrained(
        D, local_files_only=True, use_safetensors=True, add_pooling_layer=False
    )
    .eval()
    .requires_grad_(False)
)
tok = EsmTokenizer.from_pretrained(D, local_files_only=True)
rows = []
vec = []
for i, r in enumerate(read_table(D.parent / "rc-targets/mapping.tsv")):
    pocket = "".join(a for a in r["pocket"] if a in AA)
    if len(pocket) < 68 or not r["family"]:
        continue
    p = proteins.get(r["uniprot"], {})
    domains = [f for f in p.get("features", []) if f["description"].lower() == "protein kinase"]
    if len(domains) != 1:
        continue
    loc = domains[0]["location"]
    left, right = loc["start"]["value"], loc["end"]["value"]
    seq = p["sequence"]["value"][left - 1 : right]
    hits = aligner.align(seq, pocket)
    a = hits[0]
    positions = [int(x) + 1 for x in a.inverse_indices[1]]
    if min(positions) < 1 or "".join(seq[k - 1] for k in positions) != pocket:
        continue
    tokens = tok(seq, return_tensors="pt")
    with torch.inference_mode():
        state = model(**tokens).last_hidden_state[0].numpy()
    vec.append(pool(state.astype(float), positions, len(seq)))
    rows.append(
        dict(
            i=i,
            assay=r["assay_id"],
            accession=r["uniprot"],
            start=left,
            end=right,
            sequence=seq,
            aligned=",".join(map(str, positions)),
            unique=len(hits) == 1,
        )
    )
    if len(rows) % 20 == 0:
        print(len(rows), flush=True)
table(PREP / "domains.tsv", rows)
np.save(PREP / "embedding.npy", vec)
save(
    PREP / "esm.json",
    dict(
        n=len(rows),
        unique=sum(r["unique"] for r in rows),
        weights=sha(D / "model.safetensors"),
        embedding=sha(PREP / "embedding.npy"),
    ),
)
