"""Public names and accessions only. Local S1 contains no outcomes."""

import csv
import json
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import openpyxl

base = Path("tmp/neural-data")
base.mkdir(exist_ok=True)


def get(name, url):
    p = base / name
    if p.exists():
        return
    for i in range(3):
        try:
            with urlopen(url, timeout=60) as res:
                data = res.read()
            if name.endswith(".json"):
                json.loads(data)
            p.write_bytes(data)
            (base / (name + ".url.txt")).write_text(url)
            return
        except Exception as e:
            print(name, e, flush=True)
            time.sleep(2**i)


def drugs():
    b = openpyxl.load_workbook(next(Path("data/raw/KiRHub").glob("415*.xlsx")), read_only=True)
    for (drug,) in b["Table S1"].iter_rows(min_row=13, max_row=104, max_col=1, values_only=True):
        name = {"Barcitinib": "Baricitinib", "Vandetanib-Final": "Vandetanib"}.get(drug, drug)
        assert name.isalpha()
        get(
            drug + ".json",
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
            + name
            + "/property/SMILES,InChIKey/JSON",
        )
        time.sleep(0.24)
    b.close()


def model():
    for file in [
        "config.json",
        "tokenizer_config.json",
        "vocab.txt",
        "special_tokens_map.json",
        "model.safetensors",
    ]:
        get(
            file,
            "https://huggingface.co/biohub/esm2_t12_35M_UR50D/resolve/6fbf070e65b0b7291e7bbcd451118c216cff79d8/"
            + file,
        )


def sequences():
    ids = sorted(
        {
            r["uniprot"]
            for r in csv.DictReader(open("tmp/rc-targets/mapping.tsv"), delimiter="\t")
            if r["pocket"]
        }
    )
    for i in range(0, len(ids), 40):
        query = " OR ".join("accession:" + k for k in ids[i : i + 40])
        get(
            f"domains{i}.json",
            "https://rest.uniprot.org/uniprotkb/search?"
            + urlencode(
                dict(
                    query=query,
                    fields="accession,sequence,ft_domain,organism_id",
                    format="json",
                    size=100,
                )
            ),
        )


if __name__ == "__main__":
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda f: f(), [drugs, model, sequences]))
