"""Retrospective catalogue audit. No outcome access or ranking changes."""

import re
import sys
from collections import defaultdict
from pathlib import Path

import openpyxl

from kinasescout.research.inputs import FILES, norm, read_table, require, sha, table, verify


def review(study, out):
    verify(study)
    book_path = Path(next(k for k in FILES if k.endswith(".xlsx")))
    require(sha(book_path) == FILES[book_path.as_posix()], "Unpinned heatmap")
    book = openpyxl.load_workbook(book_path, read_only=True, data_only=True)
    products = defaultdict(list)
    symbols = defaultdict(list)
    try:
        for row in book["Assay and Panel information"].iter_rows(
            min_row=2, max_col=7, values_only=True
        ):
            if row[0]:
                name = re.sub(r"-00\d$", "", str(row[0]))
                products[norm(name)].append(row)
        for row in book["HUGO names"].iter_rows(min_row=2, max_col=4, values_only=True):
            if row[0]:
                symbols[norm(row[0])].append(row)
    finally:
        book.close()
    result = []
    for r in read_table(study / "mapping.tsv"):
        key = norm(r["assay_id"])
        symbol = symbols[key][0] if len(symbols[key]) == 1 else [""] * 4
        product = products[key][0] if len(products[key]) == 1 else [""] * 7
        result.append(
            dict(
                assay=r["assay_id"],
                initial=r["initial"],
                accession=r["uniprot"],
                symbol=symbol[1],
                hgnc=symbol[3],
                supplier_assay=product[0],
                supplier=product[4],
                catalog=product[5],
                lot=product[6],
                status="review_required",
            )
        )
    require(
        len(result) == 192 and all(r["catalog"] for r in result if r["initial"] == "1"),
        "Check initial products",
    )
    out.mkdir(parents=True)
    table(out / "catalog.tsv", result)
    print(sum(bool(r["supplier_assay"]) for r in result), sum(bool(r["symbol"]) for r in result))


if __name__ == "__main__":
    review(Path(sys.argv[1]), Path(sys.argv[2]))
