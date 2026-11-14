"""Transcribe the two data sheets of the paper's supplementary workbook into CSV (needs openpyxl and
sources/peerj-11-16069-s001.xlsx, the paper's "Supplemental Information 1 Raw Data").
Every row and every column is kept, with the workbook's own header text. Not needed to run replay.py."""
import csv
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
wb = openpyxl.load_workbook(HERE / "sources" / "peerj-11-16069-s001.xlsx", data_only=True)
print("sheets in the workbook:", [(ws.title, ws.max_row, ws.max_column) for ws in wb])
for name in ("H-type", "non-H-type"):
    rows = list(wb[name].iter_rows(values_only=True))
    with open(HERE / f"{name}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        for r in rows:
            w.writerow(["" if v is None else v for v in r])
    print(name, len(rows) - 1, "rows,", len(rows[0]), "columns")
