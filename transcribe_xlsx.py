"""Transcribe every non-empty cell of Data S4 (adx5951_data_s4.xlsx) into one long CSV.

Optional: the transcription (PMC12571087-source-data-s4.csv) is already in the repository.
Needs openpyxl and the workbook at sources/adx5951_data_s4.xlsx (see README, "Run").

    python transcribe_xlsx.py [workbook.xlsx] [out.csv]

Columns: sheet, cell (Excel address), row, col (number, A=1), text (the cell as Python
prints it: 1.15 stays 1.15, text stays text).
"""
import csv
import sys
from pathlib import Path

import openpyxl

src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("sources/adx5951_data_s4.xlsx")
out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("PMC12571087-source-data-s4.csv")
wb = openpyxl.load_workbook(src, read_only=True, data_only=True)
n = 0
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["sheet", "cell", "row", "col", "text"])
    for ws in wb.worksheets:
        for r, row in enumerate(ws.iter_rows(values_only=True), start=1):
            for c, v in enumerate(row, start=1):
                if v is None or (isinstance(v, str) and v.strip() == ""):
                    continue
                addr = openpyxl.utils.get_column_letter(c) + str(r)
                w.writerow([ws.title, addr, r, c, repr(v) if isinstance(v, float) else str(v)])
                n += 1
print(f"{n} cells from {len(wb.worksheets)} sheets -> {out}")
