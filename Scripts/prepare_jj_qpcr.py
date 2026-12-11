"""Reinterpret JJ's shifted plate; preserve the instrument export unchanged.

Run with xlrd installed. Column 8 replaces original column 1, so columns
8/9 are biological sample 1, 10/11 sample 2, and column 12 the NTC.
Only A12/E12 are NTC positions, matching the original A05/E05 layout.
Columns 1-7 are deliberately ignored, including the detected A05 signal.
"""
import csv
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "outputs/jj_reader_dependencies"))
import xlrd

source = ROOT / "Data2026/qPCR/JJ_2026-12-10 13-24-35_782BR01123 -  Quantification Cq Results.xls"
sheet = xlrd.open_workbook(source).sheet_by_index(0)
header = sheet.row_values(0)
raw = [dict(zip(header, sheet.row_values(i))) for i in range(1, sheet.nrows)]
treatments = dict(zip("ABCDEFGH", ["Mock", "AS9", "Green", "Blue"] * 2))
corrected = []
for record in raw:
    well = record["Well"]
    column = int(well[1:])
    row = well[0]
    if not (8 <= column <= 11 or (column == 12 and row in "AE")):
        continue
    ntc = column == 12
    cq = record["Cq"]
    assert cq == "" or (isinstance(cq, (int, float)) and math.isfinite(cq))
    corrected.append({
        "Well": well, "Fluor": record["Fluor"],
        "Target": "PP2A" if row in "ABCD" else "TuMV CP",
        "Sample": "NTC" if ntc else (1 if column in (8, 9) else 2),
        "Treatment": "NTC" if ntc else treatments[row],
        "Cq": cq,
        "Original_Well": f"{row}{column - 7:02d}",
    })
assert len(corrected) == 34
assert len({r["Well"] for r in corrected}) == 34
assert all(int(r["Well"][1:]) >= 8 for r in corrected)
assert sum(r["Treatment"] == "NTC" for r in corrected) == 2
for target in ("PP2A", "TuMV CP"):
    for treatment in ("Mock", "AS9", "Green", "Blue"):
        for sample in (1, 2):
            pair = [r for r in corrected if r["Target"] == target
                    and r["Treatment"] == treatment and r["Sample"] == sample]
            assert len(pair) == 2
with (ROOT / "Data2026/qPCR/JJ_qPCR.csv").open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(corrected[0]))
    writer.writeheader()
    writer.writerows(corrected)
print("JJ_qPCR.csv: 32 sample wells + 2 NTC wells; left-hand wells excluded.")
