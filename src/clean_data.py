"""Turn the three original spreadsheets into plain CSV files. Usage: clean_data.py RAW.xls LOCATIONS.xls DRILLING.xls

Every correction is made here and is visible in the output (columns rho_a_original and note).
"""
import csv
import os
import sys

import xlrd

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
FT = 0.3048
FIXES = {(21, 250.0, 34016.0): (34.016, "decimal point missing in the original (34016)")}


def write(name, header, rows):
    with open(os.path.join(DATA, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    print(name, len(rows))


raw, loc, drill = sys.argv[1:4]
s = xlrd.open_workbook(raw).sheet_by_name("Sheet1")
out = []
for top in (0, 31):
    for c in range(0, 33, 3):
        site = int(s.cell_value(top, c).split()[-1])
        for i, r in enumerate(range(top + 2, top + 29), 1):
            ab, rho = s.cell_value(r, c), s.cell_value(r, c + 1)
            new, note = FIXES.get((site, ab, rho), (rho, ""))
            out.append([site, i, f"{ab:g}", f"{new:g}", f"{rho:g}", note])
write("soundings.csv", ["site", "reading", "ab2_m", "rho_a", "rho_a_original", "note"], sorted(out, key=lambda r: (r[0], r[1])))

s = xlrd.open_workbook(loc).sheet_by_index(0)
out = []
for r in range(6, 28):
    n, upazila, union, mauza, village, lon, lat = s.row_values(r)[1:8]
    out.append([int(n), lat, lon, (village or mauza).strip(), union.strip(), upazila.strip()])
write("sites.csv", ["site", "lat", "lon", "village", "union", "upazila"], out)

book = xlrd.open_workbook(drill)
pos, holes, beds = book.sheet_by_name("Sheet1"), [], []
for h in range(1, 6):
    s = book.sheet_by_name(f"Drill site-{h}")
    village = ""
    for r in range(s.nrows):
        v = [x for x in s.row_values(r) if x != ""]
        if v and v[0] == "Village":
            village = v[1].strip()
        if len(v) >= 3 and isinstance(v[0], float) and isinstance(v[1], float) and isinstance(v[2], str):
            d = v[2].strip().replace("caly", "clay")
            sand = "sand" in d.lower() and "clay" not in d.lower()
            beds.append([h, round(v[0] * FT, 3), round(v[1] * FT, 3), d, int(sand)])
    holes.append([h, pos.cell_value(h, 2), pos.cell_value(h, 1), village])
write("drill_holes.csv", ["hole", "lat", "lon", "village"], holes)
write("drill_logs.csv", ["hole", "top_m", "base_m", "description", "is_sand"], beds)
