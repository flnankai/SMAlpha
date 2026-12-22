"""Retrieve and verify the two archived Kenneth R. French Data Library tables.

Run python download_data.py [optional_destination]. The default is the
directory containing this script. Local copies with matching hashes are reused.
"""

import csv
import hashlib
import io
import sys
from pathlib import Path
from urllib.request import urlopen

REV = "4115328241b298ede63f3d9b4797c94a61fe6932"
BASE = ("https://raw.githubusercontent.com/a91quaini/SparsePortfolioSelection/"
        + REV + "/data-raw/mebeme_ind_monthly/")
FILES = {
    "100_Portfolios_10x10.csv":
        "2c5093233b4b8c57c023afee1fe3e999e735ce23d3d08804b5e79dd928044926",
    "F-F_Research_Data_5_Factors_2x3.csv":
        "d423b9a3fabce61b443d4a78723fc3abdea0aeffbfdea92522a24971e520b4f0",
}
START, END = 200907, 202406


def fetch(destination):
    """Download missing tables without overwriting a different vintage."""
    destination = Path(destination)
    destination.mkdir(exist_ok=True, parents=True)
    for name, wanted in FILES.items():
        output = destination / name
        if output.is_file():
            data = output.read_bytes()
        else:
            with urlopen(BASE + name, timeout=90) as response:
                data = response.read()
        got = hashlib.sha256(data).hexdigest()
        if got != wanted:
            raise ValueError(f"{name}: expected SHA-256 {wanted}, got {got}")
        rows = csv.reader(io.StringIO(data.decode("ascii")))
        fields = next(rows)
        width = 101 if name.startswith("100") else 7
        if len(fields) != width or fields[0] != "Date":
            raise ValueError(f"{name}: unexpected column layout")
        dates = []
        for row in rows:
            if not row or not START <= int(row[0]) <= END:
                continue
            dates.append(int(row[0]))
            if len(row) != width or any(float(v) in (-99.99, -999) for v in row[1:]):
                raise ValueError(f"{name}: incomplete observation at {row[0]}")
        expected = [100 * y + m for y in range(2009, 2025) for m in range(1, 13)
                    if START <= 100 * y + m <= END]
        if dates != expected:
            raise ValueError(f"{name}: inconsistent month index")
        if not output.exists():
            with output.open("xb") as fh:
                fh.write(data)
        print(f"{name} verified for {len(dates)} consecutive months.")


if __name__ == "__main__":
    fetch(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parent)
