"""Export each reconstructed worksheet as tab-delimited UTF-8 without Excel styling."""
import csv
import json
import os
from pathlib import Path

tables = Path(os.environ["CHM_SCRATCH"])
written = 0
for i in range(1, 10):
    book = json.loads((tables / f"{i}.json").read_text(encoding="utf-8"))
    folder = tables / f"Data S{i}"
    folder.mkdir()
    for sheet in book:
        name = sheet["name"]
        if not name.replace("_","").isalnum():
            raise ValueError("Unexpected worksheet name")
        with (folder / f"{name}.tsv").open("x", encoding="utf-8-sig", newline="") as f:
            csv.writer(f, delimiter="\t", lineterminator="\n").writerows(sheet["rows"])
        written += 1
if written != 117:
    raise ValueError(f"Expected 108 data sheets and 9 indexes; found {written} sheets.")
print("Rebuilt", written, "worksheets as TSV.")
