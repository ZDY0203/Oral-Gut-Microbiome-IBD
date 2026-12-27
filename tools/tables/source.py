import os
"""Input interface for the archived field and label transformations."""
import csv
import io
from pathlib import Path
import re

ROOT = Path(os.environ['CHM_DATA'])


def gettsv(book, table):
    return ROOT / "Data" / f"S{book}" / f"{table}.tsv"


def tsvrows(path):
    text = path.read_bytes().decode("utf-8-sig")
    return list(csv.reader(io.StringIO(text), delimiter="\t"))
