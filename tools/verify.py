"""Compare local outputs to fingerprints of the frozen study layers, not of prior replays."""
import argparse
import csv
import hashlib
from pathlib import Path
from replay import manifest, checksum


def figure_hash(path):
    if path.suffix != ".pdf":
        return checksum(path)
    import pypdfium2 as pdf
    sha = hashlib.sha256()
    doc = pdf.PdfDocument(path)
    try:
        for page in doc:
            sha.update(str(page.get_size()).encode())
            sha.update(page.render(scale=1.35).to_pil().convert("RGB").tobytes())
            page.close()
    finally:
        doc.close()
    return sha.hexdigest()


def check_figures(folder):
    files = {p.name: p for p in (folder / "panels").iterdir() if p.is_file()}
    source = folder / "controls" / "F6-AB-source.svg"
    if source.is_file():
        files[source.name] = source
    rows = []
    for item in manifest("controls.tsv"):
        key = item["output"]
        if key not in files:
            status = "missing"
        else:
            status = "pass" if figure_hash(files[key]) == item["fingerprint"] else "review"
        rows.append([key, item["method"], status])
    return rows


def compare(folder, rows):
    bad = [row for row in rows if row[-1] != "pass"]
    with (folder / "comparison.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["output", "method", "status"])
        writer.writerows(rows)
    print(len(rows) - len(bad), "of", len(rows), "passed")
    if bad:
        raise SystemExit("Inspect: " + ", ".join(x[0] for x in bad))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="The complete 'all' run directory")
    args = parser.parse_args()
    compare(args.run, check_figures(args.run))

