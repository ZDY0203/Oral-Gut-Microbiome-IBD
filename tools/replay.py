"""Replay individual research panels in a clean tree. Python 3.10+, standard library."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT.parent / "Zenodo"
DERIVED = None
OUTPUT = Path(os.environ.get("CHM_OUTPUT", ROOT.parent / "Runs")).resolve()
COHORT = "analysis/manuscript_all_used_2026-12-05"


def checksum(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def manifest(name):
    with (ROOT / "Index" / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def resolve_under(root, name):
    path = (root / name).resolve()
    if not path.is_relative_to(root):
        raise ValueError("Unsafe manifest entry: " + name)
    return path


def source(record):
    origin = {"repository": ROOT, "dataset": INPUTS, "derived": DERIVED}[record["access"]]
    return resolve_under(origin, record["file"])


def check_inputs(files):
    errors = []
    for item in files:
        path = source(item)
        if not path.is_file():
            errors.append("Missing: " + str(path))
        elif checksum(path) != item["sha256"]:
            errors.append("Checksum mismatch: " + str(path))
    if errors:
        raise SystemExit("\n".join(errors) + "\nRead Data availability in README.md.")


def stage(folder, records):
    """Expand root tokens in disposable script copies only, never in frozen data."""
    for item in records:
        dest = resolve_under(folder, item["staged_as"])
        dest.parent.mkdir(parents=True, exist_ok=True)
        original = source(item)
        if item["expand_root"] == "yes":
            dest.write_bytes(original.read_bytes().replace(b"@PROJECT@", folder.as_posix().encode()))
        else:
            shutil.copyfile(original, dest)


def local_environment(project, temp):
    """Localize all generated caches. The statistical environment is supplied by the user."""
    temp.mkdir(exist_ok=True)
    env = os.environ.copy()
    for name in ("TEMP", "TMP", "TMPDIR", "HOME", "R_USER", "R_USER_CACHE_DIR",
                 "R_USER_CONFIG_DIR", "R_USER_DATA_DIR", "XDG_CACHE_HOME", "XDG_CONFIG_HOME"):
        env[name] = str(temp)
    data = project / COHORT
    env.update(LC_ALL="C", HROM_ROOT=project.as_posix(), OMP_NUM_THREADS="2",
               MKL_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2",
               FIG3_VARIANT="", FIGURE1_VARIANT="", FIGURE4_VARIANT="allcountries",
               FIGURE4_MIN_COUNTRY_N="1",
               FIGURE1_HARMONIZED_DIR=(data / "analysis/figure1_16s/harmonized").as_posix(),
               FIGURE2_PERMANOVA_FILE=(data / "statistics/Figure2E_PERMANOVA.tsv").as_posix(),
               FIGURE4_INPUT_DIR=(data / "analysis/figure3_multimethod_v2/inputs").as_posix())
    return env


def collect(run, job, env, rscript, files=None):
    project = run / job["task"]
    project.mkdir()
    if files is None:
        files = [x for x in manifest("bundled.tsv") if job["task"] in x["tasks"].split(",")]
    stage(project, files)
    cwd = resolve_under(project, job["workdir"])
    for name in job["folders"].split(","):
        resolve_under(cwd, name).mkdir(parents=True, exist_ok=True)
    log = run / (job["task"] + ".log")
    with log.open("wb") as fp:
        result = subprocess.run([rscript, "--vanilla", job["script"]], cwd=cwd,
                                stdout=fp, stderr=subprocess.STDOUT, env=env,
                                stdin=subprocess.DEVNULL, check=False)
    if result.returncode:
        print(log.read_text(encoding="utf-8", errors="replace")[-750:], flush=True)
        raise RuntimeError("R failed: " + str(log))
    for target in manifest("outputs.tsv"):
        if target["task"] != job["task"]:
            continue
        src = resolve_under(project, target["generated"])
        if not src.is_file() or not src.stat().st_size:
            raise FileNotFoundError(src)
        # The archived full plate also contains superseded C and D panels.
        folder = "controls" if target["output"] == "F6-AB-source.svg" else "panels"
        (run / folder).mkdir(exist_ok=True)
        dst = resolve_under(run / folder, target["output"])
        if dst.exists():
            raise FileExistsError(dst)
        # Match the manuscript export units; no geometric rescaling.
        if job["task"] in {"F2", "F3"}:
            before = b"width='524.41pt' height='700.16pt'"
            content = src.read_bytes()
            if content.count(before) != 1:
                raise ValueError("Unexpected SVG dimensions: " + str(src))
            dst.write_bytes(content.replace(before, b"width='185mm' height='247mm'", 1))
        else:
            shutil.copyfile(src, dst)
    print("Rendered", job["task"], flush=True)
