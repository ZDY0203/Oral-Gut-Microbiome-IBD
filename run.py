"""Render study panels and verify data in a fresh, portable workspace."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "tools"))
import graphics
import replay


def verify_tables(data, run, journal):
    """Rebuild table values without using the supplied workbooks as inputs."""
    env = replay.local_environment(run, run / "tmp")
    env.update(PYTHONDONTWRITEBYTECODE="1", CHM_DATA=str(data), CHM_SCRATCH=str(run / "tables"))
    rscript = env.get("RSCRIPT", "Rscript")
    scripts = ROOT / "Recheck"
    for name in ("validate.py", "audit.py", "prepare.py", "export_tables.py"):
        subprocess.run([sys.executable, "-B", str(scripts / name)], cwd=run, env=env, check=True)
    if journal:
        subprocess.run(
            [sys.executable, "-B", str(scripts / "books.py"), str(journal.resolve())],
            cwd=run, env=env, check=True,
        )
    for script in (ROOT / "Check.R", scripts / "moments.R"):
        subprocess.run([rscript, "--vanilla", str(script)], cwd=data, env=env, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT.parent / "Zenodo")
    parser.add_argument("--out", type=Path, default=ROOT.parent / "Runs")
    parser.add_argument("--tables", type=Path, help="Optional folder with journal workbooks")
    parser.add_argument("--mode", choices=["all", "tables", "figures"], default="all")
    parser.add_argument("--only", nargs="+", help="Figure jobs in Index/jobs.tsv")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Do not use -O; the verification scripts require assertions.")
    data = args.data.resolve()
    out = args.out.resolve()
    if not (data / "abundance_matrices.zip").is_file():
        parser.error(f"Companion data missing in {data}. Use --data to specify the directory.")
    if any(out.is_relative_to(x) for x in [ROOT, data]) or "'" in str(out):
        parser.error("Use a short, separate output path without apostrophes.")
    if args.only and args.mode == "tables":
        parser.error("--only selects figure jobs; omit it with --mode tables.")
    if args.tables and args.mode == "figures":
        parser.error("Use --mode all or --mode tables for the journal workbook check.")
    replay.INPUTS = data
    out.mkdir(exist_ok=True, parents=True)
    run = Path(tempfile.mkdtemp(prefix="test-", dir=out))
    print("Run:", run, flush=True)
    if args.mode != "figures":
        verify_tables(data, run, args.tables)
    if args.mode != "tables":
        graphics.render(run, args.only)


if __name__ == "__main__":
    main()
