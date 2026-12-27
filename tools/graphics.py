"""Render study layers from distributed files and verify the original fingerprints."""
from pathlib import Path
import os
import shutil
import subprocess
from zipfile import ZipFile

import replay
from verify import check_figures, compare

def derive(run, rscript):
    """Generate fresh ordinations and ridge values without frozen R objects."""
    data = replay.INPUTS
    inputs = run / "counts"
    inputs.mkdir()
    with ZipFile(data / "abundance_matrices.zip") as z:
        for filename in ["genus_counts.csv", "diversity.csv"]:
            z.extract(filename, inputs)
    shutil.copyfile(data / "metadata.csv", inputs / "metadata.csv")
    shutil.copyfile(data / "measurements/fixed_depth.tsv",inputs / "fixed_depth.tsv")
    for file in (data / "PlotData/S10_country").glob("Figure4_*_*.tsv"):
        if file.name.endswith(("_country_eligibility.tsv","_ridge_top10_taxa.tsv")):
            shutil.copyfile(file,inputs / file.name)
    cache=run / "derived"
    cache.mkdir()
    env=replay.local_environment(cache,run / "tmp")
    subprocess.run([rscript,"--vanilla",str(replay.ROOT / "R/derive16S.R"),str(inputs),str(cache)],
                   cwd=cache,env=env,check=True)
    return cache

def render(run, tasks):
    files=replay.manifest("bundled.tsv")
    jobs=replay.manifest("jobs.tsv")
    selected=set(tasks or [x["task"] for x in jobs])
    if "F6_CD" in selected:
        selected.add("F6_AB")
    if not selected.issubset({j["task"] for j in jobs}):
        raise ValueError("Invalid task. See Index/jobs.tsv.")
    files=[r for r in files if r["tasks"] in selected]
    rscript=os.environ.get("RSCRIPT","Rscript")
    replay.check_inputs([r for r in files if r["access"]!="derived"])
    (run / "panels").mkdir()
    if any(r["access"]=="derived" for r in files):
        replay.DERIVED=derive(run,rscript)
    for job in jobs:
        task=job["task"]
        if task not in selected:
            continue
        env=replay.local_environment(run / task,run / "tmp")
        if task=="F6_CD":
            prev=next(x for x in jobs if x["task"]=="F6_AB")
            lineage=run/"F6_AB"/prev["workdir"]/"references/Figure7_author_provenance.json"
            env["F6_SOURCE_RECORD"]=str(lineage)
        try:
            replay.collect(run,job,env,rscript,[r for r in files if r["tasks"]==task])
        except (RuntimeError,OSError,ValueError) as exc:
            print("Failed:",task,exc,flush=True)
    expected={r["output"] for r in replay.manifest("outputs.tsv") if r["task"] in selected}
    results=[r for r in check_figures(run) if r[0] in expected]
    if not expected or {r[0] for r in results}!=expected:
        raise RuntimeError("Incomplete output controls")
    compare(run,results)
    if "F6_AB" in selected:
        export_pathway_panels(run)


def export_pathway_panels(run):
    """Keep panels A and B, ending immediately before the old bottom row."""
    import xml.etree.ElementTree as et
    ns = "http://www.w3.org/2000/svg"
    et.register_namespace("", ns)
    svg = et.parse(run / "controls/F6-AB-source.svg")
    root = svg.getroot()
    group = root[0]
    for i, node in enumerate(group):
        rect = node.find(f"./{{{ns}}}clipPath/{{{ns}}}rect")
        if rect is not None and rect.get("y") == "460.94" and rect.get("width") == "524.41":
            del group[i:]
            break
    else:
        raise ValueError("Missing boundary below B. Inspect the archived source plate.")
    labels = {x.text for x in root.iter(f"{{{ns}}}text")}
    if not {"A","B"} <= labels or {"C","D"} & labels:
        raise ValueError("Unexpected panel labels")
    root.set("height","460.94pt")
    root.set("viewBox","0 0 524.41 460.94")
    svg.write(run / "panels/F6-AB.svg", encoding="utf-8", xml_declaration=True)
