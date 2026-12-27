"""Build the nine workbook inputs using only the two distribution folders."""
import csv
import hashlib
import json
from pathlib import Path
import os
scratch = Path(os.environ['CHM_SCRATCH'])
dataset = Path(os.environ['CHM_DATA'])
import sys
from zipfile import ZipFile

import pandas as pd

base = Path(__file__).resolve().parents[1]
repo = base
sys.path.insert(0, str(repo / 'tools/tables'))
from transform import reshape
from numbering import seven_figure_label

scratch.mkdir(exist_ok=True)
books = {i: [] for i in range(1, 10)}
index = json.loads((repo / 'Index/workbook-index.json').read_text(encoding='utf-8'))
with (repo / 'Index/tables.tsv').open(encoding='utf-8') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        assert hashlib.sha256((dataset / row['file']).read_bytes()).hexdigest() == row['sha256']
        i = int(row['book'])
        tab = reshape(i, row['table'][1:])
        cells = [[seven_figure_label(x) if isinstance(x, str) else x for x in line]
                 for line in [tab['columns'], *tab['rows']]]
        books[i].append({'name': row['sheet'], 'rows': cells})
assert sum(map(len, books.values())) == 92

def add(i, key, title, notes, data, n, numeric=()):
    assert len(data) == n and data.columns.is_unique
    for pos in numeric:
        col = data.columns[pos]
        data[col] = pd.to_numeric(data[col], errors='raise')
    data = data.replace({'': None}).astype(object)
    values = [data.columns.tolist(), *data.where(data.notna(), None).values.tolist()]
    books[i].append({'name': 'Table_T'+key, 'rows': values, 'supplement': True})
    idx = index[str(i)]
    pos = next(j for j, row in enumerate(idx) if row[0] == 'Data S'+str(i))
    idx.insert(pos, ['T'+key, title, notes])

def read(name):
    return pd.read_csv(z.open(name+'.csv'), keep_default_na=False, dtype=str)

def wide(df, col):
    return df.pivot(index='pathway', columns='record', values=col).reset_index()

with ZipFile(dataset / 'abundance_matrices.zip') as z:
    meta = pd.read_csv(dataset / 'metadata.csv', keep_default_na=False, dtype=str)
    add(1,'36','Assay records and links to specimens and participants',
        'Use record to join the source tables. Blank participant keys mean unresolved linkage. A main record entered at least one main analysis. Support-only records include repeated visits and reference profiles.',
        meta,9592)
    add(2,'37','Genus-level diversity of individual 16S profiles',
        'Library size counts reads assigned to retained genera. Richness is reported at the analysis depth and after rarefaction to 5,000 reads.',
        read('diversity'),5036,range(3,8))
    add(3,'48','Genus prevalence and abundance before differential testing',
        'Fractions range from 0 to 1. Retained indicates eligibility for the site-specific analysis, not statistical significance.',
        read('genus_filter'),4180,[2,3])
    add(4,'49','Mean genus abundance by country and body site',
        'Values are fractions. Means include zero observations. The country comparisons are shown in Figure S10.',
        read('country_genus_means'),3638,[5])
    add(5,'38','Fecal oral enrichment scores at seven reference thresholds',
        'Column suffixes denote oral prevalence thresholds (%). The primary score uses 1%. Of 1,147 profiles, 1,132 met cohort covariate requirements (model_eligible = 1) before species-specific filtering.',
        read('oes').merge(read('eligibility'),on=['record','project'],validate='1:1'),1147,range(4,12))
    add(5,'44','Matched oral and stool records',
        'Record keys identify paired profiles from Singapore and Italy. The same species in both samples need not represent the same strain.',
        read('cross_site_pairs'),80)
    add(5,'46','Longitudinal observations, reference groups and pediatric profiles',
        'Includes 209 first and 812 later visits, 212 reference controls and 25 pediatric profiles. Visit order is within participant. Legacy OES (%) uses 204 matched names. Group and country describe reference controls only.',
        read('legacy_profiles'),1258,[4,5,6])
    add(6,'39','Fecal abundance of the 17 oral reference species evaluated across cohorts',
        'Values are percentages. A blank means unavailable; a zero denotes no detection. Apply the T38 model flag and the T22 project list per species before comparing groups. Classifier features were selected separately.',
        read('oral_species_17_pct'),1147,range(1,18))
    add(6,'47','Species coverage in the Russian support series',
        'Counts of nonzero Centrifuge features and summed percentages. The separate matrix contains 6,604 features and was not pooled with other profiling pipelines.',
        read('russia_coverage'),105,[1,2])
    add(7,'41','Analysis groups for gut metabolic pathways',
        'Core and Dutch population comparisons use different control sources. The archive contains both sets of community pathway abundances.',
        read('pathway_metadata'),1814)
    core = pd.concat([read(Path(k).stem) for k in z.namelist() if k.startswith('pathways_PRJ')])
    assert len(core)==324*397
    add(7,'42','Community pathway abundance in the adult core set',
        'Rows are pathways. Columns identify 324 records in T36. Values are relative abundances expressed as fractions.',
        wide(core,'abund'),397,range(1,325))
    cand=read('candidate_pathways')
    assert len(cand)==282*225
    add(7,'43a','Normalized pathway contributions of oral-associated species',
        'Each sum of matched species abundances is divided by total eligible community pathway abundance. T43a and T43b contain all 225 pathways before statistical filtering.',
        wide(cand,'abundance'),225,range(1,283))
    add(7,'43b','Share of each reported pathway attributed to oral-associated species',
        'The same numerator is divided by the sum across all reported species for the pathway. A zero denominator gives a blank; a zero share is a measured value.',
        wide(cand,'share'),225,range(1,283))
    add(8,'40a','Held-out predictions in development cohorts',
        'Each prediction excludes the corresponding cohort from training. OES_probability is a probability. For both prediction tables, y = 1 denotes IBD and y = 0 denotes a control.',
        read('development_loco'),745,range(3,8))
    add(8,'40b','Predictions for the matched external evaluation',
        'Models are compared on identical records. OES_pct is the measured percentage, not a fitted probability.',
        read('external_matched'),275,range(3,8))
    add(9,'45','Library sizes and observed genera for additional 16S records',
        'Includes 76 additional oral observations and 18 gut comparator profiles. Counts use the source vocabulary before alignment. Do not append these rows to T37 as independent observations.',
        read('support_libraries'),94,[2,3])

for i, data in books.items():
    data.append({'name':'_INDEX','rows':index[str(i)]})
    (scratch / f'{i}.json').write_text(json.dumps(data,allow_nan=False,ensure_ascii=False),encoding='utf-8')
    print(i,len(data)-1,sum(len(t['rows'])*len(t['rows'][0]) for t in data))
