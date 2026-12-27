"""Check the exported data directly without access to the authors' source directories."""
import csv
import hashlib
import io
from collections import Counter, defaultdict
from math import isclose
from pathlib import Path
from zipfile import ZipFile

import os
root=Path(os.environ["CHM_DATA"])
if not __debug__:
    raise RuntimeError("Run without -O to enable all checks.")
for line in (root/'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
    digest,file=line.split('  ',1)
    assert hashlib.sha256((root/file).read_bytes()).hexdigest()==digest, file
with (root/'metadata.csv').open(encoding='utf-8-sig',newline='') as f:
    metadata=list(csv.DictReader(f))
records={row['record'] for row in metadata}
assert len(records)==len(metadata)==9592
assert len(set(x['specimen'] for x in metadata))==9464
assert len(set(x['participant'] for x in metadata if x['participant']))==3271
main={r['record'] for r in metadata if r['analysis']=='main'}
assert len(main)==6327
print("Metadata: 9,592 assay records, 9,464 specimen keys, 3,271 linked within-study participant keys.")

def near(a,b):
    return isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-13)

def data(file):
    with archive.open(file) as stream:
        with io.TextIOWrapper(stream,encoding='utf-8-sig',newline='') as f:
            yield from csv.DictReader(f)

with ZipFile(root/'abundance_matrices.zip') as archive:
    assert archive.testzip() is None
    cover={r['record']:r for r in data('coverage.csv')}
    covered={k for k,v in cover.items() if v['numeric_data']=='1'}
    assert set(cover)==records and len(covered)==9592 and main<=covered
    libs={r['record']:int(r['analysis_library_size']) for r in data('diversity.csv')}
    assert len(libs)==5036
    for row in data('genus_counts.csv'):
        key=row.pop('record')
        assert sum(map(int,row.values()))==libs.pop(key)
    assert not libs
    oral=list(data('oral_reference_pct.csv'))
    refs=list(data('oral_reference.csv'))
    assert len(oral)==447 and len(refs)==305
    peaks=[max(float(r[t['species']]) for r in oral if r[t['species']]) for t in refs]
    assert sum(p>0 for p in peaks)==267 and sum(p>0.1 for p in peaks)==205
    print("16S: 5,036 library sizes. Oral profiles: 267 detected species, 205 above 0.1%.")
    observed={r['record']:r for r in data('oes.csv')}
    sets=[1,5,10,20,30,40,50]
    species={n:{t['species'] for t in refs if t[f'in_{n}pct']=='TRUE'} for n in sets}
    seen=set()
    for name in archive.namelist():
        if not name.startswith('species_'): continue
        features={x['feature']:x['exact_name'] for x in data(name.replace('species_','features_'))}
        totals={n:defaultdict(float) for n in sets}
        for row in data(name):
            taxon=features[row.pop('feature')]
            for n in sets:
                if taxon in species[n]:
                    for k,val in row.items(): totals[n][k]+=float(val)
        for k in row:
            assert k not in seen
            seen.add(k)
            for n in sets: assert near(totals[n][k],observed[k][f'OES_pct_at_{n}'])
    assert seen==set(observed) and len(seen)==1147
    print("Adult stool: all 8,029 OES values reconstructed.")
    paths=Counter()
    ratios={}
    for name in archive.namelist():
        if name.startswith('pathways_'):
            paths.update(r['record'] for r in data(name))
        if not name.startswith('reported_pairs_'): continue
        for r in data(name):
            key=(r['record'],r['pathway'])
            den,mass=map(float,(r['den'],r['mass']))
            t=ratios.setdefault(key,[0.,den,mass])
            assert t[1:]==[den,mass]
            t[0]+=float(r['num'])
    assert len(paths)==1814 and set(paths.values())=={397}
    assert len(ratios)==282*225
    for r in data('candidate_pathways.csv'):
        num,den,mass=ratios.pop((r['record'],r['pathway']))
        assert near(num/mass,r['abundance'])
        if den: assert near(num/den,r['share'])
        else: assert r['share']==''
    assert not ratios
    print("Pathways: 720,158 total-abundance rows, 63,450 contribution and share pairs.")
    targets={r['record']:r['OES_pct'] for r in data('external_matched.csv')}
    dev={r['record'] for r in data('development_loco.csv')}
    assert len(dev)==745 and len(targets)==275 and dev.isdisjoint(targets)
    features=[r['feature'] for r in data('classifier_features.csv') if r['OES']=='TRUE']
    assert len(features)==172
    for row in data('classifier_input_pct.csv'):
        assert len(row)==2966
        k=row['record']
        if k in dev: dev.remove(k)
        else: assert near(sum(float(row[f]) for f in features),targets.pop(k))
    assert not dev and not targets
    print("Classifier records: 745 development and 275 external. All external OES values reconstructed.")
    # Require actual data rows rather than trusting the coverage flags.
    actual=set(paths)|set(observed)|{r['record'] for r in oral}
    for layer in ['genus_counts','paired_stool_reference_pct','candidate_pathways',
                  'classifier_input_pct','support_genus_counts','legacy_species_pct','russia_pct']:
        ids=set()
        for row in data(layer+'.csv'):
            key=row.pop('record')
            assert key in records and any(v not in ('','NA') for v in row.values())
            ids.add(key)
        assert ids=={k for k,v in cover.items() if v[layer]=='1'}, layer
        actual.update(ids)
    assert actual==records
    links=list(data('legacy_profiles.csv'))
    assert len(links)==len({r['record'] for r in links})==1258
    assert sum(r['visit_order']=='1' for r in links)==209
    print("Observed numeric rows cover 9,592 records, not 9,592 independent individuals.")
