"""Read-only cell validation of exported workbooks and optional author originals."""
import argparse
from itertools import zip_longest
import json
import math
from pathlib import Path
import os
scratch = Path(os.environ['CHM_SCRATCH'])
dataset = Path(os.environ['CHM_DATA'])
from openpyxl import load_workbook

parser = argparse.ArgumentParser()
parser.add_argument('output',type=Path)
parser.add_argument('--original',type=Path)
args = parser.parse_args()
root=Path(__file__).resolve().parents[1]
errors=[]
def match(a,b):
    if a in ('',None) and b in ('',None):
        return True
    if type(a) in (int,float) and type(b) in (int,float):
        return math.isclose(a,b,rel_tol=1e-13,abs_tol=0)
    return a==b

def compare(name,actual,wanted):
    global errors
    lines=0
    for n,(row,expected) in enumerate(zip_longest(actual,wanted,fillvalue=()),1):
        lines+=1
        for k,(a,b) in enumerate(zip_longest(row,expected),1):
            if not match(a,b):
                if len(errors)<10:
                    print('Mismatch',name,n,k,repr(a)[:65],repr(b)[:65])
                errors.append((name,n,k))
    return lines

summary=[]
for i in range(1,10):
    name=f'Data S{i}.xlsx'
    new=load_workbook(args.output/name,read_only=True)
    target=json.loads((scratch/f'{i}.json').read_text(encoding='utf-8'))
    assert new.sheetnames==[t['name'] for t in target]
    original=load_workbook(args.original/name,read_only=True) if args.original else None
    if original:
        assert original.sheetnames==[t['name'] for t in target if not t.get('supplement')]
    for t in target:
        sheet=t['name']
        rows=t['rows']
        start=len(errors)
        n=compare(sheet,new[sheet].values,rows)
        if original and not t.get('supplement'):
            want=rows
            if sheet=='_INDEX':
                added={a['name'].split('_')[1] for a in target if a.get('supplement')}
                want=[r for r in rows if r[0] not in added]
            compare(sheet,original[sheet].values,want)
        summary.append([name,sheet,n-1,len(rows[0]),len(errors)-start])
    new.close()
    if original: original.close()
    print(name,'differences',len(errors),flush=True)
with (scratch/'book-check.tsv').open('w',encoding='utf-8') as f:
    f.write('book\tsheet\trows\tcolumns\tmismatches\n')
    for r in summary:
        f.write('\t'.join(map(str,r))+'\n')
if errors:
    raise ValueError(str(len(errors))+' cell differences')
print(len(summary),'sheets passed, including the nine indexes.')
