import xml.etree.ElementTree as E,re,math,copy
from pathlib import Path
import pandas as pd
S=Path('source_data');F=Path('../manuscript_local_freeze_2026-12-05')
ns='http://www.w3.org/2000/svg';E.register_namespace('',ns)
def rd(p):return pd.read_csv(p,sep='\t',low_memory=False)
out=Path('figures/Graphical_Abstract.svg')
r=E.parse('../manuscript_specimen_union_2026-12-05/figures/Graphical_Abstract.svg').getroot()
A,B,C,H=(r.find(f'.//*[@id="section-{l}"]') for l in 'ABCD')
for sec in (A,B,C,H):
 if sec.get('transform')=='NA':del sec.attrib['transform']
def embed(b,i,f,x,y,w,h):
 root=E.parse('tmp/'+f+'.svg').getroot()
 _,_,width,height=map(float,root.get('viewBox').split())
 g=E.Element('{'+ns+'}g',transform=f'translate({x} {y}) scale({w/width} {h/height})')
 for child in root:g.append(child)
 for el in g.iter():
  if el.tag.endswith('style'):el.text=''
  if el.get('id'):el.set('id',f+'_'+el.get('id'))
  for k,v in el.attrib.items():el.set(k,v.replace('url(#','url(#'+f+'_'))
  if el.tag.endswith('circle') and f.endswith('beta'):el.set('r','.45')
  if el.tag.endswith(('path','polygon','polyline','rect','circle')) and 'fill:' not in el.get('style','').lower():el.set('fill','none')
 b[i]=g
inv=rd(S/'inventory.tsv')
embed(A[6],2,'map',4,23,153,85)
A[6][3].text=f'{len(inv):,} assay records'
A[7][2].text=f'{inv.country.nunique()} countries'
alpha=rd('analysis/figure1_16s/statistics/Figure1_EF_sample_alpha_diversity.tsv.gz')
for j,site in enumerate(['oral','gut']):
 A[7][5+2*j].text=str(alpha[alpha.site==site].country.nunique())
 embed(A[10],2+3*j,site+'alpha',9+j*73,44,58,53)
 embed(A[11],3+3*j,site+'beta',10,36+j*40,90,29)
A[9][7].text='Gut'
for j,n in enumerate(inv.groupby('stage').country.nunique()):A[8][4+3*j].text=str(n)
z=rd('analysis/figure3_multimethod_v2/source_data/Figure3A_bubble_counts.tsv')
for idx,n in zip(range(17,29,2),z.sort_values(['site','contrast']).differentially_abundant_taxa):
 A[12][idx].set('r',str(5.3*math.sqrt(n/13)))
 A[12][idx+1].text=str(n)
m=rd('analysis/figure4_country_differences_allcountries/source_data/Figure4_country_pair_DA_counts.tsv').groupby('site').differentially_abundant_genera.median()
A[12][28].text=f'Country medians: oral {m.oral:g}, gut {m.gut:g}'
A[12][28].set('font-size','9')
m=rd('statistics/Figure2E_PERMANOVA.tsv').set_index(['site','variable']).r2
for i,var in enumerate(['stage','country','project','disease_group']):
 for j,site in enumerate(['oral','gut']):
  k=6+5*i+2*j;v=m[site,var];A[13][k].text=f'{100*v:.1f}'
  A[13][k-1].set('fill','rgb('+','.join(str(round(250-v*2*(250-c))) for c in [104,157,145])+')')
oes=rd('tables/T08_OES_effects.tsv').query('scope=="Adult core" and stage=="Overall" and comparison=="IBD"').iloc[0]
co=rd(F/'statistics/Figure5_cohort_effects.tsv').query('comparison=="IBD"');co=co[co.project.isin(oes.projects.split(';'))]
B[3][6].text=str(oes.HC);B[3][7].text=str(oes.case_n);B[3][8].text=f'{len(co)} case–control'
bb=B[5]; del bb[39:47]
col={'1':'#1b9e77','2':'#d95f02','3':'#7570b3'}
def X(t):return str(125+t*22)
for j,v in enumerate(co.itertuples()):
 i=3+4*j;y=29+j*11
 for elem in (bb[i],bb[i+3]):elem.set('cy',str(y));elem.set('fill',col[v.stage[-1]])
 bb[i+1].text={'He2017':'He','FAH-SYSU':'FAH-SYSU','Nielsen2014':'Nielsen','NorthIndia_PRJNA983946':'North India','Ireland_PRJNA813736':'Ireland','Mills2022':'Mills','HMP_iHMP':'iHMP','PRISM_AntiTNF':'PRISM','Krueger/UFPF2025':'UFPF'}[v.cohort]
 bb[i+1].set('y',str(y+3));bb[i+2].attrib.update(x1=X(v.ci_low),x2=X(v.ci_high),y1=str(y),y2=str(y),stroke=col[v.stage[-1]])
 bb[i+3].set('cx',X(v.estimate))
a=rd(F/'source_data/figure5_model_members.tsv').query('comparison=="IBD"').merge(co[['project','stage']],on='project',validate='many_to_one')
assert len(a)==1132
m=a.groupby(['stage','comparison_group']).oes_pct.median();m.to_csv('tables/T08b_stage_unadjusted_medians.tsv',sep='\t')
for i in range(3):
 for j,g in enumerate(['HC','IBD']):B[6][7+6*i+2*j].text=f'{m["Stage "+str(i+1),g]:.3f}'
z=rd('tables/T12_paths_descriptive.tsv').query('scope=="Adult core" and stage=="Overall"')
q=z[z.metric=='Total abundance'].iloc[0]
C[3][2].text=f'{q.k} case–control comparisons';C[3][7].text=str(q.HC);C[3][8].text=str(q.case_n);C[3][9].text=f'{q.N} participants'
# Proportions with different test families must not share a count scale.
for j,(name,label) in enumerate(zip(['Total abundance','Candidate abundance','Candidate share'],['Total','Contrib.','Share'])):
 a=z[z.metric==name].qvalue;n=a.notna().sum();k=(a<.05).sum();i=2+j*4
 C[4][i].text=label;C[4][i].set('font-size','9.5')
 C[4][i+1].set('width','52');C[4][i+1].set('x','48')
 C[4][i+2].set('width',str(52*k/n));C[4][i+2].set('x','48')
 C[4][i+3].text=f'{k}/{n}';C[4][i+3].set('x','105');C[4][i+3].set('font-size','10')
C[4][15].text='Significant / tested'
C[3][9].text='324 total; 282 stratified';C[3][9].set('font-size','10.6')
d=r.find('{'+ns+'}desc')
if d is not None:d.text='Analysis union: assay-specific records in primary or supporting analyses. Panels use their own eligibility criteria.'
E.ElementTree(r).write(out,encoding='utf-8',xml_declaration=True)
