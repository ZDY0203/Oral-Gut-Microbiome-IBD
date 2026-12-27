from pathlib import Path
import pandas as pd,numpy as np,hashlib,shutil
from datetime import date
OLD=Path('../manuscript_all_used_2026-12-05')
C=Path('@PROJECT@/external')
fr='FerrettiP_2018';project='PRJNA352475'
md=next((C/'cMD3_resources').rglob(fr+'_metadata.tsv'))
pf=C/'cMD3_selected_profiles'/(fr+'.relative_abundance.tsv')
ena=Path('references/ENA_PRJNA352475.tsv')
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
src=Path('source_data');T=Path('tables')
for f in ['tmp','logs','source_data','tables','supplement','figures','references']:Path(f).mkdir(exist_ok=True)
rd=lambda p:pd.read_csv(p,sep='\t',low_memory=False)
strings=lambda p:pd.read_csv(p,sep='\t',dtype=str,keep_default_na=False)
def save(o,p):o.to_csv(p,sep='\t',index=False,na_rep='NA')
d=rd(md);m=pd.read_csv(pf,sep='\t',encoding='utf-16')
assert d.sample_id.is_unique and m.sample_id.is_unique and set(d.sample_id)==set(m.sample_id)
m=m.set_index('sample_id').loc[d.sample_id]
for col in ['subject_id','family_role','body_site','age_category','NCBI_accession','country','disease']:
 assert (m[col].values==d[col].values).all(),col
a=d.merge(rd(ena),left_on='NCBI_accession',right_on='run_accession',validate='1:1',suffixes=('','_ena'))
assert len(a)==len(d) and a.sample_id.eq(a.sample_alias).all()
mat=m.filter(regex=r'^k__Bacteria.*\|s__[^|]+$').copy()
mat.columns=mat.columns.str.split('|').str[-1]
assert mat.columns.is_unique and np.isfinite(mat.values).all() and (mat.values>=0).all()
all_sp=m.filter(regex=r'^k__.*\|s__[^|]+$').copy()
all_sp.columns=all_sp.columns.str.split('|').str[-1]
assert all_sp.columns.is_unique and all_sp.sum(axis=1).max()<100.01
a['profile_mass_pct']=a.sample_id.map(mat.sum(axis=1))
a['species_detected']=a.sample_id.map((mat>0).sum(axis=1))
mother=(a.age_category.eq('adult')&a.family_role.eq('mother')&a.subject_id.eq(a.sample_id.str[3:9]+'_mo')&(a.age.ge(18)|a.age.isna()))
oral=a.body_site.eq('oralcavity') & a.body_subsite.eq('tongue_dorsum') & a.experiment_title.str.endswith(': tongue dorsum') & a.sample_id.str.contains(r'MS\d+SA_t0M')
fec=a.body_site.eq('stool') & a.experiment_title.str.endswith(': stool') & a.sample_id.str.contains(r'MS\d+FE_t0M')
a['eligible']=mother & (oral|fec) & a.country.eq('ITA') & a.country_ena.str.startswith('Italy:') & a.disease.eq('healthy') & a.study_condition.eq('control') & a.library_source.eq('METAGENOMIC') & a.library_strategy.eq('WGS') & a.species_detected.gt(0)
a['visit']=a.sample_id.str.extract(r'_(t0M\d+)$')
keys=['subject_id']  # both have the t0 token; full suffix matched separately for strict analysis
mouth=a[a.eligible &oral].copy()
gut=a[a.eligible &fec].merge(mouth[keys],on=keys,validate='1:1')
assert len(mouth)==23 and len(gut)==19 and gut.subject_id.is_unique and mouth.subject_id.is_unique
b=pd.concat([mouth,gut]);assert b.sample_accession.is_unique and b.run_accession.is_unique
a['use']=np.select([a.sample_id.isin(mouth.sample_id),a.sample_id.isin(gut.sample_id),~a.body_site.isin(['oralcavity','stool']),~a.age_category.eq('adult'),~mother,~(oral|fec),a.eligible],['oral_reference','matched_stool','other_site','not_adult','conflicting_maternal_id','site_or_visit_conflict','no_eligible_oral_match'],default='other_exclusion')
save(a,src/'eligibility_214.tsv');save(b,src/'used_42.tsv')
mat.loc[b.sample_id].to_csv(src/'bacterial_profiles.tsv.gz',sep='\t')
for f in (OLD/'tables').glob('T*'):shutil.copy(f,T/f.name)
t=rd(T/'T06_oral_305.tsv')
it=t[t.source=='HMP363'].copy()
it['source']='Italy_maternal23';it['profile_version']='cMD3_MetaPhlAn3';it['n_records']=23
v=all_sp.loc[mouth.sample_id];it['represented']=it.species.isin(v.columns)
for col,x in [('detected_gt0',(v>0).sum()),('detected_gt01pct',(v>.1).sum()),('prevalence_gt01pct',(v>.1).mean()),('mean_RA_pct',v.mean())]:
 it[col]=it.species.map(x)
out=pd.concat([t,it]);save(out,T/'T06_oral_305.tsv')
def coverage(z):
 c=[]
 for k in ['All','F5','F6','F7','F8']:
  l=z if k=='All' else z[z[k]]
  c.append(dict(list=k,n=l.species.nunique(),represented=l[l.represented].species.nunique(),detected=l[l.detected_gt0>0].species.nunique(),above_01pct=l[l.detected_gt01pct>0].species.nunique()))
 return pd.DataFrame(c)
save(coverage(out),T/'T06b_oral_support.tsv')
cv=pd.concat([coverage(v).assign(source=g) for g,v in [('old424',t),('Italy23',it),('combined447',out)]])
save(cv,T/'T25_oral_coverage_change.tsv')
w=out.groupby('species')[['detected_gt0','detected_gt01pct']].max()
chg=w.gt(0)&~t.groupby('species')[w.columns].max().gt(0)
save(chg[chg.any(axis=1)].reset_index(),T/'T25b_new_detections.tsv')
# Preserve all prior rows. Link runs already registered but not yet counted.
x=strings(OLD/'source_data/usage.tsv.gz')
mi=strings('../figure1_complete_resource_inventory_v4_2026-10-16/source_data/resource_union_membership.tsv')
idmap=mi[mi.project==project].set_index('record_id').ids.str.split(';').str[0]
back=dict(zip(idmap,idmap.index));assert len(back)==3 and set(back).issubset(set(b.run_accession))
prev=x[x.usage!='unused']
assert not set(b.run_accession)&set(prev.run) and not set(b.sample_accession)&set(prev.biosample)
assert project not in set(prev.project)
assert set(prev.loc[prev.country=='Italy','stage'])=={'Stage 2'}
x=x[~x.record_id.isin(back.values())]
rows=[]
for y in b.itertuples():
 site='oral' if y.body_site=='oralcavity' else 'gut'
 mod=site.title()+' shotgun';pid=project+'::'+y.subject_id;key='BioSample|'+y.sample_accession
 role='S6_reference' if site=='oral' else 'S13_pair'
 if site=='oral' and y.subject_id in set(gut.subject_id):role+=';S13_pair'
 row={k:'' for k in x.columns}
 row.update({f'Figure{i}':'-' for i in range(2,9)})
 row.update(record_id=back.get(y.run_accession,'S2|'+y.run_accession),stage='Stage 2',country='Italy',project=project,phenotype='Control',modality=mod,in_old_inventory=str(y.run_accession in back),source_380='False',specimen_key=key,subject_key=pid,identity_status='verified_study_id',frozen8_age_conflict='False',main='False',support=role,resource_route='existing_cmd3_profile',usage='support_only',reason='maternal_reference_not_IBD_comparator',Figure5='support',run=y.run_accession,biosample=y.sample_accession,source_title=y.sample_id,material='tongue_dorsum' if site=='oral' else 'feces',age_evidence='adult_mother' if pd.isna(y.age) else str(y.age),biological_key=key,link_rule='ENA_alias_and_curated_id',person_evidence_key=pid,person_basis='maternal_subject_id',within_modality_key=mod+'|'+key,legacy_reference=fr+'::'+y.sample_id)
 rows.append(row)
x=pd.concat([x,pd.DataFrame(rows)]);assert x.record_id.is_unique
save(x,src/'usage.tsv.gz')
v=(OLD/'assemble.py').read_text(encoding='utf8')
exec(v[v.index("a=x[x.usage!="):v.index("for n in ['supplement_figure")])
v=(OLD/'audit.py').read_text(encoding='utf8')
exec(v[v.index('r=[]\nfor i in range(2,9)'):v.index('for f,n in [(S/')])
assert len(a)==9592 and a.biological_key.nunique()==9464
print(cv.to_string(index=False),mouth.profile_mass_pct.min(),len(mat.columns))
files=[md,pf,ena,OLD/'source_data/usage.tsv.gz',OLD/'tables/T06_oral_305.tsv',OLD/'supplement.R',OLD/'assemble.py',OLD/'audit.py',OLD/'render1.R']
save(pd.DataFrame([dict(path=str(p),sha256=sha(p)) for p in files]),'references/inputs.tsv')
