"""Recalculate selected study quantities without access to private source directories."""
from pathlib import Path
import os
scratch = Path(os.environ['CHM_SCRATCH'])
dataset = Path(os.environ['CHM_DATA'])
from zipfile import ZipFile
from math import erfc, sqrt
import numpy as np
import pandas as pd

if not __debug__:
    raise RuntimeError("Do not disable assertions")
base=Path(__file__).resolve().parents[1]
out=scratch
out.mkdir(exist_ok=True)
z=ZipFile(dataset/'abundance_matrices.zip')
meta=pd.read_csv(dataset/'metadata.csv',index_col='record',keep_default_na=False)
checks=[]

def data(name,**kw):
    with z.open(name+'.csv') as f:
        return pd.read_csv(f,float_precision='round_trip',**kw)

def table(i,key):
    return pd.read_csv(dataset/f'Data/S{i}/T{key}.tsv',sep='\t',float_precision='round_trip')

def test(label,calculated,reported,atol=1e-12):
    a,b=map(lambda x: np.asarray(x,dtype=float),(calculated,reported))
    assert a.shape==b.shape,(label,a.shape,b.shape)
    bad=~np.isclose(a,b,atol=atol,rtol=1e-10,equal_nan=True)
    peak=np.nanmax(np.abs(a-b))
    checks.append([label,a.size,int(bad.sum()),float(peak)])
    if bad.any():
        print('CHECK:',label,bad.sum(),'max',peak,'example',a[bad][0],b[bad][0])

def bh(x):
    x=np.asarray(x)
    idx=np.argsort(x)
    q=np.zeros(len(x))
    q[idx]=np.minimum(1,np.minimum.accumulate((x[idx]*len(x)/np.arange(1,len(x)+1))[::-1])[::-1])
    return q

def rank_test(x,case):
    v=x.dropna()
    mask=case.loc[v.index]
    n=int(mask.sum())
    m=len(v)-n
    u=v.rank()[mask].sum()-n*(n+1)/2
    tie=v.value_counts().to_numpy(dtype=float)
    sd=sqrt(n*m/12*((n+m+1)-(tie**3-tie).sum()/((n+m)*(n+m-1))))
    p=erfc(max(0,abs(u-n*m/2)-0.5)/(sd*sqrt(2))) if sd else 1
    return u,p,u/(n*m)

# S1 and S2: cohort use counts and pairwise rank statistics.
obs=meta.assign(modality=meta.site.str.title()+' '+meta.assay).groupby(
    ['stage','modality','country','project','analysis','diagnosis']).size()
t=table(1,'02')
assert len(obs)==len(t)
test('T02 groups',obs.reindex(pd.MultiIndex.from_frame(t.iloc[:,:6])).values,t.n)
div=data('diversity',index_col=0).join(meta)
for key in ['18a','18b']:
    tab=table(2,key)
    stats=[]
    for r in tab.itertuples():
        m=div[div.site.eq(r.site.lower()) & div.diagnosis.isin([r.group1,r.group2])]
        if key=='18b':
            m=m[m.stage==r.stage]
        f=m.diagnosis==r.group1
        u,_,_=rank_test(m[r.metric],f)
        stats.append([f.sum(),(~f).sum(),u])
    test('T'+key+' sample sizes and U',stats,tab[['n1','n2','statistic']])

# S3, S4, S9: regenerate relative abundances, test geography assignments.
counts=data('genus_counts',index_col=0)
frac=counts.div(counts.sum(axis=1),axis=0)
filt=data('genus_filter')
cm=data('country_genus_means')
cc=table(9,'35a')
for site,sub in filt.groupby('site'):
    x=frac.loc[meta.loc[frac.index,'site']==site,sub.genus]
    test('T48 '+site+' means and prevalence',np.column_stack([x.mean(),x.gt(0).mean()]),
         sub[['mean_relative_abundance','prevalence']])
    regions=x.groupby(meta.loc[x.index,'country']).mean()
    c=cm[cm.site==site]
    assert set(c.genus)==set(sub.loc[sub.retained,'genus'])
    test('T49 '+site+' means',[regions.loc[r.country,r.genus] for r in c.itertuples()],c.mean_relative_abundance)
    stage=c.drop_duplicates('iso2').set_index('iso2').stage.str.extract(r'(\d+)')[0].astype(int)
    rows=cc[cc.site.str.lower()==site]
    test('T35a '+site+' labels',np.column_stack([rows.country1.map(stage),rows.country2.map(stage)]),rows[['stage1','stage2']])

# Check reported concordance and geographic summaries from the constituent model tables.
a=table(3,'19a')
keys=['site','genus','contrast']
a=a.merge(a.loc[a.method=='LMM',keys+['estimate']].rename(columns={'estimate':'lmm'}),on=keys,validate='m:1')
a['same_sign']=np.sign(a.estimate)==np.sign(a.lmm)
a['both']=a.same_sign & (a.fdr<.05)
observed=a.groupby(keys).agg(sig=('significant','sum'),both=('both','sum'))
b=table(3,'19b').set_index(keys)
test('T19b four-method counts',observed.loc[b.index],b[['n_methods_significant','n_methods_sig_dir']])
pairs=table(4,'20b').assign(hit=lambda df:df.fdr<.05)
geo=['site','country1','country2']
freq=pairs.groupby(geo).hit.agg(['sum','size'])
for label,g in [('T20a',table(4,'20a')),('T35a',cc)]:
    idx=pd.MultiIndex.from_frame(g[geo])
    test(label+' country counts',freq.loc[idx],g[['differentially_abundant_genera','modeled_genera']])

# S5: score thresholds, robust family comparison and control distributions.
scores=data('oes',index_col=0)
t=table(5,'08e')
test('T08e AUROCs',[rank_test(scores[f'OES_pct_at_{k}'],scores.subtype!='Control')[2] for k in t.threshold],t.auc)
coh=pd.concat([table(5,'08f'),table(5,'08g')],ignore_index=True)
coh=coh[coh.HC3_pvalue.notna()].copy()
assert len(coh)==24
test('T08f/g ordinary adult BH',bh(coh.pvalue),coh.qvalue)
coh['alternative_HC3_adult_24']=bh(coh.HC3_pvalue)
coh['absolute_difference']=abs(coh.alternative_HC3_adult_24-coh.HC3_qvalue)
coh[['project','comparison','HC3_pvalue','HC3_qvalue','alternative_HC3_adult_24','absolute_difference']].to_csv(out/'hc3.csv',index=False)
print('HC3 adult-only vs stored family:',sum(coh.absolute_difference>1e-12),'different;',sum((coh.HC3_qvalue<.05)!=(coh.alternative_HC3_adult_24<.05)),'decisions changed')
legacy=data('legacy_profiles',index_col=0)
sp=data('legacy_species_pct',index_col=0)
ref=data('oral_reference')
shared=sp.columns.intersection(ref.species)
assert len(shared)==204
test('T46 legacy scores',sp[shared].sum(axis=1).reindex(legacy.index),legacy.legacy_oes_pct)
support=data('support_genus_counts',index_col=0)
libs=data('support_libraries',index_col=0).loc[support.index]
test('T45 libraries and richness',np.column_stack([support.sum(axis=1),support.gt(0).sum(axis=1)]),libs[['analysis_library_size','observed_genera']])
ru=data('russia_pct',index_col=0)
test('T47 detected features',ru.gt(0).sum(axis=1),data('russia_coverage',index_col=0).loc[ru.index,'features_detected'])
test('T47 percentages',ru.sum(axis=1),np.repeat(100.,len(ru)),1e-6)
tab=table(5,'24')
for (study,ctry,group,kind),g in tab.groupby(['study','country','group','kind']):
    ids=legacy[(legacy.study_name==study)&(legacy.country==ctry)&(legacy.source_group==group)].index
    src={'legacy_oes_pct':legacy,'species_percent':sp}.get(kind)
    if src is None:
        src=data('legacy_community_'+study,index_col=0)
    x=src.loc[ids,g.feature]
    test('T24 '+study+' '+group+' '+kind,np.column_stack([x.count(),x.gt(0).sum(),x.median(),x.mean()]),
         g[['n','positive','median_pct','mean_pct']])

# S5/T23: reselect the eligible feature set, reconstruct both visit strategies and BH.
tab=table(5,'23')
for study,g in legacy[legacy.use=='Repeat comparison'].groupby('study_name'):
    group=g.sort_values('visit_order')
    sid=meta.loc[group.index,'participant']
    assert sid.ne('').all() and not group.assign(sid=sid).duplicated(['sid','visit_order']).any()
    case=meta.loc[group.index].drop_duplicates('participant').set_index('participant').diagnosis.ne('Control')
    matrices={'legacy_oes_pct':legacy[['legacy_oes_pct']],'species_percent':sp}
    for k in ['total','contribution','share']:
        matrices[k]=data('legacy_'+('community' if k=='total' else k)+'_'+study,index_col=0)
    for kind,matrix in matrices.items():
        obs=matrix.loc[group.index].set_axis(sid)
        first=obs[~obs.index.duplicated()]
        med=obs.groupby(level=0).median().reindex(first.index).where(first.notna())
        ok=(first.gt(0).sum()>=.1*first.count()) & (first[case].count()>=5) & (first[~case].count()>=5) & (first.nunique()>1)
        for method,src in [('first',first),('participant_median',med)]:
            target=tab[(tab.study==study)&(tab.kind==kind)&(tab.method==method)]
            assert set(target.feature)==set(first.columns[ok]),(study,kind,method)
            if target.empty:
                continue
            values=[]
            for feature in target.feature:
                x=src[feature]
                _,p,auc=rank_test(x,case)
                values.append([x[case].count(),x[~case].count(),x[case].median(),x[~case].median(),2*auc-1,p])
            calc=np.asarray(values)
            test('T23 '+study+' '+kind+' '+method,np.column_stack([calc,bh(calc[:,5])]),
                 target[['n_ibd','n_control','median_ibd','median_control','rank_biserial','p','q']])

# S6: species eligibility is read from the reported project list, not refitted.
t=table(6,'22')
t=t[(t.scope=='Adult core')&(t.stage=='Overall')&t.oral_reference_exact]
species=data('oral_species_17_pct',index_col=0).join(meta[['diagnosis','project']])
assert len(t)==17
elig=data('eligibility',index_col=0)
assert set(elig.index)==set(species.index) and elig.model_eligible.sum()==1132
grouped=scores.loc[elig.index[elig.model_eligible==1]].copy()
grouped['group']=np.where(grouped.subtype=='Control','Control','IBD')
med=grouped.groupby(['stage','group']).OES_pct_at_1.median()
target=table(5,'08b')
test('T08b six medians',[med.loc[r.stage,r.comparison_group] for r in target.itertuples()],target.oes_pct)
species=species.loc[elig.index[elig.model_eligible==1]]
assert (species.project==elig.loc[species.index,'project']).all()
# Rebuild pooled and stage-specific descriptive quantities for all adult feature rows.
lookup={}
for pr,gr in species.groupby('project'):
    ids=data('features_'+pr,dtype=str)
    raw=data('species_'+pr,index_col=0)
    assert set(ids.feature)==set(raw.index)
    raw=raw.loc[ids.feature,gr.index]
    ctrl=gr.index[gr.diagnosis=='Control']
    cases=gr.index[gr.diagnosis!='Control']
    for name,tax,a,b in zip(ids.exact_name,ids.ncbi_taxon_id,raw[ctrl].sum(axis=1),raw[cases].sum(axis=1)):
        lookup[(pr,name,'NCBI:'+str(tax))]=(len(ctrl),len(cases),a,b)
all_adult=table(6,'22').query("scope=='Adult core'")
full=[]
for r in all_adult.itertuples():
    h,c,a,b=np.sum([lookup[(pr,r.exact_name,r.identity_key)] for pr in r.projects.split(';')],axis=0)
    full.append([h,c,a/h,b/c])
test('T22 adult overall and stage N and means',full,all_adult[['Control','case_n','mean_Control_pct','mean_IBD_pct']])
stats=[]
for r in t.itertuples():
    x=species[species.project.isin(r.projects.split(';'))]
    feat=r.exact_name.removeprefix('s__')
    a=x.loc[x.diagnosis=='Control',feat].dropna()
    b=x.loc[x.diagnosis!='Control',feat].dropna()
    stats.append([len(a),len(b),a.mean(),b.mean()])
test('T22 oral species N and group means',stats,t[['Control','case_n','mean_Control_pct','mean_IBD_pct']])

# S7: group sizes and means using each row's reported analytical projects.
t=table(7,'12')
t=t[(t.scope=='Adult core')&(t.stage=='Overall')]
total=pd.concat(data(Path(f).stem) for f in z.namelist() if f.startswith('pathways_PRJ'))
cand=data('candidate_pathways')
for metric,df,col in [('Total abundance',total,'abund'),('Candidate abundance',cand,'abundance'),('Candidate share',cand,'share')]:
    part=t[t.metric==metric]
    groups=df.join(meta[['diagnosis','project']],on='record').groupby('pathway')
    stats=[]
    for r in part.itertuples():
        x=groups.get_group(r.pathway)
        x=x[x.project.isin(r.projects.split(';'))]
        a=x.loc[x.diagnosis=='Control',col].dropna()
        b=x.loc[x.diagnosis!='Control',col].dropna()
        stats.append([len(a),len(b),a.mean(),b.mean()])
    test('T12 '+metric,stats,part[['Control','case_n','mean_control','mean_case']])
pairs=data('pediatric_species_pathway_pairs').merge(data('pediatric_pair_set'),on='feature',validate='m:1')
assert len(pairs)==373*25
den=data('pediatric_denominators')
cells=den.merge(pairs.groupby(['record','pathway'],as_index=False).source_stratified_abundance.sum(),validate='1:1')
valid=cells.den.gt(0)
positive=cells.source_stratified_abundance.gt(0)
assert (len(cells),valid.sum(),positive.sum(),(valid&~positive).sum())==(5275,4039,354,3685)
assert not (positive&~valid).any()
print('T31r pediatric denominators:',sum(valid&~positive),'defined zeros;',sum(~valid),'undefined')

# S8: recompute AUROCs using ranks of fixed predictions, without refitting.
ex=data('external_matched')
cols={'EN':'oral_EN','OES':'OES_pct','Gut_RF':'Gut_RF','Joint_RF':'Joint_RF'}
def auc(frame,model):
    return rank_test(frame[cols[model]],frame.y.eq(1))[2]
t=table(8,'13a')
calc=[]
for r in t.itertuples():
    block='PRJEB76677' if r.block=='Knoll_Germany_siblings' else r.block
    x=ex[ex.project==block]
    calc.append([len(x),sum(x.y==0),sum(x.y==1),auc(x,r.model)])
test('T13a fixed-score validation',calc,t[['N','controls','IBD','AUROC']])
t=table(8,'13b')
calc=[]
for r in t.itertuples():
    x=ex[ex.stage==r.stage]
    a,b=r.contrast.split(' - ')
    calc.append([len(x),auc(x,a)-auc(x,b)])
test('T13b paired AUROC differences',calc,t[['N','delta_AUC']])
z.close()
pd.DataFrame(checks,columns=['check','cells','failed','max_abs_difference']).to_csv(out/'tests.csv',index=False)
print(len(checks),'checks;',sum(x[1] for x in checks),'numeric values;',sum(x[2] for x in checks),'differences')
if any(x[2] for x in checks):
    raise SystemExit(1)
