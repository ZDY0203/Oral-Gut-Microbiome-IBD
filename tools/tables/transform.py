from fields import *
from collections import Counter
terms={}
def rename(ts,fields,m):
    for t in ts.split():
        for f in fields.split(): terms.setdefault((t,f),{}).update(m)
rename('01 02 21','role usage',{'All used':'All analyses','main':'Main analysis','Main':'Main analysis','support_only':'Supplementary only','Support only':'Supplementary only','support':'Supplementary analysis'})
rename('21','figure',{f'Figure{i}':f'Figure {i}' for i in range(2,9)})
rename('02','phenotype',{'IBD':'IBD, subtype unspecified'})
rename('03 11a 11b 16 18a 18b 28e 28f 29','metric',{'shannon':'Shannon','simpson':'Simpson','genera':'Observed genera','observed_genera_rarefied_5000':'Observed genera (5,000 reads)'})
rename('18a 18b 28e 28f 28d','scope',{'Control_UC_CD_overall':'All stages','Control_UC_CD_within_stage':'Within stage','disease_MDS_axes':'Diagnosis','stage_MDS_axes':'Epidemiological stage'})
rename('18c','test_scope',{'Unadjusted single-factor association; factors overlap; no causal variance attribution':'Single-factor PERMANOVA'})
rename('14a 14b','version',{'Local pipeline':'Locally processed profiles','All records':'Combined profiles','Selected':'Final analysis set'})
rename('15a 15b','sensitivity',{'Japan_omitted':'Excluding PRJDB35832 (Japan)','Adult_category_omitted':'Excluding both age-category studies'})
rename('06','source',{'HMP363':'HMP (n = 363)','Singapore_Control20':'Singapore, control (n = 20)','Singapore_CD41':'Singapore, CD (n = 41)','Italy_maternal23':'Italy, maternal (n = 23)'})
rename('06','identity_scope',{'exact_reported_name_not_SGB_equivalence':'Exact reported species name'})
rename('06','unit',{'percent_original_full_profile_denominator':'% of original profile'})
rename('06','profile_version',{'MetaPhlAn3_author_reanalysis':'MetaPhlAn 3, author reanalysis','MetaPhlAn2_mpa_v20_m200':'MetaPhlAn 2 (mpa_v20_m200)','cMD3_MetaPhlAn3':'cMD 3, MetaPhlAn 3'})
rename('06b 25','list',{'All':'All OES reference species','F5':'Figure 5F: candidate species','F6':'Figure 6B: pooled species tests','F7':'Figure 7C–D: pathway contributions','F8':'Figure 8: oral model'})
rename('07a 26','metric',{'shared_species_n':'Number of shared species','shared_gut_abundance_pct':'Shared species in stool (%)','oral_gut_similarity':'Oral–fecal similarity'})
rename('08 22 30 12 31a 31c 31j 31n 31r','scope',{'Adult core':'Primary adult analysis','Extended support':'Extended analysis','Extended plus pediatric':'Extended analysis with children','Pediatric support only':'Pediatric cohorts only'})
rename('08l 08m','scope set_name',{'fixed305':'All reference species (305)','detected267':'Detected in oral profiles (267)','above205':'Above 0.1% in oral profiles (205)'})
rename('08f 08g 08m','covariates',{'age;sex_model':'Age, sex','sex_model':'Sex','age':'Age'})
rename('08f 08g','row_label',{'Random-effects pooled':'Pooled IBD','IBD random effect':'Pooled IBD','CD random effect':'Pooled CD','UC random effect':'Pooled UC'})
rename('08g','subtype',{'Overall':'IBD'})
rename('08h','status',{'ok':'Estimable','estimable_singular':'Estimable, singular fit'})
rename('23 24','kind',{'legacy_oes_pct':'Earlier OES (%)','species_percent':'Species abundance (%)','total':'Total pathway abundance','contribution':'Attributed abundance','share':'Within-pathway share'})
rename('23 24','feature',{'legacy_oes_pct':'Earlier OES (%)'})
rename('23','method',{'first':'First visit','participant_median':'Participant median'})
rename('25','source',{'old424':'Before inclusion of Italy (424)','Italy23':'Italy (23)','combined447':'All oral profiles (447)'})
rename('26','scope',{'strict18':'Full baseline match (18)','t0_19':'Baseline match (19)','age_known_strict':'Full match with known age (16)'})
rename('27','scope',{'maternal23':'All maternal profiles','age_known20':'Known maternal age'})
rename('31a 31c 31d 31n 31o 31p','panel',{'F5F_shared8':'Shared annotations (8 species)','oral_detected7':'Detected orally (7 species)','oral_above5':'Above 0.1% orally (5 species)','Fn_only':'Fusobacterium nucleatum','observed_each':'Nonzero pairs in all cohorts','historical7':'Earlier set (7 species)'})
rename('31a 31c 31d 31n 31o','omitted',{'none':'None'})
rename('31a 31o 31m','gate abundance_gate share_gate',{'testable':'Eligible','under 5%':'Prevalence below 5%','one project':'One study only','no valid block':'No eligible case–control stratum'})
rename('31e','selection',{'Top 8 pooled':'Eight highest pooled means','Additional: NS':'Additional, nonsignificant','Additional: Lower':'Additional, lower in IBD','Additional: Higher':'Additional, higher in IBD'})
rename('31f','metric',{'abundance':'Candidate abundance','share':'Candidate share'})
rename('31g 31h 31i','met_func_plot met_func',{'Vitamin-Biosynthesis':'Vitamin biosynthesis','GLYCOLYSIS-VARIANTS':'Glycolysis variants','Proteinogenic-Amino-Acid-Biosynthesis':'Proteinogenic amino acid biosynthesis','Amino-Acid-Biosynthesis':'Amino acid biosynthesis','Purine-Nucleotide-Biosynthesis':'Purine nucleotide biosynthesis','Sugar-Biosynthesis':'Sugar biosynthesis','Cell-Wall-Biosynthesis':'Cell wall biosynthesis','Pyrimidine-Nucleotide-Biosynthesis':'Pyrimidine nucleotide biosynthesis'})
rename('13a 32a 32b 32d 32f','model',{'G':'Gut RF','GO':'Joint RF','EN':'Oral EN','Gut_RF':'Gut RF','Joint_RF':'Joint RF','Oral elastic net':'Oral EN','Gut forest':'Gut RF','Joint forest':'Joint RF','OES_probability':'OES','oral_species_probability':'Oral EN','G_probability':'Gut RF','GO_probability':'Joint RF'})
rename('13b','contrast',{'Joint_RF - Gut_RF':'Joint RF - Gut RF','EN - OES':'Oral EN - OES'})
rename('13b','CI_role',{'Exploratory pointwise 95% CI; not FDR':'Pointwise 95% CI'})
rename('32c','species',{'Frozen_17_species_EN':'Oral EN (17 species)'})
rename('32c','role',{'Development apparent; selected features; not independent validation':'Apparent, development set'})
rename('32e','comparison',{'GO minus G_probability':'Joint RF - Gut RF'})
rename('32e','project_id',{'LOCO_macro':'Mean across held-out cohorts'})
rename('34a 34b 34c','analysis',{'no_CN_project':'Excluding PRJNA431126 (China)','no_IL_project':'Excluding PRJNA450540 (Israel)','cases':'IBD only','V4':'V4 only','V3V4':'V3–V4 only'})
rename('35a 35b','comparison',{'Within':'Within stage','Between':'Between stages','All':'All country pairs'})
rename('35a 35b','comparison stage_pair',{f'S{i}-S{j}':f'Stage {i} vs. stage {j}' for i in range(1,4) for j in range(i,4)})
numeric=re.compile(r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?')
history=set()
def convert(t,c,v):
    if v=='':return None
    if v.upper() in ('TRUE','FALSE'):return v.upper()
    if numeric.fullmatch(v) and not (len(v)>1 and v.startswith('0') and v[1].isdigit()):
        return int(v) if re.fullmatch(r'-?\d{1,15}',v) else float(v)
    new=terms.get((t,c),{}).get(v,v)
    if t in ('08f','08g') and c=='row_label' and v.startswith('[S'):
        new=re.sub(r'^\[S[123]\] (?:(?:UC|CD) \| )?','',v)
        new=re.sub(r' \([A-Z]{3}\)$','',new)
    if v!=new:history.add(('T'+t,c,v,new))
    return new
def reshape(i,t):
    h,*raw=tsvrows(gettsv(i,'T'+t))
    assert len(set(h))==len(h)
    tab=[dict(zip(h,r,strict=True)) for r in raw]
    dup=duplicates if t in ('08f','08g') else {'region':'species'} if t=='31k' else {}
    if t=='18a':
        assert all(d['stage']=='' for d in tab)
        h.remove('stage')
        alignment.append(['Data S2','T18a','stage','','Empty column; overall comparison is identified by scope'])
    for a,b in dup.items():
        for d in tab:
            assert d[a]==d[b] or d[a]=='NA' and d.get('pooled')=='TRUE',(t,a,b,d[a],d[b])
    cols=list(dict.fromkeys([f for f in keys.get(t,[]) if f in h]+[f for f in h if f not in dup]))
    mapped={k:names.get(t,{}).get(k,common.get(k,k)) for k in cols}
    assert len(set(a.lower() for a in mapped.values()))==len(mapped),(t,mapped)
    for k in h:
        new=mapped[dup.get(k,k)]
        alignment.append([f'Data S{i}','T'+t,k,new,'Consolidated; NA on pooled rows where unavailable' if k in dup and t!='31k' else 'Duplicate of species' if k in dup else ''])
    body=[[convert(t,c,row[c]) for c in cols] for row in tab]
    return {'id':'T'+t,'columns':list(mapped.values()),'original':cols,'rows':body,'title':titles[t],'note':notes[t]}

alignment=[['Data','Table','Original field','Publication field','Note']]
