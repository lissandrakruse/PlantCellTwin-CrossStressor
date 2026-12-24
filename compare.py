"""Exploratory tissue-specific comparison of NASA processed OSD-7/476 data.
Prior panel fixed from PlantCellTwin archived frozen results; no tuning on OSD-476.
All Apollo contrasts share controls and are not independent replications.
"""
from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd
from scipy.stats import ttest_ind,spearmanr
from scipy.stats import false_discovery_control
P=Path(__file__).parent; D=P/'data'; O=P/'results';O.mkdir(exist_ok=True)
a=pd.read_csv(D/'GLDS-7_array_normalized_expression_probeset_GLmicroarray.csv')
b=pd.read_csv(D/'GLDS-476_rna_seq_differential_expression_GLbulkRNAseq.csv')
m=pd.read_csv(D/'GLDS-476_rna_seq_SampleTable_GLbulkRNAseq.csv').set_index('Unnamed: 0').condition
panel={'AT2G35930':'PUB23','AT5G59820':'ZAT12','AT1G19210':'ERF017','AT1G13260':'RAV1','AT1G19180':'JAZ1','AT2G44840':'ERF13','AT1G28370':'ERF11','AT5G47220':'ERF2','AT3G45640':'MPK3','AT1G80840':'WRKY40','AT4G23810':'WRKY53','AT5G27420':'ATL31'}
# single locus mappings only; mean across probes on the NASA normalized log scale
cols=list(a.columns[9:]); a=a[a.TAIR.str.fullmatch(r'AT[1-5MC]G\d{5}',na=False)&(a.count_ENSEMBL_mappings==1)]
a=a.groupby('TAIR')[cols].mean();b=b[b.TAIR.str.fullmatch(r'AT[1-5MC]G\d{5}',na=False)].set_index('TAIR')
assert b.index.is_unique
genes=sorted(set(a.index)&set(b.index)); out=pd.DataFrame(index=genes)
def bh(p):return false_discovery_control(np.nan_to_num(p,nan=1.0))
def delta(x,f,g):return x[f].mean(axis=1)-x[g].mean(axis=1)
groups={}
for t in ['Shoot','Hypocotyl','Root']:
 f=[c for c in cols if f'_{t}_FLT_' in c];g=[c for c in cols if f'_{t}_GC_' in c];assert len(f)==len(g)==5
 out[t+'_lfc']=delta(a,f,g)
 stat=ttest_ind(a[f],a[g],axis=1,equal_var=False).pvalue
 out[t+'_fdr']=pd.Series(bh(stat),index=a.index)
 groups[t]=(a,f,g)
lcols=list(m.index); l=np.log2(b[lcols]+1)
for n in [11,12,17]:
 c=f'(Apollo {n} regolith)v(JSC-1A lunar simulant)'
 out[f'Apollo{n}_lfc']=b['Log2fc_'+c];out[f'Apollo{n}_fdr']=b['Adj.p.value_'+c]
 f=list(m[m==f'Apollo.{n}.regolith'].index);g=list(m[m=='JSC.1A.lunar.simulant'].index)
 # published paper uses first 4 JSC controls; exact sensitivity with these uses log normalized counts, not DESeq2
 g4=[x for x in g if int(x[3:])<=5691023];assert len(g4)==4 and len(f)==4
 out[f'Apollo{n}_lfc_4controls']=delta(l,f,g4)
 groups[f'Apollo{n}_8controls']=(l,f,g);groups[f'Apollo{n}_4controls']=(l,f,g4)
 # Verify effect sign convention on normalized counts.
 print(n,len(f),len(g),spearmanr(out[f'Apollo{n}_lfc'],delta(l,f,g).reindex(genes),nan_policy='omit').statistic)
out['symbol']=b.SYMBOL;out.to_csv(O/'gene_effects.csv')
panelout=out.reindex(panel).copy();panelout.insert(0,'prior_panel_symbol',list(panel.values()));panelout.to_csv(O/'prior_panel.csv')
def module_test(x,f,g):
 y=x.reindex(panel)[f+g].dropna()
 assert len(y)==len(panel)
 z=y.sub(y.mean(axis=1),axis=0).div(y.std(axis=1,ddof=0).replace(0,np.nan),axis=0)
 scores=z.mean(axis=0).to_numpy()
 dif=scores[:len(f)].mean()-scores[len(f):].mean()
 vals=np.array([scores[list(k)].sum()/len(f)-(scores.sum()-scores[list(k)].sum())/len(g) for k in combinations(range(len(scores)),len(f))])
 return len(y),len(f),len(g),dif,np.mean(np.abs(vals)>=abs(dif)-1e-12),int((delta(y,f,g)>0).sum())
rows=[]
for name,(x,f,g) in groups.items():rows.append([name,*module_test(x,f,g)])
res=pd.DataFrame(rows,columns=['contrast','n_genes','n_treat','n_control','module_delta_z','p_exact_two_sided','genes_up'])
# root intentionally descriptive discovery; nine holdout/sensitivity comparisons only, conservatively include all nine tests
res['q_BH']=np.nan; sel=res.contrast!='Root';res.loc[sel,'q_BH']=bh(res.loc[sel,'p_exact_two_sided'].values)
res.to_csv(O/'panel_permutation.csv',index=False)
print(res.to_string(index=False))
for t in ['Shoot','Hypocotyl','Root']:
 for n in [11,12,17]:
  z=out[[t+'_lfc',f'Apollo{n}_lfc']].dropna(); print(t,n,len(z),round(spearmanr(z.iloc[:,0],z.iloc[:,1]).statistic,4))
# The original publication states A11 n=3 but public NASA file has four. 
# Until excluded accession is verified, examine all four possible leave-one-out subsets
# with the first four JSC controls; descriptive sensitivity, not additional inference.
a11=list(m[m=='Apollo.11.regolith'].index); jsc=list(m[m=='JSC.1A.lunar.simulant'].index)[:4]
rows=[]
for omitted in a11:
 f=[s for s in a11 if s!=omitted]
 rows.append([omitted,*module_test(l,f,jsc)])
pd.DataFrame(rows,columns=['excluded_sample','n_genes','n_treat','n_control','module_delta_z','p_exact_two_sided_descriptive','genes_up']).to_csv(O/'a11_leave_one_out.csv',index=False)
# Descriptive genome-wide correlations only; not a significance test across correlated genes.
rows=[]
for t in ['Shoot','Hypocotyl','Root']:
 for n in [11,12,17]:
  z=out[[t+'_lfc',f'Apollo{n}_lfc']].dropna()
  rows.append([t,n,len(z),spearmanr(z.iloc[:,0],z.iloc[:,1]).statistic])
pd.DataFrame(rows,columns=['OSD7_tissue','Apollo','common_loci','spearman_rho']).to_csv(O/'genome_concordance.csv',index=False)
# gene-level stable direction across all 3, both comparator variants; descriptive
v=panelout[[f'Apollo{n}_lfc' for n in [11,12,17]]+[f'Apollo{n}_lfc_4controls' for n in [11,12,17]]]
print('prior panel with positive direction in all regolith contrasts:',v.index[(v>0).all(axis=1)].tolist())
print(pd.read_csv(O/'a11_leave_one_out.csv').to_string(index=False))
# Candidate robustness across all possible Apollo 11 exclusions.
loo=pd.DataFrame({omitted:delta(l,[c for c in a11 if c!=omitted],jsc).reindex(panel) for omitted in a11})
loo.to_csv(O/'a11_gene_leave_one_out.csv')
candidate=panelout[['prior_panel_symbol','Shoot_lfc','Hypocotyl_lfc','Root_lfc']].copy()
candidate['positive_all_six_lunar_effects']=(v>0).all(axis=1)
candidate['positive_all_a11_exclusions']=(loo>0).all(axis=1)
candidate.to_csv(O/'candidate_robustness.csv')
print(candidate.to_string())
# Matched-plate sensitivity: metadata labels replicates 1-4 consistently across treatments.
# Confirm with physical plate assignment before presenting as formal blocked inference.
from itertools import product
pairs=[]
for n in [11,12,17]:
 f=list(m[m==f'Apollo.{n}.regolith'].index)
 x=l.reindex(panel)[f+jsc]
 z=x.sub(x.mean(axis=1),axis=0).div(x.std(axis=1,ddof=0),axis=0).mean(axis=0)
 ds=z[f].values-z[jsc].values
 perms=np.array([np.mean(ds*np.array(sign)) for sign in product([-1,1],repeat=4)])
 pairs.append([n,float(ds.mean()),float(np.mean(np.abs(perms)>=abs(ds.mean())-1e-12))])
pd.DataFrame(pairs,columns=['Apollo','paired_delta_z','exact_sign_flip_p_descriptive']).to_csv(O/'paired_plate_sensitivity.csv',index=False)
