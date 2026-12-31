"""Remove each measured plant in turn from the cross-study PC modifier."""
import pandas as pd,numpy as np
d=pd.read_csv('expanded_species_scores.csv')
r=pd.read_csv('private_mainland_checklist.csv.gz');reg=pd.read_csv('private_mainland_regions.csv')
ids=np.load('private_detect.npz')['ids'];bp={k:set(g.species) for k,g in r.groupby('area_code_l3')}
pools={i:set.union(*(bp[j] for j in reg.loc[reg.id.eq(i),'tdwg'] if j in bp)) for i in ids}
rows=[]
for tag in ['pc_main_native_10','pc_allnh_native_10','page_allnh_native_importance_all_10','page_main_wild_importance_all_10']:
 g=d[d.tag.eq(tag)];W=np.array([[s in pools[i] for s in g.species] for i in ids]);v=g['mean'].values
 n=W.sum(1);old=np.divide(W@v,n,out=np.full(len(n),np.nan),where=n>0)
 for j,s in enumerate(g.species):
    A=W.copy();A[:,j]=False;n=A.sum(1);new=np.divide(A@v,n,out=np.full(len(n),np.nan),where=n>0)
    hit=np.isfinite(old)&np.isfinite(new)
    rows.append([tag,s,int(hit.sum()),np.corrcoef(old[hit],new[hit])[0,1],np.mean(abs(old[hit]-new[hit]))])
pd.DataFrame(rows,columns=['tag','removed_species','remaining_islands','correlation_on_common_support','mean_absolute_score_change']).to_csv('expanded_influence.csv',index=False)
