"""Freeze targets by northern occurrence and missingness, before evaluating outcomes."""
import pandas as pd,json,pathlib as P
p=P.Path('run25');root=P.Path('run15/repo')
g=pd.read_csv(root/'results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str})
i=set((root/'config/db2_frozen_h1_islands.txt').read_text().splitlines());n=set(g.loc[g.analysis_regime.eq('northern_midlatitude'),'island_id'])&i
f=pd.read_csv(root/'data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str);f=f[f.island_id.isin(n)]
freq=f.species.value_counts();freq.rename_axis('species').rename('n').to_csv(p/'northern_freq_private.csv')
a=pd.DataFrame(json.load(open('run24/work/owner_direct_plus_source.json')))
traits=['floral_form','floral_symmetry','tube_depth_class','self_incompatibility','autonomous_selfing_capacity']
# Explicit flowering evidence rather than assuming ferns/gymnosperms have missing floral traits.
flower=set(a.loc[a.trait_name.isin(['floral_form','floral_symmetry','tube_depth_class','flower_primary_color','self_incompatibility']),'accepted_species'])
d=pd.read_excel(p/'acq/files/004_pollination-guide.xlsx').fillna('')
flower|=set(d.loc[d['Flower Structure'].isin(['open','irregular','bell','tube']),'Scientific Name'])
names=set(pd.read_csv('private-db1/species_axis_coverage.csv.gz',usecols=['accepted_species']).accepted_species)
aa=a[a.trait_name.isin(traits)].groupby('accepted_species').trait_name.nunique()
target=freq.rename('n').to_frame().join(aa.rename('known')).fillna(0);target=target[target.index.isin(flower&names)&target.known.lt(5)].copy();target['missing']=5-target.known.astype(int);target=target.reset_index().rename(columns={'index':'species'}).sort_values(['n','species'],ascending=[False,True]).head(3000)
target.to_csv(p/'priority3000_private.csv',index=False)
print(len(n),len(target),target.n.sum(),target.missing.sum())
