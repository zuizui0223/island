"""Coverage only; exact documented growth/life-state join, no new outcome fitting."""
import json, hashlib
import numpy as np
import pandas as pd
from parent import ROOT, norm, prep

PIN='83b23e7874d73387a0c24aeae3e2931c50ec7c78cad52ff26cdfc99d1b6623b1'
CATS=('annual_herb','perennial_herb','woody_perennial')

def load_life(root=ROOT):
    p=root/'life.csv';assert hashlib.sha256(p.read_bytes()).hexdigest()==PIN
    d=pd.read_csv(p,dtype=str);assert len(d)==257401 and list(d.columns)==['Family','Genus','Accepted Name','LifeCycle','Woodiness']
    d['name']=d['Accepted Name'].map(norm);d=d.loc[d.name.str.fullmatch(r'[^\s]+ [^\s]+')].copy()
    maps={};stats={}
    for col,allowed in [('LifeCycle',('Annual','Perennial')),('Woodiness',('Non-Woody','Woody'))]:
        bad=set(d.loc[d[col].notna()&~d[col].isin(allowed),'name']);z=d.loc[d[col].isin(allowed)];groups=z.groupby('name')[col].nunique();clash=set(groups[groups>1].index);bad|=clash; maps[col]=z.loc[~z.name.isin(bad)].drop_duplicates('name').set_index('name')[col];stats[col]={'documented_species':len(maps[col]),'conflicting_names':len(clash),'excluded_invalid_or_conflicting_names':len(bad)}
    x=pd.concat(maps,axis=1).dropna();invalid=(x.LifeCycle=='Annual')&(x.Woodiness=='Woody');stats['woody_annual_inconsistent']=int(invalid.sum());x=x.loc[~invalid];x['joint']=np.select([x.LifeCycle.eq('Annual')&x.Woodiness.eq('Non-Woody'),x.LifeCycle.eq('Perennial')&x.Woodiness.eq('Non-Woody'),x.LifeCycle.eq('Perennial')&x.Woodiness.eq('Woody')],CATS,default='invalid');assert not x.joint.eq('invalid').any()
    stats.update(rows_raw=257401,eligible_binomial_rows=len(d),unique_binomial_names=int(d.name.nunique()),joint_species=len(x),joint_categories=x.joint.value_counts().to_dict());maps['joint']=x.joint;return maps,stats

def coverage(root=ROOT):
    fl,geo,d,v,m,C,X,beta,paired=prep(root);maps,stats=load_life(root);out={'source':stats,'parent_islands':len(d),'parent_blocks':d.spatial_block.nunique(),'parent_species':len(v),'parent_beta':beta,'axes':{}}
    allcounts=np.asarray(m@C)
    for k,mp in maps.items():
        code=v.index.to_series().map(norm).map(mp);known=code.notna().to_numpy();c=np.asarray(m@(C*known[:,None]));mask=(c[:,:2].sum(1)>=5)&(c[:,2:].sum(1)>=5);pm=np.asarray(m[mask].sum(0)).ravel()>0;unique=pm&known;cells=C[unique].sum(0).astype(int);g=int(d.loc[mask,'spatial_block'].nunique());r={'known_parent_species':int(known.sum()),'matched_parent_cell_species':C[known].sum(0).astype(int).tolist(),'matched_parent_occurrences':int(c.sum()),'parent_occurrences':int(allcounts.sum()),'median_carrier_coverage':float(np.median(c.sum(1)/allcounts.sum(1))),'eligible_islands':int(mask.sum()),'eligible_blocks':g,'eligible_distinct_species':int(unique.sum()),'eligible_cell_species':cells.tolist(),'eligible_category_species':code.iloc[np.flatnonzero(unique)].value_counts().to_dict(),'gate':bool(mask.sum()>=50 and g>=10 and unique.sum()>=100 and min(cells)>=10)};out['axes'][k]=r
    return out
if __name__=='__main__':
    result=coverage();(ROOT/'coverage.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2))
