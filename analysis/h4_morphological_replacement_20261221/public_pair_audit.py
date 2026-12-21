"""Public-only audit of simultaneous observed pollen deposition and morphology."""
import argparse,json
from pathlib import Path
import pandas as pd
from morphology_inputs import parse
import sys
sys.path.insert(0,str(Path(__file__).parent.parent/'h4_crossguild_replacement_20261221'))
from h4eff_prepare import prep
a=argparse.ArgumentParser();a.add_argument('--morph',required=True);a.add_argument('--page',required=True);a=a.parse_args()
p,v,_=parse(a.morph);q,_,_=prep(a.page)
q=q[q.valid&q.frequency&q.pollen&q.native&q.noncrop].copy();q['visitor']=q['pollinator.taxon'].str.lower()
q=q.merge(p[['tube','sym']],left_on='plant',right_index=True,how='left').merge(v,left_on='visitor',right_index=True,how='left')
q['has']=q.tube.notna()&q.sym.notna()&q.mouth.notna()&(q.itd.notna()|q.body.notna());q['reach']=q.mouth>=q.tube
keys=['studyID','study.year','lat','lon','plant','effectiveness.metric','visit.metric']
x=q[q.has].groupby(keys,dropna=False).agg(n=('visitor','nunique'),g=('guild','nunique'),reach=('reach','nunique')).reset_index()
print(json.dumps(dict(strict_rows=len(q),plants=q.plant.nunique(),tube_rows=int(q.tube.notna().sum()),mouth_rows=int(q.mouth.notna().sum()),complete_rows=int(q.has.sum()),complete_plants=q[q.has].plant.nunique(),complete_tropical_rows=len(q[q.has&q.lat.abs().le(23.5)]),multiple_visitors=int((x.n>=2).sum()),reach_contrast=int(((x.n>=2)&(x.reach>=2)).sum()),multiple_guilds=int(((x.n>=2)&(x.g>=2)).sum())),indent=2))
