"""Empirical calibration for a secondary, explicitly transferred macro proxy."""
import pandas as pd,numpy as np
from h4eff_prepare import prep,G
EX=G+['other_or_unresolved']
def calibration(p):
    # Within-context relative contribution per reported taxon. Never pool raw counts across methods.
    keys=['studyID','study.year','lat','lon','plant','effectiveness.metric','visit.metric']
    rec=[]
    for mode,sel in [('strict',p.valid&p.frequency&p.pollen&p.native&p.noncrop),('native_pollen',p.valid&p.frequency&p.pollen&p.native),('native_any_endpoint',p.valid&p.frequency&p.native),('all_frequency',p.valid&p.frequency)]:
        for k,h in p[sel].groupby(keys,dropna=False):
            h=h.groupby(['pollinator.taxon','guild'],as_index=False)[['v','e']].mean()
            if len(h)<2 or h.v.sum()<=0 or (h.v*h.e).sum()<=0:continue
            h['pi']=h.v*h.e
            h[['v','pi']]=h[['v','pi']]/h[['v','pi']].sum(axis=0)*len(h)
            # Average within guild within context, no multiplication by number of records.
            h=h.groupby('guild')[['v','pi']].mean().reset_index()
            h['mode']=mode;h['plant']=k[4];h['study']=k[0].rsplit('_',1)[0] if k[0].rsplit('_',1)[-1].isdigit() else k[0];rec.append(h)
    z=pd.concat(rec,ignore_index=True)
    zs=z.groupby(['mode','study','guild'])[['v','pi']].mean().reset_index()
    tab=zs.groupby(['mode','guild']).agg(v=('v','mean'),pi=('pi','mean'),studies=('study','nunique')).reset_index()
    return tab
if __name__=='__main__':
 p,_,_=prep('h4eff_public/PageNicholson2021_SVE-visit-regression_data.csv')
 t=calibration(p);t.to_csv('h4eff_calibration.csv',index=False);print(t.round(3).to_string(index=False))
