"""Replay source-dependence x observed loss from anonymized FWL aggregates."""
import json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
def holm(x):
    a=np.asarray(x,float);idx=np.argsort(a);r=np.empty(len(a));r[idx]=np.minimum(1,np.maximum.accumulate(a[idx]*(len(a)-np.arange(len(a)))));return r
def main():
    data=json.loads(Path('h4_dependence_aggregate.json').read_text())
    results=[];changes=[];fit=[]
    for d in data.values():
        meta={k:d[k] for k in ['tag','proxy','cut','trait','guild','n','north','tropical','blocks']}
        df=d['blocks']-1;crit=t.ppf(.975,df);bs=[];vs=[]
        def stats(b,se):return dict(beta=b,se=se,lo=b-crit*se,hi=b+crit*se,p=2*t.sf(abs(b)/se,df) if se else np.nan)
        for j,m in enumerate(d['models']):
            H=np.linalg.inv(np.array(m['A']));b=H@np.array(m['B']);v=H@np.array(m['V'])@H.T
            bs.append(b[0]);vs.append(v[0,0])
            for i,k in enumerate(m['names']):
                results.append(dict(**meta,model=j,term=k,**stats(b[i],np.sqrt(max(0,v[i,i])))))
            fit.append(dict(**meta,model=j,r2=m['r2'],condition=m['condition'],cv_n=m['cv_n'],cv_rmse=np.sqrt(m['cv_sse']/m['cv_n']) if m['cv_n'] else np.nan))
        for c,(i,j) in zip(d['cross'],[(0,1),(0,2),(1,2)]):
            changes.append(dict(**meta,from_model=i,to_model=j,base=bs[i],adjusted=bs[j],**stats(bs[j]-bs[i],np.sqrt(max(0,vs[i]+vs[j]-2*c)))))
    r=pd.DataFrame(results)
    r['p_holm']=np.nan
    ix=r.term.str.startswith('interaction_')
    r['family']=np.select([r.guild.eq('joint'),r.guild.eq('pooled')],['joint','pooled'],'single')
    for _,x in r[ix].groupby(['tag','proxy','cut','family']):
        valid=x.p.notna();r.loc[x[valid].index,'p_holm']=holm(x.loc[valid,'p'])
    for name,rows in [('results',r),('changes',pd.DataFrame(changes)),('fit',pd.DataFrame(fit))]:
        rows.to_csv('h4_dependence_'+name+'.csv',index=False)
    print(r[ix & r.tag.eq('all_six') & r.proxy.eq('share') & r.cut.eq(30)][['trait','guild','term','n','beta','lo','hi','p','p_holm']].round(4).to_string(index=False))
if __name__=='__main__':main()
