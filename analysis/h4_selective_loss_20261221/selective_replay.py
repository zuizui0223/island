"""Replay anonymous nested-model moments with paired covariance and blocked CV."""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
def replay(data):
    rows=[];changes=[];pred=[]
    for key,d in data.items():
        n=d['n'];df=d['blocks']-1;crit=t.ppf(.975,df);bs=[];hs=[];vs=[]
        for i,m in enumerate(d['models']):
            A=np.array(m['A']);B=np.array(m['B']);H=np.linalg.inv(A);b=H@B;V=H@np.array(m['V'])@H.T
            bs.append(b);hs.append(H);vs.append(V)
            for k,name in enumerate(m['names']):
                se=np.sqrt(max(V[k,k],0));beta=b[k]
                rows.append(dict(key=key,model=i,term=name,n=n,north=d['north'],tropical=d['tropical'],blocks=d['blocks'],beta=beta,se=se,lo=beta-crit*se,hi=beta+crit*se,p=2*t.sf(abs(beta)/se,df) if se else np.nan))
            sse=m['resid_YTY']-B@b;sst=m['sst']
            pred.append(dict(key=key,model=i,n=n,r2=1-sse/sst,condition=m['condition'],cv_n=m['cv_n'],cv_rmse=np.sqrt(m['cv_sse']/m['cv_n']) if m['cv_n'] else np.nan))
        for c in d['cross']:
            i,j=c['a'],c['b'];ki=d['models'][i]['names'].index('isolation_x_tropical');kj=d['models'][j]['names'].index('isolation_x_tropical')
            C=hs[i]@np.array(c['C'])@hs[j].T
            change=bs[j][kj]-bs[i][ki];se=np.sqrt(max(vs[i][ki,ki]+vs[j][kj,kj]-2*C[ki,kj],0))
            changes.append(dict(key=key,from_model=i,to_model=j,n=n,change=change,lo=change-crit*se,hi=change+crit*se,p=2*t.sf(abs(change)/se,df) if se else np.nan))
        # Paired CV comparison: summary only, no fold identifiers/coordinates.
        if d['cv_fold_n']:
            a,b=map(np.array,[d['cv_fold_sse'][1],d['cv_fold_sse'][3]])
            nn=np.array(d['cv_fold_n'])
            assert np.all(nn>0) and len(nn)==len(a)==len(b)
            pred[-2]['cv_selective_win_blocks']=int((b<a).sum());pred[-2]['cv_blocks']=len(nn)
            pred[-2]['cv_delta_rmse']=float(np.sqrt(b.sum()/nn.sum())-np.sqrt(a.sum()/nn.sum()))
    return pd.DataFrame(rows),pd.DataFrame(changes),pd.DataFrame(pred)
def main():
    p=argparse.ArgumentParser();p.add_argument('aggregate',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
    a.out.mkdir(exist_ok=True,parents=True);data=json.loads(a.aggregate.read_text())
    if not data: raise ValueError('empty input')
    x,y,z=replay(data)
    for n,v in [('coefficients',x),('paired_changes',y),('prediction',z)]:v.to_csv(a.out/(n+'.csv'),index=False)
    main=x[x.key.str.match('all_taxon_.*_30')&x.model.eq(3)&x.term.isin(['mean_loss','selective_loss','isolation_x_tropical'])]
    print(main.round(4).to_string(index=False))
    print(y[y.key.str.match('all_taxon_.*_30')&y.from_model.eq(1)&y.to_model.eq(3)].round(4).to_string(index=False))
    print(z[z.key.str.match('all_taxon_.*_30')].round(4).to_string(index=False))
if __name__=='__main__':main()
