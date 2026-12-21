"""Replay exact focal coefficients and paired contrasts from anonymous Schur aggregates."""
import json,sys,numpy as np,pandas as pd
from pathlib import Path
from scipy.stats import t
def compress(data):
    for d in data.values():
        transforms=[]
        for j,m in enumerate(d['models']):
            A=np.array(m['A']);B=np.array(m['B']);V=np.array(m['V'])
            bh=np.linalg.solve(A,B);SSE=d['YTY']-B@bh;SST=d['YTY']-B[0]**2/d['n']
            m['r2']=float(1-SSE/SST);m['adjusted_r2']=float(1-(SSE/(d['n']-len(B)))/(SST/(d['n']-1)))
            idx=[k for k,n in enumerate(m['names']) if n in ['isolation_x_tropical','visitation','increment','importance']]
            oth=[k for k in range(len(B)) if k not in idx]
            M=np.zeros((len(idx),len(B)));M[:,idx]=np.eye(len(idx));M[:,oth]=-A[np.ix_(idx,oth)]@np.linalg.inv(A[np.ix_(oth,oth)])
            transforms.append(M);Ar=M@A@M.T;Br=M@B
            assert np.allclose(np.linalg.solve(Ar,Br),bh[idx],atol=1e-7)
            m.update(names=[m['names'][i] for i in idx],A=Ar.tolist(),B=Br.tolist(),V=(M@V@M.T).tolist())
        for c in d['cross']:
            c['C']=(transforms[c['a']]@np.array(c['C'])@transforms[c['b']].T).tolist()
    return data
if __name__=='__main__':
    p=Path('h4eff_calibrated_aggregate.json')
    if '--compress' in sys.argv:
        d=compress(json.loads(p.read_text()));Path('h4eff_replay_input.json').write_text(json.dumps(d,separators=(',',':')))
    d=json.loads(Path('h4eff_replay_input.json').read_text());results=[];changes=[];fit=[]
    for tag,x in d.items():
        meta={k:x[k] for k in ['mode','trait','cut','min_per_state','compact','n','north','tropical','blocks']}
        df=x['blocks']-1;crit=t.ppf(.975,df);bs=[];vs=[];hs=[]
        def stat(b,s):return dict(beta=b,se=s,lo=b-crit*s,hi=b+crit*s,p=2*t.sf(abs(b)/s,df) if s>0 else np.nan)
        for j,m in enumerate(x['models']):
            H=np.linalg.inv(np.array(m['A']));b=H@np.array(m['B']);V=H@np.array(m['V'])@H.T
            hs.append(H);bs.append(b);vs.append(V)
            for i,k in enumerate(m['names']):results.append(dict(**meta,model=j,term=k,**stat(b[i],np.sqrt(max(0,V[i,i])))))
            fit.append(dict(**meta,model=j,cv_n=m['cv_n'],rmse=np.sqrt(m['cv_sse']/m['cv_n']) if m['cv_n'] else np.nan,r2=m['r2'],adjusted_r2=m['adjusted_r2']))
        for c in x['cross']:
            i,j=c['a'],c['b'];C=hs[i]@np.array(c['C'])@hs[j].T
            changes.append(dict(**meta,from_model=i,to_model=j,base=bs[i][0],adjusted=bs[j][0],**stat(bs[j][0]-bs[i][0],np.sqrt(max(0,vs[i][0,0]+vs[j][0,0]-2*C[0,0])))))
    for name,r in [('results',results),('changes',changes),('fit',fit)]:pd.DataFrame(r).to_csv('h4eff_'+name+'.csv',index=False)
