"""Convert full private moments to FWL target sufficient statistics."""
import argparse,json
from pathlib import Path
import numpy as np
TARGET={'isolation_x_tropical','mean_loss','selective_loss','selective_x_tropical'}
def reduce(data):
    out={}
    for key,d in data.items():
        Ms=[];Fs=[]
        for m in d['models']:
            A=np.array(m['A']);B=np.array(m['B']);V=np.array(m['V'])
            k=[i for i,x in enumerate(m['names']) if x in TARGET]
            c=[i for i in range(len(B)) if i not in k]
            Z=np.linalg.solve(A[np.ix_(c,c)],A[np.ix_(c,k)]).T
            F=np.zeros((len(k),len(B)));F[:,k]=np.eye(len(k));F[:,c]=-Z;Fs.append(F)
            sst=d['YTY']-B[0]**2/d['n']
            ry=d['YTY']-B[c]@np.linalg.solve(A[np.ix_(c,c)],B[c])
            Ms.append(dict(names=[m['names'][i] for i in k],A=(F@A@F.T).tolist(),B=(F@B).tolist(),V=(F@V@F.T).tolist(),resid_YTY=float(ry),sst=float(sst),condition=m['condition'],cv_sse=m['cv_sse'],cv_n=m['cv_n']))
        out[key]=dict(n=d['n'],north=d['north'],tropical=d['tropical'],blocks=d['blocks'],models=Ms,cross=[dict(a=c['a'],b=c['b'],C=(Fs[c['a']]@np.array(c['C'])@Fs[c['b']].T).tolist()) for c in d['cross']],cv_fold_sse=d['cv_fold_sse'],cv_fold_n=d['cv_fold_n'])
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    a.output.write_text(json.dumps(reduce(json.loads(a.input.read_text())),separators=(',',':')))
