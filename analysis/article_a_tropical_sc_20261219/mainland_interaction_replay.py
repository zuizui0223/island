"""Refit paired source dependence interactions from anonymous FWL crossproducts and pool uncertainty."""
import csv, os
from pathlib import Path
import numpy as np
from scipy.stats import t,f

def main():
    rows=[];cvrows=[]
    for r in csv.DictReader(open('mainland_interaction_support.csv')):
        tag=r['tag']; df=int(r['blocks'])-1; n=int(r['islands'])
        assert n==276 and df==33
        z=np.load('mod_'+tag+'.npz')
        a=z['fit']; c=z['cv']; p=z['p']; sizes=z['blocksizes']
        assert a.shape==(500,10) and c.shape==(34,4) and sizes.sum()==n and p.shape==(5,)
        assert np.isfinite(a).all() and np.isfinite(c).all() and (c>=0).all()
        G=np.zeros((500,2,2));G[:,0,0]=a[:,0];G[:,0,1]=G[:,1,0]=a[:,1];G[:,1,1]=a[:,2]
        assert np.linalg.eigvalsh(G).min()>0
        b=np.linalg.solve(G,a[:,3:5,None])[:,:,0]
        V=np.zeros_like(G);V[:,0,0]=a[:,7];V[:,0,1]=V[:,1,0]=a[:,8];V[:,1,1]=a[:,9]
        assert np.linalg.eigvalsh(V).min()>-1e-8
        effects=np.column_stack([a[:,3]/a[:,0],a[:,4]/a[:,2],b,b[:,0]-b[:,1]])
        variances=np.column_stack([a[:,5:7],V[:,0,0],V[:,1,1],V[:,0,0]+V[:,1,1]-2*V[:,0,1]])
        assert variances.min()>-1e-8
        means=effects.mean(0)
        se=np.sqrt(variances.mean(0)+1.002*effects.var(0,ddof=1))
        crit=t.ppf(.975,df)
        for j,label in enumerate(['loss_interaction_only','zero_interaction_only','loss_interaction_joint','zero_interaction_joint','joint_interaction_difference']):
            rows.append([tag,label,means[j],means[j]-crit*se[j],means[j]+crit*se[j],2*t.sf(abs(means[j]/se[j]),df),p[j]])
        v=V.mean(0)+1.002*np.cov(b.T)
        jointp=f.sf((b.mean(0)@np.linalg.solve(v,b.mean(0)))/2,2,df)
        rmse=np.sqrt(c.sum(0)/n)
        # Paired spatial fold comparison of predictive loss, descriptive, not iid p-values.
        cvrows.append([tag,*rmse,rmse[1]-rmse[2],np.sum(c[:,1]<c[:,2]),jointp])
        if tag in ['classes_20_network20_det0','numeric_20_network20_det0','classes_20_network10_relaxed_det0']:
            line=f'{tag}: joint loss {means[2]:+.3f}, joint zero {means[3]:+.3f}, difference {means[4]:+.3f}; CV RMSE {rmse.round(4)}'
            print(line)
            if 'GITHUB_STEP_SUMMARY' in os.environ:
                with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as fp: print('- '+line,file=fp)
    assert len(rows)==110
    for path,header,data in [('mainland_interaction_results.csv',['tag','contrast','effect','lo','hi','p','plant_p'],rows),('mainland_interaction_cv.csv',['tag','additive_rmse','loss_interaction_rmse','zero_interaction_rmse','joint_interaction_rmse','loss_minus_zero_rmse','blocks_loss_better','joint_p'],cvrows)]:
        with open(path,'w') as fp:
            w=csv.writer(fp);w.writerow(header);w.writerows(data)
if __name__=='__main__':main()
