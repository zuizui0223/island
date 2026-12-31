"""Replay joint model from anonymous crossproducts; estimability failures retained, not hidden."""
import csv,os
from pathlib import Path
import numpy as np
from scipy.stats import t,f
rows=[];cvrows=[]
for prefix in ['expanded','smooth']:
    support=list(csv.DictReader(open(prefix+'_interaction_support.csv')))
    gate={r['tag']:r for r in csv.DictReader(open(prefix+'_support.csv'))}
    assert all(int(r['target_islands'])==276 for r in gate.values())
    assert int(gate['confirmed_hawkmoth_fruit']['assessed_islands'])==21
    print(prefix,'scope:',len(support),'model comparisons; full 276 target, observed-score subsets only')
    for r in support:
        tag=r['tag'];df=int(r['blocks'])-1;n=int(r['islands']);z=np.load(prefix+'_mod_'+tag+'.npz')
        a=z['fit'];c=z['cv'];p=z['p'];sizes=z['blocksizes'];m=int(z['valid_draws']);bad=int(z['invalid_draws'])
        assert m+bad==500 and m>=2 and m==int(r['valid_draws']) and bad==int(r['invalid_draws'])
        assert a.shape==(m,10) and c.shape==(df+1,4) and sizes.sum()==n and p.shape==(5,)
        assert n==int(gate[tag.split('_20_',1)[1].rsplit('_det',1)[0]]['assessed_islands'])
        assert np.isfinite(a).all() and np.isfinite(c).all() and (c>=0).all()
        G=np.zeros((m,2,2));G[:,0,0]=a[:,0];G[:,0,1]=G[:,1,0]=a[:,1];G[:,1,1]=a[:,2]
        assert np.linalg.eigvalsh(G).min()>0
        b=np.linalg.solve(G,a[:,3:5,None])[:,:,0]
        V=np.zeros_like(G);V[:,0,0]=a[:,7];V[:,0,1]=V[:,1,0]=a[:,8];V[:,1,1]=a[:,9]
        assert np.linalg.eigvalsh(V).min()>-1e-7
        effects=np.column_stack([a[:,3]/a[:,0],a[:,4]/a[:,2],b,b[:,0]-b[:,1]])
        variances=np.column_stack([a[:,5:7],V[:,0,0],V[:,1,1],V[:,0,0]+V[:,1,1]-2*V[:,0,1]])
        assert variances.min()>-1e-7
        means=effects.mean(0);se=np.sqrt(np.maximum(0,variances.mean(0)+(1+1/m)*effects.var(0,ddof=1)))
        crit=t.ppf(.975,df)
        status='all_draws_estimable' if bad==0 else 'conditional_diagnostic_only'
        for j,label in enumerate(['loss_interaction_only','zero_interaction_only','loss_interaction_joint','zero_interaction_joint','joint_interaction_difference']):
            rows.append([prefix,tag,n,m,bad,status,label,means[j],means[j]-crit*se[j],means[j]+crit*se[j],2*t.sf(abs(means[j]/se[j]),df),p[j]])
        v=V.mean(0)+(1+1/m)*np.cov(b.T)
        jointp=f.sf((b.mean(0)@np.linalg.solve(v,b.mean(0)))/2,2,df)
        rmse=np.sqrt(c.sum(0)/n)
        cvrows.append([prefix,tag,n,m,bad,status,*rmse,rmse[1]-rmse[2],np.sum(c[:,1]<c[:,2]),jointp])
        msg=f'{prefix} {tag}: N={n}, valid={m}/500; loss={means[2]:+.3f}, zero={means[3]:+.3f}, contrast={means[4]:+.3f}, p={2*t.sf(abs(means[4]/se[4]),df):.3g}; {status}'
        print(msg)
        if 'GITHUB_STEP_SUMMARY' in os.environ:
            with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as fp:print('- '+msg,file=fp)
for path,header,data in [('expanded_replay_results.csv',['threshold_model','tag','islands','valid_draws','invalid_draws','status','contrast','effect','lo','hi','p','plant_p'],rows),('expanded_replay_cv.csv',['threshold_model','tag','islands','valid_draws','invalid_draws','status','additive_rmse','loss_interaction_rmse','zero_interaction_rmse','joint_interaction_rmse','loss_minus_zero_rmse','blocks_loss_better','joint_p'],cvrows)]:
    with open(path,'w') as fp:
        w=csv.writer(fp);w.writerow(header);w.writerows(data)
