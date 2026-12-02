"""Anonymous ordered status-frame accounting; shared regional bootstrap."""
import hashlib
import numpy as np
import pandas as pd
TERMS=('exact','radius1','neighbor_increment','shapley_colour','shapley_form','shapley_symmetry')
BINS=('species','genera')
KINDS=('rare','common','rare_minus_common')
FRAMES=('B','E','G','N','E_minus_B','G_minus_E','N_minus_G','N_minus_B')
REGIONS=('northern_midlatitude','tropical','southern_extratropical','northern_high_latitude')
STRATA=('new','old30','resolved50','resolved75')
COLS=[f'{b}_{k}_{fr}_{t}' for b in BINS for k in KINDS for fr in FRAMES for t in TERMS]
def seed(*keys):return int.from_bytes(hashlib.sha256('|'.join(map(str,(20261209,*keys))).encode()).digest()[:8],'big')
def support(q):return dict(islands=int(len(q)),blocks=int(q.block.nunique()),sources=int(q.source.nunique()))
def enough(q):return all(support(q)[k]>=v for k,v in (('islands',30),('blocks',10),('sources',10)))
def select(q,stratum):
    if stratum=='old30':return q[q.n_carriers>=30]
    if stratum=='resolved50':return q[q.resolved_fraction>=.5]
    if stratum=='resolved75':return q[q.resolved_fraction>=.75]
    return q

def make_row(meta,score_by_frame,donor):
    row=dict(meta)
    for b in BINS:
        for k in ('rare','common'):
            for t in TERMS:
                vals={fr:score_by_frame[fr][(b,k)][t]-donor[(b,k)][t] for fr in ('B','E','G','N')}
                vals.update(E_minus_B=vals['E']-vals['B'],G_minus_E=vals['G']-vals['E'],N_minus_G=vals['N']-vals['G'],N_minus_B=vals['N']-vals['B'])
                assert abs(vals['N_minus_B']-sum(vals[x] for x in ('E_minus_B','G_minus_E','N_minus_G')))<1e-12
                for fr,v in vals.items():row[f'{b}_{k}_{fr}_{t}']=v
        for t in TERMS:
            for fr in FRAMES:row[f'{b}_rare_minus_common_{fr}_{t}']=row[f'{b}_rare_{fr}_{t}']-row[f'{b}_common_{fr}_{t}']
    return row

def group_stats(q,grp,label):
    x=q.groupby(grp,sort=True)[COLS].mean().to_numpy(float)
    assert np.isfinite(x).all()
    w=np.random.default_rng(seed(*label,grp)).multinomial(len(x),np.full(len(x),1/len(x)),size=1999)
    ci=np.quantile(w@x/len(x),[.025,.975],axis=0);means=x.mean(axis=0)
    return {c:dict(estimate=float(means[i]),interval=ci[:,i].tolist()) for i,c in enumerate(COLS)}

def regional(q,grp,label):
    a=q[q.region=='tropical'];b=q[q.region=='northern_midlatitude']
    d=dict(tropical_support=support(a),north_support=support(b),estimable=enough(a) and enough(b))
    if not d['estimable']:return d
    ga=a.groupby(grp,sort=True)[COLS].mean();gb=b.groupby(grp,sort=True)[COLS].mean();ids=ga.index.union(gb.index)
    x=ga.reindex(ids).to_numpy(float);y=gb.reindex(ids).to_numpy(float);xa=np.isfinite(x[:,0]);ya=np.isfinite(y[:,0]);assert np.isfinite(x[xa]).all() and np.isfinite(y[ya]).all()
    w=np.random.default_rng(seed(*label,grp,'regional')).multinomial(len(ids),np.full(len(ids),1/len(ids)),size=1999)
    na=w@xa.astype(float);nb=w@ya.astype(float);ok=(na>0)&(nb>0);assert ok.sum()>=1980
    boot=(w[ok]@np.nan_to_num(x))/na[ok,None]-(w[ok]@np.nan_to_num(y))/nb[ok,None]
    ci=np.quantile(boot,[.025,.975],axis=0);m=ga.mean().to_numpy()-gb.mean().to_numpy()
    d.update(overlap_clusters=int((xa&ya).sum()),valid_draws=int(ok.sum()),estimates={c:dict(estimate=float(m[i]),interval=ci[:,i].tolist()) for i,c in enumerate(COLS)})
    return d

def summarize(rows,checks):
    data=pd.DataFrame(rows);data['source']=data.source.astype(int)
    assert not data.duplicated(['key','n']).any()
    panels=[];regional_panels=[]
    for n in (10,15):
        for stratum in STRATA:
            q=select(data[data.n==n],stratum)
            for region in REGIONS:
                t=q[q.region==region];p=dict(n=n,stratum=stratum,region=region,support=support(t),estimable=enough(t))
                if p['estimable']:p['composition_medians']={x:float(t[x].median()) for x in ('resolved_fraction','native_fraction_of_E_genera','native_fraction_of_E_species')}
                if p['estimable']:p['estimates']={g:group_stats(t,g,(n,stratum,region)) for g in ('block','source')}
                panels.append(p)
            regional_panels.append(dict(n=n,stratum=stratum,contrasts={g:regional(q,g,(n,stratum)) for g in ('block','source')}))
    return dict(status='post_result_native_status_frame_not_primary',primary_gate_unchanged=True,baseline_checks=checks,seed=20261209,bootstrap_draws=1999,minimum_support=[30,10,10],unknown_not_assumed_native=True,ordered_frame_not_causal=True,panels=panels,regional=regional_panels)
