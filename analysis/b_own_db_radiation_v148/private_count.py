"""Direct island-level documented endemic counts before coordinate linkage.
Author-controlled input only; aggregate coefficients and support only."""
import argparse,hashlib,json,pathlib,zipfile
import numpy as np,pandas as pd
import private_joint as joint
b=joint.b
def main(a):
    assert hashlib.sha256(pathlib.Path(a.status).read_bytes()).hexdigest()==joint.STATUS_SHA
    with zipfile.ZipFile(a.traits) as z:
        f=next(p for p in z.namelist() if p.endswith('acquisition_status_by_species.csv.gz'))
        el=pd.read_csv(z.open(f),compression='gzip',low_memory=False)
    elig=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    s,known,tab=joint.labels(a.status,elig)
    g=joint.n.contexts(a.geo,a.raster,a.effort)
    tab=tab.merge(g,on='island_id',validate='many_to_one')
    tab['endemic_full']=np.log1p(tab.endemic_n)
    tab['native_full']=np.log1p(tab.known_n)
    tab['endemic_fraction']=tab.endemic_n/tab.known_n
    tab['status_coverage']=tab.known_n/tab.all_n
    focal=['area','inner_gap','outer_gap','bombus','within_relief','within_fragment','within_climate']
    b.FOCAL=focal[-3:]
    xs=focal+b.PC+['abs_lat','effort','status_coverage']
    out={'scope':'Own frozen documented native/endemic status, direct island x genus; labels not speciation rates. No coordinates used here; genus fixed effects, clustered uncertainty. Unknown status not recoded.','eligible_rows':len(s),'known_rows':len(known),'documented_endemic_rows':int(known.is_endemic.sum()),'panels':[]}
    for min_known in [1,3]:
        for name,d in [('global',tab),('remote_300km',tab[tab.distance_to_continent_km.ge(300)])]:
            d=d[d.known_n.ge(min_known)]
            q=dict(scope=name,min_known=min_known,island_genus_rows=len(d),islands=int(d.island_id.nunique()),genera=int(d.genus.nunique()),coverage_median=float(d.status_coverage.median()),tests={'counts':b.fit(d,['endemic_full','native_full'],xs),'fraction_given_native_richness':b.fit(d,['endemic_fraction'],xs+['native_full'])})
            out['panels'].append(q)
            print(name,min_known,'support',len(d),'fit',q['tests']['counts']['n'],flush=True)
    pathlib.Path(a.output).write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else (_ for _ in ()).throw(TypeError(type(v).__name__))))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
