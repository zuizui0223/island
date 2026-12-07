"""Mainland recorded candidate pools, not ancestral ranges or migration probabilities."""
import argparse,json,math,zipfile
from pathlib import Path
import geopandas as gpd
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.spatial import cKDTree
from shapely import make_valid
from shapely.geometry import Point,Polygon,MultiPolygon
from shapely.ops import unary_union
from hawkmoth_global_gbif_collect import polygons,collect,summary,dump,SCOPE,OBS
from hawkmoth_historical_doi_support import acquire,normalize,DOI
from hawkmoth_historical_doi_gradient import ARCHIVE,DIST,COV,EXPECTED,design,fit,holm2
from hawkmoth_historical_doi_direct_contrast import prepare,paired_poisson,interval
from chapter1_flower_axis_decoupling import LOCK,digest

SEEDS={"africa":(20,0),"eurasia":(80,50),"north_america":(-100,40),"south_america":(-60,-15),"australia":(135,-25),"antarctica":(0,-80)}
R=6371.0088
RADII=(500,1000)
MIN_GROUP=5
MIN_RECORDS=50

def xyz(lon,lat):
    x=np.deg2rad(np.asarray(lon));y=np.deg2rad(np.asarray(lat))
    return np.column_stack([np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)])
def chord(km):return 2*np.sin(km/(2*R))
def distance(c):return 2*R*np.arcsin(np.minimum(1,np.asarray(c)/2))
def parts(g):
    if isinstance(g,Polygon):yield g
    elif hasattr(g,"geoms"):
        for h in g.geoms:yield from parts(h)
def continents(work):
    # Identical continental seed/sibling definition to the geography correction.
    with zipfile.ZipFile(work/"gshhg.zip") as z:
        for n in z.namelist():
            if Path(n).name.startswith("GSHHS_h_L5."):
                (work/Path(n).name).write_bytes(z.read(n))
    land=gpd.read_file(work/"GSHHS_h_L1.shp").to_crs(4326)
    ice=gpd.read_file(work/"GSHHS_h_L5.shp").to_crs(4326)
    rows=[]
    for name,(lon,lat) in SEEDS.items():
        x=ice if name=="antarctica" else land
        h=x[x.geometry.covers(Point(lon,lat))]
        if h.empty or h.sibling_id.nunique()!=1:raise ValueError("ambiguous continent seed: "+name)
        sib=h.sibling_id.iloc[0];g=make_valid(unary_union(x[x.sibling_id.eq(sib)].geometry))
        rows.append((name,int(sib),g))
    return gpd.GeoDataFrame(rows,columns=["continent","sibling_id","geometry"],geometry="geometry",crs=4326)
def anchor_points(islands,coast,ids):
    # Nearest archived exterior vertex to representative point, spherical chord.
    # This is a source-window anchor, not the official minimum coast distance.
    v=[];labels=[]
    for r in coast.itertuples():
        for p in parts(r.geometry):
            a=np.asarray(p.exterior.coords)[:,:2]
            # Dateline closure vertices exist on split geometries; keep only actual
            # vertices, not interpolated artificial closure edges.
            v.append(a);labels.extend([r.continent]*len(a))
    V=np.concatenate(v);labs=np.asarray(labels);tree=cKDTree(xyz(V[:,0],V[:,1]))
    sub=islands[islands.island_id.isin(ids)].sort_values("island_id")
    p=sub.geometry.representative_point()
    c,j=tree.query(xyz(p.x,p.y))
    return pd.DataFrame({"island_id":sub.island_id.to_numpy(),"continent":labs[j],"anchor_lon":V[j,0],"anchor_lat":V[j,1],"anchor_distance_km":distance(c)})
def mainland_records(normalized,islands,coast,traits):
    # Mirror the previously verified positive-record screening and global GBIF-ID
    # deduplication before subsetting the measured taxa.
    cols=["gbifid","specieskey","decimallatitude","decimallongitude","coordinateuncertaintyinmeters","basisofrecord","year","occurrencestatus"]
    seen=set();rows=[];flow={"eligible_unique_rows":0,"eligible_precision_rows":0,"measured_precision_rows":0,"measured_nonisland_rows":0,"measured_unique_mainland_rows":0}
    with zipfile.ZipFile(normalized) as z:
        with z.open("occurrence.csv") as f:
            for q in pd.read_csv(f,sep="\t",usecols=cols,dtype=str,chunksize=100000,low_memory=False):
                for k in ["specieskey","decimallatitude","decimallongitude","coordinateuncertaintyinmeters","year"]:q[k]=pd.to_numeric(q[k],errors="coerce")
                q=q[q.occurrencestatus.str.upper().eq("PRESENT")&q.basisofrecord.str.upper().isin(OBS)&q.year.between(2010,2025)&q.specieskey.notna()&q.decimallatitude.between(-90,90)&q.decimallongitude.between(-180,180)&q.gbifid.notna()]
                q=q[~(q.decimallatitude.eq(0)&q.decimallongitude.eq(0))]
                q=q.drop_duplicates("gbifid");q=q[~q.gbifid.isin(seen)];seen.update(q.gbifid);flow["eligible_unique_rows"]+=len(q)
                q=q[q.coordinateuncertaintyinmeters.isna()|q.coordinateuncertaintyinmeters.between(0,1000)]
                flow["eligible_precision_rows"]+=len(q)
                q=q[q.specieskey.isin(traits)].copy();flow["measured_precision_rows"]+=len(q)
                if q.empty:continue
                pts=gpd.GeoDataFrame(q,geometry=gpd.points_from_xy(q.decimallongitude,q.decimallatitude),crs=4326)
                hit=gpd.sjoin(pts,islands[["island_id","geometry"]],how="inner",predicate="intersects")
                pts=pts[~pts.gbifid.isin(hit.gbifid)]
                flow["measured_nonisland_rows"]+=len(pts)
                j=gpd.sjoin(pts,coast[["continent","geometry"]],how="inner",predicate="within")
                j=j[~j.gbifid.duplicated(keep=False)]
                flow["measured_unique_mainland_rows"]+=len(j)
                rows.append(j[["specieskey","decimallatitude","decimallongitude","coordinateuncertaintyinmeters","continent"]].copy())
    if not rows:raise ValueError("no mainland measured records")
    return pd.concat(rows,ignore_index=True),flow
def pools(donor,anchors,keys,radius):
    ix={k:i for i,k in enumerate(keys)};P=np.zeros((len(anchors),len(keys)),dtype=bool);N=np.zeros(len(anchors),dtype=int)
    for name,a in anchors.groupby("continent"):
        q=donor[donor.continent.eq(name)]
        if q.empty:continue
        tree=cKDTree(xyz(q.decimallongitude,q.decimallatitude))
        lists=tree.query_ball_point(xyz(a.anchor_lon,a.anchor_lat),r=chord(radius))
        species=q.specieskey.to_numpy(int)
        for i,j in zip(a.index,lists):
            N[i]=len(j)
            P[i,[ix[k] for k in np.unique(species[j])]]=True
    return P,N
def paired_binomial(X,y,pool,blocks):
    n,k=X.shape;g=len(set(blocks))
    if n<=k or g<=k or np.linalg.matrix_rank(X)<k:return None
    b=[];infl=[]
    for j in range(2):
        if y[:,j].sum()==0 or y[:,j].sum()==pool[:,j].sum():return None
        r=sm.GLM(np.column_stack([y[:,j],pool[:,j]-y[:,j]]),X,family=sm.families.Binomial()).fit(maxiter=200,tol=1e-10)
        if not r.converged or not np.isfinite(r.params).all():return None
        p=np.asarray(r.fittedvalues);H=X.T@((pool[:,j]*p*(1-p))[:,None]*X)
        if np.linalg.matrix_rank(H)<k:return None
        res=y[:,j]-pool[:,j]*p
        if np.max(np.abs(X.T@res))>1e-5*(1+y[:,j].sum()):return None
        b.append(float(r.params[1]));infl.append((X@np.linalg.inv(H)[:,1])*res)
    U=np.array([[a[blocks==s].sum() for a in infl] for s in sorted(set(blocks))])
    V=U.T@U*g/(g-1)*(n-1)/(n-k);c=np.array([1.,-1.])
    out={"long":interval(b[0],np.sqrt(max(0,V[0,0])),g),"other":interval(b[1],np.sqrt(max(0,V[1,1])),g),"long_minus_other":interval(b[0]-b[1],np.sqrt(max(0,float(c@V@c))),g)}
    for r in out.values():
        r["odds_ratio_per_doubling"]=float(np.exp(r["beta"]*math.log(2)))
        r["odds_ratio_interval"]=[float(np.exp(x*math.log(2))) for x in r["interval"]] if r["interval"] else None
    return out
def q(v):return np.quantile(v,[0,.25,.5,.75,1]).tolist() if len(v) else None
def panel(d,raw,y,pool,mask,covs):
    ok=mask&d[[DIST,*covs,"spatial_block","analysis_regime"]].notna().all(axis=1).to_numpy()
    dd=d.loc[ok].reset_index(drop=True);yy=y[ok];pp=pool[ok];rr=raw[ok]
    excluded=[]
    for r in sorted(dd.analysis_regime.unique()):
        z=dd.analysis_regime.eq(r).to_numpy()
        if (yy[z].sum(0)==0).any() or (yy[z].sum(0)==pp[z].sum(0)).any():excluded.append(r)
    keep=~dd.analysis_regime.isin(excluded).to_numpy()
    dd=dd.loc[keep].reset_index(drop=True);yy=yy[keep];pp=pp[keep];rr=rr[keep]
    blocks=dd.spatial_block.to_numpy(str);n=len(dd);g=len(set(blocks))
    out={"n_before_region_exclusion":int(ok.sum()),"n":n,"blocks":g,"excluded_zero_or_full_regions":excluded,"regions":dd.analysis_regime.value_counts().to_dict(),"status":"insufficient_support"}
    if n<50 or g<10:return out
    X,names=design(dd,covs)
    Z=100*yy/pp;lin=fit(X,np.column_stack([Z,Z[:,0]-Z[:,1]]),blocks)
    b=paired_binomial(X,yy,pp,blocks)
    globalfit=paired_poisson(X,rr,blocks,np.array([38,113]))
    out.update(predictors=names,pool_group_quantiles=[q(pp[:,j]) for j in range(2)],mean_matched_fraction=Z.mean(0).tolist(),
      global_count_same_roster=globalfit,local_pool_binomial=b,status="partial_or_failed")
    if lin:
        res,_=lin
        for x in res:
            x["pp_per_doubling"]=x["beta"]*math.log(2)
            x["pp_interval"]=[v*math.log(2) for v in x["interval"]] if x["interval"] else None
        out["local_fraction_linear"]=dict(zip(["long","other","long_minus_other"],res))
    if b and lin:
        p=holm2([b["long_minus_other"]["p"],res[2]["p"]])
        b["long_minus_other"]["holm2"]=p[0];res[2]["holm2"]=p[1]
        out["status"]="fit"
    # Overlapping source windows also create dependence: cluster sensitivity
    # by 10-degree mainland-anchor bins, without asserting independence.
    db=dd.donor_block.to_numpy(str)
    if len(set(db))>=10:
        out["donor_cluster_blocks"]=len(set(db))
        out["donor_cluster_binomial"]=paired_binomial(X,yy,pp,db)
    else:out["donor_cluster_blocks"]=len(set(db))
    return out
def selftest():
    # Geometry distance and matrix definition checks.
    a=xyz([179.9,-179.9,0],[0,0,0]);assert 22<distance(np.linalg.norm(a[0]-a[1]))<23
    d=pd.DataFrame({"continent":["a","b","a"],"decimallongitude":[0,0,9],"decimallatitude":[0,0,0],"specieskey":[1,2,3]})
    p=pd.DataFrame({"continent":["a"],"anchor_lon":[0],"anchor_lat":[0]})
    P,N=pools(d,p,[1,2,3],500);assert P.tolist()==[[True,False,False]] and N.tolist()==[1]
    rng=np.random.default_rng(4);n=100;X=np.column_stack([np.ones(n),np.linspace(-1,1,n)])
    pp=np.tile([10,20],(n,1));pr=1/(1+np.exp(-np.column_stack([X[:,1],-X[:,1]])))
    y=rng.binomial(pp,pr);b=paired_binomial(X,y,pp,np.repeat(np.arange(20),5));assert b and b["long_minus_other"]["beta"]>0
    print("REGIONAL_POOL_SELF_TEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("preflight","geography","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:selftest();return
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    assert digest(a.geography)==LOCK["geography"]
    t=json.loads((a.preflight/"taxonomy.json").read_text());assert len(t["accepted_unique"])==162
    p,s=acquire(a.work);assert digest(p)==ARCHIVE
    n,traits,screen=normalize(p,a.work,t);assert len(traits)==151
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    islands,gr=polygons(geo,a.work);assert gr["exact_polygon_ids"]==8264
    acc,flow=collect(n,islands,traits);assert flow["exact_nominal_island_rows"]==49175
    coast=continents(a.work)
    anchors=anchor_points(islands,coast,set(acc["including_unknown"]))
    donor,df=mainland_records(n,islands,coast,traits)
    for k in ["eligible_unique_rows","eligible_precision_rows"]:assert df[k]==flow[k],(k,df[k],flow[k])
    report={"scope":"retrospective mainland recorded candidate-pool sensitivity, not native ranges or migration","doi":DOI,"source_sha256":ARCHIVE,"source_window":"representative-point nearest mainland exterior vertex, same continent, radius 500/1000 km","eligibility":{"min_records":MIN_RECORDS,"min_measured_species_each_group":MIN_GROUP},"mainland_flow":df,"anchor_distance_km_quantiles":q(anchors.anchor_distance_km),"scopes":{}}
    for scope in SCOPE:
        _,su=summary(acc[scope],geo,traits,scope);gg=su["global"]
        assert (gg["islands_with_positive_records"],gg["islands_ge5_measured"],gg["blocks_ge5_measured"])==EXPECTED[scope]
        d,M,raw,L,G,threshold=prepare(acc[scope],traits,geo)
        aa=d[["island_id"]].merge(anchors,on="island_id",validate="one_to_one",how="left")
        assert aa.continent.notna().all()
        d["donor_block"]=aa.continent+"_"+np.floor((aa.anchor_lon+180)/10).astype(str)+"_"+np.floor((aa.anchor_lat+90)/10).astype(str)
        dq=donor if scope=="including_unknown" else donor[donor.coordinateuncertaintyinmeters.notna()]
        out={"threshold_mm":threshold,"mainland_records":len(dq),"mainland_species":int(dq.specieskey.nunique()),"windows":{}}
        for rad in RADII:
            P,N=pools(dq,aa,sorted(traits),rad)
            pp=np.column_stack([P@L.astype(int),P@(~L).astype(int)])
            matched=(M.astype(bool)&P)
            y=np.column_stack([matched@L.astype(int),matched@(~L).astype(int)])
            assert (y<=pp).all() and (y<=raw).all()
            ok=(N>=MIN_RECORDS)&(pp.min(1)>=MIN_GROUP)
            d["log_donor_records"]=np.log1p(N)
            w={"eligible":int(ok.sum()),"eligible_by_region":d.loc[ok,"analysis_regime"].value_counts().to_dict(),"donor_records_quantiles":q(N),"pool_long_quantiles":q(pp[:,0]),"pool_other_quantiles":q(pp[:,1]),"eligible_measured_incidences":int(raw[ok].sum()),"eligible_matched_incidences":int(y[ok].sum()),"outside_candidate_pool_incidences":int((raw[ok]-y[ok]).sum()),"panels":{}}
            for r,rm in [("global",np.ones(len(d),dtype=bool)),("tropical",d.analysis_regime.eq("tropical").to_numpy())]:
                for mn in (0,5):
                    mask=ok&rm&d.n_measured.ge(mn).to_numpy()
                    for tag,covs in [("base",COV),("effort",COV+["log_records","log_donor_records"])]:
                        name=f"{r}_min{mn}_{tag}"
                        w["panels"][name]=panel(d,raw,y,pp,mask,covs)
            out["windows"][str(rad)]=w
        report["scopes"][scope]=out
    dump(a.out/"receipt.json",report)
    for s,ss in report["scopes"].items():
        for r,w in ss["windows"].items():
            print("POOL_SUPPORT",json.dumps({"scope":s,"radius":r,**{k:v for k,v in w.items() if k!="panels"}},allow_nan=False),flush=True)
            for name,p in w["panels"].items():
                print("POOL_RESULT",json.dumps({"scope":s,"radius":r,"panel":name,**p},allow_nan=False),flush=True)
if __name__=="__main__":main()
