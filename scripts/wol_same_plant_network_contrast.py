"""Independent public network archive audit and matched-plant descriptive comparison.
No claim of causal filtering, effective pollination, effort equivalence or plant evolution.
"""
import argparse,io,json,hashlib,math,re,zipfile,itertools
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gpd
from hawkmoth_global_gbif_collect import get,polygons,dump
from hawkmoth_historical_doi_regional_pool import continents,xyz,distance
from chapter1_flower_axis_decoupling import LOCK,digest

ROOT="https://www.web-of-life.es"
META=ROOT+"/api/v1/networks.csv"
BULK=ROOT+"/download/everything/"
def norm(x):return re.sub(r"[^a-z0-9]","",str(x).casefold())
def pick(d,aliases):
    hits=[c for c in d.columns if norm(c) in aliases]
    if len(hits)!=1:raise ValueError("not unique field "+str(aliases)+": "+str(hits))
    return hits[0]
def name(x):
    x=" ".join(str(x).replace("_"," ").split()).lower()
    if re.fullmatch(r"[a-z-]+ [a-z-]+",x) and x.split()[1] not in {"sp","spp","cf","aff","indet","unknown","unidentified","species","morphospecies"} and x.split()[0] not in {"unknown","unidentified","plant","pollinator","insect","other","genus","species","morphospecies"}:return x
    return None
def read_csv(b):
    return pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False,encoding="utf-8-sig",low_memory=False)
def geoassign(m,geo,islands,coast):
    pts=gpd.GeoDataFrame(m,geometry=gpd.points_from_xy(m.lon,m.lat),crs=4326)
    i=gpd.sjoin(pts,islands[["island_id","geometry"]],how="inner",predicate="within")
    i=i[~i.network.duplicated(keep=False)]
    hit=gpd.sjoin(pts,islands[["island_id","geometry"]],how="inner",predicate="intersects")
    c=gpd.sjoin(pts[~pts.network.isin(hit.network)],coast[["continent","geometry"]],how="inner",predicate="within")
    c=c[~c.network.duplicated(keep=False)]
    x=pd.concat([i[["network","island_id"]].assign(side="island"),c[["network","continent"]].assign(side="mainland")])
    assert x.network.is_unique
    x=x.merge(geo[["island_id","analysis_regime","spatial_block"]],on="island_id",how="left",validate="many_to_one")
    return m.merge(x,on="network",how="inner",validate="one_to_one")
def edges_from_archive(z):
    # Find the documented single all-interactions table by required schema.
    # Avoid interpreting individual network matrices as long-format edges.
    hits=[];inv=[]
    required={"network","rowspecies","columnspecies","rowrole","columnrole","strength"}
    for f in z.infolist():
        if f.is_dir() or not f.filename.lower().endswith(".csv"):continue
        with z.open(f) as s:
            head=s.readline(200000)
        try:
            cols=pd.read_csv(io.BytesIO(head),nrows=0,encoding="utf-8-sig").columns
        except Exception:continue
        if len(inv)<40:inv.append({"file":f.filename,"columns":list(cols)[:15]})
        if required.issubset({norm(c) for c in cols}):hits.append(f.filename)
    # Multiple per-network files may exist: prefer one documented aggregate
    # whose name explicitly indicates all networks/interactions.
    if len(hits)>1:
        allhits=[x for x in hits if "all" in Path(x).stem.casefold() or Path(x).stem.casefold() in {"interactions","edges"}]
        if len(allhits)==1:hits=allhits
    if len(hits)!=1:return None,{"status":"aggregate_edge_schema_unresolved","matching_files":hits[:30],"schema_preview":inv}
    raw=z.read(hits[0]);return read_csv(raw),{"status":"aggregate_edges_read","file":hits[0],"sha256":hashlib.sha256(raw).hexdigest(),"schema_preview":inv}
def prepare_edges(e,ids):
    fields={a:pick(e,{a}) for a in ("network","rowspecies","columnspecies","rowrole","columnrole","strength")}
    x=e[list(fields.values())].rename(columns={v:k for k,v in fields.items()})
    x=x[x.network.isin(ids)].copy()
    role={a:sorted(x[a].unique().tolist()) for a in ("rowrole","columnrole")}
    pr={"plant","plants","plant species"};ar={"pollinator","pollinators","animal","animals","flower visitor","flower visitors"}
    r=x.rowrole.str.strip().str.casefold();c=x.columnrole.str.strip().str.casefold()
    a=r.isin(pr)&c.isin(ar);b=c.isin(pr)&r.isin(ar)
    x["plant"]=np.where(a,x.rowspecies,x.columnspecies)
    x["visitor"]=np.where(a,x.columnspecies,x.rowspecies)
    x["weight"]=pd.to_numeric(x.strength,errors="coerce")
    eligible=(a|b)&x.weight.notna()&np.isfinite(x.weight)&x.weight.gt(0)
    before=len(x)
    x=x[eligible].copy()
    x["plant"]=x.plant.map(name);x["visitor"]=x.visitor.map(name)
    named=x.dropna(subset=["plant","visitor"]).copy()
    # Binary incidence, not weights, primary across heterogeneous studies.
    d=named[["network","plant","visitor"]].drop_duplicates()
    return d,{"raw_pollination_edge_rows":before,"positive_role_resolved_edges":len(x),"named_both_edges":len(named),"unique_named_incidence":len(d),"roles":role}
def pair_summary(meta,inc):
    sets={net:{p:set(g.visitor) for p,g in dd.groupby("plant")} for net,dd in inc.groupby("network")}
    m=meta[meta.network.isin(sets)].set_index("network")
    rows=[]
    for ref,g in m.groupby("ref"):
        for a,b in itertools.combinations(g.index,2):
            ra=m.loc[a];rb=m.loc[b]
            if ra.side==rb.side:
                # Different nominal sites only; no temporal pseudo-replicates at
                # exactly identical coordinates. Within-island vs between-island labelled.
                if ra.lat==rb.lat and ra.lon==rb.lon:continue
                typ="mainland_mainland" if ra.side=="mainland" else ("same_island" if ra.island_id==rb.island_id else "different_islands")
            else:
                typ="island_mainland"
                if ra.side=="island":a,b=b,a;ra,rb=rb,ra
            ps=sorted(set(sets[a])&set(sets[b]))
            if not ps:continue
            dd=float(distance(np.linalg.norm(xyz([ra.lon],[ra.lat])[0]-xyz([rb.lon],[rb.lat])[0])))
            tropical=abs(ra.lat)<=23.5 and abs(rb.lat)<=23.5
            q=[]
            for p in ps:
                A,B=sets[a][p],sets[b][p]
                q.append([len(A&B)/len(A|B),abs(len(A)-len(B))/max(len(A),len(B)),len(A),len(B),len(A-B),len(B-A)])
            v=np.asarray(q,float)
            rows.append({"reference":ref,"a":a,"b":b,"pair_type":typ,"distance_km":dd,"both_tropical_latitude":tropical,"shared_plants":len(ps),"mean_jaccard":float(v[:,0].mean()),"mean_abs_relative_degree_difference":float(v[:,1].mean()),"mean_degree_a":float(v[:,2].mean()),"mean_degree_b":float(v[:,3].mean()),"mean_a_only":float(v[:,4].mean()),"mean_b_only":float(v[:,5].mean())})
    frame=pd.DataFrame(rows)
    out={}
    for scope in ("all","both_tropical"):
        for minplant in (1,3,5):
            for dist in (500,1000,2000):
                if frame.empty:out[f"{scope}_min{minplant}_km{dist}"]={};continue
                s=frame[(frame.shared_plants>=minplant)&(frame.distance_km<=dist)]
                if scope=="both_tropical":s=s[s.both_tropical_latitude]
                x={}
                for typ,g in s.groupby("pair_type"):
                    z=g.groupby("reference")[["mean_jaccard","mean_abs_relative_degree_difference","mean_degree_a","mean_degree_b","mean_a_only","mean_b_only"]].mean()
                    x[typ]={"pairs":len(g),"references":int(g.reference.nunique()),"network_ids":len(set(g.a)|set(g.b)),"shared_plant_pair_units":int(g.shared_plants.sum()),"equal_reference_means":{k:float(v) for k,v in z.mean().items()}}
                # Within-reference contrast only when both pair types supported.
                # Descriptive, no causal interpretation, no independent pair p-values.
                for ctrl in ("mainland_mainland","same_island","different_islands"):
                    aa=s[s.pair_type.eq("island_mainland")];bb=s[s.pair_type.eq(ctrl)]
                    comp=[]
                    for ref in sorted(set(aa.reference)&set(bb.reference)):
                        a=aa[aa.reference.eq(ref)]
                        b=bb[bb.reference.eq(ref)]
                        # Match each cross pair to closest control in log distance
                        # (within factor 2 of distance+1 km), deterministic IDs.
                        dd=[]
                        for r in a.itertuples():
                            d=b.assign(delta=np.abs(np.log1p(b.distance_km)-math.log1p(r.distance_km))).sort_values(["delta","a","b"]).iloc[0]
                            if d.delta>math.log(2):continue
                            dd.append([r.mean_jaccard-d.mean_jaccard,r.mean_abs_relative_degree_difference-d.mean_abs_relative_degree_difference])
                        if dd:comp.append(np.mean(dd,axis=0))
                    if comp:x["cross_minus_"+ctrl]={"references":len(comp),"equal_reference_jaccard_difference":float(np.mean(comp,axis=0)[0]),"equal_reference_degree_difference_contrast":float(np.mean(comp,axis=0)[1])}
                out[f"{scope}_min{minplant}_km{dist}"]=x
    return frame,out
def selftest():
    assert name("Apis_mellifera")=="apis mellifera" and name("Bombus sp") is None and name("Plant species") is None
    x=pd.DataFrame({"network":["x","x","x"],"row_species":["Abc def"]*3,"column_species":["Apis mellifera","Bombus sp","Apis mellifera"],"row_role":["plant"]*3,"column_role":["pollinator"]*3,"strength":["1","2","0"]})
    d,q=prepare_edges(x,{"x"});assert len(d)==1 and q["positive_role_resolved_edges"]==2
    print("WOL_SELFTEST_PASS")
def main():
    a=argparse.ArgumentParser();a.add_argument("--geography",type=Path);a.add_argument("--work",type=Path);a.add_argument("--out",type=Path);a.add_argument("--self-test",action="store_true");p=a.parse_args()
    if p.self_test:selftest();return
    p.work.mkdir(parents=True,exist_ok=True);p.out.mkdir(parents=True,exist_ok=True)
    report={"scope":"Web of Life public source; nominal coordinates, exact binomial incidence and reference labels; descriptive only","urls":[META,BULK],"status":"intake"}
    try:
        get(META,p.work/"networks.csv",30_000_000)
        m=read_csv((p.work/"networks.csv").read_bytes())
        report.update(metadata_sha256=digest(p.work/"networks.csv"),metadata_rows=len(m),metadata_columns=list(m.columns),metadata_preview=m.head(2).to_dict("records"))
        fields={"network":pick(m,{"network","networkid","networkname"}),"interaction":pick(m,{"interactiontype"}),"ref":pick(m,{"reference","references","citation","publication","doi"}),"lat":pick(m,{"latitude","lat"}),"lon":pick(m,{"longitude","lon","long"})}
        m=m[list(fields.values())].rename(columns={v:k for k,v in fields.items()})
        m=m[m.interaction.str.strip().str.casefold().eq("pollination")].copy()
        assert m.network.is_unique and m.network.ne("").all()
        report["pollination_networks"]=len(m)
        for k in ("lat","lon"):m[k]=pd.to_numeric(m[k],errors="coerce")
        ok=m.lat.between(-90,90)&m.lon.between(-180,180)&~(m.lat.eq(0)&m.lon.eq(0))&~m.ref.str.strip().str.casefold().isin({"","na","n/a","unknown","none"})
        m=m[ok].copy()
        report["nominal_coordinate_and_reference_networks"]=len(m)
        # Acquire one documented bulk archive; do not repeatedly query individual networks.
        get(BULK,p.work/"wol.zip",350_000_000)
        report["archive_sha256"]=digest(p.work/"wol.zip")
        with zipfile.ZipFile(p.work/"wol.zip") as z:
            if z.testzip():raise ValueError("archive CRC failed")
            e,source=edges_from_archive(z)
            report["edge_source"]=source
        if e is None:raise ValueError("no unique documented aggregate edges table")
        inc,screen=prepare_edges(e,set(m.network))
        report["edge_screen"]=screen
        assert digest(p.geography)==LOCK["geography"]
        geo=pd.read_csv(p.geography,dtype={"island_id":str,"spatial_block":str})
        islands,gr=polygons(geo,p.work);assert gr["exact_polygon_ids"]==8264
        coast=continents(p.work)
        m=geoassign(m,geo,islands,coast)
        report["geography"]={"assigned_networks":len(m),"side_counts":m.side.value_counts().to_dict(),"islands":int(m.island_id.nunique()),"references":int(m.ref.nunique()),"tropical_island_networks":int((m.side.eq("island")&m.lat.abs().le(23.5)).sum())}
        pairs,panels=pair_summary(m,inc)
        report["pair_inventory"]={"pairs":len(pairs),"reference_count":int(pairs.reference.nunique()) if len(pairs) else 0,"pair_types":pairs.pair_type.value_counts().to_dict() if len(pairs) else {}}
        report["panels"]=panels
        report["status"]="descriptive_completed"
    except Exception as e:
        report["status"]="intake_or_schema_failed"
        report["reason"]=str(e)[:500]
    report["warning"]="Archive may pool sampling, references do not guarantee common protocol, nominal points may be imprecise, strict binomial syntax is not taxonomic validation. Pair incidence only, no true absences, no independent pair inference. Same-reference spatial controls require overlapping support. No Article A claim."
    dump(p.out/"receipt.json",report)
    print("WOL_RECEIPT",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
