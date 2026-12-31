"""Global geography; paired mainland sources for each recorded visitor family, no missing family imputed absent."""
from coast_records import *
from scipy.spatial import cKDTree
from scipy.stats import hypergeom
def xyz(lon,lat):
 x,y=np.radians(lon),np.radians(lat)
 return np.column_stack([np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)])
def chord(r):return 2*np.sin(r/12742.0176)
cov=pd.read_csv('results/geography_20260924/corrected_geography_covariates.csv').set_index('island_id')
P=np.load('private_reach_expanded.npz')
fam=['apidae','fly','moth'];raw={}
for f in fam:
 h=pd.read_csv('private_'+f+'.csv').dropna(subset=['species','speciesKey'])
 h=h[h.species.str.fullmatch('[A-Z][a-z-]+ [a-z-]+') & h.year.between(2010,2021)&h.coordinateUncertaintyInMeters.between(0,1000)]
 raw[f]=h
ids=set().union(*(set(h.island_id) for h in raw.values()))&set(cov.index)
v=[];l=[]
for c,p in land():
 for g in sh.get_parts(p):
  if g.geom_type!='Polygon':continue
  a=np.asarray(g.exterior.coords);v.append(xyz(a[:,0],a[:,1]));l.extend([c]*len(a))
v=np.vstack(v);l=np.array(l);T=cKDTree(v)
anchors={}
for rec in s.iterShapeRecords():
 if rec.record[-1]<1:continue
 g=sh.make_valid(sh.make_valid(sh.union_all([shape(rec.shape.__geo_interface__)])))
 k='gshhg_2.3.7_h_'+hashlib.sha256(g.wkb).hexdigest()[:20]
 if k in ids:
  p=g.representative_point();anchors[k]=T.query(xyz(p.x,p.y))[1][0]
print('anchors',len(anchors),cov.loc[list(anchors)].analysis_regime.value_counts().to_dict(),flush=True)
assert ids==set(anchors)
rows=[];draws=[]
for f,h in raw.items():
 b=pd.read_csv('private_main_'+f+'.csv')
 valid=h.groupby('species').speciesKey.nunique().eq(1);bv=b.groupby('species').speciesKey.nunique().eq(1)
 names,sp=pd.factorize(b.species);co=b.continent.to_numpy()
 tree=cKDTree(xyz(b.decimalLongitude,b.decimalLatitude))
 for k,a in h.groupby('island_id'):
  if k not in anchors:continue
  j=anchors[k];counts=a.groupby('species').size()
  for r in [500,1000]:
   idx=np.asarray(tree.query_ball_point(v[j],chord(r)),dtype=int);idx=idx[co[idx]==l[j]]
   freq=np.bincount(names[idx],minlength=len(sp));q=dict(zip(sp[freq>0],freq[freq>0]))
   if not q:continue
   sn=sorted(set(q)|set(counts.index));main=np.array([q.get(n,0) for n in sn]);isl=np.array([counts.get(n,0) for n in sn])
   m=min(isl.sum(),main.sum())
   if m<10:continue
   ix=pd.Index(P['names_'+f]).get_indexer(sn)
   keep=(ix>=0)&np.array([valid.get(n,True) and bv.get(n,True) for n in sn])&~pd.Index(sn).str.split().str[0].isin(['Acherontia','Laothoe','Mimas','Smerinthus','Marumba'])
   # expected rarefied species-presence weights; coverage on both sides, do not assume unresolved species short.
   w=np.vstack([hypergeom.sf(0,c.sum(),c,m) for c in [main,isl]])
   total=w.sum(1);covered=w[:,keep].sum(1)
   if (covered<1).any():continue
   lengths=np.exp(P['primary_'+f][:,ix[keep]])
   reach=np.stack([(lengths>=mm)@w[:,keep].T for mm in [5,10,20,30,45]],axis=1) # draws,cut,side
   # avoid response leakage; fixed cutoffs, positive loss includes gains as negative values.
   for d,mm in enumerate([5,10,20,30,45]):
    reach_share=reach[:,d]/covered
    rel=reach_share[:,0]-reach_share[:,1]
    abs_loss=np.log2(1+reach[:,d,0])-np.log2(1+reach[:,d,1])
    draws.append(np.stack([rel,abs_loss,reach_share[:,0]],axis=1).astype('float32'))
    rows.append([k,f,r,mm,m,main.sum(),isl.sum(),*total,*covered,*(covered/total),np.log2(1+total[0])-np.log2(1+total[1]),*reach_share.mean(0),rel.mean(),rel.std(),abs_loss.mean(),abs_loss.std(),*v[j],cov.loc[k,'analysis_regime']])
 print(f,len(rows),flush=True)
cols='id family radius mm draw main_rec isl_rec main_rich isl_rich main_covered isl_covered main_cov isl_cov richness_loss main_reach isl_reach relative_loss relative_sd absolute_loss absolute_sd x y z region'.split()
d=pd.DataFrame(rows,columns=cols);d.to_csv('private_macro_h4_panel.csv.gz',index=False);np.savez_compressed('private_macro_h4_draws.npz',values=np.array(draws))
for cutoff in [.5,.8]:
 print('coverage',cutoff,d.query('radius==500 and mm==20 and main_cov>=@cutoff and isl_cov>=@cutoff').groupby(['region','family']).size().unstack(fill_value=0).to_string())
