"""Rodger PC × long-mouthpart focal guild share; observed and calibrated tiers."""
# Shared exact naming, mouthpart posterior draws, native pools, direct Page records.
exec(open('expanded_scores_smooth.py').read().split('for tag,dat in sorted(by.items())')[0])
B=500
from scipy.linalg import solve
from itertools import chain
import hashlib
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert digest('rodger_eupp.csv.gz')=='6e4e5399338d530462d8683b53a5e564d48e287e423be420c07d8046815ef38a'
assert digest('rodger_eupp_metadata.csv')=='adb396f31e7e7e3257425872b92d56c1051ca05849c6228a39675a71364d4833'
R=pd.read_csv(zipfile.ZipFile('expanded_rodger_data.zip').open('for_publishing/S3_pc_publish.csv'),encoding='latin1')
assert R['genus.species'].nunique()==1174
R['accepted']=R['genus.species'].str.replace('_',' ').str.lower().map(names)
allnames=set(R.accepted.dropna())
R=R[(R.alien=='native')&(R.latitude>0)&R['pc.comb.r'].between(0,1)].dropna(subset=['accepted'])
R['mainland']=False
for pp in polys:R['mainland']|=sh.contains_xy(pp,R.longitude.fillna(999).values,R.latitude.values)
pc={}
for scope in ['main','allnh']:
 pc[scope]={nm:rng.choice(a,(B,len(a)),replace=True).mean(1) for nm,g in (R[R.mainland] if scope=='main' else R).groupby('accepted') if len(a:=g.groupby('study')['pc.comb.r'].mean().values)}
# Per-visit pollen effectiveness calibration: centered log relative contribution; ridge, equal experiment weight.
ts=[]
for rec in records:
 if rec['metric']!='number of conspecific pollen grains' or rec['lat']<=0:continue
 w=[x for x in rec['weights'] if x[2] is not None]
 if len(w)<2:continue
 ts.append((re.sub(r'_\d+$','',rec['study']),rec['plant'].lower(),w))
groups=sorted({x[1] for _,_,w in ts for x in w})
genera=sorted({x[0].lower().split()[0] for _,_,w in ts for x in w})
gi={g:i for i,g in enumerate(groups)}; ge={g:i+len(gi) for i,g in enumerate(genera)};P=len(gi)+len(ge)
def feature(t,g):
 v=np.zeros(P)
 if g in gi:v[gi[g]]=1
 if t.lower().split()[0] in ge:v[ge[t.lower().split()[0]]]=1
 return v
xx=[];yy=[];stats=[]
for st,pl,w in ts:
 x=np.array([feature(t,g) for t,g,*_ in w]);y=np.log(np.array([x[2] for x in w])+.01/len(w))
 x-=x.mean(0);y-=y.mean();xx.append(x);yy.append(y);stats.append((x.T@x/len(y),x.T@y/len(y)))
penalty=np.diag([1.]*len(gi)+[4.]*len(ge))
stnames=sorted({st for st,_,_ in ts});sti=np.array([stnames.index(st) for st,_,_ in ts])
A=np.array([sum((a for k,(a,b) in enumerate(stats) if sti[k]==j),np.zeros((P,P))) for j in range(len(stnames))])
C=np.array([sum((b for k,(a,b) in enumerate(stats) if sti[k]==j),np.zeros(P)) for j in range(len(stnames))])
def fit(indices):
 return solve(A[indices].sum(0)+penalty,C[indices].sum(0),assume_a='pos')
betas=np.stack([fit(rng.integers(len(stnames),size=len(stnames))) for _ in range(B)])
cv=[]
for j,(st,pl,w) in enumerate(ts):
 keep=[i for i,(s,p,_) in enumerate(ts) if s!=st and p!=pl]
 a=sum((stats[k][0] for k in keep),np.zeros((P,P)));b=sum((stats[k][1] for k in keep),np.zeros(P))
 pred=xx[j]@solve(a+penalty,b,assume_a='pos')
 cv.append([st,pl,np.mean((pred-yy[j])**2),np.mean(yy[j]**2)])
cv=pd.DataFrame(cv,columns=['study','plant','calibrated_mse','equal_mse'])
cv.to_csv('rodger_efficiency_cv.csv',index=False)
resid=np.sqrt(cv.calibrated_mse.mean())
print('calibration',len(ts),len(stnames),len(set(cv.plant)),cv[['calibrated_mse','equal_mse']].mean().to_dict(),flush=True)
# Network matching: preserve unidentified focal visitors as unresolved, nonfocal family is not a short-tongue claim.
focal={'apidae':'bee','syrphidae':'fly','sphingidae':'moth'}
beefam=set('apidae andrenidae colletidae halictidae megachilidae melittidae stenotritidae'.split())
bfam=set('papilionidae pieridae nymphalidae lycaenidae hesperiidae riodinidae'.split())
def group(f,o):
 if f in beefam:return 'bee'
 if o=='diptera':return 'fly'
 if f in bfam:return 'butterfly'
 if o=='lepidoptera':return 'moth'
 if f=='formicidae':return 'ant'
 return {'hymenoptera':'wasp','coleoptera':'beetle','hemiptera':'bug','aves':'bird'}.get(o,'other')
def netmatch(t,f,o):
 g=group(f,o)
 v,k=match(t,g)
 if t.lower().split()[0] in exclude:return np.full(B,np.nan),'unknown',g
 if k in ('species','genus'):return v,k,g
 if f in focal or not f or f in ('nan','unknown','unidentified'):
  return np.full(B,np.nan),'unknown',g
 return np.full(B,-np.inf),'nonfocal',g
def mainloc(x,y):return any(sh.contains_xy(p,x,y) for p in polys)
m=pd.read_csv('rodger_eupp_metadata.csv',encoding='latin1')
broad=set(m.groupby('Study_id').Number_of_main_orders_recorded.min().loc[lambda s:s>=4].index)
e=pd.read_csv('rodger_eupp.csv.gz',encoding='latin1',low_memory=False)
e['plant']=e.Plant_accepted_name.str.lower().map(names)
print('EUPP all rodger overlap',e.plant.isin(allnames).sum(),e.loc[e.plant.isin(allnames),'plant'].nunique(),flush=True)
e=e[e.plant.isin(pc['allnh'])&e.Study_id.isin(broad)&e.Latitude.gt(0)&e.Interaction.gt(0)].copy()
e['year']=e.Date.astype(str).str.extract(r'(\d{4})')[0].fillna('unknown')
e=e.rename(columns={'Study_id':'study','Network_id':'site','Pollinator_accepted_name':'tax','Pollinator_family':'family','Pollinator_order':'order','Interaction':'visits','Latitude':'lat','Longitude':'lon'})
e['source']='EuPPollNet';e['study']='EU:'+e.study.astype(str);e['site']=e.site.astype(str)+':'+e.year
# DOI duplicate exclusion; weighted WOL matrices are measured interaction weights, not necessarily standardized rates.
z=zipfile.ZipFile('mainland_wol.zip')
N=pd.read_csv(z.open('networks.csv'));S=pd.read_csv(z.open('species.csv')).drop_duplicates('species').set_index('species');E=pd.read_csv(z.open('interactions.csv'))
def normdoi(a):return str(a).lower().split('doi.org/')[-1].strip().strip('.')
dups=set(m.DOI.dropna().map(normdoi))
N=N[N.interaction_type.eq('Pollination')&N.weighted.eq(1)&N.latitude.gt(0)&~N.doi.map(normdoi).isin(dups)]
E=E[E.network.isin(N.network)&E.strength.gt(0)].merge(N[['network','latitude','longitude','author','doi']],on='network')
print('WOL roles',E[['row_role','column_role']].value_counts().to_dict(),flush=True)
E['plant']=np.where(E.row_role.str.lower().eq('plant'),E.row_species,E.column_species)
E['tax']=np.where(E.row_role.str.lower().eq('plant'),E.column_species,E.row_species)
E['plant']=E.plant.str.lower().map(names)
E=E[E.plant.isin(pc['allnh'])].copy()
E['family']=E.tax.map(S.family);E['order']=E.tax.map(S.order)
E['study']='WOL:'+E.author.fillna(E.network).astype(str);E['site']=E.network;E['source']='WoL';E=E.rename(columns={'latitude':'lat','longitude':'lon','strength':'visits'})
cols='plant tax family order visits lat lon study site source'.split()
net=pd.concat([e[cols],E[cols]],ignore_index=True).dropna(subset=['tax','lat','lon'])
net[['family','order']]=net[['family','order']].fillna('').apply(lambda s:s.str.lower())
net=net.groupby(['plant','tax','family','order','lat','lon','study','site','source'],as_index=False).visits.sum()
# Exact taxon pollen efficiency transfer is allowed only from same plant; no genus substitution for SVE.
direct_lookup=collections.defaultdict(list)
for st,pl,w in ts:
 nm=names.get(pl)
 if pd.isna(nm):continue
 for t,g,sve,_ in w:
  if re.fullmatch(r'[a-z-]+ [a-z-]+',t.lower()):direct_lookup[nm,t.lower()].append((st,sve))
# Use model-propagated residual at plant × visitor level (shared across networks).
effcache={}
def eff(plant,t,g):
 key=plant,t,g
 if key not in effcache:effcache[key]=np.exp(np.clip(betas@feature(t,g)+rng.normal(0,resid,B),-5,5))
 return effcache[key]
outs=collections.defaultdict(lambda:collections.defaultdict(list));audit=[];loccache={}
for (plant,study,site,lat,lon,source),h in net.groupby(['plant','study','site','lat','lon','source']):
 if h.visits.sum()<5 or len(h)<2:continue
 tax=h.tax.tolist();v,k,g=zip(*(netmatch(t,f,o) for t,f,o in zip(tax,h.family,h.order)))
 k=np.array(k);ok=k!='unknown';w=h.visits.values/h.visits.sum()
 if ok.sum()<2 or w[ok].sum()<.8:continue
 a=expit((np.column_stack(v)[:,ok]-np.log(10))/.25);ww=w[ok]
 ef=np.column_stack([eff(plant,t,j) for t,j,o in zip(tax,g,ok) if o])
 vcal=(a*ef)@ww/(ef@ww);veq=a@ww/ww.sum()
 ml=loccache.setdefault((lon,lat),mainloc(lon,lat))
 # Exact transfer only if all resolved visitors match measured same-plant, same visitor SVE within a single experiment.
 # Distinct experiments are not pooled in raw normalized efficiency units.
 exact=[]
 for st,pl,wws in ts:
  if names.get(pl)!=plant:continue
  d={x[0].lower():x[2] for x in wws if re.fullmatch(r'[a-z-]+ [a-z-]+',x[0].lower())}
  keep=np.array([t.lower() in d for t in np.array(tax)[ok]])
  if keep.sum()<2 or ww[keep].sum()<.8:continue
  weights=ww[keep]*np.array([d[t.lower()] for t in np.array(tax)[ok][keep]])
  if weights.sum()>0:exact.append(a[:,keep]@weights/weights.sum())
 for scope in ['allnh']+(['main'] if ml else []):
  if plant not in pc[scope]:continue
  for typ,val in [('calibrated',vcal),('equal',veq)]+([('exact_transfer',np.mean(exact,axis=0))] if exact else []):
   outs[scope,typ][plant].append((study,val,1-w[ok].sum()))
 audit.append([source,study,plant,ml,len(h),h.visits.sum(),w[ok].sum(),w[k=='species'].sum(),w[k=='genus'].sum(),len(exact)])
print('network records',len(audit),flush=True)
# Pool study-level posterior draws; combine direct measured Page importance with network predictions only in explicit hybrid.
def pool(data,scope):
 out={}
 for plant,obs in data.items():
  gs=collections.defaultdict(list)
  for st,v,gap in obs:gs[st].append(v)
  a=np.column_stack([np.mean(x,axis=0) for x in gs.values()])
  out[plant]=a[np.arange(B)[:,None],rng.integers(a.shape[1],size=a.shape)].mean(1)*pc[scope][plant]
 return out
for scope in ['main','allnh']:
 dd=prep(by[f'page_{scope}_native_importance_all_10'])
 direct={k:v*pc[scope][k] for k,v in dd.items() if k in pc[scope]}
 cal=pool(outs[scope,'calibrated'],scope);equal=pool(outs[scope,'equal'],scope);exact=pool(outs[scope,'exact_transfer'],scope)
 pack('rodger_'+scope+'_calibrated',cal);pack('rodger_'+scope+'_equal',equal)
 pack('rodger_'+scope+'_hybrid',cal|exact|direct);pack('rodger_'+scope+'_direct',exact|direct)
 print(scope,'PC',len(pc[scope]),'cal',len(cal),'equal',len(equal),'exact_transfer',len(exact),'direct',len(direct),'hybrid',len(cal|exact|direct),flush=True)
pd.DataFrame(audit,columns=['source','study','plant','mainland','taxa','visits','resolved_weight','species_weight','genus_weight','exact_experiments']).to_csv('rodger_network_audit.csv',index=False)
pd.DataFrame(support,columns=['tag','target_islands','assessed_islands','assessed_species','blocks','median_species','median_fraction','modifier_sd','compositions']).to_csv('rodger_support.csv',index=False)
pd.DataFrame(species_rows,columns=['tag','species','mean','lo','hi','n_islands']).to_csv('rodger_species_scores.csv',index=False)
pd.DataFrame(coverage_rows,columns=['score','island_index','assessed','pool','fraction','modifier']).to_csv('rodger_coverage.csv',index=False)
np.savez_compressed('rodger_features.npz',**fs)
print(pd.read_csv('rodger_support.csv').to_string(index=False),flush=True)
