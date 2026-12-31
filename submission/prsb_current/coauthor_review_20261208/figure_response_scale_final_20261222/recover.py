import sys,types, pathlib, hashlib, json
from pathlib import Path
import numpy as np,pandas as pd,yaml
from scipy.stats import t
from scipy.special import expit
# Typer is optional in this local numerical replay; no CLI wrapper is called.
try: import typer
except ImportError:
 class App:
  def __init__(self,*a,**kw):pass
  def command(self,*a,**kw):return lambda f:f
 sys.modules['typer']=types.SimpleNamespace(Typer=App,BadParameter=ValueError,Option=lambda *a,**kw:None,Argument=lambda *a,**kw:None)
ROOT=Path('restored');SRC=ROOT/'work/traitwise/source';OUT=Path('final_figures');AGG=Path('old_package/AGGREGATE_RESULTS')
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'scripts')]
from island_v2.chapter1_all_data_probability import build_broad_counts,_prepare,_standardize,_fit_single_beta_binomial
from island_v2.chapter1_v14_h2_decomposition import build_plant_scores
import chapter1_flower_axis_decoupling as pair
geo=pd.read_csv(ROOT/'results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str})
flora=pd.read_csv(SRC/'fixed/canonical/input/chapter1_status_flora.csv.gz',dtype={'island_id':str})
audit=pd.read_csv(SRC/'snapshot/chapter1_trait_state_audit_all.csv.gz')
cfg=yaml.safe_load((ROOT/'config/chapter1_h1_final_traitwise_t_20261004.yml').read_text())
D=cfg['geography_column'];C=cfg['baseline_covariates'];R=cfg['contexts']
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def covcluster(X,y,b,groups,weights=None):
 n,p=X.shape;w=np.ones(n) if weights is None else weights
 H=np.linalg.pinv(X.T@(w[:,None]*X));e=y-X@b
 u=np.array([X[groups==g].T@(w[groups==g]*e[groups==g]) for g in np.unique(groups)])
 G=len(u);return H@u.T@u@H*G/(G-1)*(n-1)/(n-p)
def binmeans(x,y,groups,n_bins=6,min_n=12,weights=None):
 # Equal-island summary; adjacent quantiles coalesce on tied values.
 w=np.ones(len(x)) if weights is None else np.asarray(weights)
 edge=np.unique(np.quantile(x,np.linspace(0,1,n_bins+1)))
 if len(edge)<2:return []
 ix=np.searchsorted(edge[1:-1],x,side='right');out=[]
 for k in np.unique(ix):
  m=ix==k
  if m.sum()<min_n or len(np.unique(groups[m]))<5:continue
  out.append(dict(x=float(np.average(x[m],weights=w[m])),y=float(np.average(y[m],weights=w[m])),n=int(m.sum())))
 return out
def modelcurves(X,y,b,V,focus,raw,groups,link='linear',bins=6,scale=1,offset=0,weights=None):
 # Evaluate at mean covariates, over empirical 5--95% exposure support.
 x=np.linspace(*np.quantile(raw,[.05,.95]),60);w=np.ones(len(y)) if weights is None else weights
 base=np.average(X,axis=0,weights=w)
 # interpolate actual affine feature transformation.
 slope=np.dot(raw-raw.mean(),X[:,focus]-X[:,focus].mean())/np.sum((raw-raw.mean())**2)
 v=np.tile(base,(len(x),1));v[:,focus]=base[focus]+slope*(x-np.average(raw,weights=w))
 eta=v@b;se=np.sqrt(np.maximum(0,np.einsum('ij,jk,ik->i',v,V,v)));q=t.ppf(.975,len(set(groups))-1)
 f=expit if link=='logit' else (np.exp if link=='exp' else lambda x:x)
 return dict(x=x.tolist(),y=(f(eta)*scale+offset).tolist(),lo=(f(eta-q*se)*scale+offset).tolist(),hi=(f(eta+q*se)*scale+offset).tolist(),bins=binmeans(raw,y*scale+offset,groups,bins,weights=w),n=len(y),blocks=len(set(groups)))
def ols(X,y,g):
 b=np.linalg.lstsq(X,y,rcond=None)[0];V=covcluster(X,y,b,g);return b,V
report={};plots={}
# H1 broad: all 28 exact panel counts and SC predictions for 4 regions.
count=build_broad_counts(flora,audit,cfg);prep=_prepare(count,geo,cfg)
print('H1 analytic union',prep.island_id.nunique(),flush=True)
report['H1_union']=int(prep.island_id.nunique())
frozen=pd.read_csv(AGG/'Table_S2_H1_traitwise.csv').query("evidence_scope=='all' and flora_scope=='broad'")
H1=[]
for r in R:
 p=prep[(prep.analysis_regime==r)&(prep.outcome=='self_compatibility')].copy()
 ref=frozen[(frozen.context==r)&(frozen.outcome=='self_compatibility')].iloc[0]
 assert len(p)==ref.n_islands and p.trials.sum()==ref.n_species_trials
 X=np.column_stack([np.ones(len(p)),*[_standardize(p[k]) for k in [*C,D]]])
 fit=_fit_single_beta_binomial(p.successes,p.trials,X,['intercept',*C,D],max_iter=1500)
 assert fit['success'],fit['message']
 g=p.spatial_block.to_numpy(str);sc=fit['score'];H=fit['bread'];u=np.stack([sc[g==k].sum(0) for k in np.unique(g)])
 V=H@u.T@u@H*len(u)/(len(u)-1)*(len(p)-1)/(len(p)-len(fit['theta']))
 beta=fit['theta'][-2];se=np.sqrt(V[-2,-2]);print('H1',r,len(p),beta,ref.estimate,se,ref.se,flush=True)
 assert abs(beta-ref.estimate)<.0005 and abs(se-ref.se)<.002
 d=modelcurves(X,p.successes.to_numpy()/p.trials.to_numpy(),fit['theta'][:-1],V[:-1,:-1],X.shape[1]-1,p[D].to_numpy(),g,'logit',scale=100)
 d.update(region=r,beta=float(beta),se=float(se),frozen_beta=float(ref.estimate),frozen_se=float(ref.se),p=float(ref.p_two_sided))
 H1.append(d)
plots['H1']=H1
# H2 model scores, corrected geography: test frozen input variants before choosing exactly matching counts.
refs=pd.read_csv(AGG/'Table_S3a_H2_all_finite_cluster.csv')
from island_v2.chapter1_h2_complete_selfing_sensitivity import build_species_score,aggregate_island_score
synd=yaml.safe_load((ROOT/'config/chapter1_pr138_pollination_syndromes.yml').read_text())
def species_scores(audit):
 return {name:build_species_score(audit,synd['syndromes'][name],minimum_informative_traits=synd['score_definition']['minimum_informative_traits'],require_all=False) for name in ('selfing_core','generalized_accessible')}
scores=species_scores(audit)
plant=aggregate_island_score(flora,scores['selfing_core'],score_name='selfing_core').merge(aggregate_island_score(flora,scores['generalized_accessible'],score_name='generalized_accessible'),on='island_id',how='outer').merge(geo[['island_id',D,'analysis_regime','spatial_block',*C]],on='island_id')
panels=[];passed=True
for r in R:
 for resp in ['selfing_core','generalized_accessible']:
  pred=[D,*(['selfing_core'] if resp=='generalized_accessible' else []),*C]
  p=plant[plant.analysis_regime.eq(r)].dropna(subset=[resp,*pred,'spatial_block']).copy()
  ref=refs[(refs.context==r)&(refs.response==resp)].iloc[0]
  X=np.column_stack([np.ones(len(p)),*[(p[k]-p[k].mean())/p[k].std(ddof=0) for k in pred]])
  y=p[resp].to_numpy();g=p.spatial_block.to_numpy(str);b,V=ols(X,y,g)
  print('H2',r,resp,len(p),b[1],ref.distance_estimate,flush=True)
  if len(p)!=ref.n_islands or abs(b[1]-ref.distance_estimate)>1e-8 or abs(np.sqrt(V[1,1])-ref.distance_se)>1e-8:passed=False
  d=modelcurves(X,y,b,V,1,p[D].to_numpy(),g,scale=1)
  d.update(region=r,response=resp,beta=float(b[1]),se=float(np.sqrt(V[1,1])),p=float(ref.distance_p_finite_cluster_t),q=None if pd.isna(ref.primary_H2b_q_finite_cluster_t) else float(ref.primary_H2b_q_finite_cluster_t))
  panels.append(d)
if passed:plots['H2']=panels;report['H2_score_config_sha']=sha(ROOT/'config/chapter1_pr138_pollination_syndromes.yml')
assert 'H2' in plots,'no exact H2 score match'
(OUT/'response_predictions.json').write_text(json.dumps(plots,indent=2,allow_nan=False))
# H3b: reconstruct exact soft-membership from the Direct state audit. The
# original model is publication-balanced WLS using the exact grouping keys.
directaudit=pd.read_csv(SRC/'snapshot/chapter1_trait_state_audit_direct.csv.gz')
directscores=species_scores(directaudit)
refs3=pd.read_csv(AGG/'Table_S6a_H4_scores.csv').query("analysis=='primary'")
mcols=['PL_Effect_Size_Type1','PL_Effect_Size_Type2','Constant_added','Level_of_Supplementation']
h3=[]
for name,fil in [('selfing_core','h4_ra_corrected_effect_rows.csv.gz'),('generalized_accessible','h4_arch_corrected_effect_rows.csv.gz')]:
 sc=directscores[name].dropna(subset=['score']).copy()
 sc['species_key']=sc.accepted_species.str.replace('_',' ').str.split().str.join(' ').str.casefold()
 sc['score']=(sc.score+1)/2
 assert sc.species_key.is_unique
 rows=pd.read_csv(Path('visual')/fil).drop_duplicates('row_id')
 rows['species_key']=rows.species_key.str.replace('_',' ').str.split().str.join(' ').str.casefold()
 joined=rows.merge(sc[['species_key','score']],on='species_key',validate='many_to_one')
 cells=joined.groupby(['study_key','site_key','species_key','analysis_regime','z_distance','score',*mcols],as_index=False,dropna=False).PL_Effect_Size.mean()
 w=1/cells.groupby('study_key').site_key.transform('size').to_numpy(float)
 g=cells.study_key.to_numpy(str);y=cells.PL_Effect_Size.to_numpy();raw=cells.score.to_numpy()
 cols=[np.ones(len(cells)),*[(cells.analysis_regime==k).to_numpy(float) for k in R[1:] if (cells.analysis_regime==k).any()],cells.z_distance.to_numpy(),raw];j=len(cols)-1
 for k in mcols:
  vals=cells[k].fillna('').astype(str)
  for lev in sorted(vals.unique())[1:]:cols.append(vals.eq(lev).to_numpy(float))
 X=np.column_stack(cols);b=np.linalg.solve(X.T@(w[:,None]*X),X.T@(w*y));V=covcluster(X,y,b,g,weights=w)
 ref=refs3[refs3.H2_syndrome.eq(name)].iloc[0]
 print('H3b',name,len(cells),cells.species_key.nunique(),b[j],ref.estimate,np.sqrt(V[j,j]),flush=True)
 if len(cells)!=ref.n_cells or cells.species_key.nunique()!=ref.n_species or abs(b[j]-ref.estimate)>1e-9 or abs(np.sqrt(V[j,j])-ref.se)>1e-9:continue
 # Predictions exponentiate log ratio; use adjusted observed log-ratio bin means
 # transformed to ratios, not arithmetic mean of reproductive ratios.
 bas=np.average(X,axis=0,weights=w);adjusted=y-(X@b-(bas@b+b[j]*(raw-bas[j])))
 d=modelcurves(X,adjusted,b,V,j,raw,g,link='exp',weights=w,bins=5)
 for q in d['bins']:q['y']=float(np.exp(q['y']))
 d.update(response=name,n_species=int(ref.n_species),beta=float(b[j]),se=float(np.sqrt(V[j,j])),p=float(ref.finite_publication_t_two_sided_p))
 h3.append(d)
if len(h3)==2:plots['H3b']=h3
# Paired tropical morphology: do not substitute reconciled ledger if it fails the original roster/fit gate.
ledger=pd.read_csv(SRC/'snapshot/chapter1_trait_ledger_direct_only.csv.gz',dtype=str)
ledger=ledger.rename(columns={'quality':'evidence_quality'});ledger['evidence_scope']=ledger.evidence_scope.replace({'direct':'species_direct'})
v=pair.trait_pairs(ledger);d,M,K,gcode=pair.make_frame(flora,v,geo,'all_recorded')
p=d[(d.analysis_regime=='tropical')&d.deep_n.ge(5)&d.shallow_n.ge(5)&d.carrier_n.ge(10)].sort_values('mi')
nsp=int(np.count_nonzero(np.asarray(M[p.mi.to_numpy(int)].sum(0)).ravel()))
print('Fig4 n',len(p),p.spatial_block.nunique(),nsp,flush=True)
X,j=pair.design(p);cc=np.asarray(M[p.mi.to_numpy(int)]@K);g=p.spatial_block.to_numpy(str)
ref4=pd.read_csv(AGG/'Table_S8c_depth_specific_components.csv').query("roster=='none'")
f4=[];passed4=len(p)==257 and nsp==718
for k,metric in enumerate(['radial_given_deep','radial_given_shallow_open']):
 y=cc[:,2*k]/cc[:,2*k:2*k+2].sum(1);b,V=ols(X,y,g);ref=ref4[ref4.metric.eq(metric)].iloc[0]
 print('Fig4',metric,b[1],ref.beta,np.sqrt(V[1,1]),flush=True)
 passed4 &= bool(np.isclose(b[1],ref.beta,atol=1e-8) and np.isclose(b[1]-t.ppf(.975,len(set(g))-1)*np.sqrt(V[1,1]),ref.ci_low,atol=1e-8))
 v4=modelcurves(X,y,b,V,1,p[D].to_numpy(),g,scale=100);v4.update(metric=metric,beta=float(b[1]),se=float(np.sqrt(V[1,1])))
 f4.append(v4)
if passed4:plots['F4']=f4
else:report['F4_gate']={'passed':False,'candidate_n':int(len(p)),'candidate_species':nsp,'expected_n':257,'expected_species':718,'reason':'reconciled snapshot ledger differs from original single-state source; no original absolute predictions exported'}
# Independent named archived frozen release, not a substitute for the original.
fl=pd.read_csv(ROOT/'frozen_traits/Chapter1_Database_1.0/direct_species_trait_ledger.csv.gz',dtype=str)
fl['evidence_scope']='species_direct';fl['evidence_quality']=fl.quality
v=pair.trait_pairs(fl);d,M,K,gcode=pair.make_frame(flora,v,geo,'all_recorded')
p=d[(d.analysis_regime=='tropical')&d.deep_n.ge(5)&d.shallow_n.ge(5)&d.carrier_n.ge(10)].sort_values('mi')
X,j=pair.design(p);cc=np.asarray(M[p.mi.to_numpy(int)]@K);g=p.spatial_block.to_numpy(str)
nsp=int(np.count_nonzero(np.asarray(M[p.mi.to_numpy(int)].sum(0)).ravel()))
alt=[]
for k,metric in enumerate(['radial_given_deep','radial_given_shallow_open']):
 y=cc[:,2*k]/cc[:,2*k:2*k+2].sum(1);b,V=ols(X,y,g)
 v4=modelcurves(X,y,b,V,1,p[D].to_numpy(),g,scale=100);v4.update(metric=metric,beta=float(b[1]),se=float(np.sqrt(V[1,1])))
 alt.append(v4)
plots['F4_recovery_sensitivity']=alt
report['F4_release_sensitivity']={'n':len(p),'species':nsp,'blocks':len(set(g)),'original_exact':False}
report.update(flora_sha=sha(SRC/'fixed/canonical/input/chapter1_status_flora.csv.gz'),geography_sha=sha(ROOT/'results/geography_20260924/corrected_geography_covariates.csv'),direct_snapshot_sha=sha(SRC/'snapshot/chapter1_trait_ledger_direct_only.csv.gz'))
(OUT/'response_predictions.json').write_text(json.dumps(plots,indent=2,allow_nan=False))
(OUT/'replay_receipt.json').write_text(json.dumps(report,indent=2))

