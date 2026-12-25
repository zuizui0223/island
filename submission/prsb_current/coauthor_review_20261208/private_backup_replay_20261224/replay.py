import ast,zipfile,io,hashlib,json,math,argparse,gzip,csv
from pathlib import Path
from typing import Any
from functools import reduce
import numpy as np,pandas as pd,yaml
from scipy.stats import t
parser=argparse.ArgumentParser(description='Read-only private backup replay; never publish private archives or species-level rows.')
parser.add_argument('--backup-dir',type=Path,required=True)
parser.add_argument('--repo-root',type=Path,default=Path.cwd())
parser.add_argument('--receipt',type=Path,required=True)
args=parser.parse_args();base=args.backup_dir
pins={'traits.zip':'5e9c887e093c42eb720f3abd2dc85701ce123fb7fe888c916dc4098ac898ccdd','h1.zip':'7b99907b99bf9690a7a2cf42a98a505cc843a2cc29ec0a1bfda29d897122735b','h2.zip':'505b13fccbc2011b3e2d279937da0e312f076b590a2bae2891d65ad0f7f3cf9b','results.zip':'bc89d00e27c7064543015d47cb7cd8967f69481d75414c33b9cc6787eff687e2'}
for f,sha in pins.items():
    assert hashlib.sha256((base/f).read_bytes()).hexdigest()==sha,f
    with zipfile.ZipFile(base/f) as z:assert z.testzip() is None,f
with zipfile.ZipFile(base/'traits.zip') as z:
    b=z.read('species_axis_coverage.csv.gz');assert hashlib.sha256(b).hexdigest()=='a6eef8d731b2730a99e388ddd0683d7ac9b2af30d43f1f9569c857f89f664b2a'
    rr=list(csv.DictReader(io.StringIO(gzip.decompress(b).decode())));assert len(rr)==318885 and sum(bool(x['trait_composition'].strip()) for x in rr)==222688
def source(name,names,env):
    tree=ast.parse((args.repo_root/'src/island_v2'/name).read_text())
    nodes=[]
    for x in tree.body:
        if isinstance(x,ast.FunctionDef) and x.name in names:nodes.append(x)
        elif isinstance(x,ast.Assign) and any(isinstance(a,ast.Name) and a.id in names for a in x.targets):nodes.append(x)
    exec(compile(ast.Module(body=nodes,type_ignores=[]),name,'exec'),env)
    assert set(names)<=set(env)
env=dict(globals())
source('chapter1_h2_complete_selfing_sensitivity.py',['_truthy','_tokens','_signed','build_species_score'],env)
build=env['build_species_score']
model=dict(globals())
source('chapter1_h5_glopl_global_distance.py',['CONTEXTS','MEASUREMENT_COLUMNS','_truthy','_lower','_p2','_measurement_dummies','_context_dummies','_clustered_wls'],model)
source('chapter1_v14_h4_family_bridge.py',['unique_effect_rows','aggregate_family_cells','fit_global_family_score'],model)
source('chapter1_v14_h4_exact_h2_score_bridge.py',['CONTRACT','_name_key','exact_h2_scores','analyse_exact_family','run_exact_h2_bridge'],model)
z1=zipfile.ZipFile(base/'h1.zip');z2=zipfile.ZipFile(base/'results.zip')
audit=pd.read_csv(io.BytesIO(z1.read('snapshot/chapter1_trait_state_audit_direct.csv.gz')),compression='gzip')
assert len(audit)==133421
sy=yaml.safe_load((args.repo_root/'config/chapter1_pr138_pollination_syndromes.yml').read_text())
hc=yaml.safe_load((args.repo_root/'config/chapter1_v14_h4_exact_h2_score_bridge.yml').read_text())
data=[]
for k in ['selfing_core','generalized_accessible']:
    q=build(audit,sy['syndromes'][k],minimum_informative_traits=2,require_all=False).dropna(subset=['score']).copy()
    q['syndrome']=k;q['soft_membership']=(q.score+1)/2
    data.append(q)
    print('SCORE SUPPORT',k,len(q),q.n_informative_traits.value_counts().to_dict())
scores=pd.concat(data)
p='results/geography_20260924/'
def read(n):return pd.read_csv(io.BytesIO(z2.read(p+n)),compression='gzip' if n.endswith('gz') else None)
ra=read('h4_ra_corrected_effect_rows.csv.gz');arch=read('h4_arch_corrected_effect_rows.csv.gz')
results,manifest=model['run_exact_h2_bridge'](scores,ra,arch,hc)
frozen=read('h4_exact_corrected.csv')
m=results.merge(frozen,on=['family','analysis'],suffixes=('_replay','_original'),validate='one_to_one')
print(m[['family','analysis','estimate_replay','estimate_original','se_replay','se_original','n_species_replay','n_species_original','two_sided_p_replay','two_sided_p_original']].to_string(index=False))
checks={x:bool(np.allclose(m[x+'_replay'],m[x+'_original'],rtol=1e-8,atol=1e-10)) for x in ['estimate','se','two_sided_p','n_species','n_cells','n_publications','n_sites']}
print('CHECKS',checks)
receipt={'input_hashes':{a:hashlib.sha256((base/a).read_bytes()).hexdigest() for a in ['traits.zip','h1.zip','h2.zip','results.zip']},'trait_axis_cells':222688,'direct_audit_rows':len(audit),'score_support':manifest['support'],'checks':checks,'results':json.loads(m.to_json(orient='records')),'scope':'Local private backup, original repository scoring sensitivity function and exact H2 bridge model functions loaded unchanged via AST; no restricted row data exported. Comparison to frozen results.'}
args.receipt.write_text(json.dumps(receipt,indent=2)+'\n')
assert all(checks.values()),checks
