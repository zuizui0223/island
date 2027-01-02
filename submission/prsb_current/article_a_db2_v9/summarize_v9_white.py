"""Owner-side descriptive comparison; outputs aggregate means only.
Usage: python summarize_v9_white.py /path/to/restored-checkpoint-root
Requires pandas and the preserved run42/run38 private paths.
"""
import argparse, hashlib, json
from pathlib import Path
import pandas as pd

def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    args=p.parse_args()
    root=args.root.resolve()
    owner=root/'run38/replay/owner'
    work=root/'run42/restore/run19/work'
    paths={'roster':owner/'config/db2_frozen_h1_islands.txt',
           'occurrences':owner/'data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',
           'geography':owner/'results/geography_20260924/corrected_geography_covariates.csv',
           'All':work/'owner_all_candidate.json',
           'Direct + source':work/'owner_direct_plus_source.json'}
    hashes={k:hashlib.sha256(v.read_bytes()).hexdigest() for k,v in paths.items()}
    expected={'All':'bd119cd0d0ff1f92935c003d06e147dbab3d57a18226529884a8979127387429','Direct + source':'9230354d31cf4f69ce59a5c44d980e0dc96b95218c131604f8f359596fc2af52','roster':'0bed2b646dc80785ca0e74dfdfcba117164cc4bd0bf5b6d8b2f70f945d38b91c','occurrences':'ae33ad190a3f029bc625525a547b50dee532a0ab4137f98efc3d8f84b6a1216d','geography':'08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7'}
    assert hashes==expected, 'Frozen input mismatch'
    roster=set(paths['roster'].read_text().splitlines())
    flora=pd.read_csv(paths['occurrences'],usecols=['island_id','species'],dtype=str)
    flora=flora[flora.island_id.isin(roster)]
    assert (len(flora),flora.island_id.nunique())==(1037175,4379)
    assert not flora.duplicated(['island_id','species']).any()
    geo=pd.read_csv(paths['geography'],usecols=['island_id','analysis_regime'],dtype=str)
    valid={'white','yellow_orange','green_brown_inconspicuous','red_pink','blue_purple'}
    rows=[]
    regions=['northern_midlatitude','northern_high_latitude','tropical','southern_extratropical']
    for scope in ['All','Direct + source']:
        state=pd.DataFrame(json.loads(paths[scope].read_text()))
        a=state[state.trait_name.eq('flower_primary_color')].copy()
        assert not a.accepted_species.duplicated().any(), 'One colour signature per species required'
        a=a[a.canonical_signature.map(lambda v:set(v.split('|'))<=valid)].copy()
        a['white_only']=a.canonical_signature.eq('white').astype(int)
        a['white_any']=a.canonical_signature.map(lambda v:'white' in v.split('|')).astype(int)
        h=flora.merge(a[['accepted_species','white_only','white_any']],left_on='species',right_on='accepted_species',validate='many_to_one').groupby('island_id').agg(n=('white_only','size'),white_only=('white_only','mean'),white_any=('white_any','mean')).reset_index().merge(geo,on='island_id',validate='one_to_one')
        for min_n in [5,10,20]:
            for region in regions:
                d=h[(h.analysis_regime==region)&(h.n>=min_n)]
                rows.append({'scope':scope,'region':region,'minimum_species':min_n,'islands':len(d),'classifiable_pairs':int(d.n.sum()),'white_only_mean':float(d.white_only.mean()),'white_any_mean':float(d.white_any.mean())})
    out={'definition':'Equal-island mean of within-island colour proportions, valid named colour signatures only; no model adjustment. White-only = exact white; white-any = includes white. Regions use frozen analysis_regime.','primary_minimum_species':10,'hashes':hashes,'rows':rows}
    (Path(__file__).resolve().parent/'results/white_colour_v9.json').write_text(json.dumps(out,indent=2)+'\n')
    for r in rows:
        if r['minimum_species']==10:print(r)
if __name__=='__main__':main()
