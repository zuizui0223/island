"""Integrity/consistency tests for anonymous local outputs; NOT a private rerun."""
import argparse,gzip,json,pathlib,hashlib,math
R=pathlib.Path(__file__).resolve().parent/'results'
def load(n):return json.loads(gzip.decompress((R/n).read_bytes()))
def verify(m):
    if m.get('status')!='fit':return
    models=m.get('models',[])
    slopes={(a['response'],a['predictor']):a['beta'] for a in models if a['type']=='slope'}
    for a in models:
        assert math.isfinite(a['beta'])
        for k in ['p','p_holm_paired','p_holm_all_primary']:
            if k in a:assert 0<=a[k]<=1
        if a['type']=='paired_difference':
            y,z=a['response'].split(' minus ')
            expected=slopes[y,a['predictor']]-slopes[z,a['predictor']]
            assert abs(a['beta']-expected)<1e-8
    assert m['n']>=200
def main(a):
    r=json.loads((R/'receipt.json').read_text());j=load('joint_traits.json.gz');k=load('biotic_extension.json.gz')
    assert r['full_recovery_receipt.json']=={'source_universe':103,'exact_archives':103,'verified_original_rows':120388699,'unique_GBIF_records':43422124,'unique_species_island_cells':21716129}
    assert j['sealed_sha256']==r['sealed_sha256'] and j['source_run']==k['source_run']==52517767112
    if a.retrieved:
        p=pathlib.Path(a.retrieved)
        assert hashlib.sha256((p/'derived_centroids.sealed').read_bytes()).hexdigest()==r['sealed_sha256']
        for n in ['full_recovery_receipt.json','centroid_receipt.json']:assert json.loads((p/n).read_text())==r[n]
    assert len(j['panels'])==53 and j['primary_contrast_family_size']==252
    for p in j['panels']:
        for v in p['tests'].values():
            for m in v.values():
                assert m['n']<=p['support']['island_genus_rows']
                verify(m)
    p=next(p for p in j['panels'] if p['primary'] and p['axis']=='pollination')
    assert p['tests']['global']['raw']['n']==943
    for p in k['panels']:
        for m in p['exact_primary'].values():verify(m)
        for s in p['leave_longitude_sector_out']:
            for n in ['raw','excess']:verify(s[n])
        for v in p['background_guild_fit'].values():
            for m in v.values():verify(m)
    print('PASS frozen source receipt, 53 anonymous panels, all paired-slope identities and support bounds')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--retrieved');main(p.parse_args())
