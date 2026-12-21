import csv
def read(f):
    with open(f+'.csv') as s:
        return list(csv.DictReader(s))
z=read('guild_counts')
assert len(z)==188
assert sorted((int(x['bees'])+int(x['flies']),int(x['other_records'])) for x in z)==sorted((int(x['focal']),int(x['other'])) for x in read('insect_counts'))
panels={(x['scope'],x['comparison'],x['panel']):x for x in read('guild_support')}
results=read('guild_results')
for x in results:
    p=panels[x['scope'],x['comparison'],x['panel']]
    assert int(p['islands'])>=20 and p['islands']==x['islands']
    assert int(p['blocks'])>=8 and min(int(p['left_species']),int(p['right_species']))>=3
    assert abs(float(x['observed'])-float(x['expected'])-float(x['excess']))<1e-5
    assert 0<float(x['perm_p'])<=1 and int(x['active_strata'])>0
for sc in ['all','direct']:
    for ref in ['SC','guild']:
        for panel in ['ratio','traits','interaction','interaction_adjusted']:
            assert sum((x['scope'],x['comparison'],x['panel'],x['reference'])==(sc,'majority3',panel,ref) for x in results)==1
print(len(results),'coefficients checked')
