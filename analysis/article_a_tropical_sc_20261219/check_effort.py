import csv
def read(name):
    with open(name+'.csv',newline='') as f:
        return list(csv.DictReader(f))
def close(x,y):
    assert abs(float(x)-float(y))<1e-5,(x,y)
old={(r['scope'],r['panel'],r['term']):r for r in read('southern')}
new={(r['scope'],r['panel'],r['term']):r for r in read('effort_models')}
support={(r['scope'],r['panel']):r for r in read('effort_panels')}
for s in ['all','direct']:
    for panel,ref in [('base','base'),('noID_base','no_records_base')]:
        for k in ('observed','expected','excess','perm_p'):
            close(new[s,panel,'D'][k],old[s,ref,'D'][k])
for key,r in new.items():
    assert r['islands']==support[key[:2]]['islands']
    close(float(r['observed'])-float(r['expected']),r['excess'])
    assert 0<float(r['perm_p'])<=1
for r in read('insect_counts'):
    assert 0<float(r['overlap'])<=1
bins=read('effort_bins')
close(int(bins[0]['no_species_id'])+int(bins[1]['no_species_id']),support['all','noID_limited']['islands'])
close(sum(int(r['no_species_id']) for r in bins[2:4]),support['all','noID_other10']['islands'])
print('Verified',len(new),'coefficients')
