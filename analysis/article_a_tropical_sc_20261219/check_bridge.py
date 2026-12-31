"""Independently recalculate grouped contrasts and multiplicity corrections."""
import csv,math
def read(f):
    with open(f+'.csv',newline='') as s:return list(csv.DictReader(s))
rows=read('bridge_models')
def get(scope,label,x):
    return next(r for r in rows if (r['test'],r['scope'],r['predictor'])==(label,scope,x))
def family(label,items):
    prev=0
    for i,(name,r) in enumerate(sorted(items,key=lambda pair:float(pair[1]['p']))):
        prev=min(1,max(prev,(len(items)-i)*float(r['p'])))
        print(label,name,r['estimate'],r['p'],round(prev,5))
for scope in ['direct','all']:
    d={int(r['depth']):r for r in read('bridge_depth') if r['scope']==scope}
    def average(ids):
        return sum(float(d[i]['mean'])*int(d[i]['species']) for i in ids)/sum(int(d[i]['species']) for i in ids)
    pairs=[]
    for x,l,r in [('short',[0],[1,2]),('strict',[0],[2]),('short_mid',[0],[1]),('mid_deep',[1],[2])]:
        t=get(scope,'PL_contrast',x)
        assert abs(average(l)-average(r)-float(t['estimate']))<1e-6
        if x!='short':pairs.append((x,t))
    family(scope,pairs)
def select(label,scope,x,y):
    return next(r for r in rows if (r['test'],r['scope'],r['predictor'],r['outcome'])==(label,scope,x,y))
family('three_links',[('visitors',select('visit','direct','short','pair')),('depth_PL',get('direct','PL_Sup','short')),('visitors_PL',select('breadth_Sup','any','pair','pl'))])
for r in rows:
    assert float(r['lo'])<=float(r['estimate'])<=float(r['hi']) and 0<=float(r['p'])<=1
for sub in ['all','depth','depth_pair']:
    n=[int(r['species']) for r in read('bridge_overlap') if r['subset']==sub]
    assert n==sorted(n)
print('Checked',len(rows),'models')
