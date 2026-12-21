"""Recompute support, detection rates and effort-standardized non-detection."""
import csv, math, statistics, sys
def miss(n,k,m):
    if n<m:return None
    return math.prod(max(0,n-k-j)/(n-j) for j in range(m))
def group(n):
    return 'none' if n==0 else '1-9' if n<10 else '10-99' if n<100 else '100+'
def compute(rows):
    assert len(rows)==188
    for r in rows:
        assert r['families']<=r['other']<=r['insects']-r['focal']
        assert 0<=r['identified']<=r['old_focal']
    result=[]
    for name in ['none','1-9','10-99','100+','all']:
        z=[r for r in rows if name=='all' or group(r['other'])==name]
        zeros=[r for r in z if r['identified']==0]
        result.append([name,len(z),len(zeros),sum(r['focal']==0 for r in z),
                       sum(r['years']>=3 and r['families']>=5 for r in zeros),
                       sum(r['focal']!=r['old_focal'] for r in z)])
    print('Other insect records, islands, no species ID, no focal family, repeated & diverse background among no IDs, count changes')
    for row in result:print(*row)
    assert sum(r[2] for r in result[:-1])==result[-1][2]==117
    for m in [10,50,100]:
        x=[miss(r['other']+r['focal'],r['focal'],m) for r in rows if r['other']+r['focal']>=m]
        print('Records, islands, mean probability of zero focal records:',m,len(x),statistics.mean(x))
    return result
if __name__=='__main__':
    with open('insect_counts.csv') as f:
        rows=[{k:int(v) for k,v in r.items() if k!='overlap'} for r in csv.DictReader(f)]
    result=compute(rows)
    with open('effort_bins.csv','w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow('other_records islands no_species_id no_family diverse_repeat_no_id changes'.split())
        writer.writerows(result)
    # Pairwise discrimination by non-target record volume, without training.
    pos=[r['other'] for r in rows if r['identified']>0]
    neg=[r['other'] for r in rows if r['identified']==0]
    print('Descriptive AUC for identification from background record count:',
          sum((a>b)+0.5*(a==b) for a in pos for b in neg)/(len(pos)*len(neg)))
    print('Median other records for identified and unidentified:',statistics.median(pos),statistics.median(neg))
