"""Derive within-study normalized pollination contributions from public Page/Nicholson data."""
import urllib.request,hashlib,io,json,csv,collections,math
URL='https://ndownloader.figshare.com/files/30155367'
with urllib.request.urlopen(URL,timeout=60) as r:data=r.read()
assert hashlib.sha256(data).hexdigest()=='e28ebe99e0dfb27b73fbe6638e568bf98fa95b92c920e1d3d981e8eaea27519a'
d=list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))
def num(x):
    try:
        v=float(x);return v if math.isfinite(v) else None
    except (TypeError,ValueError):return None
print('TOTAL',len(d),'PLANTS',len(set(r['plant.species'] for r in d)))
print('METRICS',json.dumps(collections.Counter(r['effectiveness.metric'] for r in d)))
groups=collections.defaultdict(list)
for r in d:
    lat=num(r['latitude']);lon=num(r['longitude'])
    if lat is None or lon is None or lat<=0 or r['plant.native.status'].lower()!='native':continue
    e=num(r['effectiveness.average']);v=num(r['visit.value'])
    if e is None or e<0:continue
    key=tuple(r[k] for k in ['studyID','study.year','latitude','longitude','plant.species','crop','effectiveness.metric','effectiveness.average.units','visit.metric'])
    groups[key].append((r['pollinator.taxon'],r['pollinator.group'],e,v))
print('GROUPS',len(groups))
for key,g in groups.items():
    vals=collections.defaultdict(list)
    for tax,grp,e,v in g:vals[(tax,grp)].append((e,v))
    if len(vals)<2:continue
    w=[]
    complete=all(v is not None and v>=0 for _,_,_,v in g)
    for (tax,grp),a in vals.items():
        e=sum(x[0] for x in a)/len(a)
        iv=sum(x[0]*x[1] for x in a)/len(a) if complete else 0
        w.append((tax,grp,e,iv))
    s=sum(x[2] for x in w);t=sum(x[3] for x in w)
    if s<=0:continue
    # No raw outcome/visit values or private data redistributed.
    record={'study':key[0],'year':key[1],'lat':round(float(key[2]),3),'lon':round(float(key[3]),3),'plant':key[4].replace('_',' '),'crop':key[5],'metric':key[6],'units':key[7],'visit_metric':key[8],'weights':[[x[0],x[1],round(x[2]/s,8),round(x[3]/t,8) if complete and t>0 else None] for x in w]}
    print('POLLINATION_DERIVED '+json.dumps(record,separators=(',',':')))
