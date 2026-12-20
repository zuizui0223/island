"""Fetch public Figshare project files and Dryad meta-analysis via documented APIs."""
import json, urllib.request, urllib.parse, pathlib, hashlib, time
p=pathlib.Path('public_pollination');p.mkdir(exist_ok=True)
def fetch(url):
    req=urllib.request.Request(url,headers={'User-Agent':'island-pollination-research/1.0 (public data retrieval)'})
    with urllib.request.urlopen(req,timeout=35) as r: return r.read()
def js(url):return json.loads(fetch(url))
def save(name,data):
    f=p/name;f.write_bytes(data);print('FILE',f.name,len(data),hashlib.sha256(data).hexdigest(),flush=True)
def figshare():
    a=js('https://api.figshare.com/v2/projects/120921/articles?page_size=100')
    print('FIGSHARE ARTICLES',[(x['id'],x['title']) for x in a],flush=True)
    for x in a:
        d=js('https://api.figshare.com/v2/articles/'+str(x['id']))
        print('ARTICLE',d['id'],d.get('doi'),d.get('license'),[(f['name'],f.get('size')) for f in d['files']],flush=True)
        save('figshare_'+str(d['id'])+'.json',json.dumps(d,indent=2).encode())
        license=str(d.get('license',{})).lower()
        if not any(k in license for k in ['cc by','cc0','creative commons','mit','gnu','apache']):continue
        for f in d['files']:
            if f['size']>30_000_000:continue
            save('figshare_'+str(d['id'])+'_'+pathlib.Path(f['name']).name,fetch(f['downloadUrl']))
def dryad(d):
    api='https://datadryad.org/api/v2'
    a=js(api+'/datasets/'+urllib.parse.quote('doi:10.5061/dryad.'+d,safe=''))
    print('DRYAD',d,a.get('title'),a.get('license'),flush=True)
    save('dryad_'+d+'.json',json.dumps(a,indent=2).encode())
    link=a['_links']['stash:version']['href']
    b=js('https://datadryad.org'+link+'/files')
    for f in b['_embedded']['stash:files']:
        print('DRYAD FILE',f['path'],f.get('size'),flush=True)
        if f.get('size',0)>3_000_000:continue
        save('dryad_'+d+'_'+pathlib.Path(f['path']).name,fetch('https://datadryad.org'+f['_links']['stash:download']['href']))
for label,call in [('figshare',figshare),('foldesi',lambda:dryad('05qfttf1n')),('penstemon',lambda:dryad('xpnvx0kwt')),('gallagher',lambda:dryad('D19X0D'))]:
    try:call()
    except Exception as e:print('UNAVAILABLE',label,repr(e),flush=True)
