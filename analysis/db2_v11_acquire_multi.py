import pathlib as P, requests, concurrent.futures as C, json, hashlib
R=P.Path('private_sources');R.mkdir(exist_ok=True);O=P.Path('audit');O.mkdir(exist_ok=True)
urls={
'balsam_thesis':'https://sissilozadagobilard.com/wp-content/uploads/2021/01/masterarbeit_sissi_lozada.pdf',
'balsam_article':'https://sissilozadagobilard.com/wp-content/uploads/2021/01/lozada-gobilard_et_al_2018_plant_biology.pdf',
'balsam_wiley_alt':'https://onlinelibrary.wiley.com/action/downloadSupplement?doi=10.1111%2Fplb.12905&file=plb12905-sup-0001-Supinfo.docx',
'balsam_figshare':'https://api.figshare.com/v2/articles?resource_doi=10.1111/plb.12905',
'balsam_crossref':'https://api.crossref.org/works/10.1111/plb.12905',
'galapagos':'https://www.ebi.ac.uk/europepmc/webservices/rest/MED/22847054/fullTextXML',
'galapagos_pmc':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3489146/fullTextXML',
'caatinga':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC2803361/fullTextXML',
'earina':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4242302/fullTextXML',
'abolboda':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3064540/fullTextXML',
'jumellea':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4934390/fullTextXML',
'burli':'https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.mw6m90658',
'redqueen':'https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.73n5tb3c9',
'meyer':'https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.cc2fqz6hr',
'razan':'https://static-content.springer.com/esm/art%3A10.1038%2Fncomms13313/MediaObjects/41467_2016_BFncomms13313_MOESM1062_ESM.xlsx',
'discovery':'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%28%22breeding%20systems%22%20OR%20%22autonomous%20self-pollination%22%29%20AND%20%28%22species%22%20AND%20%22pollination%20treatments%22%29%20AND%20OPEN_ACCESS%3AY&format=json&pageSize=100',
}
def get(k,u):
 try:
  r=requests.get(u,timeout=(15,55),headers={'User-Agent':'Mozilla/5.0'});b=r.content;ct=r.headers.get('Content-Type','');valid=r.ok and (b.startswith((b'%PDF',b'PK',b'<?xml',b'<article',b'{',b'[')) or 'json' in ct)
  if valid:(R/(k+'.bin')).write_bytes(b)
  return k,dict(status=r.status_code,bytes=len(b),ct=ct,valid=valid,sha256=hashlib.sha256(b).hexdigest() if valid else None)
 except Exception as e:return k,dict(error=str(e))
with C.ThreadPoolExecutor(max_workers=8) as e: results=dict(e.map(lambda x:get(*x),urls.items()))
# Dryad API files for accessible datasets; download only open API routes.
for k in ('burli','redqueen','meyer'):
 p=R/(k+'.bin')
 if not p.exists():continue
 try:
  a=json.loads(p.read_bytes()); link=a['_links']['stash:version']['href']; v=requests.get('https://datadryad.org'+link if link.startswith('/') else link,timeout=30).json();f=v['_links']['stash:files']['href']; files=requests.get('https://datadryad.org'+f if f.startswith('/') else f,timeout=30).json();(R/(k+'_files.json')).write_text(json.dumps(files))
  for item in files.get('_embedded',{}).get('stash:files',[]):
   name=item.get('path',''); h=item.get('_links',{}).get('stash:download',{}).get('href','')
   if h and name.lower().endswith(('.csv','.xlsx','.md','.txt')) and item.get('size',0)<15000000:
    kk=k+'_'+P.Path(name).name;_,results[kk]=get(kk,'https://datadryad.org'+h if h.startswith('/') else h)
 except Exception as e:results[k+'_files']={'error':str(e)}
(O/'receipt.json').write_text(json.dumps(results,indent=2))
