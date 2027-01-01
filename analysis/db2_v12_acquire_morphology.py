import requests, pathlib as P, hashlib, json, concurrent.futures as C, zipfile
R=P.Path('private_sources');R.mkdir(exist_ok=True);O=P.Path('audit');O.mkdir(exist_ok=True)
u={
 'fna':'https://files.worldfloraonline.org/files/eFloras/FNA/FNA.zip',
 'foc':'https://files.worldfloraonline.org/files/eFloras/Flora_Of_China/Flora_Of_China.zip',
 'fop':'https://files.worldfloraonline.org/files/MBG/Flora_of_Pakistan/Flora_of_Pakistan.zip',
 'qinghai_supp':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10435910/supplementaryFiles',
 'qinghai_xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10435910/fullTextXML',
 'qinghai_elsevier':'https://ars.els-cdn.com/content/image/1-s2.0-S2468265923000513-mmc1.xlsx',
 'qinghai_elsevier2':'https://ars.els-cdn.com/content/image/1-s2.0-S2468265923000513-mmc1.docx',
 'convolv_supp':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10503090/supplementaryFiles',
 'convolv_xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10503090/fullTextXML',
 'flores':'https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.djh9w0w29',
 'flores_doi':'https://datadryad.org/stash/share/pYjuf_kRaA0N9Lw25svZa_rnQ_mENllyQAC2rkXicEI',
 'pladias':'https://pladias.cz/en/download/features',
 'gobotany_sitemap':'https://gobotany.nativeplanttrust.org/sitemap.txt',
}
def get(k,url):
 try:
  r=requests.get(url,timeout=(15,120),headers={'User-Agent':'Island trait research/1.0'});b=r.content
  if r.ok:
   (R/(k+'.bin')).write_bytes(b)
  result=dict(status=r.status_code,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),url=r.url,content_type=r.headers.get('Content-Type'))
  if r.ok and zipfile.is_zipfile(R/(k+'.bin')):result['members']=zipfile.ZipFile(R/(k+'.bin')).namelist()[:50]
  return k,result
 except Exception as e:return k,dict(error=str(e))
with C.ThreadPoolExecutor(max_workers=8) as e: results=dict(e.map(lambda v:get(*v),u.items()))
try:
 j=json.loads((R/'flores.bin').read_bytes());link=j['_links']['stash:version']['href'];v=requests.get(requests.compat.urljoin('https://datadryad.org',link),timeout=30).json()
 f=requests.get(requests.compat.urljoin('https://datadryad.org',v['_links']['stash:files']['href']),timeout=30).json()
 (R/'flores_files.json').write_text(json.dumps(f))
 for item in f.get('_embedded',{}).get('stash:files',[]):
  h=item.get('_links',{}).get('stash:download',{}).get('href','')
  if h and item.get('size',0)<15000000:
   k='flores_'+P.Path(item['path']).name;_,results[k]=get(k,requests.compat.urljoin('https://datadryad.org',h))
except Exception as e:results['flores_files']={'error':str(e)}
(O/'receipt.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
