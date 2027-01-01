import pathlib as P,json,requests,concurrent.futures as cf,time,hashlib
R=P.Path('private_sources');R.mkdir(exist_ok=True)
D=P.Path('audit');D.mkdir(exist_ok=True)
def tax(n):
 try:
  r=requests.get('https://api.gbif.org/v1/species/match',params={'name':n,'kingdom':'Plantae','strict':'true'},timeout=25);r.raise_for_status()
  a=r.json();b={}
  if a.get('matchType')=='EXACT' and a.get('acceptedUsageKey'):
   b=requests.get(f'https://api.gbif.org/v1/species/{a["acceptedUsageKey"]}',timeout=25).json()
  return {'source_name':n,'match':a,'accepted':b}
 except Exception as e:return {'source_name':n,'error':str(e)}
names=json.loads(P.Path('config/db2_v10_multi_taxa.json').read_text())
with cf.ThreadPoolExecutor(max_workers=4) as e:m=list(e.map(tax,names))
(R/'taxon_matches.json').write_text(json.dumps(m))
sources={
'balsam_supp1':'https://onlinelibrary.wiley.com/doi/suppl/10.1111/plb.12905/supinfo/plb12905-sup-0001-Supinfo.doc',
'balsam_supp2':'https://onlinelibrary.wiley.com/doi/suppl/10.1111/plb.12905/supinfo/plb12905-sup-0001-Supinfo.docx',
'meadow':'https://onlinelibrary.wiley.com/doi/suppl/10.1111/plb.13049',
'gesner':'https://gesneriads.info/wp-content/uploads/2019/10/Laurence-Skog-2015-Marten-Rodriguez-et-al.-JE.pdf',
'brom_souza':'https://versieuxlab.wordpress.com/wp-content/uploads/2018/04/souza-et-al-2017-bromeliaceae.pdf',
}
receipts={}
for k,u in sources.items():
 try:
  r=requests.get(u,timeout=(15,45),headers={'User-Agent':'Mozilla/5.0'});ct=r.headers.get('Content-Type','');b=r.content
  ok=r.status_code==200 and (b.startswith(b'%PDF') or b.startswith(bytes.fromhex('d0cf11e0a1b11ae1')) or b.startswith(b'PK'))
  receipts[k]={'status':r.status_code,'content_type':ct,'bytes':len(b),'valid_document':ok}
  if ok:(R/(k+'.bin')).write_bytes(b);receipts[k]['sha256']=hashlib.sha256(b).hexdigest()
 except Exception as e:receipts[k]={'error':str(e)}
(D/'receipt.json').write_text(json.dumps({'targets':len(names),'exact':sum(x.get('match',{}).get('matchType')=='EXACT' for x in m),'sources':receipts},indent=2))
