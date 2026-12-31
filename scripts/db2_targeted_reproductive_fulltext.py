"""Second-pass OA article discovery and exact-species evidence windows."""
import concurrent.futures as F,collections as C,json,pathlib as P,re,sys,hashlib,xml.etree.ElementTree as ET
import requests
from urllib.parse import quote
target,out,work=map(P.Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
names=target.read_text().splitlines(); names_l={n.lower():n for n in names}
namepat=re.compile(r'(?<![\w-])(?:'+'|'.join(map(re.escape,names))+r')(?![\w-])',re.I)
pat=re.compile(r'self[- ](?:incompatib|compatib|pollinat|fertil|steril)|autonomous self|autogam|apomix|cleistogam|outcrossing rate|pollinator exclusion|bagged flower|breeding system|mating system',re.I)
terms=['self-compatible','self-incompatible','autonomous selfing','self-pollination','pollinator exclusion','bagged flowers','breeding system','mating system','autogamy']
def search(group):
 q='OPEN_ACCESS:Y AND ('+' OR '.join('"'+x+'"' for x in group)+') AND ('+' OR '.join('TITLE_ABS:"'+x+'"' for x in terms)+')'
 try:
  r=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',params=dict(query=q,format='json',resultType='core',pageSize=100),timeout=50);r.raise_for_status();j=r.json()
  return j.get('hitCount',0),j.get('resultList',{}).get('result',[]),None
 except Exception as e:return 0,[],str(e)
groups=[names[i:i+10] for i in range(0,len(names),10)]
with F.ThreadPoolExecutor(max_workers=5) as p:res=list(p.map(search,groups))
papers={x['pmcid']:x for _,rows,_ in res for x in rows if x.get('pmcid')}
def score(x):
 t=re.sub('<[^>]+>','',x.get('title') or '')
 a=re.sub('<[^>]+>','',x.get('abstractText') or '')
 return (not bool(namepat.search(t)),not bool(pat.search(t)),not bool(namepat.search(a)))
q=sorted(papers.values(),key=score)[:300]
def txt(e):return ' '.join(''.join(e.itertext()).split())
def one(x):
 pmc=x['pmcid']
 try:
  base='https://pmc-oa-opendata.s3.amazonaws.com/'
  r=requests.get(base,params={'list-type':'2','prefix':pmc},timeout=20);r.raise_for_status()
  keys=[y.text for y in ET.fromstring(r.content).findall('.//{*}Contents/{*}Key') if y.text and re.fullmatch(re.escape(pmc)+r'(?:\.\d+)?\.(?:xml|nxml)',y.text.rsplit('/',1)[-1],re.I)]
  if not keys:return 'no_xml',[]
  k=sorted(keys,key=lambda x:tuple(int(y) for y in re.findall(r'\d+',x)),reverse=True)[0]
  r=requests.get(base+quote(k,safe='/'),timeout=35);r.raise_for_status();root=ET.fromstring(r.content);sha=hashlib.sha256(r.content).hexdigest()
  out=[];seen=set()
  for e in root.findall('.//abstract')+root.findall('.//body//p')+root.findall('.//body//table-wrap'):
   t=txt(e)
   for m in namepat.finditer(t):
    n=names_l[m.group().lower()]
    for v in pat.finditer(t):
     if abs(m.start()-v.start())>420:continue
     lo=max(0,min(m.start(),v.start())-170);hi=min(len(t),max(m.end(),v.end())+250)
     window=t[lo:hi];key=(n,window)
     if key in seen:continue
     seen.add(key);out.append(dict(species=n,pmcid=pmc,doi=x.get('doi'),title=x.get('title'),evidence_window=window,xml_sha256=sha))
  return 'retrieved',out
 except Exception as e:return 'error:'+type(e).__name__,[]
with F.ThreadPoolExecutor(max_workers=8) as p:result=list(p.map(one,q))
rows=[x for _,r in result for x in r];(work/'fulltext_candidates.json').write_text(json.dumps(rows))
receipt={'target_species':len(names),'search_groups':len(groups),'successful_groups':sum(e is None for _,_,e in res),'group_hits_sum':sum(h for h,_,_ in res),'truncated_groups':sum(h>len(r) for h,r,_ in res),'unique_pmc_candidates':len(papers),'retrieval_attempts':len(q),'retrieval':dict(C.Counter(s for s,_ in result)),'windows':len(rows),'species':len(set(x['species'] for x in rows)),'candidate_papers':len(set(x['pmcid'] for x in rows)),'status':'review queue only'}
(out/'targeted_fulltext_census.json').write_text(json.dumps(receipt,indent=2));print(receipt)
