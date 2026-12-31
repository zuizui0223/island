import concurrent.futures as cf, requests,json,pathlib,hashlib,zipfile,io,tarfile,re,xml.etree.ElementTree as ET
P=pathlib.Path; out=P('audit');out.mkdir(exist_ok=True); raw=P('private_sources');raw.mkdir(exist_ok=True)
def get(url,name,timeout=60):
    try:
        r=requests.get(url,timeout=(15,timeout),headers={'User-Agent':'Island trait reproducibility check/1.0'})
        b=r.content; result={'url':r.url,'status':r.status_code,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'type':r.headers.get('Content-Type')}
        if r.ok:
            (raw/name).write_bytes(b)
            if zipfile.is_zipfile(io.BytesIO(b)):result['zip_members']=zipfile.ZipFile(io.BytesIO(b)).namelist()[:100]
        return result
    except Exception as e:return {'url':url,'error':str(e)}
def pmc(id):
    result={}
    result['xml']=get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{id}/fullTextXML',id+'.xml')
    result['supplement']=get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{id}/supplementaryFiles',id+'.supp')
    result['oa']=get(f'https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id={id}',id+'.oa.xml')
    if (raw/(id+'.oa.xml')).exists():
        x=ET.parse(raw/(id+'.oa.xml'))
        for i,link in enumerate(x.findall('.//link')):
            href=link.get('href','')
            if href.startswith('ftp://ftp.ncbi.nlm.nih.gov/'):
                href=href.replace('ftp://','https://',1)
            if href.startswith('https://ftp.ncbi.nlm.nih.gov/'):
                result['oa_package_'+str(i)]=get(href,id+f'.oa{i}.tar.gz',90)
    if (raw/(id+'.xml')).exists():
        try:
            x=ET.parse(raw/(id+'.xml')); result['xml_supplements']=[m.attrib for m in x.findall('.//supplementary-material')]
            result['xml_media']=[m.attrib for m in x.findall('.//supplementary-material//media')]
            for i,m in enumerate(x.findall('.//supplementary-material//media')):
                href=m.get('{http://www.w3.org/1999/xlink}href','')
                if href and not '/' in href:
                    result[f'media_{i}']=get(f'https://pmc.ncbi.nlm.nih.gov/articles/{id}/bin/{href}',id+'.media'+str(i)+'_'+href)
        except Exception as e:result['parse_error']=str(e)
    return result
def dryad(doi):
    d=doi.split('/')[-1];r=get('https://datadryad.org/api/v2/datasets/doi%3A'+requests.utils.quote(doi,safe=''),d+'.json')
    result={'metadata':r}
    if (raw/(d+'.json')).exists():
        try:
            j=json.loads((raw/(d+'.json')).read_text());href=j.get('_links',{}).get('stash:download',{}).get('href')
            if href:
                url=requests.compat.urljoin('https://datadryad.org',href);result['archive']=get(url,d+'.zip',90)
            href=j.get('_links',{}).get('stash:version',{}).get('href')
            if href:result['version']=get(requests.compat.urljoin('https://datadryad.org',href),d+'.version.json')
        except Exception as e:result['parse_error']=str(e)
    return result
def match(n):
    try:
        r=requests.get('https://api.gbif.org/v1/species/match',params={'name':n,'kingdom':'Plantae','strict':'true'},timeout=(10,25));r.raise_for_status();d=r.json()
        record={'source_name':n,'match':d}
        if d.get('matchType')=='EXACT' and d.get('confidence',0)>=95 and d.get('rank')=='SPECIES':
            k=d.get('acceptedUsageKey',d.get('usageKey'))
            if k:
                q=requests.get(f'https://api.gbif.org/v1/species/{k}',timeout=(10,25));q.raise_for_status();record['accepted']=q.json()
        return record
    except Exception as e:return {'source_name':n,'error':str(e)}
names=json.loads(P('config/db2_v7_published_source_names.json').read_text())
with cf.ThreadPoolExecutor(max_workers=6) as ex:
    pp={k:ex.submit(pmc,k) for k in ['PMC4583772','PMC11805948']}
    dd={k:ex.submit(dryad,k) for k in ['10.5061/dryad.1888','10.5061/dryad.577q1','10.5061/dryad.89pd54f']}
    mm=list(ex.map(match,names))
    audit={'pmc':{k:v.result() for k,v in pp.items()},'dryad':{k:v.result() for k,v in dd.items()},'taxon':{'queried':len(mm),'accepted':sum('accepted' in m for m in mm),'errors':sum('error' in m for m in mm)}}
(raw/'taxon_matches.json').write_text(json.dumps(mm))
(out/'audit.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
