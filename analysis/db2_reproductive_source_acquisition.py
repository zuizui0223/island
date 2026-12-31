import requests,hashlib,json,pathlib,zipfile,io,concurrent.futures
from bs4 import BeautifulSoup
P=pathlib.Path; out=P("audit"); out.mkdir(exist_ok=True); raw=P("private_sources");raw.mkdir(exist_ok=True)
sources={
"dendrobium":"https://maxapress.com/article/doi/10.48130/tp-0025-0019",
"oncidiinae":"https://www.scielo.br/j/abb/a/sM9KqXzy7bjcXtkNyy6m5sF/?ilang=en&lang=en",
"kudo":"https://doi.org/10.1111/1440-1703.12314",
"calceolaria":"https://doi.org/10.3390/plants9101377",
"southern_ocean":"https://academic.oup.com/aobpla/article/doi/10.1093/aobpla/plv095/1800409",
"southern_ocean_epmc":"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.1093/aobpla/plv095&format=json",
"burns":"https://doi.org/10.1111/nph.15935"}
def fetch(item):
    name,url=item
    try:
        r=requests.get(url,timeout=(20,90),headers={"User-Agent":"Island trait research reproducibility audit/1.0"}); b=r.content
        z=dict(source=name,status=r.status_code,sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),url=r.url)
        if r.ok:
            (raw/(name+'.body')).write_bytes(b)
            if name=="southern_ocean_epmc":
                rec=r.json()['resultList']['result']; z['pmcids']=[x.get('pmcid') for x in rec]
                for x in rec:
                    pmc=x.get('pmcid')
                    if not pmc:continue
                    q=requests.get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/supplementaryFiles',timeout=(20,90))
                    z['supplementary_status']=q.status_code
                    if q.ok and zipfile.is_zipfile(io.BytesIO(q.content)):
                        (raw/(name+'_supplement.zip')).write_bytes(q.content)
                        z['supplementary_files']=zipfile.ZipFile(io.BytesIO(q.content)).namelist()
            else:
                soup=BeautifulSoup(b,'html.parser')
                z['table_row_counts']=[len(t.find_all('tr')) for t in soup.find_all('table')]
                z['supplement_link_count']=sum('supp' in str(a.get('href','')).lower() for a in soup.find_all('a',href=True))
        return z
    except Exception as e:return {'source':name,'error':str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:results=list(pool.map(fetch,sources.items()))
(out/'source_acquisition.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
