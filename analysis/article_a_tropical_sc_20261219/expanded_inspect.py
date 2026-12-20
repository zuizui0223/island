import urllib.request,json, pathlib, hashlib,csv,io,zipfile,xml.etree.ElementTree as ET
def get(url):
    req=urllib.request.Request(url,headers={'User-Agent':'island-pollination-research/1.0'})
    with urllib.request.urlopen(req,timeout=45) as r:return r.read()
for id in [16160265,16337136]:
    d=json.loads(get(f'https://api.figshare.com/v2/articles/{id}'))
    print('LICENSE',d.get('license'),d.get('metadata_reason'),d.get('is_public'))
    for f in d['files']:
        print('FILEMETA',f);u=f.get('downloadUrl') or f.get('download_url') or 'https://api.figshare.com/v2/file/download/'+str(f['id']);data=get(u); print('DATA',f['name'],len(data),hashlib.sha256(data).hexdigest())
        if f['name'].endswith('.csv'):
            reader=csv.reader(io.StringIO(data.decode('utf-8-sig'))); header=next(reader)
            print('HEADER',header)
            for i,r in enumerate(reader):
                if i<4:print('ROW',r)
            print('TOTAL',i+1)
        elif f['name'].endswith('.docx'):
            x=ET.fromstring(zipfile.ZipFile(io.BytesIO(data)).read('word/document.xml'))
            ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
            for para in x.findall('.//w:p',ns):
                print('META',''.join(t.text or '' for t in para.findall('.//w:t',ns)))
