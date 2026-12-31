"""Download released v4 flora text collection and profile archive contents.
Only metadata and bounded samples are exported; original full corpus is not republished."""
import collections as C,hashlib,json,pathlib as P,sys,zipfile,io,re,os
import requests
out,work=map(P.Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
receipt={'record':'20027402','doi':'10.5281/zenodo.20027402'}
samples=[]
def inspect(z,label):
 names=z.namelist();files=[x for x in z.infolist() if not x.is_dir()]
 res={'files':len(files),'bytes_uncompressed':sum(x.file_size for x in files),'suffix_counts':dict(C.Counter(P.PurePosixPath(x.filename).suffix.lower() for x in files)),'top_paths':dict(C.Counter(x.filename.split('/')[0] for x in files).most_common(30)),'example_names':[x.filename for x in files[:30]]}
 txt=[x for x in files if P.PurePosixPath(x.filename).suffix.lower() in ('.txt','.tsv','.json','.csv','.xml') and x.file_size>0]
 if txt:
  # spread samples across whole archive, including metadata if present. 1.5KB maximum each.
  ix={int(i*(len(txt)-1)/29) for i in range(min(30,len(txt)))}
  for i in sorted(ix):
   x=txt[i]
   with z.open(x) as f:b=f.read(1500)
   samples.append({'archive':label,'path':x.filename,'sample':b.decode('utf-8',errors='replace')})
 for x in files:
  if P.PurePosixPath(x.filename).suffix.lower()=='.zip' and x.file_size<650_000_000:
   dest=work/('nested_'+str(len(samples))+'.zip')
   with z.open(x) as f,dest.open('wb') as w:
    while b:=f.read(1<<20):w.write(b)
   try:
    with zipfile.ZipFile(dest) as zz:res.setdefault('nested',{})[x.filename]=inspect(zz,label+'/'+x.filename)
   finally:dest.unlink(missing_ok=True)
 return res
try:
 r=requests.get('https://zenodo.org/api/records/20027402',timeout=50);r.raise_for_status(); j=r.json()
 m=j['metadata'];receipt.update(version=m.get('version'),license=m.get('license'),access_right=m.get('access_right'))
 assert m.get('access_right')=='open'
 f=next(x for x in j['files'] if x['key']=='ro-crate.zip');u=f['links']['self'];receipt.update(url=u,expected_size=f['size'],checksum=f['checksum'])
 path=work/'corpus.zip';md5=hashlib.md5();sha=hashlib.sha256();n=0
 with requests.get(u,stream=True,timeout=(30,180)) as r:
  r.raise_for_status()
  with path.open('wb') as w:
   for b in r.iter_content(1<<20):
    if b:w.write(b);md5.update(b);sha.update(b);n+=len(b)
 receipt.update(downloaded_bytes=n,sha256=sha.hexdigest(),md5=md5.hexdigest());assert n==f['size'] and 'md5:'+md5.hexdigest()==f['checksum']
 with zipfile.ZipFile(path) as z:receipt['archive']=inspect(z,'ro-crate.zip')
 path.unlink();receipt['status']='retrieved_and_profiled'
except Exception as e:receipt.update(status='failed',error=type(e).__name__+': '+str(e)[:400])
(work/'corpus_samples.json').write_text(json.dumps(samples,ensure_ascii=False))
(out/'large_flora_profile.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
