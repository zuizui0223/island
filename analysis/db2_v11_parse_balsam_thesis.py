import re,pandas as pd,pathlib,json
p=pathlib.Path('run21')
txt=(p/'balsam_thesis.txt').read_text()
lines=txt[txt.index('Table A.5: Longevity'):].replace('\x1d','fl').splitlines()
# table spans exactly three pages; the detached names from layout are mapped by adjacent accession.
rows=[]
for raw in lines:
 s=raw.strip().replace('\x1d','fl').replace('\x16\x16','UNK')
 m=re.match(r'^(I\.\s+.+?|Hydrocera\s+.+?)\s{2,}(\d+)?\s+.*?\s(AS|FX|X|UNK)\s*(.*)$',s)
 if not m:
  for accession,name in [('28424','I. catati'),('36651','I. mishmiensis'),('16583','I. stuhlmanii')]:
   if s.startswith(accession+' '):
    m=re.match(r'^(.*?)\s(AS|FX|X|UNK)\s*(.*)$',s)
    if m:rows.append((name,accession,m[2],m[3],raw))
  continue
 rows.append((m[1],m[2] or '',m[3],m[4],raw))
 if s.startswith('Hydrocera'):break
out=[]
for name,acc,cls,tail,raw in rows:
 tok=tail.split();auto=selfv=an=sn=None
 # n fruit fallen percentage quadruples, check arithmetic and percentage rounding.
 def block(t):
  if len(t)!=4 or not all(q.isdigit() for q in t):return None,None
  n,f,fail,pct=map(int,t)
  if n>0 and f+fail==n and abs(100*f/n-pct)<=1.01:return n,pct
  return None,None
 an,auto=block(tok[:4]);sn,selfv=block(tok[4:8])
 # exact names only; author thesis morphotypes, cf. accessions and ambiguous subspp retained, not coded
 name=name.replace('I. ','Impatiens ',1)
 if name=='Hydrocera triflora':pass
 good=bool(re.fullmatch(r'(Impatiens|Hydrocera) [a-z][a-z-]+',name)) and 'spec' not in name
 sv=av=''
 if good:
  if selfv is not None and selfv>=20 and sn>=3:sv='SC'
  if auto is not None and auto>=50:av='autonomous';sv='SC' if selfv is not None and selfv>0 or cls=='AS' else sv
  if auto==0 and selfv is not None and selfv>0:av='absent'
  # no outcross viability control for X: not equivalent to proven SI.
 out.append(dict(source='balsam_A5',species=name,accession=acc,author_class=cls,auto=auto,self=selfv,cross=None,n_auto=an,n_self=sn,n_cross=None,sc_state=sv,auto_state=av,exact_name=good,raw=raw))
d=pd.DataFrame(out);d.to_csv(p/'balsam_A5.tsv',sep='\t',index=False)
print('A5 rows',len(d),'valid auto',d.auto.notna().sum(),'valid self',d['self'].notna().sum(),'named',d.exact_name.sum());print(d[['species','accession','author_class','auto','self','sc_state','auto_state']].to_string(index=False))
