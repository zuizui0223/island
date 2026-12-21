"""Normalize pinned measured morphology; exact binomials, no genus imputation."""
import re,json,zipfile,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np,pandas as pd
def name(x):
    s=str(x).lower().replace('_',' ').strip()
    return s if re.fullmatch(r'[a-z][a-z-]+ [a-z][a-z-]+',s) and s.split()[1] not in ('sp','spp','cf','aff','indet') else None
def resolve(data,col,ratio=1.5,allow_zero=False):
    d=pd.DataFrame(data,columns=['name','value','source']);d=d.dropna(subset=['name']);d.value=pd.to_numeric(d.value,errors='coerce');d=d[np.isfinite(d.value)&(d.value.ge(0) if allow_zero else d.value.gt(0))]
    q=d.groupby(['name','source']).value.median().groupby('name').agg(['min','max','median'])
    keep=(q['max']<=ratio*q['min']) | ((q['max']-q['min'])<=.5)
    return q.loc[keep,'median'].rename(col)
def parse(root):
    root=Path(root);tube=[];sym=[];mouth=[];it=[];bl=[];sources={}
    k=pd.read_csv(root/'keasar.csv',encoding='latin1');r=(root/'keasar_units.R').read_text(errors='replace');assert any(re.search(r'\bmm\b|millimet',x,re.I) and re.search(r'tube|length|corolla',x,re.I) for x in r.splitlines())
    for x in k.itertuples(index=False):
        p=name(x.Species)
        if p and p.split()[0]==str(x.Genus).lower() and pd.notna(x.Source) and str(x.Source).strip():
            tube.append((p,x.Tube_length,'keasar'))
            s=str(x.Symmetry).lower()
            if s in ('radial','bilateral','actinomorphic','zygomorphic'):sym.append((p,0 if s in ('bilateral','zygomorphic') else 1))
    with zipfile.ZipFile(root/'flores.zip') as z:f=pd.read_csv(z.open('Data/0_Raw_data.csv'))
    for x in f.itertuples(index=False):
        p=name(x.species)
        if p and p==name(x.species_name_reference) and p.split()[0]==str(x.genus).lower() and pd.notna(x.corolla_references) and str(x.corolla_unit).strip().lower()=='mm':
            vals=pd.to_numeric(pd.Series([x.corolla,x.corolla_MIN,x.corolla_MAX]),errors='coerce').dropna()
            if len(vals) and (pd.notna(x.corolla) or len(vals)>=2) and vals.min()>=0 and (vals.max()<=1.5*vals.min() or vals.max()-vals.min()<=.5):tube.append((p,vals.median(),'flores'))
    t=pd.read_csv(root/'tropical.csv',sep=';',decimal=',');assert len(t)==106 and t.num.sum()==897
    for x in t.itertuples(index=False):
        p=name(x.species)
        if p and p.split()[0]==str(x.genus).lower() and x.num>=1:
            mouth.append((p,x.mean_PB,'tropical'));it.append((p,x.mean_IT,'tropical'))
    t=pd.read_csv(root/'tongue.csv')
    for x in t.itertuples(index=False):
        p=name(str(x.genus)+' '+str(x.species))
        mouth.append((p,x.mean_tongue_length_mm,'cariveau_melin'));it.append((p,x.IT,'cariveau_melin'))
    t=pd.read_csv(root/'body.csv')
    for x in t.itertuples(index=False):
        p=name(x.Species)
        if p and p.split()[0]==str(x.Genus).lower():it.append((p,x.IT,'kendall'));bl.append((p,x.BL,'kendall'))
    t=pd.read_csv(root/'hawkmoth.csv')
    for x in t.itertuples(index=False):mouth.append((name(x.species),x.proboscis_mm,'hawkmoth'))
    x=ET.parse(root/'skippers.xml')
    for tr in x.findall('.//table-wrap//tr')[1:]:
        c=[''.join(a.itertext()).strip() for a in tr];italic=tr.findall('.//italic')
        if len(c)!=5 or not italic:continue
        p=name(italic[0].text)
        if not p:continue
        try: bl.append((p,float(c[2].split()[0]),'skipper'));mouth.append((p,float(c[3].split()[0]),'skipper'))
        except ValueError:pass
    # EuPollTrait measured body lengths only. Its tongue values are explicitly
    # estimated from ITD and NOT treated as observed mouthparts.
    with zipfile.ZipFile(root/'eupolltrait.zip') as z:
        fn=next(n for n in z.namelist() if n.endswith('/trait_data_input.csv'))
        t=pd.read_csv(z.open(fn),encoding='latin1',low_memory=False)
    for x in t[['Genus_and_species','Body_length_(mm,_raw_data)']].itertuples(index=False,name=None):
        p=name(x[0]);bl.append((p,x[1],'eupolltrait'))
    t=resolve(tube,'tube',allow_zero=True);m=resolve(mouth,'mouth');i=resolve(it,'itd');b=resolve(bl,'body')
    s=pd.DataFrame(sym,columns=['name','sym']).groupby('name').sym.agg(['min','max']);s=s.loc[s['min'].eq(s['max']),'min'].rename('sym')
    v=pd.concat([m,i,b],axis=1);plants=pd.concat([t,s],axis=1)
    counts={'tube':len(t),'external_symmetry':len(s),'mouth':len(m),'itd':len(i),'body':len(b),'mouth_and_size':int((v.mouth.notna()&(v.itd.notna()|v.body.notna())).sum())}
    return plants,v,counts
if __name__=='__main__':
 import sys
 p,v,c=parse(sys.argv[1]);print(json.dumps(c));print(p.describe());print(v.describe())
