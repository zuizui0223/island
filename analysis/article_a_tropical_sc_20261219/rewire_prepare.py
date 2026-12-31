"""Create public-source coordinate and focal reach derivative inputs; private trait posterior never committed."""
import numpy as np,pandas as pd,zipfile
from trio_traits import traits
e=pd.read_csv('rodger_eupp.csv.gz',encoding='latin1',usecols=['Pollinator_accepted_name'])
w=pd.read_csv(zipfile.ZipFile('mainland_wol.zip').open('species.csv'))
names=set(e.Pollinator_accepted_name.dropna().str.lower())|set(w.species.dropna().str.lower())
p=np.load('private_reach_expanded.npz')
n=[];a=[];m=[]
for g in ['apidae','fly','moth']:
 meas={k.lower():v for k,v in traits[g].items()}
 for j,t in enumerate(p['names_'+g]):
  t=t.lower()
  if t not in names:continue
  if t.split()[0] in ['acherontia','laothoe','mimas','smerinthus','marumba']:continue
  # Integer reach categories for the same prior posterior, not raw length data.
  n.append(t);a.append(np.clip(np.floor(np.exp(p['primary_'+g][:,j])),0,100).astype('uint8'))
  m.append(np.floor(meas[t]) if t in meas else -1)
assert len(n)==len(set(n))
np.savez_compressed('rewire_reach.npz',names=np.array(n),reach=np.stack(a,axis=1),measured=np.array(m,dtype='int16'))
print('focal exact labels',len(n),'known lengths',sum(np.array(m)>=0))
