import pandas as pd,numpy as np,hashlib
from pathlib import Path
# Goulson et al. Table 1, mm. Skip unclear printed name.
bomb=dict(bohemicus=7,campestris=6.9,distinguendus=11,hortorum=12.7,humilis=7.9,hypnorum=6.4,jonellus=4.8,lapidarius=7,lucorum=6.1,magnus=7.1,pascuorum=8.4,pratorum=5.8,pyrenaeus=6.1,quadricolor=6.6,ruderarius=8.4,ruderatus=11.9,rupestris=7,soroeensis=6.2,sylvestris=6.6,terrestris=6.3,veteranus=8.3,wurflenii=7.5)
# Gilbert Table 1, log head width plus log relative proboscis. No genus-only rows.
flies="""Syrphus ribesii .5635 -.0257
Metasyrphus corollae .4829 .0154
Scaeva pyrastri .6425 -.0244
Leucozona lucorum .5416 .1504
Episyrphus balteatus .4843 -.0234
Sphaerophoria scripta .3747 .1618
Melanostoma mellinum .3139 -.0261
Melanostoma scalare .3464 -.0180
Platycheirus albimanus .3802 .1525
Platycheirus clypeatus .3617 -.0374
Platycheirus manicatus .4425 .2468
Platycheirus peltatus .4314 .1929
Platycheirus scutatus .3385 .1284
Pipiza austriaca .4065 -.1012
Cheilosia pagana .3345 .1017
Rhingia campestris .5051 .5173
Ferdinandea cuprea .5211 .0598
Volucella bombylans .6721 .2211
Xylota segnis .4757 -.0624
Xylota sylvarum .5763 -.0605
Syritta pipiens .3222 .2143
Helophilus pendulus .5786 .1695
Eristalis arbustorum .5899 .1449
Eristalis intricarius .6848 .1425
Eristalis nemorum .6170 .1662
Eristalis pertinax .6839 .1249
Eristalis tenax .7226 .1667
Myathropa florea .6294 .1110"""
fly={g+' '+s:10**(float(a)+float(b)) for g,s,a,b in map(str.split,flies.splitlines())}
assert hashlib.sha256(Path('bee.csv').read_bytes()).hexdigest()=='1121e2f651dac3a95f70236d32f3979270a6f45c1600827a6d9d38edc61e780c'
d=pd.read_csv('bee.csv',sep=';',decimal=',')
d=d[(d.family=='Apidae')&d.species.str.fullmatch('[A-Z][a-z]+ [a-z-]+')&~d.species.str.endswith((' sp',' spp'))&~d.species.duplicated(False)&(d.num>0)&(d.mean_PB>0)]
bee={'Bombus '+s:v for s,v in bomb.items()}
bee.update(d.set_index('species').mean_PB.to_dict())
traits={'fly':fly,'apidae':bee,'moth':pd.read_csv('feeding_proboscis_cc0.csv').set_index('species').proboscis_mm.to_dict()}
bee['Apis mellifera']=4.335714285714286
