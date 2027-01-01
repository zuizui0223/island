import json,pathlib as P,collections as C, re,pandas as pd
p=P.Path('run22')
r=json.load(open(p/'go/private_sources/gobotany.json'))
out=[]
def add(x,t,state,fields,derivation):
 out.append(dict(species=x['species'],trait=t,state=state,citation=x['url'],source_sha256=x['sha256'],source_fields=fields,derivation=derivation,reviewed=True))
m={'rotate':'open_radial','campanulate':'bell_campanulate','salverform':'salverform','funnelform':'funnel_trumpet','cylindric':'tubular','urceolate':'urn_urceolate'}
for x in r:
 if x.get('identity')!='exact':continue
 f=x.get('fields',{})
 a=f.get('Flower symmetry',[])
 if len(a)==1:
  y=a[0]; s={'radially symmetrical':'actinomorphic','bilaterally symmetrical':'zygomorphic','asymmetrical':'asymmetric'}
  for term,state in s.items():
   if '('+'the flower is '+term+')' in y:add(x,'floral_symmetry',state,{'Flower symmetry':a},'explicit botanical character')
 a=f.get('Perianth shape',[])
 if len(a)==1:
  for term,state in m.items():
   if a[0].startswith('the perianth is '+term+' ('):add(x,'floral_form',state,{'Perianth shape':a},'explicit botanical character')
 a=f.get('Corolla morphology',[])
 if a==['the flower has two prominent lips']:add(x,'floral_form','bilabiate',{'Corolla morphology':a},'explicit two-lipped corolla')
 # Absence of a fused corolla: not inferred merely from radial symmetry; exclusions for cup/Tube-like shape and reduced flowers.
 fs=f.get('Fusion of sepals and petals',[]);hyp=f.get('Hypanthium',[]);sp=f.get('Nectar spur',[]);pet=f.get('Petal number',[]);pig=f.get('Petal appearance',[]);shape=f.get('Perianth shape',[])
 if fs==['both the petals and sepals are separate and not fused'] and hyp==['the flower does not have a hypanthium'] and sp in (['the flower has no nectar spurs'],['there are no nectar spurs on the flower']) and pet and all(re.fullmatch(r'[1-9]\d*(?:[–-][1-9]\d*)?',v) for v in pet) and pig==['the petals are thin and delicate, and pigmented (colored other than green or brown)'] and (not shape or shape==['NA'] or shape==['the perianth is rotate (platter-shaped, the corolla flattened, circular, with nearly horizontally spreading lobes)']):
  add(x,'tube_depth_class','absent_or_open',{k:f[k] for k in ['Fusion of sepals and petals','Hypanthium','Nectar spur','Petal number','Petal appearance']},'structurally absent fused tube; not a numerical length measurement')
# Individually verified numerical sources
for name,url,bounds in [('Plantago major','https://vicflora.rbg.vic.gov.au/flora/taxon/68b1fb30-e4de-4d17-9b7e-ed332716aabf',[2,2.5]),('Scutellaria galericulata','https://efloras.org/florataxon.aspx?flora_id=5&taxon_id=200020311',[8,10])]:
 out.append(dict(species=name,trait='tube_depth_class',state='shallow' if bounds[1]<=5 else 'intermediate',citation=url,range_mm=bounds,derivation='explicit corolla tube length range within original bin',reviewed=True))
# exclude measurements spanning bands (keep raw evidence only)
out.append(dict(species='Menyanthes trifoliata',trait='tube_depth_class',state='',citation='https://www.fieldguide.mt.gov/speciesDetail.aspx?elcode=PDMNY02010',range_mm=[4,7],derivation='range crosses shallow/intermediate boundary',reviewed=True))
out.append(dict(species='Plantago coronopus',trait='tube_depth_class',state='',citation='https://vicflora.rbg.vic.gov.au/flora/taxon/4ae3dc67-ea4a-412b-bf58-a506292e41f5',range_mm=[1,1.5],derivation='range crosses absent/shallow threshold',reviewed=True))
(p/'reviewed_morphology.json').write_text(json.dumps(out,indent=2));print('rows',len(out),C.Counter(x['trait'] for x in out)); print('tube structural n',sum(x['derivation'].startswith('structurally') for x in out))
