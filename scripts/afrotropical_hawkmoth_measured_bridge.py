"""Descriptive source-relative hawkmoth trait audit; no island-distance fit or causal claim.
Inputs: Couch et al. 2026 Dryad m37pvmdg3, De Prins et al. 2024 Afromoths v1.23 (CC BY 4.0).
All country/archipelago records are presence-only and native status unresolved.
"""
import argparse,csv,hashlib,io,json,re,zipfile
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np

DRYAD_SHA='7177ac1352ae19a00673f7d1c1c842b833bb12010ba23fee27fe8f36c10da14c'
AFRO_SHA='93fd95b319b5bfb9270654739ec99d8f3ae98e925712a7d292b9b67e00bb046f'
LENGTH='Proboscis_CM_NEW_outgroups_coded_newnames.csv'
FEED='Feeding_Data_SIMMAP_shortnames.csv'
EXPECTED={'CV':10,'KM':37,'MG':75,'MU':14,'RE':18,'SC':14,'ST':19}
# Candidate regional donors, not inferred ancestral populations.
EAST='KE TZ MZ SO'.split(); WEST='SN MR GM GW GN'.split(); GULF='GA CM CG'.split()
REGION={c:EAST for c in ('KM','MG','MU','RE','SC')}; REGION.update(CV=WEST,ST=GULF)
STEPPING={**REGION,'MU':EAST+['MG'],'RE':EAST+['MG','MU'],'SC':EAST+['MG']}
MAINLAND='AO BJ BF BI BW CM CF TD CG CD DJ ER ET GA GM GH GN GW CI KE LS LR MW ML MR MZ NA NE NG RW SN SL SO ZA SS SD SZ TZ TG UG ZM ZW'.split()
NAMES={'madagascar':'MG','comoros':'KM','mauritius':'MU','seychelles':'SC','reunion':'RE','réunion':'RE','mayotte':'YT','sao tome and principe':'ST','são tomé e príncipe':'ST','são tomé and príncipe':'ST','cabo verde':'CV','cape verde':'CV'}

def sha(b): return hashlib.sha256(b).hexdigest()
def readzip(path,expected):
    b=Path(path).read_bytes()
    if sha(b)!=expected: raise ValueError('source hash mismatch: '+str(path))
    z=zipfile.ZipFile(io.BytesIO(b))
    if z.testzip(): raise ValueError('CRC failure')
    return z

def rows(z,f,delim=','):
    return list(csv.DictReader(io.StringIO(z.read(f).decode('utf-8-sig')),delimiter=delim,quoting=csv.QUOTE_NONE if delim=='\t' else csv.QUOTE_MINIMAL))
def name(s,strict=False):
    p=s.replace('_',' ').strip().split()
    if len(p)<2 or (strict and len(p)!=2) or not re.fullmatch('[A-Z][a-z]+',p[0]) or not re.fullmatch('[a-z][a-z-]+',p[1]) or p[1] in {'sp','spp','cf','aff'}: return None
    return ' '.join(p[:2])
def load_afro(z):
    t=rows(z,'taxon.txt','\t'); d=rows(z,'distribution.txt','\t')
    byid={r['taxonID']:r for r in t}
    if len(byid)!=len(t): raise ValueError('duplicate taxonID')
    def ancestry(r):
        seen=set(); p={}
        while r:
            k=r['taxonID']
            if k in seen: raise ValueError('taxonomy cycle')
            seen.add(k)
            p[r['taxonRank'].strip().lower()]=r['scientificName']
            r=byid.get(r['parentNameUsageID'])
        return p
    idname={}; genus={}; sub={}
    for r in t:
        if r['taxonomicStatus'].lower()!='accepted' or r['taxonRank'].lower()!='species': continue
        a=ancestry(r)
        if a.get('family','').split(' ')[0].lower()!='sphingidae': continue
        n=name(r['scientificName'])
        if not n: continue
        if n in genus: raise ValueError('duplicate accepted species')
        idname[r['id']]=n; genus[n]=a.get('genus',n.split()[0]); sub[n]=a.get('subfamily','unresolved')
    if len(idname)!=518: raise ValueError(f'parent accepted roster mismatch {len(idname)}')
    # Accepted-name only primary; synonyms (not misapplied) can be evaluated only when the target is uniquely identified.
    synonyms=defaultdict(set)
    for r in t:
        if r['taxonomicStatus'].lower()!='synonym' or r['taxonRank'].lower()!='species': continue
        accepted=idname.get(r['acceptedNameUsageID']); n=name(r['scientificName'])
        if accepted and n and n not in genus: synonyms[n].add(accepted)
    synonyms={n:next(iter(v)) for n,v in synonyms.items() if len(v)==1}
    inc=defaultdict(set); loc=defaultdict(set); positive=0
    for r in d:
        n=idname.get(r['id']); status=r['occurrenceStatus'].strip().lower()
        if not n or status!='present': continue
        positive+=1; c=r['countryCode'].strip().upper()
        if not c: c=NAMES.get(r['locality'].strip().lower(),'')
        if c: inc[c].add(n)
        if c in EXPECTED: loc[(c,r['locality'])].add(n)
    if positive!=3462 or {c:len(inc[c]) for c in EXPECTED}!=EXPECTED: raise ValueError('distribution parent replay mismatch')
    return genus,sub,synonyms,inc,loc

def load_trait(z,genus,synonyms,alias=False):
    a=rows(z,LENGTH); b=rows(z,FEED)
    if len(a)!=338 or len(b)!=338: raise ValueError('trait roster mismatch')
    f={r['taxon']:r['state'].strip().lower() for r in b}
    if len(f)!=338 or set(f)!={r['Tip Names'] for r in a}: raise ValueError('feeding and length mismatch')
    matches=defaultdict(list); stats=Counter()
    for r in a:
        n=name(r['Tip Names'],strict=True)
        if not n: stats['ambiguous_name']+=1; continue
        k=n if n in genus else synonyms.get(n) if alias else None
        if not k: stats['unmatched']+=1; continue
        s=f[r['Tip Names']]
        if s not in {'feeding','nonfeeding'}: raise ValueError('invalid state')
        l=float(r['Length']) if r['Length'].strip() else None
        if l is not None and not (0<l<=500): raise ValueError('invalid length')
        matches[k].append((s,l))
        stats['exact_rows' if k==n else 'synonym_rows']+=1
    result={}
    for k,v in matches.items():
        if len(set(v))==1: result[k]=v[0]
        else: stats['conflict_species']+=1
    stats['matched_species']=len(result)
    stats['measured_species']=sum(l is not None for s,l in result.values())
    stats['feeding_measured_species']=sum(s=='feeding' and l is not None for s,l in result.values())
    return result,dict(stats)

def describe(species,trait):
    t=[trait[s] for s in sorted(species) if s in trait]
    l=[v for s,v in t if s=='feeding' and v is not None]
    return {'recorded':len(species),'matched_state':len(t),'feeding_state':sum(s=='feeding' for s,v in t),'feeding_measured':len(l),'feeding_mean_mm':float(np.mean(l)) if l else None,'feeding_median_mm':float(np.median(l)) if l else None,'feeding_geomean_mm':float(np.exp(np.mean(np.log(l)))) if l else None}

def comparison(inc,trait,genus,donors):
    # Measured feeding species only; exact shared donor roster is the primary comparison.
    length={s:np.log(l) for s,(f,l) in trait.items() if f=='feeding' and l is not None}
    out={}; elig=[]; coeff={}; raw_coeff={}
    for c in sorted(EXPECTED):
        target=inc[c]; pool=set().union(*(inc[k] for k in donors[c])); both=target&pool
        p=pool&length.keys(); q=both&length.keys()
        rows={'target':describe(target,trait),'source':describe(pool,trait),'shared':describe(both,trait),'outside_source':describe(target-pool,trait),'source_codes':donors[c]}
        raw=None; adjusted=None; informative=0
        if len(p)>=10 and len(q)>=5:
            # Genus-conditioned contrast on fixed shared subset. Compare to same genus counts in donor pool.
            weights=defaultdict(float); unadjusted=defaultdict(float)
            groups=defaultdict(set)
            for s in p: groups[genus[s]].add(s)
            for s in q: unadjusted[s]+=1/len(q)
            for s in p: unadjusted[s]-=1/len(p)
            for g,a in groups.items():
                b=q&a
                if not b: continue
                if 0<len(b)<len(a) and len({length[s] for s in a})>1: informative+=1
                for s in b: weights[s]+=1/len(q)
                for s in a: weights[s]-=len(b)/len(q)/len(a)
            raw=sum(v*length[s] for s,v in unadjusted.items())
            adjusted=sum(v*length[s] for s,v in weights.items())
            if informative>=2:
                elig.append(c); coeff[c]=dict(weights); raw_coeff[c]=dict(unadjusted)
        rows.update({'shared_feed_logratio_vs_source':raw,'genus_conditioned_logratio':adjusted,'informative_genera':informative,'pooled_eligible':c in elig})
        out[c]=rows
    pooled={'eligible_units':elig,'min_eligible_units':4,'min_informative_genera_per_unit':2,'min_shared_measured_feeders':5,'min_donor_measured_feeders':10,'status':'insufficient_support'}
    if len(elig)>=4:
        names=sorted(length); values=np.array([length[s] for s in names]); index={s:i for i,s in enumerate(names)}; w=np.zeros(len(names)); wr=np.zeros(len(names));
        for c in elig:
            for s,v in coeff[c].items():w[index[s]]+=v/len(elig)
            for s,v in raw_coeff[c].items():wr[index[s]]+=v/len(elig)
        blocks=defaultdict(list)
        for s in names: blocks[genus[s]].append(index[s])
        active=[a for a in blocks.values() if len(a)>1 and np.ptp(w[a])>1e-12 and np.ptp(values[a])>1e-12]
        obs=float(w@values); raw=float(wr@values)
        # One coherent species-label shuffle per draw, all geographic units share it. Not independent island sampling.
        rng=np.random.default_rng(20261202); nul=[]
        for i in range(9999):
            v=values.copy()
            for a in active: v[a]=rng.permutation(values[a])
            nul.append(float(w@v))
        nul=np.array(nul)
        loo={c:float(np.mean([out[x]['genus_conditioned_logratio'] for x in elig if x!=c])) for c in elig}
        pooled.update(status='exploratory_conditional_permutation',raw_logratio=raw,adjusted_logratio=obs,adjusted_geomean_ratio=float(np.exp(obs)),null_quantiles=np.quantile(nul,[.025,.5,.975]).tolist(),two_sided_p=float((1+np.sum(np.abs(nul)>=abs(obs)-1e-12))/(1+len(nul))),active_genus_blocks=len(active),leave_one_unit_out=loo)
    return {'units':out,'pooled':pooled}

def main():
    p=argparse.ArgumentParser(); p.add_argument('dryad');p.add_argument('afromoths');p.add_argument('output');a=p.parse_args()
    d=readzip(a.dryad,DRYAD_SHA); z=readzip(a.afromoths,AFRO_SHA)
    genus,sub,syn,inc,loc=load_afro(z)
    report={'scope':'exploratory seven country/archipelago positive-record comparison; no native status, no matched island distance or direct pollination evidence','source_hashes':{'dryad_zip':DRYAD_SHA,'afromoths_zip':AFRO_SHA,'length':sha(d.read(LENGTH)),'feeding':sha(d.read(FEED))},'afro_parent':{'accepted':len(genus),'distribution_rows':3462,'subfamily_counts':dict(Counter(sub.values()))},'locality_support':{c:[{'locality':l,'species':len(v)} for (k,l),v in sorted(loc.items()) if k==c] for c in EXPECTED},'scopes':{}}
    for alias in (False,True):
        t,s=load_trait(d,genus,syn,alias)
        r={'name_match':s,'island_descriptive':{c:describe(inc[c],t) for c in sorted(EXPECTED)},'comparisons':{}}
        for label,ds in [('regional',REGION),('regional_plus_stepping',STEPPING),('all_continental_candidate',{c:MAINLAND for c in EXPECTED})]:
            r['comparisons'][label]=comparison(inc,t,genus,ds)
        report['scopes']['accepted_plus_unique_synonym' if alias else 'exact_accepted']=r
    Path(a.output).write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
if __name__=='__main__': main()
