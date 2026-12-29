"""Run only in author-controlled environment: protected canonical source,
no row-level biological output. Counts are documented status, not arrival/speciation."""
import argparse,json,pathlib,zipfile,hashlib
import numpy as np,pandas as pd
import models as m
b=m.b
def main(a):
    # Never read unverified substitutes; these are the user's exact frozen data.
    p=pathlib.Path(a.status)
    if hashlib.sha256(p.read_bytes()).hexdigest()!='6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a':raise ValueError('status SHA mismatch')
    geo=b.geography(pd.read_csv(a.geo,low_memory=False));raster=m.prepare(a.raster)
    effort=pd.read_csv(a.effort,usecols=['island_id','n_records'])
    assert effort.island_id.is_unique
    with zipfile.ZipFile(a.traits) as z:
        def read(name):
            p=next(n for n in z.namelist() if n.endswith(name))
            return pd.read_csv(z.open(p),compression='gzip',low_memory=False)
        e=read('all_species_trait_evidence.csv.gz');c=read('all_species_trait_value_channels.csv.gz');el=read('acquisition_status_by_species.csv.gz')
    eligible=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    s=pd.read_csv(a.status,usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
    s=s[s.species.isin(eligible)&s.species.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+')].copy();s['genus']=s.species.str.split().str[0]
    assert not s.duplicated(['island_id','species']).any()
    res={'scope':'Private exact own canonical Gbif+floristic status roster. Only status-qualified rows. Native/endemic label at source geography, not proof of in-situ island speciation. Endemic/nonendemic disagreement across constituent islands excluded. Effort from exact own total GBIF island effort ledger. No unresolved row recoded as nonendemic.','eligible_rows':len(s),'known_native_rows':int(s.origin_status.eq('native').sum()),'documented_endemic_rows':int(s.endemic_status.eq('endemic').sum()),'panels':[]}
    have_climate=bool(raster.climate.notna().sum()>=100)
    extra=m.NEW if have_climate else m.NEW[:2]
    for threshold,mode in [(250,'strict'),(500,'strict'),(250,'reported')]:
        T=b.traits(e,c,mode)
        q=b.cluster_geo(geo,threshold)
        g,gs=m.aggregate(q,raster,coverage=.75,climate=have_climate)
        row=s.merge(q[['island_id','group']],on='island_id',validate='many_to_one')
        # Coverage on total observed roster, not only known status.
        keys=['group','genus']
        total=row.groupby(keys).species.nunique().rename('all_n')
        native=row[row.origin_status.eq('native')]
        status=native[native.endemic_status.isin(['endemic','nonendemic'])]
        lab=status.groupby(keys+['species']).endemic_status.agg(['first','nunique']).reset_index()
        lab=lab[lab['nunique'].eq(1)].rename(columns={'first':'label'}).drop(columns='nunique')
        known=status.merge(lab,on=keys+['species'],validate='many_to_one')
        # restrict group membership for make_panels via original group joins; the same
        # status-eligible species may be evaluated in a separate geography independently.
        # For a taxon occurring in multiple groups, use the row labels in that group.
        raw=known[['island_id','species','genus']].copy()
        raw['n_records']=1 # unused for effort in final model; overwritten below with actual total island effort
        tab,support=b.make_panels(raw,q,T)
        if tab.empty or g.empty:res['panels'].append({'threshold':threshold,'mode':mode,'status':'no support'});continue
        count=lab.assign(endemic=lab.label.eq('endemic').astype(int)).groupby(keys).agg(known_n=('species','size'),endemic_n=('endemic','sum'))
        mt=set(T.dropna(subset=['flower_color','flower_shape']).index)
        matched=lab[lab.species.isin(mt)].assign(endemic=lambda d:d.label.eq('endemic').astype(int)).groupby(keys).agg(known_matched=('species','size'),endemic_matched=('endemic','sum'))
        cnt=count.join(matched).join(total).reset_index()
        # independent actual effort: sum island record counts in all observed islands of each fixed group.
        effort_group=q[['island_id','group']].merge(effort,on='island_id',how='inner').groupby('group').n_records.sum()
        tab=tab.merge(cnt,on=keys,validate='one_to_one').merge(g,on='group',validate='many_to_one')
        tab['effort']=np.log1p(tab.group.map(effort_group))
        tab['status_coverage']=tab.known_n/tab.all_n
        tab['endemic_rich_all']=np.log1p(tab.endemic_n)
        tab['endemic_rich_match']=np.log1p(tab.endemic_matched)
        # count audit: common trait counts must be identical to status-matched outcomes.
        chk=tab.n_match.ge(3)
        assert tab.loc[chk,'n_match'].eq(tab.loc[chk,'known_matched']).all()
        controls=m.EXTRA+['status_coverage']
        # b.compare's richness coverage drop only if rich_all is included; include raw climate
        # and documented endemic count on the same rows. Native richness separate from endemic count.
        tests={
          'known_native_vs_endemic_count_and_raw_climate':m.compare(tab,['rich_all','endemic_rich_all','climate_raw_all'],extra,controls),
          'status_trait_matched_three_outcomes':m.compare(tab,['endemic_rich_match','climate_raw_match','functional'],extra,controls),
          'status_trait_matched_native_count':m.compare(tab,['rich_match','climate_raw_match','functional'],extra,controls),
          'availability_relative_endemic':m.compare(tab,['endemic_rich_match','climate_match','functional'],extra,controls),
        }
        res['panels'].append({'threshold':threshold,'mode':mode,'geographic_support':gs,'status_support':support,'status_coverage_median':float(tab.status_coverage.median()),'tests':tests})
        print('status panel',threshold,mode,'rows',len(tab),'coverage',float(tab.status_coverage.median()),'native_endemic_model_support',tests['known_native_vs_endemic_count_and_raw_climate']['expanded']['n'],flush=True)
    pathlib.Path(a.output).write_text(json.dumps(res,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else (_ for _ in ()).throw(TypeError(type(v).__name__))))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','geo','effort','traits','raster','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
