"""Verify manuscript H1–H4 integration against frozen result paragraphs and committed extension tables.
This is an aggregate/editorial verification; no private inputs or new biological models are accessed.
"""
from pathlib import Path
import hashlib, re, csv
p=Path(__file__).resolve().parent
a=(p/'MANUSCRIPT.md').read_text()
s=(p/'SUPPLEMENTARY_INFORMATION.md').read_text()
def sha(x):return hashlib.sha256(x.encode()).hexdigest()
frozen_result_hashes=['10cb1fc4a7bf50d528dc5e8427fc3aa14e3fb6aec5c54075e74a319e59ab51c3', 'd97c4b63545040128189534e805f07ff0967b913d8aae7dd4fbfcb56e6fad9c4', '4eab79efe27b4ab14e2aee2e48fc64707b8e2fb39d87fe001c6048280b66da7d', 'c732b47bec8a400743c4bc8bac7b439a50edcb615c9f0c6ac16b98af15895aa5', '0b45eb716de2c5f174fbff79ea0b430a559f1c689e401d50eab63474686a3be1', 'be14be62ad21e380dfb0b58a081d52b95e8ba572a6b7c920a17b5ce03df9af20', '8db7db91972576a8dfba2754f271aae2cbb089f109ef5bdf5c64fd3c92b0390e', 'c8654cfa790e6cd14b9f2e27323aa513d56b4b1b4c4dc5d49d1c27034fdd6b49', '9989e8a3aba113568405b367e244605cc88bd15e8acf7e4ca77580a69576c535', 'a86039f8ed4acf36f30a2d1698a5289a13ebf8b6143c1555e7ec9312f29f2f75', 'e7189849b3aa5b53470259bac65c44f436fa889793f8e189d371388db3161165', 'da642fd0aad2bae329346cd034e24257211b4aacd258a840423ef07d9a6bf0cd', 'd9a728f25375595a70ce9e4f5e2db7c1ee117e442de3825dcd45d3aad88ee7eb', '7fced6fdc32fe449e6076ae4066c9b0746c4fcef88301e376e23e6c8beaa9062', '7d1d977ae1e956eeddf8a311b6b537aba88eadabe8df2c3b5915dc839a3f71e4', 'da25c4f8ca0154feddec40d240402bbc373f9e56fb2016b96db8406473d2a6f7', '8ea27031cfff1b0e0d0b67c94e6fc3e6c6ffc901ae0adc1eb29dc6df53de16c7', 'b124d54076d4705bf28b737763d6476ba36817f84ce3baf1da3b86df7ef5b689', '1188bda7d562ba70900436b7ffb47f87fc29b89d0cdf74a2e56bd16b13b8ecde', 'f4eccb0d52dcf53a6149f0cbf125a2cd2da2770c5e5392346f43c1e8dc72105e', '67ee7c8d34095ce117a014ca0052eed6fe62da79490bb165606d7f64fa39c6a9', 'c07f5493bba3421fc35215d03b3075ae5d03e33414f6b72a739a8aac30578589', '2907192de6b611707a0bc70a6472002c8af4f58830b4454195efce8591393bfd']
references_hash='4b60c20e2d67b087d0f141e8f079efb0666d872b9cb31efbb271f7509e5b9442'
prior_si_hash='540aafb6b1879af065fde237097804087a6ef94cebfc26ecbb46b2cd4df2edd1'

results=a[a.index('## Results'):a.index('## Discussion')]
assert set(frozen_result_hashes)<=set(sha(v) for v in results.split('\n\n'))
assert sha(a[a.index('## References'):])==references_hash
assert sha(s[s.index('# Appendix S1.'):s.index('# Appendix S17.')].rstrip())==prior_si_hash
for h in range(1,5):
    assert re.search(rf'^### H{h}[:.]',a,re.M)
    assert f'## S17.{h} H{h}' in s
assert not re.search(r'^### H5[:.]',a,re.M)
for link in re.findall(r'\]\((\.\./[^)]+)\)',s[s.index('# Appendix S17.'):]):
    assert (p/link).exists(),link
root=p.parents[2]/'analysis/article_a_tropical_sc_20261219'
def get(f,**kw):
    z=[r for r in csv.DictReader((root/f).open()) if all(r[k]==str(v) for k,v in kw.items())]
    assert len(z)==1,(f,kw,len(z))
    return z[0]
def near(row,**kw):
    for k,v in kw.items():assert abs(float(row[k])-v)<.00056,(k,row[k],v)
z=get('regions.csv',scope='all',target='SC',depth=20,origin='noIntro',minimum=1,region='S')
assert round(float(z['excess']),2)==4.01 and float(z['perm_p'])==.0243 and int(z['islands'])==188
z=get('regions.csv',scope='all',target='SC',depth=20,origin='noIntro',minimum=1,region='T')
assert round(float(z['local_excess']),2)==.21 and float(z['perm_p'])==.9293 and int(z['islands'])==900
z=get('rodger_support.csv',tag='rodger_allnh_hybrid')
assert (int(z['target_islands']),int(z['assessed_islands']),int(z['assessed_species']))==(276,273,29)
assert round(float(z['median_fraction'])*100,3)==.257
z=get('rodger_support.csv',tag='rodger_allnh_direct')
assert (int(z['assessed_islands']),int(z['assessed_species']))==(256,8)
for tag,effect,pv,wp in [('classes_20_rodger_allnh_hybrid_det0',-.091,.873,.7947),('numeric_20_rodger_allnh_hybrid_det0',-.266,.738,.5151),('numeric_20_rodger_allnh_calibrated_det0',-.860,.436,.0141)]:
    z=get('rodger_replay_results.csv',tag=tag,contrast='joint_interaction_difference')
    near(z,effect=effect,p=pv,plant_p=wp)
    assert int(z['valid_draws'])==500 and int(z['invalid_draws'])==0
z=get('rodger_replay_cv.csv',tag='numeric_20_rodger_allnh_calibrated_det0')
near(z,loss_interaction_rmse=4.088,zero_interaction_rmse=3.957,additive_rmse=4.073)
z=get('redundancy_results.csv',tag='classes_20_depth_reference',contrast='joint_loss_minus_zero')
near(z,effect=-.085,p=.918)
print(f'PASS: {len(frozen_result_hashes)} original result paragraphs, original refs and SI S1–S16, H1–H4 structure, linked extension records, regional and paired contrasts')

# December 21 H4 integration audit: read result receipts rather than rerun protected inputs.
import io, zipfile, math
def zipped(prefix, member):
    payload=b''.join(x.read_bytes() for x in sorted(root.glob(prefix+'.zip.part*')))
    assert payload, prefix
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        return list(csv.DictReader(io.StringIO(z.read(member).decode())))
def pick(rows,**kw):
    z=[r for r in rows if all(r[k]==str(v) for k,v in kw.items())]
    assert len(z)==1,(kw,len(z))
    return z[0]
assert len(a.split('## Abstract\n\n')[1].split('\n\n**Keywords:')[0].split())<=200
for t in ('S17.4.7','S17.4.8','S17.4.9'):
    assert '### '+t+'.' in s
assert '**direct test not estimable**' in s and 'Direct plant-species matching was not estimable across regions' in a
for trait,e,pv in [('shallow',.001,.999),('radial',.051,.686),('plain',-.174,.665)]:
    z=get('macro_h4_results.csv',tag='primary',endpoint=trait,term='reach_T_minus_N')
    near(z,estimate=e,spatial_p=pv)
    assert abs(float(z['spatial_p_holm'])-1)<1e-10
z=get('h4_backup_network_results.csv',tag='wol_pair2',metric='any')
near(z,tropical=.949,north=.754,difference=.195,study_perm_p=.0242)
assert (int(z['north_studies']),int(z['tropical_studies']))==(8,4)
for trait,nt,rt in [('plain',.2954,.0370),('radial',.2921,.0852),('shallow',.2784,.0837)]:
    for reg,val in [('northern_midlatitude',nt),('tropical',rt)]:
        z=get('h4_six_function_substitution.csv',tag='native_pool_all_six',trait=trait,cut=30,region=reg)
        near(z,rescue_fraction=val)
rr=zipped('h4_six_function_expected','h4_six_function_results.csv')
for tr,ef,pv in [('plain',.475,.809),('radial',.156,.780),('shallow',-.377,.614)]:
    z=pick(rr,tag='native_pool_all_six_30_'+tr,model=2,term='extra')
    near(z,beta=ef,p=pv)
dep=zipped('h4_dependence_expected','h4_dependence_results.csv')
ints=[x for x in dep if x['term'].startswith('interaction_')]
assert len(ints)==187 and min(float(x['p']) for x in ints)>=.05
raw=list(csv.DictReader((root/'h4eff_raw_guild_support.csv').open()))
assert sum(int(x['rows']) for x in raw)==623
assert {x['guild']:int(x['rows']) for x in raw}=={'Bombus':145,'butterfly':28,'hawkmoth':11,'hoverfly':72,'nectar_bird':21,'other_bee':252,'other_or_unresolved':94}
for f in ('h4eff_support_native_pool.csv','h4eff_support_local_site.csv'):
    rows=list(csv.DictReader((root/f).open()))
    assert not any(int(x['n'])>=35 and min(int(x['north']),int(x['tropical']))>=8 for x in rows)
effects=zipped('h4eff_expected','h4eff_results.csv')
changes=zipped('h4eff_expected','h4eff_changes.csv')
inc=[x for x in effects if x['term'] in ('increment','importance')]
assert len(inc)==144 and min(float(x['p']) for x in inc)>=.05
for trait,beta,pv,orig,adj,cp in [('plain',.167,.926,-.760,-.743,.993),('radial',.423,.270,.045,-.045,.830),('shallow',-.472,.292,2.518,2.602,.916)]:
    z=pick(effects,mode='strict_calibrated',trait=trait,cut=30,model=2,term='increment')
    near(z,beta=beta,p=pv)
    z=pick(changes,mode='strict_calibrated',trait=trait,cut=30,from_model=0,to_model=3)
    near(z,base=orig,adjusted=adj,p=cp)
for trait,frac in [('plain',0),('radial',.02589),('shallow',.054545)]:
    z=get('h4eff_calibrated_support.csv',mode='strict_hybrid',trait=trait,cut=30,min_per_state=3)
    near(z,median_measured_fraction=frac)
print('PASS: H4 regional reach, co-visitation, six-guild rescue, 187 dependence terms, paired importance coverage/144 coefficients and regional slope changes.')
