"""Private local readback of frozen 2026-09 GBIF archives; aggregate output only."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import pandas as pd

PINS={
    'search':'9d4e800dccc48f98662b59d73a59776607da9286119c9b103762506fa6b828b2',
    'qualified':'c643b8432e04de0392867028810606f0f60f5a1d45b94bca1e28a1696ffc292d',
}
GATE={'background_record_count':50,'background_spatial_units':3,'background_temporal_units':2,'distinct_dataset_count':2,'latest_background_year':2006}

def main(search,qualified,out):
    receipts={}
    for key,path in [('search',search),('qualified',qualified)]:
        raw=path.read_bytes();digest=hashlib.sha256(raw).hexdigest()
        assert digest==PINS[key]
        with zipfile.ZipFile(path) as z: assert z.testzip() is None
        receipts[key]={'bytes':len(raw),'sha256':digest,'crc_verified':True}
    with zipfile.ZipFile(search) as z:
        r=pd.read_csv(z.open('bombus_island_search_observation.csv'),dtype=str)
    with zipfile.ZipFile(qualified) as z:
        d=pd.read_csv(z.open('output/nee_projected_channel_state.csv'),dtype=str)
    b=d[d.channel_id.eq('bombus')].copy()
    assert len(d)==41325 and len(b)==8265 and b.island_id.is_unique
    assert len(r)==7154 and r.island_id.is_unique
    available=b.source_state.eq('available')
    j=r.merge(b[available],on='island_id',suffixes=('_raw','_projected'),validate='one_to_one')
    assert len(j)==7154 and j.observation_state_raw.eq(j.observation_state_projected).all()
    assert set(r.island_id)==set(b.loc[available,'island_id'])
    obs={str(k):int(v) for k,v in r.observation_state.value_counts().items()}
    assert obs=={'insufficient_effort':5983,'detected':824,'unresolved':324,'adequate_non_detection':23}
    retained=available&b.channel_state.eq('retained'); disrupted=available&b.channel_state.eq('disrupted')
    assert (int(retained.sum()),int(disrupted.sum()))==(824,23)
    assert not b.source_state.eq('structurally_absent').any()
    n=b[list(GATE)].apply(pd.to_numeric,errors='coerce')
    passes=n.ge(pd.Series(GATE)); effort=passes.all(axis=1)
    assert int((retained&effort).sum())==144 and bool(effort[disrupted].all())
    def summary(mask):
        s=b.loc[mask|disrupted,['source_region_id','channel_state']]
        assert s.source_region_id.notna().all() and s.source_region_id.ne('').all()
        counts=pd.crosstab(s.source_region_id,s.channel_state)
        both=counts[(counts.retained>0)&(counts.disrupted>0)]
        return {'retained_islands':int(mask.sum()),'qualified_nondetection_islands':int(disrupted.sum()),'source_groups':len(counts),'retained_source_groups':int((counts.retained>0).sum()),'nondetection_source_groups':int((counts.disrupted>0).sum()),'mixed_source_groups':len(both),'mixed_retained':int(both.retained.sum()),'mixed_nondetected':int(both.disrupted.sum()),'source_groups_with_at_least_10_each':int(((counts.retained>=10)&(counts.disrupted>=10)).sum()),'anonymous_mixed_group_size_pairs':sorted([int(x),int(y)] for x,y in zip(both.retained,both.disrupted))}
    a=summary(retained);s=summary(retained&effort)
    assert (s['mixed_source_groups'],s['mixed_retained'],s['mixed_nondetected'])==(4,7,4)
    result={'status':'local_verified_aggregate_support_audit','archives':receipts,'historical_islands':8265,'source_available':7154,'source_unresolved':1111,'structurally_absent':0,'raw_projected_observation_states_match':7154,'raw_observation_counts':obs,'symmetric_effort_gate':GATE,'original_asymmetric':a,'symmetric':s,'criterion_failures_among_detected':{str(k):int(v) for k,v in (~passes[retained]).sum().items()},'criterion_failures_among_nondetected':{str(k):int(v) for k,v in (~passes[disrupted]).sum().items()},'regional_design_ceiling':{'reverte_planned_island_or_archipelago_units':10,'reverte_distinct_political_mainland_contexts':6,'lazaro_islands':13,'lazaro_sites':41,'lazaro_maximum_possible_smaller_binary_island_group':6,'minimum_islands_for_10_each':20},'limits':'Archived pre-correction 8265 island universe. Exact source_region_id group labels, not independent spatial blocks. Symmetric thresholds are a support sensitivity, not evidence of equal detection probability; GBIF searches may stop at detection. Source-positive means source record, not certified native source status. No island IDs, source IDs, plant outcomes or new regression exported. No updated geography overlay.'}
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(result,indent=2,allow_nan=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--search',type=Path,required=True);p.add_argument('--qualified',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.search,a.qualified,a.out)
