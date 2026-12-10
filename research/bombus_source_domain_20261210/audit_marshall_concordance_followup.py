"""Read back completed concordance and calculate outcome-free survey capacity.

Only anonymous aggregates are emitted. Neither archived states nor thresholds
are changed. No plant outcome or native-source classification is opened.
"""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile
import pandas as pd

PINS = {
    'qualification': 'c643b8432e04de0392867028810606f0f60f5a1d45b94bca1e28a1696ffc292d',
    'concordance': 'a5865560646c1d565f542a90312dd8ee7b380443e19e51382e1738c3f9f7a0e4',
}
GATE = dict(background_record_count=50, background_spatial_units=3,
            background_temporal_units=2, distinct_dataset_count=2,
            latest_background_year=2006)


def verified(path, key):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == PINS[key]
    z = zipfile.ZipFile(path)
    assert z.testzip() is None
    return z


def main(qualification, concordance, out):
    with verified(concordance, 'concordance') as z:
        result = json.loads(z.read('SUMMARY.json'))
    panels = result['panels']
    keys = ['mutual_overlap', 'scope', 'qualifier', 'region']
    assert len(panels) == result['panel_count'] == 90
    assert len({tuple(p[k] for k in keys) for p in panels}) == 90
    assert result['old_state_replay_islands'] == 7154
    assert result['current_geographic_universe'] == 8264
    assert not result['new_fit'] and not result['plant_outcomes_opened']
    compact = []
    for p in panels:
        s = p['positive_union_upper_bound']
        compact.append({**{k:p[k] for k in keys}, 'islands':p['islands'],
                        'blocks':p['blocks'], 'native_positive':p['documented_native_positive']['islands'],
                        'new_positive':p['new_positive_source_available_previously_unresolved_or_insufficient']['islands'],
                        'new_qualified':p['new_positive_with_same_effort']['islands'],
                        'discordant':p['native_positive_in_old_qualified_nondetection']['islands'],
                        'retained':s['retained']['islands'], 'nondetected':s['nondetected']['islands'],
                        'mixed_retained':s['mixed_retained']['islands'], 'mixed_nondetected':s['mixed_nondetected']['islands'],
                        'count_block_gate':int(s['minimum_count_block_gate']),
                        'source_mixed_gate':int(s['source_mixed_gate_10_each'])})
    tab = pd.DataFrame(compact)
    primary = [p for p in panels if p['mutual_overlap']==.9 and p['scope']=='accepted_strict' and p['qualifier']=='all_eligible']
    assert len(primary)==5
    glob = next(p for p in primary if p['region']=='global')
    assert (glob['islands'], glob['documented_native_positive']['islands'],
            glob['new_positive_source_available_previously_unresolved_or_insufficient']['islands'])==(225,55,31)
    assert tab.new_qualified.sum()==tab.discordant.sum()==tab.count_block_gate.sum()==tab.source_mixed_gate.sum()==0
    assert tab.new_positive.max()==33
    with verified(qualification, 'qualification') as z:
        b = pd.read_csv(z.open('output/nee_projected_channel_state.csv'), dtype=str)
    b = b[b.channel_id.eq('bombus') & b.source_state.eq('available')].copy()
    assert len(b)==7154 and b.island_id.is_unique
    passes = b[list(GATE)].apply(pd.to_numeric,errors='coerce').ge(pd.Series(GATE))
    effort = passes.all(axis=1)
    fail_count = (~passes).sum(axis=1)
    b['retained'] = effort & b.observation_state.eq('detected')
    b['nondetected'] = effort & b.observation_state.eq('adequate_non_detection')
    b['candidate'] = ~effort
    b['low_effort_detected'] = ~effort & b.observation_state.eq('detected')
    b['unknown'] = ~effort & ~b.observation_state.eq('detected')
    b['one_fail'] = ~effort & fail_count.eq(1)
    b['two_fail'] = ~effort & fail_count.eq(2)
    assert (int(b.retained.sum()),int(b.nondetected.sum()))==(144,23)
    cols = ['retained','nondetected','candidate','low_effort_detected','unknown','one_fail','two_fail']
    groups = b.groupby('source_region_id')[cols].sum()
    groups = groups[groups.nondetected.gt(0)].copy()
    groups['positive_deficit'] = (10-groups.retained).clip(lower=0)
    groups['negative_deficit'] = (10-groups.nondetected).clip(lower=0)
    groups['min_additional'] = groups.positive_deficit+groups.negative_deficit
    groups['capacity'] = groups.candidate.ge(groups.min_additional)
    # Historical detections are not treated as future negatives. This is still
    # an optimistic capacity calculation, not a guaranteed allocation of states.
    groups['minimum_new_positive_beyond_known'] = (groups.positive_deficit-groups.low_effort_detected).clip(lower=0)
    groups['capacity_preserving_known_positive'] = groups.unknown.ge(groups.minimum_new_positive_beyond_known+groups.negative_deficit)
    groups['near_gate_capacity'] = (groups.one_fail+groups.two_fail).ge(groups.min_additional)
    mask = b.source_region_id.isin(groups.index)&b.candidate
    fail_hist = {int(k):int(v) for k,v in fail_count[mask].value_counts().sort_index().items()}
    one = mask & fail_count.eq(1)
    assert len(groups)==12 and mask.sum()==557 and fail_hist=={1:28,2:41,3:34,4:38,5:416}
    assert groups.capacity.sum()==groups.capacity_preserving_known_positive.sum()==8
    assert groups.near_gate_capacity.sum()==1
    assert not (groups.capacity & groups.minimum_new_positive_beyond_known.eq(0)).any()
    rows = groups.sort_values(['min_additional','candidate'],ascending=[True,False]).reset_index(drop=True).to_dict('records')
    summary = {
        'input_sha256':PINS, 'concordance_run_id':48502105054, 'concordance_artifact_id':16381911517,
        'panel_count':len(tab), 'maximum_new_positive':int(tab.new_positive.max()),
        'new_qualified_panels':int(tab.new_qualified.gt(0).sum()), 'discordant_panels':int(tab.discordant.gt(0).sum()),
        'count_block_gate_passes':int(tab.count_block_gate.sum()), 'source_mixed_gate_passes':int(tab.source_mixed_gate.sum()),
        'primary':primary, 'checklist_audits':result['checklist_audits'],
        'survey_capacity':{
            'effort_gate':GATE, 'negative_bearing_source_labels':len(groups), 'candidate_islands':int(mask.sum()),
            'candidate_failure_count_histogram':fail_hist, 'one_failure_by_criterion':{str(k):int(v) for k,v in (~passes.loc[one]).sum().items()},
            'one_failure_by_old_state':{str(k):int(v) for k,v in b.loc[one,'observation_state'].value_counts().items()},
            'count_feasible_groups':int(groups.capacity.sum()),
            'count_feasible_preserving_old_positives':int(groups.capacity_preserving_known_positive.sum()),
            'near_gate_capacity_groups':int(groups.near_gate_capacity.sum()),
            'count_feasible_groups_positive_deficit_filled_by_old_detections':0,
            'minimum_additional_count':int(groups.min_additional.min()),
            'anonymous_groups':rows,
        },
        'warning':'No native-source status, true absence, equal detectability, new fit, or survey outcome inferred. Source labels are not spatial blocks. Capacity is an arithmetic upper bound, before native/source, location, 50-island and block support. No raw identifiers exported.'
    }
    out.mkdir(parents=True,exist_ok=True)
    tab.to_csv(out/'MARSHALL_CONCORDANCE_PANELS.csv',index=False)
    (out/'MARSHALL_CONCORDANCE_FOLLOWUP.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print('PASS',len(tab),int(groups.capacity.sum()),int(groups.near_gate_capacity.sum()),fail_hist)


if __name__=='__main__':
    p = argparse.ArgumentParser()
    for k in ('qualification','concordance','out'):
        p.add_argument('--'+k,type=Path,required=True)
    a = p.parse_args()
    main(a.qualification,a.concordance,a.out)
