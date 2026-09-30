"""Independent Python checks against original RF and raw ADC/spike inputs."""
from pathlib import Path
import json,sys
import numpy as np
from scipy.io import loadmat
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'gui'))
from hd_baseline_viewer.rf_dataset import load_rf_maps
from hd_baseline_viewer.response import RAW_FILENAME,CORRECTED_FILENAME,ResponseView
DATA=Path('/mnt/senzailab/Kai/#Recording/m19/260827')
run=Path(sys.argv[1]);raw=load_rf_maps(run/RAW_FILENAME);corrected=load_rf_maps(run/CORRECTED_FILENAME)
enabled=json.loads((run/'summary.json').read_text())['metadata']['enabled']
assert all(not u.is_corrected and not u.metadata['baselineCorrection']['enabled'] for u in raw)
assert all(u.is_corrected == enabled and u.metadata['baselineCorrection']['enabled'] == enabled for u in corrected)
audit=loadmat(run/'baseline_audit.mat',simplify_cells=True);ids=np.asarray(audit['unitPool']);n_hd=30
original_path=DATA/'260827_10/data/rfmapping/good/-100_400_1ms/ProbeA/regular_unitsSpikeCounts_260827_10free_moving.rfmap'
old=json.loads(original_path.read_text());old_ids=np.asarray(old['unitPool']).ravel();old_counts=np.asarray(old['unitsSpikeCounts']).reshape(old['unitsSpikeCountsSize'])
np.testing.assert_array_equal(ids,old_ids)
new_counts=np.stack([u.spike_counts for u in raw]);new_corrected=np.stack([u.spike_counts for u in corrected])
np.testing.assert_array_equal(new_counts,old_counts)
counts_by_session=[];occupancy_by_session=[]
zero=2.561776
for sid in (9,10):
    p=DATA/f'260827_{sid}';base=p/'260827/Record Node 102/experiment1/recording1/continuous/OneBox-107.OneBox-ADC'
    t=np.load(base/'timestamps.npy',mmap_mode='r');camera=np.memmap(base/'continuous.dat',dtype=np.int16,mode='r').reshape(-1,12)[:,1]
    high=camera>11000;rise=np.flatnonzero(high & ~np.r_[False,high[:-1]]);fall=np.flatnonzero(~high & np.r_[False,high[:-1]])
    mid=(t[fall[:-1]]+t[rise[1:]])/2
    h=(np.array(json.loads((p/'data/processed/head_direction.json').read_text())['hp4']['head_direction_deg'])[:-1]-zero)%360
    periods=np.array([[mid[0],mid[-1]]]) if sid==9 else audit['greyPeriods']
    starts=[];ends=[];bins=[]
    for lo,hi in periods:
        use=np.flatnonzero((mid[:-1]<hi)&(mid[1:]>lo))
        starts.append(np.maximum(mid[use],lo));ends.append(np.minimum(mid[use+1],hi));bins.append((h[use]//12).astype(int))
    starts=np.concatenate(starts);ends=np.concatenate(ends);bins=np.concatenate(bins)
    occ=np.bincount(bins,weights=ends-starts,minlength=n_hd);occupancy_by_session.append(occ)
    s=np.load(p/'data/probeA/adc_spike_time.npy');cluster=np.load(p/f'kilosort/ProbeA/kilosort_{sid}/spike_clusters.npy')
    si=np.searchsorted(starts,s,side='right')-1;ui=np.searchsorted(ids,cluster)
    valid=(si>=0)&(s<ends[np.clip(si,0,len(ends)-1)])&(ui<len(ids))&(ids[np.minimum(ui,len(ids)-1)]==cluster)
    counts=np.bincount(ui[valid]*n_hd+bins[si[valid]],minlength=len(ids)*n_hd).reshape(len(ids),n_hd)
    counts_by_session.append(counts)
    print(f'Independent S{sid} spike/HD dwell reconstruction complete',flush=True)
np.testing.assert_array_equal(np.stack(counts_by_session,axis=-1),audit['sourceSpikeCounts'])
np.testing.assert_allclose(np.stack(occupancy_by_session,axis=-1),audit['sourceOccupancySec'],rtol=0,atol=1e-8)
expected_hz=sum(counts_by_session)/sum(occupancy_by_session)[None,:]
np.testing.assert_allclose(expected_hz,audit['baselineHz'],rtol=1e-12,atol=1e-10)
np.testing.assert_allclose(audit['trialBaselineHz'],expected_hz[:,np.asarray(audit['onsetHdBin'],int)-1],rtol=1e-12,atol=1e-10)
# Per-spatial-cell baseline is constant in rate, hence linear in bin duration.
expected_difference=new_counts-new_corrected
duration=np.diff(raw[0].time_bin_edges_s)
rate_difference=expected_difference/duration[None,None,None,:]
np.testing.assert_allclose(rate_difference,np.repeat(rate_difference[...,:1],len(duration),axis=-1),rtol=1e-9,atol=1e-7)
np.testing.assert_allclose(new_corrected+expected_difference,new_counts,rtol=0,atol=1e-12)
if enabled:
    assert np.any(new_corrected<0) and np.any(new_corrected>0)
else:
    np.testing.assert_array_equal(new_corrected,new_counts)
for unit in corrected:
    view=ResponseView(unit)
    a=view.window(0,200,'rate');b=view.counts(0,200)/(unit.presentation_counts*.2)
    np.testing.assert_allclose(a,b,rtol=0,atol=1e-10)
import csv
for name,documents in [(RAW_FILENAME,raw),(CORRECTED_FILENAME,corrected)]:
    with (run/Path(name).with_suffix('.csv')).open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==len(ids)*raw[0].n_y*raw[0].n_x
    for row in rows:
        unit=documents.by_unit_id(int(row['unit_id']))
        y=int(row['row'])-1;x=int(row['col'])-1
        expected=unit.spike_counts[y,x].sum(dtype=np.float64)
        np.testing.assert_allclose(float(row['rf_value']),expected,rtol=1e-11,atol=1e-9)
        assert float(row['presentation_count'])==unit.presentation_counts[y,x]
        denominator=unit.presentation_counts[y,x]*np.diff(unit.time_bin_edges_s[[0,-1]])[0]
        np.testing.assert_allclose(float(row['mean_rate_hz']),expected/denominator,rtol=1e-11,atol=1e-10)
        assert row['response_units']==unit.metadata['responseUnits']
with (DATA/'260827_10/kilosort/ProbeA/kilosort_10/cluster_KSLabel.tsv').open() as f:
    good=[int(r['cluster_id']) for r in csv.DictReader(f,delimiter='\t') if r['KSLabel']=='good']
result=dict(units=len(ids),good_labels=len(good),good_ids_without_s10_spikes=sorted(set(good)-set(ids.tolist())),
    subtraction_enabled=enabled,response_metadata_matches_subtraction=True,csv_maps_and_rates_match=True,
    original_raw_counts_exact_match=True,independent_baseline_spike_counts_exact_match=True,
    independent_baseline_exposure_match=True,trial_lookup_match=True,signed_gui_rate_match=True,
    raw_shape=list(new_counts.shape),negative_fraction=float(np.mean(new_corrected<0)),maximum_hd_error_deg=float(np.max(audit['hdErrorDeg'])))
if not enabled:
    result.update(raw_vs_disabled_exact_match=True,disabled_response_is_raw_counts=True)
name='real_data_validation.json' if enabled else 'baseline_disabled_validation.json'
(ROOT/'qa'/name).write_text(json.dumps(result,indent=2)+'\n')
(run/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
