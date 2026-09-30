import json
from pathlib import Path
import sys
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'gui'))
from hd_baseline_viewer.rf_dataset import load_rf_maps
from hd_baseline_viewer.response import ResponseView,color_limits

def document(values,corrected):
    return dict(unitsSpikeCounts=np.asarray(values).reshape(1,1,2,4).tolist(),
        unitsSpikeCountsSize=[1,1,2,4],unitPool=[243],xPositions=[-90,90],yPositions=0,
        timeBinEdges=[-.002,-.001,0,.001,.002],occupancyTimeSec=[.2,.4],
        occupancyTimeSecSize=[1,2],responseUnits='baseline_subtracted_spike_count' if corrected else 'spike_count',
        responseNormalization='none',spikeCountDefinition='each_qualifying_trial_contributes_once_per_final_spatial_bin',
        occupancyTimeDefinition='sum_of_qualifying_trial_durations_per_final_spatial_bin',
        stimulusPresentationCounts=[2,4],baselineCorrection={'hdLookup':'trial_onset'})

def load(tmp_path,values,corrected):
    p=tmp_path/'example.rfmap';p.write_text(json.dumps(document(values,corrected)))
    return load_rf_maps(p)[0]

def test_signed_read_before_metadata(tmp_path):
    rf=load(tmp_path,[-.1,.5,-.4,.2,-.2,1,-.8,.4],True)
    assert rf.spike_counts.dtype==np.float64
    np.testing.assert_allclose(rf.spike_counts[0,0],[-.1,.5,-.4,.2])
    assert rf.is_corrected

@pytest.mark.parametrize('bad',[-1,.25,True,float('nan'),float('inf')])
def test_raw_rejects_noncounts(tmp_path,bad):
    p=tmp_path/'raw.rfmap';d=document([0]*8,False);d['unitsSpikeCounts'][0][0][0][0]=bad;p.write_text(json.dumps(d))
    with pytest.raises(ValueError):load_rf_maps(p)

def test_raw_integer_and_signed_window(tmp_path):
    raw=load(tmp_path,[0,1,2,0,0,2,4,0],False)
    assert raw.spike_counts.dtype==np.uint8
    assert not raw.is_corrected
    rf=load(tmp_path,[-.1,.5,-.4,.2,-.2,1,-.8,.4],True)
    view=ResponseView(rf)
    np.testing.assert_allclose(view.window(0,2,'count'),[[-.2,-.4]])
    np.testing.assert_allclose(view.window(0,2,'rate'),[[-50,-50]])
    edges,values,pooled=view.temporal(2,'rate')
    np.testing.assert_allclose(edges,[-2,0,2])
    np.testing.assert_allclose(values,[[[100,-50],[100,-50]]])
    np.testing.assert_allclose(pooled,[100,-50])
    assert color_limits(values,True)==(-100.,100.)
    assert rf.zero_spike_spatial_bin_count(0,.002)==0

def test_empty_coverage_is_missing_not_negative(tmp_path):
    p=tmp_path/'missing.rfmap';d=document([0,0,0,0,-.2,1,-.8,.4],True)
    d['occupancyTimeSec']=[0,.4];d['stimulusPresentationCounts']=[0,4];p.write_text(json.dumps(d))
    view=ResponseView(load_rf_maps(p)[0]);values=view.window(0,2,'rate')
    assert np.isnan(values[0,0]) and values[0,1]<0

def test_invalid_window_and_bin(tmp_path):
    view=ResponseView(load(tmp_path,[0]*8,True))
    with pytest.raises(ValueError):view.window(1,0,'count')
    with pytest.raises(ValueError):view.temporal(1.5,'count')

def test_corrected_requires_trial_counts(tmp_path):
    p=tmp_path/'bad.rfmap';d=document([-.1]*8,True);del d['stimulusPresentationCounts'];p.write_text(json.dumps(d))
    with pytest.raises(ValueError):load_rf_maps(p)
