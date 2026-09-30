"""Signed window/temporal responses for the isolated baseline viewer."""
from dataclasses import dataclass
import numpy as np
from .rf_dataset import RFMap

RAW_FILENAME = 'regular_260827_10free_moving_raw.rfmap'
CORRECTED_FILENAME = 'regular_260827_10free_moving_hd_baseline_s9_s10.rfmap'

@dataclass
class ResponseView:
    rf: RFMap

    def __post_init__(self):
        self.values = np.asarray(self.rf.spike_counts, dtype=np.float64)
        self.prefix = np.concatenate((np.zeros(self.values.shape[:2]+(1,)), np.cumsum(self.values,axis=-1,dtype=np.float64)),axis=-1)

    def counts(self, start_ms, end_ms):
        start = self.rf._edge_index(float(start_ms)/1000,'start')
        stop = self.rf._edge_index(float(end_ms)/1000,'end')
        if stop <= start:
            raise ValueError('End must be after start')
        return self.prefix[...,stop]-self.prefix[...,start]

    def window(self,start_ms,end_ms,mode):
        values = self.counts(start_ms,end_ms)
        coverage = self.rf.occupancy_time_s > 0
        if mode == 'rate':
            denom = self.rf.presentation_counts*(float(end_ms)-float(start_ms))/1000
            values = np.divide(values,denom,out=np.full_like(values,np.nan),where=denom>0)
        elif mode != 'count':
            raise ValueError('Unknown value mode')
        return np.where(coverage,values,np.nan)

    def temporal(self,bin_ms,mode):
        edges = self.rf.time_bin_edges_s
        native_ms = np.diff(edges)*1000
        if not np.allclose(native_ms,native_ms[0],rtol=0,atol=1e-9):
            raise ValueError('Temporal rebinning requires uniform native bins')
        exact = float(bin_ms)/native_ms[0]
        step = round(exact)
        if step < 1 or not np.isclose(exact,step,rtol=0,atol=1e-8):
            raise ValueError('Display bin must be a positive multiple of the native bin')
        starts = np.arange(0,self.rf.n_time_bins,step)
        stops = np.minimum(starts+step,self.rf.n_time_bins)
        counts = self.prefix[...,stops]-self.prefix[...,starts]
        widths = edges[stops]-edges[starts]
        values = counts.copy()
        pooled = counts.sum(axis=(0,1),dtype=np.float64)
        if mode == 'rate':
            denominator = self.rf.presentation_counts[...,None]*widths
            values = np.divide(values,denominator,out=np.full_like(values,np.nan),where=denominator>0)
            pooled = pooled/(self.rf.presentation_counts.sum()*widths)
        elif mode != 'count':
            raise ValueError('Unknown value mode')
        values = np.where((self.rf.occupancy_time_s>0)[...,None],values,np.nan)
        return np.r_[edges[starts],edges[stops[-1]]]*1000, values, pooled

    def label(self,mode):
        if mode == 'rate':
            return 'ΔHz' if self.rf.is_corrected else 'Mean firing rate (Hz)'
        return 'Baseline-subtracted spikes' if self.rf.is_corrected else 'Spike count'

def color_limits(values,corrected):
    finite = np.asarray(values)[np.isfinite(values)]
    magnitude = float(np.max(np.abs(finite))) if finite.size else 0.
    if magnitude == 0:
        magnitude = 1.
    return (-magnitude,magnitude) if corrected else (0.,magnitude)
