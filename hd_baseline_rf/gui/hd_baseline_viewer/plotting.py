"""One white-background plotting path shared by the GUI and report exports."""
import numpy as np
import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.patches import Wedge
from .response import ResponseView,color_limits

def white_style():
    mpl.rcParams.update({'figure.facecolor':'white','axes.facecolor':'white',
        'savefig.facecolor':'white','savefig.transparent':False,'text.color':'#17202b',
        'axes.labelcolor':'#17202b','xtick.color':'#17202b','ytick.color':'#17202b',
        'axes.edgecolor':'#52606b','font.size':10,'pdf.fonttype':42})

def white_axis(ax):
    ax.set_facecolor('white')
    ax.tick_params(colors='#17202b')
    ax.xaxis.label.set_color('#17202b');ax.yaxis.label.set_color('#17202b')
    ax.title.set_color('#17202b')

def draw_response(figure,rf,start_ms,end_ms,bin_ms,mode,selected_col=0):
    white_style();figure.clear();figure.set_facecolor('white')
    view=ResponseView(rf)
    integrated=view.window(start_ms,end_ms,mode)
    edges,temporal,pooled=view.temporal(bin_ms,mode)
    grid=figure.add_gridspec(3,2,height_ratios=[.8,2.3,1.5],width_ratios=[3.1,1.4],hspace=.62,wspace=.37)
    map_ax=figure.add_subplot(grid[0,0]);history_ax=figure.add_subplot(grid[1,0])
    polar_ax=figure.add_subplot(grid[0:2,1]);line_ax=figure.add_subplot(grid[2,:])
    for ax in (map_ax,history_ax,polar_ax,line_ax):white_axis(ax)
    corrected=rf.is_corrected;cmap=mpl.colormaps['RdBu_r' if corrected else 'viridis']
    scale_label=('ΔHz' if corrected else 'Hz') if mode=='rate' else ('Δ spikes' if corrected else 'Spikes')
    line_label='Baseline-subtracted\nspikes' if corrected and mode=='count' else view.label(mode)
    low,high=color_limits(integrated,corrected)
    norm=mpl.colors.Normalize(low,high)
    x_edges=np.linspace(-180,180,rf.n_x+1)
    m=map_ax.pcolormesh(x_edges,np.arange(rf.n_y+1),integrated,shading='flat',cmap=cmap,norm=norm)
    map_ax.set(xlabel='Egocentric azimuth (degrees)',yticks=[],title=f'Sum window: {start_ms:g} to {end_ms:g} ms')
    map_ax.axvspan(x_edges[selected_col],x_edges[selected_col+1],facecolor='none',edgecolor='#111111',lw=1.5)
    figure.colorbar(m,ax=map_ax,pad=.02,label=scale_label,fraction=.035)
    history=np.nanmean(temporal,axis=0)
    lo,hi=color_limits(history,corrected)
    h=history_ax.pcolormesh(edges,x_edges,history,shading='flat',cmap=cmap,vmin=lo,vmax=hi)
    history_ax.set(xlabel='Time from onset (ms)',ylabel='Egocentric azimuth (degrees)',title=f'Time course ({bin_ms:g} ms display bins)')
    history_ax.axvline(0,color='#111111',lw=.8,ls='--')
    figure.colorbar(h,ax=history_ax,pad=.02,label=scale_label,fraction=.035)
    for r in range(rf.n_y):
        for c in range(rf.n_x):
            value=integrated[r,c]
            color=cmap(norm(value)) if np.isfinite(value) else 'white'
            wedge=Wedge((0,0),4+rf.n_y-r,90-x_edges[c+1],90-x_edges[c],width=1,facecolor=color,edgecolor='white',lw=.2)
            polar_ax.add_patch(wedge)
    radius=5+rf.n_y
    polar_ax.set(xlim=(-radius,radius),ylim=(-radius,radius),aspect='equal',title='Polar RF (same scale)')
    polar_ax.axis('off');polar_ax.text(0,radius-.2,'0 degrees',ha='center',va='top',fontsize=9,color='#17202b')
    centers=(edges[:-1]+edges[1:])/2
    selected=np.nanmean(temporal[:,selected_col,:],axis=0)
    line_ax.step(centers,pooled,where='mid',label='All mapped positions',color='#777777',lw=1.0)
    line_ax.step(centers,selected,where='mid',label=f'Selected azimuth {rf.x_positions[selected_col]:g} degrees',color='#195da6',lw=1.4)
    line_ax.axhline(0,color='#111111',lw=.8)
    line_ax.axvline(0,color='#111111',lw=.8,ls='--')
    line_ax.axvspan(start_ms,end_ms,color='#b7c9dc',alpha=.15)
    line_ax.set(xlabel='Time from onset (ms)',ylabel=line_label,xlim=(edges[0],edges[-1]))
    line_ax.legend(loc='upper right',fontsize=8,framealpha=1,facecolor='white',labelcolor='#17202b')
    label='Onset-HD corrected' if corrected else 'Raw response'
    baseline=rf.metadata['baselineCorrection']
    if baseline['method']=='onset_hd_poisson_spike_removal' and baseline['enabled']:
        label='Poisson removal: remaining spikes'
    figure.suptitle(f'Session10 / ProbeA / unit {rf.unit_id}  |  {label}',fontsize=13,color='#17202b',y=.98)
    figure.subplots_adjust(left=.085,right=.93,bottom=.09,top=.9)
    return map_ax

def draw_saved_baseline(figure,audit,unit_index):
    white_style();figure.clear();figure.set_facecolor('white')
    axes=figure.subplots(2,1,gridspec_kw={'height_ratios':[2,1]})
    for ax in axes:white_axis(ax)
    x=(audit['hdEdgesDeg'][:-1]+audit['hdEdgesDeg'][1:])/2
    session=int(audit['freeMovingSession'])
    native_x=(audit['nativeHdEdgesDeg'][:-1]+audit['nativeHdEdgesDeg'][1:])/2
    axes[0].step(native_x,audit['nativeBaselineHz'][unit_index],where='mid',color='#aab1b8',lw=.7,label='Saved native TC')
    axes[0].step(x,audit['baselineHz'][unit_index],where='mid',color='#195da6',lw=1.5,label='TC at RF resolution')
    axes[0].set(xlim=(0,360),ylabel='Firing rate (Hz)',ylim=(0,None),
                title=f"Unit {int(audit['unitPool'][unit_index])}: session {session} saved HD tuning")
    axes[1].step(x,audit['sourceOccupancySec'],where='mid',color='#477ba4')
    axes[1].set(xlabel='Saved tuning HD (degrees)',ylabel='Saved dwell time (s)',xlim=(0,360),ylim=(0,None))
    axes[0].legend(framealpha=1,facecolor='white',labelcolor='#17202b',fontsize=9)
    figure.subplots_adjust(left=.1,right=.96,bottom=.1,top=.92,hspace=.3)

def draw_baseline(figure,audit,unit_index):
    white_style();figure.clear();figure.set_facecolor('white')
    axes=figure.subplots(2,1,gridspec_kw={'height_ratios':[2,1]})
    for ax in axes:white_axis(ax)
    x=(audit['hdEdgesDeg'][:-1]+audit['hdEdgesDeg'][1:])/2
    rates=np.divide(audit['sourceSpikeCounts'][unit_index],audit['sourceOccupancySec'],
        out=np.full_like(audit['sourceSpikeCounts'][unit_index],np.nan,dtype=float),where=audit['sourceOccupancySec']>0)
    for j,(name,color) in enumerate([('Session9 (different background)','#477ba4'),('Session10 late grey','#bb7441')]):
        axes[0].step(x,rates[:,j],where='mid',label=name,color=color)
        axes[1].step(x,audit['sourceOccupancySec'][:,j],where='mid',label=name,color=color)
    axes[0].step(x,audit['baselineHz'][unit_index],where='mid',color='#111111',label='Pooled baseline',lw=2)
    axes[0].set(ylabel='Firing rate (Hz)',title=f"Unit {int(audit['unitPool'][unit_index])}: mixed-background HD baseline",ylim=(0,None))
    axes[1].set(xlabel='Calibrated HD (degrees)',ylabel='Dwell time (s)',xlim=(0,360),ylim=(0,None))
    axes[0].legend(framealpha=1,facecolor='white',labelcolor='#17202b',fontsize=9)
    figure.subplots_adjust(left=.1,right=.96,bottom=.1,top=.92,hspace=.3)
