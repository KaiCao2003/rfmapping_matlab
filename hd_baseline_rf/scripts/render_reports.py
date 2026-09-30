"""Export full-population RF and baseline PDF catalogs plus example comparisons."""
from pathlib import Path
import sys,json,csv
import numpy as np
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'gui'))
from hd_baseline_viewer.rf_dataset import load_rf_maps
from hd_baseline_viewer.response import ResponseView,RAW_FILENAME,CORRECTED_FILENAME
from hd_baseline_viewer.plotting import white_style,white_axis,draw_response

def save(fig,path):
    fig.savefig(path,dpi=180,facecolor='white',transparent=False)

def rf_catalog(maps,path,corrected):
    with PdfPages(path) as pdf:
        for first in range(0,len(maps),6):
            fig,axes=plt.subplots(6,2,figsize=(11.7,11.7),facecolor='white',squeeze=False)
            for row in range(6):
                for ax in axes[row]:white_axis(ax)
                i=first+row
                if i>=len(maps):
                    for ax in axes[row]:ax.axis('off')
                    continue
                rf=maps[i];view=ResponseView(rf);window=view.window(-100,400,'rate')[0]
                edge,temporal,pooled=view.temporal(20,'rate')
                axes[row,0].step(rf.x_positions,window,where='mid',color='#1f629d',lw=1.2)
                axes[row,0].axhline(0,color='#666666',lw=.65)
                axes[row,0].set(xlim=(-180,180),ylabel='Delta Hz' if corrected else 'Hz',title=f'Unit {rf.unit_id}  |  RF azimuth')
                axes[row,1].step((edge[:-1]+edge[1:])/2,pooled,where='mid',color='#1f629d',lw=1.2)
                axes[row,1].axvline(0,color='#777777',ls='--',lw=.65);axes[row,1].axhline(0,color='#666666',lw=.65)
                axes[row,1].set(xlim=(-100,400),ylabel='Delta Hz' if corrected else 'Hz',title='All mapped positions / 20 ms bins')
                if row==5 or i==len(maps)-1:
                    axes[row,0].set_xlabel('Egocentric azimuth (degrees)');axes[row,1].set_xlabel('Time from onset (ms)')
            fig.suptitle('Session10 / ProbeA - '+('onset-HD baseline subtracted' if corrected else 'raw RF'),fontsize=15,y=.98)
            fig.text(.5,.018,'RF window: -100 to 400 ms. Rate = summed response / (presentations x window seconds).\nSource RF bins may share trials. Negative/late response bins can overlap adjacent stimuli.',ha='center',fontsize=8,color='#17202b')
            fig.subplots_adjust(top=.925,bottom=.085,left=.09,right=.97,hspace=.8,wspace=.32)
            pdf.savefig(fig,facecolor='white',transparent=False);plt.close(fig)
    print(f'Saved {path.name}',flush=True)

def baseline_catalog(audit,summary,path):
    hd=(audit['hdEdgesDeg'][:-1]+audit['hdEdgesDeg'][1:])/2
    occupancy=audit['sourceOccupancySec'];rates=audit['sourceSpikeCounts']/occupancy[None,:,:]
    with PdfPages(path) as pdf:
        fig=plt.figure(figsize=(11.7,8.3),facecolor='white');grid=fig.add_gridspec(2,2)
        ax=fig.add_subplot(grid[0,:]);white_axis(ax)
        ax.bar(hd-2,occupancy[:,0],width=4,label='Session9 (different background)',color='#477ba4')
        ax.bar(hd+2,occupancy[:,1],width=4,label='Session10 late grey',color='#bb7441')
        ax.set(xlabel='Calibrated HD (degrees)',ylabel='Dwell time (s)',xlim=(0,360),title='Measured baseline exposure in every 12-degree HD bin')
        ax.legend(facecolor='white',framealpha=1,fontsize=9)
        a=fig.add_subplot(grid[1,0]);white_axis(a)
        mean9=audit['sourceSpikeCounts'][:,:,0].sum(axis=1)/occupancy[:,0].sum()
        mean10=audit['sourceSpikeCounts'][:,:,1].sum(axis=1)/occupancy[:,1].sum()
        a.scatter(mean9,mean10,s=10,color='#477ba4');maximum=max(mean9.max(),mean10.max());a.plot([0,maximum],[0,maximum],ls='--',lw=.7,color='#777777')
        a.set(xlabel='Session9 mean rate (Hz)',ylabel='Session10 late-grey mean rate (Hz)',title='Per-unit baseline levels')
        text_ax=fig.add_subplot(grid[1,1]);text_ax.set_facecolor('white');text_ax.axis('off')
        lines=[f"{summary['units']} units; 6,000 ON trials; 200 grey blocks.",
            'Good labels without S10 spikes: 5, 376, 436.',
            f"S9 baseline: {summary['baselineSecondsBySession'][0]:.3f} seconds.",
            f"S10 late grey: {summary['baselineSecondsBySession'][1]:.3f} seconds.",
            f"Minimum pooled direction exposure: {summary['minimumHdOccupancySec']:.3f} seconds.",
            f"Onset-HD reconstruction error <= {summary['maximumOnsetHdErrorDeg']:.6g} deg.",
            'Pooled rate = sum spikes / sum dwell time.',
            'No HD smoothing; exclude initial 300 ms of grey.',
            'Onset HD is held fixed throughout each trial window.',
            'Different backgrounds are intentionally pooled.',
            'Background/behavior differences can remain in residuals.',
            'An RF is not established by baseline subtraction alone.']
        text_ax.text(0,1,'\n'.join(lines),va='top',fontsize=8.5,linespacing=1.5,color='#17202b')
        fig.suptitle('Mixed-background baseline: provenance and coverage',fontsize=15)
        fig.subplots_adjust(top=.9,bottom=.1,left=.09,right=.96,hspace=.5,wspace=.35)
        pdf.savefig(fig,facecolor='white',transparent=False);plt.close(fig)
        for first in range(0,len(audit['unitPool']),6):
            fig,axes=plt.subplots(3,2,figsize=(11.7,8.3),facecolor='white')
            for offset,ax in enumerate(axes.flat):
                white_axis(ax);i=first+offset
                if i>=len(audit['unitPool']):ax.axis('off');continue
                ax.step(hd,rates[i,:,0],where='mid',color='#477ba4',label='S9',lw=1)
                ax.step(hd,rates[i,:,1],where='mid',color='#bb7441',label='S10 grey',lw=1)
                ax.step(hd,audit['baselineHz'][i],where='mid',color='#111111',label='Pooled',lw=1.5)
                ax.set(xlim=(0,360),ylim=(0,None),xlabel='Calibrated HD (degrees)',ylabel='Hz',title=f"Unit {int(audit['unitPool'][i])}")
                ax.legend(facecolor='white',framealpha=1,fontsize=8,ncol=3)
            fig.suptitle('Session9 + Session10 late-grey HD baseline',fontsize=14)
            fig.subplots_adjust(top=.9,bottom=.08,left=.07,right=.96,hspace=.62,wspace=.25)
            pdf.savefig(fig,facecolor='white',transparent=False);plt.close(fig)
    print(f'Saved {path.name}',flush=True)

def main():
    run=Path(sys.argv[1]);white_style()
    raw=load_rf_maps(run/RAW_FILENAME);corrected=load_rf_maps(run/CORRECTED_FILENAME)
    enabled=corrected[0].is_corrected
    audit=loadmat(run/'baseline_audit.mat',simplify_cells=True);summary=json.loads((run/'summary.json').read_text())
    rf_catalog(raw,run/'raw_rf.pdf',False)
    rf_catalog(corrected,run/'hd_baseline_s9_s10_rf.pdf',enabled)
    baseline_catalog(audit,summary,run/'baseline_diagnostics.pdf')
    with (run/'baseline_by_unit_hd.csv').open('w',newline='') as stream:
        writer=csv.writer(stream);writer.writerow(['unit_id','hd_start_deg','hd_end_deg','s9_spikes','s10_grey_spikes','s9_seconds','s10_grey_seconds','pooled_baseline_hz'])
        for i,uid in enumerate(audit['unitPool']):
            for h in range(30):writer.writerow([uid,h*12,(h+1)*12,*audit['sourceSpikeCounts'][i,h,:],*audit['sourceOccupancySec'][h,:],audit['baselineHz'][i,h]])
    # Final figure artifact: side-by-side raw and corrected maps, matched units.
    fig,axes=plt.subplots(2,2,figsize=(11,6.5),facecolor='white')
    for row,uid in enumerate([243,261]):
        for col,(docs,title) in enumerate([(raw,'Raw'),(corrected,'HD baseline subtracted' if enabled else 'Raw (subtraction disabled)')]):
            rf=docs.by_unit_id(uid);view=ResponseView(rf);ax=axes[row,col];white_axis(ax)
            values=view.window(0,200,'rate')[0]
            ax.step(rf.x_positions,values,where='mid',lw=1.7,color='#245f96');ax.axhline(0,color='#555555',lw=.7)
            ax.set(xlim=(-180,180),xlabel='Egocentric azimuth (degrees)',ylabel='ΔHz' if rf.is_corrected else 'Hz',title=f'Unit {uid} - {title}')
    fig.suptitle('Session10: '+('fixed onset-HD subtraction' if enabled else 'subtraction disabled')+' (0-200 ms response window)',fontsize=14)
    fig.text(.5,.018,'Baseline pools S9 and S10 late grey; 12-degree HD bins. Different background conditions intentionally pooled.',ha='center',fontsize=8.5,color='#17202b')
    fig.subplots_adjust(left=.085,right=.96,bottom=.12,top=.87,hspace=.5,wspace=.3)
    save(fig,run/'rf_comparison.png');plt.close(fig)
    # Complete signed GUI plotting/export path, without Tk, for visual QA.
    fig=plt.figure(figsize=(12,8),facecolor='white')
    draw_response(fig,corrected.by_unit_id(243),0,200,10,'rate',15)
    save(fig,ROOT/'qa/signed_response_export.png');plt.close(fig)
    print('Reports and comparison figure complete',flush=True)

if __name__=='__main__':main()
