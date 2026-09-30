#!/usr/bin/env python3
"""Standalone Python/Tk viewer derived from the existing validated RF viewer.

The original viewer source snapshot is in upstream/. This focused front end
uses a private copy of its streaming RF model, with signed response handling.
No imports, preferences, auto-discovery or writes touch the installed viewer.
"""
from pathlib import Path
import argparse
import csv
import json
import os
import sys
os.environ['MPLCONFIGDIR']=str(Path(__file__).resolve().parents[1]/'runtime'/f'matplotlib-{sys.platform}')
import tkinter as tk
from tkinter import ttk,filedialog,messagebox
import numpy as np
from scipy.io import loadmat
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg,NavigationToolbar2Tk
from hd_baseline_viewer.rf_dataset import load_rf_maps
from hd_baseline_viewer.response import ResponseView,RAW_FILENAME,CORRECTED_FILENAME
from hd_baseline_viewer.plotting import white_style,draw_response,draw_baseline,draw_saved_baseline

class BaselineRFWindow(tk.Tk):
    def __init__(self,run_dir,unit_id):
        super().__init__()
        self.title('HD Baseline RF - independent viewer')
        self.geometry('1320x920');self.minsize(1050,780);self.configure(background='white')
        style=ttk.Style(self);style.theme_use('clam')
        style.configure('.',background='white',foreground='#17202b',fieldbackground='white')
        style.configure('TNotebook.Tab',padding=(14,8))
        self.run_dir=Path(run_dir)
        self.summary=json.loads((self.run_dir/'summary.json').read_text())
        self.poisson_removal=self.summary['metadata']['method']=='onset_hd_poisson_spike_removal'
        self.saved_tuning=self.poisson_removal or self.summary['metadata']['method']=='saved_hd_tuning_curve_subtraction'
        corrected_file=self.summary['correctedFile'] if self.saved_tuning else CORRECTED_FILENAME
        self.documents={'Corrected':load_rf_maps(self.run_dir/corrected_file),'Raw':load_rf_maps(self.run_dir/RAW_FILENAME)}
        self.audit=loadmat(self.run_dir/'baseline_audit.mat',simplify_cells=True)
        ids=self.documents['Corrected'].unit_ids
        assert unit_id in ids
        self.unit=tk.StringVar(value=str(unit_id));self.kind=tk.StringVar(value='Corrected');self.mode=tk.StringVar(value='rate')
        self.start=tk.StringVar(value='-100');self.end=tk.StringVar(value='400');self.bin_ms=tk.StringVar(value='20')
        self.selected_col=0
        header=ttk.Frame(self,padding=(14,10));header.pack(fill='x')
        ttk.Label(header,text='HD baseline RF',font=('Arial',17,'bold')).pack(side='left')
        detail='Session9 + Session10 late grey  |  onset HD  |  12-degree bins'
        if self.saved_tuning:
            meta=self.summary['metadata']
            detail=f"Session {meta['sourceSessions'][0]} saved tuning  |  onset HD  |  {meta['hdBinWidthDeg']:g}-degree bins"
            if self.poisson_removal:detail+=f"  |  Poisson removal, seed {meta['randomSeed']}"
        ttk.Label(header,text=detail,font=('Arial',10)).pack(side='right')
        row=ttk.Frame(self,padding=(14,2));row.pack(fill='x')
        for label,var,choices,width in [('Unit',self.unit,[str(x) for x in ids],8),('Response',self.kind,['Corrected','Raw'],12),('Units',self.mode,['rate','count'],8)]:
            ttk.Label(row,text=label).pack(side='left',padx=(0,5));widget=ttk.Combobox(row,textvariable=var,values=choices,width=width,state='readonly');widget.pack(side='left',padx=(0,16));widget.bind('<<ComboboxSelected>>',self.redraw)
        for label,var in [('Start ms',self.start),('End ms',self.end),('Display bin ms',self.bin_ms)]:
            ttk.Label(row,text=label).pack(side='left',padx=(0,5));entry=ttk.Entry(row,textvariable=var,width=6);entry.pack(side='left',padx=(0,12));entry.bind('<Return>',self.redraw)
        ttk.Button(row,text='Apply',command=self.redraw).pack(side='left')
        ttk.Button(row,text='Export figure',command=self.export_figure).pack(side='right',padx=5)
        ttk.Button(row,text='Export CSV',command=self.export_csv).pack(side='right',padx=5)
        self.note=ttk.Label(self,text='',padding=(14,8));self.note.pack(fill='x')
        self.tabs=ttk.Notebook(self);self.tabs.pack(fill='both',expand=True,padx=10,pady=(0,8))
        self.figures=[];self.canvases=[]
        for name in ['RF and timeline','HD baseline']:
            frame=ttk.Frame(self.tabs);self.tabs.add(frame,text=name)
            figure=Figure(figsize=(12,7),dpi=100,facecolor='white')
            canvas=FigureCanvasTkAgg(figure,master=frame);canvas.get_tk_widget().configure(background='white');canvas.get_tk_widget().pack(fill='both',expand=True)
            NavigationToolbar2Tk(canvas,frame).update()
            self.figures.append(figure);self.canvases.append(canvas)
        self.canvases[0].mpl_connect('button_press_event',self.select_position)
        self.protocol('WM_DELETE_WINDOW',self.destroy)
        self.redraw()

    @property
    def current_rf(self):return self.documents[self.kind.get()].by_unit_id(int(self.unit.get()))

    def redraw(self,event=None):
        try:
            rf=self.current_rf
            self.selected_col=min(self.selected_col,rf.n_x-1)
            self.map_axis=draw_response(self.figures[0],rf,float(self.start.get()),float(self.end.get()),float(self.bin_ms.get()),self.mode.get(),self.selected_col)
            baseline_plot=draw_saved_baseline if self.saved_tuning else draw_baseline
            baseline_plot(self.figures[1],self.audit,int(np.flatnonzero(self.audit['unitPool']==rf.unit_id)[0]))
            self.note.configure(text=f'{ResponseView(rf).label(self.mode.get())}  |  Sum mode  |  Click an RF cell to inspect its timeline.  |  Entropy and automatic RF classification are not applied to residuals.')
            if self.poisson_removal:
                self.note.configure(text='Remaining spikes after Poisson removal' if self.kind.get()=='Corrected' else 'Original recorded spikes')
            for canvas in self.canvases:canvas.draw()
        except (ValueError,KeyError) as exc:
            messagebox.showerror('Invalid selection',str(exc),parent=self)

    def select_position(self,event):
        if event.inaxes is self.map_axis and event.xdata is not None:
            self.selected_col=min(self.current_rf.n_x-1,max(0,int((event.xdata+180)/360*self.current_rf.n_x)))
            self.redraw()

    def export_figure(self):
        output=self.run_dir/'gui_exports';output.mkdir(exist_ok=True)
        name=filedialog.asksaveasfilename(parent=self,initialdir=output,initialfile=f'unit_{self.unit.get()}_{self.kind.get().lower()}.pdf',defaultextension='.pdf',filetypes=[('PDF','*.pdf'),('PNG','*.png')])
        if name:
            fig=self.figures[self.tabs.index(self.tabs.select())]
            fig.savefig(name,dpi=180,facecolor='white',transparent=False)

    def export_csv(self):
        output=self.run_dir/'gui_exports';output.mkdir(exist_ok=True)
        name=filedialog.asksaveasfilename(parent=self,initialdir=output,initialfile=f'unit_{self.unit.get()}_{self.kind.get().lower()}.csv',defaultextension='.csv',filetypes=[('CSV','*.csv')])
        if name:
            rf=self.current_rf;view=ResponseView(rf);values=view.window(float(self.start.get()),float(self.end.get()),self.mode.get())
            with open(name,'w',newline='') as stream:
                writer=csv.writer(stream);writer.writerow(['unit_id','row','col','azimuth_deg','response','units','start_ms','end_ms','presentation_count'])
                for y in range(rf.n_y):
                    for x in range(rf.n_x):writer.writerow([rf.unit_id,y+1,x+1,rf.x_positions[x],values[y,x],view.label(self.mode.get()),self.start.get(),self.end.get(),rf.presentation_counts[y,x]])

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir',type=Path,required=True)
    parser.add_argument('--unit',type=int,default=243)
    parser.add_argument('--smoke-test',type=Path,help='Render the real Tk window and save a screenshot, then exit')
    args=parser.parse_args();white_style();window=BaselineRFWindow(args.run_dir,args.unit)
    if args.smoke_test:
        window.update_idletasks();window.update()
        window.kind.set('Raw');window.redraw();window.update()
        window.kind.set('Corrected');window.start.set('0');window.end.set('200');window.bin_ms.set('10');window.redraw();window.update()
        from PIL import ImageGrab
        import os
        screenshot=ImageGrab.grab(xdisplay=os.environ['DISPLAY'])
        screenshot.save(args.smoke_test)
        minimum=float(np.min(window.current_rf.spike_counts))
        assert minimum>=0 if window.poisson_removal else minimum<0
        (args.smoke_test.parent/'gui_smoke.json').write_text(json.dumps(dict(unit=args.unit,minimum=minimum,response_switch=True,time_window_ms=[0,200],display_bin_ms=10,screenshot=str(args.smoke_test)),indent=2)+'\n')
        window.destroy()
    else:window.mainloop()

if __name__=='__main__':main()
