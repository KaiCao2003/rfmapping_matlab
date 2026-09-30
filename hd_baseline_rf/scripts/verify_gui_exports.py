"""Exercise real Tk controls and export callbacks on a recorded session run."""
from pathlib import Path
import argparse
import csv
import json
import sys
from unittest.mock import patch
import numpy as np
from PIL import Image

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'gui'))
from hd_baseline_gui import BaselineRFWindow,white_style
from hd_baseline_viewer.response import ResponseView

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('run_dir',type=Path)
args=parser.parse_args()
output=ROOT/'qa/gui_exports';output.mkdir(exist_ok=True)
white_style();window=BaselineRFWindow(args.run_dir,243)
results=[]
try:
    for kind,mode,start,end in [('Corrected','count',0,200),('Corrected','rate',-20,80),('Raw','count',0,200)]:
        window.kind.set(kind);window.mode.set(mode)
        window.start.set(str(start));window.end.set(str(end));window.bin_ms.set('10')
        window.redraw();window.update()
        fig=window.figures[0]
        bounds=fig.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.dpi_scale_trans)
        assert bounds.x0>=-1 and bounds.y0>=-1 and bounds.x1<=fig.bbox.width+1 and bounds.y1<=fig.bbox.height+1
        path=output/f'unit243_{kind.lower()}_{mode}.csv'
        with patch('hd_baseline_gui.filedialog.asksaveasfilename',return_value=str(path)):
            window.export_csv()
        with path.open() as stream:rows=list(csv.DictReader(stream))
        actual=np.array([float(row['response']) for row in rows])
        expected=ResponseView(window.current_rf).window(start,end,mode).ravel()
        np.testing.assert_allclose(actual,expected,rtol=0,atol=1e-10)
        assert all(row['units']==ResponseView(window.current_rf).label(mode) for row in rows)
        if kind=='Corrected':
            assert np.any(actual<0) and np.any(actual!=np.floor(actual))
        else:
            assert np.all(actual>=0) and np.all(actual==np.floor(actual))
        if kind=='Corrected' and mode=='rate':
            assert 'ΔHz' in rows[0]['units']
            denominator=window.current_rf.presentation_counts.ravel()*(end-start)/1000
            np.testing.assert_allclose(actual,ResponseView(window.current_rf).counts(start,end).ravel()/denominator,rtol=0,atol=1e-10)
        results.append(dict(response=kind,mode=mode,window_ms=[start,end],rows=len(rows),minimum=float(actual.min()),values_match=True))
    window.kind.set('Corrected');window.mode.set('rate');window.redraw();window.update()
    for tab in (0,1):
        window.tabs.select(tab);window.update()
        path=output/('signed_response.png' if tab==0 else 'baseline_curves.png')
        with patch('hd_baseline_gui.filedialog.asksaveasfilename',return_value=str(path)):
            window.export_figure()
        fig=window.figures[tab]
        assert fig.get_facecolor()==(1,1,1,1)
        assert all(ax.get_facecolor()==(1,1,1,1) for ax in fig.axes)
        with Image.open(path) as im:
            rgba=im.convert('RGBA')
            assert rgba.getpixel((0,0))==(255,255,255,255)
            assert rgba.getchannel('A').getextrema()==(255,255)
    result=dict(run_id=args.run_dir.name,unit=243,csv_exports=results,figure_exports_opaque_white=True,actual_tk_callbacks=True)
    (ROOT/'qa/gui_export_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
finally:
    window.destroy()
