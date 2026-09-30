"""Render all PDF pages for visual review; inspect page size/text/background."""
from pathlib import Path
import sys,json,subprocess
from PIL import Image,ImageOps,ImageDraw
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[1]
run=Path(sys.argv[1]);qa=ROOT/'qa/pdf_pages';qa.mkdir(exist_ok=True)
results=[]
for name,expected in [('raw_rf',26),('hd_baseline_s9_s10_rf',26),('baseline_diagnostics',27)]:
    reader=PdfReader(run/f'{name}.pdf')
    assert len(reader.pages)==expected
    assert all((page.extract_text() or '').strip() for page in reader.pages)
    subprocess.run(['pdftoppm','-scale-to','850','-png',str(run/f'{name}.pdf'),str(qa/name)],check=True)
    paths=sorted(qa.glob(name+'-*.png'))
    assert len(paths)==expected
    for p in paths:
        with Image.open(p) as img:
            rgb=img.convert('RGB');w,h=rgb.size
            assert all(rgb.getpixel(v)==(255,255,255) for v in [(0,0),(w-1,0),(0,h-1),(w-1,h-1)])
    thumb=(300,300);cols=4;rows=(len(paths)+cols-1)//cols
    sheet=Image.new('RGB',(cols*thumb[0],rows*(thumb[1]+22)),color='white');draw=ImageDraw.Draw(sheet)
    for i,p in enumerate(paths):
        with Image.open(p) as img:im=ImageOps.contain(img.convert('RGB'),thumb)
        x=(i%cols)*thumb[0];y=(i//cols)*(thumb[1]+22)
        sheet.paste(im,(x+(thumb[0]-im.width)//2,y));draw.text((x+8,y+thumb[1]+3),f'{name} page {i+1}',fill='#17202b')
    sheet.save(ROOT/'qa'/f'{name}_contact.png')
    results.append(dict(file=name+'.pdf',pages=len(paths),all_pages_rendered=True,corners_opaque_white=True,all_pages_have_text=True))
(ROOT/'qa/pdf_validation.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
