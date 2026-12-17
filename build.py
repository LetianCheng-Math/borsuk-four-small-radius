"""Build with pdfLaTeX and add a page index and a small comparison plot."""
import os
import subprocess
from io import BytesIO
from pathlib import Path

import fitz
from pypdf import PdfReader, PdfWriter
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

os.chdir(Path(__file__).resolve().parent)
tmp = Path('tmp')
out = Path('output/pdf')
tmp.mkdir(exist_ok=True)
out.mkdir(parents=True, exist_ok=True)
for _ in range(2):
    res = subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',
                          '-no-shell-escape','-output-directory=tmp','paper.tex'],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if res.returncode:
        raise RuntimeError(res.stdout.decode('utf8','replace')[-1300:])
assert 'Overfull' not in (tmp/'paper.log').read_text('utf8',errors='replace')

nav = ['Results and scope','Projecting onto a simplex cone','The fifteen labels',
       'The endpoint constraints','The intermediate phase','Angular measure and affine bounds',
       'Integer verification','A three-phase obstruction','The enclosing ball and references']
doc = PdfReader(tmp/'paper.pdf')
assert len(doc.pages) == len(nav)
writer = PdfWriter()
green, ink, slate, line, copper = map(HexColor,['#006961','#182F44','#526879','#ABCBC8','#9E481C'])
for i, page in enumerate(doc.pages):
    w, h = float(page.mediabox.width), float(page.mediabox.height)
    buf = BytesIO()
    c = Canvas(buf, pagesize=(w,h))
    c.setStrokeColor(line)
    c.setLineWidth(.55)
    c.line(65,h-49,w-65,h-49)
    c.line(65,48,w-65,48)
    c.setFillColor(green)
    c.setFont('Helvetica-Bold',8.25)
    c.drawString(65,h-40,'DISCRETE GEOMETRY     /     BORSUK IN FOUR DIMENSIONS')
    c.setFillColor(slate)
    c.setFont('Helvetica',8.5)
    c.drawRightString(w-65,h-40,nav[i])
    c.drawString(65,32,'Research draft     /     17 December 2026')
    c.setFillColor(ink)
    c.setFont('Helvetica-Bold',8.5)
    c.drawRightString(w-65,32,f'{i+1:02}   /   {len(nav):02}')
    c.setFillColor(green)
    c.rect(65,47.3,(w-130)*(i+1)/len(nav),1.45,fill=1,stroke=0)
    if i == 0:
        c.setFont('Helvetica-Bold',8.5)
        c.drawString(65,139,'Squared circumradius divided by squared diameter')
        c.setFont('Helvetica',8)
        c.setFillColor(slate)
        c.drawRightString(w-65,139,'Detail from 0.30920 to 0.30943')
        x=lambda n: 80+(n-20)*(w-160)/23
        c.setStrokeColor(green)
        c.setLineWidth(2)
        c.line(x(20),103,x(36),103)
        c.setStrokeColor(line)
        c.setLineWidth(.7)
        c.setDash(2,2)
        c.line(x(36),103,x(43),103)
        c.setDash()
        for n,tag,up in [(20,'Pullagurla',False),(22,'Xiang',True),(36,'Theorem 1',False),(43,'Proposition 2',True)]:
            hue = copper if n==43 else green
            c.setFillColor(hue)
            c.circle(x(n),103,3.05,fill=1,stroke=0)
            xx=min(w-93,max(91,x(n)))
            c.setFont('Helvetica-Bold',8.5)
            c.drawCentredString(xx,122 if up else 87,'0.309'+str(n))
            c.setFillColor(slate)
            c.setFont('Helvetica',8)
            c.drawCentredString(xx,111 if up else 76,tag)
    c.save()
    buf.seek(0)
    page.merge_page(PdfReader(buf).pages[0])
    writer.add_page(page)
    writer.add_outline_item(nav[i],i)
writer.add_metadata({'/Title':'Five-part Borsuk partitions at small radius in four dimensions',
                     '/Author':'Letian Cheng','/Subject':'Computer-assisted bound and a three-phase obstruction'})
target=out/'paper.pdf'
with target.open('wb') as f:
    writer.write(f)
with fitz.open(target) as pdf:
    assert len(pdf.get_toc()) == len(nav)
    links={x['uri'] for p in pdf for x in p.get_links() if 'uri' in x}
    assert len(links)==6 and all(a.startswith('https://') for a in links)
    for i,p in enumerate(pdf):
        rows=[r for r in p.get_text('blocks') if 51<r[1]<p.rect.height-49]
        bottom=max(r[3] for r in rows if i or r[1]<p.rect.height-150)
        print(i+1,round(bottom))
        assert min(r[0] for r in rows)>55 and max(r[2] for r in rows)<p.rect.width-55
        assert bottom < p.rect.height - (52 if i else 151)
print('Checked PDF links, bookmarks and page bounds.')
