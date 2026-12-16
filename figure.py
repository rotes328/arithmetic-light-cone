"""Regenerate the optional vector figure using ReportLab and DejaVu Sans."""
import itertools
import math
from pathlib import Path
import os
from check import packed
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
fonts = Path(os.environ.get('DEJAVU_DIR', '/usr/share/fonts/truetype/dejavu'))
for key,tail in [('H',''),('B','-Bold')]:
    fm.registerFont(TTFont(key,str(fonts / ('DejaVuSans'+tail+'.ttf'))))
states=packed(8)
def hit(T,X,Y,Z):
    a,b=(T+Z)//2,(T-Z)//2
    return bool((states[a,b]>>((4+X//2)*9+(4+Y//2)))&1)
c=canvas.Canvas('section6.pdf',pagesize=(447,215),invariant=1)
c.setAuthor("Mike Rotella with OpenAI ChatGPT assistance")
c.setTitle('An exact section at T = 6 and Z = 0')
ink='#183049';sea='#00665f';copper='#B24928';muted='#405c70';grid='#c5d5db'
def color(h):return HexColor(h)
def label(x,y,s,size=10,f='H',col=ink,align='l'):
    c.setFillColor(color(col)); c.setFont(f,size)
    assert x+fm.stringWidth(s,f,size)<448 or align=='c',s
    (c.drawString if align=='l' else c.drawCentredString)(x,y,s)
def segment(x,y,u,v,col=grid,wt=.5):
    c.setStrokeColor(color(col));c.setLineWidth(wt);c.line(x,y,u,v)
def dot(x,y,yes):
    if yes:
        c.setFillColor(color(sea));c.circle(x,y,3.9,fill=1,stroke=0)
    else:
        for s in [1,-1]:segment(x-3.5,y-3.5*s,x+3.5,y+3.5*s,copper,2.3)
X,Y=110,108
c.setFillColor(color('#f3f8f8')); c.setStrokeColor(color('#658a9d'));c.setLineWidth(1.1)
c.circle(X,Y,84,stroke=1,fill=1)
for j in range(-6,7,2):
    r=math.sqrt(36-j*j)*14
    segment(X+14*j,Y-r,X+14*j,Y+r,grid if j else '#87a7b4',.6 if j else .9)
    segment(X-r,Y+14*j,X+r,Y+14*j,grid if j else '#87a7b4',.6 if j else .9)
    label(X+14*j,6,str(j).replace('-','−'),8,'H',muted,'c')
    label(10,Y+14*j-3,str(j).replace('-','−'),8,'H',muted,'c')
label(206,105,'X',9,'B',sea)
label(107,204,'Y',9,'B',sea)
for x,y in itertools.product(range(-6,7,2),repeat=2):
    if x*x+y*y<=36:dot(X+x*14,Y+y*14,hit(6,x,y,0))
c.setStrokeColor(color(copper)); c.setLineWidth(1); c.circle(166,164,8.5,stroke=1,fill=0)
segment(174.5,164,221,164,copper,1)
label(233,188,'A cross section at T = 6, Z = 0',11,'B',ink)
label(233,161,'The hole at (4, 4)',10,'B',copper)
label(233,144,'Its radius is √32, which is less than 6.',9,'H',ink)
label(233,128,'It is strictly inside the circle.',9,'H',ink)
segment(233,115,433,115)
dot(238,97,True);label(252,94,'25 reachable points',9.7,'B',sea)
dot(238,76,False);label(252,73,'4 unreachable points',9.7,'B',copper)
label(233,47,'Each dot or cross is one lattice point.',9,'H',muted)
label(233,32,'The circle marks the cone boundary.',9,'H',muted)
c.showPage();c.save()
