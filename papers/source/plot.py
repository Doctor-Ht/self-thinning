"""Build the vector figure and the independent-deletion control, using q(t) from
the reflection principle and a normalized integral form of Bessel functions."""
import csv
from pathlib import Path
from math import log2
import numpy as np
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
here=Path(__file__).resolve().parent
data=here.parents[1]/'simulations'
def read(fname):
    with (data/fname).open(encoding='utf8') as f:
        return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
rows=[r for r in read('pooled.csv') if r['d']==1 and r['bias']==0 and r['time']<=2**14]
t=2**np.linspace(0,14,141)
def quadrature(T,k):
    g,w=np.polynomial.legendre.leggauss(k)
    x=(g+1)*np.pi/2
    a=-4*np.sin(x/2)**2
    b=w*(1+np.cos(x))/2
    def q(v):
        return np.exp(np.asarray(v)[...,None]*a)@b
    u=(g+1)/2
    # change of variable s/t=u^2 in the control integral
    return q(T),q(T)*((1/q(T[:,None]*u**2))@(w*u))
Q,Fctrl=quadrature(t,256)
qa,fa=quadrature(t,192)
error=max(abs(qa-Q).max(),abs(fa-Fctrl).max())
print("control grid stability",error)
assert error<1e-7
vc=read('voter_check.csv')
assert np.max(abs(quadrature(np.array([r['t'] for r in vc]),112)[0]-
                  np.array([r['survival'] for r in vc])))<1e-12
Fvote=.75-np.expm1(-4*t)/(16*t)
with (data/'control.csv').open('w',encoding='utf8',newline='') as fp:
    w=csv.writer(fp)
    w.writerow(['time','survival_same','F_voter','F_independent'])
    w.writerows(zip(t,Q,Fvote,Fctrl))
print('final voter, independent',Fvote[-1],Fctrl[-1])
pdfmetrics.registerFont(TTFont('zh','C:/Windows/Fonts/msyh.ttc',subfontIndex=0))
pdfmetrics.registerFont(TTFont('en','C:/Windows/Fonts/arial.ttf'))
c=Canvas(str(here/'history.pdf'),pagesize=(481,154),invariant=1)
c.setTitle('一维模型中的历史保留份额')
c.setAuthor('数学生态学研究笔记')
teal='#006D60'; clay='#AF501E'; navy='#345175'; gray='#46616C'
def label(x,y,s,col=gray,sz=9,font='zh',pos='left'):
    c.setFillColor(HexColor(col)); c.setFont(font,sz)
    {'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[pos](x,y,s)
def X(v):return 33+340*log2(v)/14
def Y(v):return 25+(v-.65)*665
def line(pts,col,width=1):
    c.setStrokeColor(HexColor(col));c.setLineWidth(width);c.setLineJoin(1)
    p=c.beginPath();p.moveTo(*pts[0])
    for xy in pts[1:]:p.lineTo(*xy)
    c.drawPath(p)
for y in [.65,.7,.75,.8]:
    label(26,Y(y)-3,'%.2f'%y,gray,9,'en','right')
    line([(33,Y(y)),(373,Y(y))],'#C9DBD9',.55)
for i in range(0,15,2):
    x=X(2**i)
    line([(x,24),(x,21)],gray,.6)
    label(x,10,str(2**i),gray,8.7,'en','center')
label(481,9,'时间 t（对数轴）',gray,8.5,pos='right')
label(2,143,'F(t)',gray,9.5,'en')
line([(33,25),(33,140)],'#C9DBD9',.55)
line([(X(v),Y(y)) for v,y in zip(t,Fvote)],teal,1.8)
c.setDash(4,2.1)
line([(X(v),Y(y)) for v,y in zip(t,Fctrl)],navy,1.6)
c.setDash()
line([(X(r['time']),Y(r['F'])) for r in rows],clay,1.2)
for r in rows:
    c.setFillColor(HexColor(clay));c.circle(X(r['time']),Y(r['F']),1.6,stroke=0,fill=1)
label(382,Y(.75)-3,'投票者模型   3/4',teal,9.6)
label(382,Y(.70)-3,'固定点模拟',clay,9.6)
label(382,Y(2/3)-3,'独立死亡     2/3',navy,9.6)
c.showPage();c.save()
