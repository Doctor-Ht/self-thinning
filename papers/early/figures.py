from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor as C
from pathlib import Path
import math,csv,os
os.chdir(Path(__file__).parent)
for key,filename in {'zh':'msyh.ttc','bold':'msyhbd.ttc','n':'arial.ttf','nb':'arialbd.ttf'}.items():
    pdfmetrics.registerFont(TTFont(key,'C:/Windows/Fonts/'+filename,subfontIndex=0))
ink='#142E35';teal='#007768';orange='#BA552C';muted='#49636A';line='#CADAD9'
def txt(c,x,y,s,sz=10,f='zh',color=ink,align='left'):
    c.setFillColor(C(color));c.setFont(f,sz)
    {'left':c.drawString,'right':c.drawRightString,'mid':c.drawCentredString}[align](x,y,s)
def rule(c,x,y,a,b,col=line,w=.75):
    c.setLineWidth(w);c.setStrokeColor(C(col));c.line(x,y,a,b)
def dot(c,x,y,r,col,edge=None):
    c.setFillColor(C(col));c.setStrokeColor(C(edge or col));c.setLineWidth(.8)
    c.circle(x,y,r,stroke=int(edge is not None),fill=1)
def poly(c,pts,fill,edge):
    p=c.beginPath();p.moveTo(*pts[0])
    for z in pts[1:]:p.lineTo(*z)
    p.close();c.setLineWidth(.8);c.setFillColor(C(fill));c.setStrokeColor(C(edge));c.drawPath(p,stroke=1,fill=1)
def cell(s,points,W,H):
    pts=[(0,0),(W,0),(W,H),(0,H)]
    for q in points:
        if q==s:continue
        dx,dy=q[0]-s[0],q[1]-s[1]
        h=(q[0]**2+q[1]**2-s[0]**2-s[1]**2)*.5
        def f(a):return a[0]*dx+a[1]*dy-h
        out=[]
        for a,b in zip(pts[-1:]+pts[:-1],pts):
            if (f(a)>0)!=(f(b)>0):
                t=f(a)/(f(a)-f(b));out.append((a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1])))
            if f(b)<=0:out.append(b)
        pts=out
    return pts
c=Canvas('local.pdf',pagesize=(512,185))
W,H=232,125
A=(91,74);B=(124,59)
raw=[(17,99),(75,111),(137,100),(192,106),(222,73),(31,48),(8,17),(63,28),(98,12),(144,25),(176,70),(200,14),A,B]
old=cell(B,raw,W,H)
for k in range(2):
    x=2+276*k
    c.saveState(); c.translate(x,30)
    points=[p for p in raw if k==0 or p!=B]
    for z in points:
        fill='#F2F6F5' if z!=A else '#BDE7DD'
        if z==B:fill='#F7D5BE'
        poly(c,cell(z,points,W,H),fill,'#ABC4C3')
    if k:
        c.setDash(3,2)
        for a,b in zip(old,old[1:]+old[:1]):rule(c,*a,*b,orange,1.1)
        c.setDash()
    else:
        rule(c,*A,*B,ink,1.2)
    for z in points:
        color=teal if z==A else (orange if z==B else '#48666D')
        dot(c,*z,4.4 if z in [A,B] else 2.9,color,'#FFFFFF')
    txt(c,77,78,'A',11,'nb',teal)
    if not k:txt(c,131,58,'B',11,'nb',orange)
    else:
        for d in [-1,1]:rule(c,B[0]-3,B[1]-d*3,B[0]+3,B[1]+d*3,orange,1.2)
    txt(c,0,136,['竞争前','B 死亡后'][k],11,'bold')
    txt(c,0,-18,['每块地的资源归距离最近的植株。','虚线圈出 B 原来获取资源的区域。'][k],9.2,'zh',muted)
    c.restoreState()
rule(c,243,93,269,93,muted,1.1)
for a in [-1,1]:rule(c,263,93+a*4,269,93,muted,1.1)
c.showPage();c.save()
if not Path('../../simulations/early/curves.csv').exists():quit()
def read(file):
    with open('../../simulations/early/'+file+'.csv',encoding='utf-8') as f:return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
curves=read('curves')
c=Canvas('curves.pdf',pagesize=(512,230))
for i,alpha in enumerate([1,.5]):
    d=[r for r in curves if r['alpha']==alpha]
    left=i*261+38;bottom=37;w=206;h=148
    color=[teal,orange][i]
    txt(c,left-25,211,['竞争时间与距离成正比','竞争时间与距离的平方根成正比'][i],10,'bold',color)
    txt(c,left-25,194,'平均单株生物量',8.6,'zh',muted)
    xmin,xmax=-4,0
    ymin,ymax=-1,5.65
    def X(z):return left+w*(math.log10(z)-xmin)/(xmax-xmin)
    def Y(z):return bottom+h*(math.log10(z)-ymin)/(ymax-ymin)
    for pow in [-4,-3,-2,-1,0]:
        x=X(10**pow);rule(c,x,bottom,x,bottom+h,'#DCE6E5',.62)
        txt(c,x,bottom-12,['0.0001','0.001','0.01','0.1','1'][pow+4],8,'n',muted,'mid')
    for pow in [-1,0,1,2,3,4,5]:
        y=Y(10**pow);rule(c,left,y,left+w,y,'#DCE6E5',.62)
        txt(c,left-5,y-2.8,['0.1','1','10','100','1 k','10 k','100 k'][pow+1],8,'n',muted,'right')
    txt(c,left+w/2,4,'存活密度',8.6,'zh',muted,'mid')
    coords=[(X(r['density']),Y(r['mean_mass'])) for r in d]
    for p,q in zip(coords,coords[1:]):rule(c,*p,*q,color,1.35)
    for j,((x,y),r) in enumerate(zip(coords,d)):
        assert left<=x<=left+w and bottom<=y<=bottom+h
        dot(c,x,y,2.2,color if 8-1e-6<=r['ell']<=32+1e-6 else '#FFFFFF',color)
    ref=next(r for r in d if abs(r['ell']-16)<1e-6)
    beta=1+alpha/2
    c.setDash(4,2)
    k=ref['mean_mass']*ref['density']**beta
    xmin2=max(.00014,(k*5/180000)**(1/beta))
    xmax2=min(.6,xmin2*100)
    rule(c,X(xmin2),Y(k*5*xmin2**(-beta)),X(xmax2),Y(k*5*xmax2**(-beta)),ink,1.05)
    c.setDash()
    txt(c,X(xmax2)+3,Y(k*5*xmax2**(-beta))+3,'−%.2f'%beta,9.4,'bold',ink)
c.showPage();c.save()
