"""Regenerate the original vector diagrams from the displayed formulas."""
from pathlib import Path
from math import erfc, sqrt
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
p=Path(__file__).resolve().parent/'figures'
p.mkdir(exist_ok=True)
ink='#172f45'
soft='#486679'
teal='#006D63'
muted='#DCE9EB'
gold='#B35420'
pale='#F1F6F6'
white='#FFFFFF'
navy='#264E78'
def start(name,height):
    global c
    c=canvas.Canvas(str(p/(name+'.pdf')),pagesize=(430,height),invariant=1)
    c.setTitle(name.replace('-',' ').title())
    c.setAuthor('Anton Standrik')
def txt(x,y,s,size=9,color=ink,align='l',bold=False):
    c.setFillColor(HexColor(color))
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    getattr(c,{'l':'drawString','c':'drawCentredString','r':'drawRightString'}[align])(x,y,s)
def line(x,y,xx,yy,color=muted,lw=.65):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(lw);c.line(x,y,xx,yy)
def box(x,y,w,h,color):
    c.setFillColor(HexColor(color))
    c.roundRect(x,y,w,h,1.3,fill=1,stroke=0)
def dot(x,y,r,color):
    c.setFillColor(HexColor(color));c.circle(x,y,r,fill=1,stroke=0)
def profile(d,c0):
    return .5*erfc(sqrt(c0*2**(-d)/8))

start('profiles',193)
x=lambda d:40+(d+2)*372/12
y=lambda p:29+254*p
txt(3,180,'Probability of reaching the mean',9.1,ink,bold=True)
for left,col,cap,style in ((176,teal,'Log-concave, c = 24',False),(303,gold,'Negative gamma, c = 6',True)):
    if style:c.setDash(4,2)
    line(left,183,left+14,183,col,2.1)
    c.setDash()
    txt(left+18,180,cap,8.1,col,bold=True)
for j in range(6):
    a=j/10
    line(x(-2),y(a),x(10),y(a))
    txt(34,y(a)-2.5,f'{j*10}%',8,soft,'r')
for d in range(-2,11,2):
    line(x(d),y(0),x(d),y(0)-3,soft)
    txt(x(d),y(0)-13,str(d),8,soft,'c')
line(x(-2),y(0),x(10),y(0),soft)
line(x(-2),y(0),x(-2),y(.5),soft)
a=profile(4,24)
assert abs(a-profile(2,6))<1e-15
assert abs(a-.27014568730371)<1e-13
c.setDash(2,2)
for d in (2,4):line(x(d),y(0),x(d),y(a),soft,.7)
c.setDash()
line(x(2),y(a),x(4),y(a),ink,.85)
for c0,col in ((6,gold),(24,teal)):
    path=c.beginPath()
    for i in range(601):
        d=-2+i/50
        (path.lineTo if i else path.moveTo)(x(d),y(profile(d,c0)))
    c.setStrokeColor(HexColor(col))
    c.setLineWidth(2.0)
    if c0==6:c.setDash(6.5,3)
    c.drawPath(path,stroke=1)
    c.setDash()
txt(x(3.18),y(a)+4.5,'2 bits',8,ink,'c',True)
for d,col in [(2,gold),(4,teal)]:
    dot(x(d),y(a),3.5,white);dot(x(d),y(a),2.55,col)
txt(225,1,'Offset d in window length r',8.2,ink,'c',True)
c.save()

start('localization',155)
txt(5,143,'A    The two observed ends',9.7,ink,bold=True)
for j in range(11):
    for i,Y in enumerate([115,95]):
        vis=(i*3<=j<8+i*3)
        color=teal if 3<=j<8 else navy
        if vis:
            box(98+25*j,Y,23,16,color)
            txt(109.5+25*j,Y+5,str(j),7.6,white,'c',True)
txt(7,120,'Table 0',8.5,ink,bold=True);txt(7,100,'Table h',8.5,ink,bold=True)
line(174,91,296,91,teal,1.2)
txt(235,80,'Common core of r - h sites',8,teal,'c',True)
txt(5,60,'B    Products over separated intervals',9.7,ink,bold=True)
for k in range(3):
    left=6+k*144
    box(left,34,94,16,navy);txt(left+47,39,'Observed block',7.8,white,'c',True)
    box(left+94,34,16,16,muted);box(left+110,34,11,16,pale);box(left+121,34,16,16,muted)
    txt(left+115,23,'Gap',8,soft,'c')
line(4,16,424,16,muted)
txt(6,4,'Grey collars bound the effect of the exterior after conditioning on a specified peak.',8.1,soft)
c.save()
start('cell-pairs',204)
txt(6,192,'A    One table',9.5,teal,bold=True)
txt(219,192,'B    Two tables, shifted by h',9.5,navy,bold=True)
for offset,h,colour in ((8,0,teal),(222,2,navy)):
    rows=('001001','000001' if not h else '000111')
    assert sum(b!=d for b,d in zip(rows[0][h:],rows[1]))==1
    for j,row in enumerate(rows):
        for k,char in enumerate(row):
            ix=j*h+k
            fig=offset+21*ix
            cl=gold if ix==2 else colour if h<=ix<6 else soft
            box(fig,161-25*j,19,19,cl)
            txt(fig+9.5,167-25*j,char,9.2,white,'c',True)
    txt(offset,117,'Two orientations of one edge' if not h else 'One differing bit in the common core',8.6,ink,bold=True)
    txt(offset,102,'Contribution from span zero' if not h else 'Contribution from all positive spans',8.1,soft)
    txt(offset,77,'8' if not h else '16',19,colour,bold=True)
    txt(offset+(20 if not h else 30),80,'= 2 x 4' if not h else '= 4 x 4',9.3,ink,bold=True)
line(201,72,201,187,muted)
line(6,66,424,66,muted)
txt(6,52,'C    Leading coefficient by span for log-concave entries',9.3,ink,bold=True)
axis=6
for i,size in enumerate([8,8,4,2,1,1]):
    width=size*(418/24)
    box(axis+.5,26,width-1,19,teal if not i else (navy if i%2==1 else '#446B92'))
    txt(axis+width/2,32,str(size),9.7,white,'c',True)
    if i<4:
        txt(axis+width/2,13,'h = '+str(i) if i<2 else str(i),8.1,soft,'c')
    if i==4:txt(axis+width/2-1,13,'4',8.1,soft,'c')
    if i==5:txt(axis+width/2+1,13,'5+',8.1,soft,'c')
    axis+=width
assert abs(axis-424)<1e-8
c.save()
