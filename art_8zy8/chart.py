"""A LARGER SEA -- engraved chart.  The best arrangement found (simulated annealing, not proved least) for a bigger sea,
drawn in plan; beside it its rose (every beam carried to one centre, length = islands lit, under the hairlines of what each
bearing could light) and the table of what is known.
usage: chart.py W n beams.txt table.json out.png"""
import sys, json, math, numpy as np
from scipy.ndimage import gaussian_filter
from PIL import Image, ImageDraw, ImageFont
W=int(sys.argv[1]); n=int(sys.argv[2]); BF=sys.argv[3]; TAB=json.load(open(sys.argv[4])); OUT=sys.argv[5]
S=W/2048.0; SS=2; Q=W*SS; s=S*SS
B=[tuple(map(int,l.split())) for l in open(BF) if l.strip()]; beams=[((a,b),(c,d)) for a,b,c,d in B]; m=len(beams); LH={a for a,b in beams}
def noise(shape,sig,seed):
    r=np.random.default_rng(seed).standard_normal(shape).astype(np.float32); r=gaussian_filter(r,sig,mode='wrap'); r-=r.mean(); return r/r.std()
ink=Image.new('L',(Q,Q),0); red=Image.new('L',(Q,Q),0); di=ImageDraw.Draw(ink); dr_=ImageDraw.Draw(red)
lw=lambda v: max(int(round(v*s)),1)
def vg(a,b):
    dx,dy=b[0]-a[0],b[1]-a[1]; g=math.gcd(abs(dx),abs(dy)); return (dx//g,dy//g),g
pm=int(0.055*W)*SS; PT=(Q-int(1600*s))//2; PBOT=PT+int(1600*s)
# ---------------- the chart ----------------
CX0=pm+int(58*s); CY0=PT+int(150*s); CW=int(1120*s); c=CW/(n+0.6); o=0.8*c
P=lambda p:(CX0+o+p[0]*c, CY0+CW-o-p[1]*c)
di.rectangle([CX0,CY0,CX0+CW,CY0+CW],outline=255,width=lw(2.4)); q=int(7*s); di.rectangle([CX0+q,CY0+q,CX0+CW-q,CY0+CW-q],outline=255,width=lw(0.9))
for i in range(n):                                  # graduations
    x,_=P((i,0)); _,y=P((0,i))
    for (xa,ya,xb,yb) in [(x,CY0+q,x,CY0+q+int(9*s)),(x,CY0+CW-q,x,CY0+CW-q-int(9*s)),(CX0+q,y,CX0+q+int(9*s),y),(CX0+CW-q,y,CX0+CW-q-int(9*s),y)]:
        di.line([xa,ya,xb,yb],fill=255,width=lw(0.9))
idle=0
for a,b in sorted(beams,key=lambda ab:-vg(*ab)[1]):
    v,g=vg(a,b); ax,ay=P(a); bx,by=P(b); L=math.hypot(bx-ax,by-ay); ux,uy=(bx-ax)/L,(by-ay)/L; nx,ny=-uy,ux
    w0=(1.9 if g>1 else 1.5)*s; w1=0.45*s
    layer=dr_ if g==1 else di; idle+=(g==1)
    layer.polygon([(ax+nx*w0,ay+ny*w0),(bx+nx*w1,by+ny*w1),(bx-nx*w1,by-ny*w1),(ax-nx*w0,ay-ny*w0)],fill=255)
for x in range(n):
    for y in range(n):
        px,py=P((x,y))
        if (x,y) in LH:
            r=5.2*s
            for L_ in (di,dr_): L_.ellipse([px-r*1.5,py-r*1.5,px+r*1.5,py+r*1.5],fill=0)
            di.ellipse([px-r,py-r,px+r,py+r],fill=255); r2=r*0.42; di.ellipse([px-r2,py-r2,px+r2,py+r2],fill=0)
        else:
            r=2.5*s; di.ellipse([px-r*1.7,py-r*1.7,px+r*1.7,py+r*1.7],fill=0); dr_.ellipse([px-r*1.7,py-r*1.7,px+r*1.7,py+r*1.7],fill=0)
            di.ellipse([px-r,py-r,px+r,py+r],outline=255,width=lw(1.0))
# ---------------- the rose ----------------
def prim(R): return [(a,b) for a in range(-R,R+1) for b in range(-R,R+1) if (a or b) and math.gcd(abs(a),abs(b))==1]
R=n-1; RX=CX0+CW+int(48*s)+int(270*s); RY=CY0+int(276*s); U=int(256*s)/R
for k in range(1,R+1):
    if k%5==0 or k==R or k==1:
        r=k*U; di.ellipse([RX-r,RY-r,RX+r,RY+r],outline=150 if k<R else 255,width=lw(0.8 if k<R else 1.5))
r=(R+0.55)*U; di.ellipse([RX-r,RY-r,RX+r,RY+r],outline=255,width=lw(2.2))
capsum=0
for v in prim(R):
    cap=R//max(abs(v[0]),abs(v[1])); capsum+=cap; a=math.atan2(v[1],v[0]); L=cap*U
    if cap>=2: di.line([RX,RY,RX+L*math.cos(a),RY-L*math.sin(a)],fill=160,width=lw(0.6))
    ex,ey=RX+L*math.cos(a),RY-L*math.sin(a); qd=1.1*s; di.ellipse([ex-qd,ey-qd,ex+qd,ey+qd],fill=255)
for a_,b_ in sorted(beams,key=lambda ab:-vg(*ab)[1]):
    v,g=vg(a_,b_); a=math.atan2(v[1],v[0]); L=g*U; hw=max(0.20*U,2.0*s); cs,sn=math.cos(a),math.sin(a); tip=(RX+L*cs,RY-L*sn); b0=min(0.5*U,0.3*L)
    pl=(RX+b0*cs-hw*sn,RY-b0*sn-hw*cs); pr=(RX+b0*cs+hw*sn,RY-b0*sn+hw*cs)
    if g==1: dr_.line([(RX,RY),tip],fill=255,width=lw(1.6))
    else:
        di.polygon([(RX,RY),pl,tip,pr],fill=0); di.polygon([(RX,RY),pl,tip],fill=235); di.line([(RX,RY),pl,tip,pr,(RX,RY)],fill=255,width=lw(1.0))
qd=3.2*s; di.ellipse([RX-qd,RY-qd,RX+qd,RY+qd],fill=255)
# ---------------- where the lights stand: small plans, lighthouses only ----------------
import os
MDIR=os.path.dirname(sys.argv[4]) or '.'; SMALL=[]
sq=int(118*s); gp=int(18*s); SX=CX0+CW+int(52*s); SY=CY0+CW+int(52*s)
for i,k in enumerate((12,16,20,24)):
    fn=f'{MDIR}/best_{k}.txt'
    if not os.path.exists(fn): continue
    Lk={tuple(map(int,l.split()))[:2] for l in open(fn) if l.strip()}
    x0_=SX+i*(sq+gp); di.rectangle([x0_,SY,x0_+sq,SY+sq],outline=255,width=lw(1.1)); cc=sq/(k+1.0)
    for (x,y) in Lk:
        px,py=x0_+cc*(x+1),SY+sq-cc*(y+1); r=max(0.36*cc,1.6*s); di.ellipse([px-r,py-r,px+r,py+r],fill=255)
    SMALL.append((k,len(Lk),(x0_+sq/2)/SS,(SY+sq)/SS))
# ---------------- print ----------------
paper=np.array([0.953,0.930,0.868],np.float32); indigo=np.array([0.105,0.125,0.270],np.float32); redc=np.array([0.80,0.19,0.15],np.float32)
I=np.asarray(ink.resize((W,W),Image.LANCZOS),np.float32)/255; Rr=np.asarray(red.resize((W,W),Image.LANCZOS),np.float32)/255
img=np.ones((W,W,3),np.float32)*paper
img*= (1+0.018*noise((W,W),0.9*S,1)+0.014*noise((W,W),60*S,2))[...,None]
yy,xx=np.mgrid[0:W,0:W].astype(np.float32); p1=pm//SS
pt=PT//SS; pb=PBOT//SS; inside=(xx>p1)&(xx<W-p1)&(yy>pt)&(yy<pb); dpl=np.minimum(np.minimum(xx-p1,W-p1-xx),np.minimum(yy-pt,pb-yy))
img*= (1-0.035*inside)[...,None]
img*= (1-0.10*np.exp(-np.abs(dpl)/(2.0*S))*(dpl>0)+0.05*np.exp(-np.abs(dpl)/(2.5*S))*(dpl<=0))[...,None]
bite=1+0.10*noise((W,W),1.1*S,5)
for lay,col in ((I,indigo),(Rr,redc)):
    a=np.clip(gaussian_filter(lay,0.35*S)*bite*1.02,0,1)[...,None]; img=img*(1-a)+col*a
im=Image.fromarray((np.clip(img,0,1)*255+.5).astype(np.uint8)); dr=ImageDraw.Draw(im)
F=lambda nm,sz: ImageFont.truetype(f'/usr/share/fonts/truetype/liberation/LiberationSerif-{nm}.ttf',int(sz*S))
pc=(46,50,92); rc=(196,50,40)
x0=CX0//SS; y0=CY0//SS; cw=CW//SS
dr.text((x0,pt+int(42*S)),'A Larger Sea',font=F('Regular',52),fill=pc)
tot=sum(vg(a,b)[1] for a,b in beams)
dr.text((x0+cw,pt+int(72*S)),f'{n*n} islands, {m} lights: the best found, not known to be the least',font=F('Italic',24),fill=pc,anchor='ra')
rx=RX//SS; ry=RY//SS
dr.text((rx,ry+int(292*S)),f'its rose: {m} beams, {tot} lightings',font=F('Italic',21),fill=pc,anchor='mt')
dr.text((rx,ry+int(320*S)),f'{idle} beams light only a lighthouse',font=F('Italic',21),fill=rc,anchor='mt')
# table
tx=rx-int(262*S); ty=ry+int(384*S); rowh=int(28*S)
cols=[0,int(84*S),int(214*S),int(356*S),int(520*S)]
hd=['n','lights','per island','count asks','']
for cx_,h in zip(cols,hd): dr.text((tx+cx_,ty),h,font=F('Italic',22),fill=pc)
dr.line([tx,ty+int(30*S),tx+int(530*S),ty+int(30*S)],fill=pc,width=max(int(1.4*S),1))
rows=sorted((int(k),v) for k,v in TAB.items() if int(k)<=14 or int(k) in (16,20,24))
for i,(k,(mm,st,lb)) in enumerate(rows):
    y=ty+int(40*S)+i*rowh; ex=(st=='exact')
    dr.text((tx+cols[0],y),str(k),font=F('Regular',22),fill=pc)
    dr.text((tx+cols[1],y),(str(mm) if ex else f'≤ {mm}'),font=F('Bold' if ex else 'Regular',22),fill=pc)
    dr.text((tx+cols[2],y),f'{mm/k/k:.3f}',font=F('Regular',22),fill=pc)
    dr.text((tx+cols[3],y),f'≥ {lb}',font=F('Regular',22),fill=pc)
    if k==n: dr.text((tx+cols[4]-int(64*S),y),'← chart',font=F('Italic',20),fill=rc)
for k,mk,sx_,sy_ in SMALL: dr.text((sx_,sy_+int(8*S)),f'n = {k}',font=F('Italic',19),fill=pc,anchor='mt')
if SMALL: dr.text((SMALL[0][2]-int(52*S),SMALL[0][3]+int(36*S)),'where the lights stand',font=F('Italic',21),fill=pc)
by=y0+cw+int(34*S)
near=sum(1 for p in LH if min(p[0],p[1],n-1-p[0],n-1-p[1])<=2)
L=['Up to eight islands a side the least number of lights is known (bold). Beyond that, these are the best',
   'of several hundred million annealing steps each; the truth lies between them and the count.',
   f'The lights have gone to the shore: {near} of these {m} stand within three islands of the edge, and the',
   'open water is left to the beams. A beam swells toward the lighthouse that throws it; red beams light',
   'nothing but a lighthouse. The count: a step (a, b) lights at most (n − 1)/max(|a|, |b|) islands and may be',
   'used once, so at least about 0.1155 n² lights are needed. Where the sea settles, nobody knows.']
for i,l in enumerate(L): dr.text((x0,by+int(34*i*S)),l,font=F('Italic',24.5),fill=pc)
dr.text((x0,by+int(34*6*S)+int(12*S)),'MathOverflow 508108, opposite bearings counted as different. Exact values by CP-SAT; every arrangement on this sheet re-checked by an independent verifier.',
        font=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf',int(13.2*S)),fill=pc)
im.save(OUT); print('saved',OUT,'n',n,'m',m,'sum',tot,'idle',idle,'capsum',capsum)
