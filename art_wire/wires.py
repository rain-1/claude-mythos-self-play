"""wires.py — five wires at sunrise (linocut).  Wire k carries the record flock of 2^k birds
(1, 2, 4, 8, 16): the shortest stretch of wire on which that many birds can sit with no three
evenly spaced.  Each wire is the wire above it, twice, with a gap one place short of its own length.
Ticks under the wires are the places.  For 4, 8 and 16 birds this is the ONLY shortest way."""
import sys, numpy as np
from scipy import ndimage as ndi
import lino
S=int(sys.argv[1]) if len(sys.argv)>1 else 1024
OUT=sys.argv[2] if len(sys.argv)>2 else 'proto_wires.png'
rng=np.random.default_rng(8)
f32=lambda a:np.ascontiguousarray(a,np.float32)
G=[1,2,4,5,10,11,13,14,28,29,31,32,37,38,40,41]
X0,Y0,X1,Y1=0.06,0.05,0.94,0.885
yy,xx=np.mgrid[0:S,0:S].astype(np.float32)/S
block=lino.block_rect(S,X0,Y0,X1,Y1,seed=4)
PX=0.165; XR=1.10                      # near pole, far (off-sheet) pole
SLOT=0.0174; XS=PX+0.028               # place 1 sits just right of the pole
wy=[0.165,0.275,0.385,0.495,0.605]     # wire heights at the pole
def wire_y(k,x):
    u=(x-PX)/(XR-PX); return wy[k]+0.085*4*u*(1-u)*(1+0.12*k)
def wire_yl(k,x):                       # left of the pole: runs off the sheet, rising
    u=(PX-x)/0.5; return wy[k]+0.05*4*u*(1-u)
# wires
wm=np.zeros((S,S),np.float32); tick=np.zeros((S,S),np.float32)
for k in range(5):
    xs=np.linspace(PX,X1+0.01,400); ys=wire_y(k,xs)
    lino.stamp_caps(wm,f32(xs[:-1]*S),f32(ys[:-1]*S),f32(xs[1:]*S),f32(ys[1:]*S),f32(np.full(399,S*0.0010)),f32(np.full(399,S*0.0010)))
    xs=np.linspace(X0-0.01,PX,100); ys=wire_yl(k,xs)
    lino.stamp_caps(wm,f32(xs[:-1]*S),f32(ys[:-1]*S),f32(xs[1:]*S),f32(ys[1:]*S),f32(np.full(99,S*0.0010)),f32(np.full(99,S*0.0010)))
    tx=XS+SLOT*np.arange(0,41); ty=wire_y(k,tx)
    lino.stamp_caps(tick,f32(tx*S),f32((ty+0.0015)*S),f32(tx*S),f32((ty+0.0075)*S),f32(np.full(41,S*0.0007)),f32(np.full(41,S*0.0007)))
# birds
def bird(m,x,y,sc,face,fluff):
    """small perching bird, feet at (x,y); arrays in unit coords"""
    b=sc; segs=[]
    bx=x-face*0.05*b; by=y-0.62*b
    segs.append((bx-face*0.20*b,by+0.18*b,bx+face*0.22*b,by-0.16*b,0.36*b*fluff,0.33*b*fluff))   # body
    segs.append((bx+face*0.36*b,by-0.52*b,bx+face*0.40*b,by-0.54*b,0.215*b,0.21*b))               # head
    segs.append((bx+face*0.58*b,by-0.52*b,bx+face*0.80*b,by-0.47*b,0.06*b,0.004*b))              # beak
    segs.append((bx-face*0.38*b,by+0.30*b,bx-face*0.80*b,by+0.86*b,0.13*b,0.07*b))                # tail
    segs.append((x-0.07*b,y-0.30*b,x-0.08*b,y,0.022*b,0.022*b)); segs.append((x+0.09*b,y-0.30*b,x+0.08*b,y,0.022*b,0.022*b))
    a=np.array(segs,np.float32)*S
    lino.stamp_caps(m,f32(a[:,0]),f32(a[:,1]),f32(a[:,2]),f32(a[:,3]),f32(a[:,4]),f32(a[:,5]))
birds=np.zeros((S,S),np.float32); redb=np.zeros((S,S),np.float32); eyes=[]
BS=0.0200
for k in range(5):
    fl=G[:2**k]
    for i,s in enumerate(fl):
        x=XS+SLOT*(s-1); y=wire_y(k,x)-0.0008
        face=1 if rng.random()<0.72 else -1; fluff=0.92+0.2*rng.random(); sc=BS*(0.93+0.14*rng.random())
        tgt=redb if (k==4 and i==15) else birds
        bird(tgt,x,y,sc,face,fluff)
        eyes.append((x-face*0.05*sc+face*0.42*sc,y-0.62*sc-0.56*sc))
eye=np.zeros((S,S),np.float32); e=np.array(eyes)
lino.stamp_discs(eye,f32(e[:,0]*S),f32(e[:,1]*S),f32(np.full(len(e),S*0.0011)))
# pole with three crossarms and insulators
pole=np.zeros((S,S),np.float32)
lino.stamp_caps(pole,f32([PX*S]),f32([0.085*S]),f32([(PX+0.004)*S]),f32([0.90*S]),f32([S*0.0085]),f32([S*0.0115]))
arms=[(0.5*(wy[0]+wy[0])+0.012,[0]),(0.5*(wy[1]+wy[2])+0.0,[1,2]),(0.5*(wy[3]+wy[4]),[3,4])]
for k in range(5):
    y=wy[k]
    lino.stamp_caps(pole,f32([(PX-0.045)*S]),f32([(y+0.014)*S]),f32([(PX+0.045)*S]),f32([(y+0.014)*S]),f32([S*0.0042]),f32([S*0.0042]))
    for dx in (-0.034,0.0,0.034):
        lino.stamp_caps(pole,f32([(PX+dx)*S]),f32([(y+0.010)*S]),f32([(PX+dx)*S]),f32([(y-0.004)*S]),f32([S*0.0034]),f32([S*0.0026]))
    lino.stamp_caps(pole,f32([(PX-0.040)*S]),f32([(y+0.016)*S]),f32([(PX-0.004)*S]),f32([(y+0.045)*S]),f32([S*0.0018]),f32([S*0.0018]))
    lino.stamp_caps(pole,f32([(PX+0.040)*S]),f32([(y+0.016)*S]),f32([(PX+0.006)*S]),f32([(y+0.045)*S]),f32([S*0.0018]),f32([S*0.0018]))
# wood grain cuts on the pole
bk=np.zeros((S,S),np.float32); n=150
gy=0.1+0.78*rng.random(n); gx=PX+0.002+(rng.random(n)*1.5-0.95)*0.007
lino.stamp_gouges(bk,f32(gx*S),f32(gy*S),f32(np.full(n,np.pi/2+0.004)),f32(S*(0.012+0.035*rng.random(n))),f32(S*0.0014*(0.6+rng.random(n))))
# land
SUN=(0.705,0.80); SR=0.135
sun=np.clip((SR-np.hypot(xx-SUN[0],yy-SUN[1]))*S+0.5,0,1)
hor=0.80+0.008*np.sin(xx*6+2)+0.012*lino.vnoise(S,5,3,2)
land=np.clip((yy-hor)*S+0.5,0,1)
hedge_top=hor-0.012-0.016*lino.vnoise(S,34,11,3)-0.035*np.exp(-((xx-0.42)/0.035)**2)-0.028*np.exp(-((xx-0.47)/0.02)**2)-0.03*np.exp(-((xx-0.9)/0.05)**2)
hedge=np.clip((yy-hedge_top)*S+0.5,0,1)*(1-land)
# far poles marching to the horizon
farp=np.zeros((S,S),np.float32)
for j,(fx,h) in enumerate([(0.30,0.11),(0.385,0.075),(0.445,0.052),(0.49,0.037),(0.522,0.027)]):
    yb=0.812-0.004*j
    lino.stamp_caps(farp,f32([fx*S]),f32([(yb-h)*S]),f32([fx*S]),f32([yb*S]),f32([S*0.0016*h/0.11+0.3]),f32([S*0.0022*h/0.11+0.3]))
    lino.stamp_caps(farp,f32([(fx-0.13*h)*S]),f32([(yb-0.86*h)*S]),f32([(fx+0.13*h)*S]),f32([(yb-0.86*h)*S]),f32([S*0.001*h/0.11+0.2]),f32([S*0.001*h/0.11+0.2]))
# furrows on the field, converging
fur=np.zeros((S,S),np.float32)
vx,vy=0.56,0.795
u=(xx-vx)/(np.maximum(yy-vy,1e-3)); fur=np.clip((np.sin(u*9.0)-0.55)*6,0,1)*land*np.clip((yy-hor-0.006)*200,0,1)

def ang_sky(cx,cy):
    dx=cx/S-SUN[0];dy=cy/S-SUN[1];d=np.hypot(dx,dy);w=np.exp(-((d-SR)/0.16)**2)*(d>SR*0.9)
    tx=-dy/(d+1e-6);ty=dx/(d+1e-6);sg=np.where(tx<0,-1,1)
    return np.arctan2(w*ty*sg+(1-w)*0.02*np.sin(cx/S*8+cy/S*4),(1-w)+w*tx*sg)
cloud=lino.vnoise(S,4,31,3)
def prob_sky(cx,cy):
    y=cy/S; d=np.hypot(cx/S-SUN[0],y-SUN[1])
    cl=cloud[np.clip(cy.astype(int),0,S-1),np.clip(cx.astype(int),0,S-1)]
    return np.clip(0.30+0.5*np.clip((y-0.05)/0.75,0,1)**1.1+0.9*(cl-0.5)+0.35*np.exp(-((d-SR)/0.10)**2),0.04,0.97)
g=lino.gouge_rows(S,rng,lambda a,b:(b/S<0.83),ang_sky,S*0.0056,S*0.09,row=1.05,gap=0.12,prob_fn=prob_sky)
cut2=np.zeros((S,S),np.float32); lino.stamp_gouges(cut2,*[f32(a) for a in g])
g=lino.gouge_rows(S,rng,lambda a,b:(b/S<0.83),ang_sky,S*0.003,S*0.045,row=2.3,gap=0.5,prob_fn=lambda a,b:0.5*prob_sky(a,b))
lino.stamp_gouges(cut2,*[f32(a) for a in g])

tex=[lino.ink_texture(S,s,h) for s,h in ((21,0.02),(22,0.035),(23,0.045),(24,0.03))]
canvas=lino.paper(S)
roll=lino.blend_roll(S,[(0.0,(128,176,196)),(0.22,(176,206,204)),(0.45,(236,226,196)),(0.62,(252,214,160)),(0.76,(250,176,132)),(0.82,(240,140,118)),(0.90,(226,196,150)),(1.0,(226,196,150))])
sky=(1-land)
b1=block*(1-sun*sky)
lino.lay(canvas,b1,roll,0.93,tex[0])
b2=block*np.maximum(sky*(1-cut2)*(1-sun),np.maximum(hedge,land*(1-fur)))
lino.lay(canvas,b2,np.array([86,112,140],np.float32)/255,0.86,tex[1],shift=(int(S*0.0007),-int(S*0.0005)))
key=np.maximum(np.maximum(wm,tick),np.maximum(birds*(1-eye),pole*(1-bk)))
hd=np.clip((yy-(hedge_top+0.010+0.012*lino.vnoise(S,60,13,2)))*S,0,1)*(1-land)
key=np.maximum(key,hd*(lino.vnoise(S,140,14,2)>0.40)); key=np.maximum(key,farp)
key=np.maximum(key,land*np.clip((np.sin(u*9.0+1.2)-0.93)*14,0,1)*np.clip((yy-hor-0.01)*120,0,1))
n=2200; cx=(rng.random(n)*0.88+0.06)*S; cy=(rng.random(n)*0.74+0.05)*S
chat=np.zeros((S,S),np.float32); lino.stamp_gouges(chat,f32(cx),f32(cy),f32(ang_sky(cx,cy)+rng.normal(0,0.1,n)),f32(S*(0.004+0.014*rng.random(n))),f32(S*0.0011*(0.5+rng.random(n))))
farm=np.clip(ndi.gaussian_filter(np.maximum(birds,np.maximum(redb,pole)),S*0.008)*6,0,1)
key=np.maximum(key,chat*(1-sun)*(1-farm)*sky)
bord=np.clip(block-lino.block_rect(S,X0+0.004,Y0+0.004,X1-0.004,Y1-0.004,seed=9),0,1)
key=np.maximum(key,bord)*block*(1-redb)
lino.lay(canvas,key,np.array([22,24,34],np.float32)/255,0.955,tex[2],shift=(-int(S*0.0005),int(S*0.0007)))
lino.lay(canvas,redb*block,np.array([200,44,36],np.float32)/255,0.95,tex[3])
items=[("Sixteen, and Only One Way",0.5,0.917,0.021,'mm',True),
 ("One, two, four, eight, sixteen birds, each flock on the shortest wire that lets no three sit evenly spaced: 1, 2, 5, 14 and 41 places.",0.5,0.944,0.0112,'mm',True),
 ("Every wire is the wire above it, twice, with a gap between. For four, eight and sixteen birds there is no other shortest way; the red bird is the sixteenth.",0.5,0.962,0.0112,'mm',True),
 ("1/1",X0+0.002,0.917,0.013,'lm',True),("Fable 5.2 · 3 xii 2026",X1-0.002,0.917,0.013,'rm',True)]
lino.pencil(canvas,S,items)
lino.save(canvas,OUT); print('saved',OUT)
