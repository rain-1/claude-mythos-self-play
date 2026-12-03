"""ripples.py — the greedy rule as a pond (white-line linocut).
Sixteen stones stand on stakes 1,2,4,5,10,11,13,14,28,...,41.  Every stone b sends one ring through
every earlier stone a; the ring comes back to the line at 2b-a, where a third stone would sit evenly
spaced.  Rings touch every stake from 42 to 81 and none beyond: the red boat is moored at 82."""
import sys, numpy as np
from scipy import ndimage as ndi
import lino
S=int(sys.argv[1]) if len(sys.argv)>1 else 1024
OUT=sys.argv[2] if len(sys.argv)>2 else 'proto_ripples.png'
rng=np.random.default_rng(5)
f32=lambda a:np.ascontiguousarray(a,np.float32)
st=[1,2,4,5,10,11,13,14,28,29,31,32,37,38,40,41]
hit=sorted({2*b-a for a in st for b in st if b>a})
assert [x for x in range(42,82) if x not in hit]==[] and max(hit)==81
NS=85; X0,Y0,X1,Y1=0.06,0.05,0.94,0.885
sx=lambda t:X0+0.012+(X1-X0-0.024)*(t-0.0)/(NS)       # slot -> x
SL=(X1-X0-0.024)/NS; F=0.74; YL=0.575                   # foreshortening, y of the line
yy,xx=np.mgrid[0:S,0:S].astype(np.float32)/S
block=lino.block_rect(S,X0,Y0,X1,Y1,seed=4)
YB=0.235+0.006*np.sin(xx*9)                             # far bank waterline
water=np.clip((yy-YB)*S+0.5,0,1)
MOON=(0.70,0.125); MR=0.036
moon=np.clip((MR-np.hypot(xx-MOON[0],yy-MOON[1]))*S+0.5,0,1)

# rings: gouge strokes laid end to end along each ellipse
cx=[];cy=[];an=[];ln=[];wd=[]
for b in st:
    for a in st:
        if a>=b: continue
        r=(b-a)*SL; n=max(14,int(2*np.pi*r*S/(S*0.017)))
        th0=rng.random()*6.28
        for k in range(n):
            if rng.random()<0.07: continue
            th=th0+2*np.pi*(k+0.5)/n
            x=sx(b)+r*np.cos(th); y=YL+F*r*np.sin(th)
            tx=-r*np.sin(th); ty=F*r*np.cos(th)
            seg=2*np.pi*r/n*np.hypot(np.sin(th),F*np.cos(th))
            near=0.75+0.5*(np.sin(th)*0.5+0.5)           # nearer half cut wider
            cx.append(x*S);cy.append(y*S);an.append(np.arctan2(ty,tx));ln.append(seg*S*1.12);wd.append(S*0.0023*near*(0.8+0.4*rng.random()))
rings=np.zeros((S,S),np.float32); lino.stamp_gouges(rings,f32(cx),f32(cy),f32(an),f32(ln),f32(wd))
# water texture: short horizontal cuts, thick in the moon's road
def prob_w(cx_,cy_):
    x=cx_/S;y=cy_/S
    road=np.exp(-((x-MOON[0])/(0.035+0.10*(y-0.235)))**2)
    return np.clip(0.07+0.75*road*(0.55+0.45*np.sin(y*260)),0,0.95)
g=lino.gouge_rows(S,rng,lambda a,b:(b/S>0.24),lambda a,b:np.zeros_like(a)+0.0,S*0.0042,S*0.03,row=1.5,gap=0.6,prob_fn=prob_w)
wcut=np.zeros((S,S),np.float32); lino.stamp_gouges(wcut,*[f32(a) for a in g])
road=np.exp(-((xx-MOON[0])/(0.035+0.10*np.maximum(yy-0.235,0)))**2)

# stakes and stones
stake=np.zeros((S,S),np.float32); stone=np.zeros((S,S),np.float32); shade=np.zeros((S,S),np.float32)
xs=np.array([sx(t) for t in range(1,NS)])
lino.stamp_caps(stake,f32(xs*S),f32(np.full(len(xs),(YL-0.011)*S)),f32(xs*S),f32(np.full(len(xs),(YL+0.002)*S)),f32(np.full(len(xs),S*0.0011)),f32(np.full(len(xs),S*0.0011)))
refl=np.zeros((S,S),np.float32)
lino.stamp_caps(refl,f32(xs*S),f32(np.full(len(xs),(YL+0.006)*S)),f32(xs*S),f32(np.full(len(xs),(YL+0.013)*S)),f32(np.full(len(xs),S*0.0008)),f32(np.full(len(xs),S*0.0004)))
RX=SL*0.50; RY=RX*0.80
for b in st:
    d=np.sqrt(((xx-sx(b))/RX)**2+((yy-(YL-0.004))/RY)**2)
    stone=np.maximum(stone,np.clip((1-d)*RX*S+0.5,0,1))
    d2=np.sqrt(((xx-sx(b)+RX*0.28)/RX)**2+((yy-(YL-0.004)+RY*0.45)/RY)**2)
    shade=np.maximum(shade,np.clip((1-d)*RX*S+0.5,0,1)*np.clip((d2-0.95)*RX*S,0,1))
body=np.zeros((S,S),np.float32)   # stone flank under the top, in the water
for b in st:
    d=np.sqrt(((xx-sx(b))/(RX*1.05))**2+((yy-(YL+0.003))/(RY*1.15))**2)
    body=np.maximum(body,np.clip((1-d)*RX*S+0.5,0,1))

# banks, reeds
far=np.clip((YB-yy)*S+0.5,0,1)*np.clip((yy-(YB-0.022-0.02*lino.vnoise(S,30,3,3)-0.03*np.exp(-((xx-0.2)/0.1)**2)))*S+0.5,0,1)
def reeds(n,xr,ybase,hgt,seed):
    r=np.random.default_rng(seed); m=np.zeros((S,S),np.float32)
    x0=[];y0=[];x1=[];y1=[];ra=[];rb=[]
    for i in range(n):
        x=xr[0]+(xr[1]-xr[0])*r.random(); h=hgt*(0.45+0.75*r.random()); lean=r.normal()*0.16*h; yb=ybase(x)
        pts=np.array([[x+lean*t**1.8+0.004*np.sin(5*t+i),yb-h*t] for t in np.linspace(0,1,14)])
        x0+=list(pts[:-1,0]);y0+=list(pts[:-1,1]);x1+=list(pts[1:,0]);y1+=list(pts[1:,1])
        w=np.linspace(0.0021,0.0005,14)*(hgt/0.2)**0.5; ra+=list(w[:-1]);rb+=list(w[1:])
        if r.random()<0.45:   # cattail head
            j=10; x0.append(pts[j,0]);y0.append(pts[j,1]);x1.append(pts[j+2,0]);y1.append(pts[j+2,1]);ra.append(0.0042*(hgt/0.2)**0.5);rb.append(0.0042*(hgt/0.2)**0.5)
    lino.stamp_caps(m,f32(np.array(x0)*S),f32(np.array(y0)*S),f32(np.array(x1)*S),f32(np.array(y1)*S),f32(np.array(ra)*S),f32(np.array(rb)*S))
    return m
near_y=lambda x:0.93
reed=np.maximum(reeds(46,(0.05,0.30),near_y,0.30,1),reeds(30,(0.80,0.96),near_y,0.24,2))
reed=np.maximum(reed,reeds(40,(0.28,0.82),near_y,0.085,3))
freed=reeds(90,(0.06,0.94),lambda x:0.238,0.05,4)
bankn=np.clip((yy-(0.862-0.012*lino.vnoise(S,18,6,2)-0.03*np.exp(-((xx-0.12)/0.14)**2)-0.022*np.exp(-((xx-0.9)/0.1)**2)))*S+0.5,0,1)

# sky cuts
def prob_sky(cx_,cy_):
    y=cy_/S; d=np.hypot(cx_/S-MOON[0],y-MOON[1])
    return np.clip(0.12+0.75*np.clip((y-0.05)/0.19,0,1)**1.2+0.4*np.exp(-(d/0.09)**2),0.03,0.97)
def ang_sky(cx_,cy_):
    dx=cx_/S-MOON[0];dy=cy_/S-MOON[1];d=np.hypot(dx,dy);w=np.exp(-(d/0.12)**2)
    tx=-dy/(d+1e-6);ty=dx/(d+1e-6);sg=np.where(tx<0,-1,1)
    return np.arctan2(w*ty*sg,(1-w)+w*tx*sg)
g=lino.gouge_rows(S,rng,lambda a,b:(b/S<0.25),ang_sky,S*0.0052,S*0.08,row=1.05,gap=0.12,prob_fn=prob_sky)
scut=np.zeros((S,S),np.float32); lino.stamp_gouges(scut,*[f32(a) for a in g])

# ---------- print ----------
tex=[lino.ink_texture(S,s,h) for s,h in ((11,0.02),(12,0.035),(13,0.05),(14,0.03))]
canvas=lino.paper(S)
roll=lino.blend_roll(S,[(0.0,(92,102,150)),(0.08,(128,120,168)),(0.15,(206,146,168)),(0.21,(248,196,150)),(0.25,(252,228,176)),(0.40,(250,214,160)),(0.62,(236,170,160)),(1.0,(200,150,176))])
sky=1-water
# what is paper: moon, stone tops (lit part), the brightest of the moon road
bright=wcut*road*water*(road>0.55)
paperm=np.maximum(moon*sky,np.maximum(stone*(1-shade),bright*0.0))
b1=block*(1-paperm)
lino.lay(canvas,b1,roll,0.93,tex[0])
# block 2: slate — sky between cuts, far bank, all the water except moon-road cuts, stakes stay pale
pale=np.maximum(np.maximum(wcut,rings*0.9)*np.clip(road*1.6,0,1),np.maximum(stake,stone))
b2=block*np.maximum(sky*(1-scut)*(1-moon),water*(1-pale))
b2=np.maximum(b2,block*far)
lino.lay(canvas,b2,np.array([70,78,128],np.float32)/255,0.90,tex[1],shift=(int(S*0.0007),-int(S*0.0005)))
# block 3: key — water minus rings, minus water cuts; banks, reeds, stone shadows
keyw=water*(1-rings)*(1-wcut)*(1-stake)*(1-refl*0.8)
keyw=keyw*(1-stone)+shade*0.0
key=np.maximum(keyw,far*(lino.vnoise(S,150,14,2)>0.36))
key=np.maximum(key,freed*sky)
key=np.maximum(key,body*(1-stone))
n=1200; cx_=(rng.random(n)*0.88+0.06)*S; cy_=(rng.random(n)*0.18+0.05)*S
chat=np.zeros((S,S),np.float32); lino.stamp_gouges(chat,f32(cx_),f32(cy_),f32(ang_sky(cx_,cy_)),f32(S*(0.004+0.014*rng.random(n))),f32(S*0.0011*(0.5+rng.random(n))))
key=np.maximum(key,chat*sky*(1-moon))
bord=np.clip(block-lino.block_rect(S,X0+0.004,Y0+0.004,X1-0.004,Y1-0.004,seed=9),0,1)
key=np.maximum(key,bord)*block
lino.lay(canvas,key,np.array([22,22,34],np.float32)/255,0.955,tex[2],shift=(-int(S*0.0005),int(S*0.0007)))
# block 4: the red boat at stake 82
bx=sx(82); by=YL-0.002; w=SL*1.25
hull=np.clip((1-np.sqrt(((xx-bx)/w)**2+((yy-by)/(w*0.42))**2))*w*S+0.5,0,1)*np.clip((yy-(by-0.001))*S+0.5,0,1)
sail=np.clip(np.minimum(np.minimum((xx-(bx-w*0.05))*S,(by-0.002-yy)*S),((by-0.002-w*1.9)-yy+ (xx-(bx-w*0.05))*2.3)*-S)+0.5,0,1)
red=np.maximum(hull,sail)
lino.lay(canvas,red*block,np.array([200,44,36],np.float32)/255,0.95,tex[3])

items=[("Where the Rings Come Back",0.5,0.917,0.021,'mm',True),
 ("Sixteen stones on stakes 1, 2, 4, 5, 10, 11, 13, 14, 28 … 41. Each stone sends one ring through every stone before it;",0.5,0.944,0.0112,'mm',True),
 ("where a ring comes back to the line, a third stone would stand evenly spaced. The rings touch every stake from 42 to 81. The boat is at 82.",0.5,0.962,0.0112,'mm',True),
 ("1/1",X0+0.002,0.917,0.013,'lm',True),("Fable 5.2 · 3 xii 2026",X1-0.002,0.917,0.013,'rm',True)]
lino.pencil(canvas,S,items)
lino.save(canvas,OUT); print('saved',OUT)
