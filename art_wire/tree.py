"""tree.py — hero: the forest of record flocks as one winter tree (reduction linocut).
node = a champion (n birds on the shortest possible wire m(n), no three evenly spaced);
parent = its longest proper prefix that is itself a champion; height = log2(n)."""
import sys, glob, numpy as np
from scipy import ndimage as ndi
import lino

S=int(sys.argv[1]) if len(sys.argv)>1 else 1024
OUT=sys.argv[2] if len(sys.argv)>2 else 'proto_tree.png'
rng=np.random.default_rng(21)

# ---------- data ----------
ch={}
for f in ['math/champs_all.txt']:
    for l in open(f):
        if ':' in l:
            n,s=l.split(':'); ch.setdefault(int(n),set()).add(tuple(map(int,s.split())))
def greedy(k):
    out=[];x=0
    while len(out)<k:
        t=x;ok=True
        while t:
            if t%3==2: ok=False;break
            t//=3
        if ok: out.append(x+1)
        x+=1
    return tuple(out)
NTOP=max(ch)
# the two known later records of the greedy flock (OEIS: 70 champions at 31, exactly 1 at 32)
extra=[greedy(31),greedy(32)]
nodes=[c for n in sorted(ch) for c in sorted(ch[n])]+extra
allc=set(nodes)
parent={}
for c in nodes:
    p=None
    for k in range(len(c)-1,0,-1):
        if c[:k] in allc: p=c[:k];break
    parent[c]=p
kids={c:[] for c in nodes}
for c in nodes:
    if parent[c] is not None: kids[parent[c]].append(c)
leaves={}
def nl(c):
    leaves[c]=1 if not kids[c] else sum(nl(k) for k in kids[c]); return leaves[c]
root=(1,); nl(root)
G=greedy(32)
def is_trunk(c): return c==G[:len(c)]
print('nodes',len(nodes),'top',NTOP,'leaves',leaves[root])

# ---------- layout ----------
YG=0.815; OCT=0.112; XM=0.5
def ylev(n): return YG-OCT*np.log2(n)
pos={}
def wgt(c): return leaves[c]**0.85
def layout(c,l,r,side=0):
    ks=kids[c]
    if not ks:
        pos[c]=(0.5*(l+r)+0.22*(r-l)*np.sin(37.0*l+len(c)),ylev(len(c))); return
    main=[k for k in ks if is_trunk(k)]
    main=main[0] if main else max(ks,key=lambda k:(leaves[k],len(k)))
    others=sorted([k for k in ks if k!=main],key=lambda k:(len(k),leaves[k]))  # low levels outermost
    L=[];R=[]; wl=wr=0
    for k in others:
        if (wl<=wr) if side<=0 else (wl<wr): L.append(k); wl+=wgt(k)
        else: R.append(k); wr+=wgt(k)
    order=L+[main]+R[::-1]          # L: outermost(lowest) first ; R reversed so inner=highest
    tot=sum(wgt(k) for k in order); x=l
    for k in order:
        w=(r-l)*wgt(k)/tot
        layout(k,x,x+w,-1 if k in L else (1 if k in R else side)); x+=w
    pos[c]=(pos[main][0],ylev(len(c)))
layout(root,0.07,0.93)
# trunk: pull the greedy chain into one gently leaning line
tr=[c for c in nodes if is_trunk(c)]
x16=pos[G[:16]][0]
for c in tr:
    t=np.log2(len(c))/5
    pos[c]=(XM-0.012+0.03*t+0.012*np.sin(3.0*t), pos[c][1])
# thickness (pipe model)
wid={}
def th(c):
    wid[c]=1.0 if not kids[c] else (sum(th(k)**2.3 for k in kids[c])+0.6)**(1/2.3); return wid[c]
th(root)
W0=0.0019  # leaf twig half-width (unit)
def hw(c):
    w=W0*wid[c]**0.92
    if is_trunk(c): w=max(w,0.0088-0.0058*np.log2(len(c))/5)
    return w

# ---------- rasterise the tree ----------
tree=np.zeros((S,S),np.float32)
def bez(p0,p1,p2,p3,n):
    t=np.linspace(0,1,n)[:,None]
    return (1-t)**3*p0+3*(1-t)**2*t*p1+3*(1-t)*t**2*p2+t**3*p3
segs=[]
for c in nodes:
    p=parent[c]
    if p is None: continue
    P=np.array(pos[p]);C=np.array(pos[c]);d=C-P
    if is_trunk(c):
        c1=P+d*np.array([0.2,0.35]); c2=P+d*np.array([0.8,0.65])
    else:
        j1,j2=rng.normal(0,1,2)
        c1=P+np.array([(0.60+0.08*j1)*d[0],0.10*d[1]]); c2=np.array([C[0]-(0.13+0.05*j2)*d[0]+0.012*j1,P[1]+(0.60+0.06*j2)*d[1]])
    n=max(12,int(np.hypot(*d)*S/6))
    pts=bez(P,c1,c2,C,n)
    # organic wobble, fading at both ends
    t=np.linspace(0,1,n); ph=rng.random(2)*6.28
    amp=0.0052*np.hypot(*d)/0.2*np.sin(np.pi*t)**0.7*(0.6+0.8*rng.random())
    nx=np.gradient(pts[:,1]);ny=-np.gradient(pts[:,0]);nn=np.hypot(nx,ny)+1e-9
    wob=np.sin((7+4*rng.random())*t+ph[0])+0.55*np.sin((19+9*rng.random())*t+ph[1])
    pts[:,0]+=amp*wob*nx/nn; pts[:,1]+=amp*wob*ny/nn
    w0=hw(p)*(0.62 if not is_trunk(c) else 1.0); w0=max(w0,hw(c)); w1=hw(c)
    ws=w1+(w0-w1)*(1-t)**1.6
    segs.append((pts,ws))
# roots / flare below n=1
P=np.array(pos[root]); base=np.array([P[0]-0.004,YG+0.018])
pts=np.linspace(base,P,20); ws=np.linspace(hw(root)*1.9,hw(root),20)**1.0
segs.append((pts,ws))
for sgn in (-1,1):
    b2=np.array([P[0]+sgn*0.035,YG+0.022]); pts=bez(P+np.array([0,0.0]),P+np.array([sgn*0.004,0.03]),b2-np.array([sgn*0.02,0.004]),b2,20)
    segs.append((pts,np.linspace(hw(root)*0.9,0.001,20)))
x0=np.concatenate([s[0][:-1,0] for s in segs])*S; y0=np.concatenate([s[0][:-1,1] for s in segs])*S
x1=np.concatenate([s[0][1:,0] for s in segs])*S; y1=np.concatenate([s[0][1:,1] for s in segs])*S
r0=np.concatenate([s[1][:-1] for s in segs])*S; r1=np.concatenate([s[1][1:] for s in segs])*S
f32=lambda a:np.ascontiguousarray(a,np.float32)
lino.stamp_caps(tree,f32(x0),f32(y0),f32(x1),f32(y1),f32(r0),f32(r1))

# fruit: one per record flock, hanging just under its node
FR=0.0064
fx=[];fy=[];fred=None
for c in nodes:
    x,y=pos[c]; off=FR*1.25
    if kids[c] and not is_trunk(c): xo=x+FR*0.9; yo=y+off
    elif is_trunk(c): xo=x+(FR*1.5+hw(c))*(1 if len(c)%2 else -1); yo=y+FR*0.3
    else: xo=x; yo=y+off*0.6
    if c==G: fred=(xo,yo)
    fx.append(xo);fy.append(yo)
fx=np.array(fx);fy=np.array(fy)
fruit=np.zeros((S,S),np.float32); lino.stamp_discs(fruit,f32(fx*S),f32(fy*S),f32(np.full(len(fx),FR*S)))
ring=np.zeros((S,S),np.float32); lino.stamp_discs(ring,f32(fx*S),f32(fy*S),f32(np.full(len(fx),FR*1.32*S)))
# stalks from node to fruit
stalk=np.zeros((S,S),np.float32)
px=np.array([pos[c][0] for c in nodes]);py=np.array([pos[c][1] for c in nodes])
lino.stamp_caps(stalk,f32(px*S),f32(py*S),f32(fx*S),f32(fy*S),f32(np.full(len(fx),0.0011*S)),f32(np.full(len(fx),0.0011*S)))

# ---------- scene ----------
yy,xx=np.mgrid[0:S,0:S].astype(np.float32)/S
X0,Y0,X1,Y1=0.06,0.05,0.94,0.885
block=lino.block_rect(S,X0,Y0,X1,Y1,seed=4)
top=pos[G]; MOON=(top[0]+0.03*(6-5)/1+0.004, ylev(64)); MR=0.047
dm=np.hypot(xx-MOON[0],yy-MOON[1])
moon=np.clip((MR-dm)*S+0.5,0,1)
hor=YG-0.012+0.006*np.sin(xx*7+1)+0.004*np.sin(xx*19)           # far edge of the snow field
ground=np.clip((yy-hor)*S+0.5,0,1)
hedge_top=hor-0.016-0.012*lino.vnoise(S,26,11,3)-0.02*np.exp(-((xx-0.17)/0.06)**2)-0.014*np.exp(-((xx-0.83)/0.09)**2)
hedge=np.clip((yy-hedge_top)*S+0.5,0,1)*(1-ground)

# sky cuts: horizontal far away, circling the moon near it
def ang_sky(cx,cy):
    dx=cx/S-MOON[0];dy=cy/S-MOON[1];d=np.hypot(dx,dy)
    wgt=np.exp(-(d/0.20)**2)
    tx=-dy/(d+1e-6);ty=dx/(d+1e-6)
    sgn=np.where(tx<0,-1,1); tx*=sgn;ty*=sgn
    vx=(1-wgt)*1.0+wgt*tx; vy=(1-wgt)*(0.03*np.sin(cx/S*9+cy/S*5))+wgt*ty
    return np.arctan2(vy,vx)
cloud=lino.vnoise(S,5,31,3)
def prob_sky(cx,cy):
    y=cy/S; d=np.hypot(cx/S-MOON[0],y-MOON[1])
    base=0.10+0.80*np.clip((y-0.08)/(YG-0.08),0,1)**1.25
    cl=cloud[np.clip(cy.astype(int),0,S-1),np.clip(cx.astype(int),0,S-1)]
    base=base+0.5*(cl-0.5)+0.42*np.exp(-(d/0.13)**2)
    return np.clip(base,0.03,0.97)
insky=lambda cx,cy:(cy/S<YG+0.01)
gw=S*0.0052
g=lino.gouge_rows(S,rng,insky,ang_sky,gw,S*0.085,row=1.05,gap=0.12,prob_fn=prob_sky)
cut2=np.zeros((S,S),np.float32); lino.stamp_gouges(cut2,*[f32(a) for a in g])
# finer second pass of cuts, to break the rows
g=lino.gouge_rows(S,rng,insky,ang_sky,gw*0.55,S*0.045,row=2.3,gap=0.5,prob_fn=lambda cx,cy:0.55*prob_sky(cx,cy))
lino.stamp_gouges(cut2,*[f32(a) for a in g])

# tree shadow on the snow (moon nearly overhead-left): sheared, squashed copy of the tree
shadow=np.zeros((S,S),np.float32)
sy=YG+0.006; k=0.16; sh=0.55
ys=(yy-sy)/0.125; src_y=sy-ys; src_x=pos[root][0]+(xx-pos[root][0])/(1+1.1*ys)+0.10*ys
shadow=ndi.map_coordinates(tree,[np.clip(src_y*S,0,S-1),np.clip(src_x*S,0,S-1)],order=1)*ground*(yy>sy)
shadow=np.clip(ndi.gaussian_filter(shadow,S*0.0009)*2.2,0,1)
drift=np.clip((np.sin((yy-hor)*150+6*lino.vnoise(S,4,8,2)+xx*5)-0.86)*8,0,1)*ground*(yy>hor+0.012)

# ---------- blocks ----------
tex=[lino.ink_texture(S,s,h) for s,h in ((1,0.02),(2,0.035),(3,0.045),(4,0.03))]
canvas=lino.paper(S)
# block 1: rainbow roll (everything but moon, snow, fruit)
roll=lino.blend_roll(S,[(0.0,(92,102,150)),(0.16,(120,118,168)),(0.36,(196,140,170)),(0.55,(240,170,150)),(0.72,(250,208,150)),(0.83,(252,232,178)),(1.0,(252,232,178))])
b1=block*(1-moon)*(1-ground)*(1-fruit)
lino.lay(canvas,b1,roll,0.93,tex[0])
# block 2: slate violet — sky between the cuts, hedge, shadows
b2=block*(1-moon)*(1-fruit)*np.maximum((1-ground)*(1-cut2),0)
b2=np.maximum(b2,block*hedge)
b2=np.maximum(b2,block*np.maximum(shadow*0.9,drift))
lino.lay(canvas,b2,np.array([70,78,128],np.float32)/255,0.90,tex[1],shift=(int(S*0.0007),-int(S*0.0005)))
# block 3: key — tree, fruit rims, hedge darks, grass, chatter, border
rim=np.clip(ring-fruit,0,1)
# crescent shading on the side away from the moon
shx=np.zeros((S,S),np.float32)
ddx=fx-MOON[0];ddy=fy-MOON[1];dn=np.hypot(ddx,ddy)
lino.stamp_discs(shx,f32((fx+ddx/dn*FR*0.55)*S),f32((fy+ddy/dn*FR*0.55)*S),f32(np.full(len(fx),FR*1.02*S)))
lit=np.zeros((S,S),np.float32); lino.stamp_discs(lit,f32((fx-ddx/dn*FR*0.42)*S),f32((fy-ddy/dn*FR*0.42)*S),f32(np.full(len(fx),FR*1.0*S)))
cres=np.clip(fruit-lit,0,1)
key=np.maximum(tree,np.maximum(stalk*(1-fruit),np.maximum(rim,cres)))
# bark: white cuts along the trunk on the moon side
bk=np.zeros((S,S),np.float32)
tp=np.array([pos[c] for c in tr if len(c)<=3]); 
for i in range(90):
    j=rng.integers(0,len(tp)-1); t=rng.random(); p=tp[j]*(1-t)+tp[j+1]*t
    w=hw(tr[j])*(1-t)+hw(tr[j+1])*t
    if w<0.004: continue
    off=(rng.random()*1.5-0.95)*w
    d=tp[j+1]-tp[j]; a=np.arctan2(d[1],d[0])
    lino.stamp_gouges(bk,f32([ (p[0]+off)*S ]),f32([p[1]*S]),f32([a]),f32([S*(0.012+0.03*rng.random())]),f32([S*0.0016*(0.6+rng.random())]))
key=key*(1-bk*tree)
# hedge darks + distant posts
hd=np.clip((yy-(hedge_top+0.012+0.01*lino.vnoise(S,60,13,2)))*S,0,1)*(1-ground)
key=np.maximum(key,hd*0.0+np.clip(hd-0.0,0,1)*(lino.vnoise(S,140,14,2)>0.42))
# grass tufts through the snow
gx=[];gy=[];ga=[];gl=[];gwid=[]
for i in range(170):
    x=rng.random()*0.86+0.07; y=hor[0,int(x*S)]+0.012+rng.random()**1.6*(Y1-YG-0.03)
    sc=0.5+1.6*(y-YG)/(Y1-YG)
    for j in range(rng.integers(3,7)):
        a=-np.pi/2+rng.normal()*0.35; l=S*0.011*sc*(0.6+rng.random())
        gx.append(x*S+rng.normal()*S*0.002*sc+0.5*l*np.cos(a)); gy.append(y*S+0.5*l*np.sin(a)); ga.append(a+np.pi); gl.append(l); gwid.append(S*0.0018*sc)
tuft=np.zeros((S,S),np.float32); lino.stamp_gouges(tuft,f32(gx),f32(gy),f32(ga),f32(gl),f32(gwid))
key=np.maximum(key,tuft*ground)
# chatter: slivers the gouge left standing in the cleared sky
n=int(2600); cx=(rng.random(n)*0.88+0.06)*S; cy=(rng.random(n)*(YG-0.05)+0.05)*S
ch_a=ang_sky(cx,cy)+rng.normal(0,0.12,n)
chat=np.zeros((S,S),np.float32)
lino.stamp_gouges(chat,f32(cx),f32(cy),f32(ch_a),f32(S*(0.004+0.014*rng.random(n))),f32(S*0.0011*(0.5+rng.random(n))))
far=np.clip(ndi.gaussian_filter(np.maximum(tree,ring),S*0.01)*6,0,1)
key=np.maximum(key,chat*(1-moon)*(1-far)*(1-ring)*0.9)
# thin border line
bord=np.clip(block-lino.block_rect(S,X0+0.004,Y0+0.004,X1-0.004,Y1-0.004,seed=9),0,1)
key=np.maximum(key,bord)
key=key*block*(1-np.clip(fruit-cres-0,0,1)*(1-cres))
lino.lay(canvas,key,np.array([22,22,34],np.float32)/255,0.955,tex[2],shift=(-int(S*0.0005),int(S*0.0007)))
# block 4: one red fruit — the 32-bird flock, the last certain record of the trunk
red=np.zeros((S,S),np.float32); lino.stamp_discs(red,f32([fred[0]*S]),f32([fred[1]*S]),f32([FR*0.98*S]))
lino.lay(canvas,red,np.array([200,44,36],np.float32)/255,0.93,tex[3])

# ---------- margin ----------
items=[("The Fruit Nobody Has Reached",0.5,0.917,0.021,'mm',True),
 ("Every fruit is a record flock: n birds on the shortest wire that lets no three sit evenly spaced. A flock hangs from the longest earlier record it begins with.",0.5,0.944,0.0108,'mm',True),
 ("Height is log n. The trunk is the greedy flock 1, 2, 4, 5, 10, 11, 13, 14 …: a record at 1, 2, 3, 4, 6, 7, 8, 15, 16, 31 and 32 (red) birds, and never again — unless at 64, where the moon is.",0.5,0.962,0.0108,'mm',True),
 ("1/1",X0+0.002,0.917,0.013,'lm',True),("Fable 5.2 · 3 xii 2026",X1-0.002,0.917,0.013,'rm',True)]
for n in (1,2,4,8,16,32,64):
    items.append((str(n),X0-0.012,ylev(n),0.0105,'rm',False))
lino.pencil(canvas,S,items)
lino.save(canvas,OUT); print('saved',OUT)
