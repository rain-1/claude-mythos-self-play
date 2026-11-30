"""NO TWO BEAMS ALIKE -- hero.  Cut-paper archipelago at blue hour, seen from the air.
n x n islands on a lattice; a minimum set of lighthouses (MO 508108, directed version), each sending one beam to another
lighthouse, no two beams parallel, every island lit.  The configuration is read from a solver certificate (json).
usage: lights.py W sol.json out.png [seed]"""
import sys, json, math, numpy as np
from scipy.ndimage import gaussian_filter
from PIL import Image, ImageDraw, ImageFont
W=int(sys.argv[1]); SOL=json.load(open(sys.argv[2])); OUT=sys.argv[3]; SEED=int(sys.argv[4]) if len(sys.argv)>4 else 7
S=W/1024.0; rng=np.random.default_rng(SEED); f32=np.float32
n=SOL['n']; beams=[(tuple(a),tuple(b)) for a,b in SOL['beams']]; LH=sorted({a for a,b in beams}); m=len(LH)
REDS={a for a,b in beams if math.gcd(abs(b[0]-a[0]),abs(b[1]-a[1]))==1}

def hexc(s): return np.array([int(s[i:i+2],16) for i in (1,3,5)],f32)/255
INK=dict(sea0=hexc('#0c2f42'),sea1=hexc('#16485c'),sea2=hexc('#3d7480'),fog=hexc('#e6c9b6'),fog2=hexc('#d2aeb0'),fog3=hexc('#b893a8'),
         sky0=hexc('#27475e'),sky1=hexc('#4f6f86'),sky2=hexc('#9a93ad'),sky3=hexc('#dba6a0'),sky4=hexc('#f3c79c'),
         shoal=hexc('#3f8c8e'),sand=hexc('#ecd9b0'),land1=hexc('#2b2a4f'),land2=hexc('#3a3763'),land3=hexc('#4d4777'),
         rock1=hexc('#33334f'),rock2=hexc('#46465f'),rock3=hexc('#5c5a70'),tree=hexc('#1d3a44'),tree2=hexc('#2c5450'),
         cream=hexc('#f7efd9'),lamp=hexc('#ffe9a6'),amber=hexc('#f6b85a'),red=hexc('#d8362b'),ind=hexc('#1b2146'),
         mat=hexc('#efe6d0'),pencil=hexc('#4b4a55'),moon=hexc('#fbe3c4'))
def noise(shape,sig,seed):
    r=np.random.default_rng(seed).standard_normal(shape).astype(f32); r=gaussian_filter(r,sig,mode='wrap'); return r/r.std()

# ---------- window and camera ----------
M=int(0.085*W); MB=int(0.150*W); x0,x1,y0,y1=M,W-M,M,W-MB; ww=x1-x0; wh=y1-y0
sp=6.0/(n-1); Y0=10.0; fcam=1.40*ww; hcam=9.0; cx=x0+0.5*ww
yh=y0+0.865*wh-fcam*hcam/Y0                      # front row lands at 0.835 of the window height
def proj(X,Y,z=0.0): return cx+fcam*X/Y, yh+fcam*(hcam-z)/Y
def world(i,j): return (i-(n-1)/2)*sp, Y0+j*sp
yy,xx=np.mgrid[0:W,0:W].astype(f32)
def plane(z):
    Y=fcam*(hcam-z)/np.maximum(yy-yh,1e-3); X=(xx-cx)*Y/fcam; return X,Y
img=np.zeros((W,W,3),f32)
def over(col,a):
    global img
    img+= (np.asarray(col,f32)-img)*a[...,None]
def shadow(a,k=0.35,dx=3.0,dy=5.0,blur=3.0):
    global img
    sh=gaussian_filter(np.roll(np.roll(a,int(dy*S),0),int(dx*S),1),blur*S)*k
    img*= (1-sh)[...,None]

# ---------- sea ----------
X,Y=plane(0.0)
Yfar=Y0+6.0+2.6                                   # where the fog bank begins
t=np.clip((Y-Y0+1.5)/(Yfar-Y0+1.5),0,1)
sea=INK['sea0']+(INK['sea1']-INK['sea0'])*np.clip(t*1.6,0,1)[...,None]
sea=sea+(INK['sea2']-sea)*np.clip((t-0.55)/0.45,0,1)[...,None]**1.4
sea=sea+(INK['fog']-sea)*(np.clip((t-0.80)/0.20,0,1)**1.5*0.85)[...,None]
sea*= (1+0.05*noise((W,W),38*S,1)+0.022*noise((W,W),1.1*S,2))[...,None]
img[:]=sea; del sea
# wave marks: small pale crescents, sparser with distance
tab=rng.random(65536).astype(f32); tab2=rng.random(65536).astype(f32); tab3=rng.random(65536).astype(f32)
cw,chh=0.42,0.105
vi=np.floor(Y/chh).astype(np.int64); row_off=tab3[(vi*7919)%65536]
ui=np.floor(X/cw+row_off).astype(np.int64); hsh=((ui*73856093)^(vi*19349663))%65536
fu=(X/cw+row_off)-ui; fv=Y/chh-vi
c0=0.2+0.6*tab2[hsh]; ln=0.10+0.16*tab[(hsh*31+7)%65536]
arc=fv-0.5-0.9*(fu-c0)**2/np.maximum(ln,1e-3)*0.5
dash=np.clip(1-np.abs(arc)/0.11,0,1)*np.clip((ln-np.abs(fu-c0))/0.03,0,1)*(tab[hsh]<0.20)
over(INK['sea2']+0.25*(INK['cream']-INK['sea2']),dash*0.50*np.clip(1.15-t,0,1))
dash2=np.clip(1-np.abs(arc)/0.16,0,1)*np.clip((ln*1.3-np.abs(fu-c0))/0.03,0,1)*(tab[hsh]<0.62)
mxg=x0+0.74*ww; over(INK['moon'],dash2*0.80*np.exp(-((xx-mxg)/(0.030*ww*(1.6-t)))**2)*np.clip((t-0.30)/0.35,0,1))
del vi,ui,hsh,fu,fv,arc,dash,dash2,row_off

# ---------- light of the beams lying on the water ----------
LW=np.zeros((W,W),f32)
for a,b in beams:
    ax,ay=world(*a); bx,by=world(*b); dxw,dyw=bx-ax,by-ay; L=math.hypot(dxw,dyw)
    tt=((X-ax)*dxw+(Y-ay)*dyw)/(L*L); tc=np.clip(tt,0,1)
    d=np.hypot(X-ax-dxw*tc,Y-ay-dyw*tc); wdt=(0.035+0.050*tc*L/6.0)*sp+0.03
    LW+=np.exp(-(d/wdt)**2)*(1.0-0.35*tc)*((tt>-0.02)&(tt<1.02))
    del tt,tc,d,wdt
LWs=1-np.exp(-0.9*LW)
over(INK['amber'],LWs*0.30); over(INK['lamp'],np.clip(LWs-0.25,0,1)*0.30)

# ---------- islands: stacked contour sheets ----------
RI=(0.235+0.075*rng.random((n,n)))*sp; islh=np.zeros((n,n),bool)
for p in LH: islh[p]=True
RI[islh]*=0.86
AM=rng.normal(0,1,(n,n,5))*np.array([0.16,0.10,0.07,0.05,0.035]); PH=rng.uniform(0,2*np.pi,(n,n,5))
CEN=rng.uniform(-0.05,0.05,(n,n,2))*sp
levels=[(0.0,1.42,'shoal',0.42),(0.004,1.0,'sand',1.0),(0.028,0.83,1,1.0),(0.058,0.60,2,1.0),(0.088,0.37,3,1.0)]
pix=None
for z,rho,nm,alpha in levels:
    Xk,Yk=plane(z); u=Xk/sp+(n-1)/2; v=(Yk-Y0)/sp; ii=np.rint(u).astype(np.int64); jj=np.rint(v).astype(np.int64)
    ok=(ii>=0)&(ii<n)&(jj>=0)&(jj<n); ii=np.clip(ii,0,n-1); jj=np.clip(jj,0,n-1)
    dx=(u-ii)*sp-CEN[ii,jj,0]; dy=(v-jj)*sp-CEN[ii,jj,1]; th=np.arctan2(dy,dx); d=np.hypot(dx,dy)
    r=np.ones_like(d)
    for q in range(5): r+=AM[ii,jj,q]*np.cos((q+2)*th+PH[ii,jj,q]+0.6*rho)
    r*=RI[ii,jj]*rho; r=np.minimum(r,0.468*sp); pxw=Yk/fcam
    a=np.clip((r-d)/pxw/1.2+0.5,0,1)*ok
    if nm=='shoal':
        over(INK['shoal'],a*alpha*(0.75+0.25*np.clip(d/np.maximum(r,1e-4),0,1)))
    else:
        shadow(a,0.40 if nm!='sand' else 0.25,2.5,4.0,2.5)
        if nm=='sand': col=np.broadcast_to(INK['sand'],(W,W,3)).copy()
        else:
            cl=np.where(islh[ii,jj][...,None],INK['rock%d'%nm],INK['land%d'%nm])
            col=cl*(1+0.05*noise((W,W),1.3*S,20+nm))[...,None]
            col=col+(INK['amber']-col)*(np.clip(LWs,0,1)*0.38)[...,None]          # islands under a beam are lit
        hz=np.clip((Yk-Y0-2.0)/14.0,0,0.5)[...,None]; col=col+(INK['fog2']-col)*hz
        over(col,a)
        lip=np.clip((r-d)/pxw,0,1)*np.clip(1-(r-d)/pxw/2.2,0,1)*ok*0.16; over(INK['cream'],lip)
    del Xk,Yk,u,v,ii,jj,ok,dx,dy,th,d,r,a

# ---------- fog bank and sky ----------
_,yfog=proj(0,Yfar); _,yfog2=proj(0,Yfar+2.6)
tsky=np.clip((yfog2-yy)/(yfog2-y0),0,1)
sk=INK['sky4']+(INK['sky3']-INK['sky4'])*np.clip(tsky/0.25,0,1)[...,None]
sk=sk+(INK['sky2']-sk)*np.clip((tsky-0.2)/0.3,0,1)[...,None]; sk=sk+(INK['sky1']-sk)*np.clip((tsky-0.45)/0.3,0,1)[...,None]
sk=sk+(INK['sky0']-sk)*np.clip((tsky-0.72)/0.28,0,1)[...,None]
edge=yfog2+6*S*noise((W,),50*S,70)[None,:]
over(sk,np.clip((edge-yy)/1.5+0.5,0,1)); del sk
# moon low in the mist, three far headlands, three torn sheets of fog
mx,my,mr=x0+0.74*ww,y0+0.075*wh,0.024*ww; dm=np.hypot(xx-mx,yy-my)
over(INK['moon'],np.exp(-np.maximum(dm-mr,0)/(0.06*ww))*0.22); over(INK['moon'],np.clip((mr-dm)/1.2+0.5,0,1)*0.95)
for i,(base,amp,nm,sd) in enumerate([(0.058,0.045,'sky2',81),(0.036,0.036,'fog3',82)]):
    prof=yfog2-wh*(base*0.4+amp*np.clip(0.5+0.5*noise((W,),(90-25*i)*S,sd),0,None)**1.6*(1+0.7*np.sin(xx[0]/W*(4+3*i)+2*i)))+0.8*S*noise((W,),2*S,sd+9)
    a=np.clip((yy-prof[None,:])/1.2+0.5,0,1)*np.clip((yfog2+10*S-yy)/2,0,1)
    over(INK[nm]+0.35*(INK['fog']-INK[nm]),a); over(INK['cream'],np.clip(1-np.abs(yy-prof[None,:]-0.8*S)/(1.1*S),0,1)*0.25)
for i,(lv,nm,al) in enumerate([(yfog2-0.004*wh,'fog2',1.0),(yfog+0.004*wh,'fog',1.0)]):
    e1=lv+(9-2*i)*S*noise((W,),(60-12*i)*S,90+i)[None,:]+1.2*S*noise((W,),3*S,95+i)[None,:]
    e2=lv+0.030*wh+(8*S)*noise((W,),45*S,97+i)[None,:]+1.2*S*noise((W,),3*S,99+i)[None,:]
    a=np.clip((yy-e1)/1.2+0.5,0,1)*np.clip((e2-yy)/1.2+0.5,0,1)
    shadow(a,0.22,1.5,4.0,3.0); over(INK[nm]*(1+0.02*noise((W,W),1.2*S,110+i))[...,None],a*al)
    over(INK['cream'],np.clip(1-np.abs(yy-e1-0.8*S)/(1.1*S),0,1)*0.30*a)

# ---------- beams in the air: strips of vellum from lamp to lamp ----------
ZL=0.088+0.885*0.56*sp
def seg_alpha(ax,ay,bx,by,r0,r1,bb):
    ya,yb,xa,xb=bb; px=xx[ya:yb,xa:xb]-ax; py=yy[ya:yb,xa:xb]-ay; ux,uy=bx-ax,by-ay; L2=ux*ux+uy*uy
    tt=np.clip((px*ux+py*uy)/L2,0,1); d=np.hypot(px-ux*tt,py-uy*tt); r=r0+(r1-r0)*tt
    return np.clip((r-d)/1.3+0.5,0,1),tt,d,r
def bbox(xs,ys,pad):
    return max(int(min(ys)-pad),0),min(int(max(ys)+pad)+1,W),max(int(min(xs)-pad),0),min(int(max(xs)+pad)+1,W)
order=sorted(beams,key=lambda ab:-(ab[0][1]+ab[1][1]))
for a,b in order:
    Xa,Ya=world(*a); Xb,Yb=world(*b); ax,ay=proj(Xa,Ya,ZL); bx,by=proj(Xb,Yb,ZL)
    Lw=math.hypot(Xb-Xa,Yb-Ya); r0=0.010*sp*fcam/Ya+0.8*S; r1=(0.022+0.012*Lw/6)*sp*fcam/Yb+0.8*S
    bb=bbox([ax,bx],[ay,by],max(r0,r1)*3+4)
    al,tt,d,r=seg_alpha(ax,ay,bx,by,r0,r1,bb)
    core=np.exp(-(d/(0.45*r+0.5*S))**2)
    A=al*(0.40-0.16*tt)+core*(0.38-0.18*tt)+np.exp(-(d/(2.2*r))**2)*0.10
    sl=(slice(bb[0],bb[1]),slice(bb[2],bb[3]))
    img[sl]+=(INK['lamp']-img[sl])*np.clip(A,0,0.9)[...,None]

# ---------- things standing on the islands (far to near) ----------
def blob(col,a,bb):
    sl=(slice(bb[0],bb[1]),slice(bb[2],bb[3])); img[sl]+=(np.asarray(col,f32)-img[sl])*np.clip(a,0,1)[...,None]
def box(ya,yb,xa,xb): return max(int(ya),0),min(int(yb)+1,W),max(int(xa),0),min(int(xb)+1,W)
def rect(col,xa,xb,ya,yb,al=1.0):
    bb=box(ya-2,yb+2,xa-2,xb+2); px=xx[bb[0]:bb[1],bb[2]:bb[3]]; py=yy[bb[0]:bb[1],bb[2]:bb[3]]
    a=np.clip(np.minimum(np.minimum(px-xa,xb-px),np.minimum(py-ya,yb-py))/1.0+0.5,0,1)*al; blob(col,a,bb)
def disc(col,cxx,cyy,r,al=1.0,soft=1.2):
    bb=box(cyy-r-3,cyy+r+3,cxx-r-3,cxx+r+3); a=np.clip((r-np.hypot(xx[bb[0]:bb[1],bb[2]:bb[3]]-cxx,yy[bb[0]:bb[1],bb[2]:bb[3]]-cyy))/soft+0.5,0,1)*al; blob(col,a,bb)
def trap(col,xc,yb,yt,wb,wt,al=1.0,shade=None):
    bb=box(yt-2,yb+2,xc-wb-2,xc+wb+2); px=xx[bb[0]:bb[1],bb[2]:bb[3]]; py=yy[bb[0]:bb[1],bb[2]:bb[3]]
    tt=np.clip((yb-py)/(yb-yt),0,1); hw=wb+(wt-wb)*tt
    a=np.clip((hw-np.abs(px-xc))/1.0+0.5,0,1)*np.clip(np.minimum(py-yt,yb-py)/1.0+0.5,0,1)*al
    if shade is None: blob(col,a,bb)
    else:
        c=np.asarray(col,f32)*(1-shade*np.clip((px-xc)/np.maximum(hw,1e-3)*0.5+0.5,0,1))[...,None]
        sl=(slice(bb[0],bb[1]),slice(bb[2],bb[3])); img[sl]+=(c-img[sl])*a[...,None]
glow=np.zeros((W,W),f32)
def fogc(col,Yd): return np.asarray(col,f32)+(INK['fog2']-np.asarray(col,f32))*float(np.clip((Yd-Y0-2.0)/14.0,0,0.5))
for j in range(n-1,-1,-1):
    for i in range(n):
        Xc,Yc=world(i,j); Xc+=CEN[i,j,0]; Yc+=CEN[i,j,1]; sc=fcam/Yc*sp; r=RI[i,j]/sp; rg=np.random.default_rng(1000+i*31+j)
        if not islh[i,j]:
            things=[]
            for k in range(rg.integers(3,7)):
                rr=r*0.55*math.sqrt(rg.random()); th=rg.uniform(0,2*np.pi); things.append((Yc+rr*sp*math.sin(th),Xc+rr*sp*math.cos(th),'t',rg.random()))
            for k in range(rg.integers(0,3)):
                rr=r*0.40*math.sqrt(rg.random()); th=rg.uniform(0,2*np.pi); things.append((Yc+rr*sp*math.sin(th),Xc+rr*sp*math.cos(th),'h',rg.random()))
            for Yt,Xt,kind,q in sorted(things,reverse=True):
                bx,by=proj(Xt,Yt,0.06); s2=fcam/Yt*sp
                if kind=='t':
                    hh=(0.060+0.05*q)*s2; rw=(0.026+0.016*q)*s2
                    rect(fogc(INK['ind'],Yt),bx-0.004*s2,bx+0.004*s2,by-hh*0.5,by)
                    disc(fogc(INK['ind']*0.8,Yt),bx+0.006*s2,by-hh+0.008*s2,rw,0.35)
                    disc(fogc(INK['tree'] if q<0.6 else INK['tree2'],Yt),bx,by-hh,rw)
                else:
                    hw=0.024*s2; hh=0.030*s2
                    rect(fogc(INK['cream']*0.92,Yt),bx-hw,bx+hw,by-hh,by); trap(fogc(INK['ind'],Yt),bx,by-hh,by-hh-0.022*s2,hw*1.25,hw*0.15)
                    rect(INK['amber'],bx-hw*0.35,bx+hw*0.15,by-hh*0.70,by-hh*0.25)
        else:
            bx,by=proj(Xc,Yc,0.088); H=0.56*sc; wb=0.047*sc; wt=0.028*sc; isred=((i,j) in REDS)
            # ground shadow of the tower, then the tower
            trap(fogc(INK['cream'],Yc),bx,by,by-H*0.80,wb,wt,shade=0.30)
            for (ta,tb) in [(0.16,0.34),(0.52,0.68)]:
                wa=wb+(wt-wb)*ta/0.8; wbb=wb+(wt-wb)*tb/0.8
                trap(fogc(INK['red'] if isred else INK['ind'],Yc),bx,by-H*ta,by-H*tb,wa,wbb,shade=0.30)
            rect(fogc(INK['ind'],Yc),bx-wt*1.55,bx+wt*1.55,by-H*0.835,by-H*0.80)            # gallery
            rect(INK['lamp'],bx-wt*0.85,bx+wt*0.85,by-H*0.935,by-H*0.835)                   # lantern room
            rect(fogc(INK['ind'],Yc),bx-wt*0.07,bx+wt*0.07,by-H*0.935,by-H*0.835,0.7)
            trap(fogc(INK['red'] if isred else INK['ind'],Yc),bx,by-H*0.935,by-H*1.02,wt*1.15,wt*0.10)  # cap
            rect(fogc(INK['ind'],Yc),bx-wb*0.25,bx+wb*0.25,by-H*0.09,by,0.9)                # door
            gy=by-H*0.885; R=0.16*sc
            bb=box(gy-3*R,gy+3*R,bx-3*R,bx+3*R); glow[bb[0]:bb[1],bb[2]:bb[3]]+=np.exp(-((xx[bb[0]:bb[1],bb[2]:bb[3]]-bx)**2+(yy[bb[0]:bb[1],bb[2]:bb[3]]-gy)**2)/(2*(R*0.55)**2))
G=1-np.exp(-0.85*glow); over(INK['lamp'],G*0.60)

# ---------- one rowing boat (the keeper going home) ----------
if True:
    bi,bj=SOL.get('boat',[1.55,-0.72]); Xb,Yb=world(bi,bj); bx,by=proj(Xb,Yb,0.0); sc=fcam/Yb*sp*2.3
    bbx=box(by-0.03*sc,by+0.03*sc,bx-0.09*sc,bx+0.09*sc); px=xx[bbx[0]:bbx[1],bbx[2]:bbx[3]]-bx; py=yy[bbx[0]:bbx[1],bbx[2]:bbx[3]]-by
    Lh=0.070*sc; prof=0.016*sc*np.clip(1-(px/Lh)**2,0,1)**0.8
    hull=np.clip((prof-np.abs(py))/1.2+0.5,0,1)*(np.abs(px)<Lh)
    sh=np.clip((prof*1.1-np.abs(py-0.010*sc))/(3*S)+0.5,0,1)*(np.abs(px)<Lh)
    blob(INK['ind']*0.5,sh*0.55,bbx); blob(INK['cream']*0.93,hull,bbx); blob(INK['ind'],hull*np.clip((py-0.004*sc)/1.5,0,1)*0.55,bbx)
    def line(col,xa,ya,xb,yb,r):
        bb=box(min(ya,yb)-r-2,max(ya,yb)+r+2,min(xa,xb)-r-2,max(xa,xb)+r+2); qx=xx[bb[0]:bb[1],bb[2]:bb[3]]-xa; qy=yy[bb[0]:bb[1],bb[2]:bb[3]]-ya
        ux,uy=xb-xa,yb-ya; tt=np.clip((qx*ux+qy*uy)/(ux*ux+uy*uy),0,1); blob(col,(r-np.hypot(qx-ux*tt,qy-uy*tt))/1.2+0.5,bb)
    line(INK['cream']*0.8,bx-0.010*sc,by-0.004*sc,bx-0.050*sc,by+0.030*sc,0.0022*sc); line(INK['cream']*0.8,bx-0.006*sc,by-0.010*sc,bx+0.030*sc,by-0.040*sc,0.0022*sc)
    line(INK['ind'],bx-0.008*sc,by-0.002*sc,bx-0.008*sc,by-0.022*sc,0.0065*sc); disc(INK['ind'],bx-0.008*sc,by-0.031*sc,0.0075*sc)
    lx,ly=bx+0.048*sc,by-0.014*sc; R=0.05*sc; bb=box(ly-3*R,ly+3*R,lx-3*R,lx+3*R)
    blob(INK['lamp'],0.5*np.exp(-((xx[bb[0]:bb[1],bb[2]:bb[3]]-lx)**2+(yy[bb[0]:bb[1],bb[2]:bb[3]]-ly)**2)/(2*(R*0.6)**2)),bb); disc(INK['lamp'],lx,ly,0.006*sc)

# ---------- paper grain, mat, captions ----------
img*= (1+0.020*noise((W,W),0.8*S,9))[...,None]
inwin=(xx>=x0)&(xx<x1)&(yy>=y0)&(yy<y1)
mat=INK['mat'][None,None,:]*(1+0.018*noise((W,W),1.0*S,60)[...,None]+0.012*noise((W,W),40*S,61)[...,None])
din=np.minimum(np.minimum(xx-x0,x1-xx),np.minimum(yy-y0,y1-yy))
img*= (1-0.50*np.exp(-np.maximum(np.minimum(xx-x0,yy-y0),0)/(10*S))*inwin)[...,None]
out=np.where(inwin[...,None],img,mat)
bev=(din<0)&(din>-3.5*S); out=np.where(bev[...,None],out*0.5+0.5*np.array([1,1,0.97],f32)*np.where((xx<x0)|(yy<y0),0.80,1.03)[...,None],out)
im=Image.fromarray((np.clip(out,0,1)*255+0.5).astype(np.uint8)); dr=ImageDraw.Draw(im)
F=lambda nm,sz: ImageFont.truetype(f'/usr/share/fonts/truetype/liberation/LiberationSerif-{nm}.ttf',int(sz*S))
pc=tuple(int(v*255) for v in INK['pencil']); rc=tuple(int(v*255) for v in INK['red'])
NUM={7:'Seven',5:'Five',3:'Three',9:'Nine',4:'Four',6:'Six',8:'Eight',10:'Ten',12:'Twelve',17:'Seventeen',22:'Twenty-two'}; SQ={49:'forty-nine',64:'sixty-four',36:'thirty-six'}
dr.text((x0,y1+int(20*S)),SOL.get('title','No Two Beams Alike'),font=F('Regular',34),fill=pc)
nred=len(REDS)
l1=SOL.get('line1','Each lighthouse throws one beam at another lighthouse; it lights every island it crosses and stops where it lands. No two beams')
l2=SOL.get('line2',f'may point the same way. {SQ.get(n*n,str(n*n)).capitalize()} islands need {NUM.get(m,str(m)).lower()} lights, and the {NUM.get(nred,str(nred)).lower()} with red bands light nothing but another lighthouse.')
dr.text((x0,y1+int(62*S)),l1,font=F('Italic',15.2),fill=pc); dr.text((x0,y1+int(82*S)),l2,font=F('Italic',15.2),fill=pc)
cap2=SOL.get('tech',f'MathOverflow 508108, opposite bearings counted as different. n = {n}: minimum {m}, proved by exhaustive search (CP-SAT). 2n lights are enough for n = 2 … 6 and not for n = {n}.')
dr.text((x0,y1+int(110*S)),cap2,font=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf',int(10.6*S)),fill=pc)
if 'rednote' in SOL:
    tw=dr.textlength(SOL['rednote'],font=F('Italic',12.2)); dr.text((x1-tw,y1+int(26*S)),SOL['rednote'],font=F('Italic',12.2),fill=rc)
im.save(OUT); print('saved',OUT,'n',n,'lights',m)
