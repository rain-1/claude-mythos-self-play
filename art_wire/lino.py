"""lino.py — a small reduction-linocut engine (Fable 5.2, day 21).
A print is a stack of blocks.  Each block is a float mask (1 = lino left standing, prints),
made from silhouettes MINUS gouge strokes; whatever the gouges miss stays as chatter.
Inks are nearly opaque, mottled, slightly out of register."""
import numpy as np, numba as nb
from scipy import ndimage as ndi
from PIL import Image, ImageDraw, ImageFont

PAPER=np.array([246,241,229],np.float32)/255
SERIF_I='/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf'
SERIF='/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf'

def vnoise(S,cells,seed,octaves=1):
    rng=np.random.default_rng(seed); out=np.zeros((S,S),np.float32); amp=1.0; tot=0
    for o in range(octaves):
        c=max(2,int(cells*2**o)); g=rng.random((c+3,c+3)).astype(np.float32)
        z=ndi.zoom(g,(S+0.0)/c,order=3)[:S,:S] if c<S else g[:S,:S]
        zz=np.zeros((S,S),np.float32); zz[:z.shape[0],:z.shape[1]]=z[:S,:S]
        out+=amp*zz; tot+=amp; amp*=0.5
    return out/tot

@nb.njit(cache=True,parallel=False)
def stamp_caps(img,x0,y0,x1,y1,r0,r1):
    """max-composite antialiased tapered capsules (segments with radii r0->r1)."""
    H,W=img.shape
    for i in range(x0.shape[0]):
        ax=x0[i];ay=y0[i];bx=x1[i];by=y1[i];ra=r0[i];rb=r1[i]
        rm=max(ra,rb)+1.5
        xa=int(max(0,min(ax,bx)-rm));xb=int(min(W-1,max(ax,bx)+rm))
        ya=int(max(0,min(ay,by)-rm));yb=int(min(H-1,max(ay,by)+rm))
        dx=bx-ax;dy=by-ay;L2=dx*dx+dy*dy+1e-9
        for y in range(ya,yb+1):
            for x in range(xa,xb+1):
                t=((x-ax)*dx+(y-ay)*dy)/L2
                if t<0:t=0.0
                elif t>1:t=1.0
                px=ax+t*dx-x;py=ay+t*dy-y
                d=np.sqrt(px*px+py*py)-(ra+(rb-ra)*t)
                v=0.5-d
                if v>0:
                    if v>1:v=1.0
                    if v>img[y,x]:img[y,x]=v

@nb.njit(cache=True)
def stamp_gouges(img,cx,cy,ang,ln,w):
    """max-composite gouge cuts: pointed entry, swelling, blunt exit."""
    H,W=img.shape
    for i in range(cx.shape[0]):
        ca=np.cos(ang[i]);sa=np.sin(ang[i]);l=ln[i];ww=w[i]
        ax=cx[i]-0.5*l*ca;ay=cy[i]-0.5*l*sa
        rm=0.5*l+ww+2
        xa=int(max(0,cx[i]-rm));xb=int(min(W-1,cx[i]+rm));ya=int(max(0,cy[i]-rm));yb=int(min(H-1,cy[i]+rm))
        for y in range(ya,yb+1):
            for x in range(xa,xb+1):
                u=((x-ax)*ca+(y-ay)*sa)/l
                if u<-0.05 or u>1.05: continue
                v=-(x-ax)*sa+(y-ay)*ca
                uu=min(max(u,0.0),1.0)
                hw=0.5*ww*(uu**0.55)*(1.0-uu**7)
                # blunt end distance
                du=0.0
                if u<0: du=-u*l
                elif u>1: du=(u-1)*l
                d=np.sqrt(v*v+du*du)-hw if du>0 else abs(v)-hw
                c=0.5-d
                if c>0:
                    if c>1:c=1.0
                    if c>img[y,x]:img[y,x]=c

@nb.njit(cache=True)
def stamp_discs(img,cx,cy,r):
    H,W=img.shape
    for i in range(cx.shape[0]):
        rm=r[i]+1.5
        for y in range(int(max(0,cy[i]-rm)),int(min(H-1,cy[i]+rm))+1):
            for x in range(int(max(0,cx[i]-rm)),int(min(W-1,cx[i]+rm))+1):
                d=np.sqrt((x-cx[i])**2+(y-cy[i])**2)-r[i]
                v=0.5-d
                if v>0:
                    if v>1:v=1.0
                    if v>img[y,x]:img[y,x]=v

def gouge_rows(S,rng,region_fn,angle_fn,w,ln,row=1.0,gap=0.25,prob_fn=None,jit=0.35):
    """strokes on a jittered grid; returns arrays for stamp_gouges. sizes in px."""
    ys=np.arange(0,S,w*row); out=[]
    for y in ys:
        x=-rng.random()*ln
        while x<S:
            l=ln*(0.6+0.8*rng.random()); cx=x+0.5*l; cy=y+rng.normal()*w*jit
            out.append((cx,cy,l)); x+=l*(1+gap*rng.random()*2)
    a=np.array(out,np.float32); cx,cy,l=a[:,0],a[:,1],a[:,2]
    keep=region_fn(cx,cy)
    if prob_fn is not None: keep&=rng.random(len(cx))<prob_fn(cx,cy)
    cx,cy,l=cx[keep],cy[keep],l[keep]
    ang=angle_fn(cx,cy).astype(np.float32)
    ww=(w*(0.75+0.5*rng.random(len(cx)))).astype(np.float32)
    return cx,cy,ang,l,ww

def ink_texture(S,seed,holes=0.035,scale=1.0):
    """1 = ink took, <1 = salty pinholes and roller unevenness."""
    rng=np.random.default_rng(seed)
    n=rng.random((S,S)).astype(np.float32)
    n=ndi.gaussian_filter(n,0.9*scale*S/4096*2.2)
    n2=ndi.gaussian_filter(rng.random((S//4,S//4)).astype(np.float32),2.0)
    n2=ndi.zoom(n2,4,order=1)[:S,:S]
    n=(n-n.mean())/n.std()+0.8*(n2-n2.mean())/n2.std()
    thr=np.quantile(n[::7,::7],1-holes)
    pin=np.clip((n-thr)*3.0,0,1)
    roll=0.93+0.07*vnoise(S,5,seed+1,2)
    return (1-0.85*pin)*roll

def lay(canvas,mask,color,alpha=0.94,tex=None,shift=(0,0)):
    m=mask
    if shift!=(0,0): m=np.roll(m,shift,axis=(0,1))
    if tex is not None: m=m*tex
    m=(m*alpha)[...,None]
    col=color if isinstance(color,np.ndarray) and color.ndim==3 else np.asarray(color,np.float32)
    canvas*= (1-m); canvas+= m*col

def blend_roll(S,stops):
    """vertical rainbow roll: stops = [(y in 0..1, (r,g,b) 0..255), ...] -> (S,S,3)"""
    y=np.linspace(0,1,S,dtype=np.float32); ys=[s[0] for s in stops]
    cols=np.array([s[1] for s in stops],np.float32)/255
    out=np.stack([np.interp(y,ys,cols[:,k]) for k in range(3)],1)
    band=1+0.025*np.sin(np.linspace(0,60,S))[:,None]
    return np.broadcast_to((out*band)[:,None,:],(S,S,3)).astype(np.float32)

def paper(S,seed=7):
    rng=np.random.default_rng(seed)
    f=ndi.gaussian_filter(rng.random((S,S)).astype(np.float32),S/4096*3)
    f=(f-f.mean())/f.std()
    c=np.empty((S,S,3),np.float32)
    c[:]=PAPER; c*= (1+0.012*f)[...,None]
    c*= (0.985+0.03*vnoise(S,3,seed+3,2))[...,None]
    return c

def block_rect(S,x0,y0,x1,y1,seed=3,rough=1.0):
    """block outline with a slightly wobbly, hand-cut edge."""
    yy,xx=np.mgrid[0:S,0:S].astype(np.float32)
    wob=(vnoise(S,90,seed,2)-0.5)*S/4096*10*rough
    d=np.minimum(np.minimum(xx-x0*S,x1*S-xx),np.minimum(yy-y0*S,y1*S-yy))+wob
    return np.clip(d+0.5,0,1)

def pencil(canvas,S,items):
    """items: (text, x(0..1), y(0..1), size(frac of S), anchor, italic)"""
    im=Image.new('L',(S,S),0); d=ImageDraw.Draw(im)
    for text,x,y,size,anchor,ital in items:
        f=ImageFont.truetype(SERIF_I if ital else SERIF,int(size*S))
        d.text((x*S,y*S),text,font=f,fill=255,anchor=anchor)
    m=np.asarray(im,np.float32)/255
    rng=np.random.default_rng(5); g=ndi.gaussian_filter(rng.random((S,S)).astype(np.float32),S/4096*1.5)
    g=(g-g.mean())/g.std()
    m=m*np.clip(0.72+0.25*g,0,1)
    canvas*= (1-m[...,None]); canvas+= m[...,None]*np.array([0.33,0.32,0.34],np.float32)

def save(canvas,path):
    Image.fromarray((np.clip(canvas,0,1)*255+0.5).astype(np.uint8)).save(path,optimize=True)
