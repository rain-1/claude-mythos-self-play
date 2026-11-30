"""THE ROSE OF SEVENTEEN WINDS -- engraving.  All the beams of one minimum arrangement carried to a common centre.
A point of the rose is one beam: its bearing is the beam's bearing, its length the number of islands it lights.
Hairlines: every bearing there is on a 7 x 7 sea (96 of them) drawn to the most islands a beam on that bearing can light,
floor(6 / max(|a|,|b|)).  Small roses: one minimum arrangement for each smaller sea.
usage: rose.py W sol.json out.png [mathdir]"""
import sys, json, math, numpy as np
from scipy.ndimage import gaussian_filter
from PIL import Image, ImageDraw, ImageFont
W=int(sys.argv[1]); SOL=json.load(open(sys.argv[2])); OUT=sys.argv[3]; MD=sys.argv[4] if len(sys.argv)>4 else 'math_beams'
S=W/2048.0; SS=2; Q=W*SS; s=S*SS
def noise(shape,sig,seed):
    r=np.random.default_rng(seed).standard_normal(shape).astype(np.float32); r=gaussian_filter(r,sig,mode='wrap'); r-=r.mean(); return r/r.std()
ink=Image.new('L',(Q,Q),0); red=Image.new('L',(Q,Q),0); di=ImageDraw.Draw(ink); dr_=ImageDraw.Draw(red)
def beams_of(d):
    out=[]
    for a,b in d['beams'] if isinstance(d,dict) else d:
        dx,dy=b[0]-a[0],b[1]-a[1]; g=math.gcd(abs(dx),abs(dy)); out.append(((dx//g,dy//g),g))
    return out
def prim(R):
    return [(a,b) for a in range(-R,R+1) for b in range(-R,R+1) if (a or b) and math.gcd(abs(a),abs(b))==1]
def hatch_poly(layer,pts,ang,pitch,width):
    """fill polygon with parallel engraved lines"""
    m=Image.new('L',(Q,Q),0); ImageDraw.Draw(m).polygon(pts,fill=255)
    xs=[p[0] for p in pts]; ys=[p[1] for p in pts]; x0,x1,y0,y1=int(min(xs))-2,int(max(xs))+3,int(min(ys))-2,int(max(ys))+3
    x0=max(x0,0); y0=max(y0,0); x1=min(x1,Q); y1=min(y1,Q)
    yy,xx=np.mgrid[y0:y1,x0:x1].astype(np.float32)
    u=(xx*math.cos(ang)+yy*math.sin(ang))/pitch; st=np.abs(u-np.rint(u))*pitch
    a=np.clip((width/2-st)+0.5,0,1)*(np.asarray(m.crop((x0,y0,x1,y1)),np.float32)/255)
    cur=np.asarray(layer.crop((x0,y0,x1,y1)),np.float32)/255
    layer.paste(Image.fromarray((np.maximum(cur,a)*255).astype(np.uint8)),(x0,y0))
def rose(cx,cy,U,n,beams,big=True):
    R=n-1; d=di
    lw=lambda v: max(int(round(v*s)),1)
    # distance rings
    for k in range(1,R+1):
        r=k*U; d.ellipse([cx-r,cy-r,cx+r,cy+r],outline=150 if k<R else 255,width=lw(0.9 if k<R else 1.6))
    if big:
        r=(R+0.42)*U; d.ellipse([cx-r,cy-r,cx+r,cy+r],outline=255,width=lw(1.2))
        r2=(R+0.60)*U; d.ellipse([cx-r2,cy-r2,cx+r2,cy+r2],outline=255,width=lw(2.6))
        for t in range(360):
            a=math.radians(t); l=0.18*U if t%5 else (0.30*U if t%15 else 0.42*U)
            d.line([cx+(R+0.05)*U*math.cos(a)*1.0+0,cy-(R+0.05)*U*math.sin(a),cx+((R+0.05)*U+l*0.0)*math.cos(a),cy-((R+0.05)*U)*math.sin(a)],fill=0)
            d.line([cx+r*math.cos(a),cy-r*math.sin(a),cx+(r-l*0.55)*math.cos(a),cy-(r-l*0.55)*math.sin(a)],fill=255,width=lw(0.8 if t%5 else 1.3))
    # every bearing, to its longest possible reach
    used={v for v,g in beams}
    for v in prim(R):
        rr=max(abs(v[0]),abs(v[1])); cap=R//rr; a=math.atan2(v[1],v[0]); L=cap*U
        ex,ey=cx+L*math.cos(a),cy-L*math.sin(a)
        d.line([cx,cy,ex,ey],fill=205,width=lw(0.75 if big else 0.6))
        q=(2.3 if big else 1.4)*s; d.ellipse([ex-q,ey-q,ex+q,ey+q],fill=255)
    # the beams: compass points, one half cut dark
    for v,g in sorted(beams,key=lambda t:-t[1]):
        a=math.atan2(v[1],v[0]); L=g*U; hw=(0.16*U if g>1 else 0.11*U)*(1.0 if big else 1.25)
        c,sn=math.cos(a),math.sin(a); tip=(cx+L*c,cy-L*sn); b0=0.30*U if g>1 else 0.26*U
        pl=(cx+b0*c-hw*sn,cy-b0*sn-hw*c); pr=(cx+b0*c+hw*sn,cy-b0*sn+hw*c); ctr=(cx,cy)
        layer=red if g==1 else ink; dd=dr_ if g==1 else di
        blank=Image.new('L',(Q,Q),0)
        for L_ in (ink,red):                                  # clear under the point
            ImageDraw.Draw(L_).polygon([ctr,pl,tip,pr],fill=0)
        hatch_poly(layer,[ctr,pl,tip,(cx+b0*c,cy-b0*sn)],a+math.pi/2*0+0.0,(2.6 if big else 2.2)*s,(1.25 if big else 1.0)*s)
        if big: hatch_poly(layer,[ctr,pr,tip,(cx+b0*c,cy-b0*sn)],-a+math.pi/2,(7.5)*s,0.8*s)
        dd.line([ctr,pl,tip,pr,ctr],fill=255,width=lw(1.5 if big else 1.0),joint='curve'); dd.line([ctr,tip],fill=255,width=lw(1.0 if big else 0.8))
    q=(5.0 if big else 2.6)*s; di.ellipse([cx-q,cy-q,cx+q,cy+q],fill=255); q*=0.45; di.ellipse([cx-q,cy-q,cx+q,cy+q],fill=0)
n=SOL['n']; B=beams_of(SOL); m=len(B)
CX=Q*0.5; CY=Q*0.405; U=Q*0.0465
rose(CX,CY,U,n,B,True)
small={}
ks=[2,3,4,5,6]; sw=Q*0.150; sy=Q*0.800
for i,k in enumerate(ks):
    d=json.load(open(f'{MD}/enum_D{k}.json')); rep=d['all'][0]; bb=beams_of(rep)
    sx=Q*0.5+(i-2)*sw*1.08; rose(sx,sy,Q*0.046/(k-1),k,bb,False); small[k]=(sx,len(bb),sum(g for v,g in bb),d['count'])
# ---------- print ----------
paper=np.array([0.953,0.930,0.868],np.float32); indigo=np.array([0.105,0.125,0.270],np.float32); redc=np.array([0.80,0.19,0.15],np.float32)
I=np.asarray(ink.resize((W,W),Image.LANCZOS),np.float32)/255; Rr=np.asarray(red.resize((W,W),Image.LANCZOS),np.float32)/255
img=np.ones((W,W,3),np.float32)*paper
img*= (1+0.018*noise((W,W),0.9*S,1)+0.014*noise((W,W),60*S,2))[...,None]
yy,xx=np.mgrid[0:W,0:W].astype(np.float32)
pm=int(0.055*W); inside=(xx>pm)&(xx<W-pm)&(yy>pm)&(yy<W-pm)
dpl=np.minimum(np.minimum(xx-pm,W-pm-xx),np.minimum(yy-pm,W-pm-yy))
img*= (1-0.035*inside)[...,None]                                       # plate tone
img*= (1-0.10*np.exp(-np.abs(dpl)/(2.0*S))*(dpl>0)+0.05*np.exp(-np.abs(dpl)/(2.5*S))*(dpl<=0))[...,None]   # plate mark
bite=1+0.10*noise((W,W),1.1*S,5)
for lay,col in ((I,indigo),(Rr,redc)):
    a=np.clip(gaussian_filter(lay,0.35*S)*bite*1.02,0,1)[...,None]; img=img*(1-a)+col*a
im=Image.fromarray((np.clip(img,0,1)*255+.5).astype(np.uint8)); dr=ImageDraw.Draw(im)
F=lambda nm,sz: ImageFont.truetype(f'/usr/share/fonts/truetype/liberation/LiberationSerif-{nm}.ttf',int(sz*S))
pc=(46,50,92); rc=(196,50,40)
cx,cy,u=CX/SS,CY/SS,U/SS; R=n-1
for v,g in B:                                                         # step of each beam, written outside the ring
    a=math.atan2(v[1],v[0]); rr=(R+0.60)*u+26*S; tx,ty=cx+rr*math.cos(a),cy-rr*math.sin(a)
    dr.text((tx,ty),f'{v[0]},{v[1]}'.replace('-','−'),font=F('Italic',19),fill=rc if g==1 else pc,anchor='mm')
for k in range(1,R+1): dr.text((cx+k*u*math.cos(math.radians(11.5))+3*S,cy-k*u*math.sin(math.radians(11.5))),str(k),font=F('Regular',15),fill=pc,anchor='lm')
for k,(sx,mm,tot,cnt) in small.items():
    dr.text((sx/SS,sy/SS+W*0.054),f'{k*k} islands · {mm} lights',font=F('Italic',20),fill=pc,anchor='mt')
dr.text((pm+int(46*S),pm+int(34*S)),f'The Rose of {dict([(17,"Seventeen")]).get(m,str(m))} Winds',font=F('Regular',50),fill=pc)
tot=sum(g for v,g in B); ones=sum(1 for v,g in B if g==1); nb=len(prim(R)); capsum=sum(R//max(abs(a),abs(b)) for a,b in prim(R))
L=[f'All {m} beams of the big picture, carried to one centre. A point reaches as far as the number of islands its beam lights.',
   f'The hairlines are every bearing a {n} × {n} sea has, {nb} of them, each drawn to the most islands a beam on that bearing could light.',
   f'Only eight bearings reach six. Count alone asks for nine lights; the sea asks for {m}, and the {ones} red ones light nothing but another lighthouse.']
by=W-pm-int(128*S)
for i,l in enumerate(L): dr.text((pm+int(46*S),by+int(31*i*S)),l,font=F('Italic',22.5),fill=pc)
dr.text((pm+int(46*S),by+int(98*S)),f'Lengths: {", ".join(str(g) for v,g in sorted(B,key=lambda t:-t[1]))} = {tot} lightings of {n*n} islands. A beam with step (a, b) lights at most ⌊{R}/max(|a|,|b|)⌋ islands; '
        f'each bearing may be used once.',font=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf',int(13.6*S)),fill=pc)
im.save(OUT); print('saved',OUT,'beams',m,'sum',tot,'ones',ones,'bearings',nb,'capsum',capsum)
