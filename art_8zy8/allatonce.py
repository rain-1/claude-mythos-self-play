"""EVERY BEST WAY AT ONCE -- sun print (cyanotype).  For n = 2..7 every minimum arrangement of lights is laid on the same
sheet in turn (pins = lighthouses, thread = beams), each for an equal share of the exposure.  Doses add: thread that lies
in every arrangement stays white, thread used once is a ghost.   usage: allatonce.py W out.png"""
import sys, json, numpy as np
from scipy.ndimage import gaussian_filter
from PIL import Image, ImageDraw, ImageFont
W=int(sys.argv[1]); OUT=sys.argv[2]; S=W/2048.0; MD=sys.argv[3] if len(sys.argv)>3 else 'math_beams'
def noise(shape,sig,seed):
    r=np.random.default_rng(seed).standard_normal(shape).astype(np.float32); r=gaussian_filter(r,sig,mode='wrap'); r-=r.mean(); return r/r.std()
paper=np.array([0.957,0.937,0.878]); img=np.ones((W,W,3))*paper
img*= (1+0.016*noise((W,W),0.9*S,1)[...,None]+0.012*noise((W,W),50*S,2)[...,None])
blue_lo=np.array([0.40,0.60,0.77]); blue_hi=np.array([0.030,0.105,0.275])
def sunprint(dose,px0,py0,k,pad):
    PW=dose.shape[0]; Q=PW+2*pad
    expo=1.0+0.05*noise((Q,Q),120*S,10+k)+0.03*noise((Q,Q),12*S,20+k)
    full=np.ones((Q,Q),np.float32); full[pad:pad+PW,pad:pad+PW]=dose
    full=gaussian_filter(full,0.45*S)
    b=np.clip(expo*full,0,1)**0.80
    y2,x2=np.mgrid[0:Q,0:Q].astype(np.float32)
    b=np.clip(b*(1+0.035*noise((Q,Q),(1.2*S,60*S),30+k)),0,1)
    tb=pad*0.45*(1+0.8*noise((Q,),9*S,40+k)); tb2=pad*0.45*(1+0.8*noise((Q,),9*S,50+k))
    coat=np.clip((x2-tb[:,None]*0.6-3*S)/(2.5*S),0,1)*np.clip((Q-tb2[:,None]*0.6-3*S-x2)/(2.5*S),0,1)
    coat*=np.clip((y2-4*S-0.25*tb[None,:])/(2.5*S),0,1)*np.clip((Q-4*S-0.25*tb2[None,:]-y2)/(2.5*S),0,1)
    col=blue_lo[None,None,:]*(1-b[...,None])+blue_hi[None,None,:]*b[...,None]
    t=np.clip(b*2.4,0,1)[...,None]; unexp=paper*np.array([0.975,0.985,0.99])
    col=unexp*(1-t)+col*t
    col*=(1+0.03*noise((Q,Q),0.8*S,70+k)[...,None])
    sl=(slice(py0-pad,py0-pad+Q),slice(px0-pad,px0-pad+Q)); a_=coat[...,None]
    img[sl]=img[sl]*(1-a_)+col*a_
pad=int(26*S)
def panel(n,sols,PW,SS,k=1.0,gam=2.2,o_=0.15):
    """mean over arrangements of the light that gets past pins and thread"""
    Q=PW*SS; acc=np.zeros((Q,Q),np.float64); o=o_*Q; c=(1-2*o_)*Q/(n-1)
    P=lambda p:(o+p[0]*c, Q-(o+p[1]*c))
    for seg in sols:
        im=Image.new('L',(Q,Q),255); dr=ImageDraw.Draw(im)
        for a,b in seg:
            dr.line([P(a),P(b)],fill=0,width=max(int(2.6*k*S*SS),1))
        for a,b in seg:
            x,y=P(a); r=6.2*k*S*SS; dr.ellipse([x-r,y-r,x+r,y+r],fill=0)
        acc+=np.asarray(im,np.float64)
    acc=np.asarray(Image.fromarray((acc/len(sols)).astype(np.float32)).resize((PW,PW),Image.LANCZOS),np.float64)/255
    im=Image.new('L',(Q,Q),255); dr=ImageDraw.Draw(im)                  # a seed bead on every island, all the time
    for x in range(n):
        for y in range(n):
            px,py=P((x,y)); r=3.3*k*S*SS; dr.ellipse([px-r,py-r,px+r,py+r],fill=0)
    beads=np.asarray(im.resize((PW,PW),Image.LANCZOS),np.float64)/255
    return (np.clip(acc,0,1)**gam*(0.25+0.75*beads)).astype(np.float32)
PB=int(1060*S); PWs=int(296*S); gx=int(62*S)
oxb=(W-PB)//2; oy=int(222*S); oxs=(W-5*PWs-4*gx)//2; oys=oy+PB+int(112*S)
info={}
d=json.load(open(f'{MD}/enum_D7.json')); info[7]=(d['m'],d['count'],d['orbits'],d['complete'],oxb,oy,PB)
sunprint(panel(7,d['all'],PB,2,1.45,3.2,0.115),oxb,oy,60,pad)
for k,n in enumerate([2,3,4,5,6]):
    d=json.load(open(f'{MD}/enum_D{n}.json')); px0=oxs+k*(PWs+gx)
    sunprint(panel(n,d['all'],PWs,3,0.72),px0,oys,10*k,int(18*S)); info[n]=(d['m'],d['count'],d['orbits'],d['complete'],px0,oys,PWs)
im=Image.fromarray((np.clip(img,0,1)*255+.5).astype(np.uint8)); dr=ImageDraw.Draw(im)
F=lambda nm,sz: ImageFont.truetype(f'/usr/share/fonts/truetype/liberation/LiberationSerif-{nm}.ttf',int(sz*S))
pc=(78,78,90); rc=(205,52,42)
for n,(m,cnt,orb,comp,px0,py0,pw) in info.items():
    if n==7:
        dr.text((px0-pad+int(4*S),py0+pw+pad+int(4*S)),f'{n*n} islands, {m} lights',font=F('Italic',27),fill=pc)
        dr.text((px0+pw+pad-int(4*S),py0+pw+pad+int(5*S)),f'{cnt:,} ways, each for 1/{cnt:,} of the exposure',font=F('Regular',25),fill=rc,anchor='ra')
    else:
        dr.text((px0-int(12*S),py0+pw+int(22*S)),f'{n*n} islands, {m} lights',font=F('Italic',19.5),fill=pc)
        dr.text((px0+pw+int(12*S),py0+pw+int(23*S)),f'{cnt} ways',font=F('Regular',18.5),fill=pc,anchor='ra')
dr.text((oxs-int(18*S),int(96*S)),'Every Best Way at Once',font=F('Regular',56),fill=pc)
by=oys+PWs+int(74*S); bx=oxs-int(18*S)
L=['A bead on every island, a pin for every lighthouse, a thread for every beam. Each best arrangement lay on the paper for an equal share',
   'of the sun, and then the next. Thread that belongs to every arrangement stayed white; thread that only one of them uses is a ghost.',
   'The four corner pins never moved: a corner island can only be lit by a beam that ends on it, and beams end on lighthouses.']
for i,l in enumerate(L): dr.text((bx,by+int(33*i*S)),l,font=F('Italic',25.5),fill=pc)
dr.text((bx,by+int(112*S)),'MathOverflow 508108 (opposite bearings count as different). Minimum number of lights 4, 6, 8, 10, 12, 17 for n = 2 … 7; every minimum arrangement enumerated by CP-SAT, '
        'rotations and mirror images counted separately.',font=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf',int(14.6*S)),fill=pc)
im.save(OUT); json.dump({str(k):v[:4] for k,v in sorted(info.items())},open(OUT.replace('.png','.json'),'w')); print('saved',OUT,{k:v[:4] for k,v in sorted(info.items())})
