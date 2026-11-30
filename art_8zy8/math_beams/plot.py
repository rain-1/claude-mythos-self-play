import json,sys
from PIL import Image, ImageDraw
import colorsys
def plot(f,out,C=90):
    d=json.load(open(f)); n=d['n']; W=C*(n+1)
    im=Image.new('RGB',(W,W),(250,246,236)); dr=ImageDraw.Draw(im)
    X=lambda p:(C*(p[0]+1),W-C*(p[1]+1))
    for i,(a,b) in enumerate(d['beams']):
        col=tuple(int(255*c) for c in colorsys.hsv_to_rgb(i/len(d['beams']),.8,.75))
        ax,ay=X(a); bx,by=X(b); dr.line([ax,ay,bx,by],fill=col,width=5)
        mx,my=ax+.8*(bx-ax),ay+.8*(by-ay); dr.ellipse([mx-7,my-7,mx+7,my+7],fill=col)
    for x in range(n):
        for y in range(n):
            px,py=X((x,y)); dr.ellipse([px-5,py-5,px+5,py+5],fill=(30,30,60))
    for a,b in d['beams']:
        px,py=X(a); dr.ellipse([px-11,py-11,px+11,py+11],outline=(200,30,30),width=4)
    im.save(out)
plot(sys.argv[1],sys.argv[2])
