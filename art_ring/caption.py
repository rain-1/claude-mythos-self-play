"""Foot captions for the three rendered sheets (ring, bowls, bangles)."""
from PIL import Image, ImageDraw, ImageFont
import numpy as np
F = '/usr/share/fonts/truetype/liberation/LiberationSerif-%s.ttf'
def cap(src, dst, lines, colour, x, y0, anchor, strength=0.9):
    im = Image.open(src).convert('RGB'); S = im.size[0]; k = S/2048
    lay = Image.new('L', im.size, 0); d = ImageDraw.Draw(lay); y = y0*S
    for kind, text in lines:
        size = {'t': 46, 'i': 31, 's': 24}[kind]
        f = ImageFont.truetype(F % ('Italic' if kind == 'i' else 'Regular'), int(size*k))
        d.text((x*S, y), text, font=f, fill=255 if kind == 't' else (225 if kind == 'i' else 180), anchor=anchor)
        y += {'t': 0.036, 'i': 0.0245, 's': 0.026}[kind]*S
    a = np.asarray(lay, np.float32)[..., None]/255*strength
    arr = np.asarray(im, np.float32)/255
    arr = arr*(1 - a) + np.array(colour)*a
    Image.fromarray((arr*255 + 0.5).astype(np.uint8)).save(dst)

cap('ring_full.png', 'fat_ring.png', [
    ('t', 'A RING WOUND FROM RINGS OF ITS OWN SIZE'),
    ('i', 'Every thread here is a closed circle of radius 1, the same as the red core.'),
    ('i', 'No two touch, every two are linked, and together they leave no gap: 1,030 threads'),
    ('i', 'drawn out of a continuum that fills the whole body, 2π² of space.'),
    ('s', 'seven shells at distance 0.16 … 0.94 from the core, cut back in steps   ·   silk on linen, one red cord'),
], (0.16, 0.11, 0.07), 0.045, 0.868, 'ls')
cap('bowls_full.png', 'two_knots.png', [
    ('t', 'TWO KNOTS ON EVERY BOWL'),
    ('i', 'Brass rings of radius 1 lie in a row, the first through the centre. Every sphere about the centre meets the row'),
    ('i', 'exactly twice (red knots), and a sphere with two holes combs into circles. So space fills with circles — of every size.'),
    ('s', 'after A. Szulkin, 1983   ·   twelve half-spheres, radii 0.25 … 5.75, wound along their circles   ·   thread, brass, red knots'),
], (0.93, 0.91, 0.84), 0.5, 0.905, 'ms')
cap('bangles_full.png', 'bangles.png', [
    ('t', 'THIRTY-SEVEN BANGLES, EVERY TWO LINKED'),
    ('i', 'The same ring thinned to 37 of its circles: one red, six rose, twelve gold, eighteen silver, all of radius 1.'),
    ('i', 'All 666 pairs are linked once. Proved here: equal circles can fill a region smoothly in no other way.'),
    ('s', 'circles on the tori at distance 0.3, 0.6, 0.9 from the red one   ·   wire on velvet'),
], (0.90, 0.86, 0.74), 0.5, 0.905, 'ms')
