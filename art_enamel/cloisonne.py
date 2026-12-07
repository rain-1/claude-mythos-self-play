"""Cloisonne enamel engine.  A design is two PIL images drawn at ss x the final size:
   col  (RGB)  flat enamel colours, one per cell
   wire (L)    the gold wires (cloisons) soldered to the body
fire() downsamples them and adds what makes it enamel: pooling against the wire, mottled
glass, pits, polished gold wire with a lit and a shaded edge, and a glaze reflection."""
import numpy as np
from PIL import Image
from scipy import ndimage as ndi

GOLD = np.array([0.86, 0.66, 0.27], np.float32)

def noise(shape, sigma, seed, red=None):
    rng = np.random.default_rng(seed)
    red = red or max(1, int(sigma // 3))
    h, w = shape[0] // red + 2, shape[1] // red + 2
    n = ndi.gaussian_filter(rng.standard_normal((h, w)).astype(np.float32), sigma / red)
    n /= n.std() + 1e-9
    if red > 1:
        n = np.asarray(Image.fromarray(n).resize((w * red, h * red), Image.BICUBIC))
    return n[:shape[0], :shape[1]]

def down(img, ss):
    if ss == 1: return np.asarray(img, np.float32) / 255
    w, h = img.size
    return np.asarray(img.resize((w // ss, h // ss), Image.BOX), np.float32) / 255

def fire(col, wire, ss=2, seed=1, light=(-0.55, -0.83), gloss=None, pool=0.24, wire_gain=1.0, mottle=1.0):
    c = down(col, ss); w = down(wire, ss)
    H, W = w.shape
    d = ndi.distance_transform_edt(w < 0.35).astype(np.float32)
    shade = 1 - pool * np.exp(-d / 3.2) + 0.06 * (1 - np.exp(-d / 16.0))
    shade *= 1 + mottle * (0.045 * noise((H, W), 38, seed) + 0.028 * noise((H, W), 5, seed + 1))
    rng = np.random.default_rng(seed + 2)
    pits = (rng.random((H, W)) < 1 / 2600).astype(np.float32)
    pits = ndi.gaussian_filter(pits, 0.9) * 7.0
    shade *= 1 - 0.55 * np.clip(pits, 0, 1)
    # a little white opacity in the glass: saturated colours go slightly milky in the middle of a cell
    milk = 0.05 * (1 - np.exp(-d / 9.0))
    c = c * shade[..., None] * (1 - milk[..., None]) + milk[..., None]
    # wire
    wb = ndi.gaussian_filter(w, 1.1)
    gy, gx = np.gradient(wb)
    s = -(gx * light[0] + gy * light[1]) * 3.2
    brushed = 1 + 0.10 * noise((H, W), 1.2, seed + 3, red=1)
    g = GOLD[None, None, :] * (0.80 * brushed)[..., None]
    g = g + np.clip(s, 0, 1)[..., None] * np.array([0.55, 0.50, 0.36], np.float32) * wire_gain
    g = g * (1 - 0.75 * np.clip(-s, 0, 1))[..., None]
    wm = np.clip(w * 1.25, 0, 1)[..., None]
    out = c * (1 - wm) + g * wm
    if gloss is not None:
        gl = gloss * (1 + 0.10 * noise((H, W), 9, seed + 4))
        gl = np.clip(gl, 0, 1)[..., None]
        out = out * (1 - 0.10 * gl) + 0.30 * gl * np.array([1.0, 0.98, 0.94], np.float32)
    return np.clip(out, 0, 1)

def cloth(H, W, seed=7, base=(0.105, 0.115, 0.135)):
    """dark slubbed silk the object lies on"""
    y, x = np.mgrid[0:H, 0:W].astype(np.float32)
    weave = 0.5 + 0.25 * np.sin(x * 2 * np.pi / 3.0) * np.sin(y * 2 * np.pi / 3.0)
    slub = noise((H, W), 2.0, seed, red=1)
    slub = ndi.gaussian_filter1d(slub, 22, axis=1) * 3.0
    big = noise((H, W), 260, seed + 1)
    t = 1 + 0.10 * (weave - 0.5) + 0.10 * slub + 0.10 * big
    vig = 1 - 0.35 * (((x - W / 2) / (W / 2)) ** 2 + ((y - H / 2) / (H / 2)) ** 2) / 2
    return (np.array(base, np.float32)[None, None, :] * (t * vig)[..., None]).astype(np.float32)

def gilt(H, W, mask, bump, light=(-0.55, -0.83), seed=3):
    """polished gilt-bronze mount: mask in [0,1], bump = height field to light"""
    gy, gx = np.gradient(ndi.gaussian_filter(bump, 1.5))
    s = -(gx * light[0] + gy * light[1])
    s = s / (np.abs(s).max() + 1e-9)
    base = GOLD[None, None, :] * (0.62 + 0.05 * noise((H, W), 1.5, seed, red=1))[..., None]
    out = base * (1 + 0.9 * s[..., None]) + np.clip(s, 0, 1)[..., None] ** 3 * 0.55
    return np.clip(out, 0, 1), mask

def save(arr, path, size=None):
    im = Image.fromarray((np.clip(arr, 0, 1) * 255 + 0.5).astype(np.uint8))
    if size: im = im.resize(size, Image.LANCZOS)
    im.save(path, optimize=True)
    return im
