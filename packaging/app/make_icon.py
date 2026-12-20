"""Generate the OncoMOSAIC icon: DNA double helix (genome), RNA strand (transcriptome)
and methyl-group lollipops (epigenome) on a gradient tile. Writes icon.png + icon.ico."""
import math
import sys

from PIL import Image, ImageDraw, ImageFilter

out = sys.argv[1] if len(sys.argv) > 1 else "packaging/app"
SS = 4                      # supersampling for smooth edges
S = 256 * SS


def lerp(a, b, t):
    return tuple(int(a[i] + (b[i] - a[i]) * t) for i in range(len(a)))


# ---- background: rounded tile with diagonal deep-navy -> teal gradient ----
bg = Image.new("RGBA", (S, S))
px = bg.load()
c0, c1 = (12, 20, 48), (10, 92, 110)
for y in range(S):
    for x in range(S):
        px[x, y] = lerp(c0, c1, (x + y) / (2 * S)) + (255,)
mask = Image.new("L", (S, S), 0)
ImageDraw.Draw(mask).rounded_rectangle([6 * SS, 6 * SS, S - 6 * SS, S - 6 * SS], radius=56 * SS, fill=255)
img = Image.new("RGBA", (S, S), (0, 0, 0, 0))
img.paste(bg, (0, 0), mask)

# soft glow behind the helix
glow = Image.new("RGBA", (S, S), (0, 0, 0, 0))
ImageDraw.Draw(glow).ellipse([60 * SS, 30 * SS, 196 * SS, 226 * SS], fill=(80, 220, 255, 70))
img = Image.alpha_composite(img, glow.filter(ImageFilter.GaussianBlur(28 * SS)))
d = ImageDraw.Draw(img)

# ---- DNA double helix (vertical, slightly tilted) ----
cx, top, bot = 112 * SS, 34 * SS, 222 * SS
amp, turns = 40 * SS, 1.75
strandA, strandB = (90, 200, 255), (255, 120, 170)
bases = [(255, 196, 60), (120, 230, 140), (255, 110, 90), (150, 140, 255)]   # A T G C
N = 400


def helix_pt(t, phase):
    y = top + (bot - top) * t
    ang = 2 * math.pi * turns * t + phase
    return cx + amp * math.sin(ang), y, math.cos(ang)        # depth from cos


# base-pair rungs first (behind strands)
rungs = 14
for i in range(rungs):
    t = (i + 0.5) / rungs
    xa, y, za = helix_pt(t, 0)
    xb, _, _ = helix_pt(t, math.pi)
    mid = (xa + xb) / 2
    col = bases[i % 4]
    col2 = bases[(i + 1) % 4 if i % 2 else (i + 3) % 4]
    w = 5 * SS
    d.line([(xa, y), (mid, y)], fill=col + (255,), width=w)
    d.line([(mid, y), (xb, y)], fill=col2 + (255,), width=w)


def draw_strand(phase, color, front):
    """Tube-shaded strand drawn as overlapping discs (smooth edges, 3-D highlight)."""
    R = 6 * SS
    for k in range(N * 3 + 1):
        x, y, z = helix_pt(k / (N * 3), phase)
        if (z >= 0) != front:
            continue
        shade = 0.6 + 0.4 * (z + 1) / 2
        c = tuple(int(v * shade) for v in color)
        d.ellipse([x - R, y - R, x + R, y + R], fill=c + (255,))
        hl = tuple(min(255, int(v * shade + 70)) for v in color)
        d.ellipse([x - R * 0.55 - 2 * SS, y - R * 0.5, x - R * 0.05, y + R * 0.1], fill=hl + (255,))


for front in (False, True):                          # back halves, then front halves
    draw_strand(0, strandA, front)
    draw_strand(math.pi, strandB, front)

# ---- epigenome: methyl (CH3) lollipops on the front strand ----
me = (255, 214, 70)
for t in (0.17, 0.45, 0.74):
    x, y, z = helix_pt(t, 0)
    if z < 0:
        x, y, z = helix_pt(t + 0.14, 0)
    ex, ey = x - 26 * SS, y - 14 * SS
    d.line([(x, y), (ex, ey)], fill=(255, 240, 200, 255), width=4 * SS)
    r = 9 * SS
    d.ellipse([ex - r, ey - r, ex + r, ey + r], fill=me + (255,), outline=(255, 255, 255, 255), width=2 * SS)

# ---- transcriptome: single RNA strand flowing out to the right with nucleotide beads ----
rna = (190, 130, 255)
pts = []
for k in range(400):
    t = k / 399
    x = 158 * SS + 52 * SS * t + 14 * SS * math.sin(t * math.pi * 3)
    y = 62 * SS + 150 * SS * t
    pts.append((x, y))
R = 4 * SS
for x, y in pts:
    d.ellipse([x - R, y - R, x + R, y + R], fill=rna + (255,))
for i, k in enumerate(range(20, 400, 42)):
    x, y = pts[k]
    col = bases[i % 4]
    r = 7 * SS
    d.ellipse([x - r, y - r, x + r, y + r], fill=col + (255,), outline=(255, 255, 255, 240), width=2 * SS)
# 5' -> 3' arrow head at the end of the transcript
x, y = pts[-1]
d.polygon([(x - 9 * SS, y - 4 * SS), (x + 9 * SS, y - 4 * SS), (x, y + 12 * SS)], fill=rna + (255,))

final = img.resize((256, 256), Image.LANCZOS)
final.save(f"{out}/icon.png")
final.save(f"{out}/icon.ico", sizes=[(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)])
img.resize((512, 512), Image.LANCZOS).save(f"{out}/icon-512.png")
print("icon written")
