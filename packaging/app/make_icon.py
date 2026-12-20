"""Generate the OncoMOSAIC icon: DNA double helix (genome), RNA strand (transcriptome) and
methyl-group lollipops (epigenome) on a bright ivory tile with a multi-omics gradient rim and the
OncoMOSAIC wordmark. Small sizes (<=48 px) use the same art without text so it stays legible.
Writes icon.png, icon-512.png and icon.ico."""
import math
import os
import sys

from PIL import Image, ImageDraw, ImageFilter, ImageFont

out = sys.argv[1] if len(sys.argv) > 1 else "packaging/app"
SS = 4
S = 256 * SS


def lerp(a, b, t):
    return tuple(int(a[i] + (b[i] - a[i]) * t) for i in range(len(a)))


def font(size, bold=True):
    names = (["seguisb.ttf", "segoeuib.ttf", "arialbd.ttf"] if bold else ["segoeui.ttf", "arial.ttf"]) + \
            ["DejaVuSans-Bold.ttf", "DejaVuSans.ttf"]
    dirs = [os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts"), "/usr/share/fonts/truetype/dejavu",
            "/usr/share/fonts/dejavu", "/usr/share/fonts/TTF"]
    for n in names:
        for d_ in dirs:
            f = os.path.join(d_, n)
            if os.path.exists(f):
                return ImageFont.truetype(f, size)
    return ImageFont.load_default()


def art_layer():
    img = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    # ---- DNA double helix (vertical, slightly tilted) ----
    cx, top, bot = 112 * SS, 34 * SS, 222 * SS
    amp, turns = 40 * SS, 1.75
    strandA, strandB = (40, 150, 230), (236, 72, 130)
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
        d.line([(x, y), (ex, ey)], fill=(201, 150, 20, 255), width=4 * SS)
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


    return img


RIM = [(58, 155, 220), (143, 99, 232), (224, 165, 38), (232, 93, 93), (58, 155, 220)]


def rim_colour(t):
    t = t % 1.0 * 4
    i = int(t)
    return lerp(RIM[i], RIM[i + 1], t - i)


def tile(with_text: bool):
    img = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    inset, rad = 8 * SS, 58 * SS
    # gradient rim: conic sweep through the omics colours
    rim = Image.new("RGBA", (S, S)); px = rim.load()
    c = S / 2
    for y in range(0, S, 2):
        for x in range(0, S, 2):
            col = rim_colour((math.atan2(y - c, x - c) / (2 * math.pi)) + 0.5) + (255,)
            px[x, y] = col; px[x + 1, y] = col; px[x, y + 1] = col; px[x + 1, y + 1] = col
    m = Image.new("L", (S, S), 0)
    ImageDraw.Draw(m).rounded_rectangle([inset, inset, S - inset, S - inset], radius=rad, fill=255)
    shadow = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    ImageDraw.Draw(shadow).rounded_rectangle([inset, inset + 6 * SS, S - inset, S - inset + 6 * SS], radius=rad, fill=(10, 20, 40, 90))
    img = Image.alpha_composite(img, shadow.filter(ImageFilter.GaussianBlur(6 * SS)))
    img.paste(rim, (0, 0), m)
    # ivory face
    b = 7 * SS
    face = Image.new("RGBA", (S, S)); fp = face.load()
    for y in range(S):
        col = lerp((255, 253, 247), (246, 239, 226), y / S) + (255,)
        for x in range(S):
            fp[x, y] = col
    fm = Image.new("L", (S, S), 0)
    ImageDraw.Draw(fm).rounded_rectangle([inset + b, inset + b, S - inset - b, S - inset - b], radius=rad - b, fill=255)
    img.paste(face, (0, 0), fm)
    # soft colour glow behind the art
    glow = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    ImageDraw.Draw(glow).ellipse([70 * SS, 30 * SS, 190 * SS, 180 * SS], fill=(143, 99, 232, 45))
    img = Image.alpha_composite(img, glow.filter(ImageFilter.GaussianBlur(26 * SS)))
    art = art_layer()
    k, top = (0.70, 14 * SS) if with_text else (0.86, 14 * SS)
    art = art.resize((int(S * k), int(S * k)), Image.LANCZOS)
    img.alpha_composite(art, (int((S - art.width) / 2 + 4 * SS), top))
    if with_text:
        d = ImageDraw.Draw(img)
        f = font(31 * SS)
        w1 = d.textlength("Onco", font=f); w2 = d.textlength("MOSAIC", font=f)
        x = (S - w1 - w2) / 2; y = 190 * SS
        d.text((x, y), "Onco", font=f, fill=(20, 33, 61, 255))
        # gradient "MOSAIC"
        tm = Image.new("L", (S, S), 0)
        ImageDraw.Draw(tm).text((x + w1, y), "MOSAIC", font=f, fill=255)
        grad = Image.new("RGBA", (S, S)); gp = grad.load()
        for xx in range(int(x + w1), int(x + w1 + w2) + 1):
            col = rim_colour((xx - x - w1) / max(1, w2) * 0.75) + (255,)
            for yy in range(int(y), int(y + 40 * SS)):
                gp[xx, yy] = col
        img.paste(grad, (0, 0), tm)
    return img


big = tile(True)
small = tile(False)
big.resize((256, 256), Image.LANCZOS).save(f"{out}/icon.png")
big.resize((512, 512), Image.LANCZOS).save(f"{out}/icon-512.png")
small.resize((256, 256), Image.LANCZOS).save(f"{out}/icon-small.png")
frames = [small.resize((n, n), Image.LANCZOS) for n in (16, 24, 32, 48)] + \
         [big.resize((n, n), Image.LANCZOS) for n in (64, 128, 256)]
frames[-1].save(f"{out}/icon.ico", sizes=[(f.width, f.height) for f in frames], append_images=frames[:-1])
print("icon written")
