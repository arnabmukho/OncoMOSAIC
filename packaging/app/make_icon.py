"""Generate the app icon (mosaic of omics-layer tiles) as PNG + ICO."""
import sys
from PIL import Image, ImageDraw
out = sys.argv[1] if len(sys.argv) > 1 else "packaging/app"
S = 256
img = Image.new("RGBA", (S, S), (0, 0, 0, 0))
d = ImageDraw.Draw(img)
d.rounded_rectangle([8, 8, S - 8, S - 8], radius=48, fill=(18, 38, 66, 255))
cols = [(46, 196, 182), (255, 159, 28), (231, 29, 54), (110, 168, 254)]
g, m = 4, 36
cell = (S - 2 * m) // g
for i in range(g):
    for j in range(g):
        c = cols[(i * 3 + j * 2 + (i * j) % 3) % 4]
        x, y = m + j * cell, m + i * cell
        d.rounded_rectangle([x + 5, y + 5, x + cell - 5, y + cell - 5], radius=10, fill=c + (255,))
img.save(f"{out}/icon.png")
img.save(f"{out}/icon.ico", sizes=[(16, 16), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)])
