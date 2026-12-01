"""The glyphs of DejaVu Sans for fastCOND's PNG plots, as 8-bit coverage bitmaps (150 dpi), zlib-compressed into
src/font_data.hpp. Run once when the faces or sizes change (needs Pillow and the DejaVu TTF files):

    python -P third_party/dejavu/make_font.py DIR_WITH_DEJAVU_TTF src/font_data.hpp

Faces (pixels at 150 dpi): regular 17 (8.2 pt), bold 19 (9.1 pt), oblique 17, small 13 (6.2 pt, for sub- and
superscripts). Characters: printable ASCII, the en dash and the minus sign."""
import sys
import zlib

from PIL import Image, ImageDraw, ImageFont

src, out = sys.argv[1], sys.argv[2]
FACES = [("DejaVuSans.ttf", 17), ("DejaVuSans-Bold.ttf", 19), ("DejaVuSans-Oblique.ttf", 17), ("DejaVuSans.ttf", 13)]
CHARS = [chr(c) for c in range(32, 127)] + ["–", "−"]

glyphs, blob = [], bytearray()
first = []
for fname, px in FACES:
    font = ImageFont.truetype(f"{src}/{fname}", px)
    first.append(len(glyphs))
    for ch in CHARS:
        x0, y0, x1, y1 = font.getbbox(ch, anchor="ls")
        w, h = max(0, x1 - x0), max(0, y1 - y0)
        if w and h:
            im = Image.new("L", (w, h), 0)
            ImageDraw.Draw(im).text((-x0, -y0), ch, font=font, fill=255, anchor="ls")
            data = im.tobytes()
        else:
            w = h = 0
            data = b""
        glyphs.append((ord(ch), w, h, x0, y0, round(font.getlength(ch) * 64), len(blob)))
        blob += data
first.append(len(glyphs))
z = zlib.compress(bytes(blob), 9)

L = ["// DejaVu Sans glyph bitmaps at 150 dpi, written by third_party/dejavu/make_font.py (licence: third_party/dejavu/LICENSE).",
     "#pragma once",
     "#include <cstdint>",
     "",
     "namespace font_data {",
     "// One glyph: its code point, bitmap size, offset from the baseline origin, advance in 1/64 pixel, and place in the bitmaps.",
     "struct Glyph { uint32_t cp; int16_t w, h, x0, y0; int32_t adv64; uint32_t off; };",
     f"static const int face_px[{len(FACES)}] = {{{', '.join(str(p) for _, p in FACES)}}};",
     f"static const int face_first[{len(first)}] = {{{', '.join(str(f) for f in first)}}};",
     "static const Glyph glyphs[] = {"]
for i in range(0, len(glyphs), 4):
    L.append("    " + " ".join("{%d, %d, %d, %d, %d, %d, %d}," % g for g in glyphs[i:i + 4]))
L.append("};")
L.append(f"static const uint32_t raw_size = {len(blob)};")
L.append(f"static const uint32_t z_size = {len(z)};")
L.append("static const unsigned char z_data[] = {")
for i in range(0, len(z), 24):
    L.append("    " + ",".join(str(b) for b in z[i:i + 24]) + ",")
L.append("};")
L.append("}")
open(out, "w", newline="\n").write("\n".join(L) + "\n")
print(f"{len(glyphs)} glyphs, {len(blob)} bytes of bitmaps, {len(z)} compressed -> {out}")
