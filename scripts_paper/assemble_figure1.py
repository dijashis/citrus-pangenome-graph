"""Figure 1 of the paper: panel a (the six genomes) above panel b (the workflow).
Both panels are taken as they are; nothing inside them is redrawn or relabelled.
The white border of each is cropped, panel a is scaled to a fraction of panel b's
width and centred, and bold lower-case letters are drawn at the left of each panel.
Usage: python3 assemble_figure1.py --a figures/figure_fruit.png \\
         --b figures/figure_workflow.png --out figures/figure1.png [--a-width 0.60] [--dpi 600]
"""
import argparse
import os

import matplotlib
import numpy as np
from PIL import Image, ImageDraw, ImageFont

p = argparse.ArgumentParser()
p.add_argument("--a", required=True, help="panel a: the six genomes (figure_fruit.png)")
p.add_argument("--b", required=True, help="panel b: the workflow (figure_workflow.png)")
p.add_argument("--out", required=True)
p.add_argument("--a-width", type=float, default=0.60,
               help="width of panel a as a fraction of panel b's width")
p.add_argument("--dpi", type=int, default=600, help="dpi written in the PNG header")
args = p.parse_args()


def trim(im, thr=250):
    """Crop the white border down to the drawn content."""
    arr = np.asarray(im)
    mask = (arr < thr).any(axis=2)
    rows = np.where(mask.any(axis=1))[0]
    cols = np.where(mask.any(axis=0))[0]
    return im.crop((cols[0], rows[0], cols[-1] + 1, rows[-1] + 1))


pa = trim(Image.open(args.a).convert("RGB"))
pb = trim(Image.open(args.b).convert("RGB"))

W = pb.width
margin = int(0.015 * W)
a_w = int(args.a_width * W)
a_h = round(pa.height * a_w / pa.width)
pa = pa.resize((a_w, a_h), Image.LANCZOS)

letter_px = int(0.030 * W)
font = ImageFont.truetype(
    os.path.join(os.path.dirname(matplotlib.__file__), "mpl-data", "fonts", "ttf",
                 "DejaVuSans-Bold.ttf"), letter_px)
band = int(letter_px * 1.35)   # room above each panel for its letter
gap = int(0.040 * W)           # vertical space between the two panels

y_a = margin
y_b = y_a + band + a_h + gap
out = Image.new("RGB", (W + 2 * margin, y_b + band + pb.height + margin), "white")
out.paste(pa, ((W + 2 * margin - a_w) // 2, y_a + band))
out.paste(pb, (margin, y_b + band))
d = ImageDraw.Draw(out)
d.text((margin, y_a), "a", font=font, fill="black")
d.text((margin, y_b), "b", font=font, fill="black")
out.save(args.out, dpi=(args.dpi, args.dpi))
print(f"{args.out}: {out.width} x {out.height} px "
      f"({out.width / args.dpi * 2.54:.1f} x {out.height / args.dpi * 2.54:.1f} cm at {args.dpi} dpi)")
