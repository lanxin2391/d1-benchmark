"""The legibility audit, measured on the saved files (the ground truth)."""
import pathlib
import re

from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parents[1]
PAGE_CM = 16.4
FIG = ROOT / "figures" / "post_defence"

SRC = (ROOT / "scripts/make_post_defence_figures.py").read_text(
    encoding="utf-8")
MECH = (ROOT / "scripts/make_mechanism_figure.py").read_text(encoding="utf-8")

# the minimum font used in each figure, from the source
mins = {}
for part in re.split(r'(?=\ndef )', SRC):
    m = re.match(r'\s*def (fig\d+)\(\)', part)
    if not m:
        continue
    sizes = [float(x) for x in re.findall(r'fontsize=([\d.]+)', part)]
    sizes += [13.0, 11.0, 10.0]
    mins[m.group(1)] = min(sizes)
mm = re.search(r'figsize=\(([\d.]+),\s*([\d.]+)\)', MECH)
sizes = [float(x) for x in re.findall(r'fontsize=([\d.]+)', MECH)] + \
    [13.0, 11.0, 10.0]
mins['fig27'] = min(sizes)

rows = []
for png in sorted(FIG.glob("*.png")):
    key = png.stem.split('_')[0]
    if key not in mins:
        continue
    w_cm = Image.open(png).size[0] / 200 * 2.54
    scale = PAGE_CM / w_cm
    eff = mins[key] * scale
    rows.append((key, w_cm, scale, mins[key], eff))

print(f"{'figure':8s} {'saved cm':>9s} {'scale':>7s} {'min pt':>7s} "
      f"{'at 16.4 cm':>11s}  verdict")
for key, w_cm, scale, mn, eff in sorted(rows, key=lambda r: r[4]):
    verdict = 'OK' if eff >= 8.0 else ('marginal' if eff >= 7.0 else 'TOO SMALL')
    print(f"{key:8s} {w_cm:9.2f} {scale:7.2f} {mn:7.1f} {eff:11.2f}  "
          f"{verdict}")
bad = [r for r in rows if r[4] < 7.0]
print()
print('the figures whose text is too small:', [r[0] for r in bad] or 'none')
