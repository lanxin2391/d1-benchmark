"""The legibility audit: the smallest text in every figure, at the width the
figure will have on the page (16.4 cm, the report's text width)."""
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = (ROOT / 'scripts/make_post_defence_figures.py').read_text(
    encoding='utf-8')
PAGE_CM = 16.4

funcs = re.split(r'\ndef ', SRC)
rows = []
for f in funcs[1:]:
    name = f.split('(')[0]
    if not name.startswith('fig'):
        continue
    m = re.search(r'figsize=\(([\d.]+),\s*([\d.]+)\)', f)
    if not m:
        continue
    w_in, h_in = float(m.group(1)), float(m.group(2))
    w_cm = w_in * 2.54
    scale = PAGE_CM / w_cm
    # the font sizes used in the figure
    sizes = [float(x) for x in re.findall(r'fontsize=([\d.]+)', f)]
    if not sizes:
        continue
    # the default sizes the rcParams set (13 axes, 11 ticks, 10 caption)
    sizes += [13.0, 11.0, 10.0]
    eff = [s * scale for s in sizes]
    rows.append((name, w_in, h_in, scale, min(sizes), min(eff)))

MECH = (ROOT / 'scripts/make_mechanism_figure.py').read_text(
        encoding='utf-8')
mm = re.search(r'figsize=\(([\d.]+),\s*([\d.]+)\)', MECH)
if mm:
    w_in = float(mm.group(1))
    scale = PAGE_CM / (w_in * 2.54)
    sizes = [float(x) for x in re.findall(r'fontsize=([\d.]+)', MECH)]
    sizes += [13.0, 11.0, 10.0]
    rows.append(('fig27', w_in, w_in, scale, min(sizes),
                 min(sizes) * scale))

print(f"{'figure':8s} {'width':>7s} {'scale':>7s} {'min pt':>7s} "
      f"{'at 16.4 cm':>11s}  verdict")
for name, w_in, h_in, scale, mn, eff in sorted(rows, key=lambda r: r[5]):
    verdict = 'OK' if eff >= 8.0 else ('marginal' if eff >= 7.0 else 'TOO SMALL')
    print(f"{name:8s} {w_in:6.1f}\" {scale:7.2f} {mn:7.1f} {eff:11.2f}  "
          f"{verdict}")
print()
print(f"the page text width: {PAGE_CM} cm")
