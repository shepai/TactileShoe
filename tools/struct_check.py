"""Rough buckling / compression check for the TacSole chamber supports.
Euler buckling of the perimeter wall (per unit length, as a column of thickness t) and of each blade,
effective length factor K=0.7 (top glued to plate+rigid insert, bottom on a 1.2 mm skin).
Curvature of the wall would add strength - ignored, so the wall numbers are conservative."""
import numpy as np, json, sys
from shapely.geometry import Polygon, box
src=open('build_tacsole.py').read()
exec(src.split('# ------------------------------------------------------------------ pins')[0])
h = sole_h - skin_t                     # free height of wall / blade
K = 0.7
def wall_cap(E, t, region):
    inner = largest(S.buffer(-t)); wall = S.difference(inner).intersection(region)
    Lw = wall.area / t                  # wall length in this region
    sig = np.pi**2 * E * t**2 / (12 * (K*h)**2)
    return sig * wall.area, Lw
def blade_cap(E, w, l, region):
    n = sum(1 for a, b in blades if region.contains(Polygon([a, b, (a+b)/2+0.01]).centroid))
    I = l * w**3 / 12
    return n * np.pi**2 * E * I / (K*h)**2, n
W80 = 80*9.81; W100 = 100*9.81
loads = {'walking 1.5 BW, 80 kg': 1.5*W80, 'walking 1.5 BW, 100 kg': 1.5*W100, 'running 2.9 BW, 80 kg': 2.9*W80}
heel = box(x0 + 0.62*L, -500, x1 + 10, 500)      # heel strike: load on the rear ~38 %
fore = box(x0 - 10, -500, x0 + 0.45*L, 500)      # push-off: load on the front ~45 %
for E in (9.2, 26, 50):
    print(f'\n=== E = {E} MPa ===')
    for t, bw in [(wall_t, col_w), (3.0, col_w), (4.0, 4.0), (5.0, 4.5)]:
        for nm, R in [('heel', heel), ('forefoot', fore)]:
            Pw, Lw = wall_cap(E, t, R); Pb, nb = blade_cap(E, bw, col_len, R)
            print(f'  wall {t:.1f} mm, blades {bw:.1f} mm | {nm:8s}: walls {Pw/1000:5.2f} kN ({Lw:.0f} mm) + {nb} blades {Pb/1000:4.2f} kN = {(Pw+Pb)/1000:5.2f} kN')
print('\nloads on one foot:', {k: f'{v/1000:.2f} kN' for k, v in loads.items()})
