"""
build_tacsole.py - fit the two-camera optical tactile sole to a cut shoe upper.

Inputs  (from prep_upper.py):
    upper_cut_right_raw.stl  - the shoe upper, cut flat at z=0 (toe at x~0, heel at x~293)
    footprint.json           - outer footprint F of the upper at the cut
    zlow.npy                 - lowest edge of the upper around its perimeter

Outputs (right + mirrored left):
    tacsole_sole_*.stl         TPU  skin + marker pins + chamber walls + support blades
    tacsole_plate_*.stl        TPU  roof plate + sidewall skirt that the upper glues into
    tacsole_insert_front_*.stl PLA  rigid insole, toe half (slides forward under the toe box)
    tacsole_insert_rear_*.stl  PLA  rigid insole, heel half
    tacsole_upper_*.stl        TPU  the shoe upper, cut and cleaned
Stack (ground up): sole -> plate (tongue in groove) -> upper sits on plate inside skirt.
"""
import json, numpy as np, trimesh, manifold3d as mf
from shapely.geometry import Polygon, Point, LineString
from shapely import contains_xy

# ------------------------------------------------------------------ parameters
skin_t, wall_t, sole_h = 1.2, 5.0, 23.0           # 5 mm walls carry the load (see struct_check.py)
chamfer = 3.0                                     # inner chamfer where the wall meets the skin and the roof
tongue_c = 1.0                                    # tongue centre from the outer edge (stays under the skirt)
pin_d, pin_h, pin_pitch, pin_margin = 2.0, 3.0, 7.0, 3.0
cam_f      = [0.29, 0.71]             # camera positions, fraction of length from the toe
lens_d, mod_w, mod_depth, lens_len, fpc_w = 8.2, 8.7, 4.0, 5.0, 14.0
half_fov   = 80.0
led_d, led_r, led_n = 3.1, 10.0, 4
col_w, col_len, col_inset, col_key = 4.5, 14.0, 11, 0.8
side_col_f = [0.11, 0.20, 0.38, 0.46, 0.54, 0.62, 0.80, 0.89]
mid_col_f  = [0.06, 0.50, 0.94]
plate_t, tongue_w, tongue_h, groove_clr = 1.6, 0.8, 1.5, 0.2
skirt_gap, skirt_t, skirt_over, skirt_max = 0.43, 2.0, 4.0, 24.0
insert_t, pocket_d, chan_d, insert_split = 6.5, 4.6, 1.4, 0.50
vent_d = 1.0
SEG = 24

def largest(g): return max((g.geoms if hasattr(g, 'geoms') else [g]), key=lambda x: x.area)
def smooth(p, r=4): return largest(largest(p.buffer(r, join_style=1).buffer(-r, join_style=1)).buffer(-r, join_style=1).buffer(r, join_style=1))

def cs(poly):
    polys = poly.geoms if hasattr(poly, 'geoms') else [poly]
    loops = []
    for p in polys:
        loops.append(np.array(p.exterior.coords)[:-1])
        loops += [np.array(i.coords)[:-1] for i in p.interiors]
    return mf.CrossSection(loops, mf.FillRule.EvenOdd)
def ext(poly, h, z0=0.0): return mf.Manifold.extrude(cs(poly), h).translate([0, 0, z0])
def cyl(x, y, z0, h, d, n=SEG): return mf.Manifold.cylinder(h, d/2, d/2, n).translate([x, y, z0])
def union(ms): return mf.Manifold.batch_boolean(ms, mf.OpType.Add) if ms else mf.Manifold()
def tomesh(m):
    k = m.to_mesh(); return trimesh.Trimesh(k.vert_properties[:, :3], k.tri_verts)

# ------------------------------------------------------------------ outlines
d   = json.load(open('footprint.json'))
F   = largest(largest(Polygon(d['F']).buffer(10, join_style=1).buffer(-10, join_style=1)).buffer(-3, join_style=1).buffer(3, join_style=1))   # upper footprint, notches filled
# ---- smooth foot-shaped outline: a low-order curve that wraps the upper's footprint
#      (radial function in footprint-normalised polar coords, kept to OUTLINE_K harmonics)
OUTLINE_K, NPHI = 8, 720
_fx0, _fy0, _fx1, _fy1 = F.bounds
pc = np.array(F.centroid.coords[0]); pa, pb = (_fx1 - _fx0)/2, (_fy1 - _fy0)/2
phi = np.linspace(0, 2*np.pi, NPHI, endpoint=False)
def rho_of(poly):
    r = np.zeros(NPHI)
    for i, p in enumerate(phi):
        dv = np.array([pa*np.cos(p), pb*np.sin(p)]); X = LineString([pc, pc + 3*dv]).intersection(poly.exterior)
        r[i] = max(np.linalg.norm((np.array(g.coords[0]) - pc)/[pa, pb]) for g in (X.geoms if hasattr(X, 'geoms') else [X]))
    return r
def lowpass(r, K):
    h = np.fft.rfft(r); h[K+1:] = 0; return np.fft.irfft(h, n=len(r))
def from_rho(r): return pc + np.c_[r*pa*np.cos(phi), r*pb*np.sin(phi)]
_t = rho_of(largest(F.buffer(skirt_gap + skirt_t)))
_r = _t.copy()
for _ in range(300): _r = np.maximum(_t, lowpass(_r, OUTLINE_K))
rhoS = lowpass(_r, OUTLINE_K); rhoS += max(0, (_t - rhoS).max()) + 0.002
S   = Polygon(from_rho(rhoS)).buffer(0)                # sole / plate outline
Sin = largest(S.buffer(-wall_t))                      # chamber inside
cav = largest(Polygon(d['cavity']).buffer(0))           # cleared inside of the upper walls
x0, y0, x1, y1 = S.bounds; L = x1 - x0
def cl(x):                                            # centreline y at x
    seg = LineString([(x, y0 - 5), (x, y1 + 5)]).intersection(Sin)
    if seg.is_empty: return (y0 + y1)/2
    b = seg.bounds; return (b[1] + b[3])/2
def inside(p, m): return Sin.buffer(-m).contains(Point(p))
print('sole outline %.1f x %.1f mm' % (L, y1 - y0))

# ------------------------------------------------------------------ cameras, blades
cams = [np.array([x0 + f*L, cl(x0 + f*L)]) for f in cam_f]
lens_z = sole_h + plate_t - lens_len
lens_h = lens_z - skin_t - pin_h
print('lens front %.1f mm above pin tips' % lens_h)
def nearest(p): return min(cams, key=lambda c: np.linalg.norm(p - c))

centres = []
for f in side_col_f:
    x = x0 + f*L
    seg = LineString([(x, y0 - 5), (x, y1 + 5)]).intersection(Sin.buffer(-col_inset))
    if not seg.is_empty:
        b = seg.bounds; centres += [np.array([x, b[1]]), np.array([x, b[3]])]
centres += [np.array([x0 + f*L, cl(x0 + f*L)]) for f in mid_col_f]
blades = []
for p in centres:
    c = nearest(p); u = (p - c)/max(1e-6, np.linalg.norm(p - c))
    a, b = p - u*col_len/2, p + u*col_len/2
    if inside(a, col_w/2 + 1) and inside(b, col_w/2 + 1) and np.linalg.norm(p - c) > 18:
        blades.append((a, b))
print('support blades:', len(blades))

# ------------------------------------------------------------------ pins
def segdist(P, a, b):
    ab = b - a; t = np.clip(((P - a) @ ab)/(ab @ ab), 0, 1)
    return np.linalg.norm(P - (a + t[..., None]*ab), axis=-1)
pm = pin_margin + pin_d/2
grid = []
for j in range(int(L/(pin_pitch*0.866)) + 2):
    x = x0 + wall_t + pm + j*pin_pitch*0.866
    for i in range(-20, 21):
        p = np.array([x, cl(x) + i*pin_pitch + (j % 2)*pin_pitch/2])
        if inside(p, pm): grid.append(p)
grid = np.array(grid)
near_blade = np.zeros(len(grid), bool)
for a, b in blades: near_blade |= segdist(grid, a, b) < col_w/2 + pin_d/2 + 1.2
s = np.linspace(0, 1, 60)
def seen(c, p):
    if np.degrees(np.arctan2(np.linalg.norm(p - c), lens_h)) >= half_fov: return False
    P = c + (p - c)*s[:, None]
    return all(segdist(P, a, b).min() > col_w/2 + 0.5 for a, b in blades)
vis = np.array([any(seen(c, p) for c in cams) for p in grid])
pins = grid[~near_blade & vis]
print('marker pins: %d (grid %d, %d dropped by blades, %d out of view)' % (len(pins), len(grid), near_blade.sum(), (~vis & ~near_blade).sum()))

# ------------------------------------------------------------------ part 1: sole
def blade2d(a, b, grow=0):
    r = col_w/2 + grow
    return mf.CrossSection.batch_hull([mf.CrossSection.circle(r, 16).translate(a), mf.CrossSection.circle(r, 16).translate(b)])
ring = lambda o1, o2: largest(S.buffer(-o1)).difference(largest(S.buffer(-o2)))
sole = ext(S, sole_h) - ext(Sin, sole_h, skin_t)
# 45-degree chamfers on the inside of the wall, at the skin and under the roof (shorter free height = stiffer)
steps = 6
ch = []
for k in range(steps):
    w = wall_t + chamfer * (1 - (k + 0.5) / steps)     # stepped approximation of the chamfer
    rg = S.difference(largest(S.buffer(-w)))
    dz = chamfer / steps
    ch.append(ext(rg, dz + 0.01, skin_t + k * dz - 0.005))                 # bottom chamfer
    ch.append(ext(rg, dz + 0.01, sole_h - (k + 1) * dz - 0.005))           # top chamfer
sole = union([sole] + ch)
# 2 mm bevel on the outer bottom edge (stepped in 0.25 mm layers = invisible once printed)
bevel = 2.0; nb_ = 8
sole = sole - union([ext(S.difference(largest(S.buffer(-(bevel - k*bevel/nb_)))), bevel/nb_ + 0.01, k*bevel/nb_ - 0.01 - (1 if k == 0 else 0) + (0 if k else 0))
                     if k else ext(S.difference(largest(S.buffer(-bevel))), bevel/nb_ + 1.01, -1) for k in range(nb_)])
sole = union([sole, ext(ring(tongue_c - tongue_w/2, tongue_c + tongue_w/2), tongue_h + 0.01, sole_h - 0.01)]
             + [mf.Manifold.extrude(blade2d(a, b), sole_h - skin_t + col_key + 0.01).translate([0, 0, skin_t - 0.01]) for a, b in blades]
             + [cyl(p[0], p[1], skin_t - 0.01, pin_h + 0.01, pin_d, 12) for p in pins])

# ------------------------------------------------------------------ part 2: plate + skirt
zl = np.load('zlow.npy')                              # x, y, lowest upper edge above the cut
zxy, zz = zl[:, :2], np.nan_to_num(zl[:, 2], nan=0.0)
n = len(zz); k = 3                                    # smooth: rolling max then mean
zmax = np.array([zz[[(i + j) % n for j in range(-k, k + 1)]].max() for i in range(n)])
zsm = np.array([zmax[[(i + j) % n for j in range(-5, 6)]].mean() for i in range(n)])
# skirt height as a smooth function of the outline angle
_zphi = np.arctan2((zxy[:, 1] - pc[1])/pb, (zxy[:, 0] - pc[0])/pa) % (2*np.pi)
_hraw = np.array([zz[np.argmin(np.abs(((_zphi - p + np.pi) % (2*np.pi)) - np.pi))] for p in phi])
_hraw = np.array([_hraw[[(i + j) % NPHI for j in range(-12, 13)]].max() for i in range(NPHI)])   # cover nearby peaks
_ht = np.clip(_hraw + skirt_over, skirt_over, skirt_max)
hphi = lowpass(_ht, 14); hphi += max(0, (_ht - hphi).max())
hphi = np.clip(hphi, skirt_over, skirt_max + 2)
def skirt_h(x, y):
    p = np.arctan2((y - pc[1])/pb, (x - pc[0])/pa) % (2*np.pi)
    return np.interp(p, np.r_[phi, 2*np.pi], np.r_[hphi, hphi[0]])
# skirt = one closed ring polyhedron: outer face on the smooth outline, inner face around the upper
rho_in = rho_of(largest(F.buffer(skirt_gap + 0.5)))     # extra clearance: polar sampling cuts corners
rho_out = rhoS - 0.05/np.hypot(pa*np.cos(phi), pb*np.sin(phi)) * 1.0      # 0.05 mm inside the plate edge
P_in, P_out = from_rho(rho_in), from_rho(rho_out)
zb = plate_t/2; zt = plate_t + hphi
V = np.vstack([np.c_[P_in, np.full(NPHI, zb)], np.c_[P_out, np.full(NPHI, zb)],
               np.c_[P_in, zt], np.c_[P_out, zt]])
IB, OB, IT, OT = 0, NPHI, 2*NPHI, 3*NPHI
Fc = []
for i in range(NPHI):
    j = (i + 1) % NPHI
    for q in [(OB+i, OB+j, OT+j, OT+i), (IB+j, IB+i, IT+i, IT+j), (OT+i, OT+j, IT+j, IT+i), (OB+j, OB+i, IB+i, IB+j)]:
        Fc += [(q[0], q[1], q[2]), (q[0], q[2], q[3])]
skirt = mf.Manifold(mf.Mesh(vert_properties=V.astype(np.float32), tri_verts=np.array(Fc, np.uint32)))
assert not skirt.is_empty(), 'skirt polyhedron invalid'
# cells for trimming the upper (heights follow the smooth skirt top)
from shapely.ops import voronoi_diagram
from shapely.geometry import MultiPoint
Fe = F.exterior; per = np.arange(0, Fe.length, 2.0)
samp = np.array([[Fe.interpolate(t).x, Fe.interpolate(t).y] for t in per])
cells = voronoi_diagram(MultiPoint([tuple(p) for p in samp]), envelope=S.buffer(20))
band_t = 3.0
plate = union([ext(S, plate_t), ext(S.difference(largest(S.buffer(-1.85))), band_t), skirt])
groove = largest(S.buffer(-(tongue_c - tongue_w/2) + groove_clr)).difference(largest(S.buffer(-(tongue_c + tongue_w/2) - groove_clr)))
cuts = [ext(groove, tongue_h + 0.3 + 1, -1)]
cuts += [mf.Manifold.extrude(blade2d(a, b, 0.2), col_key + 1.2).translate([0, 0, -1]) for a, b in blades]
for c in cams:
    cuts.append(cyl(c[0], c[1], -1, plate_t + 2, lens_d))
    for kk in range(led_n):
        t = np.radians(45 + kk*360/led_n); cuts.append(cyl(c[0] + led_r*np.cos(t), c[1] + led_r*np.sin(t), -1, plate_t + 2, led_d, 16))
if vent_d > 0:
    vx = x0 + 0.5*L; cuts.append(cyl(vx, cl(vx) + 14, -1, plate_t + 2, vent_d, 12))
heel_y = cl(x1 - 20)
# cable exit: a neat rounded slot through the heel skirt only
_sw, _sh = fpc_w + 1.5, insert_t + 1.0
_slot = mf.CrossSection.square([_sw, _sh]).translate([-_sw/2, 0]).offset(-2.0, mf.JoinType.Round).offset(2.0, mf.JoinType.Round)
_slot = mf.Manifold.extrude(_slot, 40).rotate([90, 0, 90]).translate([x1 - 30, heel_y, plate_t])
cuts.append(_slot)
plate = (plate - union(cuts)).simplify(0.005)

# ------------------------------------------------------------------ part 3/4: rigid insert
pk = 2*(led_r + led_d/2 + 1.5)
blank = largest(largest(cav.buffer(-0.6)).buffer(-5, join_style=1).buffer(5, join_style=1))   # smoothed, stays inside the cavity
xs = x0 + insert_split*L
camT, camH = cams[0], cams[1]                         # toe camera, heel camera
def chan(path, w):
    return union([mf.Manifold.extrude(mf.CrossSection.batch_hull([mf.CrossSection.square([w, w], True).translate(path[i]),
                                                                  mf.CrossSection.square([w, w], True).translate(path[i + 1])]), chan_d + 1).translate([0, 0, -1])
                  for i in range(len(path) - 1)])
def pocket(c): return ext(Point(c).buffer(pk/2, join_style=1, cap_style=3).buffer(-2).buffer(2), pocket_d + 1, -1)
yo = pk/2 + fpc_w/2 + 2
rear_path = [(xs - 10, camH[1]), (camH[0] - pk/2 - 14, camH[1]), (camH[0] - pk/2 - 4, camH[1] + yo),
             (camH[0] + pk/2 + 4, camH[1] + yo), (camH[0] + pk/2 + 16, heel_y), (x1 + 10, heel_y)]
blank3 = ext(blank, insert_t)
rear = (blank3 ^ mf.Manifold.cube([L, 300, 30]).translate([xs + 0.3, -150, -5])) - pocket(camH) \
       - chan(rear_path, fpc_w + 1) - chan([tuple(camH), (x1 + 10, heel_y)], fpc_w + 1)
slide = ext(Polygon([(camT[0] - pk/2, camT[1] - pk/2), (xs + 5, camT[1] - pk/2), (xs + 5, camT[1] + pk/2), (camT[0] - pk/2, camT[1] + pk/2)]).buffer(2).buffer(-2), pocket_d + 1, -1)
front = (blank3 ^ mf.Manifold.cube([L, 300, 30]).translate([x0 - L + xs - x0 - 0.3, -150, -5])) - pocket(camT) - slide

# ------------------------------------------------------------------ export
upper = trimesh.load('upper_cut_right_raw.stl')
# trim the upper so it clears the skirt: remove anything outside F+0.2 up to each cell's skirt height
U = mf.Manifold(mf.Mesh(vert_properties=np.asarray(upper.vertices, np.float32), tri_verts=np.asarray(upper.faces, np.uint32)))
outer_ring = S.buffer(15).difference(F.buffer(0.2))
trim = []
for cell in cells.geoms:
    piece = cell.intersection(outer_ring)
    if piece.is_empty: continue
    for g in (piece.geoms if hasattr(piece, 'geoms') else [piece]):
        if g.geom_type == 'Polygon' and g.area > 0.01:
            h = max(skirt_h(*v) for v in g.segmentize(1.0).exterior.coords)      # highest skirt point over this cell
            trim.append(ext(g, h + 1, -1))
U = U - union(trim)
P = plate.translate([0, 0, -plate_t])                 # plate in the upper's frame
clash_plate = (U ^ P).volume(); clash_ins = (U ^ (blank3 - mf.Manifold())).volume()
print('interference: upper/plate %.2f mm^3, upper/insert %.2f mm^3' % (clash_plate, clash_ins))
upper = tomesh(U)
import pymeshfix
def fixmesh(T):
    if T.is_watertight: return T
    v, f = pymeshfix.clean_from_arrays(np.ascontiguousarray(T.vertices, float), np.ascontiguousarray(T.faces, np.int32), remove_smallest_components=False)
    return trimesh.Trimesh(v, f)
parts = {'sole': fixmesh(tomesh(sole)), 'plate': fixmesh(tomesh(plate)),
         'insert_front': tomesh(front), 'insert_rear': tomesh(rear), 'upper': upper}
flip = {'insert_front', 'insert_rear'}                # print top-face down
for name, m in parts.items():
    for side in ('right', 'left'):
        mm = m.copy()
        if side == 'left': mm.apply_transform(np.diag([1, -1, 1, 1]))
        if name in flip: mm.apply_transform(np.diag([1, 1, -1, 1])); mm.apply_translation([0, 0, insert_t])
        mm.export(f'out/tacsole_{name}_{side}.stl')
    print('%-13s watertight %s  %.0f g (solid)  %s' % (name, m.is_watertight, abs(m.volume)/1000*(1.24 if 'insert' in name else 1.21), m.extents.round(1)))
json.dump({'cams': [c.tolist() for c in cams], 'blades': [[a.tolist(), b.tolist()] for a, b in blades], 'pins': pins.tolist(),
           'sole_h': sole_h, 'plate_t': plate_t, 'lens_z': lens_z, 'insert_t': insert_t}, open('out/layout.json', 'w'))
