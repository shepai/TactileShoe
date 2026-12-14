"""prep_upper.py - cut a shoe upper off its original midsole and trace its footprint.

Usage: python3 prep_upper.py [shoe.stl]   (default: obj_2_whaleberryEU4301.stl = right shoe)
  1. lays the shoe flat (the file is stored toe-down at 45 deg for printing)
  2. makes every body watertight and unions them
  3. cuts at Z_CUT (just above the old footbed), clears the old footbed lattice
     and trims the old midsole flare
  4. traces the footprint and the height of the upper's lower edge all round
Outputs: upper_cut_right_raw.stl (z=0 at the cut), footprint.json, zlow.npy"""
import sys
import trimesh, numpy as np, pymeshfix, manifold3d as mf, json, time
from shapely.geometry import Polygon, MultiPolygon
from shapely.ops import unary_union
Z_CUT  = 31.0   # just above the old footbed
Z_REF  = 40.0   # height where the upper is a clean ring: footprint taken here
TRIM   = 1.0    # keep this much outside the ring footprint below Z_REF

t0=time.time()
SRC = sys.argv[1] if len(sys.argv) > 1 else 'obj_2_whaleberryEU4301.stl'
ROT_Y = 45.0                      # lays this model flat; use a search over rotations for other files
m=trimesh.load(SRC)
m.apply_transform(trimesh.transformations.rotation_matrix(np.radians(ROT_Y),[0,1,0])); m.apply_translation(-m.bounds[0])
mans=[]
for p in m.split(only_watertight=False):
    if not p.is_watertight:
        q=p.copy(); trimesh.repair.fill_holes(q)
        if not q.is_watertight:
            v,f=pymeshfix.clean_from_arrays(np.ascontiguousarray(q.vertices,float),np.ascontiguousarray(q.faces,np.int32),remove_smallest_components=False)
            q=trimesh.Trimesh(v,f)
        p=q
    if p.volume<0: p.invert()
    mm=mf.Manifold(mf.Mesh(vert_properties=np.asarray(p.vertices,np.float32),tri_verts=np.asarray(p.faces,np.uint32)))
    if mm.is_empty(): print('  skipped a body (not manifold)'); continue
    mans.append(mm)
up=mf.Manifold.batch_boolean(mans, mf.OpType.Add)
print('union', len(mans),'bodies', round(time.time()-t0,1),'s')

def section_poly(man, z):
    cs=man.slice(z)                       # CrossSection
    polys=[Polygon(p) for p in cs.to_polygons() if len(p)>2]
    # even-odd -> build filled region with holes
    polys=sorted(polys,key=lambda p:-abs(p.area))
    return unary_union([p.buffer(0) for p in polys])

# footprint: stack slices through the clean ring, close the lattice gaps, fill the inside
G=unary_union([section_poly(up, z) for z in (36,38,40,42,44)])
G=G.buffer(4, join_style=1).buffer(-4, join_style=1)
gs=G.geoms if isinstance(G,MultiPolygon) else [G]
outer=max(gs, key=lambda g:g.area)
def largest(g): return max((g.geoms if hasattr(g,'geoms') else [g]), key=lambda x:x.area)
F=largest(Polygon(outer.exterior).buffer(1.0).buffer(-1.0))
cav=largest(F.buffer(-4.0))                                      # inside of the walls
print('footprint %.1f x %.1f mm, area %.0f; cavity area %.0f'%(F.bounds[2]-F.bounds[0],F.bounds[3]-F.bounds[1],F.area, cav.area))

def prism(poly, z0, z1):
    cs=mf.CrossSection([np.array(poly.exterior.coords)[:-1]]+[np.array(i.coords)[:-1] for i in poly.interiors], mf.FillRule.EvenOdd)
    return mf.Manifold.extrude(cs, z1-z0).translate([0,0,z0])

big=1000
# 1) cut off everything below the cut
up=up.trim_by_plane([0,0,1], Z_CUT)
# 2) clear the old footbed inside the cavity
if cav is not None:
    up=up - prism(cav.buffer(-0.3), Z_CUT-1, Z_REF)
# 3) trim old midsole flare outside the ring footprint below Z_REF
box=mf.Manifold.cube([big,big,Z_REF-Z_CUT+1]).translate([-big/2+150,-big/2+64,Z_CUT-1])
up=up - (box - prism(F.buffer(TRIM), Z_CUT-2, Z_REF+1))
up=up.translate([0,0,-Z_CUT])
mesh=up.to_mesh(); T=trimesh.Trimesh(mesh.vert_properties[:,:3], mesh.tri_verts)
print('upper: watertight', T.is_watertight, 'faces', len(T.faces), 'vol cm3 %.0f'%(T.volume/1000), 'bounds', T.bounds.round(1).tolist())
T.export('upper_cut_right_raw.stl')
# footprint actually present at the cut (after trimming)
Fc=section_poly(up, 0.6)
Fc_outer=max((g for g in (Fc.geoms if isinstance(Fc,MultiPolygon) else [Fc])), key=lambda g:g.area)
json.dump({'F':list(map(list,np.array(F.exterior.coords))), 'cavity':list(map(list,np.array(cav.exterior.coords))),
           'F_cut':list(map(list,np.array(Polygon(Fc_outer.exterior).exterior.coords)))}, open('footprint.json','w'))
print('done', round(time.time()-t0,1),'s')

# height of the upper's lower edge around the footprint (drives the skirt height)
from shapely.geometry import Point
from shapely import contains_xy
Fs=largest(F.buffer(3).buffer(-3)); band=Fs.buffer(1.5).difference(Fs.buffer(-7))
V=T.vertices; B=V[contains_xy(band, V[:,0], V[:,1])][::2]
e=Fs.exterior; L=e.length; s_=np.array([e.project(Point(p[0],p[1])) for p in B])
nb=144; bins=np.linspace(0,L,nb+1); zl=np.full(nb,np.nan)
for i in range(nb):
    k=(s_>=bins[i])&(s_<bins[i+1])
    if k.any(): zl[i]=np.percentile(B[k,2],2)
xy=np.array([[e.interpolate((bins[i]+bins[i+1])/2).x, e.interpolate((bins[i]+bins[i+1])/2).y] for i in range(nb)])
np.save('zlow.npy', np.c_[xy, zl]); print('upper lower edge: %.1f to %.1f mm above the cut'%(np.nanmin(zl),np.nanmax(zl)))
