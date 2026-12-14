# TacSole on the "whaleberry" EU 43 sneaker

The tactile sole fitted to your uploaded sneaker (EU 43 = UK 9, so no rescaling).
`obj_2` is the right shoe and `obj_1` is the left; the left parts are mirrored from the right.

## Parts (each one comes as `_right.stl` and `_left.stl`)
| Part | Material | Solid volume | Print orientation |
|---|---|---|---|
| `tacsole_sole` | TPU 95A, black (see Strength) | ~181 g | skin down |
| `tacsole_plate` | TPU 95A | ~98 g solid; print with 3 walls and 15 % infill | flat, skirt up |
| `tacsole_upper` | TPU | ~235 g solid (lattice) | see note |
| `tacsole_insert_front` | PLA/PETG | ~30 g at 15 % infill | top face down |
| `tacsole_insert_rear` | PLA/PETG | ~25 g at 15 % infill | top face down |

- **Sole and plate outline:** a smooth, foot-shaped curve, 304 x 118 mm, fitted to wrap the upper's footprint (`OUTLINE_K = 8` harmonics). The plate's skirt fills the gap up to the upper and has one continuous top edge. The bottom edge of the sole has a 2 mm bevel.
- **Sole:** 412 marker pins, each 2 mm across and 3 mm tall. 5 mm chamber walls with 3 mm inner chamfers at the skin and the roof. 19 support blades, each 4.5 mm thick and pointed at its nearest camera.
- **Plate:** the roof of the sensing chamber, plus a raised skirt that follows the upper's lower edge, rising up to 20 mm along the outside of the midfoot.
- **Upper:** your shoe with the old midsole removed and the old footbed lattice cleared out.

The upper STL is exported cut-face down. That puts its lattice overhangs above the bed, so add tree supports. Alternatively, rotate it back 45 deg toe-down, the way the original file was laid out for printing.

## Stack (from the ground up)
1. sole (tongue on the top rim)
2. plate (groove underneath)
3. upper, sitting on the plate inside the skirt
4. inserts, sitting on the plate inside the upper

The upper and plate were checked for overlap and have 0 mm³ of interference. So do the upper and inserts.

## Sensor
- **Cameras:** two downward 160 deg cameras, at 29 % and 71 % of the length from the toe. The lens front is 15.4 mm above the pin tips.
- **Coverage:** every pin is in view of at least one camera, with nothing blocking it. On a 640 px sensor, 86 % of pins are at least 4 px across and 98 % are at least 3 px (median 6.8 px). `camera_views.png` shows ray-traced views.
- **LEDs:** four 3 mm LEDs around each lens, pointing down through the plate.
- **Cables:** they run in channels under the inserts to a rounded slot in the skirt at the heel. The toe-end camera needs about a 230 mm ribbon cable.

## Strength (run `python3 struct_check.py`)
The weight goes from the foot to the PLA insert, then the roof plate, then the walls and blades, then the skin and the ground.
The check uses Euler buckling of the walls and blades (effective length factor 0.7). It ignores the wall's curvature and the chamfers, so the figures are conservative.

| Heel-region capacity | E = 9.2 MPa | E = 26 MPa | E = 50 MPa |
|---|---|---|---|
| Old design: 2 mm walls, 3.2 mm blades | 0.17 kN | 0.49 kN | 0.94 kN |
| **This design: 5 mm walls, 4.5 mm blades** | 1.34 kN | 3.78 kN | 7.27 kN |

Loads on one foot for an 80 kg person:
- walking (about 1.5 body weight): 1.18 kN
- running (about 2.9 body weight): 2.28 kN

The chamfers cut the free height from 21.8 mm to about 16 mm, which should roughly double these capacities again.

The modulus of printed TPU 95A varies widely between brands, from about 9 MPa to about 67 MPa. Check your filament's datasheet and use one rated at 25 MPa or more. A 9 MPa filament is fine for walking but not for running. To go further:
- raise `wall_t` (buckling capacity scales with the cube of thickness);
- print the sole in a harder TPU, at the cost of a less sensitive skin.

## Assembly
1. Paint the pin tips white, or swap filament for them.
2. Push the lenses and LEDs into the plate. Route the cables along the insert channel paths to the heel slot.
3. Glue the sole tongue and blade tops into the plate's groove and recesses (flexible CA or Shoe Goo). This joint is also the light seal.
4. Glue the upper into the skirt. Its bottom edge sits on the plate, and the skirt overlaps it by about 4 mm all round.
5. Lower `insert_front` into the shoe through the foot opening with its centre channel over the camera modules, then slide it toward the toe until it seats.
6. Drop `insert_rear` in over the heel camera.

The 6.5 mm insert raises the foot by about that much compared with the original footbed. If the fit is tight, reduce `insert_t` and `pocket_d` together, or use a lower-profile camera module.

## Regenerating
```
python3 prep_upper.py obj_2_whaleberryEU4301.stl   # cut the upper, trace the footprint
python3 build_tacsole.py                          # build sole, plate, inserts; export L+R
```
Requires `trimesh`, `manifold3d`, `shapely` and `pymeshfix`. All parameters are at the top of `build_tacsole.py`. `asm.scad` and `asm_x.scad` show the assembled and exploded views in OpenSCAD.

## Licence
The upper is derived from the whaleberry model you supplied. Check that its licence allows modification and redistribution before sharing these files, and credit the original designer.
