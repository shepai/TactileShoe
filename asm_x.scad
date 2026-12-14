g = 40;  // explode gap
sole_h = 23; plate_t = 1.6; it = 6.5;
color("#1e1e1e") import("tacsole_sole_right.stl");
color("#e8e8e8") translate([0,0,sole_h+g]) import("tacsole_plate_right.stl");
color("tan") translate([0,0,sole_h+plate_t+2*g]) translate([0,0,it]) mirror([0,0,1]) { import("tacsole_insert_front_right.stl"); import("tacsole_insert_rear_right.stl"); }
color("#3a8fd8") translate([0,0,sole_h+plate_t+3*g]) import("tacsole_upper_right.stl");
