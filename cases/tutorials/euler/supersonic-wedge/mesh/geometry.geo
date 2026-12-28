// A unit-height channel whose floor turns up by 15 degrees at x = 0.25.
size = 0.04;
corner = 0.25;
length = 1.0;
rise = (length - corner) * Tan(15 * Pi / 180);

Point(1) = {0, 0, 0, size};
Point(2) = {corner, 0, 0, size};
Point(3) = {length, rise, 0, size};
Point(4) = {length, 1, 0, size};
Point(5) = {0, 1, 0, size};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 5};
Line(5) = {5, 1};

Curve Loop(1) = {1, 2, 3, 4, 5};
Plane Surface(1) = {1};

Physical Surface("fluid") = {1};
Physical Curve("wall") = {1, 2, 4};
Physical Curve("outlet") = {3};
Physical Curve("inlet") = {5};
