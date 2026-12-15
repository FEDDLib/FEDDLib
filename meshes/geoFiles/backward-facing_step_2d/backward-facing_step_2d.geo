// Mesh resolution
h = 0.2;

//                      length 6
//             _________________________
// height 1   |                         |
//            |____                     |    height 2
// height 1        |                    |
//                 |____________________|
//                         length 5

// Start at top left, go counter-clockwise
Point(1) = {-1.0, 1.0, 0.0, h};
Point(2) = {-1.0, 0.0, 0.0, h};
Point(3) = {0.0, 0.0, 0.0, h/2.5};
Point(4) = {0.0, -1.0, 0.0, h/1.5};
Point(5) = {5.0, -1.0, 0.0, h};
Point(6) = {5.0, 1.0, 0.0, h};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 5};
Line(5) = {5, 6};
Line(6) = {6, 1};

Curve Loop(1) = {1, 2, 3, 4, 5, 6};
Plane Surface(1) = {1};
Physical Surface("surface", 4) = {1};

//
//                    (6) wall
//              _________________________
// (1) inlet   |                         |
//             |____                     |    outlet (5)
//               /  |                    |
//              /  /|____________________|
//             /  /         wall
//      (2,3)  wall         (4)
//
Physical Curve("wall", 1) = {2,3,4,6};
Physical Curve("inlet", 2) = {1};
Physical Curve("outlet", 3) = {5};

Mesh 2;  // 2D mesh
Mesh.Format = 10;  // INRIA MESH
Mesh.SaveAll = 0;  // Save only elements that belong to a physical group
Mesh.SaveElementTagType = 2;  // Write physical group ID to the respective element tag
Save "backward-facing_step_2d.mesh";
