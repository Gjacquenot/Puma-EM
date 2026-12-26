lc = 0.0254061405085;
angle = 22.62/180 * Pi;
Ssin = (Sin(angle))^2;
cos = Cos(angle);
length = 0.254;
half_length = length/2.0;
x1 = -4.0 * 0.0254;
x2 = -3.0 * 0.0254;
x3 = -2.0 * 0.0254;
x4 = -1.0 * 0.0254;
x5 = 0.0;

y1 = ( Sqrt(1 - (x1/half_length)^2 * Ssin ) - cos ) / (1 - cos) * 0.0254;
y2 = ( Sqrt(1 - (x2/half_length)^2 * Ssin ) - cos ) / (1 - cos) * 0.0254;
y3 = ( Sqrt(1 - (x3/half_length)^2 * Ssin ) - cos ) / (1 - cos) * 0.0254;
y4 = ( Sqrt(1 - (x4/half_length)^2 * Ssin ) - cos ) / (1 - cos) * 0.0254;
y5 = 1.0 * 0.0254;

Point(1) = {-length/2.0,0.,0,lc/4};
Point(2) = {x1, y1, 0, lc};
Point(3) = {x2, y2, 0, lc};
Point(4) = {x3, y3, 0, lc};
Point(5) = {x4, y4, 0, lc};
Point(6) = {x5, y5, 0, lc};
Point(7) = {length/2.0,0.,0,lc/4};
Point(8) = {-x1, y1, 0, lc};
Point(9) = {-x2, y2, 0, lc};
Point(10) = {-x3, y3, 0, lc};
Point(11) = {-x4, y4, 0, lc};



CatmullRom(1) = {1,2,3,4,5,6};
CatmullRom(2) = {7,8,9,10,11,6};
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{1}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{3}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{6}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{9}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{12}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{15}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{18}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{21}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{2}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{27}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{30}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{33}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{36}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{39}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{42}; }
Extrude {{1.0,0.0,0.0}, {0.0,0.0,0.0}, Pi/4} { Line{45}; }

