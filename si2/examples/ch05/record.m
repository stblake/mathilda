# Section 5.6: the curve record of the folium x^3 + y^3 = 3 x y.
LoadModule["trager/Trager.m"]
f = x^3 + y^3 - 3 x y;
B = Trager`Private`generalCurve[f, y, x, 1];
B["W"]
B["tensor"][[3, 3]]
{B["E"], B["Md"]}
{B["delta"], B["genus"]}
