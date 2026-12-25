data = Sin[N[Range[0, 39]]/3];
c = SplineFilterCoefficients[data, "Cubic"];
Max[Abs[SplineFilterEvaluate[c, N[Range[0, 39]], "Cubic"] - data]] < 10^-12
Chop[({1, 4, 1}/6) . c[[{9, 10, 11}]] - data[[10]]]
First[SplineFilterEvaluate[c, {9.5}, "Cubic"]] - Sin[9.5/3]
short = {1., 3., 2., 5., 4., 6.};
SplineFilterEvaluate[SplineFilterCoefficients[short, "Cubic"], {0., 1.}, "Cubic"]
