fs = 1000.; t = N[Range[0, 3999]]/fs;
x = Sin[2 Pi 50 t] + 0.5 Sin[2 Pi 120 t];
{Length[x], Developer`PackedArrayQ[x]}
Round[Take[x, 6], 0.0001]
Developer`PackedArrayQ[Sin[2 Pi 50 t]]
