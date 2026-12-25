fs = 1000.; t = N[Range[0, 3999]]/fs;
y = Sin[2 Pi 52.3 t];
leak[s_] := Module[{a = Take[Abs[Fourier[s, FourierParameters -> {1, -1}]], 2000]}, Round[20 Log10[Max[Join[Take[a, 150], Drop[a, 290]]]/Max[a]]]]
leak[y]
leak[y WindowSequence["Hann", 4000, "Periodic"]]
leak[y WindowSequence["BlackmanHarris", 4000, "Periodic"]]
