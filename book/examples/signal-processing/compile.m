CompileDiagnostics[{{x, _Real}}, ChirpSignal[x, {1, 2, 6}]][[1]]
CompileDiagnostics[{{v, _Real, 1}}, RecurrenceFilter[{{1, -0.9}, {0.1}}, v]][[1]]
CompileDiagnostics[{{v, _Real, 1}}, PolyphaseFilter[{0.5, 1, 0.5}, v, {2, 1}]][[1]]
f = Compile[{{x, _Real}}, ChirpSignal[x, {1, 2, 6}, "Logarithmic"]];
ts = N[Range[0, 100]]/50;
(f /@ ts) === ChirpSignal[ts, {1, 2, 6}, "Logarithmic"]
a = (Pi 20. 0.5)^2/(4 Log[10^(6/20.)]);
Round[{0.001 Sum[GaussianPulse[k 0.001 - 0.5, 20., 0.5, "Envelope"], {k, 0, 1000}], Sqrt[Pi/a]}, 0.000001]
