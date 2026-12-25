sys = TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s];
TransferFunctionPoles[sys]
TransferFunctionZeros[sys]
ZeroPoleGain[sys]
ss = StateSpaceModel[sys]
sys[I w]
Simplify[First[First[TransferFunctionModel[ss][s]]] - (s + 2)/(s^2 + 3 s + 1)]
