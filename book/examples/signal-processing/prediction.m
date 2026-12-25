excitation = Sin[1.7 N[Range[4000]]^2];
ar = RecurrenceFilter[{{1, -1.5, 0.7}, {1}}, excitation];
Round[First[LinearPredictionCoefficients[ar, 2]], 0.01]
Round[First[LinearPredictionCoefficients[ar, 2, Method -> "Burg"]], 0.01]
Round[First[LevinsonDurbin[0.9^Range[0, 3], 3]], 0.0001]
h = RecurrenceFilter[{{1, -1.5, 0.7}, {1}}, UnitVector[40, 1] + 0.];
TransferFunctionPoles[PronyFit[h, {0, 2}]]
z /. Solve[z^2 - 1.5 z + 0.7 == 0, z]
