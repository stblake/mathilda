noisy = {0, 1, 0.8, 1.1, 0, 0, 3, 0, 0, 0.2, 0.1, 0.2, 0};
FindPeaks[noisy, 0]
FindPeaks[noisy, 1]
SignalPeaks[noisy]
SignalPeaks[noisy, Height -> 0.5]
SignalPeaks[noisy, Prominence -> 1]
SignalPeaks[noisy, Distance -> 4]
PeakProminences[noisy, {2, 4, 7}]
Round[PeakWidths[noisy, {4, 7}], 0.01]
