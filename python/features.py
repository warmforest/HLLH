"""EEG features for change point analysis: per 1-s window and channel, log10 mean power in
five frequency bands (Hann-windowed periodogram), log10(power + 1).  Channels 19 (P7-T7, the negative of
T7-P7) and 23 (a second copy of T8-P8) are removed, leaving 21 channels and p = 105."""
import numpy as np
from edf_np import read_edf
BANDS = [(1, 4), (4, 8), (8, 13), (13, 30), (30, 55)]
DROP = [18, 22]   # 0-based: P7-T7, second T8-P8

def eeg_features(path, win=1.0):
    labels, S, fs, _ = read_edf(path)
    keep = [k for k in range(S.shape[0]) if k not in DROP]
    S = S[keep]; m = int(round(win * fs)); n = S.shape[1] // m
    W = S[:, :n * m].reshape(len(keep), n, m)
    W = W - W.mean(axis=2, keepdims=True)                       # remove the window mean
    h = 0.5 - 0.5 * np.cos(2 * np.pi * np.arange(m) / m)         # periodic Hann window
    P = np.abs(np.fft.fft(W * h, axis=2)) ** 2                   # unnormalized periodogram
    f = np.arange(m) * fs / m
    F = []
    for lo, hi in BANDS:
        sel = (f >= lo) & (f < hi)
        F.append(np.log10(P[:, :, sel].mean(axis=2) + 1.0))      # channels x windows; +1 avoids log(0) on flat signals
    F = np.stack(F, axis=1)                                      # channels x bands x windows
    names = [f"{labels[k]}|{lo}-{hi}Hz" for k in keep for lo, hi in BANDS]
    return F.reshape(len(keep) * len(BANDS), n).T, names         # windows x features
