"""Low-pass filter shared by the spectral analysis and the inflow-ramp animations."""
import numpy as np

F_CUT = 4000.0                       # Hz, St = f c/U = 5: far above the ramp, below the time-step noise


def lowpass(x, fs, fc, n=1001):
    """Zero-phase windowed-sinc FIR (symmetric kernel), odd reflection at the ends."""
    h = np.sinc(2 * fc / fs * (np.arange(n) - n // 2)) * np.blackman(n)
    h /= h.sum()
    m = n // 2
    y = np.r_[2 * x[0] - x[m:0:-1], x, 2 * x[-1] - x[-2:-m - 2:-1]]
    return np.convolve(y, h, mode="valid")
