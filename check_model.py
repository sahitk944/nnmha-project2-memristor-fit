"""
check_model.py -- quick pass/fail check that model.py (tasks 5-6) is actually right,
using the accuracy the device is known to reach as the bar: with nothing fitted, the
published 50 um parameters should reproduce IV_data_50um.csv at around R^2 = 0.997 and
an rms log-current error of about 0.09 decades. This previews the task 7 gate without
doing the full task 7 comparison (that still needs the 20 um and pulse data, and the
plots) -- it's just the fast way to catch a model bug early. If it fails, the usual
culprit is the sign of Vm, the start value of vs, or the ODE solver choice.

Run: python check_model.py
"""
import time

import numpy as np

from config import path
from data_tools import load_iv
from model import simulate, P50

R2_TARGET = 0.997
RMS_LOG_TARGET = 0.10


def score(Imodel, Idata):
    """R^2 on the signed, linear current, and the rms of log10|Imodel/Idata| (task 7)."""
    ss_res = np.sum((Imodel - Idata) ** 2)
    ss_tot = np.sum((Idata - np.mean(Idata)) ** 2)
    r2 = 1.0 - ss_res / ss_tot
    rms_log = np.sqrt(np.mean((np.log10(np.abs(Imodel)) - np.log10(np.abs(Idata))) ** 2))
    return r2, rms_log


def main():
    t, V, I = load_iv(path('iv50_data'))

    t0 = time.time()
    x, Imodel, sol = simulate(t, V, P50)
    runtime = time.time() - t0

    r2, rms_log = score(Imodel, I)

    print(f"solve_ivp: success={sol.success}, {sol.nfev} evaluations, {runtime:.2f} s")
    print(f"state range: x in [{x.min():.4f}, {x.max():.4f}]  (xon={P50['xon']}, xoff={P50['xoff']})")
    print(f"R^2          = {r2:.5f}   target > {R2_TARGET}")
    print(f"rms log10|.| = {rms_log:.4f} decades   target < {RMS_LOG_TARGET}")

    ok = sol.success and r2 > R2_TARGET and rms_log < RMS_LOG_TARGET
    print("PASS" if ok else "FAIL")


if __name__ == '__main__':
    main()
