"""TP02_timedelay_phaseshift_MAKESIGNALS.py

Generates the pairs of signals used in the TP:
  'sin'    : two sine functions (s2 = delayed s1)
  'dirac'  : two Dirac (Kronecker delta) pulses
  'ricker' : two Ricker wavelets

Python translation of TP02_timedelay_phaseshift_MAKESIGNALS.m
"""

import numpy as np


def makesignals(signal, delay):
    P = {
        'f0':     4.0,            # frequency in Hz
        'period': 1.0 / 4.0,      # period in seconds
        'omega':  4.0 * 2 * np.pi,
        'dt':     0.01,           # time step in seconds
        'time':   np.arange(0, 1 + 0.01 / 2, 0.01),  # time in seconds, 0:0.01:1
        'sps':    1.0 / 0.01,     # samples per second
    }

    if signal not in ('sin', 'dirac', 'ricker'):
        raise ValueError("use string 'sin', 'dirac', or 'ricker' as input-signal")

    # two sin functions
    if signal == 'sin':
        s1 = np.sin(2 * np.pi * P['f0'] * P['time'])
        s2 = np.sin(2 * np.pi * P['f0'] * (P['time'] - delay))

    # delta functions
    if signal == 'dirac':
        s1 = np.zeros(P['time'].shape)
        s2 = np.zeros(P['time'].shape)
        s1[10] = 1.0                              # MATLAB index 11 -> python index 10
        s2[10 + round(delay / P['dt'])] = 1.0

    # Ricker wavelets
    if signal == 'ricker':
        s1 = ricker(P['f0'], len(P['time']), P['dt'], 0.4)
        s2 = ricker(P['f0'], len(P['time']), P['dt'], 0.4 + delay)

    return s1, s2, P


def ricker(f, n, dt, t0):
    """RICKER creates a causal Ricker wavelet signal.

    rw = ricker(f, n, dt, t0) creates a Ricker wavelet with peak
    frequency f (Hz), n points, sampling interval dt (s), and peak
    centered at t0 (s). Time vector: t = 0 : dt : dt*(n-1).
    """
    t = dt * np.arange(n)
    tau = t - t0
    s = (1 - tau**2 * f**2 * np.pi**2) * np.exp(-tau**2 * np.pi**2 * f**2)
    return s
