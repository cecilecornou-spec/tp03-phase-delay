"""TP02_timedelay_phaseshift_WORK.py

Estimates the time delay between two signals with three methods:
  (1) time-domain cross-correlation
  (2) differential phase of the two Fourier transforms
  (3) phase of the cross power spectrum

and displays six diagnostic panels (a)-(f).

Python translation of TP02_timedelay_phaseshift_WORK.m
"""

import numpy as np
import matplotlib.pyplot as plt
from numpy.fft import fft, ifft, fftfreq


def work(signal, s1, s2, P, delay, shift, figfile=None):
    if shift is not None:
        # introduce phase shift in DEGREES!
        s2 = phaseshift(s2, shift)

    # method 1 :::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
    # get delay from 'time domain correlation'
    xc = np.correlate(s1, s2, mode='full')          # like MATLAB xcorr(s1, s2)
    lag = np.arange(-len(s1) + 1, len(s1)) * P['dt']
    x = xc == xc.max()                              # boolean vector

    # method 2 :::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
    # phase difference between two signals
    A1, P1, f = amplitudephase(s1, P['sps'])
    A2, P2, _ = amplitudephase(s2, P['sps'])

    # remove meaningless phase at zero frequency and at Nyquist frequency
    # (crucial for unwrapping the 'sin' case)
    A1, A2 = A1[1:-1], A2[1:-1]
    P1, P2 = P1[1:-1], P2[1:-1]
    f = f[1:-1]

    # unwrap the phase for better fitting/visualization
    P1 = np.unwrap(P1)
    P2 = np.unwrap(P2)
    dP = np.unwrap(P2 - P1)

    if signal == 'sin':
        # get phase difference where amp is max; easy for monochrom signal
        # use the same criterion as for the other cases, though!
        fx = A1 > A1.max() * 0.8                    # boolean vector
        delayRAD = dP[fx]
        delaySECdP = delayRAD / P['omega']

    elif signal == 'dirac':
        fx = A1 > A1.max() * 0.8                    # needed for plotting only
        # find slope over entire f-spectrum
        delaySECdP = (dP[-1] - dP[0]) / ((f[-1] - f[0]) * 2 * np.pi)

    else:   # 'ricker' and any other signal
        fx = (A1 > A1.max() * 0.8) & (A2 > A2.max() * 0.8)
        fx = np.where(fx)[0]
        delaySECdP = (dP[fx[-1]] - dP[fx[0]]) / ((f[fx[-1]] - f[fx[0]]) * 2 * np.pi)

    # method 3 :::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
    # phase from cross spectrum between two signals
    Acs, Pcs, fcs = crossspectrum(s2, s1, P['sps'])
    Acs, Pcs, fcs = Acs[1:-1], Pcs[1:-1], fcs[1:-1]

    # unwrap phase again
    Pcs = np.unwrap(Pcs)

    if signal == 'sin':
        # get phase difference where amp is max; easy for monochrom signal
        # use the same criterion as for the other cases, though!
        fxx = Acs > Acs.max() * 0.8                 # boolean vector
        delayRAD = Pcs[fxx]
        delaySECxs = delayRAD / P['omega']

    elif signal == 'dirac':
        fxx = Acs > Acs.max() * 0.8                 # needed for plotting only
        # find slope over entire f-spectrum
        delaySECxs = (Pcs[-1] - Pcs[0]) / ((fcs[-1] - fcs[0]) * 2 * np.pi)

    else:   # 'ricker' and any other signal
        fxx = Acs > Acs.max() * 0.8
        fxx = np.where(fxx)[0]
        delaySECxs = (Pcs[fxx[-1]] - Pcs[fxx[0]]) / ((fcs[fxx[-1]] - fcs[fxx[0]]) * 2 * np.pi)

    fmt = lambda v: ' '.join('%8.5f' % x for x in np.atleast_1d(v))
    print('delay IN:          %s' % fmt(delay))
    print('from t-domain xc:  %s' % fmt(-lag[x]))
    print('from phase dP:     %s' % fmt(-delaySECdP))
    print('from phase XS:     %s' % fmt(-delaySECxs))

    # ...................................................................
    # plotting
    fig = plt.figure(1, figsize=(12, 6))

    ax = fig.add_subplot(2, 3, 1)
    ax.plot(P['time'], s1, 'k.-')
    ax.plot(P['time'], s2, 'r.-')
    ax.legend(['s1', 's2'])
    ax.set_yticks([-1, 0, 1])
    ax.set_xlabel('Time [s]')
    ax.set_ylabel('Amplitude')
    ax.set_title('(a) Two signals in time-domain')

    ax = fig.add_subplot(2, 3, 4)
    ax.plot(lag, xc, 'k.-')
    ax.plot(lag[x], xc[x], 'ro', markerfacecolor='r')
    ax.set_xlabel('Correlation time lag [s]')
    ax.set_ylabel('Amplitude')
    ax.set_title('(b) Cross correlation')

    ax = fig.add_subplot(2, 3, 2)
    ax.plot(f, A1, 'k.-')
    ax.plot(f, A2, 'r.-')
    ax.plot(f[fx], A1[fx], 'ko', markerfacecolor='k')
    ax.plot(f[fx], A2[fx], 'ro', markerfacecolor='r')
    ax.set_xlim([0, P['sps'] / 2])
    ax.legend(['s1', 's2'])
    ax.set_xlabel('Frequency [Hz]')
    ax.set_ylabel('Amplitude')
    ax.set_title('(c) Spectral amplitude')
    if signal == 'dirac':
        ax.set_ylim([1 - 0.1, 1 + 0.1])

    ax = fig.add_subplot(2, 3, 3)
    ax.plot(f, P1, 'k.-')
    ax.plot(f, P2, 'r.-')
    ax.plot(f, dP, 'b.-')
    ax.plot(f[fx], dP[fx], 'bo', markerfacecolor='b')
    ax.legend(['s1', 's2', 'difference'])
    ax.set_xlim([0, P['sps'] / 2])
    ax.set_xlabel('Frequency [Hz]')
    ax.set_ylabel('Unwrapped phase [RAD]')
    ax.set_title('(e) Phase, phase difference')

    ax = fig.add_subplot(2, 3, 5)
    ax.plot(fcs, Acs, 'k.-')
    ax.plot(fcs[fxx], Acs[fxx], 'ko', markerfacecolor='k')
    ax.set_xlim([0, P['sps'] / 2])
    ax.set_xlabel('Frequency [Hz]')
    ax.set_ylabel('Amplitude')
    ax.set_title('(d) Cross spectral amplitude XS')
    if signal == 'dirac':
        ax.set_ylim([1 - 0.1, 1 + 0.1])

    ax = fig.add_subplot(2, 3, 6)
    ax.plot(fcs, Pcs, 'b.-')
    ax.plot(fcs[fxx], Pcs[fxx], 'bo', markerfacecolor='b')
    ax.set_xlim([0, P['sps'] / 2])
    ax.set_xlabel('Frequency [Hz]')
    ax.set_ylabel('Unwrapped phase [RAD]')
    ax.set_title('(f) Phase of XS')

    fig.tight_layout()
    if figfile is not None:
        fig.savefig(figfile, dpi=150)
    return fig


# *************************************************************************
#
# INTERNAL FUNCTIONS
#
# *************************************************************************

def amplitudephase(signal, sps):
    """Return (amplitude, phase, f) one-sided spectrum of signal."""
    signal = signal - np.mean(signal)

    # consider this in your real-world applications!!
    # signal = scipy.signal.detrend(signal)
    # from scipy.signal.windows import tukey
    # signal = signal * tukey(len(signal), 0.2)

    nfft = len(signal)
    ft = fft(signal, nfft)

    amplitude = np.abs(ft)
    phase = np.angle(ft)

    np_half = int(np.ceil((nfft + 1) / 2))
    f = np.arange(np_half) * sps / nfft

    amplitude = amplitude[:np_half]   # no further scaling ...
    phase = phase[:np_half]

    return amplitude, phase, f


# *************************************************************************

def crossspectrum(s1, s2, sps):
    """Return (amplitude, phase, f) of the cross spectrum FT[s1]*conj(FT[s2])."""
    if len(s1) != len(s2):
        raise ValueError('I prefer signals of equal lengths')

    s1 = s1 - np.mean(s1)
    s2 = s2 - np.mean(s2)

    nfft = len(s1)
    ft1 = fft(s1, nfft)
    ft2 = fft(s2, nfft)

    # cross spectrum:
    xs = ft1 * np.conj(ft2)

    amplitude = np.abs(xs)
    phase = np.angle(xs)

    np_half = int(np.ceil((nfft + 1) / 2))
    f = np.arange(np_half) * sps / nfft

    amplitude = amplitude[:np_half]   # no further scaling ...
    phase = phase[:np_half]

    return amplitude, phase, f


# *************************************************************************

def phaseshift(d, shift):
    """Apply phase shift <shift> in degrees to incoming data vector d."""
    # degrees to radians
    shift = np.deg2rad(shift)

    n = len(d)
    fftd = fft(d)

    # multiply positive frequencies by exp(-i*shift), negative by conj
    m0 = np.exp(-1j * shift)
    q = int(np.ceil((n + 1) / 2))
    freq = fftfreq(n)                       # -0.5 ... < 0.5
    m = np.where(freq >= 0, m0, np.conj(m0))
    dshift = np.real(ifft(m * fftd))

    return dshift
