"""TP02_timedelay_phaseshift_DRIVE.py

Driver for the TP: choose the case to run by setting CASE below
(mimics the comment/uncomment sections of the MATLAB _DRIVE function).

Python translation of TP02_timedelay_phaseshift_DRIVE.m
"""

import matplotlib
# matplotlib.use('Agg')   # uncomment ONLY to run without a display (figures
#                         # are then saved as PNG by the figfile= arguments)

from TP03_timedelay_phaseshift_MAKESIGNALS import makesignals
from TP03_timedelay_phaseshift_WORK import work

# two sine-functions       -> case SINE
# two dirac-functions      -> case DIRAC
# two Ricker-wavelets      -> case RICKER
CASE = 'dirac'

if CASE == 'sin':
    # two sine-functions
    signal = 'sin'
    delay = 0.2
    shift = None                # phase shift in DEGREE!
    s1, s2, P = makesignals(signal, delay)
    work(signal, s1, s2, P, delay, shift, figfile='fig_sin.png')
    import matplotlib.pyplot as plt; plt.show()

elif CASE == 'dirac':
    # two dirac-functions
    signal = 'dirac'
    delay = 0.5
    shift = None
    s1, s2, P = makesignals(signal, delay)
    work(signal, s1, s2, P, delay, shift, figfile='fig_dirac.png')
    import matplotlib.pyplot as plt; plt.show()

elif CASE == 'ricker':
    # two Ricker-wavelets
    signal = 'ricker'
    delay = 0.10
    shift = None                # phase shift in DEGREE! (e.g. 90 for question 5)
    s1, s2, P = makesignals(signal, delay)
    work(signal, s1, s2, P, delay, shift, figfile='fig_ricker.png')
    import matplotlib.pyplot as plt; plt.show()
