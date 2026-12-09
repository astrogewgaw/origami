"""
Fake pulsar data in PRESTO format, identical to riptide's tests/presto_generation.py
(same seed, same random draws), but needing only numpy.
"""

import os

import numpy as np

INF_TEMPLATE = """
 Data file name without suffix          =  {basename:s}
 Telescope used                         =  Parkes
 Instrument used                        =  Multibeam
 Object being observed                  =  Pulsar
 J2000 Right Ascension (hh:mm:ss.ssss)  =  00:00:01.0000
 J2000 Declination     (dd:mm:ss.ssss)  =  -00:00:01.0000
 Data observed by                       =  Kenji Oba
 Epoch of observation (MJD)             =  59000.000000
 Barycentered?           (1=yes, 0=no)  =  1
 Number of bins in the time series      =  {nsamp:d}
 Width of each time series bin (sec)    =  {tsamp:.12e}
 Any breaks in the data? (1=yes, 0=no)  =  0
 Type of observation (EM band)          =  Radio
 Beam diameter (arcsec)                 =  981
 Dispersion measure (cm-3 pc)           =  {dm:.12f}
 Central freq of low channel (Mhz)      =  1182.1953125
 Total bandwidth (Mhz)                  =  400
 Number of channels                     =  1024
 Channel bandwidth (Mhz)                =  0.390625
 Data analyzed by                       =  Space Sheriff Gavan
 Any additional notes:
    Input filterbank samples have 2 bits.
"""

# (dm, amplitude, ducy) of riptide's test_pipeline.py
FAKEPSR_PARAMS = [(0.0, 10.0, 0.05), (10.0, 20.0, 0.02), (20.0, 10.0, 0.05)]


def generate_signal(nsamp, period, phi0=0.5, ducy=0.02, amplitude=10.0, stdnoise=1.0):
    """riptide.libffa.generate_signal(): von Mises pulse train plus white noise."""
    kappa = np.log(2.0) / (2.0 * np.sin(np.pi * ducy / 2.0) ** 2)
    phase_radians = (np.arange(nsamp, dtype=float) / period - phi0) * (2 * np.pi)
    signal = np.exp(kappa * (np.cos(phase_radians) - 1.0))
    signal *= amplitude * (signal**2).sum() ** -0.5
    noise = np.random.normal(size=nsamp, loc=0.0, scale=stdnoise) if stdnoise > 0 else 0.0
    return signal + noise


def generate_data_presto(outdir, basename, tobs=128.0, tsamp=256e-6, period=1.0, dm=0.0,
                         amplitude=20.0, ducy=0.05):
    np.random.seed(0)
    nsamp = int(round(tobs / tsamp))
    data = generate_signal(nsamp, period / tsamp, ducy=ducy, amplitude=amplitude)
    data = np.asarray(data, dtype=np.float32)
    inf_text = INF_TEMPLATE.format(basename=basename, nsamp=nsamp, tsamp=tsamp, dm=dm)
    with open(os.path.join(outdir, f"{basename}.inf"), "w") as fobj:
        fobj.write(inf_text)
    data.tofile(os.path.join(outdir, f"{basename}.dat"))


def generate_fakepsr(outdir, params=FAKEPSR_PARAMS, **kwargs):
    for dm, amplitude, ducy in params:
        generate_data_presto(outdir, f"fake_DM{dm:.3f}", dm=dm, amplitude=amplitude, ducy=ducy,
                             **kwargs)


def generate_purenoise(outdir, **kwargs):
    generate_data_presto(outdir, "purenoise_DM0.000", dm=0.0, amplitude=0.0, **kwargs)
