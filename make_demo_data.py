"""Synthetic ATR-FTIR spectra in the input format expected by prep.py.

The bands are placed at the positions of Table 1 of the article, and small
group-dependent factors are applied to the carboxylate, amide and CH bands so
that the pipeline produces non-empty 2T2D-COS maps. These spectra are a format
example and a smoke test. They are not measured data and carry no biological
meaning.
"""
import numpy as np, pandas as pd, os

NU = np.arange(400.0, 4000.0 + 0.5, 0.5)          # 0.5 cm-1 grid
BANDS = [(3300, 0.45, 300), (2960, 0.07, 14), (2924, 0.16, 18), (2874, 0.05, 14),
         (2853, 0.11, 16), (1739, 0.06, 16), (1650, 0.34, 34), (1594, 0.20, 26),
         (1536, 0.18, 26), (1454, 0.10, 22), (1397, 0.14, 24), (1240, 0.09, 30),
         (1037, 0.40, 60)]
# multiplicative factor per band centre, by treatment
FACTOR = {'control.csv':  {},
          'ionps.csv':    {1594: 1.045, 1397: 1.048, 1650: 0.966, 2924: 1.010},
          'ionps_oa.csv': {1594: 0.983, 1397: 1.012, 1650: 1.078, 2924: 0.994, 2853: 0.990}}
REPS = ['R1', 'R2', 'R3', 'R4']
OUT = os.path.join(os.path.dirname(__file__), '..', 'data', 'demo')


def spectrum(fac, rng):
    y = np.zeros_like(NU)
    for c, a, w in BANDS:
        a = a * fac.get(c, 1.0) * (1 + rng.normal(0, 0.012))
        y += a * np.exp(-4 * np.log(2) * ((NU - c) / w) ** 2)
    y += 0.02 + 6e-6 * (NU - 400)                  # sloping baseline
    y += rng.normal(0, 2.5e-4, NU.size)            # detector noise
    return y


def main(seed=20261221):
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(seed)
    for name, fac in FACTOR.items():
        df = pd.DataFrame({'wavenumber': NU[::-1]})     # descending, as exported by the spectrometer
        for r in REPS:
            df[r] = spectrum(fac, rng)[::-1]
        path = os.path.join(OUT, name)
        df.to_csv(path, index=False, float_format='%.6g')
        print('wrote', os.path.normpath(path), df.shape)


if __name__ == '__main__':
    main()
