"""
check_prescribed_tendency.py — verify the prescribed run applies the forcing
file tendencies correctly.

Compares the monthly-mean dt_q_hori and dt_q_vert diagnosed from the prescribed
run's first month (run0001/atmos_monthly.nc) against the monthly mean of the
same variables computed directly from the forcing file records that cover the
same period (month 6: days 510.0 – 540.0).

If the implementation is correct, the absolute differences should be consistent
with float32 storage noise (~1e-10 kg/kg/s for typical tendency magnitudes of
~1e-3 kg/kg/s).  Relative differences are not a reliable metric here because
many grid points have near-zero tendencies, making the denominator approach the
floor value (1e-20) and inflating relative diffs regardless of implementation
correctness.

Usage (after re-running demo_prescribed_lht.py run 1 with dt_q diagnostics):
    python check_prescribed_tendency.py
"""

import os
import numpy as np
import netCDF4 as nc4

ISCA_OUT = os.environ.get('GFDL_DATA',
           os.path.join(os.path.dirname(__file__), '../../../../Isca_out'))

FORCE_FILE = os.path.join(ISCA_OUT, 'demo_prescribed_lht_forcing', 'q_advection.nc')
PRES_RUN1  = os.path.join(ISCA_OUT, 'demo_prescribed_lht', 'run0001', 'atmos_monthly.nc')

# Month 6 of year 2 spans days 510 – 540 in the forcing file.
# The daily-mean records covering that period are the ones
# with time > 510 and time <= 540.
MONTH6_START = 510.0
MONTH6_END   = 540.0

for path in [FORCE_FILE, PRES_RUN1]:
    if not os.path.exists(path):
        raise FileNotFoundError('Missing: ' + path)

print('=== Forcing file monthly mean (month 6, days 510–540) ===')
with nc4.Dataset(FORCE_FILE) as ds:
    t      = ds['time'][:]
    mask   = (t > MONTH6_START) & (t <= MONTH6_END)
    n_recs = mask.sum()
    print('  Records in window: %d  (expect 30 for 30 daily-mean records)' % n_recs)
    force_hori = ds['dt_q_hori'][mask].mean(axis=0)   # (lev, lat, lon)
    force_vert = ds['dt_q_vert'][mask].mean(axis=0)

print()
print('=== Prescribed run run0001 diagnosed monthly mean ===')
with nc4.Dataset(PRES_RUN1) as ds:
    if 'dt_q_hori' not in ds.variables:
        raise KeyError('dt_q_hori not in run0001/atmos_monthly.nc — '
                       're-run demo_prescribed_lht.py run 1 with updated diagnostics.')
    pres_hori = ds['dt_q_hori'][0]   # single time record (monthly mean)
    pres_vert = ds['dt_q_vert'][0]

print()
print('=== Comparison: prescribed diagnosed vs forcing file monthly mean ===')
for label, f, p in [('dt_q_hori', force_hori, pres_hori),
                    ('dt_q_vert', force_vert, pres_vert)]:
    diff     = p - f
    abs_diff = np.abs(diff)
    signal   = np.maximum(np.abs(f), 1e-20)
    rel_diff = abs_diff / signal
    print('%s:' % label)
    print('  Max |diff|      : %.3e kg/kg/s' % abs_diff.max())
    print('  Mean |diff|     : %.3e kg/kg/s' % abs_diff.mean())
    print('  Max rel diff    : %.2e' % rel_diff.max())
    print('  Mean rel diff   : %.2e' % rel_diff.mean())
    print()

print('Interpretation:')
print('  Max |diff| < ~1e-8 kg/kg/s is consistent with float32 storage noise — implementation correct.')
print('  Large relative diffs are expected wherever the forcing field is near zero (small denominator).')
print('  Max |diff| >> 1e-8 kg/kg/s would indicate a bug in the interpolator or application.')
