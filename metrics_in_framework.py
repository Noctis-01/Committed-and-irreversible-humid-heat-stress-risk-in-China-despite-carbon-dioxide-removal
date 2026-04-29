import os
import numpy as np
import xarray as xr
from scipy import interpolate

# CO2 contributions in 1pctCO2 and 1pctCO2-cdr experiments in CDRMIP
co2_ru = np.zeros(140)
co2_ru[0] = 284.7 # Pre-industrial CO2 concentration
for i in range(1, 140, 1):
    co2_ru[i] = co2_ru[i - 1] * 1.01
co2_rd = co2_ru.copy()[::-1]

def hysteresis_area_1d(F_up, X_up, F_down, X_down):
    '''
    Variables: 
    F_up: CO2 variation during emission (1% increase per year), 140 years;
    F_down: CO2 variation during removal (1% decrease per year), 140 years;
    X_up: variable variation during emission (1% increase per year), 1-D array;
    X_down: variable variation during emission (1% increase per year), 1-D array;
    '''
    if hasattr(X_up, "values"): X_up = X_up.values
    if hasattr(X_down, "values"): X_down = X_down.values
    if hasattr(F_up, "values"): F_up = F_up.values
    if hasattr(F_down, "values"): F_down = F_down.values

    F_min = F_up.min()
    F_max = F_up.max()
    F_common = np.linspace(F_min, F_max, 1000)

    Xu = X_up[:]
    Xd = X_down[:]

    f_up = interpolate.interp1d(F_up, Xu, bounds_error=False, fill_value="extrapolate")
    f_down = interpolate.interp1d(F_down[::-1], Xd, bounds_error=False, fill_value="extrapolate")

    Xu_i = f_up(F_common)
    Xd_i = f_down(F_common)
    Hs = np.trapz(Xd_i - Xu_i, F_common) / np.trapz(Xu_i, F_common)
    Hs = Hs * 100

    opening = Xd - Xu
    final_opening = Xd[0] - Xu[0]
    Dd = (Xd / Xu -1) * 100
    Dd_mean = Dd.mean()

    return Hs, final_opening, opening, Dd, Dd_mean