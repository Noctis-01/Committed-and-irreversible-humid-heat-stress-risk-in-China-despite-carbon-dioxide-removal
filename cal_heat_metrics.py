import os
import xarray as xr
import numpy as np

'''
Variables: 
T (2m air temperature): Celsius degree
RH (near-surface relative humidity): %
'''

def cal_WBGT(T, RH):
    e = RH / 100 * 6.105 * np.exp(17.27 * T/(237.7 + T))
    WBGT = 0.56 * T + 0.393 * e + 3.94
    return WBGT

def wetbulb_stull(T, RH):
    Tw = (T * np.arctan(0.151977 * np.sqrt(RH + 8.313659))
          + np.arctan(T + RH)
          - np.arctan(RH - 1.676331)
          + 0.00391838 * RH**1.5 * np.arctan(0.023101 * RH)
          - 4.686035)
    return Tw

def simple_HI(T, RH):
    T_K = T + 273.15
    T_F = ((T_K-273.15) * 9/5) + 32
    HI = 0.5 * (T_F + 61.0 + ((T_F - 68.0) * 1.2) + (RH * 0.094))
    return (HI - 32) * 5/9
