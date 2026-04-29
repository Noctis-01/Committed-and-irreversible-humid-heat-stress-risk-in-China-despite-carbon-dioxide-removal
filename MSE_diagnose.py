import os
import xarray as xr
import numpy as np
import warnings
warnings.filterwarnings('ignore')

def clim(da):
    return da.mean(dim="time", skipna=True)

def anom(da):
    return da - clim(da)

def vertical_advection(omega, h):
    dh_dp = h.differentiate("plev")
    return -omega * dh_dp

def horizontal_advection(u, v, k, lat):
    rad_lat = np.deg2rad(lat)
    dk_dlat = k.differentiate("lat") / (np.pi / 180.0)
    dk_dlon = k.differentiate("lon") / (np.pi / 180.0)
    coslat = xr.DataArray(np.cos(rad_lat), dims=["lat"], coords={"lat": lat})
    gradx = dk_dlon / (Re * coslat)
    grady = dk_dlat / Re
    return -(u * gradx + v * grady)

def column_integral(term, plev):
    dp = np.gradient(plev)  # Pa
    dp_da = xr.DataArray(dp, coords={"plev": plev}, dims=["plev"])
    return (term * dp_da).sum(dim="plev") / g

# constants
cp = 1004.0 # J/kg/K
Lv = 2.5e6 # J/kg
Rd = 287.0 # J/kg/K
g = 9.81 # m/s2
Re = 6.371e6 # Earth radius, m
sigma = 5.67e-8 # Stefan-Boltzmann

# 1pctCO2
base_dir = '/work/home/acobpfa83i/dataset/CDR/CanESM5/1pctCO2/'
variables = [
  "hfls", "hfss", "hurs", 'hus', "ps", 
  "rlds", "rlus", 'rlut', 'rsds',"rsdt",
  "rsus", "rsut", "ta", 'tas',"ts", 
  "ua", "va", "wap", "zg"]
ds = {}
for var in variables:
    path = os.path.join(base_dir, f"{var}_Amon_CanESM5_1pctCO2_r1i1p2f1_gn_185001-200012.nc")
    ds[var] = xr.open_dataset(
        path
    )[var]

# Moist static energy & enthalpy
# plev
Phi = g*ds['zg']
k = cp*ds['ta'] + Lv*ds['hus'] # moist enthalpy
h = k + Phi # MSE
plev = ds['ta'].plev.values  # Pa
lat = ds['ta'].lat.values
lon = ds['ta'].lon.values

# MSE budget
# Term 1 & 2: Vertical advection
VERT_anom = column_integral(vertical_advection(anom(ds["wap"]), clim(h)), plev)
VERT_mean = column_integral(vertical_advection(clim(ds["wap"]), anom(h)), plev)

# Term 3 & 4: Horizontal advection
HADV_mean = column_integral(horizontal_advection(clim(ds["ua"]), clim(ds["va"]), anom(k), lat), plev)
HADV_anom = column_integral(horizontal_advection(anom(ds["ua"]), anom(ds["va"]), clim(k), lat), plev)

# Term 5: Surface/TOA net flux
F_net = (ds["rsdt"] - ds["rsut"] - ds["rlut"]) - (ds["rsds"] - ds["rsus"] + ds["rlds"] - ds["rlus"]) + ds["hfss"] + ds["hfls"]
FLUX = anom(F_net)

# Term 6: Residual
NL = - (VERT_anom + VERT_mean + HADV_mean + HADV_anom + FLUX)

results = xr.Dataset({
    "VERT_anom": VERT_anom,
    "VERT_mean": VERT_mean,
    "HADV_mean": HADV_mean,
    "HADV_anom": HADV_anom,
    "FLUX": FLUX,
    "NL": NL
})

# data preservation
encoding = {var: {"zlib": True, "complevel": 4} for var in results.data_vars}
results.to_netcdf("/work/home/acobpfa83i/dataset/CDR/CanESM5/1pctCO2/MSE_budget_terms.nc", encoding=encoding, compute=True)
