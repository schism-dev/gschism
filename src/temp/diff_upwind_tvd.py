import os
import numpy as np
import netCDF4 as nc

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
a = nc.Dataset(os.path.join(SUITE, "gpuoutput", "salinity_1.nc"))
b = nc.Dataset(os.path.join(SUITE, "gpuoutput_upwind", "salinity_1.nc"))
for it in range(min(a["salinity"].shape[0], b["salinity"].shape[0])):
    sa = np.asarray(a["salinity"][it])
    sb = np.asarray(b["salinity"][it])
    d = sb - sa
    t = float(a["time"][it]) / 3600.0
    print(f"t={t:.2f}h max|dS|={np.nanmax(np.abs(d)):.4e} mean|d|={np.nanmean(np.abs(d)):.4e} identical={np.allclose(sa, sb)}")
a.close()
b.close()
