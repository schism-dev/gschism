import netCDF4 as nc
import numpy as np
import os

base = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
FILL = 1.0e20
a = os.path.join(base, "gpuoutput", "salinity_1.nc")
b = os.path.join(base, "gpuoutput_horizonly", "salinity_1.nc")
za = os.path.join(base, "gpuoutput", "zCoordinates_1.nc")
zb = os.path.join(base, "gpuoutput_horizonly", "zCoordinates_1.nc")

dsA, dsB = nc.Dataset(a), nc.Dataset(b)
sA, sB = np.asarray(dsA["salinity"][:]), np.asarray(dsB["salinity"][:])
print("shapes", sA.shape, sB.shape)
wet = (np.abs(sA) < FILL) & (np.abs(sB) < FILL)
d = sA - sB
d = np.where(wet, d, 0.0)
print(f"identical arrays: {np.array_equal(sA, sB)}")
print(f"max|dS| over all dumps: {np.max(np.abs(d)):.6e}")
print(f"rms dS: {np.sqrt(np.mean(d[wet]**2)):.6e}")
for it in [0, sA.shape[0]//2, -1]:
    w = wet[it]
    di = d[it][w]
    print(f"  it={it if it>=0 else sA.shape[0]+it}: max|dS|={np.max(np.abs(di)):.6e}  meanS_vert={sA[it][w].mean():.6f} meanS_horiz={sB[it][w].mean():.6f}")

# file sizes / any byte difference on salinity
import hashlib
def md5(p):
    h=hashlib.md5()
    with open(p,"rb") as f:
        for chunk in iter(lambda: f.read(1<<20), b""):
            h.update(chunk)
    return h.hexdigest()
print("md5 salinity with-vert:", md5(a))
print("md5 salinity horizonly:", md5(b))
print("md5 z with-vert:", md5(za))
print("md5 z horizonly:", md5(zb))
dsA.close(); dsB.close()
