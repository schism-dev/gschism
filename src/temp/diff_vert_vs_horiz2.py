import netCDF4 as nc
import numpy as np
import os

base = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
FILL = 1.0e20

def load(name):
    d = os.path.join(base, name)
    s = np.asarray(nc.Dataset(os.path.join(d, "salinity_1.nc"))["salinity"][:])
    t = np.asarray(nc.Dataset(os.path.join(d, "temperature_1.nc"))["temperature"][:])
    w = np.asarray(nc.Dataset(os.path.join(d, "verticalVelocity_1.nc"))["verticalVelocity"][:])
    we = None
    pwe = os.path.join(d, "verticalVelAtElement_1.nc")
    if os.path.exists(pwe):
        ds = nc.Dataset(pwe)
        # find var
        for k in ds.variables:
            if k not in ("time","nSCHISM_hgrid_face","nSCHISM_vgrid_layers","face_bottom_index"):
                if ds[k].ndim >= 2:
                    we = np.asarray(ds[k][:]); print(name, "elemW var", k, we.shape); break
        ds.close()
    return s, t, w, we

sV, tV, wV, weV = load("gpuoutput")
sH, tH, wH, weH = load("gpuoutput_horizonly")

print("shapes S", sV.shape, sH.shape)

def stats(tag, a, b):
    wet = (np.abs(a) < FILL) & (np.abs(b) < FILL)
    d = (a - b).astype(np.float64)
    d = np.where(wet, d, np.nan)
    print(f"{tag}: equal={np.array_equal(a,b)}  max|d|={np.nanmax(np.abs(d)):.6e}  "
          f"nDiff={(np.nanmax(np.abs(d))>0) and np.sum(np.abs(d[wet])>0)}  "
          f"nDiff>1e-12={np.sum(np.abs(d[wet])>1e-12)}  nDiff>1e-6={np.sum(np.abs(d[wet])>1e-6)}")

stats("salinity", sV, sH)
stats("temperature", tV, tH)
stats("vertVel node", wV, wH)
if weV is not None and weH is not None:
    stats("vertVel elem", weV, weH)

# vertical variation of S in with-vert run
s = sV[-1]
wet = np.abs(s) < FILL
# per-node max-min over wet levels
nlev = s.shape[1]
span = np.full(s.shape[0], np.nan)
for i in range(s.shape[0]):
    col = s[i]
    m = np.abs(col) < FILL
    if m.sum() >= 2:
        span[i] = col[m].max() - col[m].min()
print(f"final with-vert column S span: max={np.nanmax(span):.6e} mean={np.nanmean(span):.6e} "
      f"frac>1e-6={np.nanmean(span>1e-6):.4f} frac>1e-3={np.nanmean(span>1e-3):.4f}")

# first dump too
s0 = sV[0]
span0 = np.full(s0.shape[0], np.nan)
for i in range(s0.shape[0]):
    col = s0[i]; m = np.abs(col) < FILL
    if m.sum() >= 2:
        span0[i] = col[m].max() - col[m].min()
print(f"first dump column S span: max={np.nanmax(span0):.6e} mean={np.nanmean(span0):.6e} "
      f"frac>1e-6={np.nanmean(span0>1e-6):.4f}")

# |w| stats
for tag, w in [("wV", wV[-1]), ("wH", wH[-1])]:
    m = np.abs(w) < FILL
    print(f"{tag} final: max|w|={np.max(np.abs(w[m])):.6e} mean|w|={np.mean(np.abs(w[m])):.6e}")

# bit-identical float32?
print("S dtype", sV.dtype, "any NaN mismatch", np.any(np.isnan(sV) != np.isnan(sH)))
# count differing float bits via view
uV = sV.view(np.uint32).ravel()
uH = sH.view(np.uint32).ravel()
# only where both finite wet
mask = ((np.abs(sV) < FILL) & (np.abs(sH) < FILL)).ravel()
nd = np.sum(uV[mask] != uH[mask])
print(f"wet float32 bit differences: {nd} / {mask.sum()}")
if nd:
    idx = np.where(uV[mask] != uH[mask])[0][:10]
    flatV = sV.ravel()[mask]
    flatH = sH.ravel()[mask]
    for j in idx:
        print(f"  sample d={flatV[j]-flatH[j]:.6e} V={flatV[j]} H={flatH[j]}")
