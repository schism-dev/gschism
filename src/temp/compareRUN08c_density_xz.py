"""xz density slice for RUN08c: CPU vs GPU vs difference at y ~ 10 km."""

import os
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
OUT = os.path.dirname(os.path.abspath(__file__))
Y_SLICE = 10000.0
HOURS = (3.0, 6.0, 9.0, 12.0)
FILL = 1.0e20
DX = 200.0
Y_TOL = 250.0


def main():
    cpu2d = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    x = np.asarray(cpu2d["SCHISM_hgrid_node_x"][:])
    y = np.asarray(cpu2d["SCHISM_hgrid_node_y"][:])
    bot = np.asarray(cpu2d["bottom_index_node"][:])
    hours = np.asarray(cpu2d["time"][:]) / 3600.0
    cpu2d.close()

    idx = np.where(np.abs(y - Y_SLICE) <= Y_TOL)[0]
    if idx.size < 50:
        idx = np.argsort(np.abs(y - Y_SLICE))[:400]

    order = idx[np.argsort(x[idx])]
    xs, ns = [], []
    lastx = -1.0e99
    for n in order:
        if x[n] - lastx >= DX:
            xs.append(x[n])
            ns.append(n)
            lastx = x[n]
    ns = np.asarray(ns)
    xs = np.asarray(xs)
    print(f"slice y~{Y_SLICE}: {len(ns)} nodes, mean |y-Y|={np.mean(np.abs(y[ns]-Y_SLICE)):.1f} m")

    times = [int(np.argmin(np.abs(hours - h))) for h in HOURS]

    cpuR = nc.Dataset(os.path.join(CPU, "waterDensity_1.nc"))
    gpuR = nc.Dataset(os.path.join(GPU, "waterDensity_1.nc"))
    cpuZ = nc.Dataset(os.path.join(CPU, "zCoordinates_1.nc"))
    gpuZ = nc.Dataset(os.path.join(GPU, "zCoordinates_1.nc"))
    rC = cpuR["waterDensity"]
    rG = gpuR["waterDensity"]
    zC = cpuZ["zCoordinates"]
    zG = gpuZ["zCoordinates"]
    nlev = rC.shape[-1]

    panels = []
    vmin = None
    vmax = None
    for it in times:
        zc = np.asarray(zC[it, ns, :])
        zg = np.asarray(zG[it, ns, :])
        rc = np.asarray(rC[it, ns, :])
        rg = np.asarray(rG[it, ns, :])
        wet = np.arange(nlev)[None, :] >= (bot[ns][:, None] - 1)
        wet &= (np.abs(zc) < FILL) & (np.abs(zg) < FILL)
        wet &= (np.abs(rc) < FILL) & (np.abs(rg) < FILL)
        rc = np.where(wet, rc, np.nan)
        rg = np.where(wet, rg, np.nan)
        zc = np.where(wet, zc, np.nan)
        zg = np.where(wet, zg, np.nan)
        dd = rg - rc
        X = np.repeat(xs[:, None], nlev, axis=1) / 1000.0
        panels.append((X, zc, zg, rc, rg, dd))
        for a in (rc, rg):
            lo, hi = np.nanmin(a), np.nanmax(a)
            vmin = lo if vmin is None else min(vmin, lo)
            vmax = hi if vmax is None else max(vmax, hi)

    pad = 0.02 * (vmax - vmin) if vmax > vmin else 0.1
    vmin -= pad
    vmax += pad
    dmax = max(np.nanmax(np.abs(p[5])) for p in panels)
    dmax = max(float(dmax), 1.0e-6)

    fig, axes = plt.subplots(len(times), 3, figsize=(15, 3.2 * len(times)),
                             sharex=True, sharey=True, squeeze=False,
                             layout="constrained")
    titles = ("CPU density", "GPU density", "GPU - CPU")
    mappables = [None, None, None]
    for ir, it in enumerate(times):
        X, zc, zg, rc, rg, dd = panels[ir]
        fields = ((rc, zc, "viridis", dict(vmin=vmin, vmax=vmax)),
                  (rg, zg, "viridis", dict(vmin=vmin, vmax=vmax)),
                  (dd, zc, "coolwarm", dict(norm=TwoSlopeNorm(vcenter=0.0, vmin=-dmax, vmax=dmax))))
        for ic, ((field, zz, cmap, clim), title) in enumerate(zip(fields, titles)):
            a = axes[ir, ic]
            m = np.isfinite(field) & np.isfinite(zz)
            pcm = a.tricontourf(X[m], zz[m], field[m], levels=20, cmap=cmap, **clim)
            mappables[ic] = pcm
            if ir == 0:
                a.set_title(title)
            if ic == 0:
                a.set_ylabel(f"t = {hours[it]:.1f} h\nz (m)")
            if ir == len(times) - 1:
                a.set_xlabel("x (km)")
            a.set_xlim(xs.min() / 1000.0, xs.max() / 1000.0)

    cb0 = fig.colorbar(mappables[0], ax=axes[:, :2], location="bottom",
                       shrink=0.9, pad=0.02, aspect=40, label="kg/m^3")
    cb0.ax.tick_params(labelsize=8)
    cb1 = fig.colorbar(mappables[2], ax=axes[:, 2], location="bottom",
                       shrink=0.9, pad=0.02, aspect=20, label="kg/m^3")
    cb1.ax.tick_params(labelsize=8)
    fig.suptitle(f"RUN08c density xz slice at y ≈ {Y_SLICE/1000.0:.0f} km")
    path = os.path.join(OUT, "compareRUN08c_density_xz.png")
    fig.savefig(path, dpi=130)
    print("wrote", path)
    print(f"rho range [{vmin:.3f}, {vmax:.3f}], max|GPU-CPU|={dmax:.4e}")

    for ds in (cpuR, gpuR, cpuZ, gpuZ):
        ds.close()


if __name__ == "__main__":
    main()
