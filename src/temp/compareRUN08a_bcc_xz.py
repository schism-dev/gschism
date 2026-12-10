"""xz baroclinicForce slice for RUN08a: CPU vs GPU vs difference at y ~ 10 km."""

import os
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08a"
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
    xNode = np.asarray(cpu2d["SCHISM_hgrid_node_x"][:])
    bot = np.asarray(cpu2d["bottom_index_node"][:])
    ex = np.asarray(cpu2d["SCHISM_hgrid_edge_x"][:])
    ey = np.asarray(cpu2d["SCHISM_hgrid_edge_y"][:])
    en = np.asarray(cpu2d["SCHISM_hgrid_edge_nodes"][:]) - 1  # 0-based
    hours = np.asarray(cpu2d["time"][:]) / 3600.0
    cpu2d.close()

    idx = np.where(np.abs(ey - Y_SLICE) <= Y_TOL)[0]
    if idx.size < 50:
        idx = np.argsort(np.abs(ey - Y_SLICE))[:800]

    order = idx[np.argsort(ex[idx])]
    xs, es = [], []
    lastx = -1.0e99
    for e in order:
        if ex[e] - lastx >= DX:
            xs.append(ex[e])
            es.append(e)
            lastx = ex[e]
    es = np.asarray(es)
    xs = np.asarray(xs)
    n1 = en[es, 0]
    n2 = en[es, 1]
    botSide = np.maximum(bot[n1], bot[n2])
    print(f"slice y~{Y_SLICE}: {len(es)} edges, mean |y-Y|={np.mean(np.abs(ey[es]-Y_SLICE)):.1f} m")

    times = [int(np.argmin(np.abs(hours - h))) for h in HOURS]

    cpuX = nc.Dataset(os.path.join(CPU, "baroclinicForceX_1.nc"))
    gpuX = nc.Dataset(os.path.join(GPU, "baroclinicForceX_1.nc"))
    cpuZ = nc.Dataset(os.path.join(CPU, "zCoordinates_1.nc"))
    gpuZ = nc.Dataset(os.path.join(GPU, "zCoordinates_1.nc"))
    fC = cpuX["baroclinicForceX"]
    fG = gpuX["baroclinicForceX"]
    zC = cpuZ["zCoordinates"]
    zG = gpuZ["zCoordinates"]
    nlev = fC.shape[-1]

    panels = []
    vmaxAbs = None
    for it in times:
        zc = 0.5 * (np.asarray(zC[it, n1, :]) + np.asarray(zC[it, n2, :]))
        zg = 0.5 * (np.asarray(zG[it, n1, :]) + np.asarray(zG[it, n2, :]))
        fc = np.asarray(fC[it, es, :])
        fg = np.asarray(fG[it, es, :])
        wet = np.arange(nlev)[None, :] >= (botSide[:, None] - 1)
        wet &= (np.abs(zc) < FILL) & (np.abs(zg) < FILL)
        wet &= (np.abs(fc) < FILL) & (np.abs(fg) < FILL)
        fc = np.where(wet, fc, np.nan)
        fg = np.where(wet, fg, np.nan)
        zc = np.where(wet, zc, np.nan)
        zg = np.where(wet, zg, np.nan)
        dd = fg - fc
        X = np.repeat(xs[:, None], nlev, axis=1) / 1000.0
        panels.append((X, zc, zg, fc, fg, dd))
        for a in (fc, fg):
            amax = np.nanmax(np.abs(a))
            vmaxAbs = amax if vmaxAbs is None else max(vmaxAbs, amax)

    pad = 0.02 * vmaxAbs if vmaxAbs > 0 else 1.0e-6
    vmaxAbs = vmaxAbs + pad
    dmax = max(np.nanmax(np.abs(p[5])) for p in panels)
    dmax = max(float(dmax), 1.0e-12)

    fig, axes = plt.subplots(len(times), 3, figsize=(14, 3.2 * len(times)),
                             sharex=True, sharey=True, squeeze=False)
    titles = ("CPU Fx", "GPU Fx", "GPU - CPU")
    mappables = [None, None, None]
    for ir, it in enumerate(times):
        X, zc, zg, fc, fg, dd = panels[ir]
        fields = ((fc, zc, "RdBu_r", dict(vmin=-vmaxAbs, vmax=vmaxAbs)),
                  (fg, zg, "RdBu_r", dict(vmin=-vmaxAbs, vmax=vmaxAbs)),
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

    fig.colorbar(mappables[0], ax=axes[:, 0], fraction=0.03, pad=0.02, label="m/s^2")
    fig.colorbar(mappables[1], ax=axes[:, 1], fraction=0.03, pad=0.02, label="m/s^2")
    fig.colorbar(mappables[2], ax=axes[:, 2], fraction=0.03, pad=0.02, label="m/s^2")
    fig.suptitle(f"RUN08a baroclinicForceX xz slice at y ≈ {Y_SLICE/1000.0:.0f} km")
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    path = os.path.join(OUT, "compareRUN08a_bcc_xz.png")
    fig.savefig(path, dpi=130)
    print("wrote", path)
    print(f"|Fx| range [0, {vmaxAbs:.4e}], max|GPU-CPU|={dmax:.4e}")

    for ds in (cpuX, gpuX, cpuZ, gpuZ):
        ds.close()


if __name__ == "__main__":
    main()
