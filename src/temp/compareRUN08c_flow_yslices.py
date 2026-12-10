"""RUN08c Δu xz slices at wall (y=0) and center (y=10 km)."""

import os
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
OUT = os.path.dirname(os.path.abspath(__file__))
FILL = 1.0e20
DX = 200.0
Y_TOL = 250.0
# boundary, mid, opposite wall
Y_SLICES = (0.0, 10000.0, 20000.0)
Y_LABELS = ("y = 0 (S wall)", "y = 10 km (center)", "y = 20 km (N wall)")
HOURS = (1.0, 6.0, 12.0)


def pickNodes(x, y, y0):
    idx = np.where(np.abs(y - y0) <= Y_TOL)[0]
    if idx.size < 20:
        idx = np.argsort(np.abs(y - y0))[:400]
    order = idx[np.argsort(x[idx])]
    xs, ns = [], []
    last = -1e99
    for n in order:
        if x[n] - last >= DX:
            xs.append(x[n])
            ns.append(n)
            last = x[n]
    return np.asarray(ns), np.asarray(xs) / 1000.0


def main():
    c2 = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    x = np.asarray(c2["SCHISM_hgrid_node_x"][:], dtype=np.float64)
    y = np.asarray(c2["SCHISM_hgrid_node_y"][:], dtype=np.float64)
    bot = np.asarray(c2["bottom_index_node"][:])
    hours = np.asarray(c2["time"][:]) / 3600.0
    c2.close()

    slices = []
    for y0, lab in zip(Y_SLICES, Y_LABELS):
        ns, xs = pickNodes(x, y, y0)
        meanDy = float(np.mean(np.abs(y[ns] - y0)))
        print(f"{lab}: {len(ns)} nodes, mean |y-y0|={meanDy:.1f} m")
        slices.append((ns, xs, lab))

    cu = nc.Dataset(os.path.join(CPU, "horizontalVelX_1.nc"))
    gu = nc.Dataset(os.path.join(GPU, "horizontalVelX_1.nc"))
    cz = nc.Dataset(os.path.join(CPU, "zCoordinates_1.nc"))
    uC, uG = cu["horizontalVelX"], gu["horizontalVelX"]
    zC = cz["zCoordinates"]
    nlev = uC.shape[-1]
    times = [int(np.argmin(np.abs(hours - h))) for h in HOURS]

    # shared Δu color scale from all panels at last time
    dmax = 0.0
    for ns, xs, _ in slices:
        it = times[-1]
        uc = np.asarray(uC[it, ns, :])
        ug = np.asarray(uG[it, ns, :])
        zc = np.asarray(zC[it, ns, :])
        wet = np.arange(nlev)[None, :] >= (bot[ns, None] - 1)
        wet &= (np.abs(uc) < FILL) & (np.abs(ug) < FILL) & (np.abs(zc) < FILL)
        d = np.where(wet, ug - uc, np.nan)
        dmax = max(dmax, float(np.nanpercentile(np.abs(d), 99)))
    dmax = max(dmax, 1e-4)

    nrows = len(slices)
    ncols = len(times)
    fig, axes = plt.subplots(nrows, ncols, figsize=(12.5, 3.1 * nrows),
                             sharex=True, sharey=True, squeeze=False,
                             layout="constrained")

    for ir, (ns, xs, lab) in enumerate(slices):
        for ic, it in enumerate(times):
            h = hours[it]
            uc = np.asarray(uC[it, ns, :])
            ug = np.asarray(uG[it, ns, :])
            zc = np.asarray(zC[it, ns, :])
            wet = np.arange(nlev)[None, :] >= (bot[ns, None] - 1)
            wet &= (np.abs(uc) < FILL) & (np.abs(ug) < FILL) & (np.abs(zc) < FILL)
            du = np.where(wet, ug - uc, np.nan)
            zz = np.where(wet, zc, np.nan)
            X = np.repeat(xs[:, None], nlev, axis=1)

            ax = axes[ir, ic]
            m = np.isfinite(du) & np.isfinite(zz)
            pcm = ax.tricontourf(
                X[m], zz[m], du[m], levels=21, cmap="RdBu_r",
                norm=TwoSlopeNorm(vcenter=0.0, vmin=-dmax, vmax=dmax),
            )
            if ir == 0:
                ax.set_title(f"t = {h:.0f} h")
            if ic == 0:
                ax.set_ylabel(f"{lab}\nz (m)")
            if ir == nrows - 1:
                ax.set_xlabel("x (km)")
            ax.set_xlim(xs.min(), xs.max())

            print(f"{lab} t={h:.0f}h  max|Δu|={np.nanmax(np.abs(du)):.3e}")

    fig.colorbar(pcm, ax=axes, location="right", shrink=0.85, pad=0.02,
                 label="Δu = GPU − CPU (m/s)")
    fig.suptitle("RUN08c horizontal velocity difference on xz slices")

    out = os.path.join(OUT, "compareRUN08c_flow_yslices.png")
    fig.savefig(out, dpi=140)
    print("wrote", out)
    cu.close(); gu.close(); cz.close()


if __name__ == "__main__":
    main()
