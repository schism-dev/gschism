"""RUN07b CPU vs GPU: salt/density xz slices + surface Delta-u map (same style as RUN08b)."""

import os
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.tri import Triangulation

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN07b"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
OUT = os.path.dirname(os.path.abspath(__file__))
Y_SLICE = 10000.0
HOURS = (3.0, 6.0, 9.0, 12.0)
FILL = 1.0e20
DX = 200.0
Y_TOL = 250.0


def midChannelNodes(x, y):
    idx = np.where(np.abs(y - Y_SLICE) <= Y_TOL)[0]
    if idx.size < 50:
        idx = np.argsort(np.abs(y - Y_SLICE))[:400]
    order = idx[np.argsort(x[idx])]
    xs, ns = [], []
    last = -1.0e99
    for n in order:
        if x[n] - last >= DX:
            xs.append(x[n])
            ns.append(n)
            last = x[n]
    return np.asarray(ns), np.asarray(xs)


def xzPanels(fname, vname, bot, ns, xs, times, hours):
    cpuV = nc.Dataset(os.path.join(CPU, fname))
    gpuV = nc.Dataset(os.path.join(GPU, fname))
    cpuZ = nc.Dataset(os.path.join(CPU, "zCoordinates_1.nc"))
    gpuZ = nc.Dataset(os.path.join(GPU, "zCoordinates_1.nc"))
    vc, vg = cpuV[vname], gpuV[vname]
    zC, zG = cpuZ["zCoordinates"], gpuZ["zCoordinates"]
    nlev = vc.shape[-1]
    panels = []
    vmin = vmax = None
    for it in times:
        zc = np.asarray(zC[it, ns, :])
        zg = np.asarray(zG[it, ns, :])
        ac = np.asarray(vc[it, ns, :])
        ag = np.asarray(vg[it, ns, :])
        wet = np.arange(nlev)[None, :] >= (bot[ns][:, None] - 1)
        wet &= (np.abs(zc) < FILL) & (np.abs(zg) < FILL)
        wet &= (np.abs(ac) < FILL) & (np.abs(ag) < FILL)
        ac = np.where(wet, ac, np.nan)
        ag = np.where(wet, ag, np.nan)
        zc = np.where(wet, zc, np.nan)
        zg = np.where(wet, zg, np.nan)
        dd = ag - ac
        X = np.repeat(xs[:, None], nlev, axis=1) / 1000.0
        panels.append((X, zc, zg, ac, ag, dd, hours[it]))
        for a in (ac, ag):
            lo, hi = np.nanmin(a), np.nanmax(a)
            vmin = lo if vmin is None else min(vmin, lo)
            vmax = hi if vmax is None else max(vmax, hi)
    cpuV.close()
    gpuV.close()
    cpuZ.close()
    gpuZ.close()
    pad = 0.02 * (vmax - vmin) if vmax > vmin else 0.1
    return panels, vmin - pad, vmax + pad


def saveXz(panels, vmin, vmax, titles, outName, cbarLabel):
    dmax = max(np.nanmax(np.abs(p[5])) for p in panels)
    dmax = max(float(dmax), 1.0e-6)
    fig, axes = plt.subplots(len(panels), 3, figsize=(15, 3.2 * len(panels)),
                             sharex=True, sharey=True, squeeze=False,
                             layout="constrained")
    mappables = [None, None, None]
    colTitles = (titles[0], titles[1], "GPU - CPU")
    for ir, (X, zc, zg, ac, ag, dd, h) in enumerate(panels):
        fields = ((ac, zc, "viridis", dict(vmin=vmin, vmax=vmax)),
                  (ag, zg, "viridis", dict(vmin=vmin, vmax=vmax)),
                  (dd, zc, "coolwarm",
                   dict(norm=TwoSlopeNorm(vcenter=0.0, vmin=-dmax, vmax=dmax))))
        for ic, ((field, zz, cmap, clim), title) in enumerate(zip(fields, colTitles)):
            a = axes[ir, ic]
            m = np.isfinite(field) & np.isfinite(zz)
            pcm = a.tricontourf(X[m], zz[m], field[m], levels=20, cmap=cmap, **clim)
            mappables[ic] = pcm
            if ir == 0:
                a.set_title(title)
            if ic == 0:
                a.set_ylabel(f"t = {h:.0f} h\nz (m)")
            if ir == len(panels) - 1:
                a.set_xlabel("x (km)")
            a.text(0.02, 0.98, f"max|d|={np.nanmax(np.abs(dd)):.2e}",
                   transform=a.transAxes, va="top", fontsize=8)
    for ic, label in enumerate((cbarLabel, cbarLabel, "GPU-CPU")):
        fig.colorbar(mappables[ic], ax=axes[:, ic], fraction=0.03, pad=0.02, label=label)
    path = os.path.join(OUT, outName)
    fig.savefig(path, dpi=120)
    plt.close(fig)
    print("wrote", path)


def saveFlow(x, y, bot, faces, hours, ns, xs):
    tris = []
    for f in faces:
        nd = f[f > 0] - 1
        if nd.size == 3:
            tris.append(nd)
        elif nd.size == 4:
            tris.append(nd[[0, 1, 2]])
            tris.append(nd[[0, 2, 3]])
    tri = Triangulation(x / 1000.0, y / 1000.0, np.asarray(tris))

    cu = nc.Dataset(os.path.join(CPU, "horizontalVelX_1.nc"))
    gu = nc.Dataset(os.path.join(GPU, "horizontalVelX_1.nc"))
    cz = nc.Dataset(os.path.join(CPU, "zCoordinates_1.nc"))
    uC, uG = cu["horizontalVelX"], gu["horizontalVelX"]
    zC = cz["zCoordinates"]
    nlev = uC.shape[-1]
    kSurf = nlev - 1
    flowHours = (3.0, 6.0, 12.0)
    times = [int(np.argmin(np.abs(hours - h))) for h in flowHours]

    itLast = times[-1]
    aS = np.asarray(uC[itLast, :, kSurf])
    bS = np.asarray(uG[itLast, :, kSurf])
    mSurf = (np.abs(aS) < FILL) & (np.abs(bS) < FILL)
    climMap = max(np.nanpercentile(np.abs(np.where(mSurf, bS - aS, np.nan)), 99), 1e-4)

    fig, axes = plt.subplots(3, 3, figsize=(12.5, 9.5), constrained_layout=True)
    xsKm = xs / 1000.0
    for col, it in enumerate(times):
        h = hours[it]
        aS = np.asarray(uC[it, :, kSurf])
        bS = np.asarray(uG[it, :, kSurf])
        m = (np.abs(aS) < FILL) & (np.abs(bS) < FILL)
        du = np.where(m, bS - aS, np.nan)

        ax = axes[0, col]
        tcf = ax.tripcolor(tri, du, shading="gouraud", cmap="RdBu_r",
                           norm=TwoSlopeNorm(vcenter=0.0, vmin=-climMap, vmax=climMap))
        ax.set_aspect("equal")
        ax.set_title(f"surface Du (GPU-CPU)  t={h:.0f} h")
        ax.set_xlabel("x (km)")
        if col == 0:
            ax.set_ylabel("y (km)")
        fig.colorbar(tcf, ax=ax, fraction=0.046, pad=0.04, label="m/s")

        uc = np.asarray(uC[it, ns, :])
        ug = np.asarray(uG[it, ns, :])
        zc = np.asarray(zC[it, ns, :])
        wet = np.arange(nlev)[None, :] >= (bot[ns, None] - 1)
        wet &= (np.abs(uc) < FILL) & (np.abs(ug) < FILL) & (np.abs(zc) < FILL)
        uc = np.where(wet, uc, np.nan)
        ug = np.where(wet, ug, np.nan)
        zc = np.where(wet, zc, np.nan)
        duXZ = ug - uc
        X = np.repeat(xsKm[:, None], nlev, axis=1)
        climU = max(np.nanmax(np.abs(np.concatenate([uc[wet], ug[wet]]))), 1e-4)
        climD = max(np.nanmax(np.abs(duXZ[wet])), 1e-6)

        ax = axes[1, col]
        m = np.isfinite(uc) & np.isfinite(zc)
        pcm = ax.tricontourf(X[m], zc[m], uc[m], levels=20, cmap="RdBu_r",
                             norm=TwoSlopeNorm(vcenter=0.0, vmin=-climU, vmax=climU))
        ax.set_title(f"CPU u  t={h:.0f} h")
        if col == 0:
            ax.set_ylabel("z (m)")
        fig.colorbar(pcm, ax=ax, fraction=0.046, pad=0.04, label="m/s")

        ax = axes[2, col]
        m = np.isfinite(duXZ) & np.isfinite(zc)
        pcm = ax.tricontourf(X[m], zc[m], duXZ[m], levels=20, cmap="RdBu_r",
                             norm=TwoSlopeNorm(vcenter=0.0, vmin=-climD, vmax=climD))
        ax.set_title(f"Du xz  max|d|={np.nanmax(np.abs(duXZ)):.2e}")
        ax.set_xlabel("x (km)")
        if col == 0:
            ax.set_ylabel("z (m)")
        fig.colorbar(pcm, ax=ax, fraction=0.046, pad=0.04, label="m/s")

    cu.close()
    gu.close()
    cz.close()
    path = os.path.join(OUT, "compareRUN07b_flow.png")
    fig.savefig(path, dpi=120)
    plt.close(fig)
    print("wrote", path)


def main():
    c2 = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    x = np.asarray(c2["SCHISM_hgrid_node_x"][:])
    y = np.asarray(c2["SCHISM_hgrid_node_y"][:])
    bot = np.asarray(c2["bottom_index_node"][:])
    faces = np.asarray(c2["SCHISM_hgrid_face_nodes"][:])
    hours = np.asarray(c2["time"][:]) / 3600.0
    c2.close()

    ns, xs = midChannelNodes(x, y)
    print(f"slice y~{Y_SLICE}: {len(ns)} nodes, mean |y-Y|={np.mean(np.abs(y[ns]-Y_SLICE)):.1f} m")
    times = [int(np.argmin(np.abs(hours - h))) for h in HOURS]

    panels, vmin, vmax = xzPanels("salinity_1.nc", "salinity", bot, ns, xs, times, hours)
    saveXz(panels, vmin, vmax, ("CPU salinity", "GPU salinity"),
           "compareRUN07b_salt_xz.png", "salinity")

    panels, vmin, vmax = xzPanels("waterDensity_1.nc", "waterDensity", bot, ns, xs, times, hours)
    saveXz(panels, vmin, vmax, ("CPU density", "GPU density"),
           "compareRUN07b_density_xz.png", "kg/m^3")

    saveFlow(x, y, bot, faces, hours, ns, xs)


if __name__ == "__main__":
    main()
