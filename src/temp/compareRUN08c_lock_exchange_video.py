"""RUN08c lock-exchange video: CPU | GPU | GPU-CPU salinity xz at y ~ 10 km."""

import os
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import imageio.v2 as imageio

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
OUT = os.path.dirname(os.path.abspath(__file__))
Y_SLICE = 10000.0
FILL = 1.0e20
DX = 200.0
Y_TOL = 250.0
FPS = 4
LEVELS = 20


def pickSliceNodes(x, y):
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
    return np.asarray(ns), np.asarray(xs)


def frameFields(sC, sG, zC, zG, bot, ns, xs, it, nlev):
    zc = np.asarray(zC[it, ns, :])
    zg = np.asarray(zG[it, ns, :])
    sc = np.asarray(sC[it, ns, :])
    sg = np.asarray(sG[it, ns, :])
    wet = np.arange(nlev)[None, :] >= (bot[ns][:, None] - 1)
    wet &= (np.abs(zc) < FILL) & (np.abs(zg) < FILL)
    wet &= (np.abs(sc) < FILL) & (np.abs(sg) < FILL)
    sc = np.where(wet, sc, np.nan)
    sg = np.where(wet, sg, np.nan)
    zc = np.where(wet, zc, np.nan)
    X = np.repeat(xs[:, None], nlev, axis=1) / 1000.0
    return X, zc, sc, sg, sg - sc


def main():
    cpu2d = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    x = np.asarray(cpu2d["SCHISM_hgrid_node_x"][:])
    y = np.asarray(cpu2d["SCHISM_hgrid_node_y"][:])
    bot = np.asarray(cpu2d["bottom_index_node"][:])
    hours = np.asarray(cpu2d["time"][:]) / 3600.0
    cpu2d.close()

    ns, xs = pickSliceNodes(x, y)
    print(f"slice y~{Y_SLICE}: {len(ns)} nodes")

    cpuS = nc.Dataset(os.path.join(CPU, "salinity_1.nc"))
    gpuS = nc.Dataset(os.path.join(GPU, "salinity_1.nc"))
    cpuZ = nc.Dataset(os.path.join(CPU, "zCoordinates_1.nc"))
    gpuZ = nc.Dataset(os.path.join(GPU, "zCoordinates_1.nc"))
    sC, sG = cpuS["salinity"], gpuS["salinity"]
    zC, zG = cpuZ["zCoordinates"], gpuZ["zCoordinates"]
    nt, _, nlev = sC.shape
    assert nt == len(hours)

    # fixed color limits from all dumps
    vmin, vmax, dmax = None, None, 0.0
    for it in range(nt):
        _, _, sc, sg, dd = frameFields(sC, sG, zC, zG, bot, ns, xs, it, nlev)
        for a in (sc, sg):
            lo, hi = np.nanmin(a), np.nanmax(a)
            vmin = lo if vmin is None else min(vmin, lo)
            vmax = hi if vmax is None else max(vmax, hi)
        dmax = max(dmax, float(np.nanmax(np.abs(dd))))
    pad = 0.02 * (vmax - vmin) if vmax > vmin else 0.1
    vmin -= pad
    vmax += pad
    dmax = max(dmax, 1.0e-6)
    print(f"S [{vmin:.3f}, {vmax:.3f}], max|dS|={dmax:.4e}, nt={nt}")

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), sharex=True, sharey=True,
                             layout="constrained")
    titles = ("CPU", "GPU", "GPU − CPU")
    xlim = (xs.min() / 1000.0, xs.max() / 1000.0)
    pcmS = pcmD = None

    # first frame + colorbars
    X, zc, sc, sg, dd = frameFields(sC, sG, zC, zG, bot, ns, xs, 0, nlev)
    m = np.isfinite(sc) & np.isfinite(zc)
    pcmS = axes[0].tricontourf(X[m], zc[m], sc[m], levels=LEVELS, cmap="viridis",
                               vmin=vmin, vmax=vmax)
    axes[1].tricontourf(X[m], zc[m], sg[m], levels=LEVELS, cmap="viridis",
                        vmin=vmin, vmax=vmax)
    md = np.isfinite(dd) & np.isfinite(zc)
    pcmD = axes[2].tricontourf(X[md], zc[md], dd[md], levels=LEVELS, cmap="coolwarm",
                               norm=TwoSlopeNorm(vcenter=0.0, vmin=-dmax, vmax=dmax))
    for ic, ax in enumerate(axes):
        ax.set_title(titles[ic])
        ax.set_xlim(*xlim)
        ax.set_xlabel("x (km)")
    axes[0].set_ylabel("z (m)")
    fig.colorbar(pcmS, ax=axes[:2], location="bottom", shrink=0.9, pad=0.02,
                 aspect=40, label="S (PSU)")
    fig.colorbar(pcmD, ax=axes[2], location="bottom", shrink=0.9, pad=0.02,
                 aspect=20, label="ΔS (PSU)")
    title = fig.suptitle("")

    outPath = os.path.join(OUT, "compareRUN08c_lock_exchange.mp4")
    frames = []
    dpi = 120

    for it in range(nt):
        for ax in axes:
            ax.cla()
        X, zc, sc, sg, dd = frameFields(sC, sG, zC, zG, bot, ns, xs, it, nlev)
        m = np.isfinite(sc) & np.isfinite(zc)
        axes[0].tricontourf(X[m], zc[m], sc[m], levels=LEVELS, cmap="viridis",
                            vmin=vmin, vmax=vmax)
        axes[1].tricontourf(X[m], zc[m], sg[m], levels=LEVELS, cmap="viridis",
                            vmin=vmin, vmax=vmax)
        md = np.isfinite(dd) & np.isfinite(zc)
        axes[2].tricontourf(X[md], zc[md], dd[md], levels=LEVELS, cmap="coolwarm",
                            norm=TwoSlopeNorm(vcenter=0.0, vmin=-dmax, vmax=dmax))
        for ic, ax in enumerate(axes):
            ax.set_title(titles[ic])
            ax.set_xlim(*xlim)
            ax.set_xlabel("x (km)")
        axes[0].set_ylabel("z (m)")
        title.set_text(
            f"RUN08c lock exchange  y ≈ {Y_SLICE/1000.0:.0f} km   t = {hours[it]:.2f} h"
        )
        fig.canvas.draw()
        rgba = np.asarray(fig.canvas.buffer_rgba())
        frames.append(rgba[:, :, :3].copy())
        if it % 8 == 0 or it == nt - 1:
            print(f"  frame {it+1}/{nt}  t={hours[it]:.2f} h")

    for ds in (cpuS, gpuS, cpuZ, gpuZ):
        ds.close()
    plt.close(fig)

    imageio.mimwrite(outPath, frames, fps=FPS, codec="libx264", quality=8)
    print("wrote", outPath, f"({len(frames)} frames @ {FPS} fps)")


if __name__ == "__main__":
    main()
