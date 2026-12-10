"""Detect y-variation of salinity front on GPU (and CPU) at every dump."""

import os
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
OUT = os.path.dirname(os.path.abspath(__file__))
FILL = 1.0e20
S_MID = 3.15  # front iso-salinity
WALL = 1000.0
NY = 41  # y bins across basin


def frontX(x, y, sbot, yEdges):
    """For each y-bin, median x where bottom S crosses S_MID (linear in x)."""
    yc = 0.5 * (yEdges[:-1] + yEdges[1:])
    xf = np.full(len(yc), np.nan)
    for j in range(len(yc)):
        m = (y >= yEdges[j]) & (y < yEdges[j + 1]) & np.isfinite(sbot)
        if m.sum() < 10:
            continue
        xx = x[m]
        ss = sbot[m]
        order = np.argsort(xx)
        xx, ss = xx[order], ss[order]
        # crossings of S_MID
        above = ss >= S_MID
        cross = np.where(above[:-1] != above[1:])[0]
        if cross.size == 0:
            continue
        # take leftmost crossing (upper front of lock exchange)
        i = cross[0]
        s0, s1 = ss[i], ss[i + 1]
        if s1 == s0:
            xf[j] = xx[i]
        else:
            xf[j] = xx[i] + (S_MID - s0) / (s1 - s0) * (xx[i + 1] - xx[i])
    return yc, xf


def yvarMetrics(yc, xf, ymin, ymax):
    """Wall vs center front-x difference and RMS along y."""
    wall = (yc - ymin <= WALL) | (ymax - yc <= WALL)
    ctr = np.abs(yc - 0.5 * (ymin + ymax)) <= 2000.0
    m = np.isfinite(xf)
    if m.sum() < 5:
        return np.nan, np.nan, np.nan, np.nan
    xMean = np.nanmean(xf[m])
    rms = np.sqrt(np.nanmean((xf[m] - xMean) ** 2))
    span = np.nanmax(xf[m]) - np.nanmin(xf[m])
    xWall = np.nanmean(xf[wall & m]) if np.any(wall & m) else np.nan
    xCtr = np.nanmean(xf[ctr & m]) if np.any(ctr & m) else np.nan
    return rms, span, xWall - xCtr, xCtr


def bottomS(s, bot):
    # bottom wet level = bot-1 (0-based)
    n = s.shape[0]
    out = np.empty(n)
    for i in range(n):
        k = int(bot[i] - 1)
        out[i] = s[i, k]
    return out


def series(pathSalt, x, y, bot, hours, yEdges, ymin, ymax):
    ds = nc.Dataset(pathSalt)
    s = ds["salinity"]
    nt = s.shape[0]
    rms = np.zeros(nt)
    span = np.zeros(nt)
    dWall = np.zeros(nt)
    xCtr = np.zeros(nt)
    # store a few front curves
    curves = {}
    for it in range(nt):
        sbot = bottomS(np.asarray(s[it]), bot)
        sbot = np.where(np.abs(sbot) < FILL, sbot, np.nan)
        yc, xf = frontX(x, y, sbot, yEdges)
        rms[it], span[it], dWall[it], xCtr[it] = yvarMetrics(yc, xf, ymin, ymax)
        if hours[it] in (0.25, 1.0, 3.0, 6.0, 12.0) or it in (0, 1, 2, 3, 4):
            curves[float(hours[it])] = (yc.copy(), xf.copy())
    ds.close()
    return rms, span, dWall, xCtr, curves


def main():
    c2 = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    x = np.asarray(c2["SCHISM_hgrid_node_x"][:])
    y = np.asarray(c2["SCHISM_hgrid_node_y"][:])
    bot = np.asarray(c2["bottom_index_node"][:])
    hours = np.asarray(c2["time"][:]) / 3600.0
    c2.close()
    ymin, ymax = float(y.min()), float(y.max())
    yEdges = np.linspace(ymin, ymax, NY + 1)

    print("GPU front y-variation (bottom S=3.15 iso):")
    print(f"{'t':>6} {'rms(m)':>10} {'span(m)':>10} {'xWall-xCtr':>12} {'xCtr(km)':>10}")
    gRms, gSpan, gDw, gXc, gCurves = series(
        os.path.join(GPU, "salinity_1.nc"), x, y, bot, hours, yEdges, ymin, ymax)
    cRms, cSpan, cDw, cXc, cCurves = series(
        os.path.join(CPU, "salinity_1.nc"), x, y, bot, hours, yEdges, ymin, ymax)

    for it in range(len(hours)):
        if it % 2 == 0 or hours[it] <= 1.0 or abs(gDw[it]) > 50:
            print(f"{hours[it]:6.2f} {gRms[it]:10.2f} {gSpan[it]:10.2f} "
                  f"{gDw[it]:12.2f} {gXc[it]/1e3:10.3f}   "
                  f"CPU: rms={cRms[it]:.2f} dWall={cDw[it]:.2f}")

    # first time GPU |xWall-xCtr| exceeds thresholds
    for thr in (20.0, 50.0, 100.0, 200.0):
        hit = np.where(np.abs(gDw) >= thr)[0]
        if hit.size:
            print(f"GPU |xWall-xCtr| >= {thr:.0f} m first at t={hours[hit[0]]:.2f}h "
                  f"(CPU then {cDw[hit[0]]:.2f} m)")
        else:
            print(f"GPU |xWall-xCtr| never >= {thr:.0f} m")

    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True, layout="constrained")
    axes[0].plot(hours, gRms, label="GPU rms")
    axes[0].plot(hours, cRms, label="CPU rms")
    axes[0].plot(hours, gSpan, label="GPU span", ls="--")
    axes[0].plot(hours, cSpan, label="CPU span", ls="--")
    axes[0].set_ylabel("front x variation (m)")
    axes[0].legend(ncol=2)
    axes[0].set_title("RUN08c bottom-front y-variation (iso S=3.15)")

    axes[1].plot(hours, gDw, label="GPU xWall−xCtr")
    axes[1].plot(hours, cDw, label="CPU xWall−xCtr")
    axes[1].axhline(0.0, color="k", lw=0.5)
    axes[1].set_xlabel("t (h)")
    axes[1].set_ylabel("m")
    axes[1].legend()

    path = os.path.join(OUT, "compareRUN08c_gpu_yvar.png")
    fig.savefig(path, dpi=130)
    print("wrote", path)

    # front curves early
    fig2, ax = plt.subplots(figsize=(6, 7), layout="constrained")
    for t in sorted(gCurves.keys()):
        yc, xf = gCurves[t]
        ax.plot(xf / 1000.0, yc / 1000.0, label=f"GPU {t:.2f}h")
    for t in (0.25, 3.0, 12.0):
        if t in cCurves:
            yc, xf = cCurves[t]
            ax.plot(xf / 1000.0, yc / 1000.0, ls="--", label=f"CPU {t:.2f}h")
    ax.set_xlabel("front x (km)")
    ax.set_ylabel("y (km)")
    ax.set_title("Front x(y) GPU solid / CPU dashed")
    ax.legend(fontsize=8)
    ax.set_aspect("equal")
    path2 = os.path.join(OUT, "compareRUN08c_gpu_front_xy.png")
    fig2.savefig(path2, dpi=130)
    print("wrote", path2)


if __name__ == "__main__":
    main()
