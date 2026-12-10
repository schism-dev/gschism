"""RUN08c: CPU vs GPU flow field (eta, u, v, w) over time."""

import os
import numpy as np
import netCDF4 as nc

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
FILL = 1.0e20


def wetMask(bot, nlev):
    return np.arange(nlev)[None, :] >= (bot[:, None] - 1)


def stats(a, b, m):
    d = np.where(m, b - a, np.nan)
    ad = np.abs(d)
    return {
        "maxAbs": float(np.nanmax(ad)),
        "meanAbs": float(np.nanmean(ad)),
        "rms": float(np.sqrt(np.nanmean(d * d))),
        "maxCpu": float(np.nanmax(np.abs(np.where(m, a, np.nan)))),
        "maxGpu": float(np.nanmax(np.abs(np.where(m, b, np.nan)))),
        "bias": float(np.nanmean(d)),
    }


def printStats(label, s):
    print(f"  {label:4s}  max|d|={s['maxAbs']:.4e}  rms={s['rms']:.4e}  "
          f"mean|d|={s['meanAbs']:.4e}  bias={s['bias']:+.4e}  "
          f"max|CPU|={s['maxCpu']:.4e}  max|GPU|={s['maxGpu']:.4e}")


def main():
    c2 = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    g2 = nc.Dataset(os.path.join(GPU, "out2d_1.nc"))
    bot = np.asarray(c2["bottom_index_node"][:])
    x = np.asarray(c2["SCHISM_hgrid_node_x"][:])
    y = np.asarray(c2["SCHISM_hgrid_node_y"][:])
    hours = np.asarray(c2["time"][:]) / 3600.0
    elevC = c2["elevation"]
    elevG = g2["elevation"]
    print(f"times: n={len(hours)} last={hours[-1]:.2f}h  nodes={len(bot)}")

    cu = nc.Dataset(os.path.join(CPU, "horizontalVelX_1.nc"))
    gu = nc.Dataset(os.path.join(GPU, "horizontalVelX_1.nc"))
    cv = nc.Dataset(os.path.join(CPU, "horizontalVelY_1.nc"))
    gv = nc.Dataset(os.path.join(GPU, "horizontalVelY_1.nc"))
    cw = nc.Dataset(os.path.join(CPU, "verticalVelocity_1.nc"))
    gw = nc.Dataset(os.path.join(GPU, "verticalVelocity_1.nc"))
    uC, uG = cu["horizontalVelX"], gu["horizontalVelX"]
    vC, vG = cv["horizontalVelY"], gv["horizontalVelY"]
    wC, wG = cw["verticalVelocity"], gw["verticalVelocity"]
    nlev = uC.shape[-1]
    wet = wetMask(bot, nlev)

    # Elevation domain stats (volume proxy: mean eta)
    print("\n=== elevation ===")
    for h in (0.25, 1.0, 3.0, 6.0, 9.0, 12.0):
        it = int(np.argmin(np.abs(hours - h)))
        a = np.asarray(elevC[it], dtype=np.float64)
        b = np.asarray(elevG[it], dtype=np.float64)
        m = (np.abs(a) < FILL) & (np.abs(b) < FILL)
        s = stats(a, b, m)
        print(f"t={hours[it]:5.2f}h  meanCPU={a[m].mean():+.4e}  meanGPU={b[m].mean():+.4e}  "
              f"dMean={b[m].mean()-a[m].mean():+.4e}  "
              f"max|d|={s['maxAbs']:.4e}  rms={s['rms']:.4e}")

    # 3D velocity global diffs
    print("\n=== u, v, w (wet nodes/levels) ===")
    worst = {k: (-1.0, -1, None) for k in ("u", "v", "w", "speed")}
    for h in (0.25, 1.0, 3.0, 6.0, 9.0, 12.0):
        it = int(np.argmin(np.abs(hours - h)))
        print(f"\nt={hours[it]:.2f}h")
        fields = {
            "u": (np.asarray(uC[it]), np.asarray(uG[it])),
            "v": (np.asarray(vC[it]), np.asarray(vG[it])),
            "w": (np.asarray(wC[it]), np.asarray(wG[it])),
        }
        for name, (a, b) in fields.items():
            m = wet & (np.abs(a) < FILL) & (np.abs(b) < FILL)
            s = stats(a, b, m)
            printStats(name, s)
            if s["maxAbs"] > worst[name][0]:
                flat = np.where(m, np.abs(b - a), -1.0)
                ii = int(np.argmax(flat))
                inode, k = np.unravel_index(ii, flat.shape)
                worst[name] = (s["maxAbs"], it, (inode, k, a[inode, k], b[inode, k],
                                                 x[inode], y[inode]))

        aU, bU = fields["u"]
        aV, bV = fields["v"]
        spC = np.hypot(aU, aV)
        spG = np.hypot(bU, bV)
        m = wet & (np.abs(aU) < FILL) & (np.abs(bU) < FILL)
        s = stats(spC, spG, m)
        printStats("|uv|", s)
        if s["maxAbs"] > worst["speed"][0]:
            flat = np.where(m, np.abs(spG - spC), -1.0)
            ii = int(np.argmax(flat))
            inode, k = np.unravel_index(ii, flat.shape)
            worst["speed"] = (s["maxAbs"], it, (inode, k, spC[inode, k], spG[inode, k],
                                                x[inode], y[inode]))

    print("\n=== worst point (over listed times) ===")
    for name, (mx, it, info) in worst.items():
        if info is None:
            continue
        inode, k, cval, gval, xi, yi = info
        print(f"  {name:5s} max|d|={mx:.4e} at t={hours[it]:.2f}h "
              f"node={inode} k={k} x={xi:.1f} y={yi:.1f} "
              f"CPU={cval:.4e} GPU={gval:.4e}")

    # Depth-mean u along mid-channel y~10km at a few times
    print("\n=== depth-mean u along y~10km (front transect) ===")
    mid = np.where(np.abs(y - 10000.0) <= 250.0)[0]
    order = mid[np.argsort(x[mid])]
    xs, last = [], -1e99
    ns = []
    for i in order:
        if x[i] - last >= 200.0:
            ns.append(i)
            xs.append(x[i])
            last = x[i]
    ns = np.asarray(ns)
    xs = np.asarray(xs)
    for h in (1.0, 6.0, 12.0):
        it = int(np.argmin(np.abs(hours - h)))
        a = np.asarray(uC[it, ns, :])
        b = np.asarray(uG[it, ns, :])
        m = (np.arange(nlev)[None, :] >= (bot[ns, None] - 1))
        m &= (np.abs(a) < FILL) & (np.abs(b) < FILL)
        # depth-mean where wet
        umC = np.nanmean(np.where(m, a, np.nan), axis=1)
        umG = np.nanmean(np.where(m, b, np.nan), axis=1)
        d = umG - umC
        ii = int(np.nanargmax(np.abs(d)))
        print(f"t={hours[it]:.1f}h  max|d um|={np.nanmax(np.abs(d)):.4e} at x={xs[ii]/1e3:.2f}km  "
              f"umCPU={umC[ii]:.4e} umGPU={umG[ii]:.4e}  "
              f"rms(dum)={np.sqrt(np.nanmean(d*d)):.4e}")

    c2.close(); g2.close()
    cu.close(); gu.close(); cv.close(); gv.close(); cw.close(); gw.close()


if __name__ == "__main__":
    main()
