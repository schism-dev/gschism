"""Compare baroclinicForce at sides: CPU vs GPU along y~10km slice."""

import os
import numpy as np
import netCDF4 as nc

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08a"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
Y_SLICE = 10000.0
DX = 200.0
Y_TOL = 250.0
FILL = 1.0e20
HOURS = (3.0, 6.0, 12.0)


def main():
    c2 = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    ex = np.asarray(c2["SCHISM_hgrid_edge_x"][:])
    ey = np.asarray(c2["SCHISM_hgrid_edge_y"][:])
    en = np.asarray(c2["SCHISM_hgrid_edge_nodes"][:]) - 1
    bot = np.asarray(c2["bottom_index_node"][:])
    hours = np.asarray(c2["time"][:]) / 3600.0
    c2.close()

    idx = np.where(np.abs(ey - Y_SLICE) <= Y_TOL)[0]
    order = idx[np.argsort(ex[idx])]
    es, last = [], -1.0e99
    for e in order:
        if ex[e] - last >= DX:
            es.append(e)
            last = ex[e]
    es = np.asarray(es)
    xs, ys = ex[es], ey[es]
    n1, n2 = en[es, 0], en[es, 1]
    botSide = np.maximum(bot[n1], bot[n2])

    cx = nc.Dataset(os.path.join(CPU, "baroclinicForceX_1.nc"))
    cy = nc.Dataset(os.path.join(CPU, "baroclinicForceY_1.nc"))
    gx = nc.Dataset(os.path.join(GPU, "baroclinicForceX_1.nc"))
    gy = nc.Dataset(os.path.join(GPU, "baroclinicForceY_1.nc"))
    cz = nc.Dataset(os.path.join(CPU, "zCoordinates_1.nc"))
    nlev = cx["baroclinicForceX"].shape[-1]

    for h in HOURS:
        it = int(np.argmin(np.abs(hours - h)))
        fc = np.asarray(cx["baroclinicForceX"][it, es, :])
        fg = np.asarray(gx["baroclinicForceX"][it, es, :])
        yc = np.asarray(cy["baroclinicForceY"][it, es, :])
        yg = np.asarray(gy["baroclinicForceY"][it, es, :])
        zc = 0.5 * (np.asarray(cz["zCoordinates"][it, n1, :]) +
                    np.asarray(cz["zCoordinates"][it, n2, :]))
        wet = np.arange(nlev)[None, :] >= (botSide[:, None] - 1)
        wet &= (np.abs(fc) < FILL) & (np.abs(fg) < FILL)
        wet &= (np.abs(yc) < FILL) & (np.abs(yg) < FILL) & (np.abs(zc) < FILL)
        dx = np.where(wet, fg - fc, np.nan)
        dy = np.where(wet, yg - yc, np.nan)
        sideMax = np.nanmax(np.abs(dx), axis=1)

        print(f"======== t={hours[it]:.1f}h  ({len(es)} sides, y~{Y_SLICE/1e3:.0f}km) ========")
        hdr = (f"{'side':>6} {'x(km)':>7} {'y(km)':>7} {'bot':>4} "
               f"{'max|dFx|':>11} {'max|dFy|':>11} {'lev':>4} {'z':>8} "
               f"{'FxCPU':>12} {'FxGPU':>12}")
        print(hdr)
        worst = np.argsort(-np.nan_to_num(sideMax))[:8]
        for ii in worst:
            k = int(np.nanargmax(np.abs(dx[ii])))
            print(f"{es[ii]:6d} {xs[ii]/1e3:7.2f} {ys[ii]/1e3:7.2f} {botSide[ii]:4d} "
                  f"{abs(dx[ii, k]):11.4e} {np.nanmax(np.abs(dy[ii])):11.4e} "
                  f"{k:4d} {zc[ii, k]:8.2f} {fc[ii, k]:12.4e} {fg[ii, k]:12.4e}")

        ii = int(worst[0])
        print(f"--- full column side {es[ii]}  x={xs[ii]/1e3:.2f} km ---")
        print(f"{'lev':>4} {'z':>8} {'FxCPU':>12} {'FxGPU':>12} {'dFx':>12} "
              f"{'FyCPU':>12} {'FyGPU':>12} {'dFy':>12}")
        for k in range(nlev):
            if not wet[ii, k]:
                continue
            print(f"{k:4d} {zc[ii, k]:8.2f} {fc[ii, k]:12.4e} {fg[ii, k]:12.4e} "
                  f"{dx[ii, k]:12.4e} {yc[ii, k]:12.4e} {yg[ii, k]:12.4e} {dy[ii, k]:12.4e}")
        print()

    for ds in (cx, cy, gx, gy, cz):
        ds.close()


if __name__ == "__main__":
    main()
