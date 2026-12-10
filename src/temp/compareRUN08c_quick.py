"""Quick CPU vs GPU compare for RUN08c (matched indvel/ishapiro)."""

import os
import numpy as np
import netCDF4 as nc

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
FILL = 1.0e20
Y = 10000.0
DX = 200.0


def openPair(name, var):
    c = nc.Dataset(os.path.join(CPU, name))
    g = nc.Dataset(os.path.join(GPU, name))
    return c, g, c[var], g[var]


def main():
    c2 = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    x = np.asarray(c2["SCHISM_hgrid_node_x"][:])
    y = np.asarray(c2["SCHISM_hgrid_node_y"][:])
    bot = np.asarray(c2["bottom_index_node"][:])
    ex = np.asarray(c2["SCHISM_hgrid_edge_x"][:])
    ey = np.asarray(c2["SCHISM_hgrid_edge_y"][:])
    hours = np.asarray(c2["time"][:]) / 3600.0
    c2.close()

    print(f"times: n={len(hours)} last={hours[-1]:.2f}h")
    print(f"config match: CPU param.out + GPU constants both indvel=0 ishapiro=1")

    # --- global 3D fields ---
    for label, fname, vname, loc in (
        ("salt", "salinity_1.nc", "salinity", "node"),
        ("rho", "waterDensity_1.nc", "waterDensity", "node"),
        ("u", "horizontalVelX_1.nc", "horizontalVelX", "node"),
        ("Fx", "baroclinicForceX_1.nc", "baroclinicForceX", "edge"),
        ("Fy", "baroclinicForceY_1.nc", "baroclinicForceY", "edge"),
    ):
        c, g, vc, vg = openPair(fname, vname)
        print(f"\n{label} shapes CPU={vc.shape} GPU={vg.shape}")
        for h in (0.25, 3.0, 6.0, 9.0, 12.0):
            if h > hours[-1] + 0.01:
                continue
            it = int(np.argmin(np.abs(hours - h)))
            a = np.asarray(vc[it])
            b = np.asarray(vg[it])
            m = (np.abs(a) < FILL) & (np.abs(b) < FILL)
            if loc == "node":
                nlev = a.shape[-1]
                wet = np.arange(nlev)[None, :] >= (bot[:, None] - 1)
                m &= wet
            d = np.where(m, b - a, np.nan)
            print(f"  t={hours[it]:.2f}h  max|d|={np.nanmax(np.abs(d)):.4e}  "
                  f"mean|d|={np.nanmean(np.abs(d)):.4e}  "
                  f"p95|d|={np.nanpercentile(np.abs(d), 95):.4e}  "
                  f"max|CPU|={np.nanmax(np.abs(a[m])):.4e}")
        c.close()
        g.close()

    # --- front sides on y~10km: worst Fx ---
    idx = np.where(np.abs(ey - Y) <= 250)[0]
    order = idx[np.argsort(ex[idx])]
    es, last = [], -1e99
    for e in order:
        if ex[e] - last >= DX:
            es.append(e)
            last = ex[e]
    es = np.asarray(es)
    xs = ex[es]
    print(f"\nslice y~10km: {len(es)} edges")

    cx = nc.Dataset(os.path.join(CPU, "baroclinicForceX_1.nc"))
    gx = nc.Dataset(os.path.join(GPU, "baroclinicForceX_1.nc"))
    for h in (3.0, 6.0, 12.0):
        if h > hours[-1] + 0.01:
            continue
        it = int(np.argmin(np.abs(hours - h)))
        fc = np.asarray(cx["baroclinicForceX"][it, es, :])
        fg = np.asarray(gx["baroclinicForceX"][it, es, :])
        m = (np.abs(fc) < FILL) & (np.abs(fg) < FILL)
        d = np.where(m, fg - fc, np.nan)
        sideMax = np.nanmax(np.abs(d), axis=1)
        ii = int(np.nanargmax(sideMax))
        k = int(np.nanargmax(np.abs(d[ii])))
        print(f"  t={hours[it]:.1f}h worst side {es[ii]} x={xs[ii]/1e3:.2f}km lev={k} "
              f"FxCPU={fc[ii, k]:.4e} FxGPU={fg[ii, k]:.4e} dFx={d[ii, k]:+.4e}")
    cx.close()
    gx.close()


if __name__ == "__main__":
    main()
