"""RUN08c: GPU-CPU error near y-walls vs basin center."""

import os
import numpy as np
import netCDF4 as nc

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
FILL = 1.0e20
# wall band and center band in y (m)
WALL = 1000.0
CENTER_HALF = 2000.0  # |y - ymid| <= this
HOURS = (0.25, 3.0, 6.0, 9.0, 12.0)


def stats(d, mask):
    m = mask & np.isfinite(d)
    if not np.any(m):
        return np.nan, np.nan, np.nan, 0
    a = np.abs(d[m])
    return float(np.nanmax(a)), float(np.nanmean(a)), float(np.nanpercentile(a, 95)), int(np.sum(m))


def main():
    c2 = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    x = np.asarray(c2["SCHISM_hgrid_node_x"][:])
    y = np.asarray(c2["SCHISM_hgrid_node_y"][:])
    bot = np.asarray(c2["bottom_index_node"][:])
    ex = np.asarray(c2["SCHISM_hgrid_edge_x"][:])
    ey = np.asarray(c2["SCHISM_hgrid_edge_y"][:])
    hours = np.asarray(c2["time"][:]) / 3600.0
    c2.close()

    ymin, ymax = float(y.min()), float(y.max())
    ymid = 0.5 * (ymin + ymax)
    print(f"y in [{ymin:.0f}, {ymax:.0f}], wall band {WALL:.0f} m, center |y-ymid|<={CENTER_HALF:.0f} m")

    nodeWall = (y - ymin <= WALL) | (ymax - y <= WALL)
    nodeCtr = np.abs(y - ymid) <= CENTER_HALF
    edgeWall = (ey - ymin <= WALL) | (ymax - ey <= WALL)
    edgeCtr = np.abs(ey - ymid) <= CENTER_HALF
    print(f"nodes wall/center: {nodeWall.sum()}/{nodeCtr.sum()}  "
          f"edges wall/center: {edgeWall.sum()}/{edgeCtr.sum()}")

    fields = (
        ("salt", "salinity_1.nc", "salinity", "node"),
        ("rho", "waterDensity_1.nc", "waterDensity", "node"),
        ("u", "horizontalVelX_1.nc", "horizontalVelX", "node"),
        ("Fx", "baroclinicForceX_1.nc", "baroclinicForceX", "edge"),
    )

    for label, fname, vname, kind in fields:
        c = nc.Dataset(os.path.join(CPU, fname))
        g = nc.Dataset(os.path.join(GPU, fname))
        vc, vg = c[vname], g[vname]
        print(f"\n======== {label} ========")
        print(f"{'t':>6}  {'region':>6}  {'max|d|':>11}  {'mean|d|':>11}  {'p95|d|':>11}  {'n':>8}")
        for h in HOURS:
            it = int(np.argmin(np.abs(hours - h)))
            a = np.asarray(vc[it])
            b = np.asarray(vg[it])
            m = (np.abs(a) < FILL) & (np.abs(b) < FILL)
            if kind == "node":
                nlev = a.shape[-1]
                wet = np.arange(nlev)[None, :] >= (bot[:, None] - 1)
                m &= wet
                wall = nodeWall[:, None] & m
                ctr = nodeCtr[:, None] & m
            else:
                wall = edgeWall[:, None] & m
                ctr = edgeCtr[:, None] & m
            d = np.where(m, b - a, np.nan)
            for name, mask in (("wall", wall), ("center", ctr)):
                mx, mn, p95, n = stats(d, mask)
                print(f"{hours[it]:6.2f}  {name:>6}  {mx:11.4e}  {mn:11.4e}  {p95:11.4e}  {n:8d}")
        c.close()
        g.close()


if __name__ == "__main__":
    main()
