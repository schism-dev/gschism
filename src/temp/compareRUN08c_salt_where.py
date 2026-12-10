"""Where does GPU excess salt sit vs CPU? plan-view + wall/front/basin split."""

import os
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
OUT = os.path.dirname(os.path.abspath(__file__))
FILL = 1.0e20
HOURS = (3.0, 6.0, 9.0, 12.0)
WALL = 1000.0


def nodeAreas(faceNodes, x, y):
    nNodes = len(x)
    nFaces = faceNodes.shape[0]
    faceArea = np.zeros(nFaces)
    area = np.zeros(nNodes)
    for ie in range(nFaces):
        nd = faceNodes[ie]
        nd = nd[nd > 0] - 1
        if nd.size < 3:
            continue
        xx, yy = x[nd], y[nd]
        a = 0.5 * abs(np.dot(xx, np.roll(yy, -1)) - np.dot(yy, np.roll(xx, -1)))
        faceArea[ie] = a
        area[nd] += a / nd.size
    return area


def columnSaltMass(s, z, bot, area):
    """Column-integrated salt mass approx: sum area * S * dz over prisms."""
    nNodes, nlev = s.shape
    col = np.zeros(nNodes)
    kb = bot - 1
    for i in range(nNodes):
        k0 = int(kb[i])
        m = 0.0
        for k in range(k0, nlev - 1):
            if abs(s[i, k]) >= FILL or abs(s[i, k + 1]) >= FILL:
                continue
            if abs(z[i, k]) >= FILL or abs(z[i, k + 1]) >= FILL:
                continue
            dz = z[i, k + 1] - z[i, k]
            if dz <= 0:
                continue
            savg = 0.5 * (s[i, k] + s[i, k + 1])
            m += area[i] * savg * dz
        col[i] = m
    return col


def main():
    c2 = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    x = np.asarray(c2["SCHISM_hgrid_node_x"][:])
    y = np.asarray(c2["SCHISM_hgrid_node_y"][:])
    bot = np.asarray(c2["bottom_index_node"][:])
    faceNodes = np.asarray(c2["SCHISM_hgrid_face_nodes"][:])
    hours = np.asarray(c2["time"][:]) / 3600.0
    c2.close()
    area = nodeAreas(faceNodes, x, y)
    ymin, ymax = y.min(), y.max()
    wall = (y - ymin <= WALL) | (ymax - y <= WALL)

    cS = nc.Dataset(os.path.join(CPU, "salinity_1.nc"))
    gS = nc.Dataset(os.path.join(GPU, "salinity_1.nc"))
    cZ = nc.Dataset(os.path.join(CPU, "zCoordinates_1.nc"))
    gZ = nc.Dataset(os.path.join(GPU, "zCoordinates_1.nc"))

    times = [int(np.argmin(np.abs(hours - h))) for h in HOURS]
    fig, axes = plt.subplots(len(times), 1, figsize=(10, 2.6 * len(times)),
                             sharex=True, sharey=True, squeeze=False,
                             layout="constrained")
    dmax = 0.0
    cols = []
    for it in times:
        sc = np.asarray(cS["salinity"][it])
        sg = np.asarray(gS["salinity"][it])
        zc = np.asarray(cZ["zCoordinates"][it])
        zg = np.asarray(gZ["zCoordinates"][it])
        # use CPU z for both so volume geometry matches; difference is from S
        colC = columnSaltMass(sc, zc, bot, area)
        colG = columnSaltMass(sg, zc, bot, area)
        dcol = colG - colC
        cols.append(dcol)
        dmax = max(dmax, np.nanmax(np.abs(dcol)))

        # region splits of excess
        tot = dcol.sum()
        # front band: column S between 0.5 and 5.8 on CPU mean
        sbar = np.nanmean(np.where(np.abs(sc) < FILL, sc, np.nan), axis=1)
        front = (sbar > 0.5) & (sbar < 5.8)
        left = sbar >= 5.8
        right = sbar <= 0.5
        print(f"t={hours[it]:.1f}h  excessGPU-CPU={tot:.4e}  "
              f"wall={dcol[wall].sum():.4e} ({100*dcol[wall].sum()/tot if tot else 0:.1f}%)  "
              f"interior={dcol[~wall].sum():.4e} ({100*dcol[~wall].sum()/tot if tot else 0:.1f}%)  "
              f"front={dcol[front].sum():.4e} ({100*dcol[front].sum()/tot if tot else 0:.1f}%)  "
              f"left={dcol[left].sum():.4e}  right={dcol[right].sum():.4e}")

    dmax = max(dmax, 1.0)
    pcm = None
    for ir, (it, dcol) in enumerate(zip(times, cols)):
        a = axes[ir, 0]
        pcm = a.tripcolor(x / 1000.0, y / 1000.0, dcol, shading="gouraud",
                          cmap="coolwarm", vmin=-dmax, vmax=dmax)
        a.set_aspect("equal")
        a.set_ylabel(f"t={hours[it]:.1f}h\ny (km)")
        if ir == len(times) - 1:
            a.set_xlabel("x (km)")
        a.set_title("column ∫ (S_GPU−S_CPU) dV / node" if ir == 0 else "")

    fig.colorbar(pcm, ax=axes[:, 0], location="right", shrink=0.8, label="excess salt mass (PSU·m³)")
    fig.suptitle("RUN08c where GPU has more salt than CPU (column-integrated)")
    path = os.path.join(OUT, "compareRUN08c_salt_where.png")
    fig.savefig(path, dpi=130)
    print("wrote", path)

    # also xz of S* contribution along y=10km: local (Sg-Sc)*thickness proxy
    # bottom layer plan already done

    for ds in (cS, gS, cZ, gZ):
        ds.close()


if __name__ == "__main__":
    main()
