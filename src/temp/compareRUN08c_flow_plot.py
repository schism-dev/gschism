"""RUN08c flow diffs: surface-u map + xz u profile at y~10 km."""

import os
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.tri import Triangulation

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
OUT = os.path.dirname(os.path.abspath(__file__))
FILL = 1.0e20
Y_SLICE = 10000.0
DX = 200.0
HOURS = (1.0, 6.0, 12.0)


def main():
    c2 = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    x = np.asarray(c2["SCHISM_hgrid_node_x"][:], dtype=np.float64)
    y = np.asarray(c2["SCHISM_hgrid_node_y"][:], dtype=np.float64)
    bot = np.asarray(c2["bottom_index_node"][:])
    faces = np.asarray(c2["SCHISM_hgrid_face_nodes"][:])
    hours = np.asarray(c2["time"][:]) / 3600.0
    c2.close()

    # triangles for map (drop quads / incomplete)
    tris = []
    for f in faces:
        nd = f[f > 0] - 1
        if nd.size == 3:
            tris.append(nd)
        elif nd.size == 4:
            tris.append(nd[[0, 1, 2]])
            tris.append(nd[[0, 2, 3]])
    tri = Triangulation(x / 1000.0, y / 1000.0, np.asarray(tris))

    # mid-channel nodes for xz
    idx = np.where(np.abs(y - Y_SLICE) <= 250.0)[0]
    order = idx[np.argsort(x[idx])]
    xs, ns = [], []
    last = -1e99
    for n in order:
        if x[n] - last >= DX:
            xs.append(x[n])
            ns.append(n)
            last = x[n]
    ns = np.asarray(ns)
    xs = np.asarray(xs) / 1000.0

    cu = nc.Dataset(os.path.join(CPU, "horizontalVelX_1.nc"))
    gu = nc.Dataset(os.path.join(GPU, "horizontalVelX_1.nc"))
    cz = nc.Dataset(os.path.join(CPU, "zCoordinates_1.nc"))
    gz = nc.Dataset(os.path.join(GPU, "zCoordinates_1.nc"))
    uC, uG = cu["horizontalVelX"], gu["horizontalVelX"]
    zC, zG = cz["zCoordinates"], gz["zCoordinates"]
    nlev = uC.shape[-1]
    kSurf = nlev - 1

    times = [int(np.argmin(np.abs(hours - h))) for h in HOURS]
    fig, axes = plt.subplots(3, 3, figsize=(12.5, 9.5), constrained_layout=True)

    # shared color limits from 12 h surface Δu and xz Δu
    itLast = times[-1]
    duSurfRef = np.asarray(uG[itLast, :, kSurf]) - np.asarray(uC[itLast, :, kSurf])
    mSurf = (np.abs(np.asarray(uC[itLast, :, kSurf])) < FILL) & (np.abs(np.asarray(uG[itLast, :, kSurf])) < FILL)
    duSurfRef = np.where(mSurf, duSurfRef, np.nan)
    climMap = np.nanpercentile(np.abs(duSurfRef), 99)
    climMap = max(climMap, 1e-4)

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
        ax.set_title(f"surface Δu (GPU−CPU)  t={h:.0f} h")
        ax.set_xlabel("x (km)")
        if col == 0:
            ax.set_ylabel("y (km)")
        fig.colorbar(tcf, ax=ax, fraction=0.046, pad=0.04, label="m/s")

        # xz slice
        uc = np.asarray(uC[it, ns, :])
        ug = np.asarray(uG[it, ns, :])
        zc = np.asarray(zC[it, ns, :])
        wet = np.arange(nlev)[None, :] >= (bot[ns, None] - 1)
        wet &= (np.abs(uc) < FILL) & (np.abs(ug) < FILL) & (np.abs(zc) < FILL)
        uc = np.where(wet, uc, np.nan)
        ug = np.where(wet, ug, np.nan)
        zc = np.where(wet, zc, np.nan)
        duXZ = ug - uc
        X = np.repeat(xs[:, None], nlev, axis=1)

        climXZ = np.nanpercentile(np.abs(duXZ), 99)
        climXZ = max(climXZ, 1e-4)
        uLim = np.nanpercentile(np.abs(np.concatenate([uc[np.isfinite(uc)], ug[np.isfinite(ug)]])), 99)
        uLim = max(uLim, 1e-4)

        ax = axes[1, col]
        pcm = ax.pcolormesh(X, zc, uc, shading="auto", cmap="RdBu_r",
                            norm=TwoSlopeNorm(vcenter=0.0, vmin=-uLim, vmax=uLim))
        ax.set_title(f"CPU u  y≈10 km  t={h:.0f} h")
        ax.set_xlabel("x (km)")
        if col == 0:
            ax.set_ylabel("z (m)")
        fig.colorbar(pcm, ax=ax, fraction=0.046, pad=0.04, label="m/s")

        ax = axes[2, col]
        pcm = ax.pcolormesh(X, zc, duXZ, shading="auto", cmap="RdBu_r",
                            norm=TwoSlopeNorm(vcenter=0.0, vmin=-climXZ, vmax=climXZ))
        ax.set_title(f"Δu (GPU−CPU)  y≈10 km")
        ax.set_xlabel("x (km)")
        if col == 0:
            ax.set_ylabel("z (m)")
        fig.colorbar(pcm, ax=ax, fraction=0.046, pad=0.04, label="m/s")

        print(f"t={h:.1f}h  surface max|Δu|={np.nanmax(np.abs(du)):.3e}  "
              f"xz max|Δu|={np.nanmax(np.abs(duXZ)):.3e}")

    out = os.path.join(OUT, "compareRUN08c_flow.png")
    fig.savefig(out, dpi=140)
    print("wrote", out)
    cu.close(); gu.close(); cz.close(); gz.close()


if __name__ == "__main__":
    main()
