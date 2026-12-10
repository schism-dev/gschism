"""RUN08c: who creates salt? volume-integrated S and min/max vs time."""

import os
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
CPU = os.path.join(SUITE, "outputs")
GPU = os.path.join(SUITE, "gpuoutput")
OUT = os.path.dirname(os.path.abspath(__file__))
FILL = 1.0e20


def prismVolumes(z, bot, area):
    """Node-based prism volumes: area_node * dz between levels. bot is 1-based."""
    # z: (nNodes, nlev), area: (nNodes,)
    nNodes, nlev = z.shape
    vol = np.zeros_like(z)
    kb = bot - 1  # 0-based bottom index
    for i in range(nNodes):
        k0 = int(kb[i])
        for k in range(k0, nlev - 1):
            dz = z[i, k + 1] - z[i, k]
            if abs(z[i, k]) < FILL and abs(z[i, k + 1]) < FILL and dz > 0:
                vol[i, k] = 0.5 * area[i] * dz  # half to lower interface association
                vol[i, k + 1] += 0.5 * area[i] * dz
    return vol


def nodeAreas(faceNodes, faceArea, nNodes):
    """Scatter element area/i34 onto nodes (simple partition of unity)."""
    area = np.zeros(nNodes, dtype=np.float64)
    for ie in range(faceNodes.shape[0]):
        nodes = faceNodes[ie]
        nodes = nodes[nodes > 0] - 1
        if nodes.size == 0:
            continue
        a = faceArea[ie] / nodes.size
        area[nodes] += a
    return area


def loadFaceAreas(path2d, nFaces):
    # out2d may not have face area; estimate from hgrid if needed via depth*0? better from elem
    # SCHISM out2d often lacks area; use GPU/CPU out2d face coords roughly? Prefer reading hgrid.
    return None


def main():
    c2 = nc.Dataset(os.path.join(CPU, "out2d_1.nc"))
    g2 = nc.Dataset(os.path.join(GPU, "out2d_1.nc"))
    bot = np.asarray(c2["bottom_index_node"][:])
    hours = np.asarray(c2["time"][:]) / 3600.0
    faceNodes = np.asarray(c2["SCHISM_hgrid_face_nodes"][:])
    nNodes = len(bot)
    # Face area not in out2d: compute from node xy (planar)
    x = np.asarray(c2["SCHISM_hgrid_node_x"][:])
    y = np.asarray(c2["SCHISM_hgrid_node_y"][:])
    nFaces = faceNodes.shape[0]
    faceArea = np.zeros(nFaces, dtype=np.float64)
    for ie in range(nFaces):
        nd = faceNodes[ie]
        nd = nd[nd > 0] - 1
        if nd.size < 3:
            continue
        # shoelace
        xx, yy = x[nd], y[nd]
        faceArea[ie] = 0.5 * abs(np.dot(xx, np.roll(yy, -1)) - np.dot(yy, np.roll(xx, -1)))
    area = nodeAreas(faceNodes, faceArea, nNodes)
    print(f"total area={area.sum():.6e} (sum faceArea={faceArea.sum():.6e})")
    c2.close()
    g2.close()

    cS = nc.Dataset(os.path.join(CPU, "salinity_1.nc"))
    gS = nc.Dataset(os.path.join(GPU, "salinity_1.nc"))
    cZ = nc.Dataset(os.path.join(CPU, "zCoordinates_1.nc"))
    gZ = nc.Dataset(os.path.join(GPU, "zCoordinates_1.nc"))
    sC, sG = cS["salinity"], gS["salinity"]
    zC, zG = cZ["zCoordinates"], gZ["zCoordinates"]
    nt, _, nlev = sC.shape

    totC = np.zeros(nt)
    totG = np.zeros(nt)
    volC = np.zeros(nt)
    volG = np.zeros(nt)
    minC = np.zeros(nt)
    maxC = np.zeros(nt)
    minG = np.zeros(nt)
    maxG = np.zeros(nt)

    for it in range(nt):
        zc = np.asarray(zC[it])
        zg = np.asarray(zG[it])
        sc = np.asarray(sC[it])
        sg = np.asarray(sG[it])
        vc = prismVolumes(zc, bot, area)
        vg = prismVolumes(zg, bot, area)
        wetC = (np.arange(nlev)[None, :] >= (bot[:, None] - 1)) & (np.abs(sc) < FILL) & (vc > 0)
        wetG = (np.arange(nlev)[None, :] >= (bot[:, None] - 1)) & (np.abs(sg) < FILL) & (vg > 0)
        totC[it] = np.sum(sc[wetC] * vc[wetC])
        totG[it] = np.sum(sg[wetG] * vg[wetG])
        volC[it] = np.sum(vc[wetC])
        volG[it] = np.sum(vg[wetG])
        minC[it], maxC[it] = np.min(sc[wetC]), np.max(sc[wetC])
        minG[it], maxG[it] = np.min(sg[wetG]), np.max(sg[wetG])

    # IC from first dump (or true IC would be better; first output is t=dt*nspool)
    print(f"{'t(h)':>7} {'SaltCPU':>14} {'SaltGPU':>14} {'dCPU%':>9} {'dGPU%':>9} "
          f"{'minC':>7} {'maxC':>7} {'minG':>7} {'maxG':>7}")
    S0c, S0g = totC[0], totG[0]
    for it in range(0, nt, max(1, nt // 16)):
        dC = 100.0 * (totC[it] - S0c) / S0c if S0c != 0 else 0.0
        dG = 100.0 * (totG[it] - S0g) / S0g if S0g != 0 else 0.0
        print(f"{hours[it]:7.2f} {totC[it]:14.6e} {totG[it]:14.6e} {dC:9.4f} {dG:9.4f} "
              f"{minC[it]:7.3f} {maxC[it]:7.3f} {minG[it]:7.3f} {maxG[it]:7.3f}")

    print(f"\nvs first dump: final CPU {(totC[-1]-S0c)/S0c*100:+.4f}%  GPU {(totG[-1]-S0g)/S0g*100:+.4f}%")
    print(f"GPU-CPU total salt at end: {(totG[-1]-totC[-1])/S0c*100:+.4f}% of CPU S0")
    print(f"S bounds IC-ish CPU [{minC[0]:.4f},{maxC[0]:.4f}] GPU [{minG[0]:.4f},{maxG[0]:.4f}]")
    print(f"S bounds final   CPU [{minC[-1]:.4f},{maxC[-1]:.4f}] GPU [{minG[-1]:.4f},{maxG[-1]:.4f}]")
    print(f"volume CPU0={volC[0]:.6e} GPU0={volG[0]:.6e} CPUend={volC[-1]:.6e} GPUend={volG[-1]:.6e}")

    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True, layout="constrained")
    axes[0].plot(hours, (totC - S0c) / S0c * 100.0, label="CPU")
    axes[0].plot(hours, (totG - S0g) / S0g * 100.0, label="GPU")
    axes[0].axhline(0.0, color="k", lw=0.5)
    axes[0].set_ylabel("% change in ∫S dV from first dump")
    axes[0].legend()
    axes[0].set_title("RUN08c domain salt budget (node-partitioned volumes)")

    axes[1].plot(hours, maxC, label="CPU max")
    axes[1].plot(hours, maxG, label="GPU max")
    axes[1].plot(hours, minC, label="CPU min")
    axes[1].plot(hours, minG, label="GPU min")
    axes[1].axhline(6.3, color="k", lw=0.5, ls="--")
    axes[1].axhline(0.0, color="k", lw=0.5, ls="--")
    axes[1].set_xlabel("t (h)")
    axes[1].set_ylabel("S min / max")
    axes[1].legend(ncol=2)

    path = os.path.join(OUT, "compareRUN08c_salt_budget.png")
    fig.savefig(path, dpi=130)
    print("wrote", path)

    for ds in (cS, gS, cZ, gZ):
        ds.close()


if __name__ == "__main__":
    main()
