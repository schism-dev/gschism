"""Baseline: CPU RUN08b vs CPU RUN08c (same mesh/params; tvd.prop differs)."""

import os
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

SUITE_B = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08b"
SUITE_C = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
OUT_B = os.path.join(SUITE_B, "outputs")
OUT_C = os.path.join(SUITE_C, "outputs")
OUT = os.path.dirname(os.path.abspath(__file__))
FILL = 1.0e20
Y_SLICE = 10000.0
DX = 200.0
Y_TOL = 250.0
HOURS_XZ = (3.0, 6.0, 9.0, 12.0)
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


def stats(label, a, b, m):
    d = np.where(m, b - a, np.nan)
    print(f"  {label}  max|d|={np.nanmax(np.abs(d)):.4e}  mean|d|={np.nanmean(np.abs(d)):.4e}  "
          f"p95|d|={np.nanpercentile(np.abs(d), 95):.4e}  "
          f"max|08b|={np.nanmax(np.abs(a[m])):.4e}  max|08c|={np.nanmax(np.abs(b[m])):.4e}")
    return d


def main():
    # --- input note ---
    tb = np.loadtxt(os.path.join(SUITE_B, "tvd.prop"))
    tc = np.loadtxt(os.path.join(SUITE_C, "tvd.prop"))
    print(f"tvd.prop flags: 08b unique={np.unique(tb[:, 1])}  08c unique={np.unique(tc[:, 1])}")
    print("param.nml CORE/OPT keys of interest match; difference is tvd.prop (08b TVD-on, 08c upwind).\n")

    c2b = nc.Dataset(os.path.join(OUT_B, "out2d_1.nc"))
    c2c = nc.Dataset(os.path.join(OUT_C, "out2d_1.nc"))
    x = np.asarray(c2b["SCHISM_hgrid_node_x"][:])
    y = np.asarray(c2b["SCHISM_hgrid_node_y"][:])
    bot = np.asarray(c2b["bottom_index_node"][:])
    hours = np.asarray(c2b["time"][:]) / 3600.0
    hoursC = np.asarray(c2c["time"][:]) / 3600.0
    assert np.allclose(hours, hoursC), "time axes differ"
    c2b.close()
    c2c.close()
    print(f"times: n={len(hours)} last={hours[-1]:.2f}h  nodes={len(x)}")

    print("\n=== field diffs (08c - 08b) ===")
    for label, fname, vname in (
        ("salt", "salinity_1.nc", "salinity"),
        ("rho", "waterDensity_1.nc", "waterDensity"),
        ("u", "horizontalVelX_1.nc", "horizontalVelX"),
        ("Fx", "baroclinicForceX_1.nc", "baroclinicForceX"),
    ):
        db = nc.Dataset(os.path.join(OUT_B, fname))
        dc = nc.Dataset(os.path.join(OUT_C, fname))
        vb, vc = db[vname], dc[vname]
        print(f"\n{label} shapes 08b={vb.shape} 08c={vc.shape}")
        for h in (0.25, 3.0, 6.0, 9.0, 12.0):
            it = int(np.argmin(np.abs(hours - h)))
            a = np.asarray(vb[it])
            b = np.asarray(vc[it])
            m = (np.abs(a) < FILL) & (np.abs(b) < FILL)
            if a.ndim == 2 and a.shape[0] == len(bot):
                nlev = a.shape[-1]
                m &= np.arange(nlev)[None, :] >= (bot[:, None] - 1)
            print(f"t={hours[it]:.2f}h", end="")
            stats("", a, b, m)
        db.close()
        dc.close()

    # --- total_TR ---
    print("\n=== total_TR.out ===")
    trB = np.loadtxt(os.path.join(OUT_B, "total_TR.out"))
    trC = np.loadtxt(os.path.join(OUT_C, "total_TR.out"))
    n = min(len(trB), len(trC))
    for itr, name in enumerate(("T", "S")):
        mB, mC = trB[:n, 1 + itr], trC[:n, 1 + itr]
        rel = (mC - mB) / mB[0] * 100.0
        print(f"{name}: max|08c-08b|/08b0={np.max(np.abs(rel)):.6e}%  "
              f"end 08b {(mB[-1]-mB[0])/mB[0]*100:+.6f}%  "
              f"08c {(mC[-1]-mC[0])/mC[0]*100:+.6f}%")

    fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True, layout="constrained")
    tH = trB[:n, 0] * 24.0
    for itr, name in enumerate(("T", "S")):
        ax = axes[itr]
        ax.plot(tH, trB[:n, 1 + itr], label="CPU 08b")
        ax.plot(tH, trC[:n, 1 + itr], label="CPU 08c", ls="--")
        ax.set_ylabel(f"∫{name} dV")
        ax.legend()
    axes[-1].set_xlabel("t (h)")
    axes[0].set_title("CPU total_TR: RUN08b vs RUN08c")
    pathTR = os.path.join(OUT, "compareRUN08b_vs_08c_cpu_total_TR.png")
    fig.savefig(pathTR, dpi=130)
    plt.close(fig)
    print("wrote", pathTR)

    # --- salt xz ---
    ns, xs = pickSliceNodes(x, y)
    sb = nc.Dataset(os.path.join(OUT_B, "salinity_1.nc"))
    sc = nc.Dataset(os.path.join(OUT_C, "salinity_1.nc"))
    zb = nc.Dataset(os.path.join(OUT_B, "zCoordinates_1.nc"))
    zc = nc.Dataset(os.path.join(OUT_C, "zCoordinates_1.nc"))
    sB, sC = sb["salinity"], sc["salinity"]
    zB, zC = zb["zCoordinates"], zc["zCoordinates"]
    nlev = sB.shape[-1]
    times = [int(np.argmin(np.abs(hours - h))) for h in HOURS_XZ]

    panels = []
    vmin = vmax = None
    dmax = 0.0
    for it in times:
        z = np.asarray(zB[it, ns, :])
        a = np.asarray(sB[it, ns, :])
        b = np.asarray(sC[it, ns, :])
        wet = np.arange(nlev)[None, :] >= (bot[ns][:, None] - 1)
        wet &= (np.abs(z) < FILL) & (np.abs(a) < FILL) & (np.abs(b) < FILL)
        a = np.where(wet, a, np.nan)
        b = np.where(wet, b, np.nan)
        z = np.where(wet, z, np.nan)
        dd = b - a
        X = np.repeat(xs[:, None], nlev, axis=1) / 1000.0
        panels.append((X, z, a, b, dd))
        for fld in (a, b):
            lo, hi = np.nanmin(fld), np.nanmax(fld)
            vmin = lo if vmin is None else min(vmin, lo)
            vmax = hi if vmax is None else max(vmax, hi)
        dmax = max(dmax, float(np.nanmax(np.abs(dd))))
    pad = 0.02 * (vmax - vmin) if vmax > vmin else 0.1
    vmin -= pad
    vmax += pad
    dmax = max(dmax, 1e-6)

    fig, axes = plt.subplots(len(times), 3, figsize=(15, 3.2 * len(times)),
                             sharex=True, sharey=True, squeeze=False, layout="constrained")
    titles = ("CPU 08b S", "CPU 08c S", "08c − 08b")
    mappables = [None, None, None]
    for ir, it in enumerate(times):
        X, z, a, b, dd = panels[ir]
        fields = (
            (a, "viridis", dict(vmin=vmin, vmax=vmax)),
            (b, "viridis", dict(vmin=vmin, vmax=vmax)),
            (dd, "coolwarm", dict(norm=TwoSlopeNorm(vcenter=0.0, vmin=-dmax, vmax=dmax))),
        )
        for ic, ((field, cmap, clim), title) in enumerate(zip(fields, titles)):
            ax = axes[ir, ic]
            m = np.isfinite(field) & np.isfinite(z)
            pcm = ax.tricontourf(X[m], z[m], field[m], levels=LEVELS, cmap=cmap, **clim)
            mappables[ic] = pcm
            if ir == 0:
                ax.set_title(title)
            if ic == 0:
                ax.set_ylabel(f"t = {hours[it]:.1f} h\nz (m)")
            if ir == len(times) - 1:
                ax.set_xlabel("x (km)")
            ax.set_xlim(xs.min() / 1000.0, xs.max() / 1000.0)
    fig.colorbar(mappables[0], ax=axes[:, :2], location="bottom", shrink=0.9, pad=0.02,
                 aspect=40, label="PSU")
    fig.colorbar(mappables[2], ax=axes[:, 2], location="bottom", shrink=0.9, pad=0.02,
                 aspect=20, label="ΔS (PSU)")
    fig.suptitle(f"CPU RUN08b vs RUN08c salinity xz (y≈{Y_SLICE/1000:.0f} km)\n"
                 f"08b tvd.prop=1 (TVD), 08c tvd.prop=0 (upwind)")
    pathS = os.path.join(OUT, "compareRUN08b_vs_08c_cpu_salt_xz.png")
    fig.savefig(pathS, dpi=130)
    plt.close(fig)
    print("wrote", pathS, f"  S range [{vmin:.3f},{vmax:.3f}] max|08c-08b|={dmax:.4e}")

    # --- u xz ---
    ub = nc.Dataset(os.path.join(OUT_B, "horizontalVelX_1.nc"))
    uc = nc.Dataset(os.path.join(OUT_C, "horizontalVelX_1.nc"))
    uB, uC = ub["horizontalVelX"], uc["horizontalVelX"]
    panels = []
    umax = 0.0
    dmax = 0.0
    for it in times:
        z = np.asarray(zB[it, ns, :])
        a = np.asarray(uB[it, ns, :])
        b = np.asarray(uC[it, ns, :])
        wet = np.arange(nlev)[None, :] >= (bot[ns][:, None] - 1)
        wet &= (np.abs(z) < FILL) & (np.abs(a) < FILL) & (np.abs(b) < FILL)
        a = np.where(wet, a, np.nan)
        b = np.where(wet, b, np.nan)
        z = np.where(wet, z, np.nan)
        dd = b - a
        X = np.repeat(xs[:, None], nlev, axis=1) / 1000.0
        panels.append((X, z, a, b, dd))
        umax = max(umax, float(np.nanmax(np.abs(a))), float(np.nanmax(np.abs(b))))
        dmax = max(dmax, float(np.nanmax(np.abs(dd))))
    umax = max(umax, 1e-6)
    dmax = max(dmax, 1e-6)

    fig, axes = plt.subplots(len(times), 3, figsize=(15, 3.2 * len(times)),
                             sharex=True, sharey=True, squeeze=False, layout="constrained")
    titles = ("CPU 08b u", "CPU 08c u", "08c − 08b")
    mappables = [None, None, None]
    for ir, it in enumerate(times):
        X, z, a, b, dd = panels[ir]
        fields = (
            (a, "RdBu_r", dict(norm=TwoSlopeNorm(vcenter=0.0, vmin=-umax, vmax=umax))),
            (b, "RdBu_r", dict(norm=TwoSlopeNorm(vcenter=0.0, vmin=-umax, vmax=umax))),
            (dd, "RdBu_r", dict(norm=TwoSlopeNorm(vcenter=0.0, vmin=-dmax, vmax=dmax))),
        )
        for ic, ((field, cmap, clim), title) in enumerate(zip(fields, titles)):
            ax = axes[ir, ic]
            m = np.isfinite(field) & np.isfinite(z)
            pcm = ax.tricontourf(X[m], z[m], field[m], levels=LEVELS, cmap=cmap, **clim)
            mappables[ic] = pcm
            if ir == 0:
                ax.set_title(title)
            if ic == 0:
                ax.set_ylabel(f"t = {hours[it]:.1f} h\nz (m)")
            if ir == len(times) - 1:
                ax.set_xlabel("x (km)")
            ax.set_xlim(xs.min() / 1000.0, xs.max() / 1000.0)
    fig.colorbar(mappables[0], ax=axes[:, :2], location="bottom", shrink=0.9, pad=0.02,
                 aspect=40, label="u (m/s)")
    fig.colorbar(mappables[2], ax=axes[:, 2], location="bottom", shrink=0.9, pad=0.02,
                 aspect=20, label="Δu (m/s)")
    fig.suptitle(f"CPU RUN08b vs RUN08c u xz (y≈{Y_SLICE/1000:.0f} km)")
    pathU = os.path.join(OUT, "compareRUN08b_vs_08c_cpu_u_xz.png")
    fig.savefig(pathU, dpi=130)
    plt.close(fig)
    print("wrote", pathU, f"  |u|max={umax:.4e} max|08c-08b|={dmax:.4e}")

    for ds in (sb, sc, zb, zc, ub, uc):
        ds.close()


if __name__ == "__main__":
    main()
