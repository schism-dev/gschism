"""RUN08c: compare CPU vs GPU total_TR.out (domain tracer mass vs time)."""

import os
import numpy as np
import matplotlib.pyplot as plt

SUITE = r"C:\Users\jmgonzalez\src\schism_test_suit\RUN08c"
CPU = os.path.join(SUITE, "outputs", "total_TR.out")
GPU = os.path.join(SUITE, "gpuoutput", "total_TR.out")
OUT = os.path.dirname(os.path.abspath(__file__))


def loadTotalTR(path):
    # columns: time(days), mass_T, mass_S, ...
    data = np.loadtxt(path)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    tDays = data[:, 0]
    masses = data[:, 1:]
    return tDays, masses


def main():
    if not os.path.isfile(CPU):
        raise FileNotFoundError(CPU)
    if not os.path.isfile(GPU):
        raise FileNotFoundError(
            f"{GPU}\nRe-run GPU so initializeOutput opens total_TR.out."
        )

    tC, mC = loadTotalTR(CPU)
    tG, mG = loadTotalTR(GPU)
    ntr = min(mC.shape[1], mG.shape[1])
    names = ["T", "S"] + [f"tr{i}" for i in range(2, ntr)]

    fig, axes = plt.subplots(ntr, 1, figsize=(9, 3.2 * ntr), sharex=True, layout="constrained")
    if ntr == 1:
        axes = [axes]

    for itr in range(ntr):
        ax = axes[itr]
        ax.plot(tC * 24.0, mC[:, itr], label="CPU")
        ax.plot(tG * 24.0, mG[:, itr], label="GPU", ls="--")
        ax.set_ylabel(f"∫{names[itr]} dV")
        ax.legend()
        # relative drift from each series' first sample
        dC = (mC[:, itr] - mC[0, itr]) / mC[0, itr] * 100.0 if mC[0, itr] != 0 else mC[:, itr] * 0
        dG = (mG[:, itr] - mG[0, itr]) / mG[0, itr] * 100.0 if mG[0, itr] != 0 else mG[:, itr] * 0
        ax2 = ax.twinx()
        ax2.plot(tC * 24.0, dC, color="C0", alpha=0.25, lw=1)
        ax2.plot(tG * 24.0, dG, color="C1", alpha=0.25, lw=1, ls="--")
        ax2.set_ylabel("% from first dump", color="0.4")

        n = min(len(tC), len(tG))
        rel = (mG[:n, itr] - mC[:n, itr]) / mC[0, itr] * 100.0 if mC[0, itr] != 0 else mG[:n, itr] - mC[:n, itr]
        print(f"{names[itr]}: max|GPU-CPU|/CPU0 = {np.max(np.abs(rel)):.6e}%  "
              f"end CPU {(mC[-1, itr]-mC[0, itr])/mC[0, itr]*100:+.6f}%  "
              f"GPU {(mG[-1, itr]-mG[0, itr])/mG[0, itr]*100:+.6f}%")

    axes[-1].set_xlabel("t (h)")
    axes[0].set_title("RUN08c total_TR.out")

    path = os.path.join(OUT, "compareRUN08c_total_TR.png")
    fig.savefig(path, dpi=130)
    print("wrote", path)


if __name__ == "__main__":
    main()
