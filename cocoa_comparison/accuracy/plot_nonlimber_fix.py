"""Plot the non-Limber residual before and after matching the reference."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from score import load


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("before", type=Path)
    p.add_argument("after", type=Path)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    ref, before, after = map(load, (a.reference, a.before, a.after))
    ell = ref["ell"]
    use = (ell >= 20) & (ell <= 2000)
    ell = ell[use]
    fig, axes = plt.subplots(2, 2, figsize=(11, 6), sharex=True)
    for row, (key, pair, label) in enumerate((("gs", 4, "Galaxy–shear: lens 1 × source 5"),
                                             ("gg", 0, "Clustering: lens 1 auto"))):
        signal = ref[key][pair, use]
        values = [100*(np.interp(np.log(ell), np.log(d["ell"]), d[key][pair])/signal-1)
                  for d in (before, after)]
        axes[row, 0].semilogx(ell, values[0], label="Original CCL settings", lw=1.8)
        axes[row, 0].semilogx(ell, values[1], label="Matched reference + refined quadrature/kernels", lw=1.8)
        axes[row, 1].semilogx(ell, values[1], color="tab:orange", lw=1.8)
        for col in (0, 1):
            ax = axes[row, col]
            ax.axhline(0, color="black", lw=.6)
            ax.axvspan(20, 198, color="tab:orange", alpha=.1)
            ax.grid(alpha=.2)
            ax.set_ylabel("CCL / CoCoA − 1 (%)")
            ax.set_title(label + (" — matched residual, enlarged" if col else ""), fontsize=10)
    for ax in axes[-1]:
        ax.set_xlabel(r"Multipole $\ell$")
    axes[0, 0].legend(fontsize=8)
    fig.suptitle("LSST Y1 TATT against high-accuracy CoCoA\nOrange shading: non-Limber region", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, .92))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.output, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
