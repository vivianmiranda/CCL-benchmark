"""Plot saved Fourier spectra and real-space residuals; no model recomputation."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from score import compare, load


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("--output", type=Path, required=True, help="Figure path without suffix")
    a = p.parse_args()
    ref, trial = load(a.reference), load(a.candidate)
    report = compare(ref, trial, ref)
    ell = ref["ell"]
    use = (ell >= max(20, trial["ell"][0])) & (ell <= min(5000, trial["ell"][-1]))
    ell = ell[use]
    fig, axes = plt.subplots(4, 2, figsize=(11, 11), sharex=True)
    cases = [("ee", 0, "Shear EE: source 1 × source 1"),
             ("bb", 0, "TATT BB: source 1 × source 1"),
             ("gs", 4, "Galaxy–shear: lens 1 × source 5"),
             ("gg", 0, "Clustering: lens 1 × lens 1")]
    for row, (key, pair, label) in enumerate(cases):
        signal = ref[key][pair, use]
        prediction = np.interp(np.log(ell), np.log(trial["ell"]), trial[key][pair])
        factor = ell*(ell+1)/(2*np.pi)
        axes[row, 0].loglog(ell, factor*signal, label="CoCoA high accuracy", lw=2)
        axes[row, 0].loglog(ell, factor*prediction, "--", label="CCL PR #1296", lw=1.5)
        axes[row, 0].set_ylabel(r"$\ell(\ell+1)C_\ell/(2\pi)$")
        axes[row, 0].set_title(label, fontsize=10)
        valid = np.abs(signal) > np.max(np.abs(signal))*1e-10
        axes[row, 1].semilogx(ell[valid], 100*(prediction[valid]/signal[valid]-1))
        axes[row, 1].axhline(0, color="black", lw=.6)
        axes[row, 1].set_ylabel("CCL / CoCoA − 1 (%)")
        for ax in axes[row]:
            ax.grid(alpha=.2)
            if key in ("gs", "gg"):
                ax.axvspan(20, 198, color="tab:orange", alpha=.12)
    for ax in axes[-1]:
        ax.set_xlabel(r"Multipole $\ell$")
    axes[0, 0].legend(fontsize=9)
    fig.suptitle("Matched LSST Y1 TATT Fourier spectra\nOrange: non-Limber gg and ggl region", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, .95))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.output.with_suffix(".fourier.png"), dpi=160)
    plt.close(fig)

    mask = ref["mask"].astype(bool)
    # Inverting the reduced precision recovers the actual marginal standard
    # deviations; 1/sqrt(precision_ii) would be conditional errors instead.
    prec = ref["icov"]
    if prec.shape[0] == len(mask):
        prec = prec[np.ix_(mask, mask)]
    sigma = np.sqrt(np.diag(np.linalg.inv(prec)))
    residual = (trial["dv"]-ref["dv"])[mask]/sigma
    ntheta = len(ref["theta_edges_deg"])-1
    blocks = np.repeat(np.repeat(np.arange(4), [15, 15, 25, 5]), ntheta)[mask]
    fig, ax = plt.subplots(figsize=(11, 3.8))
    for i, label in enumerate((r"$\xi_+$", r"$\xi_-$", r"$\gamma_t$", r"$w(\theta)$")):
        pos = np.flatnonzero(blocks == i)
        ax.plot(pos, residual[pos], ".", ms=3, label=label)
    ax.axhline(0, color="black", lw=.6)
    ax.set_xlabel("Retained LSST Y1 M1 data-vector index")
    ax.set_ylabel("(CCL − CoCoA) / marginal σ")
    ax.set_title(f"Real-space TATT, PR full-sky bin averages: Δχ² = {report['real_space']['delta_chi2']:.5f}")
    ax.legend(ncol=4)
    ax.grid(alpha=.2)
    fig.tight_layout()
    fig.savefig(a.output.with_suffix(".real.png"), dpi=160)
    plt.close(fig)
    print(json.dumps({"figures": [str(a.output.with_suffix(".fourier.png")),
                                 str(a.output.with_suffix(".real.png"))]}))


if __name__ == "__main__":
    main()
