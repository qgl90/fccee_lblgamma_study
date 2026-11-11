#!/usr/bin/env python3
"""Compare generated Lambda_b helicity angles in eta/pi0 PHSP and HELAMP pilots."""

# Author: Renato Quagliani (rquaglia@cern.ch)

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


ALPHA_LAMBDA = (.906**2 - .423**2) / (.906**2 + .423**2)


def values(path: Path) -> np.ndarray:
    data = np.genfromtxt(path, delimiter=",", names=True)
    angles = np.atleast_1d(data["generated_cos_theta_p"])
    if not len(angles) or not np.all(np.isfinite(angles)):
        raise ValueError(f"No finite angles in {path}")
    return angles


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("eta_phsp", "eta_physics", "pi0_phsp", "pi0_physics"):
        parser.add_argument("--" + name.replace("_", "-"), type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.4), sharey=True,
                             layout="constrained")
    bins = np.linspace(-1, 1, 9)
    centers = (bins[:-1] + bins[1:]) / 2
    width = bins[1] - bins[0]
    for ax, meson, title, alpha in (
        (axes[0], "eta", r"$\Lambda_b\to\Lambda\eta(\gamma\gamma)$", .733),
        (axes[1], "pi0", r"$\Lambda_b\to\Lambda\pi^0(\gamma\gamma)$", -.89),
    ):
        for model, color, marker in (("phsp", "#247a7c", "o"),
                                     ("physics", "#b44e2d", "s")):
            sample = values(getattr(args, f"{meson}_{model}"))
            counts, _ = np.histogram(sample, bins)
            density = counts / (len(sample) * width)
            error = np.sqrt(counts) / (len(sample) * width)
            offset = -.018 if model == "phsp" else .018
            ax.errorbar(centers + offset, density, yerr=error, fmt=marker,
                        capsize=2.5, color=color,
                        label=f"{model.upper() if model == 'phsp' else 'HELAMP'}: "
                              f"N={len(sample)}, mean={np.mean(sample):+.3f}")
        x = np.linspace(-1, 1, 200)
        ax.plot(x, np.full_like(x, .5), color="#247a7c", alpha=.6,
                linestyle="--", label="PHSP expectation")
        ax.plot(x, .5 * (1 + alpha * ALPHA_LAMBDA * x),
                color="#b44e2d", alpha=.8, linestyle="--",
                label=f"HELAMP expectation: αb={alpha:+.3f}")
        ax.set(xlim=(-1.02, 1.02), ylim=(0, 1.05),
               xlabel=r"Generated $\cos\theta_p$", title=title)
        ax.grid(alpha=.16)
        ax.legend(fontsize=8.5, frameon=False, loc="upper center")
    axes[0].set_ylabel("Generated direct decays / (decay × unit cos θp)")
    fig.suptitle("Generated angular models before detector or reconstruction",
                 fontsize=15)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
