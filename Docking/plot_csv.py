#!/usr/bin/env python3
"""
Parse the FMN–fe4 distance CSV, plot distances, and export
the model IDs that fall below a threshold.
"""

import sys as _sys, pathlib as _pathlib
_sys.path.insert(0, str(_pathlib.Path(__file__).parents[1]))
from IspG.WP0_clean.Analysis.scripts.shared.constants import OKABE_ITO
from IspG.WP0_clean.Analysis.scripts.shared.plot_utils import set_pub_style

import pandas as pd
import matplotlib.pyplot as plt


def plot_and_export(csv_file, threshold=20.0, output_csv="models_below_threshold_open.csv"):
    set_pub_style()

    # Load CSV
    df = pd.read_csv(csv_file)

    dist_col = "min_dist_FMN_fe4_Angstrom"
    model_col = "model"

    if dist_col not in df.columns:
        raise ValueError(f"Distance column '{dist_col}' not found.")
    if model_col not in df.columns:
        raise ValueError(f"Model column '{model_col}' not found.")

    distances = df[dist_col].values
    models = df[model_col].values
    x = range(1, len(df) + 1)

    # Boolean mask: distances < threshold
    below = distances < threshold

    # --- Plot ---
    plt.figure(figsize=(10, 5))
    plt.scatter([i for i, b in zip(x, below) if b],
                distances[below],
                color=OKABE_ITO["vermillion"], label=f"< {threshold} Å")

    plt.scatter([i for i, b in zip(x, below) if not b],
                distances[~below],
                color=OKABE_ITO["blue"], label=f"≥ {threshold} Å")

    plt.xlabel("Model index")
    plt.ylabel("FMN–fe4 minimum distance (Å)")
    plt.title("FMN–fe4 Minimum Distance per HDOCK Model")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    plt.savefig("fmn_fe4_distances_plot_open.png", dpi=300)
    plt.show()

    # --- Export models below threshold ---
    df_below = df[df[dist_col] < threshold]
    df_below.to_csv(output_csv, index=False)

    print(f"Saved {len(df_below)} models below {threshold} Å to: {output_csv}")


if __name__ == "__main__":
    plot_and_export("fmn_sf4_fe4_mindist_open.csv")
