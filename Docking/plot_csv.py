#!/usr/bin/env python3
"""
Parse the FMN–fe4 distance CSV, plot distances, and export
the model IDs that fall below a threshold.
"""

import pandas as pd
import matplotlib.pyplot as plt

OKABE_ITO = {
    "black":          "#000000",
    "orange":         "#E69F00",
    "sky":            "#56B4E9",
    "bluish_green":   "#009E73",
    "yellow":         "#F0E442",
    "blue":           "#0072B2",
    "vermillion":     "#D55E00",
    "reddish_purple": "#CC79A7",
}


def set_pub_style(font_size: float = 8.0, line_width: float = 0.8, tick_size: float = 3.5) -> None:
    """Apply a minimal, publication-ready matplotlib rcParams style."""
    plt.rcParams.update({
        "font.family":        "sans-serif",
        "font.sans-serif":    ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size":          font_size,
        "axes.labelsize":     font_size,
        "axes.titlesize":     font_size,
        "xtick.labelsize":    font_size - 1,
        "ytick.labelsize":    font_size - 1,
        "legend.fontsize":    font_size - 1,
        "axes.linewidth":     line_width,
        "lines.linewidth":    line_width,
        "xtick.major.width":  line_width,
        "ytick.major.width":  line_width,
        "xtick.major.size":   tick_size,
        "ytick.major.size":   tick_size,
        "xtick.direction":    "out",
        "ytick.direction":    "out",
        "axes.spines.top":    False,
        "axes.spines.right":  False,
        "figure.dpi":         300,
        "savefig.dpi":        300,
        "savefig.bbox":       "tight",
        "pdf.fonttype":       42,
        "ps.fonttype":        42,
    })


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
