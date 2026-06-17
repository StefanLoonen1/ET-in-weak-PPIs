import sys as _sys, pathlib as _pathlib
_sys.path.insert(0, str(_pathlib.Path(__file__).parents[1]))

import csv
import numpy as np
from pymol import cmd

def get_principal_axes(selection="all"):
    coords = cmd.get_coords(selection)
    if coords is None:
        raise ValueError(f"No coordinates returned for selection: {selection}")

    # Center coordinates
    center = coords.mean(axis=0)
    coords_centered = coords - center

    # PCA = eigenvectors of covariance matrix
    cov = np.cov(coords_centered.T)
    evals, evecs = np.linalg.eigh(cov)

    # Sort by eigenvalue size
    order = np.argsort(evals)[::-1]
    evals = evals[order]
    evecs = evecs[:, order]

    axes = [tuple(evecs[:, i]) for i in range(3)]
    return tuple(center), tuple(evals), axes


def save_axes_csv(filename="principal_axes.csv", selection="all"):
    """Write center + axes vectors to a CSV file."""
    center, moments, axes = get_principal_axes(selection)

    with open(filename, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["Label", "X", "Y", "Z"])

        # Center
        writer.writerow(["Center"] + list(center))

        # Axes
        for i, axis in enumerate(axes, start=1):
            writer.writerow([f"Axis_{i}"] + list(axis))

    print(f"Principal axes written to: {filename}")
