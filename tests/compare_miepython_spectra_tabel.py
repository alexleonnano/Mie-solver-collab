#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Monday August 31 2026

Used `calculate_spectra_table.py` to generate the Wavelength vs Radii spectra table 
for silicon from `materails/silicon.csv` (Amorphous Silicon - Pierce 1972) 
    -> generated spectra table `test_sca_amor_silicon_Pierce_1972.csv`

The reference spectra table is `silicon_σsca - [400 - 900 nm] - Air - amorphous - Pierce 1972.csv`. 
It was calculated using the same refractive index file (interpolated in a similar manner to 
`src.lambda_interpolate`) in a air medium ($n=1.0003$) uisng a `wolfram` code (Mathematica).

> The reference file is the scattering *cross section* σ_sca in m² (radius in nm), so it is
> converted to an efficiency with Q_sca = σ_sca / (π r²) before comparing.

@author: william.mcm.p

Modified on December 14 2026 -- Sorry for the MIA - Alex
"""


import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

DATA_DIR = Path(__file__).parent


def load_table(path, radius_scale=1.0):
    """Load a Wavelength (rows) vs Radius (columns) table with float, rounded labels in nm. The rounding was made to match the original reference table"""
    df = pd.read_csv(path, index_col=0)
    df.columns = np.round(df.columns.astype(float) * radius_scale, 6)
    df.index = np.round(df.index.astype(float), 6)
    return df.sort_index(axis=0).sort_index(axis=1)


def geometric_cross_section(radius_nm):
    """π r² in m², with r given in nm. Useful for exchanging quickly between Q and σ"""
    return np.pi * (np.asarray(radius_nm, dtype=float) * 1e-9) ** 2


# miepython cross section estimation 
miepython_df = load_table(DATA_DIR / 'miepython_sca_amor_silicon_Pierce_1972.csv')
mp_df = miepython_df.multiply(geometric_cross_section(miepython_df.columns), axis = "columns")

# PyMieScatt cross section estimation 
ps_sca_df = load_table(DATA_DIR / 'pymiescatt_sca_amor_silicon_Pierce_1972.csv')
ps_df = ps_sca_df.multiply(geometric_cross_section(ps_sca_df.columns), axis = "columns")

# William Scat. reference spectra (σ_sca in m²) -> Left as cross section, it is the same anyways.
w_sca_df = load_table(DATA_DIR / 'silicon_σsca - [400 - 900 nm] - Air - amorphous - Pierce 1972.csv')

#  --------------------------------------
#  -- Plot 1: Specific radii compare --
#  --------------------------------------

radius = 85.0  # nm, must exist in all three tables (multiples of 5 nm between 5 and 145)

fig, ax = plt.subplots(1)
ax.plot(w_sca_df.index, w_sca_df[radius], label='William')
ax.plot(mp_df.index, mp_df[radius], '--', label='miepython')
ax.plot(ps_df.index, ps_df[radius], ':', label='PyMieScatt')

ax.legend()
ax.set_xlabel("Wavelength (nm)")
ax.set_ylabel("Scattering cross section $σ_{sca}$")
ax.set_xlim(400, 900)
ax.set_title(f'Scattering cross section of amorphous silicon (r={radius:g} nm)')
fig.tight_layout()


#  -------------------------------------------------
#  -- Plot 2: residual maps between each pair --
#  -------------------------------------------------

def plot_residuals(ref_df, test_df, ref_label, test_label):
    """Show both spectra tables and their residuals (ref - test) on the common grid."""
    common_wl = ref_df.index.intersection(test_df.index)
    common_radii = ref_df.columns.intersection(test_df.columns)

    wl_min, wl_max = common_wl.min(), common_wl.max()
    rad_min, rad_max = common_radii.min(), common_radii.max()

    # Crop each table to the overlapping range
    crop_ref = ref_df.loc[wl_min:wl_max, rad_min:rad_max]
    crop_test = test_df.loc[wl_min:wl_max, rad_min:rad_max]

    # Matching grid points for residuals
    residuals = ref_df.loc[common_wl, common_radii] - test_df.loc[common_wl, common_radii]
    abs_max = float(residuals.abs().max().max())
    rms = float(np.sqrt((residuals ** 2).mean().mean()))
    print(f"{ref_label} - {test_label}: RMS = {rms:.3e}, max |diff| = {abs_max:.3e} "
          f"on {residuals.shape} grid")

    # Shared colour scale for the two spectra
    vmin = min(crop_ref.values.min(), crop_test.values.min())
    vmax = max(crop_ref.values.max(), crop_test.values.max())

    fig, axes = plt.subplots(1, 3, figsize=(18, 5))
    extent = [rad_min, rad_max, wl_max, wl_min]

    im1 = axes[0].imshow(crop_ref.values, extent=extent, aspect="auto", cmap="viridis", vmin=vmin, vmax=vmax)
    axes[0].set_title(f"{ref_label} {crop_ref.shape}")
    fig.colorbar(im1, ax=axes[0], label="$σ_{sca}$")

    im2 = axes[1].imshow(crop_test.values, extent=extent, aspect="auto", cmap="viridis", vmin=vmin, vmax=vmax)
    axes[1].set_title(f"{test_label} {crop_test.shape}")
    fig.colorbar(im2, ax=axes[1], label="$σ_{sca}$")

    im3 = axes[2].imshow(residuals.values, extent=extent, aspect="auto", cmap="bwr", vmin=-abs_max, vmax=abs_max)
    axes[2].set_title(f"Residuals (Intersect Grid: {residuals.shape})\n"
                      f"{ref_label} - {test_label}  (RMS {rms:.2e})")
    fig.colorbar(im3, ax=axes[2], label="Difference of $σ_{sca}$")

    for ax in axes:
        ax.set_xlabel("Particle Radius (nm)")
        ax.set_ylabel("Wavelength (nm)")
        ax.set_xlim(rad_min, rad_max)
        ax.set_ylim(wl_max, wl_min)

    fig.tight_layout()
    return residuals


res_w_mp = plot_residuals(w_sca_df, mp_df, "William", "miepython")
res_w_ps = plot_residuals(w_sca_df, ps_df, "William", "PyMieScatt")
res_mp_ps = plot_residuals(mp_df, ps_df, "miepython", "PyMieScatt")

plt.show()
