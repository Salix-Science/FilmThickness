"""
FilmThickness.py
Thin-film optical metrology — generalized TMM stack
Willow Valeria Pichardo 2026

Stack convention (top to bottom in UI):
  Row 0 … Row N-2 : film layers  (have thickness)
  Row N-1          : substrate    (virtually-infinite, thickness greyed out)
"""

import math
import cmath
import os
import csv
import re
from datetime import datetime
import numpy as np
from scipy import optimize
from scipy.optimize import lsq_linear
from scipy.signal import find_peaks
import tkinter as tk
from tkinter import filedialog, messagebox, simpledialog
import tkinter.ttk as ttk
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
import pandas as pd

print("OxideThickness Calculator — Willow Valeria Pichardo 2026")

# Auto-save log path
LOG_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "OxideThickness_session_log.csv")
LOG_FIELDNAMES = ["timestamp", "sample", "ref", "stack", "scale", "offset", "rmse", "results"]

# Excel template — always in the same folder as script
TEMPLATE_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "Sample Template.xlsx")

# Fixed wavelength window used to select which portion of the full
# spectrum populates the Data Table sheet on template export (CopyPaste
# always gets the full spectrum regardless)
CALC_RANGE_NM = (400, 1000)

# Default wavelength window the fit runs over (nm). This is only the
# starting value — it's editable at runtime via the "Fit wavelength
# window" boxes in the UI, and applied at fit time so it can be changed
# without reloading any files.
DEFAULT_FIT_RANGE_NM = (450, 700)

# ─────────────────────────────────────────────────────────────────────────────
#  OPTICAL CONSTANTS
# ─────────────────────────────────────────────────────────────────────────────

def n_SiO2(wavelength_nm):
    """Sellmeier equation — Malitson coefficients."""
    wl = wavelength_nm / 1000.0
    return complex(math.sqrt(
        1.0
        + (0.6961663 * wl**2) / (wl**2 - 0.0046791)
        + (0.4079426 * wl**2) / (wl**2 - 0.0135121)
        + (0.8974794 * wl**2) / (wl**2 - 97.9340025)
    ), 0.0)


def n_Si(wavelength_nm):
    """Palik lookup table for silicon, 400–790 nm."""
    wl_data = list(range(400, 800, 10))
    n_data = [
        5.570, 5.180, 4.820, 4.560, 4.340, 4.180, 4.080, 3.980, 3.910, 3.860,
        3.820, 3.790, 3.760, 3.740, 3.720, 3.710, 3.690, 3.680, 3.670, 3.660,
        3.650, 3.640, 3.630, 3.630, 3.620, 3.610, 3.610, 3.600, 3.600, 3.590,
        3.590, 3.580, 3.580, 3.570, 3.570, 3.560, 3.560, 3.550, 3.550, 3.540,
    ]
    k_data = [
        0.387, 0.272, 0.174, 0.110, 0.070, 0.044, 0.028, 0.018, 0.011, 0.007,
        0.004, 0.003, 0.002, 0.001, 0.001, 0.000, 0.000, 0.000, 0.000, 0.000,
        0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000,
        0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000,
    ]
    n = np.interp(wavelength_nm, wl_data, n_data)
    k = np.interp(wavelength_nm, wl_data, k_data)
    return complex(n, k)


def n_Ti(wavelength_nm):
    """Jaiswal et al. 2016, DC magnetron sputtered Ti, ellipsometry."""
    Ti_wl = [397, 413, 431, 451, 471, 496, 521, 549, 582, 617, 659, 704]
    Ti_n  = [1.60, 1.62, 1.65, 1.67, 1.69, 1.71, 1.73, 1.75, 1.82, 1.90, 1.96, 2.02]
    Ti_k  = [2.75, 2.82, 2.88, 2.93, 2.98, 3.02, 3.06, 3.10, 3.22, 3.35, 3.44, 3.52]
    n = np.interp(wavelength_nm, Ti_wl, Ti_n)
    k = np.interp(wavelength_nm, Ti_wl, Ti_k)
    return complex(n, k)


def n_Ag(wavelength_nm):
    """Johnson & Christy Ag optical constants, 400–700 nm."""
    Ag_wl = [400, 420, 440, 460, 480, 500, 520, 540, 560, 580,
             600, 620, 640, 660, 680, 700]
    Ag_n  = [0.173, 0.160, 0.149, 0.142, 0.142, 0.150, 0.157, 0.144, 0.132, 0.130,
             0.131, 0.140, 0.140, 0.148, 0.143, 0.145]
    Ag_k  = [1.95,  2.09,  2.21,  2.36,  2.50,  2.65,  2.80,  2.95,  3.06,  3.16,
             3.25,  3.33,  3.42,  3.51,  3.61,  3.71]
    n = np.interp(wavelength_nm, Ag_wl, Ag_n)
    k = np.interp(wavelength_nm, Ag_wl, Ag_k)
    return complex(n, k)


def n_ITO(wavelength_nm, k_scale=1.0):
    """
    Mergel & Qiao 2002 (J. Appl. Phys.), DC magnetron sputtered ITO,
    90% In2O3 / 10% SnO2, ~100 nm film. Representative of sputtered films.
    k_scale multiplies the extinction coefficient to adjust absorption.
    """
    ITO_wl = [400, 420, 440, 460, 480, 500, 520, 540, 560, 580,
               600, 620, 640, 660, 680, 700]
    ITO_n  = [2.05, 2.02, 1.99, 1.97, 1.95, 1.93, 1.92, 1.90, 1.89, 1.88,
               1.87, 1.86, 1.85, 1.84, 1.83, 1.82]
    ITO_k  = [0.060, 0.045, 0.032, 0.022, 0.015, 0.010, 0.007, 0.005, 0.003, 0.002,
               0.001, 0.001, 0.001, 0.000, 0.000, 0.000]
    n = np.interp(wavelength_nm, ITO_wl, ITO_n)
    k = np.interp(wavelength_nm, ITO_wl, ITO_k) * k_scale
    return complex(n, k)


# Global k-scale for ITO (modified by slider, used in TMM calls)
_ITO_k_scale = 1.0


def n_ITO_scaled(wavelength_nm):
    """Wrapper that applies the current global k-scale."""
    return n_ITO(wavelength_nm, k_scale=_ITO_k_scale)


def n_Si_reflectance(wavelength_nm):
    """Bare Si reflectance R = |r|^2 at air/Si interface (normal incidence)."""
    n0 = 1.0
    n1 = n_Si(wavelength_nm)
    r = (n0 - n1) / (n0 + n1)
    return abs(r) ** 2


# ─────────────────────────────────────────────────────────────────────────────
#  MATERIAL LIBRARY
#  Maps display name → optical constant function
#  To add a new material: one line here, it appears in every dropdown.
# ─────────────────────────────────────────────────────────────────────────────

MATERIALS = {
    "SiO2": n_SiO2,
    "Ti":   n_Ti,
    "Ag":   n_Ag,
    "Si":   n_Si,
    "ITO":  n_ITO_scaled,
}

MATERIAL_NAMES = list(MATERIALS.keys())

# Sensible default thickness (nm) per material for initialising the UI
DEFAULT_THICKNESS = {
    "SiO2": 100.0,
    "Ti":   7.0,
    "Ag":   200.0,
    "Si":   None,   # substrate
    "ITO":  200.0,
}

# Default search bounds (nm) per material for coarse grid search
DEFAULT_BOUNDS = {
    "SiO2": (50.0,   3000.0),
    "Ti":   (1.0,    30.0),
    "Ag":   (50.0,   500.0),
    "Si":   (0.0,    0.0),    # substrate — never fitted
    "ITO":  (50.0,   3000.0),
}


# ─────────────────────────────────────────────────────────────────────────────
#  IMPORTED n,k MATERIALS
#  Import via the "Import n,k" button. Each import is saved as a normalized
#  CSV (wavelength_nm, n, k) in ./materials/ and reloaded on every startup.
# ─────────────────────────────────────────────────────────────────────────────

NK_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "materials")

BUILTIN_MATERIALS = set(MATERIALS.keys())

# Valid wavelength span (nm) of every tabulated material. (None, None) = analytic.
MATERIAL_RANGES = {
    "SiO2": (None, None),
    "Si":   (400.0, 790.0),
    "Ti":   (397.0, 704.0),
    "Ag":   (400.0, 700.0),
    "ITO":  (400.0, 700.0),
}


def parse_nk_file(path):
    """
    Parse tabulated optical constants. Returns (wl_nm, n, k, k_flipped).

    Accepts:
      - 3 columns: wavelength, n, k
      - 2 columns: wavelength, n           (k = 0)
      - refractiveindex.info export: a 'wl,n' block then a 'wl,k' block
    Delimiters: comma, tab, semicolon, or whitespace. Text lines are headers.
    Wavelength units auto-detected: max < 50 → µm (converted), else nm.
    """
    blocks, current = [], None
    with open(path, newline="", encoding="utf-8-sig") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            toks = [t for t in re.split(r"[,\t; ]+", line) if t]
            try:
                vals = [float(t) for t in toks]
            except ValueError:                       # header → new block
                current = {"header": [t.lower() for t in toks], "rows": []}
                blocks.append(current)
                continue
            if current is None:
                current = {"header": [], "rows": []}
                blocks.append(current)
            current["rows"].append(vals)

    blocks = [b for b in blocks if b["rows"]]
    if not blocks:
        raise ValueError("No numeric data found in file.")

    def to_array(b):
        width = min(len(r) for r in b["rows"])
        return np.array([r[:width] for r in b["rows"]], dtype=float)

    if len(blocks) == 1:
        a = to_array(blocks[0])
        if a.shape[1] >= 3:
            wl, n, k = a[:, 0], a[:, 1], a[:, 2]
        elif a.shape[1] == 2:
            wl, n, k = a[:, 0], a[:, 1], np.zeros(len(a))
        else:
            raise ValueError("Need at least wavelength and n columns.")
    else:
        n_blk = k_blk = None
        for b in blocks:
            hdr = " ".join(b["header"])
            if k_blk is None and re.search(r"\bk\b", hdr):
                k_blk = to_array(b)
            elif n_blk is None and re.search(r"\bn\b", hdr):
                n_blk = to_array(b)
        if n_blk is None:
            n_blk = to_array(blocks[0])
        if k_blk is None:
            k_blk = to_array(blocks[1])
        if n_blk.shape[1] < 2 or k_blk.shape[1] < 2:
            raise ValueError("Each n / k block needs wavelength and value columns.")
        wl, n = n_blk[:, 0], n_blk[:, 1]
        kw = k_blk[:, 0]
        # Keep only the span where BOTH n and k exist — no extrapolation
        keep = (wl >= kw.min()) & (wl <= kw.max())
        wl, n = wl[keep], n[keep]
        order_k = np.argsort(kw)
        k = np.interp(wl, kw[order_k], k_blk[order_k, 1])

    wl, idx = np.unique(wl, return_index=True)       # sorts + dedupes
    n, k = n[idx], k[idx]
    if len(wl) < 2:
        raise ValueError("Fewer than 2 usable points after parsing.")
    if not (np.all(np.isfinite(n)) and np.all(np.isfinite(k))):
        raise ValueError("File contains non-finite n or k values.")

    if wl.max() < 50:                                # µm → nm
        wl = wl * 1000.0

    k_flipped = bool(np.any(k < 0))
    k = np.abs(k)                                    # enforce N = n + ik
    return wl, n, k, k_flipped


def make_nk_func(wl_nm, n, k, name):
    """Interpolating optical-constant function, same signature as n_Si etc."""
    wl_nm, n, k = (np.asarray(a, dtype=float) for a in (wl_nm, n, k))
    def n_func(wavelength_nm):
        return complex(np.interp(wavelength_nm, wl_nm, n),
                       np.interp(wavelength_nm, wl_nm, k))
    n_func.__name__ = f"n_{name}"
    return n_func


def register_material(name, n_func, wl_range,
                      default_d=100.0, bounds=(1.0, 3000.0)):
    MATERIALS[name] = n_func
    if name not in MATERIAL_NAMES:
        MATERIAL_NAMES.append(name)
    MATERIAL_RANGES[name] = wl_range
    DEFAULT_THICKNESS.setdefault(name, default_d)
    DEFAULT_BOUNDS.setdefault(name, bounds)


# name -> (wl_nm, n, k) for every imported (non-built-in) material
IMPORTED_NK = {}


def nk_path(name):
    return os.path.join(NK_DIR, f"{name}.csv")


def material_name_taken(name):
    """
    True if `name` collides with any existing material or saved file.
    Case-insensitive: Windows treats 'TiN.csv' and 'tin.csv' as the same file,
    and two dropdown entries differing only in case is asking for a mistake.
    """
    low = name.lower()
    if any(m.lower() == low for m in MATERIALS):
        return True
    if os.path.isdir(NK_DIR):
        return any(os.path.splitext(f)[0].lower() == low
                   for f in os.listdir(NK_DIR) if f.lower().endswith(".csv"))
    return False


def unregister_material(name):
    """Remove an imported material from every lookup table. Built-ins refused."""
    if name in BUILTIN_MATERIALS:
        raise ValueError(f"'{name}' is built in and can't be removed.")
    MATERIALS.pop(name, None)
    if name in MATERIAL_NAMES:
        MATERIAL_NAMES.remove(name)
    MATERIAL_RANGES.pop(name, None)
    DEFAULT_THICKNESS.pop(name, None)
    DEFAULT_BOUNDS.pop(name, None)
    IMPORTED_NK.pop(name, None)


def save_nk_file(name, wl, n, k):
    os.makedirs(NK_DIR, exist_ok=True)
    path = nk_path(name)
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["wavelength_nm", "n", "k"])
        for row in zip(wl, n, k):
            w.writerow([f"{row[0]:.4f}", f"{row[1]:.6f}", f"{row[2]:.6f}"])
    return path


def load_materials_dir():
    """Load every saved material in NK_DIR. Returns list of names loaded."""
    loaded = []
    if not os.path.isdir(NK_DIR):
        return loaded
    for fname in sorted(os.listdir(NK_DIR)):
        if not fname.lower().endswith(".csv"):
            continue
        name = os.path.splitext(fname)[0]
        if name in BUILTIN_MATERIALS:
            print(f"Skipped {fname}: name collides with built-in material.")
            continue
        try:
            wl, n, k, _ = parse_nk_file(os.path.join(NK_DIR, fname))
            register_material(name, make_nk_func(wl, n, k, name),
                              (float(wl[0]), float(wl[-1])))
            IMPORTED_NK[name] = (wl, n, k)
            loaded.append(name)
        except Exception as e:
            print(f"Skipped material file {fname}: {e}")
    return loaded


# ─────────────────────────────────────────────────────────────────────────────
#  TRANSFER MATRIX METHOD
# ─────────────────────────────────────────────────────────────────────────────

def _layer_matrix(n_complex, d_nm, wavelength_nm):
    """2×2 transfer matrix for a single layer at normal incidence."""
    delta = 2.0 * cmath.pi * n_complex * d_nm / wavelength_nm
    cos_d = cmath.cos(delta)
    sin_d = cmath.sin(delta)
    return [
        [cos_d,                    -1j * sin_d / n_complex],
        [-1j * n_complex * sin_d,  cos_d                  ],
    ]


def _matmul2x2(A, B):
    """Multiply two 2×2 matrices stored as lists-of-lists."""
    return [
        [A[0][0]*B[0][0] + A[0][1]*B[1][0],
         A[0][0]*B[0][1] + A[0][1]*B[1][1]],
        [A[1][0]*B[0][0] + A[1][1]*B[1][0],
         A[1][0]*B[0][1] + A[1][1]*B[1][1]],
    ]


def tmm_reflectance_general(wavelength_nm, layers):
    """
    Reflectance of an arbitrary stack at normal incidence using TMM.

    Parameters
    ----------
    wavelength_nm : float
    layers        : list of (n_func, thickness_nm)
                    The LAST entry is treated as the semi-infinite substrate
                    (its thickness is ignored). All preceding entries are films.

    Returns
    -------
    R : float  reflectance (0–1)
    """
    n0 = 1.0003  # air

    # Substrate refractive index (last layer, semi-infinite)
    nS = layers[-1][0](wavelength_nm)

    # Build total transfer matrix from film layers (all except last)
    M_total = None
    for n_func, d in layers[:-1]:
        n_val = n_func(wavelength_nm)
        M_i   = _layer_matrix(n_val, d, wavelength_nm)
        M_total = M_i if M_total is None else _matmul2x2(M_total, M_i)

    # If there are no film layers (substrate only), R = Fresnel at air/substrate
    if M_total is None:
        r = (n0 - nS) / (n0 + nS)
        return abs(r) ** 2

    m11, m12 = M_total[0][0], M_total[0][1]
    m21, m22 = M_total[1][0], M_total[1][1]

    numerator   = (m11 + m12 * nS) * n0 - (m21 + m22 * nS)
    denominator = (m11 + m12 * nS) * n0 + (m21 + m22 * nS)
    r = numerator / denominator

    return abs(r) ** 2


# ─────────────────────────────────────────────────────────────────────────────
#  SPECTRUM LOADING
# ─────────────────────────────────────────────────────────────────────────────

def load_spectrum(filepath):
    """
    Load an OceanView CSV file.

    Returns the full (wavelengths_nm, counts) arrays as they appear in the
    file. The window the fit actually runs over is no longer baked in here
    — it's applied later, at fit time, from the "Fit wavelength window"
    boxes in the UI, so it can be changed without reloading files.
    """
    df = pd.read_csv(filepath, skiprows=14, header=None,
                     names=["wavelength", "counts"],
                     sep=r"\s+|,", engine="python")
    df = df.dropna()
    df["wavelength"] = pd.to_numeric(df["wavelength"], errors="coerce")
    df["counts"]     = pd.to_numeric(df["counts"],     errors="coerce")
    df = df.dropna()

    wl = df["wavelength"].to_numpy()
    cn = df["counts"].to_numpy()

    return wl, cn


# ─────────────────────────────────────────────────────────────────────────────
#  FFT COARSE THICKNESS ESTIMATE
# ─────────────────────────────────────────────────────────────────────────────

def estimate_thickness_fft(wavelengths, R_measured, n_func, n_samples=4096):
    """
    Estimate a single film's thickness from its fringe spacing via FFT.

    Physics
    -------
    Thin-film reflectance oscillates like cos(4*pi*n*d/lambda). That is NOT
    periodic in wavelength (fringes widen at longer lambda) but IS periodic
    in wavenumber nu = 1/lambda:

        cos(4*pi*n*d*nu) = cos(2*pi * (2*n*d) * nu)

    so in nu-space it's a pure sinusoid with spatial frequency
        F = 2*n*d     (cycles per unit of nu)
    An FFT of R vs. a UNIFORMLY sampled nu grid gives F as the location of
    the dominant peak; thickness follows directly as d = F / (2*n).

    Returns
    -------
    d_est : float or None   — estimated thickness in nm (None if no usable
                               peak could be found, e.g. too few fringes)
    n_avg : float or None   — refractive index used for the conversion
    """
    wavelengths = np.asarray(wavelengths, dtype=float)
    R_measured  = np.asarray(R_measured,  dtype=float)

    if len(wavelengths) < 20:
        return None, None

    nu    = 1.0 / wavelengths
    order = np.argsort(nu)                 # nu decreases as wavelength increases
    nu_s, R_s = nu[order], R_measured[order]

    # Reliability check FIRST, on the ORIGINAL data at its native sample
    # density (not the resampled/interpolated grid below) — a real fringe
    # pattern needs at least one full oscillation, one peak AND one trough,
    # to be trustworthy. Thin films (e.g. ~100 nm SiO2) show less than one
    # fringe across a 450-700 nm window; an FFT on that just returns a
    # windowing artifact, not the true (sub-Nyquist) frequency.
    #
    # This has to run on R_s (native ~hundreds of points), not on a
    # resampled 4096-point array: interpolating first correlates noise
    # across many resampled points, so a smoothing window sized for the
    # dense grid ends up averaging over too few *independent* real
    # measurements to actually suppress it, and noise wiggles survive to
    # masquerade as a fringe. That false positive is worse than missing a
    # real one — it hands back a confident but wrong thickness.
    span = R_s.max() - R_s.min()
    if span <= 0:
        return None, None

    smooth_win = max(5, len(R_s) // 15)
    kernel     = np.ones(smooth_win) / smooth_win
    R_padded   = np.pad(R_s, smooth_win, mode='reflect')
    R_smooth   = np.convolve(R_padded, kernel, mode='same')[smooth_win:-smooth_win]

    prominence   = 0.12 * span
    min_distance = max(3, len(R_s) // 20)   # extrema must be >=5% of the range apart
    peaks, _   = find_peaks(R_smooth,  prominence=prominence, distance=min_distance)
    troughs, _ = find_peaks(-R_smooth, prominence=prominence, distance=min_distance)
    # Ignore extrema in the outer 5% of the window — least reliable region
    # even with reflect-padding, and a fringe not crossed in the interior
    # isn't one we can trust the position of.
    edge = max(1, int(0.05 * len(R_smooth)))
    peaks   = peaks[(peaks >= edge) & (peaks < len(R_smooth) - edge)]
    troughs = troughs[(troughs >= edge) & (troughs < len(R_smooth) - edge)]
    if len(peaks) < 1 or len(troughs) < 1:
        return None, None   # less than one full fringe — FFT would be unreliable

    # Resample onto a uniform nu grid — required for the FFT itself
    nu_uniform = np.linspace(nu_s[0], nu_s[-1], n_samples)
    R_uniform  = np.interp(nu_uniform, nu_s, R_s)

    # Remove the DC level / slow trend and window to reduce spectral leakage
    R_detrend  = R_uniform - np.mean(R_uniform)
    R_windowed = R_detrend * np.hanning(len(R_detrend))

    # Zero-pad before the FFT. The true frequency RESOLUTION is fixed by
    # the measured nu-span (can't be improved — that's a hard physical
    # limit from only having 450-700 nm to look at), but zero-padding
    # interpolates the spectrum onto a finer grid so the peak of that
    # fixed-resolution lobe can be LOCATED far more precisely instead of
    # snapping to whichever coarse native bin happens to be closest.
    n_padded = int(2 ** np.ceil(np.log2(len(R_windowed) * 16)))
    d_nu     = nu_uniform[1] - nu_uniform[0]
    spectrum = np.fft.rfft(R_windowed, n=n_padded)
    freqs    = np.fft.rfftfreq(n_padded, d=d_nu)   # cycles per unit nu
    mag      = np.abs(spectrum)

    # Zero out DC + everything below the fundamental resolvable frequency
    # (1/nu_span) — that region is trend/leakage, not a real fringe.
    nu_span     = nu_uniform[-1] - nu_uniform[0]
    f_min_valid = 0.5 / nu_span
    mag[freqs < f_min_valid] = 0.0

    if not np.any(mag > 0):
        return None, None

    F_peak = freqs[np.argmax(mag)]         # = 2 * n * d

    n_avg = float(np.mean([np.real(n_func(w)) for w in wavelengths]))
    if n_avg <= 0 or F_peak <= 0:
        return None, n_avg

    return float(F_peak / (2.0 * n_avg)), n_avg


# ─────────────────────────────────────────────────────────────────────────────
#  FITTING  —  generalized
# ─────────────────────────────────────────────────────────────────────────────

def fit_thickness_general(wavelengths, R_measured, fixed_layers, fitted_indices, bounds, x0,
                           verbose=True):
    """
    Fit thicknesses of selected layers to minimise mean-normalised shape residual.

    Parameters
    ----------
    wavelengths    : 1-D array, nm
    R_measured     : 1-D array, normalised reflectance
    fixed_layers   : list of (n_func, thickness_nm | None)
                     None means this layer's thickness is a free parameter.
    fitted_indices : list of int — indices into fixed_layers that are free
    bounds         : list of (min, max) tuples, one per fitted layer.
                     Used only as a FALLBACK when FFT can't produce an
                     estimate (too few fringes) or when more than one layer
                     is being fitted simultaneously (FFT peaks can't be
                     unambiguously assigned to individual layers in that case).
    x0             : list of float, initial guesses, one per fitted layer.
                     Used only as the fallback initial guess (see above).

    Returns
    -------
    result : scipy OptimizeResult   (result.x = fitted thicknesses in order)
    """
    # ── Stage 0: FFT coarse estimate (single free-thickness layer only) ─────
    # With one free layer, the dominant fringe frequency in the measured
    # spectrum unambiguously belongs to that layer, so the FFT estimate can
    # replace both the manual initial guess AND the manual search bounds.
    # With 2+ free layers, multiple fringe frequencies are superimposed and
    # can't be reliably assigned to individual layers, so we fall back to
    # the grid search over the user-supplied bounds for those.
    fft_bounds = list(bounds)
    fft_x0     = list(x0)

    if len(fitted_indices) == 1:
        fi          = fitted_indices[0]
        layer_nfunc = fixed_layers[fi][0]
        d_fft, n_avg = estimate_thickness_fft(wavelengths, R_measured, layer_nfunc)

        if d_fft is not None and d_fft > 0:
            lo, hi = max(1.0, 0.5 * d_fft), 1.5 * d_fft
            fft_bounds = [(lo, hi)]
            fft_x0     = [d_fft]
            if verbose:
                print(f"FFT estimate: d ≈ {d_fft:.1f} nm (n_avg={n_avg:.3f})  "
                      f"→ search window [{lo:.0f}, {hi:.0f}] nm")
        else:
            if verbose:
                print("FFT estimate unavailable (too few fringes) — "
                      "falling back to manual bounds/guess.")

    bounds = fft_bounds
    x0     = fft_x0

    # ── Thickness search via variable projection ─────────────────────────────
    # scale and offset enter R_model = scale*R_theory + offset LINEARLY, so for
    # ANY candidate thickness we can solve for the exact best-fit scale+offset
    # in closed form (one lstsq call) and get that thickness's true best-
    # achievable RMSE immediately. Using that as the search cost means the
    # thickness search always sees each candidate's best possible fit — it
    # can never be fooled into picking a bad thickness because an offset it
    # doesn't know about is distorting the "shape" (the old failure mode:
    # mean-normalized shape cost ignored offset entirely, so Stage 1 could
    # settle on the wrong thickness whenever real data had a background
    # offset, then Stage 2's scale term was left trying to compensate for a
    # thickness that was never right to begin with).
    def _build_layers(params):
        layers_full  = []
        fitted_count = 0
        for layer in fixed_layers:
            n_func = layer[0]
            if layer[1] is None:
                thickness = params[fitted_count]
                fitted_count += 1
            else:
                thickness = layer[1]
            layers_full.append((n_func, thickness))
        return layers_full

    def _best_scale_offset(R_theory):
        # Bounded, not plain lstsq: for sub-fringe films (no oscillation in
        # the visible window) the model's SHAPE barely changes with
        # thickness, so an unconstrained linear fit can chase noise into
        # unphysical territory — e.g. scale < 0, which would mean the
        # measured reflectance goes DOWN wherever the model says it should
        # go up. That's never physically correct, so it's excluded here
        # rather than left for the thickness search to accidentally prefer.
        A = np.vstack([R_theory, np.ones_like(R_theory)]).T
        result = lsq_linear(A, R_measured,
                             bounds=([0.0, -0.3], [10.0, 0.5]))
        scale, offset = result.x
        return float(scale), float(offset)

    def cost_rmse(params):
        layers_full = _build_layers(params)
        R_theory    = np.array([tmm_reflectance_general(w, layers_full)
                                 for w in wavelengths])
        scale, offset = _best_scale_offset(R_theory)
        R_fit = scale * R_theory + offset
        return float(np.sqrt(np.mean((R_fit - R_measured) ** 2)))

    # Coarse grid search (skipped when FFT already pinpointed the layer —
    # the window is narrow enough that L-BFGS-B alone converges reliably;
    # kept for the multi-layer fallback case where the window is wide/manual)
    best_cost = float('inf')
    best_x0   = list(x0)

    grid_step = 10 if len(fitted_indices) == 1 else 50
    for i in range(len(fitted_indices)):
        lo_i, hi_i = bounds[i]
        for d in range(int(lo_i), int(hi_i), grid_step):
            params      = best_x0.copy()
            params[i]   = d
            c           = cost_rmse(params)
            if c < best_cost:
                best_cost   = c
                best_x0[i] = d

    if verbose:
        print(f"Grid search best start: {best_x0}  (RMSE={best_cost:.5f})")

    # Fine thickness optimization
    result_opt = optimize.minimize(
        cost_rmse,
        x0     = best_x0,
        bounds = bounds,
        method = 'L-BFGS-B',
    )
    best_thicknesses = result_opt.x.tolist()

    # Final scale/offset at the optimal thickness — same closed-form fit
    # the search itself was using, so this is consistent by construction.
    layers_full   = _build_layers(best_thicknesses)
    R_theory      = np.array([tmm_reflectance_general(w, layers_full)
                               for w in wavelengths])
    fitted_scale, fitted_offset = _best_scale_offset(R_theory)
    R_fit = fitted_scale * R_theory + fitted_offset
    rmse  = float(np.sqrt(np.mean((R_fit - R_measured) ** 2)))
    if verbose:
        print(f"Final fit (variable projection): scale={fitted_scale:.4f} offset={fitted_offset:.4f}  RMSE={rmse:.6f}")

    # Pack into a result-like object for the caller
    class _Result:
        pass
    result       = _Result()
    result.x     = np.array(best_thicknesses + [fitted_scale, fitted_offset])
    result.fun   = rmse
    result.success = result_opt.success

    if verbose:
        print(f"Final thicknesses: {best_thicknesses}")
        for idx, fi in enumerate(fitted_indices):
            mat = [k for k, v in MATERIALS.items()
                   if v is fixed_layers[fi][0]]
            mat_name = mat[0] if mat else "?"
            print(f"  Layer {fi} ({mat_name}) = {best_thicknesses[idx]:.2f} nm")
        print(f"  Scale  = {fitted_scale:.4f}")
        print(f"  Offset = {fitted_offset:.4f}  RMSE = {rmse:.6f}")

    return result


# ─────────────────────────────────────────────────────────────────────────────
#  BOOTSTRAP STABILITY CHECK
# ─────────────────────────────────────────────────────────────────────────────

def bootstrap_thickness_stability(wavelengths, R_measured, fixed_layers, fitted_indices,
                                   bounds, x0, n_bootstrap=30, seed=None,
                                   progress_callback=None):
    """
    Resample the measured spectrum with replacement and refit each time, to
    check whether the fitted thickness is actually determined by the data
    or is just one of several similarly-good answers.

    This is NOT a check for classic overfitting (too many free parameters —
    not really a risk here, since this model has 2-4 free parameters against
    hundreds of wavelength points). It checks a subtler failure mode that
    behaves the same way in practice: parameter non-identifiability. A low
    RMSE doesn't mean "correct" if several different thicknesses fit the
    data almost equally well — it just means the fit landed on ONE of them.
    Refitting on random resamples of the same data reveals whether the
    landscape actually pins down a unique answer (tight spread) or is flat/
    multi-modal (wide or bimodal spread) — the same information a
    RMSE-vs-thickness scan gives you, but empirically, from the data itself,
    without having to eyeball a landscape plot.

    Parameters
    ----------
    wavelengths, R_measured, fixed_layers, fitted_indices, bounds, x0 :
        same as fit_thickness_general — pass in exactly what you used for
        your real fit.
    n_bootstrap : number of resampled refits. 30 is a reasonable default
        (fast enough for interactive use); use more (e.g. 100-200) for a
        publication-quality confidence interval.
    seed : optional int for reproducible resampling.
    progress_callback : optional callable(i, n_bootstrap) called after each
        replicate — useful for updating a GUI status label without importing
        tkinter into this function.

    Returns
    -------
    dict with:
        'thicknesses' : ndarray, shape (n_bootstrap, n_fitted_layers) —
                         every replicate's fitted thickness(es)
        'mean'        : ndarray, shape (n_fitted_layers,) — mean over replicates
        'std'         : ndarray, shape (n_fitted_layers,) — std over replicates
        'ci_lo'       : ndarray — 2.5th percentile per layer
        'ci_hi'       : ndarray — 97.5th percentile per layer
        'n_failed'    : int — replicates where the optimizer didn't converge
                         (excluded from the stats above)
    """
    rng = np.random.default_rng(seed)
    wavelengths = np.asarray(wavelengths, dtype=float)
    R_measured  = np.asarray(R_measured,  dtype=float)
    n_points    = len(wavelengths)
    n_layers    = len(fitted_indices)

    samples  = []
    n_failed = 0

    for i in range(n_bootstrap):
        idx = rng.choice(n_points, size=n_points, replace=True)
        wl_i = wavelengths[idx]
        R_i  = R_measured[idx]

        try:
            result_i = fit_thickness_general(
                wl_i, R_i, fixed_layers, fitted_indices, bounds, x0,
                verbose=False
            )
            samples.append(result_i.x[:n_layers])
        except Exception:
            n_failed += 1

        if progress_callback is not None:
            progress_callback(i + 1, n_bootstrap)

    samples = np.array(samples)   # shape (n_succeeded, n_layers)

    return {
        'thicknesses': samples,
        'mean':   np.mean(samples, axis=0),
        'std':    np.std(samples, axis=0),
        'ci_lo':  np.percentile(samples, 2.5, axis=0),
        'ci_hi':  np.percentile(samples, 97.5, axis=0),
        'n_failed': n_failed,
    }


def format_bootstrap_report(boot_result, fixed_layers, fitted_indices):
    """Human-readable summary of a bootstrap_thickness_stability() result."""
    lines = []
    n_ok = boot_result['thicknesses'].shape[0]
    lines.append(f"Bootstrap stability ({n_ok} successful refits"
                  + (f", {boot_result['n_failed']} failed" if boot_result['n_failed'] else "")
                  + "):")
    for j, fi in enumerate(fitted_indices):
        mat = [k for k, v in MATERIALS.items() if v is fixed_layers[fi][0]]
        mat_name = mat[0] if mat else "?"
        mean, std = boot_result['mean'][j], boot_result['std'][j]
        lo, hi    = boot_result['ci_lo'][j], boot_result['ci_hi'][j]
        rel_std   = 100 * std / mean if mean else float('nan')
        verdict = ("well-determined" if rel_std < 3 else
                   "marginal — cross-check independently" if rel_std < 10 else
                   "poorly-determined — don't trust this number alone")
        lines.append(f"  Layer {fi} ({mat_name}): {mean:.1f} ± {std:.1f} nm "
                      f"(95% CI [{lo:.1f}, {hi:.1f}])  "
                      f"rel.std={rel_std:.1f}%  → {verdict}")
    return "\n".join(lines)




# ─────────────────────────────────────────────────────────────────────────────
#  GUI
# ─────────────────────────────────────────────────────────────────────────────

class App:
    def __init__(self, root):
        self.root = root
        self.root.title("Oxide Thickness — Generalised TMM")

        self.ref_wl   = None
        self.ref_cn   = None
        self.samp_wl  = None
        self.samp_cn  = None
        self._ref_path  = None   # track loaded file paths
        self._samp_path = None

        # File pair library: list of {"name": str, "ref": path, "samp": path}
        self._file_pairs  = []
        # Session log: list of {"sample": str, "stack": str, "results": str, "rmse": str}
        self._session_log = []
        self._library_win = None   # reference to open library window

        # Load existing session log from disk
        self._load_log_from_disk()

        # State for interactive sliders (populated after fit)
        self._slider_layers_full = None
        self._slider_R_measured  = None
        self._slider_wl          = None   # wavelength grid the fit ran over
        self._thickness_sliders  = []
        self._k_scale_slider     = None

        # Each entry: {"material": StringVar, "thickness": StringVar, "fitted": BooleanVar,
        #              "widgets": [list of tk widgets for this row]}
        self.layer_rows = []
        self._last_fit_inputs = None   # populated after a successful fit; used by Bootstrap Stability

        loaded = load_materials_dir()
        if loaded:
            print(f"Loaded imported materials: {', '.join(loaded)}")

        self._build_ui()
        self._rebuild_layer_rows()   # draw default stack

    # ── Top-level layout ─────────────────────────────────────────────────────

    def _build_ui(self):
        # ── Left panel ───────────────────────────────────────────────────────
        left = tk.Frame(self.root, padx=8, pady=8)
        left.grid(row=0, column=0, sticky="ns")

        # File buttons
        tk.Button(left, text="Load Reference", width=18,
                  command=self.load_reference).grid(row=0, column=0, pady=3)
        tk.Button(left, text="Load Sample", width=18,
                  command=self.load_sample).grid(row=1, column=0, pady=3)
        btn_frame = tk.Frame(left)
        btn_frame.grid(row=0, column=1, rowspan=2, padx=4)
        tk.Button(btn_frame, text="📂 Library", width=10,
                  command=self._open_library).pack(pady=2)
        tk.Button(btn_frame, text="🔬 Acquire", width=10,
                  command=self._open_acquire).pack(pady=2)
        tk.Button(btn_frame, text="🧪 Materials", width=10,
                  command=self._open_materials).pack(pady=2)

        # Number-of-layers spinbox
        tk.Label(left, text="Number of layers:").grid(row=2, column=0, sticky="w", pady=(10, 0))
        self.n_layers_var = tk.IntVar(value=4)
        spinbox = tk.Spinbox(left, from_=2, to=8, width=4,
                             textvariable=self.n_layers_var,
                             command=self._rebuild_layer_rows)
        spinbox.grid(row=2, column=1, sticky="w", pady=(10, 0))

        # Layer table header
        header = tk.Frame(left)
        header.grid(row=3, column=0, columnspan=2, pady=(8, 0))
        tk.Label(header, text="#",        width=2,  anchor="w").grid(row=0, column=0)
        tk.Label(header, text="Material", width=8,  anchor="w").grid(row=0, column=1)
        tk.Label(header, text="d (nm)",   width=8,  anchor="w").grid(row=0, column=2)
        tk.Label(header, text="Fitted?",  width=7,  anchor="w").grid(row=0, column=3)
        tk.Label(header, text="Min",      width=6,  anchor="w").grid(row=0, column=4)
        tk.Label(header, text="Max",      width=6,  anchor="w").grid(row=0, column=5)

        # Frame that holds the dynamic layer rows
        self.layers_frame = tk.Frame(left)
        self.layers_frame.grid(row=4, column=0, columnspan=2)

        # ── Fit wavelength window ─────────────────────────────────────────────
        # The window the fit runs over. Editable at any time; applied when
        # you press "Fit Thickness", so you can re-fit a different band
        # without reloading files.
        fitrange = tk.LabelFrame(left, text="Fit wavelength window (nm)",
                                 padx=4, pady=4)
        fitrange.grid(row=5, column=0, columnspan=2, pady=(8, 0), sticky="ew")
        tk.Label(fitrange, text="Min").grid(row=0, column=0, padx=(0, 2))
        self.fit_lo_var = tk.StringVar(value=str(DEFAULT_FIT_RANGE_NM[0]))
        tk.Entry(fitrange, textvariable=self.fit_lo_var, width=7).grid(
            row=0, column=1, padx=(0, 10))
        tk.Label(fitrange, text="Max").grid(row=0, column=2, padx=(0, 2))
        self.fit_hi_var = tk.StringVar(value=str(DEFAULT_FIT_RANGE_NM[1]))
        tk.Entry(fitrange, textvariable=self.fit_hi_var, width=7).grid(
            row=0, column=3)

        # Fit button + results
        tk.Button(left, text="Fit Thickness", width=18,
                  command=self.run_fit).grid(row=6, column=0, pady=10)
        tk.Button(left, text="Reset Stack", width=10,
                  command=self._reset_stack).grid(row=6, column=1, pady=10)
        tk.Button(left, text="🎲 Bootstrap Stability", width=18,
                  command=self.run_bootstrap).grid(row=7, column=0, columnspan=2, pady=(0, 6))

        self.status_var = tk.StringVar(value="Load reference then sample.")
        tk.Label(left, textvariable=self.status_var,
                 wraplength=200, justify="left").grid(row=8, column=0, columnspan=2)

        self.result_var = tk.StringVar(value="—")
        tk.Label(left, text="Result:", font=("Arial", 10, "bold")).grid(
            row=9, column=0, columnspan=2, pady=(8, 0))
        tk.Label(left, textvariable=self.result_var,
                 font=("Arial", 10), fg="navy", justify="left").grid(
            row=10, column=0, columnspan=2)

        # ── Interactive slider panel (shown after fit) ────────────────────────
        self.slider_frame = tk.LabelFrame(left, text="Manual Adjust", padx=4, pady=4)
        self.slider_frame.grid(row=11, column=0, columnspan=2, pady=(10, 0), sticky="ew")
        # Sliders are built dynamically in _build_sliders() after each fit

        # ── Right panel (plot) ────────────────────────────────────────────────
        plot_frame = tk.Frame(self.root)
        plot_frame.grid(row=0, column=1, sticky="nsew")
        self.root.columnconfigure(1, weight=1)
        self.root.rowconfigure(0, weight=1)

        self.fig = Figure(figsize=(7, 4.5), dpi=100)
        self.ax  = self.fig.add_subplot(111)
        self.ax.set_xlabel("Wavelength (nm)")
        self.ax.set_ylabel("Reflectance")
        self.ax.set_title("Reflectance Spectrum")

        self.canvas = FigureCanvasTkAgg(self.fig, master=plot_frame)
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        NavigationToolbar2Tk(self.canvas, plot_frame)

    # ── Interactive sliders ──────────────────────────────────────────────────

    def _build_sliders(self, layers_full, R_measured, wavelengths,
                       init_offset=0.0, init_scale=1.0):
        """Build sliders + entry boxes for thickness, ITO k-scale, scale, and offset."""
        for w in self.slider_frame.winfo_children():
            w.destroy()
        self._thickness_sliders = []
        self._k_scale_slider    = None
        self._offset_slider     = None
        self._scale_slider      = None
        self._slider_layers_full = [list(l) for l in layers_full]
        self._slider_R_measured  = R_measured
        self._slider_wl          = wavelengths

        def _make_row(parent, row_idx, label_text, var, lo, hi, resolution):
            """Create label + slider + editable entry for one parameter."""
            tk.Label(parent, text=label_text, width=14, anchor="w").grid(
                row=row_idx, column=0, sticky="w")
            s = tk.Scale(parent, variable=var,
                         from_=lo, to=hi, resolution=resolution,
                         orient=tk.HORIZONTAL, length=160,
                         command=lambda val: self._on_slider_change())
            s.grid(row=row_idx, column=1, padx=2)

            entry = tk.Entry(parent, textvariable=var, width=7)
            entry.grid(row=row_idx, column=2, padx=2)
            # Update plot when user presses Enter or leaves the entry box
            entry.bind("<Return>",   lambda e: self._on_slider_change())
            entry.bind("<FocusOut>", lambda e: self._on_slider_change())
            return s, entry

        row = 0
        for i, (n_func, d) in enumerate(layers_full[:-1]):   # skip substrate
            mat_name = next((k for k, v in MATERIALS.items() if v is n_func), "?")
            d_val    = float(d) if d is not None else 100.0
            lo       = max(1.0,  d_val * 0.2)
            hi       = max(10.0, d_val * 3.0)
            var      = tk.DoubleVar(value=d_val)
            _make_row(self.slider_frame, row, f"d {mat_name} (nm)", var, lo, hi, 1.0)
            self._thickness_sliders.append((var, i))
            row += 1

        # k-scale (ITO only)
        mat_names_in_stack = [
            next((k for k, v in MATERIALS.items() if v is n_func), "")
            for n_func, _ in layers_full[:-1]
        ]
        if "ITO" in mat_names_in_stack:
            self._k_var = tk.DoubleVar(value=1.0)
            _make_row(self.slider_frame, row, "ITO k-scale",
                      self._k_var, 0.1, 20.0, 0.1)
            self._k_scale_slider = self._k_var
            row += 1

        # Scale (multiplicative)
        self._scale_var = tk.DoubleVar(value=round(init_scale, 4))
        _make_row(self.slider_frame, row, "Scale",
                  self._scale_var, 0.1, 3.0, 0.001)
        self._scale_slider = self._scale_var
        row += 1

        # Offset (additive)
        self._offset_var = tk.DoubleVar(value=round(init_offset, 4))
        _make_row(self.slider_frame, row, "Offset",
                  self._offset_var, -0.2, 0.2, 0.001)
        self._offset_slider = self._offset_var

    def _on_slider_change(self):
        """Recompute and replot TMM whenever any slider or entry changes."""
        if self._slider_layers_full is None or self._slider_R_measured is None:
            return

        layers_full = [list(l) for l in self._slider_layers_full]
        for var, idx in self._thickness_sliders:
            try:
                layers_full[idx][1] = float(var.get())
            except (tk.TclError, ValueError):
                return

        global _ITO_k_scale
        try:
            _ITO_k_scale = float(self._k_scale_slider.get()) \
                if self._k_scale_slider is not None else 1.0
            scale  = float(self._scale_slider.get())  \
                if self._scale_slider  is not None else 1.0
            offset = float(self._offset_slider.get()) \
                if self._offset_slider is not None else 0.0
        except (tk.TclError, ValueError):
            return

        parts = []
        for var, idx in self._thickness_sliders:
            mat = next((k for k, v in MATERIALS.items()
                        if v is layers_full[idx][0]), "?")
            parts.append(f"{mat} {float(var.get()):.0f} nm")
        if self._k_scale_slider is not None:
            parts.append(f"k×{_ITO_k_scale:.1f}")
        parts.append(f"scale {scale:.3f}")
        parts.append(f"offset {offset:+.3f}")

        self._plot_fit(self._slider_wl, self._slider_R_measured,
                       [tuple(l) for l in layers_full],
                       "  |  ".join(parts),
                       scale=scale, offset=offset)

    # ── Dynamic layer rows ───────────────────────────────────────────────────

    def _rebuild_layer_rows(self):
        """Destroy existing layer rows and rebuild for the current n_layers."""
        # Preserve existing material/thickness/fitted values where possible
        old = [(r["material"].get(), r["thickness"].get(), r["fitted"].get(),
                r["bound_lo"].get(), r["bound_hi"].get())
               for r in self.layer_rows]

        # Clear old widgets
        for row in self.layer_rows:
            for w in row["widgets"]:
                w.destroy()
        self.layer_rows.clear()

        n = self.n_layers_var.get()

        # Default film stack (everything except the substrate)
        default_films = ["SiO2", "Ti", "Ag", "ITO"]

        for i in range(n):
            is_substrate = (i == n - 1)

            if is_substrate:
                # Substrate row: restore from old substrate if available, else Si
                old_sub = old[-1] if old else None
                if old_sub and old_sub[0] in MATERIAL_NAMES:
                    mat_val = old_sub[0]
                else:
                    mat_val = "Si"
                thk_val = ""
                fit_val = False
                lo_val, hi_val = "", ""
            elif i < len(old) - 1:
                # Restore film row from previous state (exclude old substrate)
                mat_val = old[i][0]
                thk_val = old[i][1]
                fit_val = old[i][2]
                lo_val  = old[i][3]
                hi_val  = old[i][4]
            else:
                # New film row beyond what existed before — use defaults
                mat_val = default_films[i] if i < len(default_films) else MATERIAL_NAMES[0]
                thk_val = str(DEFAULT_THICKNESS.get(mat_val, 100.0))
                fit_val = True   # new film layers default to fitted
                lo, hi  = DEFAULT_BOUNDS.get(mat_val, (1.0, 3000.0))
                lo_val, hi_val = str(lo), str(hi)

            mat_var = tk.StringVar(value=mat_val)
            thk_var = tk.StringVar(value=thk_val)
            fit_var = tk.BooleanVar(value=fit_val)
            lo_var  = tk.StringVar(value=lo_val)
            hi_var  = tk.StringVar(value=hi_val)

            # Row number label
            lbl = tk.Label(self.layers_frame, text=str(i), width=2)
            lbl.grid(row=i, column=0, padx=2, pady=2)

            # Material dropdown
            mat_menu = tk.OptionMenu(self.layers_frame, mat_var, *MATERIAL_NAMES,
                                     command=lambda val, iv=i: self._on_material_change(iv, val))
            mat_menu.config(width=7)
            mat_menu.grid(row=i, column=1, padx=2, pady=2)

            # Thickness entry (greyed out for substrate)
            thk_entry = tk.Entry(self.layers_frame, textvariable=thk_var, width=8)
            if is_substrate:
                thk_entry.config(state="disabled", disabledforeground="gray")
            thk_entry.grid(row=i, column=2, padx=2, pady=2)

            # Fitted checkbox (disabled for substrate)
            chk = tk.Checkbutton(self.layers_frame, variable=fit_var)
            if is_substrate:
                chk.config(state="disabled")
            chk.grid(row=i, column=3, padx=2, pady=2)

            # Min / Max bound entries (greyed out when fixed or substrate)
            lo_entry = tk.Entry(self.layers_frame, textvariable=lo_var, width=6)
            hi_entry = tk.Entry(self.layers_frame, textvariable=hi_var, width=6)
            if is_substrate:
                lo_entry.config(state="disabled", disabledforeground="gray")
                hi_entry.config(state="disabled", disabledforeground="gray")
            lo_entry.grid(row=i, column=4, padx=2, pady=2)
            hi_entry.grid(row=i, column=5, padx=2, pady=2)

            self.layer_rows.append({
                "material":  mat_var,
                "thickness": thk_var,
                "fitted":    fit_var,
                "bound_lo":  lo_var,
                "bound_hi":  hi_var,
                "widgets":   [lbl, mat_menu, thk_entry, chk, lo_entry, hi_entry],
                "thk_entry": thk_entry,
            })

    def _on_material_change(self, row_index, material_name):
        """When the last row's material changes, update the default thickness."""
        row = self.layer_rows[row_index]
        is_substrate = (row_index == len(self.layer_rows) - 1)
        if not is_substrate:
            default = DEFAULT_THICKNESS.get(material_name, 100.0)
            if default is not None:
                row["thickness"].set(str(default))

    # ── Optical constant import ──────────────────────────────────────────────

    def _open_materials(self):
        """Manager window: list imported materials, import new, preview, delete."""
        if getattr(self, "_mat_win", None) and self._mat_win.winfo_exists():
            self._mat_win.lift()
            return
        win = tk.Toplevel(self.root)
        win.title("Imported materials")
        win.resizable(False, False)
        self._mat_win = win

        tk.Label(win, text=f"Stored in: {NK_DIR}", fg="gray",
                 anchor="w").pack(fill="x", padx=8, pady=(8, 2))

        lb_frame = tk.Frame(win)
        lb_frame.pack(fill="both", padx=8)
        self._mat_list = tk.Listbox(lb_frame, width=48, height=10,
                                    font=("Consolas", 9), activestyle="none")
        sb = tk.Scrollbar(lb_frame, command=self._mat_list.yview)
        self._mat_list.config(yscrollcommand=sb.set)
        self._mat_list.pack(side="left", fill="both")
        sb.pack(side="right", fill="y")
        self._mat_list.bind("<Double-Button-1>", lambda e: self._preview_selected_nk())
        self._mat_list.bind("<Delete>", lambda e: self._delete_selected_nk())

        btns = tk.Frame(win)
        btns.pack(pady=8)
        tk.Button(btns, text="Import…", width=10,
                  command=self._import_nk).pack(side="left", padx=3)
        tk.Button(btns, text="Preview", width=10,
                  command=self._preview_selected_nk).pack(side="left", padx=3)
        tk.Button(btns, text="Delete", width=10, fg="firebrick",
                  command=self._delete_selected_nk).pack(side="left", padx=3)
        tk.Button(btns, text="Open folder", width=10,
                  command=self._open_nk_folder).pack(side="left", padx=3)

        self._refresh_mat_list()

    def _refresh_mat_list(self):
        if not (getattr(self, "_mat_win", None) and self._mat_win.winfo_exists()):
            return
        self._mat_list.delete(0, tk.END)
        self._mat_list_names = sorted(IMPORTED_NK, key=str.lower)
        for name in self._mat_list_names:
            wl, n, k = IMPORTED_NK[name]
            self._mat_list.insert(
                tk.END, f"{name:<20} {wl[0]:>5.0f}–{wl[-1]:<5.0f} nm  {len(wl):>4} pts")
        if not self._mat_list_names:
            self._mat_list.insert(tk.END, "(none imported yet)")

    def _selected_nk(self):
        sel = self._mat_list.curselection()
        names = getattr(self, "_mat_list_names", [])
        if not sel or sel[0] >= len(names):
            return None
        return names[sel[0]]

    def _preview_selected_nk(self):
        name = self._selected_nk()
        if name:
            self._plot_nk(name, *IMPORTED_NK[name])

    def _delete_selected_nk(self):
        name = self._selected_nk()
        if not name:
            return
        in_use = [i for i, r in enumerate(self.layer_rows)
                  if r["material"].get() == name]
        if in_use:
            messagebox.showerror(
                "Material in use",
                f"'{name}' is in the current stack (layer "
                f"{', '.join(map(str, in_use))}). Change those layers first.",
                parent=self._mat_win)
            return
        if not messagebox.askyesno(
                "Delete material",
                f"Delete '{name}'?\n\nThis removes {nk_path(name)} from disk.",
                parent=self._mat_win):
            return
        try:
            if os.path.exists(nk_path(name)):
                os.remove(nk_path(name))
        except Exception as e:
            messagebox.showerror("Delete failed", str(e), parent=self._mat_win)
            return
        unregister_material(name)
        self._rebuild_layer_rows()
        self._refresh_mat_list()
        self.status_var.set(f"Deleted material {name}.")

    def _open_nk_folder(self):
        os.makedirs(NK_DIR, exist_ok=True)
        try:
            os.startfile(NK_DIR)            # Windows
        except AttributeError:
            messagebox.showinfo("Materials folder", NK_DIR, parent=self._mat_win)

    def _import_nk(self):
        parent = getattr(self, "_mat_win", None) or self.root
        path = filedialog.askopenfilename(
            parent=parent,
            title="Import n,k data",
            filetypes=[("Data files", "*.csv *.txt *.tsv *.dat"),
                       ("All files", "*.*")])
        if not path:
            return
        try:
            wl, n, k, k_flipped = parse_nk_file(path)
        except Exception as e:
            messagebox.showerror("Import failed", str(e), parent=parent)
            return

        summary = (f"{len(wl)} points, {wl[0]:.0f}–{wl[-1]:.0f} nm\n"
                   f"n: {n.min():.3f}–{n.max():.3f}   k: {k.min():.3f}–{k.max():.3f}")
        suggestion = re.sub(r"[^\w.\-]", "_",
                            os.path.splitext(os.path.basename(path))[0])
        problem = ""
        while True:
            name = simpledialog.askstring(
                "Material name",
                (problem + "\n\n" if problem else "") + summary
                + "\n\nName for the dropdown:",
                initialvalue=suggestion, parent=parent)
            if name is None:
                return                                   # cancelled
            name = re.sub(r"[^\w.\-]", "_", name.strip())
            if not name:
                problem = "Name can't be empty."
            elif material_name_taken(name):
                problem = (f"'{name}' is already taken (names are "
                           "case-insensitive). Delete the old one first or "
                           "pick another name.")
                suggestion = name + "_2"
            else:
                break

        register_material(name, make_nk_func(wl, n, k, name),
                          (float(wl[0]), float(wl[-1])))
        IMPORTED_NK[name] = (wl, n, k)
        try:
            saved = save_nk_file(name, wl, n, k)
        except Exception as e:
            saved = None
            messagebox.showwarning(
                "Not saved",
                f"{name} is loaded for this session but could not be "
                f"written to {NK_DIR}:\n{e}", parent=parent)
        self._rebuild_layer_rows()          # refresh every dropdown
        self._refresh_mat_list()
        self._plot_nk(name, wl, n, k)

        msg = f"Imported {name} ({wl[0]:.0f}–{wl[-1]:.0f} nm)"
        if saved:
            msg += f" → {saved}"
        if k_flipped:
            messagebox.showwarning(
                "k sign flipped",
                "Negative k values found — flipped to the N = n + ik "
                "convention this TMM uses.", parent=parent)
            msg += " [k sign flipped]"
        self.status_var.set(msg)

    def _plot_nk(self, name, wl, n, k):
        """Sanity-check plot. Look at it before you trust the import."""
        self.ax.clear()
        self.ax.plot(wl, n, color="steelblue", lw=1.5, marker=".", ms=3, label="n")
        self.ax.plot(wl, k, color="tomato",    lw=1.5, marker=".", ms=3, label="k")
        self.ax.set_xlabel("Wavelength (nm)")
        self.ax.set_ylabel("Optical constant")
        self.ax.set_title(f"Imported: {name}")
        self.ax.legend()
        self.canvas.draw()

    # ── File loading ─────────────────────────────────────────────────────────

    def load_reference(self):
        path = filedialog.askopenfilename(
            title="Select Reference Spectrum",
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")])
        if not path:
            return
        try:
            self.ref_wl, self.ref_cn = load_spectrum(path)
            self._ref_path = path
            self.status_var.set(f"Reference loaded: {len(self.ref_wl)} pts")
        except Exception as e:
            messagebox.showerror("Error", str(e))

    def load_sample(self):
        path = filedialog.askopenfilename(
            title="Select Sample Spectrum",
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")])
        if not path:
            return
        try:
            self.samp_wl, self.samp_cn = load_spectrum(path)
            self._samp_path = path
            self.status_var.set(f"Sample loaded: {len(self.samp_wl)} pts")
            # Clear stale fit results so old sliders don't mislead
            self.result_var.set("—")
            for w in self.slider_frame.winfo_children():
                w.destroy()
            self._thickness_sliders  = []
            self._k_scale_slider     = None
            self._offset_slider      = None
            self._scale_slider       = None
            self._slider_layers_full = None
            self._slider_R_measured  = None
            self._plot_raw()
        except Exception as e:
            messagebox.showerror("Error", str(e))

    def _reset_stack(self):
        """Reset layer rows to defaults, clearing any previous fit state."""
        # Wipe old values so _rebuild_layer_rows uses defaults
        self.layer_rows.clear()
        for w in self.layers_frame.winfo_children():
            w.destroy()
        self._rebuild_layer_rows()

    # ── Plotting ─────────────────────────────────────────────────────────────

    def _plot_raw(self):
        self.ax.clear()
        if self.ref_wl is not None:
            self.ax.plot(self.ref_wl, self.ref_cn, color="gray",
                         lw=1, linestyle="--", label="Reference")
        if self.samp_wl is not None:
            self.ax.plot(self.samp_wl, self.samp_cn, color="steelblue",
                         lw=1, label="Sample (raw counts)")
        self.ax.set_xlabel("Wavelength (nm)")
        self.ax.set_ylabel("Counts")
        self.ax.set_title("Raw Spectra")
        self.ax.legend()
        self.canvas.draw()

    def _plot_fit(self, wavelengths, R_measured, layers_full, result_text,
                  scale=1.0, offset=0.0):
        global _ITO_k_scale
        self.ax.clear()
        R_model         = np.array([tmm_reflectance_general(w, layers_full)
                                    for w in wavelengths])
        R_model_display = scale * R_model + offset
        self.ax.plot(wavelengths, R_measured,       color="steelblue", lw=1.5, label="Measured R")
        self.ax.plot(wavelengths, R_model_display,  color="tomato",    lw=1.5,
                     linestyle="--", label="TMM fit")
        self.ax.set_xlabel("Wavelength (nm)")
        self.ax.set_ylabel("Reflectance")
        self.ax.set_title(f"TMM Fit — {result_text}")
        self.ax.legend()
        self.canvas.draw()

    # ── Fitting ──────────────────────────────────────────────────────────────

    def run_fit(self):
        if self.ref_wl is None or self.samp_wl is None:
            messagebox.showwarning("Missing data", "Load both reference and sample first.")
            return

        # ── Read layer rows ──────────────────────────────────────────────────
        # fixed_layers contains only the film layers (NOT the substrate).
        # The substrate is appended last by fit_thickness_general via fixed_layers
        # convention: last entry = substrate.  We pass it as part of fixed_layers
        # but mark it with a float thickness of 0.0 so cost() never mistakes it
        # for a fitted layer (layer[1] is None).
        fixed_layers   = []
        fitted_indices = []
        bounds         = []
        x0             = []
        substrate_row  = None   # will hold (n_func, None) for the substrate

        for i, row in enumerate(self.layer_rows):
            mat_name     = row["material"].get()
            n_func       = MATERIALS[mat_name]
            is_substrate = (i == len(self.layer_rows) - 1)
            is_fitted    = row["fitted"].get() and not is_substrate

            if is_substrate:
                # Store substrate separately; append after all films
                substrate_row = (n_func, 0.0)   # thickness unused by TMM

            elif is_fitted:
                # Fitted film: None signals cost() to pull from params
                fixed_layers.append((n_func, None))
                fitted_indices.append(len(fixed_layers) - 1)
                try:
                    lo = float(row["bound_lo"].get())
                except ValueError:
                    lo = DEFAULT_BOUNDS.get(mat_name, (1.0, 3000.0))[0]
                try:
                    hi = float(row["bound_hi"].get())
                except ValueError:
                    hi = DEFAULT_BOUNDS.get(mat_name, (1.0, 3000.0))[1]
                bounds.append((lo, hi))
                try:
                    guess = float(row["thickness"].get())
                    guess = max(lo, min(hi, guess))  # clamp to bounds
                except ValueError:
                    guess = (lo + hi) / 2.0
                x0.append(guess)

            else:
                # Fixed film: use the entered thickness
                try:
                    d = float(row["thickness"].get())
                except ValueError:
                    messagebox.showerror("Input error",
                        f"Layer {i} ({mat_name}): invalid thickness.")
                    return
                fixed_layers.append((n_func, d))

        # Append substrate as last entry (TMM convention)
        if substrate_row is not None:
            fixed_layers.append(substrate_row)

        if not fitted_indices:
            messagebox.showwarning("Nothing to fit",
                "Check at least one layer's 'Fitted?' box.")
            return

        # ── Read the fit wavelength window ───────────────────────────────────
        try:
            fit_lo = float(self.fit_lo_var.get())
            fit_hi = float(self.fit_hi_var.get())
        except ValueError:
            messagebox.showerror("Input error",
                "Fit wavelength window: Min and Max must both be numbers.")
            return
        if fit_hi <= fit_lo:
            messagebox.showerror("Input error",
                "Fit wavelength window: Max must be greater than Min.")
            return

        # ── Normalise spectrum ───────────────────────────────────────────────
        # Check wavelength range overlap between reference and sample
        ref_min, ref_max   = self.ref_wl.min(),  self.ref_wl.max()
        samp_min, samp_max = self.samp_wl.min(), self.samp_wl.max()
        overlap_min = max(ref_min, samp_min)
        overlap_max = min(ref_max, samp_max)
        if overlap_max - overlap_min < 50:
            messagebox.showerror("Wavelength mismatch",
                f"Reference ({ref_min:.0f}–{ref_max:.0f} nm) and sample "
                f"({samp_min:.0f}–{samp_max:.0f} nm) have insufficient overlap "
                f"({max(0, overlap_max-overlap_min):.0f} nm). "
                "Check that both files are from the same spectrometer.")
            return

        # Clip the requested window to the region both spectra actually cover,
        # so the sample interpolation never has to extrapolate.
        eff_lo = max(fit_lo, overlap_min)
        eff_hi = min(fit_hi, overlap_max)
        if eff_hi - eff_lo < 20:
            messagebox.showerror("Fit window too narrow",
                f"The fit window {fit_lo:.0f}–{fit_hi:.0f} nm leaves almost no "
                f"data once clipped to the reference/sample overlap "
                f"({overlap_min:.0f}–{overlap_max:.0f} nm). Widen it.")
            return
        clipped = (eff_lo > fit_lo + 0.5) or (eff_hi < fit_hi - 0.5)

        # Refuse to silently extrapolate optical constants. np.interp holds
        # n,k flat at the table edge — fabricated physics. Si is always
        # checked because R_Si normalizes the reference regardless of stack.
        used = {r["material"].get() for r in self.layer_rows} | {"Si"}
        out_of_range = []
        for m in sorted(used):
            lo_m, hi_m = MATERIAL_RANGES.get(m, (None, None))
            if lo_m is not None and (eff_lo < lo_m - 1 or eff_hi > hi_m + 1):
                out_of_range.append(f"  {m}: data covers {lo_m:.0f}–{hi_m:.0f} nm")
        if out_of_range and not messagebox.askyesno(
                "Optical constants out of range",
                f"Fit window {eff_lo:.0f}–{eff_hi:.0f} nm exceeds tabulated data:\n"
                + "\n".join(out_of_range)
                + "\n\nOutside the table, n and k are held flat at the edge "
                  "value. Fit anyway?"):
            self.status_var.set("Fit cancelled — optical constants out of range.")
            return

        # Restrict the reference grid (which the fit runs on) to the window
        fit_mask   = (self.ref_wl >= eff_lo) & (self.ref_wl <= eff_hi)
        fit_wl     = self.ref_wl[fit_mask]
        ref_cn_fit = self.ref_cn[fit_mask]
        if len(fit_wl) < 20:
            messagebox.showerror("Fit window too narrow",
                f"Only {len(fit_wl)} reference points fall within "
                f"{eff_lo:.0f}–{eff_hi:.0f} nm — not enough to fit. "
                "Widen the window or check your data.")
            return

        samp_interp = np.interp(fit_wl, self.samp_wl, self.samp_cn)
        R_Si = np.array([n_Si_reflectance(w) for w in fit_wl])
        with np.errstate(divide='ignore', invalid='ignore'):
            R_measured = np.where(
                ref_cn_fit > 0,
                (samp_interp / ref_cn_fit) * R_Si,
                0.0
            )

        win_msg = f"Fitting {eff_lo:.0f}–{eff_hi:.0f} nm ({len(fit_wl)} pts)…"
        if clipped:
            win_msg += " [clipped to data overlap]"
        self.status_var.set(win_msg)
        self.root.update()

        try:
            result = fit_thickness_general(
                fit_wl, R_measured,
                fixed_layers, fitted_indices,
                bounds, x0
            )
        except Exception as e:
            messagebox.showerror("Fit error", str(e))
            self.status_var.set("Fit failed.")
            return

        # Stash exactly what was used for this fit, so "Bootstrap Stability"
        # can resample-and-refit using the identical setup.
        self._last_fit_inputs = dict(
            wavelengths=fit_wl, R_measured=R_measured,
            fixed_layers=fixed_layers, fitted_indices=fitted_indices,
            bounds=bounds, x0=x0,
        )

        # ── Display results + build layers_full for plotting ─────────────────
        result_lines = []
        fit_idx      = 0
        layers_full  = []

        for i, row in enumerate(self.layer_rows):
            mat_name     = row["material"].get()
            n_func       = MATERIALS[mat_name]
            is_substrate = (i == len(self.layer_rows) - 1)
            is_fitted    = row["fitted"].get() and not is_substrate

            if is_substrate:
                result_lines.append(f"Layer {i}  {mat_name:6s}  [substrate]")
                layers_full.append((n_func, 0.0))
            elif is_fitted:
                d = result.x[fit_idx]
                row["thickness"].set(f"{d:.1f}")
                result_lines.append(f"Layer {i}  {mat_name:6s}  {d:.1f} nm  (fitted)")
                layers_full.append((n_func, d))
                fit_idx += 1
            else:
                d = float(row["thickness"].get())
                result_lines.append(f"Layer {i}  {mat_name:6s}  {d:.1f} nm  (fixed)")
                layers_full.append((n_func, d))

        self.result_var.set("\n".join(result_lines))
        self.status_var.set("Fit complete.")

        fitted_scale  = float(result.x[-2])
        fitted_offset = float(result.x[-1])
        rmse          = float(result.fun)

        fitted_ui_indices = [k for k, row in enumerate(self.layer_rows)
                             if row["fitted"].get() and k != len(self.layer_rows) - 1]
        short = "  |  ".join(
            f"{self.layer_rows[ui_i]['material'].get()} {result.x[j]:.0f} nm"
            for j, ui_i in enumerate(fitted_ui_indices)
        )
        short += f"  |  scale {fitted_scale:.3f}  |  offset {fitted_offset:+.4f}  |  RMSE {rmse:.5f}"

        self._plot_fit(fit_wl, R_measured, layers_full, short,
                       scale=fitted_scale, offset=fitted_offset)
        self._build_sliders(layers_full, R_measured, fit_wl,
                            init_offset=fitted_offset, init_scale=fitted_scale)

        # ── Log this fit to session log ──────────────────────────────────────
        from datetime import datetime
        samp_name = os.path.basename(self._samp_path) if self._samp_path else "unknown"
        stack_str = "  ".join(
            f"{self.layer_rows[ui_i]['material'].get()} {result.x[j]:.0f} nm"
            for j, ui_i in enumerate(fitted_ui_indices)
        )
        entry = {
            "timestamp": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "sample":    samp_name,
            "ref":       os.path.basename(self._ref_path) if self._ref_path else "unknown",
            "stack":     stack_str,
            "scale":     f"{fitted_scale:.3f}",
            "offset":    f"{fitted_offset:+.4f}",
            "rmse":      f"{rmse:.5f}",
            "results":   "\n".join(result_lines),
        }
        self._session_log.append(entry)
        self._append_log_to_disk(entry)
        self._refresh_library()

    # ── Bootstrap stability check ────────────────────────────────────────────

    def run_bootstrap(self):
        """
        Resample-and-refit the most recent fit N times to check whether the
        reported thickness is actually pinned down by the data, or just one
        of several similarly-good answers (parameter non-identifiability —
        the practical stand-in for "are we overfitting" in a 2-4-parameter
        model against hundreds of data points).
        """
        if self._last_fit_inputs is None:
            messagebox.showwarning("No fit yet",
                "Run 'Fit Thickness' first — Bootstrap Stability reruns "
                "that fit on resampled data to check how stable it is.")
            return

        n_boot = simpledialog.askinteger(
            "Bootstrap Stability",
            "Number of resampled refits:\n"
            "(30 is fast/interactive; 100+ for a publication-quality CI)",
            initialvalue=30, minvalue=5, maxvalue=500)
        if not n_boot:
            return

        inputs = self._last_fit_inputs

        def _progress(i, n):
            self.status_var.set(f"Bootstrap: {i}/{n} refits…")
            self.root.update()

        self.status_var.set(f"Bootstrap: 0/{n_boot} refits…")
        self.root.update()

        try:
            boot = bootstrap_thickness_stability(
                inputs["wavelengths"], inputs["R_measured"],
                inputs["fixed_layers"], inputs["fitted_indices"],
                inputs["bounds"], inputs["x0"],
                n_bootstrap=n_boot, progress_callback=_progress,
            )
        except Exception as e:
            messagebox.showerror("Bootstrap error", str(e))
            self.status_var.set("Bootstrap failed.")
            return

        self.status_var.set("Bootstrap complete.")
        report = format_bootstrap_report(boot, inputs["fixed_layers"], inputs["fitted_indices"])
        print(report)
        self._show_bootstrap_window(boot, inputs["fitted_indices"], inputs["fixed_layers"], report)

    def _show_bootstrap_window(self, boot, fitted_indices, fixed_layers, report_text):
        """Popup window with a histogram per fitted layer plus the text summary."""
        win = tk.Toplevel(self.root)
        win.title("Bootstrap Stability")

        text = tk.Text(win, height=len(fitted_indices) + 2, width=90, wrap="word")
        text.insert("1.0", report_text)
        text.config(state="disabled")
        text.pack(padx=8, pady=8, fill="x")

        n_layers = len(fitted_indices)
        fig = Figure(figsize=(4.5 * n_layers, 3.2), dpi=100)
        for j, fi in enumerate(fitted_indices):
            mat = [k for k, v in MATERIALS.items() if v is fixed_layers[fi][0]]
            mat_name = mat[0] if mat else "?"
            ax = fig.add_subplot(1, n_layers, j + 1)
            ax.hist(boot['thicknesses'][:, j], bins=15, color="steelblue", edgecolor="white")
            ax.axvline(boot['mean'][j], color="tomato", lw=2, label="mean")
            ax.set_xlabel("Thickness (nm)")
            ax.set_ylabel("Count")
            ax.set_title(f"Layer {fi} ({mat_name})")
            ax.legend(fontsize=8)
        fig.tight_layout()

        canvas = FigureCanvasTkAgg(fig, master=win)
        canvas.get_tk_widget().pack(padx=8, pady=(0, 8))
        canvas.draw()

    # ── Auto-save log ────────────────────────────────────────────────────────

    def _load_log_from_disk(self):
        """Load existing session log CSV from the program folder on startup."""
        if not os.path.exists(LOG_PATH):
            return
        try:
            with open(LOG_PATH, newline="") as f:
                reader = csv.DictReader(f)
                for row in reader:
                    self._session_log.append(row)
            print(f"Loaded {len(self._session_log)} log entries from {LOG_PATH}")
        except Exception as e:
            print(f"Could not load session log: {e}")

    def _append_log_to_disk(self, entry):
        """Append a single fit entry to the CSV log file."""
        try:
            file_exists = os.path.exists(LOG_PATH)
            with open(LOG_PATH, "a", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=LOG_FIELDNAMES)
                if not file_exists:
                    writer.writeheader()
                writer.writerow({k: entry.get(k, "") for k in LOG_FIELDNAMES})
        except Exception as e:
            print(f"Could not write session log: {e}")

    # ── File Library ─────────────────────────────────────────────────────────

    def _open_library(self):
        """Open (or bring to front) the library window."""
        if self._library_win is not None and tk.Toplevel.winfo_exists(self._library_win):
            self._library_win.lift()
            return

        win = tk.Toplevel(self.root)
        win.title("File Library & Session Log")
        win.geometry("700x500")
        self._library_win = win

        nb = tk.Frame(win)
        nb.pack(fill=tk.BOTH, expand=True, padx=8, pady=8)

        # ── Tab 1: File Pairs ─────────────────────────────────────────────
        pair_frame = tk.LabelFrame(nb, text="Saved File Pairs", padx=6, pady=6)
        pair_frame.pack(fill=tk.BOTH, expand=True, pady=(0, 6))

        # Pair list
        self._pair_listbox = tk.Listbox(pair_frame, height=6, width=80,
                                         selectmode=tk.SINGLE)
        self._pair_listbox.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        sb1 = tk.Scrollbar(pair_frame, orient=tk.VERTICAL,
                            command=self._pair_listbox.yview)
        sb1.pack(side=tk.LEFT, fill=tk.Y)
        self._pair_listbox.config(yscrollcommand=sb1.set)

        pair_btn_frame = tk.Frame(nb)
        pair_btn_frame.pack(fill=tk.X, pady=2)

        tk.Button(pair_btn_frame, text="Save Current Pair",
                  command=self._save_pair).pack(side=tk.LEFT, padx=4)
        tk.Button(pair_btn_frame, text="Load Selected Pair",
                  command=self._load_pair).pack(side=tk.LEFT, padx=4)
        tk.Button(pair_btn_frame, text="Delete Selected",
                  command=self._delete_pair).pack(side=tk.LEFT, padx=4)

        # ── Tab 2: Session Log ────────────────────────────────────────────
        log_frame = tk.LabelFrame(nb, text="Session Log", padx=6, pady=6)
        log_frame.pack(fill=tk.BOTH, expand=True, pady=(6, 0))

        cols = ("Time", "Sample", "Stack", "Scale", "Offset", "RMSE")
        self._log_tree = ttk.Treeview(log_frame, columns=cols,
                                          show="headings", height=8)
        for col, w in zip(cols, [120, 140, 220, 60, 80, 80]):
            self._log_tree.heading(col, text=col)
            self._log_tree.column(col, width=w, anchor="w")
        self._log_tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        sb2 = tk.Scrollbar(log_frame, orient=tk.VERTICAL,
                            command=self._log_tree.yview)
        sb2.pack(side=tk.LEFT, fill=tk.Y)
        self._log_tree.config(yscrollcommand=sb2.set)

        log_btn_frame = tk.Frame(nb)
        log_btn_frame.pack(fill=tk.X, pady=2)
        tk.Button(log_btn_frame, text="Export Log to CSV",
                  command=self._export_log).pack(side=tk.LEFT, padx=4)
        tk.Button(log_btn_frame, text="Clear Log",
                  command=self._clear_log).pack(side=tk.LEFT, padx=4)

        # Populate with existing data
        self._refresh_library()

    def _refresh_library(self):
        """Refresh both listbox and treeview if library window is open."""
        if self._library_win is None:
            return
        try:
            if not tk.Toplevel.winfo_exists(self._library_win):
                self._library_win = None
                return
        except Exception:
            return

        # Refresh pair listbox
        self._pair_listbox.delete(0, tk.END)
        for p in self._file_pairs:
            self._pair_listbox.insert(tk.END,
                f"{p['name']:20s}  ref: {p['ref_name']}  |  samp: {p['samp_name']}")

        # Refresh session log treeview
        for item in self._log_tree.get_children():
            self._log_tree.delete(item)
        for entry in self._session_log:
            self._log_tree.insert("", tk.END, values=(
                entry.get("timestamp", ""),
                entry["sample"], entry["stack"],
                entry["scale"], entry["offset"], entry["rmse"]
            ))

    def _save_pair(self):
        """Save current ref+sample paths as a named pair."""
        if not self._ref_path or not self._samp_path:
            messagebox.showwarning("No files loaded",
                "Load both a reference and sample before saving a pair.")
            return
        import os
        name = tk.simpledialog.askstring(
            "Save Pair", "Name for this file pair:",
            initialvalue=os.path.splitext(
                os.path.basename(self._samp_path))[0])
        if not name:
            return
        self._file_pairs.append({
            "name":      name,
            "ref":       self._ref_path,
            "samp":      self._samp_path,
            "ref_name":  os.path.basename(self._ref_path),
            "samp_name": os.path.basename(self._samp_path),
        })
        self._refresh_library()

    def _load_pair(self):
        """Load selected file pair into reference and sample."""
        sel = self._pair_listbox.curselection()
        if not sel:
            return
        pair = self._file_pairs[sel[0]]
        try:
            self.ref_wl, self.ref_cn = load_spectrum(pair["ref"])
            self._ref_path = pair["ref"]
            self.samp_wl, self.samp_cn = load_spectrum(pair["samp"])
            self._samp_path = pair["samp"]
            self.status_var.set(
                f"Loaded pair '{pair['name']}': "
                f"{pair['ref_name']} / {pair['samp_name']}")
            self.result_var.set("—")
            for w in self.slider_frame.winfo_children():
                w.destroy()
            self._slider_layers_full = None
            self._slider_R_measured  = None
            self._plot_raw()
        except Exception as e:
            messagebox.showerror("Load error", str(e))

    def _delete_pair(self):
        sel = self._pair_listbox.curselection()
        if not sel:
            return
        self._file_pairs.pop(sel[0])
        self._refresh_library()

    def _export_log(self):
        """Export session log to CSV."""
        if not self._session_log:
            messagebox.showinfo("Empty log", "No fits logged yet.")
            return
        path = filedialog.asksaveasfilename(
            title="Export Session Log",
            defaultextension=".csv",
            filetypes=[("CSV files", "*.csv")])
        if not path:
            return
        with open(path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=[
                "sample", "ref", "stack", "scale", "offset", "rmse", "results"])
            writer.writeheader()
            writer.writerows(self._session_log)
        messagebox.showinfo("Exported", f"Log saved to {path}")

    def _clear_log(self):
        if messagebox.askyesno("Clear log", "Clear all session log entries and delete the saved CSV?"):
            self._session_log.clear()
            try:
                if os.path.exists(LOG_PATH):
                    os.remove(LOG_PATH)
            except Exception as e:
                print(f"Could not delete log file: {e}")
            self._refresh_library()


    # ── Acquisition Window ───────────────────────────────────────────────────

    def _open_acquire(self):
        """Open the spectrometer acquisition window."""
        if hasattr(self, '_acquire_win') and self._acquire_win is not None:
            try:
                if tk.Toplevel.winfo_exists(self._acquire_win):
                    self._acquire_win.lift()
                    return
            except Exception:
                pass

        win = tk.Toplevel(self.root)
        win.title("Acquire — OceanOptics HR2000+")
        win.geometry("900x680")
        win.protocol("WM_DELETE_WINDOW", lambda: self._close_acquire(win))
        self._acquire_win   = win
        self._acq_running   = False
        self._acq_spec      = None   # seabreeze device handle
        self._acq_after_id  = None   # scheduled after() call
        self._acq_captures  = {}     # target -> dict(wl, cn, inttime_ms, avg, timestamp)
        # Multi-band (HDR) stitch accumulators, per target. Each becomes a
        # dict {wl, cn_per_ms (nan where unfilled), bands:[...]} once the
        # first band is committed. See _acq_commit_band.
        self._acq_stitch    = {"reference": None, "sample": None}

        # ── Controls (left) ──────────────────────────────────────────────
        ctrl = tk.Frame(win, padx=8, pady=8)
        ctrl.pack(side=tk.LEFT, fill=tk.Y)

        # Connect
        tk.Label(ctrl, text="Spectrometer", font=("Arial", 10, "bold")).pack(anchor="w")
        self._acq_status_var = tk.StringVar(value="Not connected")
        tk.Label(ctrl, textvariable=self._acq_status_var,
                 fg="red", wraplength=180).pack(anchor="w")
        tk.Button(ctrl, text="Connect", width=16,
                  command=self._acq_connect).pack(pady=(4, 8))

        # Integration time
        tk.Label(ctrl, text="Integration time (ms)").pack(anchor="w")
        self._acq_inttime_var = tk.IntVar(value=100)
        inttime_entry = tk.Entry(ctrl, textvariable=self._acq_inttime_var, width=8)
        inttime_entry.pack(anchor="w")

        tk.Button(ctrl, text="Apply", width=8,
                  command=self._acq_set_inttime).pack(anchor="w", pady=(4, 8))

        # Averaging
        tk.Label(ctrl, text="Scans to average").pack(anchor="w")
        self._acq_avg_var = tk.IntVar(value=5)
        tk.Spinbox(ctrl, from_=1, to=50, width=6,
                   textvariable=self._acq_avg_var).pack(anchor="w", pady=(0, 8))

        # Preview toggle
        self._acq_preview_btn = tk.Button(ctrl, text="▶ Start Preview", width=16,
                                           command=self._acq_toggle_preview)
        self._acq_preview_btn.pack(pady=4)

        ttk.Separator(ctrl, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=8)

        # Save buttons
        tk.Label(ctrl, text="Save to main program",
                 font=("Arial", 10, "bold")).pack(anchor="w")
        tk.Button(ctrl, text="🌑 Save Dark", width=18,
                  command=lambda: self._acq_save("dark")).pack(pady=3)
        tk.Button(ctrl, text="💾 Save Reference", width=18,
                  command=lambda: self._acq_save("reference")).pack(pady=3)
        tk.Button(ctrl, text="💾 Save Sample", width=18,
                  command=lambda: self._acq_save("sample")).pack(pady=3)
        tk.Button(ctrl, text="📄 Save to CSV...", width=18,
                  command=self._acq_save_csv).pack(pady=3)

        # Indicator showing which of dark/reference/sample are captured
        self._acq_captured_var = tk.StringVar()
        tk.Label(ctrl, textvariable=self._acq_captured_var,
                 justify="left", wraplength=180, fg="gray20").pack(
                 anchor="w", pady=(4, 0))
        self._acq_update_captured_label()

        ttk.Separator(ctrl, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=8)

        # ── Multi-band stitch (HDR) ───────────────────────────────────────
        # Capture each wavelength band at whatever integration time exposes
        # it well (short in the bright visible, long in the weak UV/IR),
        # then commit each band. Committed bands are spliced — in
        # dark-subtracted counts/ms, so they share one normalized scale —
        # into a stitched reference and sample the fit then uses directly.
        mb = tk.LabelFrame(ctrl, text="Multi-band stitch (HDR)", padx=6, pady=4)
        mb.pack(fill=tk.X)
        rangerow = tk.Frame(mb)
        rangerow.pack(anchor="w")
        tk.Label(rangerow, text="Band λ").pack(side=tk.LEFT)
        self._acq_band_lo_var = tk.StringVar(value="400")
        tk.Entry(rangerow, textvariable=self._acq_band_lo_var, width=6).pack(
            side=tk.LEFT, padx=2)
        tk.Label(rangerow, text="–").pack(side=tk.LEFT)
        self._acq_band_hi_var = tk.StringVar(value="700")
        tk.Entry(rangerow, textvariable=self._acq_band_hi_var, width=6).pack(
            side=tk.LEFT, padx=2)
        tk.Label(rangerow, text="nm").pack(side=tk.LEFT)

        tk.Button(mb, text="➕ Commit band → Reference", width=24,
                  command=lambda: self._acq_commit_band("reference")).pack(pady=2)
        tk.Button(mb, text="➕ Commit band → Sample", width=24,
                  command=lambda: self._acq_commit_band("sample")).pack(pady=2)
        btnrow = tk.Frame(mb)
        btnrow.pack()
        tk.Button(btnrow, text="📈 Preview",
                  command=self._acq_preview_stitched).pack(side=tk.LEFT, padx=2)
        tk.Button(btnrow, text="↺ Clear Ref",
                  command=lambda: self._acq_clear_bands("reference")).pack(
                  side=tk.LEFT, padx=2)
        tk.Button(btnrow, text="↺ Clear Samp",
                  command=lambda: self._acq_clear_bands("sample")).pack(
                  side=tk.LEFT, padx=2)

        self._acq_stitch_var = tk.StringVar(value="No bands committed.")
        tk.Label(mb, textvariable=self._acq_stitch_var, justify="left",
                 wraplength=210, fg="gray20").pack(anchor="w", pady=(2, 0))
        self._acq_update_stitch_label()

        ttk.Separator(ctrl, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=8)

        tk.Label(ctrl, text="Excel template",
                 font=("Arial", 10, "bold")).pack(anchor="w")

        tk.Label(ctrl, text="Sample #").pack(anchor="w")
        self._acq_sample_num_var = tk.StringVar(value="")
        tk.Entry(ctrl, textvariable=self._acq_sample_num_var, width=18).pack(
            anchor="w", pady=(0, 6))

        tk.Button(ctrl, text="📊 Fill Excel Template...", width=18,
                  command=self._acq_export_template).pack(pady=3)

        ttk.Separator(ctrl, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=8)

        # Last acquired info
        self._acq_info_var = tk.StringVar(value="No spectrum acquired yet.")
        tk.Label(ctrl, textvariable=self._acq_info_var,
                 wraplength=180, justify="left").pack(anchor="w")

        # ── Plot (right) ──────────────────────────────────────────────────
        plot_frame = tk.Frame(win)
        plot_frame.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

        self._acq_fig = Figure(figsize=(6, 4), dpi=100)
        self._acq_ax  = self._acq_fig.add_subplot(111)
        self._acq_ax.set_xlabel("Wavelength (nm)")
        self._acq_ax.set_ylabel("Counts")
        self._acq_ax.set_title("Live Spectrum")
        self._acq_canvas = FigureCanvasTkAgg(self._acq_fig, master=plot_frame)
        self._acq_canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        NavigationToolbar2Tk(self._acq_canvas, plot_frame)

        # Storage for last spectrum
        self._acq_last_wl = None
        self._acq_last_cn = None
        self._acq_last_wl_full = None
        self._acq_last_cn_full = None

    def _close_acquire(self, win):
        """Clean up on window close."""
        self._acq_running = False
        if self._acq_after_id is not None:
            try:
                win.after_cancel(self._acq_after_id)
            except Exception:
                pass
        if self._acq_spec is not None:
            try:
                self._acq_spec.close()
            except Exception:
                pass
            self._acq_spec = None
        win.destroy()
        self._acquire_win = None

    def _acq_connect(self):
        """Try to connect to the first available OceanOptics spectrometer."""
        try:
            import seabreeze
            seabreeze.use('pyseabreeze')   # pyseabreeze works on Windows via libusb
            import seabreeze.spectrometers as sb
            devices = sb.list_devices()
            if not devices:
                self._acq_status_var.set(
                    "No device found.\n"
                    "Check USB connection and\n"
                    "ensure WinUSB driver is\n"
                    "installed via Zadig.")
                return
            if self._acq_spec is not None:
                try:
                    self._acq_spec.close()
                except Exception:
                    pass
            self._acq_spec = sb.Spectrometer(devices[0])
            self._acq_spec.integration_time_micros(
                self._acq_inttime_var.get() * 1000)
            self._acq_status_var.set(f"Connected:\n{devices[0]}")
        except ImportError:
            messagebox.showerror("Missing library",
                "seabreeze is not installed.\n"
                "Run in terminal:\n"
                "  pip install seabreeze\n\n"
                "Then install libusb-1.0.dll and\n"
                "use Zadig to install WinUSB driver.",
                parent=self._acquire_win)
        except Exception as e:
            self._acq_status_var.set(f"Connection failed:\n{e}")

    def _acq_set_inttime(self):
        """Apply new integration time to connected spectrometer."""
        if self._acq_spec is None:
            messagebox.showwarning("Not connected", "Connect spectrometer first.",
                                    parent=self._acquire_win)
            return
        try:
            ms = self._acq_inttime_var.get()
            self._acq_spec.integration_time_micros(ms * 1000)
        except Exception as e:
            messagebox.showerror("Error", str(e), parent=self._acquire_win)

    def _acq_toggle_preview(self):
        """Start or stop the live preview loop."""
        if self._acq_spec is None:
            messagebox.showwarning("Not connected", "Connect spectrometer first.",
                                    parent=self._acquire_win)
            return
        if self._acq_running:
            self._acq_running = False
            self._acq_preview_btn.config(text="▶ Start Preview")
        else:
            self._acq_running = True
            self._acq_preview_btn.config(text="⏹ Stop Preview")
            self._acq_loop()

    def _acq_loop(self):
        """Acquire one averaged spectrum and schedule the next."""
        if not self._acq_running or self._acq_spec is None:
            return
        try:
            n_avg = max(1, self._acq_avg_var.get())
            wl    = self._acq_spec.wavelengths()
            stack = np.zeros(len(wl))
            for _ in range(n_avg):
                try:
                    reading = self._acq_spec.intensities(
                        correct_dark_counts=True,
                        correct_nonlinearity=True)
                except Exception:
                    # Some units don't support one of these corrections
                    # (e.g. no electric dark pixels) — fall back to raw
                    reading = self._acq_spec.intensities()
                stack += reading
            cn = stack / n_avg

            # Keep the full, unmasked spectrum (for CopyPaste / raw archive,
            # and now also what the live preview displays)
            self._acq_last_wl_full = wl
            self._acq_last_cn_full = cn

            # Bounded subset (calc range) is still computed for
            # Save Reference/Sample and CSV export, just not for display
            lo_wl, hi_wl = CALC_RANGE_NM
            mask = (wl >= lo_wl) & (wl <= hi_wl)
            self._acq_last_wl = wl[mask]
            self._acq_last_cn = cn[mask]

            self._acq_ax.clear()
            self._acq_ax.plot(wl, cn, color="steelblue", lw=1)
            self._acq_ax.set_xlabel("Wavelength (nm)")
            self._acq_ax.set_ylabel("Counts")
            self._acq_ax.set_title(
                f"Live Preview (full spectrum)  —  {n_avg}× avg  |  "
                f"{self._acq_inttime_var.get()} ms integration")
            self._acq_canvas.draw()

            self._acq_info_var.set(
                f"Peak: {cn.max():.0f} counts\n"
                f"@ {wl[cn.argmax()]:.1f} nm")

        except Exception as e:
            self._acq_running = False
            self._acq_preview_btn.config(text="▶ Start Preview")
            self._acq_status_var.set(f"Acquisition error:\n{e}")
            return

        # Schedule next acquisition after integration time + small buffer
        delay_ms = self._acq_inttime_var.get() + 5
        self._acq_after_id = self._acquire_win.after(delay_ms, self._acq_loop)

    def _acq_dark_corrected(self, wl, cn, inttime):
        """Return (cn / inttime) - (dark / dark_inttime), matching the
        Excel template's Reference-Dark / Sample-Dark formulas. Falls
        back to a plain (cn / inttime) with a warning if no dark
        spectrum has been captured yet."""
        dark = self._acq_captures.get("dark")
        if dark is None:
            messagebox.showwarning(
                "No dark captured",
                "No dark spectrum has been captured yet, so this was "
                "saved without dark subtraction — that can introduce a "
                "baseline error in the fit. Capture Dark first for an "
                "accurate result.",
                parent=self._acquire_win)
            return cn / inttime
        if len(dark["wl"]) != len(wl):
            messagebox.showwarning(
                "Dark size mismatch",
                "The captured dark spectrum has a different number of "
                "points than this capture, so it couldn't be subtracted. "
                "Recapture Dark under the same settings.",
                parent=self._acquire_win)
            return cn / inttime
        dark_per_ms = dark["cn"] / dark["inttime_ms"]
        return (cn / inttime) - dark_per_ms

    def _acq_save(self, target):
        """Send the last acquired spectrum to dark / reference / sample slot."""
        if self._acq_last_wl is None:
            messagebox.showwarning("No data", "Acquire a spectrum first.",
                                    parent=self._acquire_win)
            return
        wl      = self._acq_last_wl.copy()
        cn      = self._acq_last_cn.copy()
        inttime = self._acq_inttime_var.get()

        # Record for Excel template export regardless of target. These
        # stay as RAW counts (not divided by integration time) — the
        # Excel template's own formulas handle that division using the
        # per-target integration times written into row 6.
        # wl_full/cn_full hold the entire unmasked spectrum (for the
        # CopyPaste raw archive); wl/cn hold the calc-range-bounded
        # subset (for the Data Table Reference/Sample calculations).
        self._acq_captures[target] = {
            "wl":          wl,
            "cn":          cn,
            "wl_full":     self._acq_last_wl_full.copy(),
            "cn_full":     self._acq_last_cn_full.copy(),
            "inttime_ms":  inttime,
            "avg":         self._acq_avg_var.get(),
            "timestamp":   datetime.now(),
        }

        if target == "dark":
            self.status_var.set(
                f"Dark spectrum captured ({len(wl)} pts)")
        elif target == "reference":
            self.ref_wl   = wl
            self.ref_cn   = self._acq_dark_corrected(wl, cn, inttime)
            self._ref_path = None
            self.status_var.set(
                f"Reference set from spectrometer ({len(wl)} pts)")
            self._plot_raw()
        else:
            self.samp_wl  = wl
            self.samp_cn  = self._acq_dark_corrected(wl, cn, inttime)
            self._samp_path = None
            self.status_var.set(
                f"Sample set from spectrometer ({len(wl)} pts)")
            self.result_var.set("—")
            for w in self.slider_frame.winfo_children():
                w.destroy()
            self._slider_layers_full = None
            self._slider_R_measured  = None
            self._plot_raw()
        self._acq_update_captured_label()
        messagebox.showinfo("Saved",
            f"Spectrum saved as {target}.\n"
            f"{len(wl)} points, {wl[0]:.0f}–{wl[-1]:.0f} nm.",
            parent=self._acquire_win)

    def _acq_update_captured_label(self):
        """Refresh the 'what's been captured' indicator."""
        labels = {"dark": "Dark", "reference": "Reference", "sample": "Sample"}
        lines = []
        for key, name in labels.items():
            if key in self._acq_captures:
                ts = self._acq_captures[key]["timestamp"].strftime("%H:%M:%S")
                lines.append(f"✅ {name} — {ts}")
            else:
                lines.append(f"⬜ {name} — not captured")
        self._acq_captured_var.set("\n".join(lines))

    # ── Multi-band (HDR) stitching ────────────────────────────────────────

    def _acq_full_per_ms(self, cn_full, inttime):
        """Dark-subtracted counts-per-ms on the FULL detector grid.

        Mirrors _acq_dark_corrected but works on the unmasked spectrum so
        bands can reach UV/IR outside CALC_RANGE_NM. Returns (values, ok);
        ok is False when no usable dark was available, in which case the
        plain rate cn/inttime is returned (no baseline subtraction).
        """
        dark = self._acq_captures.get("dark")
        if dark is None or len(dark.get("cn_full", [])) != len(cn_full):
            return cn_full / inttime, False
        dark_per_ms = dark["cn_full"] / dark["inttime_ms"]
        return (cn_full / inttime) - dark_per_ms, True

    def _acq_commit_band(self, target):
        """Splice the current live band into the stitched reference/sample.

        Uses the latest full-spectrum capture, keeps only the pixels inside
        the Band λ window, converts them to dark-subtracted counts/ms (so
        this band shares one normalized scale with every other band no
        matter its integration time), and writes them into the target's
        stitched array. Where a new band overlaps an already-filled region
        the two are averaged. The compacted result becomes the active
        reference/sample the fit runs on.
        """
        if self._acq_last_cn_full is None:
            messagebox.showwarning("No data",
                "Start Preview (or acquire once) so there's a spectrum to "
                "commit, then set the integration time for this band.",
                parent=self._acquire_win)
            return

        try:
            lo = float(self._acq_band_lo_var.get())
            hi = float(self._acq_band_hi_var.get())
        except ValueError:
            messagebox.showerror("Input error",
                "Band λ min and max must both be numbers.",
                parent=self._acquire_win)
            return
        if hi <= lo:
            messagebox.showerror("Input error",
                "Band λ max must be greater than min.",
                parent=self._acquire_win)
            return

        wl_full = self._acq_last_wl_full
        cn_full = self._acq_last_cn_full
        inttime = self._acq_inttime_var.get()

        band_mask = (wl_full >= lo) & (wl_full <= hi)
        if int(band_mask.sum()) < 5:
            messagebox.showerror("Empty band",
                f"Only {int(band_mask.sum())} detector pixels fall in "
                f"{lo:.0f}–{hi:.0f} nm. Check the range against this "
                "spectrometer's coverage.",
                parent=self._acquire_win)
            return

        # Saturation guard — a clipped band can't be trusted; suggest a
        # shorter integration time. Heuristic; skipped if the driver
        # doesn't expose a max_intensity.
        sat = getattr(self._acq_spec, "max_intensity", None)
        if sat:
            in_band_max = float(np.max(cn_full[band_mask]))
            if in_band_max >= 0.90 * float(sat):
                if not messagebox.askyesno("Possible saturation",
                        f"The brightest pixel in {lo:.0f}–{hi:.0f} nm is "
                        f"{in_band_max:.0f} counts, near this detector's max "
                        f"(~{float(sat):.0f}). That band may be clipped — "
                        "lower the integration time and re-preview.\n\n"
                        "Commit anyway?",
                        parent=self._acquire_win):
                    return

        per_ms, ok = self._acq_full_per_ms(cn_full, inttime)
        if not ok:
            messagebox.showwarning("No dark",
                "No dark spectrum (matching this capture's length) has been "
                "saved, so this band was committed without baseline "
                "subtraction. Save Dark first for an accurate result.",
                parent=self._acquire_win)

        # Initialise (or reuse) the stitch accumulator for this target
        st = self._acq_stitch.get(target)
        if st is None or len(st["wl"]) != len(wl_full):
            st = {"wl": wl_full.copy(),
                  "cn_per_ms": np.full(len(wl_full), np.nan),
                  "bands": []}
            self._acq_stitch[target] = st

        idx      = np.where(band_mask)[0]
        old      = st["cn_per_ms"][idx]
        new      = per_ms[idx]
        combined = np.where(np.isnan(old), new, 0.5 * (old + new))
        st["cn_per_ms"][idx] = combined
        st["bands"].append({
            "lo": lo, "hi": hi, "inttime_ms": inttime,
            "avg": self._acq_avg_var.get(),
            "timestamp": datetime.now(),
            "npix": int(band_mask.sum()),
        })

        # Push the compacted stitched spectrum to the active ref/sample
        filled = ~np.isnan(st["cn_per_ms"])
        wl_c   = st["wl"][filled]
        cn_c   = st["cn_per_ms"][filled]
        if target == "reference":
            self.ref_wl   = wl_c
            self.ref_cn   = cn_c
            self._ref_path = None
        else:
            self.samp_wl  = wl_c
            self.samp_cn  = cn_c
            self._samp_path = None
            self.result_var.set("—")
            for w in self.slider_frame.winfo_children():
                w.destroy()
            self._slider_layers_full = None
            self._slider_R_measured  = None

        self._acq_update_stitch_label()
        self._plot_raw()
        self.status_var.set(
            f"{target.title()}: band {lo:.0f}–{hi:.0f} nm @ {inttime} ms "
            f"committed  ({len(st['bands'])} bands, {int(filled.sum())} pts).")

    def _acq_clear_bands(self, target):
        """Discard the stitched bands for one target and clear its data."""
        self._acq_stitch[target] = None
        if target == "reference":
            self.ref_wl = None
            self.ref_cn = None
        else:
            self.samp_wl = None
            self.samp_cn = None
        self._acq_update_stitch_label()
        self._plot_raw()
        self.status_var.set(f"Cleared stitched {target} bands.")

    def _acq_preview_stitched(self):
        """Plot the current stitched reference/sample (counts/ms) with the
        band edges marked, so seams can be eyeballed before fitting."""
        ref  = self._acq_stitch.get("reference")
        samp = self._acq_stitch.get("sample")
        has_ref  = bool(ref  and ref["bands"])
        has_samp = bool(samp and samp["bands"])
        if not has_ref and not has_samp:
            messagebox.showinfo("Nothing stitched",
                "Commit at least one band first.", parent=self._acquire_win)
            return

        self._acq_ax.clear()
        for st, color, lab in ((ref, "gray", "Reference"),
                               (samp, "steelblue", "Sample")):
            if st and st["bands"]:
                fill = ~np.isnan(st["cn_per_ms"])
                self._acq_ax.plot(st["wl"][fill], st["cn_per_ms"][fill],
                                  color=color, lw=1, label=lab)
                for b in st["bands"]:
                    for edge in (b["lo"], b["hi"]):
                        self._acq_ax.axvline(edge, color=color, ls=":",
                                             lw=0.6, alpha=0.4)
        self._acq_ax.set_xlabel("Wavelength (nm)")
        self._acq_ax.set_ylabel("Counts / ms (dark-subtracted)")
        self._acq_ax.set_title("Stitched multi-band spectra")
        self._acq_ax.legend()
        self._acq_canvas.draw()

    def _acq_update_stitch_label(self):
        """Refresh the committed-bands summary in the acquire panel."""
        if not hasattr(self, "_acq_stitch_var"):
            return
        lines = []
        for target in ("reference", "sample"):
            st   = self._acq_stitch.get(target)
            name = target.title()
            if not st or not st["bands"]:
                lines.append(f"{name}: —")
                continue
            segs = ", ".join(
                f"{b['lo']:.0f}–{b['hi']:.0f}@{b['inttime_ms']}ms"
                for b in st["bands"])
            filled = int(np.sum(~np.isnan(st["cn_per_ms"])))
            lines.append(f"{name} ({filled} pts): {segs}")
        self._acq_stitch_var.set("\n".join(lines))

    def _build_layers_string(self):
        """Build a 'Bottom/Middle/Top' string describing the current film
        stack, for the template's Layers box.

        self.layer_rows is ordered top (incident side) -> substrate, with
        the last row always being the substrate. The substrate itself is
        not a deposited film, so it's excluded here — only the film rows
        are included, reversed so the string reads bottom-to-top (closest
        to the substrate first, closest to incident light last).
        """
        if not self.layer_rows:
            return ""
        film_rows = self.layer_rows[:-1]   # everything but the substrate
        materials = [row["material"].get() for row in film_rows]
        materials.reverse()                # bottom -> top
        return "/".join(materials)

    def _acq_export_template(self):
        """Fill an Excel template's CopyPaste and Data Table sheets from
        captured dark/reference/sample spectra.

        - CopyPaste sheet (columns A, B, D, F): full, unmasked wavelengths
          and raw intensities for dark, reference, and sample — a complete
          archive of what the spectrometer returned.
        - Data Table sheet: row 4 (Sample # in A4, Layers Bottom/Middle/Top
          in merged B4:D4) and row 6 (Int ms for dark/ref/sample, Scans
          to Average, Data Update Rate) are the only rows touched —
          nothing else on that sheet is written.
        """
        missing = [t for t in ("dark", "reference", "sample")
                   if t not in self._acq_captures]
        if missing:
            messagebox.showwarning(
                "Missing captures",
                "Capture and save all three spectra first.\n"
                f"Still missing: {', '.join(missing)}",
                parent=self._acquire_win)
            return

        dark = self._acq_captures["dark"]
        ref  = self._acq_captures["reference"]
        samp = self._acq_captures["sample"]

        n_full = len(dark["wl_full"])
        if len(ref["wl_full"]) != n_full or len(samp["wl_full"]) != n_full:
            messagebox.showerror(
                "Length mismatch",
                "Dark, reference, and sample full spectra have different "
                "numbers of points — recapture them before exporting.",
                parent=self._acquire_win)
            return

        try:
            from openpyxl import load_workbook
        except ImportError:
            messagebox.showerror("Missing library",
                "openpyxl is not installed.\nRun in terminal:\n"
                "  pip install openpyxl",
                parent=self._acquire_win)
            return

        if not os.path.exists(TEMPLATE_PATH):
            messagebox.showerror(
                "Template not found",
                f"Excel template not found at:\n{TEMPLATE_PATH}\n\n"
                "Make sure 'Sample Template.xlsx' is in the same folder "
                "as this script.",
                parent=self._acquire_win)
            return
        template_path = TEMPLATE_PATH

        out_path = filedialog.asksaveasfilename(
            title="Save filled template as...",
            defaultextension=".xlsx",
            initialfile=os.path.splitext(os.path.basename(template_path))[0]
                        + "_filled.xlsx",
            filetypes=[("Excel files", "*.xlsx")])
        if not out_path:
            return

        try:
            wb    = load_workbook(template_path)
            ws_cp = wb["CopyPaste"]
            ws_dt = wb.worksheets[0]     # "Data Table" — first sheet

            # ── CopyPaste: full raw archive ──────────────────────────
            cp_start = 2
            wl_full  = dark["wl_full"]
            for i in range(n_full):
                r = cp_start + i
                ws_cp.cell(row=r, column=1, value=float(wl_full[i]))          # A
                ws_cp.cell(row=r, column=2, value=float(dark["cn_full"][i]))  # B
                ws_cp.cell(row=r, column=4, value=float(ref["cn_full"][i]))   # D
                ws_cp.cell(row=r, column=6, value=float(samp["cn_full"][i]))  # F

            cp_max = ws_cp.max_row
            for r in range(cp_start + n_full, cp_max + 1):
                for col in (1, 2, 4, 6):
                    cell = ws_cp.cell(row=r, column=col)
                    if cell.value is not None:
                        cell.value = None

            # ── Data Table row 4: Sample # and Layers (Bottom/Middle/Top) ──
            # B4:D4 is a merged cell in this template — only the top-left
            # anchor (B4) is writable; writing C4/D4 directly raises
            # "MergedCell is read-only".
            ws_dt["A4"] = self._acq_sample_num_var.get().strip()
            ws_dt["B4"] = self._build_layers_string()

            # ── Data Table row 6 only: Int ms / Scans / Update Rate ───
            ws_dt["B6"] = dark["inttime_ms"]
            ws_dt["C6"] = ref["inttime_ms"]
            ws_dt["D6"] = samp["inttime_ms"]
            ws_dt["E6"] = samp["avg"]
            ws_dt["F6"] = samp["inttime_ms"] + 5    # Data Update Rate (ms)

            wb.save(out_path)
        except Exception as e:
            messagebox.showerror("Export failed", str(e), parent=self._acquire_win)
            return

        messagebox.showinfo(
            "Template filled",
            f"CopyPaste: {n_full} full-spectrum points archived.\n"
            f"Data Table row 4: Sample # and Layers filled in.\n"
            f"Data Table row 6: integration times, scans to average, "
            f"and data update rate updated.\n\nSaved to:\n{out_path}",
            parent=self._acquire_win)

    def _acq_save_csv(self):
        """Save last spectrum to a CSV file (full, unmasked spectrum)."""
        if self._acq_last_wl_full is None:
            messagebox.showwarning("No data", "Acquire a spectrum first.",
                                    parent=self._acquire_win)
            return
        path = filedialog.asksaveasfilename(
            title="Save Spectrum",
            defaultextension=".csv",
            filetypes=[("CSV files", "*.csv")])
        if not path:
            return
        with open(path, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["Wavelength_nm", "Counts"])
            for w, c in zip(self._acq_last_wl_full, self._acq_last_cn_full):
                writer.writerow([f"{w:.4f}", f"{c:.2f}"])
        messagebox.showinfo("Saved",
            f"Spectrum saved to {path}\n"
            f"({len(self._acq_last_wl_full)} points, full unmasked range)",
            parent=self._acquire_win)

# ─────────────────────────────────────────────────────────────────────────────
#  ENTRY POINT
# ─────────────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    root = tk.Tk()
    app  = App(root)
    root.mainloop()
