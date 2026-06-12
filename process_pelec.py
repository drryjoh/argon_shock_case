#!/usr/bin/env python3
"""
Read the latest PeleC AMReX plotfile, extract the 1D shock profile,
save numpy arrays, and produce a 3-panel plot matching the style of
plot_resolved.py (density, pressure, temperature vs x − x_shock [µm]).

Usage:
    python process_pelec.py                        # auto-find latest plt*
    python process_pelec.py plt13055               # specific plotfile
    python process_pelec.py plt13055 --window 0.15 # wider window [µm]
    python process_pelec.py --save pelec_shock.png
"""

import re
import sys
import glob
import os
import struct
import argparse
import numpy as np
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# AMReX plotfile reader (no yt / amrex-python required)
# ---------------------------------------------------------------------------

def read_header(plotdir):
    """Parse the AMReX plotfile Header file.

    Returns
    -------
    vars      : list of variable names (as stored in the file)
    prob_lo   : array, shape (ndim,), CGS
    prob_hi   : array, shape (ndim,), CGS
    dx        : float, cell size in x [cm]
    time      : float [s]
    """
    hpath = os.path.join(plotdir, "Header")
    with open(hpath) as f:
        lines = [l.strip() for l in f.readlines()]
    idx = 0
    # version string
    _version = lines[idx]; idx += 1
    nvar = int(lines[idx]); idx += 1
    vnames = []
    for _ in range(nvar):
        vnames.append(lines[idx]); idx += 1
    ndim = int(lines[idx]); idx += 1
    time = float(lines[idx]); idx += 1
    _max_level = int(lines[idx]); idx += 1
    prob_lo = np.array([float(v) for v in lines[idx].split()]); idx += 1
    prob_hi = np.array([float(v) for v in lines[idx].split()]); idx += 1
    # skip ref_ratio, domain boxes, steps
    idx += 1  # ref_ratio (empty for single level)
    idx += 1  # domain box
    idx += 1  # steps
    cell_sizes = np.array([float(v) for v in lines[idx].split()]); idx += 1
    dx = cell_sizes[0]
    return vnames, prob_lo, prob_hi, dx, time


def parse_cell_h(plotdir):
    """Parse Level_0/Cell_H.

    Returns list of dicts: {'file': str, 'offset': int, 'lo': (i0,j0), 'hi': (i1,j1)}
    """
    path = os.path.join(plotdir, "Level_0", "Cell_H")
    with open(path) as f:
        lines = [l.strip() for l in f.readlines()]

    idx = 0
    idx += 1  # version
    idx += 1  # unknown int
    idx += 1  # ncomp
    idx += 1  # ngrow

    # BoxArray line: "(nboxes 0"
    m = re.match(r'\((\d+)', lines[idx]); idx += 1
    nboxes = int(m.group(1))

    boxes = []
    for _ in range(nboxes):
        # format: ((lo0,lo1) (hi0,hi1) (0,0))
        nums = list(map(int, re.findall(r'-?\d+', lines[idx]))); idx += 1
        lo = (nums[0], nums[1])
        hi = (nums[2], nums[3])
        boxes.append({'lo': lo, 'hi': hi})
    idx += 1  # closing ")"

    nfabs = int(lines[idx]); idx += 1
    fabs = []
    for k in range(nfabs):
        # FabOnDisk: Cell_D_XXXXX offset
        parts = lines[idx].split(); idx += 1
        fname  = parts[1]
        offset = int(parts[2])
        box    = boxes[k]
        fabs.append({'file': fname, 'offset': offset,
                     'lo': box['lo'], 'hi': box['hi']})
    return fabs


def read_fab(plotdir, fab_info, ncomp):
    """Read one FAB from disk, average over j, return array shape (ncomp, ni)."""
    fpath  = os.path.join(plotdir, "Level_0", fab_info['file'])
    offset = fab_info['offset']
    lo     = fab_info['lo']
    hi     = fab_info['hi']
    ni     = hi[0] - lo[0] + 1
    nj     = hi[1] - lo[1] + 1

    with open(fpath, 'rb') as f:
        f.seek(offset)
        # AMReX FAB header is a single line ending with \n; skip it
        while True:
            c = f.read(1)
            if c == b'\n' or c == b'':
                break
        # Read binary doubles
        nbytes = ni * nj * ncomp * 8
        raw    = f.read(nbytes)

    data = np.frombuffer(raw, dtype=np.float64)
    # AMReX stores: [comp0 all cells, comp1 all cells, ...]
    # Within each comp: i varies fastest (Fortran order), shape (nj, ni)
    data = data.reshape(ncomp, nj, ni)   # (ncomp, nj, ni)
    # Average over j to get 1D profile
    return data.mean(axis=1)             # (ncomp, ni)


def read_plotfile_1d(plotdir):
    """Read a PeleC 2D AMReX plotfile, return 1D (y-averaged) profile in CGS."""
    vnames, prob_lo, prob_hi, dx, time = read_header(plotdir)
    fabs   = parse_cell_h(plotdir)
    ncomp  = len(vnames)

    # Sort FABs by starting i-index so we assemble left→right
    fabs_sorted = sorted(fabs, key=lambda f: f['lo'][0])

    strips = []
    for fab in fabs_sorted:
        strip = read_fab(plotdir, fab, ncomp)   # (ncomp, ni)
        strips.append(strip)

    data_1d = np.concatenate(strips, axis=1)    # (ncomp, nx_total)
    nx      = data_1d.shape[1]

    # Cell-centre x coordinates [cm]
    x_cgs = prob_lo[0] + (np.arange(nx) + 0.5) * dx

    result = {'x_cgs': x_cgs, 'time': time, 'vnames': vnames}
    for k, name in enumerate(vnames):
        result[name] = data_1d[k]
    return result


# ---------------------------------------------------------------------------
# Unit conversions and shock centering
# ---------------------------------------------------------------------------

CGS_TO_SI = {
    'density' : 1e3,           # g/cm³  → kg/m³
    'pressure': 0.1,           # dyne/cm² → Pa
    'x_velocity': 1e-2,        # cm/s → m/s
    'x_cgs'   : 1e-2,          # cm → m
}

T_SHOCK_MID = 1500.0   # K for shock-center interpolation


def shock_centre(x_m, T):
    """Find x [m] where T crosses T_SHOCK_MID."""
    crossings = np.where((T[:-1] - T_SHOCK_MID) * (T[1:] - T_SHOCK_MID) < 0)[0]
    if len(crossings):
        i    = crossings[0]
        frac = (T_SHOCK_MID - T[i]) / (T[i + 1] - T[i])
        return x_m[i] + frac * (x_m[i + 1] - x_m[i])
    # fallback: location of max |∇ρ|
    rho = T   # reuse variable; caller should not pass T here
    return x_m[np.argmax(np.abs(np.gradient(T, x_m)))]


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="PeleC shock post-processor")
    parser.add_argument("plotdir", nargs="?", default="",
                        help="AMReX plotfile directory (default: latest plt*)")
    parser.add_argument("--window", type=float, default=0.1,
                        help="Half-width of x window [µm] (default 0.1)")
    parser.add_argument("--save", default="",
                        help="Output image filename (default: show interactively)")
    args = parser.parse_args()

    # --- locate plotfile ---------------------------------------------------
    if args.plotdir:
        plotdir = args.plotdir
    else:
        candidates = sorted(glob.glob("plt?????"))
        if not candidates:
            sys.exit("No plt????? directories found.")
        plotdir = candidates[-1]
    print(f"Reading plotfile: {plotdir}")

    # --- read data --------------------------------------------------------
    d = read_plotfile_1d(plotdir)
    x_m   = d['x_cgs'] * 1e-2                   # m
    rho   = d['density']   * 1e3                 # kg/m³
    p     = d['pressure']  * 0.1                 # Pa
    T     = d['Temp']                            # K (no conversion)
    u     = d['x_velocity'] * 1e-2              # m/s
    t_s   = d['time']

    print(f"  time = {t_s:.4e} s")
    print(f"  nx   = {len(x_m)}")
    print(f"  T    min={T.min():.1f} K  max={T.max():.1f} K")
    print(f"  rho  min={rho.min():.4f}  max={rho.max():.4f}  kg/m³")
    print(f"  p    min={p.min():.4e}  max={p.max():.4e}  Pa")

    # --- find shock centre ------------------------------------------------
    xc = shock_centre(x_m, T)
    x_rel_um = (x_m - xc) * 1e6    # µm, centred at shock
    print(f"  shock centre: {xc*1e6:.3f} µm (absolute)")

    # --- save numpy arrays ------------------------------------------------
    stem = os.path.splitext(args.save)[0] if args.save else "pelec_shock"
    npz_path = stem + ".npz"
    np.savez(npz_path, x_m=x_m, x_rel_um=x_rel_um,
             rho_kgm3=rho, p_Pa=p, T_K=T, u_ms=u, time_s=np.array([t_s]))
    print(f"  Saved: {npz_path}")

    # Also save individual .npy files
    for name, arr in [("x_m", x_m), ("x_rel_um", x_rel_um),
                      ("rho_kgm3", rho), ("p_Pa", p), ("T_K", T), ("u_ms", u)]:
        np.save(name + ".npy", arr)
    print(f"  Saved individual .npy files: x_m, x_rel_um, rho_kgm3, p_Pa, T_K, u_ms")

    # --- shock thickness (10–90% of ΔT) -----------------------------------
    T_pre  = T[x_rel_um > 0.05].mean() if np.any(x_rel_um > 0.05) else T[-1]
    T_post = T[x_rel_um < -0.05].mean() if np.any(x_rel_um < -0.05) else T[0]
    dT     = T_post - T_pre
    T_10   = T_pre  + 0.10 * dT
    T_90   = T_pre  + 0.90 * dT
    # find x where T crosses T_10 and T_90 (going right to left through shock)
    mask_shock = np.abs(x_rel_um) < 0.5
    x_s = x_rel_um[mask_shock]
    T_s = T[mask_shock]
    def crossing(x_arr, T_arr, level):
        idx = np.where((T_arr[:-1] - level) * (T_arr[1:] - level) < 0)[0]
        if not len(idx):
            return np.nan
        i = idx[0]
        return x_arr[i] + (level - T_arr[i]) / (T_arr[i+1] - T_arr[i]) * (x_arr[i+1] - x_arr[i])
    x_10 = crossing(x_s, T_s, T_10)
    x_90 = crossing(x_s, T_s, T_90)
    thickness_nm = abs(x_90 - x_10) * 1e3 if not (np.isnan(x_10) or np.isnan(x_90)) else np.nan
    print(f"  Shock thickness (10–90%% ΔT): {thickness_nm:.1f} nm")

    # --- plot -------------------------------------------------------------
    half_um = args.window
    mask = np.abs(x_rel_um) <= half_um

    fig, axes = plt.subplots(1, 3, figsize=(15.6, 5.2), constrained_layout=True)
    fig.suptitle(
        f"PeleC argon shock  M≈5.03  PPM+NS  n=2000  t={t_s*1e9:.3f} ns\n"
        f"Centred at T={T_SHOCK_MID:.0f} K  |  ±{half_um:.2f} µm  "
        f"|  shock thickness ≈{thickness_nm:.0f} nm (10–90%% ΔT)",
        fontsize=11, fontweight="bold"
    )

    plot_vars = [
        ("rho_kgm3", rho,  r"Density  [kg/m³]"),
        ("p_Pa",     p,    "Pressure  [Pa]"),
        ("T_K",      T,    "Temperature  [K]"),
    ]

    for ax, (_, arr, ylabel) in zip(axes, plot_vars):
        ax.plot(x_rel_um[mask], arr[mask],
                color="tab:blue", lw=2.0, label="PeleC PPM NS n=2000")
        ax.set_xlabel("x − x_shock  [µm]", fontsize=10)
        ax.set_ylabel(ylabel, fontsize=10)
        ax.set_xlim(-half_um, half_um)
        ax.ticklabel_format(style="sci", axis="y", scilimits=(-2, 4))
        ax.axvline(0, color="k", lw=0.6, ls=":", alpha=0.35)
        ax.grid(True, alpha=0.22, linestyle=":")
        ax.tick_params(labelsize=9)
        ax.legend(fontsize=8, loc="upper right", framealpha=0.85)

    if args.save:
        fig.savefig(args.save, dpi=300, bbox_inches="tight")
        print(f"  Figure saved: {args.save}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
