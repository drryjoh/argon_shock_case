#!/usr/bin/env python3
"""
Read AMReX plotfile and measure the 10-90% temperature rise shock thickness.
Usage: python3 measure_shock.py plt01000
"""
import sys
import numpy as np

def read_amrex_plotfile_1d(pltdir, comp_name):
    """Extract a 1D profile (averaged over y,z) for one component from a single-level plotfile."""
    # Parse Header for variable names and geometry
    with open(f"{pltdir}/Header") as f:
        lines = f.read().splitlines()
    n_comp = int(lines[1])
    comp_names = [lines[2 + i] for i in range(n_comp)]
    comp_idx = comp_names.index(comp_name)

    # Get domain info from Header
    # prob_lo on its own line after "geometry..." section
    # Lines after comp_names: spacedim, time, max_level, ...
    # Header format after comp names:
    # spacedim, time, finest_level, prob_lo, prob_hi, ...
    offset = 2 + n_comp
    spacedim = int(lines[offset])
    time = float(lines[offset + 1])
    # finest_level at offset+2; prob_lo at offset+3; prob_hi at offset+4
    prob_lo = list(map(float, lines[offset + 3].split()))
    prob_hi = list(map(float, lines[offset + 4].split()))

    # Read Cell_H for FAB info
    with open(f"{pltdir}/Level_0/Cell_H") as f:
        cell_lines = f.read().splitlines()
    # Find "FabOnDisk:" line to get filename and byte offset
    fab_file = None
    for line in cell_lines:
        if line.startswith("FabOnDisk:"):
            parts = line.split()
            fab_file = parts[1]
            byte_offset = int(parts[2])
            break

    # Open binary data file, skip text header
    with open(f"{pltdir}/Level_0/{fab_file}", "rb") as f:
        f.seek(byte_offset)
        raw = f.read(100)  # read start of text header
        # Find end of text header (newline after the box spec)
        # The header looks like: "FAB ((...),...)(lo hi type)\n"
        # Find the \n
        nl_pos = raw.index(b'\n')
        f.seek(byte_offset + nl_pos + 1)
        # Read all binary data: nx*ny*nz * n_comp doubles
        data = np.frombuffer(f.read(), dtype=np.float64)

    # Box dims: (0,0,0) to (1999,1,1) -> 2000 x 2 x 2
    nx, ny, nz = 2000, 2, 2
    # AMReX stores comp-major: all of comp0, then comp1, ...
    # Within each comp: Fortran order, x varies fastest
    total_cells = nx * ny * nz
    comp_data = data[comp_idx * total_cells : (comp_idx + 1) * total_cells]
    # Reshape to (nx, ny, nz) Fortran order then average over y,z
    arr3d = comp_data.reshape((nx, ny, nz), order='F')
    profile = arr3d[:, :, :].mean(axis=(1, 2))  # shape (nx,)

    x = prob_lo[0] + (np.arange(nx) + 0.5) * (prob_hi[0] - prob_lo[0]) / nx
    return x, profile, time


def measure_shock_thickness(x_cm, T):
    """Measure 10-90% temperature rise width in nm."""
    T_min, T_max = T.min(), T.max()
    T_10 = T_min + 0.10 * (T_max - T_min)
    T_90 = T_min + 0.90 * (T_max - T_min)

    # Find crossing points by linear interpolation
    def crossing(val):
        for i in range(len(T) - 1):
            if (T[i] - val) * (T[i+1] - val) <= 0:
                t = (val - T[i]) / (T[i+1] - T[i])
                return x_cm[i] + t * (x_cm[i+1] - x_cm[i])
        return None

    x_10 = crossing(T_10)
    x_90 = crossing(T_90)
    if x_10 is None or x_90 is None:
        return None
    return abs(x_90 - x_10) * 1e7  # cm -> nm


if __name__ == "__main__":
    pltdir = sys.argv[1] if len(sys.argv) > 1 else "plt01000"
    x, T, time = read_amrex_plotfile_1d(pltdir, "Temp")

    dx_nm = (x[1] - x[0]) * 1e7  # cm -> nm
    print(f"Plotfile: {pltdir}")
    print(f"Time: {time:.4e} s")
    print(f"dx = {dx_nm:.3f} nm")
    print(f"T_min = {T.min():.2f} K, T_max = {T.max():.2f} K")

    thickness_nm = measure_shock_thickness(x, T)
    if thickness_nm is not None:
        print(f"\n10-90% shock thickness = {thickness_nm:.2f} nm")
        print(f"                       = {thickness_nm/dx_nm:.2f} cells")
        print(f"SPLAY reference at n=2000: ~40 nm (~10 cells)")
    else:
        print("Could not find crossing points.")

    # Print the shock region profile (cells with large dT/dx)
    dT = np.diff(T)
    peak_idx = np.argmax(np.abs(dT))
    lo = max(0, peak_idx - 15)
    hi = min(len(T), peak_idx + 15)
    print(f"\nShock region profile (cells {lo}-{hi}):")
    print(f"{'x (nm)':>12}  {'T (K)':>10}")
    for i in range(lo, hi):
        print(f"{x[i]*1e7:12.2f}  {T[i]:10.2f}")
