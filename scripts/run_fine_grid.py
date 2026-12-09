"""Grid and window convergence of the six-band numbers for sample E, with the sparse top-state
solver of kpenvelope 0.42 (shift-invert Lanczos; energies equal the dense ones to about 1e-13 eV).

The six-band results of the paper (spin splitting at k_F, alpha_SIA = 0.10 meV nm; light-hole share
9 to 12 %) were computed on a 0.1 nm grid. Here the same self-consistent potential of sample E
(results/band_profile_E.json, interpolated linearly) is solved on 0.1, 0.05 and 0.025 nm grids and in
two windows, with the GaN set of Rinke et al. (2008) as in run_followups.py. For each case:
  - the top six subband energies at k = 0 and the spin splitting of the top pair at k_F = 0.868 nm^-1;
  - the holes of each subband at p = 1.2e13 cm^-2 and T = 0, from the dispersion on a k grid along
    one in-plane direction (the c-plane bands are isotropic to within the splitting), and the share
    held by subbands lighter than 1 m0 at their Fermi wavevector.
The potential is held fixed (no new self-consistency), so this tests the numerics only.
usage: python3 scripts/run_fine_grid.py -> results/fine_grid.json  (about 8 min on 2 cores)"""
import json
import os
import time

import numpy as np
import kpenvelope
from kpenvelope import gan_rinke2008
from kpenvelope.dispersion import subband_dispersion
from kpenvelope.solver import set_eigensolver

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
P_CM2 = 1.2e13
KF = 0.868
NS = 8                       # four Kramers pairs


def holes(kts, E):
    """Sheet density (cm^-2) per state at T = 0 for a hole Fermi level found by bisection.
    E: valence energies (eV) on kts (descending in each row). Each branch holds one state per k."""
    def dens(ef):
        out = []
        for b in range(E.shape[1]):
            occ = E[:, b] > ef                          # hole states above the Fermi level
            if not occ.any():
                out.append(0.0)
                continue
            # area of the occupied disk, with linear interpolation at the crossing
            i = np.where(~occ)[0]
            if i.size == 0:
                kmax = kts[-1]
            else:
                j = i[0]
                k0, k1, e0, e1 = kts[j - 1], kts[j], E[j - 1, b], E[j, b]
                kmax = k0 + (e0 - ef) / (e0 - e1) * (k1 - k0)
            out.append(kmax ** 2 / (4 * np.pi) * 1e14)   # nm^-2 -> cm^-2
        return np.array(out)
    lo, hi = E.min(), E.max()
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if dens(mid).sum() > P_CM2:
            lo = mid
        else:
            hi = mid
    ef = 0.5 * (lo + hi)
    return ef, dens(ef)


def mass_at(kts, Eb, k):
    """In-plane mass (m0) from E(k) slope at k: m = hbar^2 k / (dE/dk)."""
    dEdk = np.interp(k, 0.5 * (kts[1:] + kts[:-1]), np.diff(Eb) / np.diff(kts))
    return 0.0761996424 * k / abs(dEdk)            # hbar^2/m0 in eV nm^2


def run(dz, window):
    d = json.load(open(os.path.join(R, "band_profile_E.json")))
    z0, Ev0 = np.array(d["z_nm"]), np.array(d["Ev_eV"])
    z = np.arange(window[0], window[1] + 1e-9, dz)
    V = -np.interp(z, z0, Ev0)
    zz = z - z[0]
    p = gan_rinke2008()
    t = time.time()
    kts = np.linspace(0.0, 1.6, 65)
    E = subband_dispersion(p, zz, kts, potential=V, n_states=NS)
    ef, n = holes(kts, E)
    sF = subband_dispersion(p, zz, np.array([KF]), potential=V, n_states=2)[0]
    subs = []
    for b in range(NS):
        if n[b] <= 0:
            continue
        kf = np.sqrt(4 * np.pi * n[b] * 1e-14)
        subs.append({"branch": b, "n_cm2": float(n[b]), "kF_nm": round(float(kf), 4),
                     "m_m0": round(float(mass_at(kts, E[:, b], kf)), 3)})
    light = sum(s["n_cm2"] for s in subs if s["m_m0"] <= 1.0) / P_CM2
    return {"dz_nm": dz, "window_nm": list(window), "points": int(z.size),
            "E_top_k0_meV": [round(float(v) * 1e3, 3) for v in E[0, :6]],
            "split_kF_meV": round(abs(float(sF[0] - sF[1])) * 1e3, 4),
            "alpha_meV_nm": round(abs(float(sF[0] - sF[1])) * 1e3 / (2 * KF), 4),
            "subbands": subs, "light_share": round(float(light), 4),
            "seconds": round(time.time() - t, 1)}


def main():
    set_eigensolver("sparse")
    rows = []
    for window in ((-8.0, 12.0), (-14.0, 18.0)):
        for dz in (0.1, 0.05, 0.025):
            r = run(dz, window)
            print(json.dumps(r), flush=True)
            rows.append(r)
    set_eigensolver("dense")
    chk = run(0.1, (-8.0, 12.0))
    out = {"kpenvelope": kpenvelope.__version__, "p_cm2": P_CM2, "k_F_nm": KF, "rows": rows,
           "dense_check_0.1nm": {"split_kF_meV": chk["split_kF_meV"],
                                 "light_share": chk["light_share"],
                                 "E_top_k0_meV": chk["E_top_k0_meV"]},
           "note": "fixed self-consistent potential of sample E; hard walls at the window edges"}
    json.dump(out, open(os.path.join(R, "fine_grid.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
