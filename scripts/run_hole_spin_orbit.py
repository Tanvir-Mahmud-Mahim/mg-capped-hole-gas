"""Spin splitting of the holes in sample E with the crystal's own k-linear term included.

The six-band calculation of run_followups.py (kpenvelope) leaves out the k-linear parameter A7 of the
wurtzite valence band, as most six-band work does. Rinke et al., Phys. Rev. B 77, 075202 (2008), whose
A1 to A6 we use, also give A7 = 0.046 eV A for GaN (their Table V); Dugdale, Brand and Abram, Phys. Rev. B
61, 12933 (2000), give 0.179 to 0.194 eV A. By symmetry the heavy-hole band of bulk wurtzite has no
k-linear spin splitting (only a cubic one; Fu and Wu, J. Appl. Phys. 104, 093712 (2008)), but the two
lighter bands do, and in GaN without strain the three bands lie within 22 meV of each other, so a confined
heavy hole near k_F carries some of their character.

This script writes the six-band Hamiltonian afresh in the Cartesian basis u_x, u_y, u_z times spin, with
the kinetic block of Takhtamirov (arXiv:1505.00516, Eqs. A6 to A8: N3 = i sqrt2 A7 / hbar), crystal field
Delta1 L_z^2 and spin-orbit Delta2 L_z s_z + Delta3 (L_x s_x + L_y s_y) (Pauli s). It is a separate code from
kpenvelope and from the companion PRB solver (which use the Chuang-Chang matrix), so it also checks them.

1. Bulk check with A7 = 0: eigenvalues against the companion PRB code (gan2dhg.kp6) at random k.
2. Bulk with A7: the heavy-hole splitting must fall faster than k toward k = 0 (no linear term); the
   other two bands split linearly.
3. Sample E (self-consistent potential of run_band_profile.py, z along the growth direction): splitting of
   the top subband at k_F = 0.868 nm^-1 for A7 = 0, +-0.046, +-0.19 eV A (the sign of A7 relative to the
   field is not fixed with confidence, so both are given), at three in-plane directions; grid and window
   checks; alpha_eff = splitting / (2 k_F).
4. The same with the barrier as Al0.25Ga0.75N: parameters interpolated between the GaN and AlN columns of
   Rinke et al. (AlN crystal field -0.230 eV, the experimental value they quote; spin-orbit 0.019 eV, also
   0.036 eV as a check), linearly or with the composition-dependent bowing of Singh, Gomez-Iglesias and
   Schulz, arXiv:2505.19730; kz A kz ordered as -d/dz A d/dz.
usage: GAN2DHG_SRC=/path/to/prb/code/src python3 scripts/run_hole_spin_orbit.py -> results/hole_spin_orbit.json
(about 5 min; without GAN2DHG_SRC the bulk check against the PRB code is skipped)"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
HB2 = 0.0380998212    # hbar^2 / 2 m0 in eV nm^2
P = dict(A1=-5.947, A2=-0.528, A3=5.414, A4=-2.512, A5=-2.510, A6=-3.202, D1=0.010, DSO=0.017)
KF = 0.868

# angular momentum (l = 1) in the Cartesian basis: (L_k)_ij = -i eps_kij ; Pauli matrices
EPS = np.zeros((3, 3, 3))
for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPS[a, b, c], EPS[a, c, b] = 1.0, -1.0
L = [-1j * EPS[k] for k in range(3)]
S = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]


def h_k0(p):
    d2 = d3 = p["DSO"] / 3.0
    return (p["D1"] * np.kron(L[2] @ L[2], np.eye(2)) + d2 * np.kron(L[2], S[2])
            + d3 * (np.kron(L[0], S[0]) + np.kron(L[1], S[1])))


def kinetic_blocks(p, A7):
    """Coefficient matrices (3x3 orbital) of kx^2, ky^2, kz^2, kxky, kxkz, kykz, kx, ky in eV (k in 1/nm)."""
    A1, A2, A3, A4, A5, A6 = (p["A%d" % i] for i in range(1, 7))
    L1, M1, M2 = A2 + A4 + A5, A2 + A4 - A5, A1 + A3
    c = {k: np.zeros((3, 3), complex) for k in ("xx", "yy", "zz", "xy", "xz", "yz", "x", "y")}
    c["xx"][0, 0], c["yy"][0, 0], c["zz"][0, 0] = L1, M1, M2
    c["xx"][1, 1], c["yy"][1, 1], c["zz"][1, 1] = M1, L1, M2
    c["xx"][2, 2], c["yy"][2, 2], c["zz"][2, 2] = A2, A2, A1
    c["xy"][0, 1] = c["xy"][1, 0] = 2 * A5
    c["xz"][0, 2] = c["xz"][2, 0] = np.sqrt(2) * A6
    c["yz"][1, 2] = c["yz"][2, 1] = np.sqrt(2) * A6
    for k in ("xx", "yy", "zz", "xy", "xz", "yz"):
        c[k] = c[k] * HB2
    a7 = 0.1 * A7                     # eV A -> eV nm
    # (x,z): -N3 p_x = -i sqrt2 A7 k_x ; (z,x): +i sqrt2 A7 k_x ; same for y
    c["x"][0, 2], c["x"][2, 0] = -1j * np.sqrt(2) * a7, 1j * np.sqrt(2) * a7
    c["y"][1, 2], c["y"][2, 1] = -1j * np.sqrt(2) * a7, 1j * np.sqrt(2) * a7
    return c


def bulk_h(kx, ky, kz, p=P, A7=0.0):
    c = kinetic_blocks(p, A7)
    orb = (c["xx"] * kx * kx + c["yy"] * ky * ky + c["zz"] * kz * kz + c["xy"] * kx * ky
           + c["xz"] * kx * kz + c["yz"] * ky * kz + c["x"] * kx + c["y"] * ky)
    return np.kron(orb, np.eye(2)) + h_k0(p)


def well_h(kx, ky, z, Ev, p=P, A7=0.0):
    """Hole-energy operator on the grid: -(H_kp + E_v(z)), kz -> -i d/dz (central), kz^2 -> -d2/dz2."""
    N, dz = len(z), z[1] - z[0]
    D2 = (2 * np.eye(N) - np.eye(N, k=1) - np.eye(N, k=-1)) / dz ** 2
    D1 = -1j * (np.eye(N, k=1) - np.eye(N, k=-1)) / (2 * dz)
    c = kinetic_blocks(p, A7)
    I = np.eye(N)
    orb_const = c["xx"] * kx * kx + c["yy"] * ky * ky + c["xy"] * kx * ky + c["x"] * kx + c["y"] * ky
    M = (np.kron(np.kron(orb_const, np.eye(2)) + h_k0(p), I) + np.kron(np.kron(c["zz"], np.eye(2)), D2)
         + np.kron(np.kron(c["xz"] * kx + c["yz"] * ky, np.eye(2)), D1))
    M = 0.5 * (M + M.conj().T)
    return -M - np.kron(np.eye(6), np.diag(Ev))


def top_split(kx, ky, z, Ev, A7, n=4):
    w = np.linalg.eigvalsh(well_h(kx, ky, z, Ev, A7=A7))[:n]
    return float(w[1] - w[0]), w


# AlN column of Rinke et al. Table V (A7 = 0.026 eV A), crystal field -0.230 eV (experiment quoted in their
# Table III); spin-orbit 0.019 eV (Goldberg 2001, as listed in the Ioffe NSM database), 0.036 eV as a check.
BOW = {"A1": (-5.48, 3.46), "A2": (-1.07, 6.35), "A3": (5.46, 5.00), "A4": (-0.29, -0.89),
       "A5": (-2.40, 0.33), "A6": (-3.84, 0.88), "D1": (-0.19, -0.22)}
ALN = dict(A1=-3.991, A2=-0.311, A3=3.671, A4=-1.147, A5=-1.329, A6=-1.952, D1=-0.230, DSO=0.019)


def well_h_het(kx, ky, z, Ev, x_bar, A7_gan, A7_aln, dso_aln=0.019, bow=False):
    """As well_h, but the barrier (z < 0) is Al_x Ga_(1-x) N with linearly interpolated parameters.
    kz A kz -> -d/dz A d/dz (A on half points), A6 kx kz -> kx (A6 kz + kz A6)/2, other terms local."""
    N, dz = len(z), z[1] - z[0]
    aln = dict(ALN, DSO=dso_aln)
    bar = {k: (1 - x_bar) * P[k] + x_bar * aln[k] for k in P}
    if bow:                                  # bowing b(x) = a / (1 + b x^2) of Singh et al., arXiv:2505.19730
        for k, (ab, bb) in BOW.items():
            bar[k] -= ab / (1 + bb * x_bar ** 2) * x_bar * (1 - x_bar)
    par = {k: np.where(z < 0, bar[k], P[k]) for k in P}
    a7 = np.where(z < 0, (1 - x_bar) * A7_gan + x_bar * A7_aln, A7_gan)
    zh = 0.5 * (z[1:] + z[:-1])
    M = np.zeros((6 * N, 6 * N), complex)

    def put(orb, op):                      # orb: 3x3 orbital matrix, op: NxN spatial operator
        M[:] += np.kron(np.kron(orb, np.eye(2)), op)

    def kzAkz(Ah):                         # -d/dz A d/dz with A at half points
        op = np.zeros((N, N))
        for i in range(N - 1):
            op[i, i] += Ah[i] / dz ** 2
            op[i + 1, i + 1] += Ah[i] / dz ** 2
            op[i, i + 1] -= Ah[i] / dz ** 2
            op[i + 1, i] -= Ah[i] / dz ** 2
        op[0, 0] += Ah[0] / dz ** 2        # hard walls, as in well_h
        op[-1, -1] += Ah[-1] / dz ** 2
        return op

    D1 = -1j * (np.eye(N, k=1) - np.eye(N, k=-1)) / (2 * dz)
    def E(i, j):
        return np.eye(3)[:, [i]] @ np.eye(3)[[j], :]
    A = {k: par[k] for k in ("A1", "A2", "A3", "A4", "A5", "A6")}
    Ah = {k: np.where(zh < 0, bar[k], P[k]) for k in ("A1", "A2", "A3", "A4", "A5", "A6")}
    # kz^2 terms: (x,x),(y,y): A1+A3 ; (z,z): A1
    put(E(0, 0) + E(1, 1), HB2 * kzAkz(Ah["A1"] + Ah["A3"]))
    put(E(2, 2), HB2 * kzAkz(Ah["A1"]))
    # in-plane terms (local)
    L1, M1 = A["A2"] + A["A4"] + A["A5"], A["A2"] + A["A4"] - A["A5"]
    put(E(0, 0), HB2 * np.diag(L1 * kx * kx + M1 * ky * ky))
    put(E(1, 1), HB2 * np.diag(M1 * kx * kx + L1 * ky * ky))
    put(E(2, 2), HB2 * np.diag(A["A2"] * (kx * kx + ky * ky)))
    put(E(0, 1) + E(1, 0), HB2 * np.diag(2 * A["A5"] * kx * ky))
    # A6 kx kz, symmetrized
    S6 = 0.5 * (np.diag(A["A6"]) @ D1 + D1 @ np.diag(A["A6"]))
    put(E(0, 2) + E(2, 0), HB2 * np.sqrt(2) * kx * S6)
    put(E(1, 2) + E(2, 1), HB2 * np.sqrt(2) * ky * S6)
    # A7 (local)
    a = 0.1 * np.sqrt(2) * a7
    put(-1j * E(0, 2) + 1j * E(2, 0), np.diag(a * kx))
    put(-1j * E(1, 2) + 1j * E(2, 1), np.diag(a * ky))
    # crystal field and spin-orbit (local)
    for i in range(N):
        M[i::N, i::N] += h_k0({"D1": par["D1"][i], "DSO": par["DSO"][i]})
    M = 0.5 * (M + M.conj().T)
    return -M - np.kron(np.eye(6), np.diag(Ev))


def top_split_het(kx, ky, z, Ev, x_bar, A7_gan, A7_aln, dso_aln=0.019, bow=False, n=4):
    w = np.linalg.eigvalsh(well_h_het(kx, ky, z, Ev, x_bar, A7_gan, A7_aln, dso_aln, bow))[:n]
    return float(w[1] - w[0]), w


def r4(v):
    return float("%.4g" % v)


def main():
    out = {}
    # 1. bulk check against the companion PRB code
    try:
        from gan2dhg import kp6
        rng = np.random.default_rng(3)
        dev = 0.0
        for _ in range(200):
            k = rng.uniform(-1.5, 1.5, 3)
            a = np.sort(np.linalg.eigvalsh(bulk_h(*k)))
            b = np.sort(np.linalg.eigvalsh(kp6.hamiltonian(*k)))
            dev = max(dev, float(np.max(np.abs(a - b))))
        out["bulk_check_vs_prb_code_max_dev_eV"] = dev
    except ImportError:
        out["bulk_check_vs_prb_code_max_dev_eV"] = None
    # 2. bulk splittings with A7 along kx (kz = 0)
    bulk = {}
    for A7 in (0.046, 0.19):
        ks = np.array([0.05, 0.1, 0.2, 0.4])
        rows = []
        for k in ks:
            e = np.sort(np.linalg.eigvalsh(bulk_h(k, 0.0, 0.0, A7=A7)))[::-1]     # electron energies, top first
            rows.append([r4((e[0] - e[1]) * 1e3), r4((e[2] - e[3]) * 1e3), r4((e[4] - e[5]) * 1e3)])
        rows = np.array(rows)
        hh_exp = float(np.polyfit(np.log(ks[:3]), np.log(np.maximum(rows[:3, 0], 1e-12)), 1)[0])
        bulk["A7=%g eV A" % A7] = {"k_nm": ks.tolist(), "splittings_meV_bands_top_to_bottom": rows.tolist(),
                                   "heavy_hole_power_of_k": r4(hh_exp),
                                   "second_band_alpha_meV_nm_at_k0.05": r4(rows[0, 1] / (2 * 0.05)),
                                   "third_band_alpha_meV_nm_at_k0.05": r4(rows[0, 2] / (2 * 0.05))}
    out["bulk_with_A7"] = bulk
    # 3. sample E
    d = json.load(open(os.path.join(R, "band_profile_E.json")))
    z0, Ev0 = np.array(d["z_nm"]), np.array(d["Ev_eV"])

    def grid(lo, hi, dz):
        z = np.arange(lo, hi + 1e-9, dz)
        return z, np.interp(z, z0, Ev0)

    z, Ev = grid(-8.0, 12.0, 0.1)
    rows = {}
    for A7 in (0.0, 0.046, -0.046, 0.19, -0.19):
        per = {}
        for phi in (0.0, np.pi / 12, np.pi / 6):
            s, w = top_split(KF * np.cos(phi), KF * np.sin(phi), z, Ev, A7)
            per["%.0f deg" % np.degrees(phi)] = r4(s * 1e3)
        s_mean = np.mean(list(per.values()))
        rows["A7=%+g eV A" % A7] = {"split_meV": per, "alpha_eff_meV_nm": r4(s_mean / (2 * KF))}
    out["sample_E_top_subband_at_kF"] = rows
    chk = {}
    for lab, (lo, hi, dz) in {"dz 0.05": (-8, 12, 0.05), "window -12..12": (-12, 12, 0.1),
                              "window -8..6": (-8, 6, 0.1)}.items():
        zz, ee = grid(lo, hi, dz)
        chk[lab] = {"A7=0": r4(top_split(KF, 0, zz, ee, 0.0)[0] * 1e3),
                    "A7=+0.046": r4(top_split(KF, 0, zz, ee, 0.046)[0] * 1e3),
                    "A7=-0.046": r4(top_split(KF, 0, zz, ee, -0.046)[0] * 1e3)}
    out["grid_and_window_checks_meV"] = chk
    ks = [0.2, 0.4, 0.6, KF, 1.0]
    out["split_vs_k_meV"] = {"k_nm": ks, **{"A7=%+g" % a: [r4(top_split(k, 0, z, Ev, a)[0] * 1e3) for k in ks]
                                           for a in (0.0, 0.046, -0.046)}}
    # 4. the barrier as Al0.25Ga0.75N (parameters interpolated), not GaN
    het = {"check_x0_equals_uniform_meV": r4(top_split_het(KF, 0, z, Ev, 0.0, 0.0, 0.0)[0] * 1e3)}
    for A7s in (0.0, 1.0, -1.0):
        lab = {0.0: "no A7", 1.0: "A7 Rinke, +", -1.0: "A7 Rinke, -"}[A7s]
        het[lab] = r4(top_split_het(KF, 0, z, Ev, 0.25, 0.046 * A7s, 0.026 * A7s)[0] * 1e3)
    het["no A7, barrier spin-orbit 0.036 eV"] = r4(top_split_het(KF, 0, z, Ev, 0.25, 0.0, 0.0, 0.036)[0] * 1e3)
    for A7s, lab in ((0.0, "no A7"), (1.0, "A7 Rinke, +"), (-1.0, "A7 Rinke, -")):
        het[lab + ", barrier with bowing"] = r4(top_split_het(KF, 0, z, Ev, 0.25, 0.046 * A7s, 0.026 * A7s,
                                                               bow=True)[0] * 1e3)
    het["no A7, dz 0.05"] = r4(top_split_het(KF, 0, *grid(-8, 12, 0.05), 0.25, 0.0, 0.0)[0] * 1e3)
    out["sample_E_AlGaN_barrier_split_meV"] = het
    json.dump(out, open(os.path.join(R, "hole_spin_orbit.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    # the bulk check needs the gan2dhg package of the companion PRB code (doi:10.5281/zenodo.21791358);
    # point GAN2DHG_SRC at its src directory, or the check is skipped
    if os.environ.get("GAN2DHG_SRC"):
        sys.path.insert(0, os.environ["GAN2DHG_SRC"])
    main()
