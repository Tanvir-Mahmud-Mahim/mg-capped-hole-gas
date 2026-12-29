"""Build p-GaN / (UID GaN) / AlGaN / GaN stacks for the extended solver.

Layers are listed bottom-up (the solver's z runs from the buffer to the
surface). Hole masses: m_z = 1.88 m0 is the c-axis mass of the two upper
valence bands, -1/(A1 + A3), with the A parameters of Chang et al.
(Nat. Electron. 9, 346 (2026), Extended Data Table 1); the in-plane density of
states of the confined gas uses 1.9 m0, the heavy-hole mass measured by
Shubnikov-de Haas oscillations in the same work. Classical holes in bulk p-GaN
use a density-of-states mass mh3d (1.6 m0 by default, the value used by
Shao et al.). Mg is an acceptor 0.17 eV above the valence band with
degeneracy 4 (activation energies of 168-170 meV in Shao et al., Wu et al.
and Zhang et al.).
"""

from . import materials as M
from .stack import Layer, Structure

ME = 0.20
MH_Z, MH_DOS = 1.88, 1.9


def layer(name, t, x, consts="BFV", Na=0.0, Nd=0.0, Ea=0.17, mh3d=1.6, a_sub=None):
    m = M.alloy(x, consts, a_sub=a_sub)
    return Layer(name, t, m["eps_r"], m["Ec"], m["Ev"], ME, MH_Z, m["P"], Nd=Nd, Na=Na,
                 Ea=(Ea if Na > 0 else None), mh_dos=MH_DOS, mh3d=mh3d)


def stack(x_bar, t_bar, t_p, Na_p, t_uid=0.0, Na_bar=0.0, Ea_bar=None, Nd_comp_frac=0.07,
          t_pp=0.0, Na_pp=0.0, t_buf=300.0, Nd_buf=0.0, phi_B=2.2, T=300.0, consts="BFV",
          dz=0.1, mh3d=1.6, win_below=25.0, win_above=15.0, x_interlayer=None, t_interlayer=0.0,
          interlayer_below=False, t_pint=0.0, Na_pint=0.0, Na_interlayer=0.0, Nd_cap=None, x_pp=0.0):
    """x_bar, t_bar: barrier Al fraction and thickness (nm); t_p, Na_p: p-GaN thickness
    and Mg (cm^-3); t_uid: undoped GaN spacer between barrier and p-GaN; Na_bar: Mg in
    the barrier (cm^-3, uniform); Nd_comp_frac: compensating donors in p-GaN as a
    fraction of Mg; t_pp, Na_pp, x_pp: optional p++ contact layer (or an undoped AlGaN top layer); phi_B: E_c - E_F at the
    surface (eV). Optional AlN-like interlayer (x_interlayer) above the barrier, or below
    it (next to the GaN channel) with interlayer_below=True. Optional lower-doped bottom part
    of the cap (t_pint nm with Mg Na_pint, as in SIMS profiles), taken out of t_p. Na_interlayer:
    Mg in the interlayer (cm^-3, default none), with the Mg depth of AlN-rich material. Nd_cap: the same donor density (cm^-3)
    everywhere in the cap, in place of the fraction Nd_comp_frac of the local Mg."""
    donors = lambda Na: Nd_comp_frac * Na if Nd_cap is None else Nd_cap  # noqa: E731
    if Ea_bar is None:
        Ea_bar = 0.17 + x_bar * (0.51 - 0.17)       # linear between GaN and AlN Mg depths
    L = [layer("buffer", t_buf, 0.0, consts, Nd=Nd_buf)]
    il = x_interlayer is not None and t_interlayer > 0
    ea_il = 0.17 + (x_interlayer or 0.0) * (0.51 - 0.17)
    if il and interlayer_below:
        L.append(layer("interlayer", t_interlayer, x_interlayer, consts, Na=Na_interlayer, Ea=ea_il, mh3d=mh3d))
    L.append(layer("barrier", t_bar, x_bar, consts, Na=Na_bar, Ea=Ea_bar, mh3d=mh3d))
    if il and not interlayer_below:
        L.append(layer("interlayer", t_interlayer, x_interlayer, consts, Na=Na_interlayer, Ea=ea_il, mh3d=mh3d))
    if t_uid > 0:
        L.append(layer("uid", t_uid, 0.0, consts, mh3d=mh3d))
    if t_pint > 0:
        L.append(layer("p-GaN low", t_pint, 0.0, consts, Na=Na_pint, Nd=donors(Na_pint), mh3d=mh3d))
    L.append(layer("p-GaN", t_p - t_pint, 0.0, consts, Na=Na_p, Nd=donors(Na_p), mh3d=mh3d))
    if t_pp > 0:
        L.append(layer("p++GaN", t_pp, x_pp, consts, Na=Na_pp, Nd=donors(Na_pp), mh3d=mh3d))
    z_bot = t_buf
    z_top = t_buf + t_bar + (t_interlayer if x_interlayer is not None else 0.0)
    win = (z_bot - win_below, z_top + t_uid + win_above)
    s = Structure(L, phi_B=phi_B, dz=dz, T=T, quantum_window=win, n_states=30,
                  classical_outside=True, holes=True)
    s.z_bot, s.z_top = z_bot, z_top
    if il:                       # AlGaN/AlN boundary inside [z_bot, z_top]
        s.z_il = z_bot + (t_interlayer if interlayer_below else t_bar)
    return s


def sheets(s, r):
    """Split carriers: 2DEG (electrons in the window), 2DHG (quantum holes in the
    window), bulk holes (classical, outside), ionized Mg in barrier and cap (cm^-2)."""
    import numpy as np
    dz = s.dz * 1e-9 * 1e-4
    z = r["z"]
    bar = (z > s.z_bot) & (z < s.z_top)
    cap = z > s.z_top
    return {"n2DEG": float(r["n_quantum"].sum() * dz),
            "p2DHG": float(r["p_quantum"].sum() * dz),
            "p_bulk": float(r["p_classical"].sum() * dz),
            "NaBar_ion": float(r["Na_ionized"][bar].sum() * dz),
            "NaCap_ion": float(r["Na_ionized"][cap].sum() * dz)}


def gan_on_aln(t_gan=13.0, t_aln=200.0, phi_B=2.2, T=300.0, consts="BFV", dz=0.1,
               t_mg=0.0, Na_mg=0.0):
    """Undoped (optionally Mg-capped) GaN on relaxed AlN (Chaudhuri et al. 2019)."""
    a_aln = M.A_LAT["AlN"]
    L = [layer("AlN", t_aln, 1.0, consts, a_sub=a_aln),
         layer("GaN", t_gan - t_mg, 0.0, consts, a_sub=a_aln)]
    if t_mg > 0:
        L.append(layer("GaN:Mg", t_mg, 0.0, consts, Na=Na_mg, Nd=0.07 * Na_mg, a_sub=a_aln))
    s = Structure(L, phi_B=phi_B, dz=dz, T=T, quantum_window=(t_aln - 10.0, t_aln + t_gan),
                  n_states=30, classical_outside=True, holes=True)
    s.z_bot, s.z_top = t_aln, t_aln
    return s


def field_lowered_levels(s, alpha=0.3, floor=0.02):
    """Hook for Structure.solve: the Mg depth in the barrier follows the local field,
    E_A(z) = max(E_A0 - sqrt(e F / (pi eps)), floor) (Poole-Frenkel lowering), with the field
    F = |d phi / dz| taken from the electrostatic potential before each outer iteration and
    each depth moved a fraction alpha of the way to its target (damping). Returns the hook."""
    import numpy as np
    bar = (s.z > s.z_bot) & (s.z < s.z_top) & s.inc_acc & (s.Na > 0)
    ea0 = s.Ea[bar].copy()
    eps = s.eps[bar]                                   # absolute permittivity (F/m)
    e = 1.602176634e-19
    s.Ea[bar] = floor                                  # start from full ionization
    s.pf_history = []

    def hook(structure, phi):
        F = np.abs(np.gradient(phi, structure.z * 1e-9))[bar]
        target = np.clip(ea0 - np.sqrt(e * F / (np.pi * eps)), floor, None)
        new = structure.Ea[bar] + alpha * (target - structure.Ea[bar])
        dmax = float(np.max(np.abs(new - structure.Ea[bar])))
        structure.Ea[bar] = new
        structure.pf_history.append(dmax)
        return dmax

    hook.mask = bar
    return hook
