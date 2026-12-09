"""Is the v_R asymmetry of the action-space structure at the 4:1 resonance (and at CR, OLR) the same in Gaia DR4 and in the adopted model?
(user, 2026-12-09: "4:1 resonances matches a structure but again that structure has vR asymmetry opposite between the prediction and
measurement, right?")

Data: the radius-weighted DR4 sample (kawata2021_action_space_resonances_gaia_dr4.py), parallax/error > 10, |phi - phi_sun| < 25 deg (the
azimuth range of the model samples), actions in the adopted model's azimuthally averaged potential. Model: the adopted model's slowing-bar
test particles (solar_neighbourhood_resonances_test_particles.py, hunter24_vcfit), cold Chiba et al. disc, 4 < R < 12 kpc, |z| < 1 kpc,
stacked snapshots; actions in the same potential. Both weighted to the same total weight per 0.125 kpc radial bin. Statistic: the
inward fraction f_in = sum w [v_R < 0] / sum w, (a) inside each resonance's separatrix band (action_space_separatrix_bands_adopted_model.py)
at J_R / L_z,0 < 0.06, and (b) as a profile against Delta = (L_z - L_z,res(J_R)) / L_z,0 at fixed J_R. f_in > 0.5: inward excess.
Usage: python resonance_band_vR_sign_data_vs_adopted_model.py -> results/resonance_band_vR_sign_data_vs_adopted_model.json,
       figures/resonance_band_inward_fraction_gaia_dr4_vs_adopted_model.png
"""
import json

import numpy as np
import agama

import kawata2021_action_space_resonances_gaia_dr4 as K
import solar_neighbourhood_resonances_test_particles as tp
from common import RESULTS_DIR, set_style, savefig, INK

agama.setUnits(mass=1, length=1, velocity=1)
KEY = "hunter24_vcfit"
RES = [("CR", 0, 2), ("4:1R", 1, 4), ("OLR", 1, 2)]
DEL = np.arange(-0.15, 0.1501, 0.01)


def rweights(R):
    ib = np.clip(np.digitize(R, K.R_EDGES) - 1, 0, len(K.R_EDGES) - 2)
    n = np.bincount(ib, minlength=len(K.R_EDGES) - 1).astype(float)
    return 1.0 / np.maximum(n[ib], 1)


def stats(Lz, Jr, vR, w, SB, L0):
    out, prof = {}, {}
    for nm, l, m in RES:
        rows = SB[nm]
        rows = rows[np.isfinite(rows[:, 4])]
        jr_r, lz_r, dj = rows[:, 0] / L0, rows[:, 1] / L0, rows[:, 4] / L0
        sel = Jr < 0.06
        lres = np.interp(Jr, jr_r, lz_r)
        half = np.interp(Jr, jr_r, m * dj)
        d = Lz - lres
        inb = sel & (np.abs(d) < half)
        out[nm] = dict(f_in_band=float(np.sum(w[inb] * (vR[inb] < 0)) / np.sum(w[inb])), n_band=int(inb.sum()))
        pr = []
        for x in DEL:
            mm = sel & (np.abs(d - x) < 0.005)
            pr.append(np.sum(w[mm] * (vR[mm] < 0)) / np.sum(w[mm]) if mm.sum() > 200 else np.nan)
        prof[nm] = np.array(pr)
    return out, prof


def main():
    SB = np.load(RESULTS_DIR / "action_space_separatrix_bands_adopted_model.npz")
    axi = tp.axi_potential(KEY)
    vc0 = float(np.sqrt(-tp.R0 * axi.force([tp.R0, 0, 0])[0]))
    L0 = tp.R0 * vc0
    z = np.load(K.OUT / "sample.npz")
    xv = z["xv"].astype(float)
    R = np.hypot(xv[:, 0], xv[:, 1])
    dphi = np.degrees(np.angle(np.exp(1j * (np.arctan2(xv[:, 1], xv[:, 0]) - np.pi))))
    m = (z["poe"] > 10) & (np.abs(dphi) < 25)
    vR = (xv[:, 0] * xv[:, 3] + xv[:, 1] * xv[:, 4]) / R
    Lz_d, Jr_d = z[f"Lz_{KEY}"][m] / L0, z[f"Jr_{KEY}"][m] / L0
    sd, pd_ = stats(Lz_d, Jr_d, vR[m], rweights(R[m]), SB, L0)
    sim = np.load(tp.OUT / f"{KEY}_slowing.npz")
    rw = sim["rows"]
    ms = (sim["pop"] == 0) & (rw[:, 0] > 4) & (rw[:, 0] < 12) & (np.abs(rw[:, 2]) < 1)
    Rm, ph, zm, vRm, vpm, vzm = [rw[ms, i].astype(float) for i in range(6)]
    ph = np.radians(ph)
    xvm = np.column_stack([Rm * np.cos(ph), Rm * np.sin(ph), zm, vRm * np.cos(ph) - vpm * np.sin(ph), vRm * np.sin(ph) + vpm * np.cos(ph), vzm])
    act = agama.ActionFinder(axi)(xvm, actions=True)
    sm, pm = stats(act[:, 2] / L0, act[:, 0] / L0, vRm, rweights(Rm), SB, L0)
    for nm, _, _ in RES:                       # shape agreement after removing each curve's mean level over the profile
        ok = np.isfinite(pd_[nm]) & np.isfinite(pm[nm])
        a_, b_ = pd_[nm][ok] - np.mean(pd_[nm][ok]), pm[nm][ok] - np.mean(pm[nm][ok])
        sd[nm]["profile_mean"], sm[nm]["profile_mean"] = float(np.mean(pd_[nm][ok])), float(np.mean(pm[nm][ok]))
        sd[nm]["shape_correlation_with_model"] = float(np.corrcoef(a_, b_)[0, 1])
        print(f"{nm}: profile mean inward fraction over |Delta| < 0.15: DR4 {sd[nm]['profile_mean']:.3f}, model {sm[nm]['profile_mean']:.3f}; "
              f"correlation of the mean-subtracted profiles {sd[nm]['shape_correlation_with_model']:+.2f}", flush=True)
    res = dict(data=sd, model=sm, n_data=int(m.sum()), n_model=int(ms.sum()), Lz0=L0, Delta=DEL.tolist(),
               profiles_data={k: v.tolist() for k, v in pd_.items()}, profiles_model={k: v.tolist() for k, v in pm.items()})
    json.dump(res, open(RESULTS_DIR / "resonance_band_vR_sign_data_vs_adopted_model.json", "w"), indent=1)
    for nm, _, _ in RES:
        print(f"{nm}: inward fraction inside the separatrix band (J_R/L_z0 < 0.06): DR4 {sd[nm]['f_in_band']:.3f} ({sd[nm]['n_band']:,} stars) | "
              f"adopted model {sm[nm]['f_in_band']:.3f} ({sm[nm]['n_band']:,} samples)", flush=True)
    import matplotlib.pyplot as plt
    set_style()
    cols = dict((n_, c_) for n_, _, c_ in K.RES)
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.0), layout="constrained", sharey=True)
    for a, (nm, l, mm_) in zip(ax, RES):
        a.plot(DEL, pd_[nm], "-", color=INK, lw=2.2, label="Gaia DR4")
        a.plot(DEL, pm[nm], "--", color=cols[nm], lw=2.2, label="adopted model (test particles)")
        a.axhline(0.5, color="0.5", lw=0.8)
        a.axvline(0, color="0.5", lw=0.8)
        rows = SB[nm][np.isfinite(SB[nm][:, 4])]
        hw = np.median(mm_ * rows[rows[:, 0] / L0 < 0.06, 4] / L0)
        a.axvspan(-hw, hw, color=cols[nm], alpha=0.12, lw=0)
        a.set(xlabel=r"$(L_z - L_{z,\mathrm{res}}(J_R)) / L_{z,0}$", title=f"{nm}: band inward fraction DR4 {sd[nm]['f_in_band']:.2f}, model {sm[nm]['f_in_band']:.2f}")
        a.legend(fontsize=10, loc="upper left")
    ax[0].set_ylabel(r"inward fraction $\sum w\,[v_R<0] / \sum w$")
    fig.suptitle(r"$v_R$ sign across the resonances in action space ($J_R/L_{z,0}$ < 0.06, $|\phi-\phi_\odot|$ < 25°); shaded: separatrix half-width "
                 "(steady bar)", fontsize=13)
    savefig(fig, "resonance_band_inward_fraction_gaia_dr4_vs_adopted_model")


if __name__ == "__main__":
    main()
