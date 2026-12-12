"""Why does the bar's deceleration rate eta change the Sirius/Horn asymmetry of the bar + slow-spiral forward runs? Resonance attribution.

Asked by the user (2026-12-12): "rerun the spiral arm experiment to see what spiral arms can reproduce it at deceleration rate of 0.0015. But
you need to prove to me why the bar deceleration rate affect that structure produced by the ILR of spiral arm". (That Sirius/Horn comes
from the spiral's ILR was a HYPOTHESIS, untested, in the 2026-12-10 spiral-search entry.)

Test: MATCHED forward runs (bar alone at eta 0 / 0.0005 / 0.0015 / 0.003, and bar + #69 at 0.003 / 0.0015) (same set-up within each eta: bar age t_f 7.072, Omega_b today 32.914; the spiral grows over one spiral
rotation, ~0.6 Gyr, before t_f): bar alone and bar + #69, at eta 0.003 (Omega_i 60) and 0.0015 (Omega_i 42.51).
Stars: cold disc (pop 0), TRUE positions (unscattered, unweighted -- a mechanism test, not a data comparison) in the Dillamore volume
|R - R0| < 1 kpc, |phi - phi_sun| < 15 deg, |z| < 2 kpc; region boxes in L_z/R0 with 10 < |v_R| < 100 km/s.
For each star: Omega_R, Omega_phi in TODAY's axisymmetrised potential (AGAMA ActionFinder); frequency ratios
  bar:    r_b = (Omega_b - Omega_phi) / Omega_R       CR 0, 4:1 OLR 1/4, OLR 1/2, 1:1 1
  spiral: r_s = (Omega_phi - Omega_s) / Omega_R       CR 0, 4:1 ILR 1/4, ILR 1/2
Dipole = [outward - inward] of stars within 0.1 above minus within 0.1 below the bar resonance in the box (4:1 OLR for
the Sirius box, OLR above it), / N_box. Signed excess per ratio bin E(r) = [n(v_R > 0) - n(v_R < 0)] / N_box; summed over r it is the box's asymmetry A_box (outward positive).
Run: python test_sirius_eta_dependence_resonance_attribution.py
Out: results/sirius_eta_dependence_resonance_attribution.json, figures/sirius_region_vR_asymmetry_by_bar_and_spiral_resonance_ratio_eta_0p003_vs_0p0015.png
"""
import json

import agama
import matplotlib.pyplot as plt
import numpy as np

import solar_neighbourhood_resonances_test_particles as tp
from common import ACCENT, BLUE_RAMP, INK, RESULTS_DIR, savefig, set_style

KEY = "hunter24_vcfit"
OM_B, OM_S = 32.914, 10.126
RUNS = {"bar, constant": "hunter24_vcfit_constant_grid_omega32.914.npz",
        "bar, η 0.0005": "hunter24_vcfit_slowing_eta0.0005_grid_omega32.914.npz",
        "bar, η 0.003": "hunter24_vcfit_slowing.npz",
        "bar + #69, η 0.003": "hunter24_vcfit_slowing_spiral69_m2.npz",
        "bar, η 0.0015": "hunter24_vcfit_slowing_eta0.0015_grid_omega32.914.npz",
        "bar + #69, η 0.0015": "hunter24_vcfit_slowing_eta0.0015_grid_omega32.914_spiral69_m2.npz"}
BOXES = {"Sirius/Horn 240-285": (240, 285), "above 285-310": (285, 310), "Hercules 150-190": (150, 190)}
RB = np.arange(-0.30, 1.001, 0.025)


def main():
    agama.setUnits(mass=1, length=1, velocity=1)
    af = agama.ActionFinder(tp.axi_potential(KEY))
    out = {}
    for lab, fn in RUNS.items():
        z = np.load(tp.OUT / fn)
        rw, pop = z["rows"], z["pop"]
        assert abs(float(z["fit_Omega"]) - OM_B) < 1e-3, (fn, float(z["fit_Omega"]))
        m = (pop == 0) & (np.abs(rw[:, 0] - tp.R0) < 1) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
        w = rw[m]
        L = w[:, 0] * w[:, 4] / tp.R0
        vR = w[:, 3]
        const = "constant" in fn                                         # constant-bar files store the module's default eta (0.003): wrong
        out[lab] = dict(file=fn, eta=0.0 if const else float(z["eta"]), omega_i=OM_B if const else float(z["omega_i"]), n_volume=int(m.sum()),
                        boxes={})
        for bn, (lo, hi) in BOXES.items():
            s = (L >= lo) & (L < hi) & (np.abs(vR) > 10) & (np.abs(vR) < 100)
            ws = w[s].astype(float)
            ph = np.radians(ws[:, 1])
            xv = np.column_stack([ws[:, 0] * np.cos(ph), ws[:, 0] * np.sin(ph), ws[:, 2],
                                  ws[:, 3] * np.cos(ph) - ws[:, 4] * np.sin(ph), ws[:, 3] * np.sin(ph) + ws[:, 4] * np.cos(ph), ws[:, 5]])
            fr = np.asarray(af(xv, actions=False, angles=False, frequencies=True))
            OR, Ophi = fr[:, 0], np.abs(fr[:, 2])                       # AGAMA frequencies (Omega_R, Omega_z, Omega_phi)
            rb, rs = (OM_B - Ophi) / OR, (Ophi - OM_S) / OR
            sgn = np.sign(ws[:, 3])
            N = len(ws)
            Eb = np.histogram(rb, RB, weights=sgn)[0] / N
            Es = np.histogram(rs, RB, weights=sgn)[0] / N
            res = 0.25 if bn.startswith("Sirius") else 0.5           # the bar resonance inside the box: 4:1 OLR (Sirius), OLR (above)
            up = (rb >= res) & (rb < res + 0.1)
            lo_ = (rb >= res - 0.1) & (rb < res)
            dip = float((sgn[up].sum() - sgn[lo_].sum()) / N)               # outward excess above minus below the resonance
            out[lab]["boxes"][bn] = dict(N=N, A_box=float(sgn.sum() / N), E_rb=Eb.tolist(), E_rs=Es.tolist(), bar_resonance=res,
                                         dipole=dip, rb_median=float(np.nanmedian(rb)), rs_median=float(np.nanmedian(rs)))
        dOm = -out[lab]["eta"] * OM_B ** 2 * 1.0227                         # dOmega_b/dt today [km/s/kpc per Gyr]
        out[lab]["dOmega_dt_today_per_Gyr"] = dOm
        print(f"{lab:22s} eta {out[lab]['eta']:<6g} Omega_i {out[lab]['omega_i']:5.2f} dOm/dt {dOm:+5.2f}/Gyr | " + " | ".join(
            f"{bn}: N {b['N']:6d}, A {b['A_box']:+.3f}, dipole {b['dipole']:+.3f}" for bn, b in out[lab]["boxes"].items() if bn != "Hercules 150-190"),
            flush=True)
    json.dump(dict(r_bins=RB.tolist(), runs=out), open(RESULTS_DIR / "sirius_eta_dependence_resonance_attribution.json", "w"), indent=1)

    set_style()
    rc = 0.5 * (RB[1:] + RB[:-1])
    fig, ax = plt.subplots(2, 2, figsize=(15, 9.5), layout="constrained")
    sty = {"bar, constant": dict(color="0.55", ls="-"), "bar, η 0.0005": dict(color=BLUE_RAMP[1], ls="-"),
           "bar, η 0.003": dict(color=BLUE_RAMP[6], ls="-"), "bar, η 0.0015": dict(color=BLUE_RAMP[3], ls="-"),
           "bar + #69, η 0.003": dict(color=ACCENT, ls="-"), "bar + #69, η 0.0015": dict(color="#f39a6e", ls="--")}
    for j, (key, xl, res) in enumerate((("E_rb", r"bar ratio $r_b = (\Omega_b - \Omega_\phi)/\Omega_R$", ((0, "CR"), (0.25, "4:1 OLR"), (0.5, "OLR"), (1.0, "1:1"))),
                                         ("E_rs", r"spiral ratio $r_s = (\Omega_\phi - \Omega_s)/\Omega_R$", ((0, "CR"), (0.25, "4:1 ILR"), (0.5, "ILR"))))):
        for i, bn in enumerate(("Sirius/Horn 240-285", "above 285-310")):
            a = ax[i, j]
            for lab in RUNS:
                b = out[lab]["boxes"][bn]
                a.step(rc, b[key], where="mid", lw=2, label=f"{lab}: A_box {b['A_box']:+.2f}", **sty[lab])
            for x, t in res:
                a.axvline(x, color="0.6", lw=1, ls=":")
                a.text(x, 0.98, t, transform=a.get_xaxis_transform(), ha="center", va="top", fontsize=10, color="0.35")
            a.axhline(0, color=INK, lw=0.6)
            a.set(xlabel=xl, ylabel="[n(v_R > 0) − n(v_R < 0)] / N_box per bin", title=f"cold disc, L_z/R0 {bn}, 10 < |v_R| < 100",
                  xlim=(-0.3, 1.0))
            a.legend(fontsize=9.5, loc="lower right")
    fig.suptitle("Which resonance carries the v_R asymmetry of the Sirius region, and how it changes with the bar's deceleration rate η "
                 "(forward runs, true positions, Ω_b today 32.914, spiral #69 Ω_s 10.126)", fontsize=13)
    savefig(fig, "sirius_region_vR_asymmetry_by_bar_and_spiral_resonance_ratio_eta_0p003_vs_0p0015")


if __name__ == "__main__":
    main()
