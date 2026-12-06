"""Is our orbital-frequency estimate wrong? Our x1 classification against NAFF (user, 2026-12-06: "compare the orbital
classification and orbital frequency computation with the literature, including the tools of Valluri et al. -- many of your
outskirt x1 orbits seem fat and round, which makes me suspicious about your orbital frequency computation").

Run gaia_dr4_mira_lmcw0686_hunter24_frame8, design points 192 (best with the stationarity term) and 423 (good fit with the
second-apocentre-peak ring), log P <= 2.6 Miras. Per point, four orbit samples (n each, random):
  fat_round   x1 (|Omega_R/Omega_x - 2| <= 0.2 with our _withv frequencies, r_apo < 7), R_apo > 3 kpc, y_max/x_max > 0.75
  elongated   x1, R_apo > 3 kpc, y_max/x_max < 0.5
  inner       x1, R_apo < 2.5 kpc
  not_x1      r_apo < 7, NOT x1 (control)
Each orbit is RE-INTEGRATED from the same initial condition in the same potential and frame (observe.FRAME = the point's
frame, stars rotated by +phi_b, accuracy as the run) for 10 Gyr at 1 Myr. Then:
  ours_1    integrate_orbit_frequencies.frequencies on the first 1 Gyr (must equal the stored freq table: checked)
  ours_10   the same estimator on 10 Gyr
  naff_1 / naff_10   NAFF strongest non-zero line (naff_port, a NumPy port of SuperFreq = Laskar / Valluri & Merritt 1998) of the
            complex signals x + i v_x, y + i v_y, z + i v_z, R + i v_R in kpc, kpc/Myr, Myr (SuperFreq / gala units)
  fund_10   SuperFreq's fundamental frequencies of the Cartesian (x, y, z) signals (saved, NOT used: its selection forces the
            y frequency to differ from the x one, which is wrong for closed loops with f_x = f_y); the summary uses the
            NAFF leading lines instead: |f_y/f_x| and the share within 0.1 of 1
  drift     NAFF leading Omega_x and Omega_R on 0-5 vs 5-10 Gyr: log10 |df / f| (Valluri's chaos indicator)
  align     mean cos(2 phi) at the apocentre passages of R(t) over 10 Gyr: +1 = apocentres on the bar major axis,
            -1 = on the minor axis, ~0 = no preferred direction (precessing / circulating)
Usage: python x1_frequency_check_against_naff.py [--n 120] [--procs 4]
 -> results/<run>/x1_frequency_check_naff.csv, figures/dr4_mira_hunter24_x1_frequency_check_ours_vs_naff.png,
    figures/dr4_mira_hunter24_x1_orbit_gallery_by_shape.png
"""
import argparse
import multiprocessing as mp

import numpy as np
import pandas as pd
import agama
from scipy.signal import find_peaks

import observe
import steady_state_likelihood as ssl
import test1_nbody_qmc as old
import dr4_h24_bar_and_frame_search as fr
from integrate_orbit_frequencies import frequencies, COLS
from naff_port import NAFF

POINTS = (192, 423)
KMS_TO_KPC_PER_MYR = 1.0227122e-3
T_LONG, DT = 10.0, 0.001          # Gyr
_D = {}


def per_orbit(i):
    tr, t = _D["tr"][i], _D["t"]
    x, y, z, vx, vy, vz = tr.T
    R = np.hypot(x, y)
    vR = (x * vx + y * vy) / np.where(R > 0, R, 1)
    k = KMS_TO_KPC_PER_MYR
    sig = {"x": x + 1j * vx * k, "y": y + 1j * vy * k, "z": z + 1j * vz * k, "R": R + 1j * vR * k}
    n1 = int(round(1.0 / DT)) + 1
    nh = len(t) // 2
    tm = t * 1e3                                          # Myr
    out = {}
    to_cyc = lambda w: abs(w) / (2 * np.pi) * 1e3         # rad/Myr -> cycles/Gyr
    for lab, sl in (("naff_1", slice(0, n1)), ("naff_10", slice(0, len(t))), ("naff_h1", slice(0, nh)), ("naff_h2", slice(nh, len(t)))):
        nf = NAFF(tm[sl])
        for c in ("x", "y", "R"):
            # strongest NON-ZERO line (SuperFreq keeps |w| > min_freq): R + i v_R has a large mean, whose zero-frequency line
            # would otherwise win; "non-zero" = more than one Fourier bin (pi / T) from zero
            om, A, _ = nf.frecoder(sig[c][sl], nintvec=4)
            ok = np.abs(om) > np.pi / nf.T
            out[f"{lab}_{c}"] = to_cyc(om[ok][np.argmax(A[ok])]) if ok.any() else np.nan
    nf = NAFF(tm)
    try:
        fx, fy, fz = nf.fundamental([sig["x"], sig["y"], sig["z"]], nintvec=8)
        out.update(fund_x=to_cyc(fx), fund_y=to_cyc(fy), fund_z=to_cyc(fz))
    except Exception:
        out.update(fund_x=np.nan, fund_y=np.nan, fund_z=np.nan)
    ap, _ = find_peaks(R)
    phi = np.arctan2(y, x)
    out["apo_align"] = float(np.mean(np.cos(2 * phi[ap]))) if len(ap) else np.nan
    ap1 = ap[ap < n1]
    out["apo_align_1gyr"] = float(np.mean(np.cos(2 * phi[ap1]))) if len(ap1) else np.nan
    return out


def run_point(idx, n, procs, rng):
    global _D
    design = pd.read_csv(fr.OUT / "design.csv").set_index("idx")
    p = design.loc[idx]
    O = fr.Observed()
    observe.FRAME = dict(galcen_distance=float(p.R0), z_sun=fr.Z_SUN, galcen_v_sun=(float(p.U_sun), float(p.V_sun), float(p.W_sun)))
    o = O.obs
    stars = np.column_stack(observe.to_galactocentric(o["l"], o["b"], o["d"], o["pml"], o["pmb"], o["vlos"]))
    ic = ssl.rotate_z(stars, np.radians(p.phi_b_deg))
    d = np.load(fr.RUNS / f"freq_{idx:04d}.npz")
    c, T = list(d["cols"]), d["table"].astype(float)
    g = lambda k: T[:, c.index(k)]
    ratio = g("Omega_R_withv") / g("Omega_x_withv")
    x1 = (np.abs(ratio - 2) <= 0.2) & (g("r_apo") < 7) & O.keep
    q = g("y_max") / g("x_max")
    Ra = g("R_apo")
    sets = {"fat_round": x1 & (Ra > 3) & (q > 0.75), "elongated": x1 & (Ra > 3) & (q < 0.5), "inner": x1 & (Ra < 2.5),
            "not_x1": O.keep & ~x1 & (g("r_apo") < 7)}
    print(f"idx {idx}: x1 orbits {x1.sum()}; share fat_round {sets['fat_round'].sum() / x1.sum():.3f}, elongated "
          f"{sets['elongated'].sum() / x1.sum():.3f}, inner {sets['inner'].sum() / x1.sum():.3f}", flush=True)
    sel, lab = [], []
    for k, m in sets.items():
        j = np.sort(rng.choice(np.flatnonzero(m), min(n, m.sum()), replace=False))
        sel.append(j)
        lab += [k] * len(j)
    sel = np.concatenate(sel)
    ssl.ACCURACY = old.ACCURACY
    pot = ssl.bar_aligned_potential(float(np.exp(p.lnf)), float(np.exp(p.lnS)), fr.GALAXY)
    nt = int(round(T_LONG / DT)) + 1
    orbs = agama.orbit(potential=pot, ic=ic[sel], time=T_LONG / ssl.TIME_UNIT_GYR, trajsize=nt, Omega=-abs(float(p.Omega_abs)),
                       accuracy=ssl.ACCURACY, **ssl.ORBIT_KW)
    tr = np.stack(orbs[:, 1]).astype(np.float64)
    t = np.linspace(0, T_LONG, nt)
    n1 = int(round(1.0 / DT)) + 1
    ours1 = frequencies(tr[:, :n1], t[:n1])
    diff = np.nanmax(np.abs(ours1 - T[sel][:, :ours1.shape[1]]))
    print(f"idx {idx}: re-integrated {len(sel)} orbits for {T_LONG:g} Gyr; ours on the first 1 Gyr vs the stored table: max |diff| {diff:.2e}",
          flush=True)
    ours10 = frequencies(tr, t)
    _D = dict(tr=tr, t=t)
    with mp.get_context("fork").Pool(procs) as pool:          # fork: workers inherit the trajectories (macOS default is spawn)
        res = pool.map(per_orbit, range(len(sel)), chunksize=4)
    df = pd.DataFrame(res)
    df.insert(0, "subset", lab)
    df.insert(0, "star", sel)
    df.insert(0, "idx", idx)
    for nm, tab in (("ours_1", ours1), ("ours_10", ours10)):
        for col in ("Omega_x_withv", "Omega_y_withv", "Omega_R_withv"):
            df[f"{nm}_{col.split('_')[1]}"] = tab[:, COLS.index(col)]
    df["y_over_x"] = q[sel]
    df["R_apo"] = Ra[sel]
    for m in ("ours_1", "ours_10", "naff_1", "naff_10"):
        df[f"ratio_{m}"] = df[f"{m}_R"] / df[f"{m}_x"]
    df["drift_x"] = np.log10(np.abs(df.naff_h1_x - df.naff_h2_x) / df.naff_10_x)
    df["drift_R"] = np.log10(np.abs(df.naff_h1_R - df.naff_h2_R) / df.naff_10_R)
    df["fund_y_over_x"] = df.fund_y / df.fund_x
    df["fund_z_over_x"] = df.fund_z / df.fund_x
    return df, tr[:, :n1, :2], np.array(lab)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=120)
    ap.add_argument("--procs", type=int, default=4)
    args = ap.parse_args()
    agama.setUnits(mass=1, length=1, velocity=1)
    rng = np.random.default_rng(20261206)
    dfs, gal = [], {}
    for idx in POINTS:
        df, xy, lab = run_point(idx, args.n, args.procs, rng)
        dfs.append(df)
        gal[idx] = (df, xy)
    df = pd.concat(dfs, ignore_index=True)
    df.to_csv(fr.OUT / "x1_frequency_check_naff.csv", index=False)
    x1 = lambda r: (np.abs(r - 2) <= 0.2)
    print("\nshare classified x1 (|Omega_R/Omega_x - 2| <= 0.2) by each method | median |ratio(ours, 1 Gyr) - ratio(NAFF, 10 Gyr)| | "
          "median drift log10|df/f| (x, R) | median apocentre alignment <cos 2phi> | NAFF leading |f_y/f_x| median, share within 0.1 of 1")
    for (idx, s), d in df.groupby(["idx", "subset"], sort=False):
        print(f"idx {idx} {s:10s} n {len(d):3d} | ours 1 Gyr {x1(d.ratio_ours_1).mean():.2f}, ours 10 Gyr {x1(d.ratio_ours_10).mean():.2f}, "
              f"NAFF 1 Gyr {x1(d.ratio_naff_1).mean():.2f}, NAFF 10 Gyr {x1(d.ratio_naff_10).mean():.2f} | "
              f"{np.nanmedian(np.abs(d.ratio_ours_1 - d.ratio_naff_10)):.3f} | {np.nanmedian(d.drift_x):.2f}, {np.nanmedian(d.drift_R):.2f} | "
              f"{np.nanmedian(d.apo_align):.2f} (1 Gyr {np.nanmedian(d.apo_align_1gyr):.2f}) | {np.nanmedian(d.naff_10_y / d.naff_10_x):.3f}, {np.mean(np.abs(d.naff_10_y / d.naff_10_x - 1) < 0.1):.2f}", flush=True)

    import matplotlib.pyplot as plt
    from common import set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP
    set_style()
    cols = {"fat_round": ACCENT, "elongated": BLUE_RAMP[5], "inner": BLUE_RAMP[2], "not_x1": INK_2}
    names = {"fat_round": "x1, R_apo > 3 kpc, y_max/x_max > 0.75 (fat / round)", "elongated": "x1, R_apo > 3 kpc, y_max/x_max < 0.5",
             "inner": "x1, R_apo < 2.5 kpc", "not_x1": "not x1 (control)"}
    fig, ax = plt.subplots(2, 3, figsize=(18, 11), layout="constrained")
    for r, idx in enumerate(POINTS):
        d = df[df.idx == idx]
        a = ax[r, 0]
        for s, dd in d.groupby("subset", sort=False):
            a.scatter(dd.ratio_naff_10, dd.ratio_ours_1, s=9, color=cols[s], label=names[s])
        a.axhspan(1.8, 2.2, color=BLUE_RAMP[0], alpha=0.5, zorder=0)
        a.axvspan(1.8, 2.2, color=BLUE_RAMP[0], alpha=0.5, zorder=0)
        a.plot([0, 6], [0, 6], color=INK_2, lw=0.8, ls="--")
        a.set(xlim=(0, 5), ylim=(0, 5), aspect="equal", xlabel="Ω_R/Ω_x, NAFF (SuperFreq port), 10 Gyr",
              ylabel="Ω_R/Ω_x, ours (FFT peak), 1 Gyr — as used", title=f"design point {idx}: frequency ratio, ours vs NAFF")
        a.legend(frameon=False, fontsize=7, loc="upper left")
        a = ax[r, 1]
        for s, dd in d.groupby("subset", sort=False):
            a.scatter(dd.y_over_x, dd.apo_align, s=9, color=cols[s])
        a.set(xlabel="y_max / x_max over 1 Gyr", ylabel="mean cos 2φ at apocentres (10 Gyr)", ylim=(-1.05, 1.05),
              title="shape vs where the apocentres point (+1: bar major axis)")
        a = ax[r, 2]
        bins = np.linspace(-6, 0.5, 40)
        for s, dd in d.groupby("subset", sort=False):
            a.hist(dd.drift_R.replace(-np.inf, -6).clip(-6, 0.5), bins=bins, histtype="step", color=cols[s], lw=1.6)
        a.set(xlabel="NAFF frequency drift log10|ΔΩ_R/Ω_R| (0–5 vs 5–10 Gyr)", ylabel="orbits", title="regular (left) vs chaotic (right)")
    fig.suptitle("Gaia DR4 Miras, Hunter+24 fit: is the x1 frequency classification right? Same orbits re-integrated for 10 Gyr; "
                 "our FFT-peak estimator vs NAFF (Laskar; Valluri & Merritt 1998; SuperFreq)", fontsize=11, x=0.01, ha="left")
    savefig(fig, "dr4_mira_hunter24_x1_frequency_check_ours_vs_naff")
    plt.close(fig)

    idx = 423
    d, xy = gal[idx]
    order = ["fat_round", "elongated", "inner", "not_x1"]
    fig, ax = plt.subplots(len(order), 6, figsize=(18, 12.5), layout="constrained")
    for r, s in enumerate(order):
        j = np.flatnonzero(d.subset.values == s)[:6]
        for k, jj in enumerate(j):
            a = ax[r, k]
            a.plot(xy[jj, :, 0], xy[jj, :, 1], lw=0.4, color=cols[s])
            row = d.iloc[jj]
            a.set(aspect="equal", xlim=(-7, 7), ylim=(-7, 7), xticks=[-6, 0, 6], yticks=[-6, 0, 6])
            a.set_title(f"ours {row.ratio_ours_1:.2f} | NAFF {row.ratio_naff_10:.2f}\ny/x {row.y_over_x:.2f}, align {row.apo_align:+.2f}, "
                        f"drift {row.drift_R:.1f}", fontsize=8)
        ax[r, 0].set_ylabel(f"{names[s]}\ny [kpc]", fontsize=8)
    for a in ax[-1]:
        a.set_xlabel("x [kpc] (bar major axis)")
    fig.suptitle(f"Design point {idx}: example orbits (bar frame, first 1 Gyr) per class; titles: Ω_R/Ω_x ours (1 Gyr) | NAFF (10 Gyr), "
                 "y_max/x_max, apocentre alignment, log10 NAFF drift", fontsize=11, x=0.01, ha="left")
    savefig(fig, "dr4_mira_hunter24_x1_orbit_gallery_by_shape")


if __name__ == "__main__":
    main()
