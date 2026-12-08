"""What makes the positive v_R pattern in the upper right of the Mira maps (far side, x ~ 3.5-7, y ~ 2.5-5.5 kpc)? Are those stars reliable?
(user, 2026-12-08)

Stars: the publication-map sample (plot_dr4_mira_bar_kinematic_maps_publication.load_stars: |z| < 3, ring level, 5-sigma kinematic outliers
removed). TAIL = 3.5 < x < 7, 2.5 < y < 5.5 kpc; MIRROR = its point mirror (-x, -y), where an m = 2 bar pattern has the same v_R.
Printed:
  1. who the TAIL stars are against MIRROR and against all stars at the same heliocentric distance: medians of d, l, b, |z|, G_RVS, the RV
     accuracy e_v0, snr_stack, n_transits, z1 (correlation-peak significance), stab (bootstrap stability), log P, dm_err, RUWE;
  2. how much of v_R is line of sight: the median cosine between the heliocentric line of sight and the Galactocentric radius;
  3. mean v_R (+- standard error) in TAIL and MIRROR for halves split by each quality indicator (at the TAIL median) and by log P 2.6,
     |b| 3 deg, RUWE 1.4: if one subset carried the signal it would show here;
  4. the same stars with Gaia's own DR4 RVs (maps table; radial_velocity_single minus the maser offset): mean v_R with our V0 and with Gaia's
     RV, and the median V0 - Gaia RV.
Run: python scripts/test_mira_far_side_tail_star_reliability.py
"""
import numpy as np
import pandas as pd

from common import DATA_DIR, R0_KPC, Z_SUN_KPC
from plot_dr4_mira_bar_kinematic_maps_publication import load_stars

MAPS_TABLE = DATA_DIR / "gaia_dr4_mira_6d_mira_lc_vlos_v2_lmc_wesenheit0686_relation.csv"


def region(s, sgn=1):
    x, y = sgn * s["x"], sgn * s["y"]
    return (x > 3.5) & (x < 7) & (y > 2.5) & (y < 5.5)


def mv(v):
    v = np.asarray(v, float)
    return f"{v.mean():+5.1f} +- {v.std() / np.sqrt(len(v)):4.1f} [{len(v):4d}]" if len(v) > 5 else "   n/a"


def main():
    s, bad = load_stars()
    s = s[~bad].reset_index(drop=True)
    s["d"] = np.sqrt((s["x"] + R0_KPC) ** 2 + s["y"] ** 2 + (s["z"] - Z_SUN_KPC) ** 2)
    s["absz"], s["absb"] = s["z"].abs(), s["b"].abs()
    t, m = s[region(s, 1)], s[region(s, -1)]
    dsel = s[(s["d"] > t["d"].quantile(0.1)) & (s["d"] < t["d"].quantile(0.9)) & ~region(s, 1)]
    print(f"TAIL {len(t)} stars, MIRROR {len(m)}, other stars at the TAIL's distances (10-90%: {t['d'].quantile(0.1):.1f}-{t['d'].quantile(0.9):.1f} kpc) {len(dsel):,}")
    cols = ["d", "l", "b", "absz", "g_rvs", "e_v0", "snr_stack", "n_transits", "z1", "stab", "logp", "dm_err", "ruwe"]
    print("1. medians:            " + "  ".join(f"{c_:>9s}" for c_ in cols))
    for lab, q in [("TAIL", t), ("MIRROR", m), ("same-distance others", dsel)]:
        print(f"   {lab:20s} " + "  ".join(f"{np.nanmedian(q[c_]):9.2f}" for c_ in cols))
    print(f"   log P >= 2.6: TAIL {100 * np.mean(t['logp'] >= 2.6):.0f}%, MIRROR {100 * np.mean(m['logp'] >= 2.6):.0f}%, same distance {100 * np.mean(dsel['logp'] >= 2.6):.0f}%")

    for lab, q in [("TAIL", t), ("MIRROR", m)]:
        h = np.column_stack([q["x"] + R0_KPC, q["y"], q["z"] - Z_SUN_KPC]) / q["d"].to_numpy()[:, None]
        Rh = np.column_stack([q["x"], q["y"], 0 * q["x"]]) / np.hypot(q["x"], q["y"]).to_numpy()[:, None]
        print(f"2. {lab}: median cos(line of sight, Galactocentric radius) {np.median(np.sum(h * Rh, 1)):+.2f}")

    print(f"3. mean v_R by halves (km/s): all TAIL {mv(t['vR'])}; all MIRROR {mv(m['vR'])}")
    splits = [("G_RVS", "g_rvs", "lt"), ("e_v0", "e_v0", "lt"), ("snr_stack", "snr_stack", "ge"), ("n_transits", "n_transits", "ge"),
              ("z1", "z1", "ge"), ("stab", "stab", "ge"), ("dm_err", "dm_err", "lt")]
    for lab, c_, kind in splits:
        thr = np.nanmedian(t[c_])
        good_t = t[c_] < thr if kind == "lt" else t[c_] >= thr
        good_m = m[c_] < thr if kind == "lt" else m[c_] >= thr
        print(f"   {lab:10s} better half ({'<' if kind == 'lt' else '>='} {thr:.3g}): TAIL {mv(t.loc[good_t, 'vR'])}  MIRROR {mv(m.loc[good_m, 'vR'])} | "
              f"worse half: TAIL {mv(t.loc[~good_t, 'vR'])}  MIRROR {mv(m.loc[~good_m, 'vR'])}")
    for lab, ct, cm in [("log P < 2.6 / >= 2.6", t["logp"] < 2.6, m["logp"] < 2.6), ("|b| >= 3 / < 3 deg", t["absb"] >= 3, m["absb"] >= 3),
                        ("RUWE < 1.4 / >= 1.4", t["ruwe"] < 1.4, m["ruwe"] < 1.4)]:
        print(f"   {lab:20s}: TAIL {mv(t.loc[ct, 'vR'])} / {mv(t.loc[~ct, 'vR'])}; MIRROR {mv(m.loc[cm, 'vR'])} / {mv(m.loc[~cm, 'vR'])}")

    g = pd.read_csv(MAPS_TABLE, usecols=["dr3_source_id", "V0", "v_los_gaia", "vR_gaia"]).rename(columns={"dr3_source_id": "source_id"})
    for lab, q in [("TAIL", t), ("MIRROR", m)]:
        j = q.merge(g, on="source_id", how="inner")
        j = j[np.isfinite(j["vR_gaia"])]
        dv = j["V0"] - j["v_los_gaia"]
        print(f"4. {lab}: {len(j)} with a Gaia DR4 RV; mean v_R with our V0 {mv(j['vR'])}, with Gaia's RV {mv(j['vR_gaia'])}; median V0 - Gaia RV "
              f"{np.median(dv):+.1f} km/s, |diff| > 20 km/s {100 * np.mean(np.abs(dv) > 20):.0f}%")


if __name__ == "__main__":
    main()
