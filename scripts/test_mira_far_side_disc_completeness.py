"""Why is the far side of the disc less complete in the Mira face-on map? (user, 2026-12-11: "the far side of the disk seems to be less
completed too, why?")

Stars: the distribution-figure sample (make_mira_selection_positions_with_and_without_rv.py: in_distribution_figure_sample, 67,053), and, as a
check of what the selection removed, the unclassified-XP targets that FAILED Zhang+24's O-rich cuts (selection xp_unclassified_rejected; their
distances assume the O-rich relation, so carbon stars among them are misplaced).
Test: a barred disc is close to point-symmetric about the GC, so N(far half, x > 0) / N(near half, x < 0) in the same annulus measures the
far-side loss. Printed:
  1. far / near counts in R 5-9 kpc (disc) and R 2-5 kpc (bar region) by |z| (0-0.25, 0.25-0.5, 0.5-1, 1-2, 2-3 kpc): if the ratio
     recovers above the plane, the loss is tied to low latitude (extinction / crowding), not to distance alone;
  2. the latitude |b| and the G magnitude of the two halves (R 5-9 kpc): medians, share with G > 17.65 (no published Gaia DR3 XP spectrum,
     so no XP class);
  3. the composition of the two halves: share unclassified-XP (recovered by Zhang+24's cuts), 2MASS quality D/E/F, no reliable RV;
  4. where the REJECTED unclassified-XP targets would sit: far / near in R 5-9 kpc.
Run: python scripts/test_mira_far_side_disc_completeness.py
"""
import numpy as np
import pandas as pd

from common import DATA_DIR

POS = DATA_DIR / "gaia_dr4_orich_mira_selection_positions_with_and_without_rv_lmc_wesenheit0686_relation.csv"
ZB = [0, 0.25, 0.5, 1, 2, 3]


def main():
    c = pd.read_csv(POS, low_memory=False)
    s = c[c["in_distribution_figure_sample"].astype(bool)].copy()
    s["R"] = np.hypot(s["x"], s["y"])
    s["az"] = s["z"].abs()
    print(f"{POS.name}: distribution-figure sample {len(s):,}")
    print("1. far (x > 0) / near (x < 0) counts by |z| [kpc]:")
    for rlo, rhi in [(5, 9), (2, 5)]:
        row = []
        for zl, zh in zip(ZB[:-1], ZB[1:]):
            m = (s["R"] > rlo) & (s["R"] < rhi) & (s["az"] >= zl) & (s["az"] < zh)
            nf, nn = int((m & (s["x"] > 0)).sum()), int((m & (s["x"] < 0)).sum())
            row.append(f"{zl}-{zh}: {nf:,}/{nn:,} = {nf / max(nn, 1):.2f}")
        m = (s["R"] > rlo) & (s["R"] < rhi)
        print(f"   R {rlo}-{rhi} kpc: all |z|: {int((m & (s['x'] > 0)).sum()):,}/{int((m & (s['x'] < 0)).sum()):,} = "
              f"{(m & (s['x'] > 0)).sum() / max((m & (s['x'] < 0)).sum(), 1):.2f};  " + ";  ".join(row))

    disc = (s["R"] > 5) & (s["R"] < 9)
    print("2. R 5-9 kpc: latitude and G magnitude of the two halves:")
    for lab, m in [("near (x < 0)", disc & (s["x"] < 0)), ("far (x > 0)", disc & (s["x"] > 0))]:
        q = s[m]
        print(f"   {lab}: N {len(q):,}; d median {q['d_kpc'].median():.1f} kpc; |b| median {q['b'].abs().median():.2f} deg, |b| < 2 deg "
              f"{np.mean(q['b'].abs() < 2):.2f}; G median {q['phot_g_mean_mag'].median():.2f}, G > 17.65 {np.mean(q['phot_g_mean_mag'] > 17.65):.2f}, "
              f"G > 19 {np.mean(q['phot_g_mean_mag'] > 19):.2f}")
    print("   at the same |z| (0.25-0.5 kpc) the far half is seen at lower |b|:")
    for lab, m in [("near", disc & (s["x"] < 0) & (s["az"] >= 0.25) & (s["az"] < 0.5)), ("far", disc & (s["x"] > 0) & (s["az"] >= 0.25) & (s["az"] < 0.5))]:
        q = s[m]
        print(f"     {lab}: N {len(q):,}, |b| median {q['b'].abs().median():.2f} deg, G median {q['phot_g_mean_mag'].median():.2f}")

    print("3. composition of the two halves (R 5-9 kpc):")
    for lab, m in [("near (x < 0)", disc & (s["x"] < 0)), ("far (x > 0)", disc & (s["x"] > 0))]:
        q = s[m]
        print(f"   {lab}: unclassified-XP (Zhang+24 cuts) {np.mean(q['selection'] == 'xp_unclassified_zhang24_cuts'):.3f}; 2MASS D/E/F "
              f"{np.mean(~q['tmass_quality_ac'].astype(bool)):.3f}; no reliable RV {np.mean(q['rv_status'] != 'reliable'):.3f}")

    r = c[(c["selection"] == "xp_unclassified_rejected") & np.isfinite(c["x"])].copy()
    r["R"] = np.hypot(r["x"], r["y"])
    m = (r["R"] > 5) & (r["R"] < 9) & (r["d_kpc"] < 30)
    print(f"4. unclassified-XP targets REJECTED by Zhang+24's cuts, with a distance: {len(r):,}; in R 5-9 kpc: far {int((m & (r['x'] > 0)).sum()):,}, "
          f"near {int((m & (r['x'] < 0)).sum()):,}; their G median {r['phot_g_mean_mag'].median():.2f}")


if __name__ == "__main__":
    main()
