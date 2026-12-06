"""Which resonances make the chevrons INSIDE corotation? (user, 2026-12-06: "the chevron plot seems to have four chevron features: CR, OLR
and another two more inner ones. One may be the ILR, but what's the other one?")

Data: Gaia DR4, 0 < L_z < 500 kpc km/s, |phi - phi_sun| < pi/12, |z| < 2 kpc, parallax/error > 10, standard solar frame (the 'fig6'
sample of resonance_check_gaia_dr4.py).
Star clusters: (a) compact sky overdensities (HEALPix nside 256, >= 15 stars and > 5x the mean of the 8 neighbours + 5 sigma), stars
within 0.5 deg removed; (b) the nearby globular clusters of KNOWN_GCS (Harris 1996, 2010 edition, positions), stars within 1 deg
removed -- M4 (761 stars within 0.5 deg, d 1.82 kpc, v_R -58.7) is spread over several pixels and escapes (a); it made the
brightest KDE peak at (R 6.38, v_R -59).

(1) Tracks in (R, v_R): planar resonant orbits at L_z = 250 in the azimuthally averaged potential of each fitted model,
    r = -(Omega_phi - Omega_b)/Omega_R = l/m. Low-L_z orbits have Omega_phi = alpha Omega_R with alpha ~ 0.5-0.7, so
    Omega_R = Omega_b / (alpha + l/m): resonances INSIDE corotation have l/m < 0 and need alpha + l/m > 0. With the bar's m = 2 term
    only the ILR (l/m = -1/2) is inside CR, and it needs Omega_R >~ 5 Omega_b (tiny apocentres). The bar's higher harmonics add
    l/m = -1/6 (m = 6), -1/4 (m = 4, the inner 4:1 'ultraharmonic'), -1/3 (m = 6). Orbits launched at R = 3 kpc.
    KDE peaks: Gaussian KDE (10 km/s) of the antisymmetric part n(v_R|R) - n(-v_R|R) in 0.25 kpc bins of R, local maxima at v_R < 0 with
    prominence > 5% of the bin's maximum.
(2) The frequency-ratio test (the r_Omega diagnostic of Dillamore et al. 2023, whose r_Omega = -r): every star's r in the azimuthally
    averaged potential (Staeckel fudge), and the inward fraction A(r) = (N[v_R<0] - N[v_R>0]) / (N[v_R<0] + N[v_R>0]) at fixed r.
    In a steady axisymmetric halo A = 0 at every r; a chevron made by a resonance must appear at a FIXED r (= l/m) at every R,
    i.e. as a vertical stripe in the (r, R) map.
(3) Each chevron separately: the data ridges (KDE peaks above, read off by hand, CHEVRONS), a band |v_R - ridge(R)| < 15 km/s, and
    Delta N(r) = N(r | band) - N(r | mirror band at +v_R): the frequency ratios that carry that chevron's inward excess.
Usage: python halo_chevrons_inner_resonances_gaia_dr4.py
  -> figures/gaia_dr4_halo_chevrons_inner_resonances.png, figures/gaia_dr4_halo_chevrons_vR_asymmetry_vs_bar_frequency_ratio.png,
     results/halo_chevrons_inner_resonances_gaia_dr4.json
"""
import json

import numpy as np
import agama
import healpy as hp
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d

import resonance_check_gaia_dr4 as rc
from resonance_check_stream_peaks_gaia_dr4 import kde_antisym
from common import RESULTS_DIR, set_style, savefig

RES_COL = {name: col for name, _, col in rc.RES}               # same colours as every earlier resonance figure
CANDIDATES = [("CR (l/m = 0)", 0.0, RES_COL["CR"]), ("4:1 OLR (1/4)", 0.25, RES_COL["4:1 OLR"]), ("OLR (1/2)", 0.5, RES_COL["OLR"]),
              ("1:1 (1)", 1.0, RES_COL["1:1"]), ("l/m = −1/6 (m = 6)", -1 / 6, "#8c564b"),
              ("inner 4:1, l/m = −1/4 (m = 4)", -0.25, "#9467bd"), ("l/m = −1/3 (m = 6)", -1 / 3, "#e377c2"),
              ("ILR (−1/2)", -0.5, RES_COL["ILR"])]
LZ0, R_LAUNCH = 250.0, 3.0
KNOWN_GCS = {"M4 (NGC 6121)": (350.97, 15.97), "NGC 6397": (338.17, -11.96), "M22 (NGC 6656)": (9.89, -7.55), "NGC 6544": (5.84, -2.20),
             "M55 (NGC 6809)": (8.79, -23.27), "NGC 6752": (336.49, -25.63), "47 Tuc (NGC 104)": (305.89, -44.89),
             "M71 (NGC 6838)": (56.74, -4.56), "NGC 3201": (277.23, 8.64), "NGC 6366": (18.41, 16.04), "M12 (NGC 6218)": (15.72, 26.31),
             "M10 (NGC 6254)": (15.14, 23.08)}
# data ridges (R, v_R) of the four chevrons, from the KDE peaks printed by this script (clusters masked)
CHEVRONS = {
    "inner chevron 1 (tip ~5.3 kpc)": [(4.12, -102), (4.38, -84), (4.62, -66), (4.88, -66), (5.12, -37)],
    "inner chevron 2 (tip ~7.3 kpc; weak)": [(5.38, -164), (5.88, -146), (6.12, -133), (6.62, -123), (6.88, -88), (7.12, -61)],
    "chevron on the CR track (tip ~10 kpc)": [(5.62, -234), (5.88, -200), (6.12, -199), (6.38, -207), (6.62, -189), (6.88, -191), (7.12, -187),
                                     (7.38, -172), (7.62, -162), (7.88, -156), (8.12, -148), (8.38, -115), (8.62, -126), (8.88, -104),
                                     (9.12, -110), (9.38, -72), (9.62, -79), (9.88, -80), (10.12, -63)],
    "chevron on the OLR track (outer)": [(7.38, -312), (7.62, -297), (7.88, -296), (8.12, -289), (8.38, -281), (8.62, -276), (8.88, -269),
                                (9.12, -258), (9.38, -263), (9.88, -264), (10.12, -230), (10.38, -230), (10.62, -247), (10.88, -227)]}
BAND = 15.0
NSIDE, MASK_DEG = 256, 0.5


def track(pot, af, Om, r, Rg):
    vr0 = np.linspace(-700, 0, 7001)
    vphi = LZ0 / R_LAUNCH
    xv0 = np.column_stack([np.full(len(vr0), -R_LAUNCH), np.zeros(len(vr0)), np.zeros(len(vr0)), -vr0, np.full(len(vr0), vphi),
                           np.full(len(vr0), 0.5)])
    rr = rc.ratio(af, xv0, Om)[0] - r
    s = np.flatnonzero(np.isfinite(rr[:-1]) & np.isfinite(rr[1:]) & (np.sign(rr[:-1]) != np.sign(rr[1:])))
    if not len(s):
        return np.full(len(Rg), np.nan), np.nan
    j = s[-1]
    v_at = vr0[j] - rr[j] * (vr0[j + 1] - vr0[j]) / (rr[j + 1] - rr[j])
    E = pot.potential([-R_LAUNCH, 0, 0]) + 0.5 * (v_at ** 2 + vphi ** 2 + 0.25)
    v2 = 2 * (E - pot.potential(np.column_stack([Rg, 0 * Rg, 0 * Rg]))) - LZ0 ** 2 / Rg ** 2
    apo = Rg[np.flatnonzero(v2 > 0)].max() if (v2 > 0).any() else np.nan
    return np.where(v2 > 0, -np.sqrt(np.clip(v2, 0, None)), np.nan), float(apo)


def cluster_mask(F, c, R0):
    X, Y, Z = F[:, c.index("x")] + R0, F[:, c.index("y")], F[:, c.index("z")] - rc.Z_SUN
    lon, lat = np.degrees(np.arctan2(Y, X)) % 360, np.degrees(np.arctan2(Z, np.hypot(X, Y)))
    pix = hp.ang2pix(NSIDE, lon, lat, lonlat=True)
    n = np.bincount(pix, minlength=hp.nside2npix(NSIDE)).astype(float)
    occ = np.flatnonzero(n >= 15)
    nb = hp.get_all_neighbours(NSIDE, occ)
    bg = np.where(nb >= 0, n[np.clip(nb, 0, None)], np.nan)
    mu = np.nanmean(bg, axis=0)
    hot = occ[n[occ] > 5 * mu + 5 * np.sqrt(np.maximum(mu, 1))]
    keep = np.ones(len(F), bool)
    found = []
    vec = hp.ang2vec(lon, lat, lonlat=True)
    for p in hot:
        l0, b0 = hp.pix2ang(NSIDE, p, lonlat=True)
        cosd = vec @ hp.ang2vec(l0, b0, lonlat=True)
        near = cosd > np.cos(np.radians(MASK_DEG))
        found.append(dict(l=round(float(l0), 2), b=round(float(b0), 2), n_pixel=int(n[p]), neighbour_mean=round(float(mu[occ == p][0]), 1),
                          n_within_0p5deg=int(near.sum()), R=round(float(np.median(F[near, c.index("R")])), 2),
                          vR=round(float(np.median(F[near, c.index("vR")])), 1), Lz=round(float(np.median(F[near, c.index("Lz")])), 0),
                          dist_kpc=round(float(np.median(np.sqrt(X[near] ** 2 + Y[near] ** 2 + Z[near] ** 2))), 2)))
        keep &= ~near
    for name, (l0, b0) in KNOWN_GCS.items():
        near = vec @ hp.ang2vec(l0, b0, lonlat=True) > np.cos(np.radians(1.0))
        if near.sum():
            found.append(dict(name=name, l=l0, b=b0, n_within_1deg=int(near.sum()), n_new=int((near & keep).sum()),
                              dist_kpc=round(float(np.median(np.sqrt(X[near] ** 2 + Y[near] ** 2 + Z[near] ** 2))), 2),
                              R=round(float(np.median(F[near, c.index("R")])), 2), vR=round(float(np.median(F[near, c.index("vR")])), 1)))
        keep &= ~near
    return keep, found


def kde_peaks(R, vR):
    VG = np.arange(-450, 0.1, 1.0)
    edges = np.arange(4.0, 11.01, 0.25)
    peaks = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (R >= lo) & (R < hi)
        a = kde_antisym(vR[m], VG)
        pk, pr = find_peaks(a, prominence=0.05 * max(a.max(), 1e-12))
        peaks += [(0.5 * (lo + hi), float(VG[p_]), float(prom), int(m.sum())) for p_, prom in zip(pk, pr["prominences"])]
    return np.array(peaks)


def main():
    import matplotlib.pyplot as plt
    agama.setUnits(mass=1, length=1, velocity=1)
    set_style()
    f = np.load(rc.DIR / "local_hunter24.npz")                     # both models share the standard frame, so one sample
    c = list(f["cols"])
    F0 = f["fig6"]
    keep, clusters = cluster_mask(F0, c, rc.MODELS["hunter24"]["R0"])
    print(f"fig6 sample {len(F0):,} stars; star clusters: {sum('name' not in x for x in clusters)} compact sky overdensities (nside {NSIDE}, "
          f"{MASK_DEG} deg) + {sum('name' in x for x in clusters)} known globular clusters in the volume (1 deg); stars removed: {(~keep).sum():,}")
    for cl in clusters:
        print("  ", cl)
    F = F0[keep]
    R, vR = F[:, c.index("R")].astype(float), F[:, c.index("vR")].astype(float)
    peaks = kde_peaks(R, vR)
    out = dict(n_stars=int(len(F)), clusters=clusters, peaks=peaks.tolist())

    # ---- figure 1: (R, v_R) antisymmetric map, KDE peaks, resonance tracks
    rb, vb = np.arange(3, 12.01, 0.25), np.arange(-420, 421, 10)
    h, _, _ = np.histogram2d(R, vR, bins=(rb, vb))
    A = (h - h[:, ::-1]) / np.maximum(h.sum(1, keepdims=True), 1)
    lim = np.percentile(np.abs(A[h > 0]), 99)
    fig, ax = plt.subplots(1, 2, figsize=(20, 7.5), layout="constrained")
    Rg = np.linspace(0.3, 14, 1400)
    pots = {}
    for a_, k in zip(ax, rc.MODELS):
        mo = rc.MODELS[k]
        pot = rc.axi(mo)
        af = agama.ActionFinder(pot)
        pots[k] = af
        im = a_.imshow(A.T, origin="lower", extent=[rb[0], rb[-1], vb[0], vb[-1]], aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim)
        fig.colorbar(im, ax=a_, shrink=0.85, label="[n(v_R) − n(−v_R)] / column total (red: excess at this v_R)")
        a_.scatter(peaks[:, 0], peaks[:, 1], s=8 + 400 * peaks[:, 2] / peaks[:, 2].max(), color="k", alpha=0.6,
                   label="peaks of the antisymmetric KDE (size: prominence)")
        out[k] = {}
        for name, r, col in CANDIDATES:
            tv, apo = track(pot, af, mo["Omega"], r, Rg)
            out[k][name] = dict(apocentre_kpc=apo)
            if np.isfinite(apo):
                a_.plot(Rg, tv, "--", color=col, lw=1.6, label=f"{name}: apocentre {apo:.1f} kpc")
            else:
                a_.plot([], [], "--", color=col, lw=1.6, label=f"{name}: no orbit with apocentre > {R_LAUNCH:g} kpc")
            print(f"{k} Omega_b {mo['Omega']}: {name:32s} apocentre {apo:5.2f} kpc", flush=True)
        a_.set(xlabel="R [kpc]", ylabel="v_R [km/s]", xlim=(3, 12), ylim=(-420, 50))
        a_.set_title(f"{mo['label']}: Ω_b = {mo['Omega']:g}\ntracks: planar resonant orbits at L_z = 250 (azimuthally averaged potential)",
                     fontsize=9.5)
        a_.legend(frameon=False, fontsize=7.5, loc="lower right")
    fig.suptitle(f"Gaia DR4 low-L_z stars (0 < L_z < 500, |φ − φ☉| < π/12, |z| < 2 kpc, (ϖ − bias)/σ > 10; {len(F):,} stars, standard frame; "
                 f"{len(clusters)} star clusters masked): chevrons against the m = 2 resonances and the bar's higher harmonics",
                 fontsize=10.5, x=0.01, ha="left")
    savefig(fig, "gaia_dr4_halo_chevrons_inner_resonances")

    # ---- figure 2: inward fraction against the frequency ratio r
    xv = F[:, [c.index(n) for n in ("x", "y", "z", "vx", "vy", "vz")]].astype(float)
    rbins = np.arange(-0.7, 1.1001, 0.02)
    Rbins = np.arange(3.0, 12.01, 0.5)
    fig, ax = plt.subplots(2, 2, figsize=(20, 13), layout="constrained", gridspec_kw=dict(width_ratios=[1.25, 1]))
    for row, k in enumerate(rc.MODELS):
        mo = rc.MODELS[k]
        r = rc.ratio(pots[k], xv, mo["Omega"])[0]
        ok = np.isfinite(r)
        inw = vR < 0
        n_in, _, _ = np.histogram2d(r[ok & inw], R[ok & inw], bins=(rbins, Rbins))
        n_out, _, _ = np.histogram2d(r[ok & ~inw], R[ok & ~inw], bins=(rbins, Rbins))
        tot = n_in + n_out
        frac = np.ma.masked_where(tot < 20, (n_in - n_out) / np.maximum(tot, 1))
        a = ax[row, 0]
        im = a.imshow(frac.T, origin="lower", extent=[rbins[0], rbins[-1], Rbins[0], Rbins[-1]], aspect="auto", cmap="RdBu_r", vmin=-0.3, vmax=0.3)
        fig.colorbar(im, ax=a, shrink=0.85, label="(N[v_R < 0] − N[v_R > 0]) / N   (red: inward excess)")
        # 1-D, R 4-11 kpc
        sel = ok & (R >= 4) & (R < 11)
        i1, _ = np.histogram(r[sel & inw], bins=rbins)
        o1, _ = np.histogram(r[sel & ~inw], bins=rbins)
        t1 = i1 + o1
        A1 = np.where(t1 > 0, (i1 - o1) / np.maximum(t1, 1), np.nan)
        s1 = np.sqrt(np.clip(1 - A1 ** 2, 0, None) / np.maximum(t1, 1))
        rc_ = 0.5 * (rbins[1:] + rbins[:-1])
        b = ax[row, 1]
        b.fill_between(rc_, A1 - s1, A1 + s1, color="0.75", step="mid", label="±1σ (binomial)")
        b.step(rc_, A1, where="mid", color="k", lw=1.3, label=f"R 4–11 kpc ({sel.sum():,} stars)")
        b.axhline(0, color="0.5", lw=0.8)
        for name, rv, col in CANDIDATES:
            for a__ in (a, b):
                a__.axvline(rv, color=col, ls="--", lw=1.4)
            b.plot([], [], "--", color=col, label=name)
        # numbers: local maxima of the smoothed 1-D inward fraction
        As = gaussian_filter1d(np.nan_to_num(A1), 1.0)
        pk, pr = find_peaks(As, prominence=0.03)
        out[k]["frequency_ratio"] = dict(
            r_range_R4to11=[float(np.nanpercentile(r[sel], 1)), float(np.nanpercentile(r[sel], 99))],
            finite_fraction=float(ok.mean()),
            peaks=[dict(r=round(float(rc_[p]), 3), A=round(float(A1[p]), 3), sigma=round(float(s1[p]), 3), N=int(t1[p]),
                        nearest=min(CANDIDATES, key=lambda t: abs(t[1] - rc_[p]))[0]) for p in pk])
        print(f"{k}: r of stars at R 4-11 kpc, 1-99%: {out[k]['frequency_ratio']['r_range_R4to11']}; finite {ok.mean():.4f}")
        out[k]["frequency_ratio"]["n_r_below_m0p45_R4to11"] = int((r[sel] < -0.45).sum())
        print(f"   stars at R 4-11 with r < -0.45 (near the ILR, -1/2): {(r[sel] < -0.45).sum():,} of {sel.sum():,}")
        for d in out[k]["frequency_ratio"]["peaks"]:
            print(f"   inward-excess peak at r = {d['r']:+.3f}: A = {d['A']:+.3f} ± {d['sigma']:.3f} (N {d['N']:,}); nearest {d['nearest']}")
        a.set(xlabel="r = −(Ω_φ − Ω_b) / Ω_R  (azimuthally averaged potential)", ylabel="R [kpc]")
        a.set_title(f"{mo['label']}: Ω_b = {mo['Omega']:g}\ninward fraction at fixed frequency ratio (a resonance = a vertical stripe)", fontsize=9.5)
        b.set(xlabel="r = −(Ω_φ − Ω_b) / Ω_R", ylabel="(N[v_R < 0] − N[v_R > 0]) / N", xlim=(rbins[0], rbins[-1]))
        b.set_title(f"{mo['label']}: Ω_b = {mo['Omega']:g}\ninward fraction against r, stars at R 4–11 kpc", fontsize=9.5)
        b.legend(frameon=False, fontsize=7.5, loc="upper right")
    fig.suptitle(f"Gaia DR4 low-L_z stars ({len(F):,}; 0 < L_z < 500, |φ − φ☉| < π/12, |z| < 2 kpc, (ϖ − bias)/σ > 10, standard frame, "
                 "star clusters masked): v_R asymmetry against each star's frequency ratio with the bar (r_Ω of Dillamore et al. 2023 = −r)",
                 fontsize=10.5, x=0.01, ha="left")
    savefig(fig, "gaia_dr4_halo_chevrons_vR_asymmetry_vs_bar_frequency_ratio")

    # ---- figure 3: frequency ratios carrying each chevron's inward excess
    fig, ax = plt.subplots(len(CHEVRONS), 2, figsize=(20, 4.6 * len(CHEVRONS)), layout="constrained", sharex=True)
    rb3 = np.arange(-0.6, 1.5001, 0.02)
    rc3 = 0.5 * (rb3[1:] + rb3[:-1])
    for col, k in enumerate(rc.MODELS):
        mo = rc.MODELS[k]
        r = rc.ratio(pots[k], xv, mo["Omega"])[0]
        out[k]["chevrons"] = {}
        for row, (name, pts) in enumerate(CHEVRONS.items()):
            pts = np.array(pts)
            lo, hi = pts[0, 0] - 0.125, pts[-1, 0] + 0.125
            ridge = np.interp(R, pts[:, 0], pts[:, 1])
            inR = (R >= lo) & (R < hi) & np.isfinite(r)
            band = inR & (np.abs(vR - ridge) < BAND)
            mirror = inR & (np.abs(-vR - ridge) < BAND)
            hb, _ = np.histogram(r[band], bins=rb3)
            hm, _ = np.histogram(r[mirror], bins=rb3)
            dN, err = hb - hm, np.sqrt(hb + hm)
            a = ax[row, col]
            a.fill_between(rc3, dN - err, dN + err, color="0.75", step="mid", label="±1σ (Poisson)")
            a.step(rc3, dN, where="mid", color="k", lw=1.3, label="N(band) − N(mirror band at +v_R)")
            a.axhline(0, color="0.5", lw=0.8)
            for nm, rv, cl in CANDIDATES:
                a.axvline(rv, color=cl, ls="--", lw=1.4)
                a.plot([], [], "--", color=cl, label=nm)
            exc = np.clip(gaussian_filter1d(dN.astype(float), 1.0), 0, None)
            cum = np.cumsum(exc) / max(exc.sum(), 1e-9)
            q = [float(np.interp(x, cum, rc3)) for x in (0.16, 0.5, 0.84)]
            ipk = int(np.argmax(gaussian_filter1d(dN.astype(float), 1.0)))
            tot, terr = int(band.sum() - mirror.sum()), float(np.sqrt(band.sum() + mirror.sum()))
            near = min(CANDIDATES, key=lambda t: abs(t[1] - rc3[ipk]))
            out[k]["chevrons"][name] = dict(n_band=int(band.sum()), n_mirror=int(mirror.sum()), excess=tot, excess_sigma=round(tot / terr, 1),
                                            r_peak=round(float(rc3[ipk]), 3), r_excess_16_50_84=[round(x, 3) for x in q], nearest=near[0])
            print(f"{k} {name}: band {band.sum():,}, mirror {mirror.sum():,}, excess {tot:+,} ({tot / terr:+.1f} sigma); "
                  f"r of the excess: peak {rc3[ipk]:+.2f}, 16/50/84% {q[0]:+.2f} / {q[1]:+.2f} / {q[2]:+.2f}; nearest to the peak: {near[0]}")
            a.set_title(f"{mo['label']}: Ω_b = {mo['Omega']:g}\n{name}: excess {tot:+,} stars ({tot / terr:+.1f}σ); "
                        f"r of the excess (16/50/84%) {q[0]:+.2f} / {q[1]:+.2f} / {q[2]:+.2f}", fontsize=9)
            a.set(ylabel="ΔN per 0.02 in r")
            if row == len(CHEVRONS) - 1:
                a.set(xlabel="r = −(Ω_φ − Ω_b) / Ω_R  (azimuthally averaged potential)")
            if row == 0:
                a.legend(frameon=False, fontsize=7, loc="upper right", ncol=2)
    fig.suptitle(f"Gaia DR4 low-L_z stars (as before, {len(F):,}; star clusters masked): which frequency ratios carry each chevron's inward "
                 f"excess (band ±{BAND:g} km/s around the data ridge, minus its mirror at +v_R)", fontsize=10.5, x=0.01, ha="left")
    savefig(fig, "gaia_dr4_halo_each_chevron_frequency_ratio_with_bar")

    print("KDE peaks at v_R < 0, clusters masked (R: v_R (prominence / max)):")
    for R_ in np.unique(peaks[:, 0]):
        p = peaks[peaks[:, 0] == R_]
        print(f"  R {R_:5.2f}: " + ", ".join(f"{v:.0f} ({pr / peaks[:, 2].max():.2f})" for _, v, pr, _ in sorted(p.tolist(), key=lambda x: x[1])))
    json.dump(out, open(RESULTS_DIR / "halo_chevrons_inner_resonances_gaia_dr4.json", "w"), indent=1)


if __name__ == "__main__":
    main()
