"""The ADOPTED model (Decision (user), 2026-12-09: "as our Vc rescaled version gets a circular velocity that matches Dillamore et al.
2025 and that Vc can actually get the two halo resonances aligned, I think we should go with that model"): does it match the DISC
resonance structure apart from Sirius? Kawata et al. (2021) remake for this model, with Sirius and Hercules marked; and the local
v_R asymmetry at the Sun.

Model: Hunter+24, bar (4 parameters) + circular-speed scale, DR4 Miras, frame fixed, regular grid, symmetrised chi2, v_c scale free,
+-30% potential-bar prior (dr4_h24_bar4_vc_search.py; chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy), chain medians:
Omega_b 32.914 (31.71-34.04), phi_b 24.05 deg, S 1.174, bar_frac 1.066, v_c scale 1.026 (1.017-1.036) -> v_c(R0 = 8.178) = 234.8 km/s.
The whole potential is multiplied by vc_scale^2 (AGAMA scale [vc^2, 1]), as in the Mira fit.
(1) Kawata et al. (2021) figures (kawata2021_action_space_resonances_gaia_dr4.py recipe; same DR4 sample, 9,341,111 stars, radius
    weighted) with actions and frequencies in this model's azimuthally averaged potential and resonance bands at Omega_b = 32.914.
    Moving groups placed from the DR4 stars within 300 pc of the Sun in velocity boxes: Sirius v_phi 245-265, -30 < v_R < 0 (Khalil
    et al. 2024: the Sirius peak at v_R = -12, v_phi 250-260); Hercules v_phi 160-205, 20 < v_R < 100 (the outward excess in our DR4
    maps). Median and 16-84% of (L_z, J_R) / L_z,0.
(2) Local fractional v_R asymmetry A(v_phi) at the Sun by backward integration (cold Chiba et al. disc DF), constant and slowing bar,
    against DR4 within 300 pc.
Usage: python adopted_vc_rescaled_model_disc_resonances.py [--actions] [--local] [--plot]
Output: $MIRA_DR4_RUNS/kawata2021_action_space/sample_hunter24_vcfit.npz; results/adopted_vc_rescaled_model_disc_resonances.{json,txt};
        figures/kawata2021_style_*_gaia_dr4_hunter24_vc_rescaled_adopted_model.png, figures/adopted_vc_rescaled_model_local_vR_asymmetry_vs_gaia_dr4.png
"""
import argparse
import json

import numpy as np
import agama
from scipy.ndimage import gaussian_filter

import steady_state_likelihood as ssl
import resonance_check_gaia_dr4 as rc
import solar_neighbourhood_resonances_test_particles as tp
import kawata2021_action_space_resonances_gaia_dr4 as K
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP

agama.setUnits(mass=1, length=1, velocity=1)
CHAIN = RESULTS_DIR / "gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30" / "chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy"
R0 = tp.R0
BOXES = {"Sirius": dict(vphi=(245, 265), vR=(-30, 0)), "Hercules": dict(vphi=(160, 205), vR=(20, 100))}
OUTJSON = RESULTS_DIR / "adopted_vc_rescaled_model_disc_resonances.json"


def model():
    m = np.median(np.load(CHAIN), 0)
    return dict(Omega=float(m[0]), phi_b=float(m[1]), S=float(m[2]), f=float(m[3]), vc=float(m[4]))


def axi_scaled(vc):
    return agama.Potential(potential=rc.axi(rc.MODELS["hunter24"]), scale=[vc ** 2, 1.0])


def actions():
    M = model()
    z = np.load(K.OUT / "sample.npz")
    xv = z["xv"].astype(float)
    pot = axi_scaled(M["vc"])
    act, fr = agama.ActionFinder(pot)(xv, actions=True, frequencies=True)
    vc0 = float(np.sqrt(-R0 * pot.force([R0, 0, 0])[0]))
    np.savez(K.OUT / "sample_hunter24_vcfit.npz", Jr=act[:, 0], Jz=act[:, 1], Lz=-act[:, 2], OmR=fr[:, 0], Omphi=-fr[:, 2], vc0=vc0, **M)
    print(f"actions for {len(xv):,} stars in the v_c-rescaled Hunter+24 potential (v_c(R0) {vc0:.1f})", flush=True)


def group_positions(xv, Lz0, Lz, Jr):
    x, y, zz = xv[:, 0], xv[:, 1], xv[:, 2]
    d = np.sqrt((x + R0) ** 2 + y ** 2 + (zz - rc.Z_SUN) ** 2)
    R = np.hypot(x, y)
    vR = (x * xv[:, 3] + y * xv[:, 4]) / R
    vphi = -(x * xv[:, 4] - y * xv[:, 3]) / R
    out = {}
    for nm, b in BOXES.items():
        m = (d < 0.3) & (vphi > b["vphi"][0]) & (vphi < b["vphi"][1]) & (vR > b["vR"][0]) & (vR < b["vR"][1])
        out[nm] = dict(n=int(m.sum()), Lz=np.percentile(Lz[m] / Lz0, [16, 50, 84]).tolist(), Jr=np.percentile(Jr[m] / Lz0, [16, 50, 84]).tolist())
    return out


def plot_kawata():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    set_style()
    z = np.load(K.OUT / "sample_hunter24_vcfit.npz")
    w = np.load(K.OUT / "sample.npz")["w"]
    xv = np.load(K.OUT / "sample.npz")["xv"]
    M = {k: float(z[k]) for k in ("Omega", "phi_b", "S", "f", "vc")}
    vc0 = float(z["vc0"])
    L0, Om0 = R0 * vc0, vc0 / R0
    Lz, Jr, Jz = z["Lz"] / L0, z["Jr"] / L0, z["Jz"] / L0
    lzb, jrb = np.linspace(0.2, 1.8, 161), np.linspace(0, 0.12, 49)
    jc = 0.5 * (jrb[1:] + jrb[:-1])
    oms = tp.omega_interval("hunter24_vcfit")                         # 16 / 50 / 84 % of the fit (median = M["Omega"])
    lerr = K.resonance_lines_with_error(Lz, Jr, z["Omphi"], z["OmR"], w, lzb, jrb, oms)
    lines = {nm: v[1] for nm, v in lerr.items()}
    grp = group_positions(xv, L0, z["Lz"], z["Jr"])
    summary = dict(model=M, vc_R0=vc0, Lz0=L0, Omega_over_Omega0=M["Omega"] / Om0, groups=grp, bands={}, peaks={})
    gcol = {"Sirius": "#8e44ad", "Hercules": "#e8892b"}
    # L_z - J_R
    fig, ax = plt.subplots(1, 1, figsize=(10, 6.4), layout="constrained")
    H = np.histogram2d(Lz, Jr, bins=(lzb, jrb), weights=w)[0]
    im = ax.imshow(np.ma.masked_less_equal(H / H.max(), 0).T, origin="lower", aspect="auto", cmap="Greys", norm=LogNorm(1e-3, 1),
                   extent=[lzb[0], lzb[-1], jrb[0], jrb[-1]])
    fig.colorbar(im, ax=ax, label="radius-weighted density / max")
    for nm, rv, col in K.RES:
        ok = np.isfinite(lines[nm]) & (jc > 0.02 if nm == "i4:1R" else np.isfinite(lines[nm]))
        ax.plot(lines[nm][ok], jc[ok], "-", color=col, lw=2.0, label=nm)
        oke = ok & np.isfinite(lerr[nm][0]) & np.isfinite(lerr[nm][2])
        ax.fill_betweenx(jc[oke], lerr[nm][2][oke], lerr[nm][0][oke], color=col, alpha=0.22, lw=0)
    for nm, g in grp.items():
        ax.errorbar(g["Lz"][1], g["Jr"][1], xerr=[[g["Lz"][1] - g["Lz"][0]], [g["Lz"][2] - g["Lz"][1]]],
                    yerr=[[g["Jr"][1] - g["Jr"][0]], [g["Jr"][2] - g["Jr"][1]]], fmt="*", ms=16, color=gcol[nm], mec="white", mew=0.8,
                    capsize=3, lw=1.6, label=f"{nm} ({g['n']:,} stars within 300 pc)")
    ax.set(xlabel=r"$L_z / L_{z,0}$", ylabel=r"$J_R / L_{z,0}$", xlim=(0.2, 1.8), ylim=(0, 0.12))
    ax.legend(loc="upper right", fontsize=10, ncol=2)
    ax.set_title(f"Gaia DR4, 4 < R < 12 kpc, radius-weighted; adopted Hunter+24 model ($v_c$ × {M['vc']:.3f}, $v_c(R_0)$ = {vc0:.1f}), "
                 f"$\\Omega_b$ = {M['Omega']:.1f} = {M['Omega'] / Om0:.2f} $\\Omega_0$\nshaded: the resonance at the measured $\\Omega_b$ 16–84% "
                 f"({oms[0]:.1f}–{oms[2]:.1f})", fontsize=12)
    savefig(fig, "kawata2021_style_angular_momentum_radial_action_gaia_dr4_hunter24_vc_rescaled_adopted_model")
    plt.close(fig)
    # L_z KDEs
    grid = np.linspace(0.2, 1.8, 801)
    sels = [("hot: $0.03 < J_R/L_{z,0} < 0.1$", (Jr > 0.03) & (Jr < 0.1), (0.03, 0.1)),
            ("cold: $0.01 < J_R/L_{z,0} < 0.02$", (Jr > 0.01) & (Jr < 0.02), (0.01, 0.02)),
            ("coldest: $J_R/L_{z,0} < 0.01$ (where Sirius lies)", Jr < 0.01, (0.0, 0.01)),
            ("hot and $0.005 < J_z/L_{z,0} < 0.02$", (Jr > 0.03) & (Jr < 0.1) & (Jz > 0.005) & (Jz < 0.02), (0.03, 0.1))]
    fig, ax = plt.subplots(len(sels), 1, figsize=(11, 3.6 * len(sels)), layout="constrained")
    for a, (lab, m, (jlo, jhi)) in zip(ax, sels):
        kde = K.epanechnikov_kde(Lz[m], w[m], grid, 0.03)
        a.plot(grid, kde, color=INK, lw=2.0)
        mb = (jc > jlo) & (jc < jhi)
        bands = {}
        for nm, rv, col in K.RES:
            v = lines[nm][mb]
            v = v[np.isfinite(v)]
            ve = lerr[nm][[0, 2]][:, mb]
            ve = ve[np.isfinite(ve)]
            if len(ve):
                a.axvspan(ve.min(), ve.max(), color=col, alpha=0.10, lw=0)
            if len(v):
                a.axvspan(v.min(), v.max(), color=col, alpha=0.25, lw=0)
                bands[nm] = [float(v.min()), float(v.max())]
                bands[nm + " with Omega_b 16-84%"] = [float(np.min(np.append(ve, v))), float(np.max(np.append(ve, v)))]
        pk = grid[1:-1][(kde[1:-1] > kde[:-2]) & (kde[1:-1] > kde[2:])]
        dp = grid[1:-1][(kde[1:-1] < kde[:-2]) & (kde[1:-1] < kde[2:])]
        summary["bands"][lab], summary["peaks"][lab] = bands, dict(peaks=pk.tolist(), dips=dp.tolist(), n=int(m.sum()))
        for nm, g in grp.items():
            a.axvline(g["Lz"][1], color=gcol[nm], lw=2.0, ls=":")
            a.text(g["Lz"][1], 0.98, f" {nm}", color=gcol[nm], transform=a.get_xaxis_transform(), va="top", fontsize=11)
        a.set(xlim=(0.2, 1.8), xlabel=r"$L_z / L_{z,0}$", ylabel="weighted KDE")
        a.set_title(f"{lab}: {int(m.sum()):,} stars", fontsize=12)
    for nm, rv, col in K.RES:
        ax[0].axvspan(np.nan, np.nan, color=col, alpha=0.25, label=nm)
    ax[0].legend(loc="upper right", ncol=3, fontsize=10)
    fig.suptitle(f"As Kawata et al. (2021) Figs. 6–7: Gaia DR4 with the adopted Hunter+24 model ($v_c$ × {M['vc']:.3f}), "
                 f"$\\Omega_b$ = {M['Omega']:.1f} km s$^{{-1}}$ kpc$^{{-1}}$; dotted: median $L_z$ of the Sirius and Hercules stars within 300 pc\n"
                 f"dark: resonance band over the $J_R$ range at the median $\\Omega_b$; light: extended by the measured $\\Omega_b$ 16–84% "
                 f"({oms[0]:.1f}–{oms[2]:.1f})", fontsize=13)
    savefig(fig, "kawata2021_style_angular_momentum_distribution_gaia_dr4_hunter24_vc_rescaled_adopted_model")
    plt.close(fig)
    prev = json.load(open(OUTJSON)) if OUTJSON.exists() else {}
    prev["kawata"] = summary
    json.dump(prev, open(OUTJSON, "w"), indent=1)
    return summary


def local():
    """A(v_phi) at the Sun, backward integration, constant and slowing bar, for the adopted model."""
    M = model()
    F = ssl.family_files("mw")
    axi = axi_scaled(M["vc"])
    q = M["vc"] ** 2
    diff = agama.Potential(agama.Potential(file=str(F["baryon_full"]), scale=[q * M["f"] * M["S"], M["S"]]),
                           agama.Potential(file=str(F["baryon_axi"]), scale=[-q * M["f"] * M["S"], M["S"]]))
    bar = agama.Potential(type="CylSpline", potential=diff, mmax=8, symmetry="triaxial", **ssl.NBODY_GRID)
    cold = agama.DistributionFunction(type="QuasiIsothermal", potential=axi, Sigma0=1.0, Rdisk=2.5, Hdisk=0.3, sigmar0=40.0 * np.e, Rsigmar=R0)
    af = agama.ActionFinder(axi)
    vr, vp = np.arange(-150, 150.01, 3.0), np.arange(100, 350.01, 3.0)
    VR, VP = np.meshgrid(vr, vp, indexing="ij")
    off = np.array([-0.75, 0.75])
    oR, oP = np.meshgrid(off, off, indexing="ij")
    vRa = (VR.ravel()[:, None] + oR.ravel()[None, :]).ravel()
    vPa = (VP.ravel()[:, None] + oP.ravel()[None, :]).ravel()
    psi = -np.radians(M["phi_b"])
    c, s = np.cos(psi), np.sin(psi)
    n = len(vRa)
    ic = np.column_stack([np.full(n, R0 * c), np.full(n, R0 * s), np.zeros(n), vRa * c - vPa * s, vRa * s + vPa * c, np.zeros(n)])
    C = np.load(P.CACHE)
    e = (np.append(vr - 1.5, vr[-1] + 1.5), np.append(vp - 1.5, vp[-1] + 1.5))

    def prof(nn):
        A = P.frac_asym_profile(nn)
        tot = nn.sum(0)
        return np.where(tot > 0.02 * tot.max(), gaussian_filter(np.nan_to_num(A), 1), np.nan)
    Ad = prof(np.histogram2d(C["loc_vR"], C["loc_vphi"], bins=e)[0])
    out = {"vphi": vp.tolist(), "data": Ad.tolist()}
    win = (vp > 130) & (vp < 300)
    for h in ("constant", "slowing"):
        Hh = tp.history_tables(M["Omega"], h)
        bar_t = agama.Potential(potential=bar, rotation=np.column_stack([Hh["ts"], Hh["alpha"]]),
                                scale=np.column_stack([Hh["ts"], Hh["beta"] * Hh["L"], Hh["L"]]))
        pot = agama.Potential(axi, bar_t)
        o = agama.orbit(potential=pot, ic=ic, timestart=Hh["tf"], time=-Hh["tf"], trajsize=2, accuracy=tp.ACC, **ssl.ORBIT_KW)
        f = cold(af(np.stack([x[-1] for x in o[:, 1]]), actions=True)).reshape(-1, 4).mean(1).reshape(VR.shape)
        Am = prof(f)
        ok = win & np.isfinite(Am) & np.isfinite(Ad)
        out[h] = dict(profile=Am.tolist(), A_hercules=float(np.nanmean(Am[(vp > 140) & (vp < 210)])),
                      A_sirius_horn=float(np.nanmean(Am[(vp > 240) & (vp < 265)])), corr=float(np.corrcoef(Am[ok], Ad[ok])[0, 1]),
                      peak_vphi=float(vp[np.nanargmax(np.where(vp < 230, Am, -9))]))
        print(f"adopted model, {h}: A_Hercules {out[h]['A_hercules']:+.3f}, A_Sirius/Horn {out[h]['A_sirius_horn']:+.3f}, correlation "
              f"{out[h]['corr']:+.2f}, peak (v_phi < 230) at {out[h]['peak_vphi']:.0f} km/s", flush=True)
    out["data_summary"] = dict(A_hercules=float(np.nanmean(Ad[(vp > 140) & (vp < 210)])), A_sirius_horn=float(np.nanmean(Ad[(vp > 240) & (vp < 265)])),
                               peak_vphi=float(vp[np.nanargmax(np.where(vp < 230, Ad, -9))]))
    print(f"DR4: A_Hercules {out['data_summary']['A_hercules']:+.3f}, A_Sirius/Horn {out['data_summary']['A_sirius_horn']:+.3f}, peak at "
          f"{out['data_summary']['peak_vphi']:.0f}", flush=True)
    prev = json.load(open(OUTJSON)) if OUTJSON.exists() else {}
    prev["local"] = out
    json.dump(prev, open(OUTJSON, "w"), indent=1)
    import matplotlib.pyplot as plt
    set_style()
    fig, a = plt.subplots(1, 1, figsize=(10, 5.2), layout="constrained")
    a.plot(vp, Ad, color=INK, lw=2.6, label="Gaia DR4 (300 pc)")
    for h, col, ls in (("constant", BLUE_RAMP[3], ":"), ("slowing", BLUE_RAMP[6], "-")):
        a.plot(vp, out[h]["profile"], ls, color=col, lw=2.0, label=f"adopted model, {h} bar (corr. {out[h]['corr']:+.2f})")
    a.axhline(0, color=INK_2, lw=0.8)
    for nm, b in BOXES.items():
        a.axvspan(*b["vphi"], color={"Sirius": "#8e44ad", "Hercules": "#e8892b"}[nm], alpha=0.12, lw=0)
        a.text(np.mean(b["vphi"]), 0.97, nm, transform=a.get_xaxis_transform(), ha="center", va="top", fontsize=11)
    a.set(xlabel=r"$v_\phi$ [km s$^{-1}$]", ylabel=r"$[n(v_R>0) - n(v_R<0)] / n$", xlim=(100, 340),
          title=f"Local $v_R$ asymmetry: adopted Hunter+24 model ($v_c$ × {M['vc']:.3f}, $\\Omega_b$ = {M['Omega']:.1f}) vs Gaia DR4")
    a.legend(fontsize=10, loc="lower left")
    savefig(fig, "adopted_vc_rescaled_model_local_vR_asymmetry_vs_gaia_dr4")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--actions", action="store_true")
    ap.add_argument("--local", action="store_true")
    ap.add_argument("--plot", action="store_true")
    a = ap.parse_args()
    if a.actions:
        actions()
    if a.plot:
        s = plot_kawata()
        print(json.dumps({k: s[k] for k in ("vc_R0", "Lz0", "Omega_over_Omega0", "groups")}, indent=1))
        for lab, b in s["bands"].items():
            print(lab, "| bands:", {k: np.round(v, 3).tolist() for k, v in b.items()}, "| peaks:", np.round(s["peaks"][lab]["peaks"], 3).tolist(),
                  "| dips:", np.round(s["peaks"][lab]["dips"], 3).tolist())
    if a.local:
        local()


if __name__ == "__main__":
    main()
