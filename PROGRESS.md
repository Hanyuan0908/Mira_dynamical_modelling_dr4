# Progress log

Mock tests of the steady-state bar-potential method for Gaia DR4 Miras. Each entry lists what
was done, the scripts that reproduce it (run from the repo root with the `astro312` env), the
figures, and the key numbers.

## Conventions

- **Frame:** astropy-default Galactocentric axes. The Sun is at x = −R0, y points to l = 90°,
  z points to the NGP. The disc rotates clockwise seen from +z (L_z < 0).
  v_φ is quoted positive along rotation, i.e. v_φ = −(x v_y − y v_x)/R.
- **Sun:** R0 = 8.122 kpc, z☉ = 20.8 pc, v☉ = (12.9, 245.6, 7.78) km/s, as set in
  `scripts/common.py` (the DR3 Mira catalogue uses the same values).
- **Bar:** MW-like angle of 27° to the Sun–GC line, near end at l > 0 (y > 0).
- **Galactic coordinates:** AGAMA `getGalacticFromGalactocentric` and its inverse
  (`scripts/observe.py`). Proper motions are in mas/yr.

## Data products (not in git)

| File | Made by | Content |
|---|---|---|
| `data/gaia_dr3_lpv_mira.csv` | copied from `~/Desktop/PhD_projects/spectroscopic_catalogues/` | 55,074 DR3 Miras with PL distances, x/y/z, periods, ages |
| `mock/halo_18/{snapdir,groups}_127/` | Auriga public release (Globus) | Au18 `Original/4` z = 0 snapshot and Subfind catalogue |
| `mock/au18_stars_mwframe.hdf5` | `scripts/prepare_au18_mwframe.py` | 2.05M Au18 star particles within r < 50 kpc in the MW-like frame; transformation stored in the attributes |
| `mock/mock_perfect_R8_N50k.hdf5` | `scripts/make_mock_perfect.py` | Test 1 mock: 50k stars, R < 8 kpc, true 6D + error-free observables |
| `mock/au18_potential/{dm,stars,gas,bh}.ini` | `scripts/build_au18_potential.py` | Au18 ground-truth potential (AGAMA coefficient files, MW-like frame) |
| `mock/Nbody/t_t0_7` | provided by you (NEMO format) | isolated barred N-body galaxy, t = 7 (6.84 Gyr): disc, bulge, DM; includes the simulation's potential and accelerations |
| `mock/nbody_{stars,dm}_mwframe.hdf5` | `scripts/prepare_nbody_mwframe.py` | N-body particles in the MW-like frame (comp 0 disc, 1 bulge, 2 DM), with pot_sim and acc_sim |
| `mock/nbody_potential/{dm,dm_spherical,bulge,disc}.ini` | `scripts/build_nbody_potential.py` | N-body ground-truth potential |
| `mock/nbody_mock_perfect_R8_N50k.hdf5` | `scripts/make_mock_perfect.py --galaxy nbody` | N-body Test 1 mock: 50k stars (40,023 disc, 9,977 bulge), R < 8 kpc |
| `mock/au18_potential/Au18_{full,axi,baryon_full,baryon_axi}.ini` | `scripts/potential_family.py` | ground truth, axisymmetric part, full and axisymmetrised baryons, for the trial-potential family |
| `~/Desktop/PhD_projects/spectroscopic_catalogues/GaiaDR4/gaiadr4_vari_long_period_variable.fits` | ESA bulk download, converted by `python_script/mira_lc/scripts/dr4_parquet_to_fits.py` (README alongside) | Gaia DR4 LPV catalogue: 4,437,454 sources, 46 columns, no astrometry yet (2026-12-02) |
| `~/Desktop/PhD_projects/spectroscopic_catalogues/GaiaDR4/gaiadr4_lpv_2mass_psc.fits` (+ `2mass_crossmatch_chunks/`) | `scripts/fetch_dr4_lpv_2mass.py fetch` then `merge` | 2MASS J, H, Ks, errors, ph_qual, j_date for the DR4 LPVs via DR3 best neighbours (2026-12-02) |
| `~/Desktop/PhD_projects/spectroscopic_catalogues/GaiaDR4/gaiadr4_lpv_photometry_flags.fits` | `mira_lc` DR4 fetch (merged from its CSV chunks, 2026-12-02 14:48) | DR4 all-source photometry for all 4,437,454 LPVs: G/BP/RP means, flux_over_error, n_obs, bp_rp, blending counts, has_* flags; read by `dr4_photometry()` |
| `data/gaia_dr4_galactic_field_orich_mira_rv_6d.csv` | `scripts/dr4_orich_mira_rv_6d_phase_space.py 6d` | 30,093 field O-rich candidates with a valid DR4 RV: astrometry, RV (raw and maser-offset-corrected), external_apparent_grvs, ZS23 distance, x y z R φ, v_x v_y v_z v_R v_φ (2026-12-02) |
| `data/gaia_dr4_lalpv_zhang2024_selection.csv` | `scripts/zhang2024_lalpv_selection_dr3_vs_dr4.py` | 602,174 DR4 LPVs passing the Zhang+24 LA-LPV cuts (no YSO / gal_contam cut): dominant period, σ_logP, G semi-amplitude, score_lpv, chemical_type, 2MASS, W_JKs, M, σ_M, DM, d_PL (2026-12-02) |
| `data/gaia_dr4_lalpv_improved_selection_zhang24_relation.csv` | `scripts/dr4_lalpv_improved_selection_and_pl_recalibration.py final` | 257,593 field DR4 LA-LPVs: tier (1 OSARG, 2 LSP), Zhang+24 distances, DR4 astrometry, valid-RV flag (2026-12-02) |
| `data/gaia_dr4_lalpv_final_distances_and_6d.csv` | `scripts/dr4_lalpv_distance_error_model_for_pipeline.py final` | 257,593 field DR4 LA-LPVs: tier, d_final (adopted), d_zhang24, PMs, RV, has_6d (196,114), x..vz, R (2026-12-02) |
| `data/dr4_lalpv_pipeline_distance_error_model.json` | same | adopted relation and the pipeline distance-error mixture (as measured / corrected) per tier (2026-12-02) |
| `data/dr4_lalpv_final_relation_distance_error_fits_and_injection.csv` | same | every mixture fit per PL-distance slice: data and injections (2026-12-02) |
| `data/gaia_dr4_mira_6d_mira_lc_vlos_v1_sanders2023_mw_relation.csv` | `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py --relation mw` | as the v1 table, distances from the Sanders (2023) Milky Way relation (2026-12-03) |
| **`data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv`** (+ `_README.md`) | `scripts/make_final_mira_6d_catalogue.py` (default `--relation lmc686`) | ADOPTED FINAL Mira catalogue (Decision (user) 2026-12-03 evening): 52,665 reliable stars of mira_lc release v2, distances from our LMC W = Ks − 0.686 (J − Ks) relation with its LMC scatter as errors, Galactocentric Cartesian + cylindrical 6D, flags in_galactic_6d_sample (49,373) and logp_gt_2p6 |
| `data/gaia_dr4_mira_6d_mira_lc_vlos_v2_lmc_wesenheit0686_relation.csv` | `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py` (default since 2026-12-03 evening) | the maps' 6D table with the 0.686 relation (same 6D values as the adopted catalogue) |
| `data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv` (+ `_README.md`; superseded) | `scripts/make_final_mira_6d_catalogue.py` | FINAL Mira catalogue: 52,665 reliable stars of mira_lc release v2, Sanders (2023) MW distances with errors, Galactocentric Cartesian and cylindrical positions and velocities; `in_galactic_6d_sample` 49,371 (2026-12-03) |
| `data/gaia_dr4_mira_6d_mira_lc_vlos_v2_sanders2023_mw_relation.csv` | `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py` (default) | the maps' 6D table from release v2 (same 6D values as the final catalogue) (2026-12-03) |
| `data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation_velocity_errors_mc.csv` | `scripts/dr4_mira_kinematic_maps_deconvolved_zhang2024.py` | per-star Monte Carlo errors of v_R, v_φ, v_z (100 draws of dm, pmra, pmdec, v0) for all 49,373 Galactic 6D Miras (2026-12-03) |
| `data/gaia_dr3_nearby_stars_200pc_random_sample.csv` | `scripts/plot_mira_location_in_gaia_cmd.py fetch` | 44,355 random Gaia DR3 stars within 200 pc (source_id, G, BP−RP, parallax) for HR-diagram backgrounds (2026-12-03) |
| `data/sfd_dust_maps/SFD_dust_4096_{ngp,sgp}.fits` | same (from github.com/kbarbary/sfddata) | Schlegel, Finkbeiner & Davis (1998) E(B−V) maps; read with `dustmaps.sfd.SFDQuery(map_dir=...)` (2026-12-03) |
| `data/gaia_edr3_bailer_jones_distances_for_dr4_miras.csv` | `scripts/test_mira_pl_relation_vs_bailer_jones_distances.py fetch` | Bailer-Jones (2021) EDR3 geometric / photogeometric distances and EDR3 astrometry for the 52,665 final-catalogue Miras (2026-12-03) |
| `data/gaia_dr4_mira_6d_mira_lc_vlos_v1.csv` | `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py` (default) | 48,859 Miras with full 6D from the mira_lc RV release v1 (2026-12-03); same columns as the v0 table |
| `data/gaia_dr4_mira_6d_mira_lc_vlos_v0_20261203_1324.csv` | `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py` | 45,997 Miras with full 6D: mira_lc V0 (snapshot 2026-12-03 13:24), ZS23 W_KJK distance (DR4 period), DR4 PMs, x..vz, vR, vphi; Gaia RV versions where valid (2026-12-03) |
| `data/gaia_dr4_large_amplitude_mira_candidates_delta_g_0.3.csv` | `scripts/make_dr4_large_amplitude_mira_candidate_catalogue.py` | 112,625 DR4 Mira candidates (ΔG ≥ 0.3): ids, positions, region, period, ΔG, chemical_type, 2MASS, Gaia–2MASS class, ZS23 distance, astrometry, Gaia RV, flags for the field O-rich table / DR3 Mira catalogue / mira_lc V0 / our 6D table (2026-12-03) |
| `data/ogle3_lmc_lpv_remarks/remarks.txt` | downloaded 2026-12-02 from https://www.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/lpv/ | OGLE-III LMC LPV remarks (Soszyński et al. 2009): 6,951 LSP flags, ECL/ELL, RCB |
| `data/gaia_dr4_galactic_field_orich_mira_candidates.csv` | `scripts/select_galactic_field_orich_miras_gaia_2mass.py field` | Galactic field O-rich Mira candidates (ΔG ≥ 0.3, ΔW < 0.8): source_id, DR3 id, l, b, period, ΔG, 2MASS, model BP/RP, ZS23 W_KJK distance, x, y, z, R. Rewritten on every run; full sky since 2026-12-02 18:55 (69,080 rows) |

Small numeric results (tracked): `results/au18_ground_truth.json` (pattern speed, resonances, bar),
`results/au18_potential_checks.json` (potential benchmarks).

---

## 2026-10-26 — DR3 Mira overview

- Scripts: `scripts/plot_dr3_mira_period_vs_R.py`, `scripts/plot_dr3_mira_spatial_period_bins.py`
- Figures: [P(period | R)](figures/dr3_mira_period_vs_R.png),
  [x–y / x–z maps in 5 period bins](figures/dr3_mira_spatial_period_bins.png)
- Results:
  - The median period is ≈ 270 d at R < 1 kpc, rises to ≈ 320–325 d at R ≈ 4–9 kpc,
    then falls slowly outward. The bar/bulge has relatively more short-period (old) Miras.
  - Short-period bins (median age 10.5 Gyr) are thick and round. The long-period bin
    (5.2 Gyr) is thin and disc-like.
  - The selection is visible in the maps. There are streaks along lines of sight from the
    PL-distance errors (median σ_d ≈ 1 kpc), an extinction gap at z ≈ 0 towards the GC, and
    a sparse far side.
  - Only 3,284 of the stars have DR3 radial velocities.

## 2026-10-26 — Au18 preparation (bar placed at the MW angle)

- Scripts: `scripts/auriga.py` (reader and frame utilities), `scripts/prepare_au18_mwframe.py`,
  `scripts/plot_au18_density.py`
- Figures: [m = 2 Fourier profile](figures/au18_bar_fourier.png),
  [face-on / edge-on stellar density](figures/au18_stellar_density_mwframe.png)
- Results:
  - M200 = 1.22×10¹² M☉ and R200 = 225 kpc. The stellar centre agrees with SubhaloPos to
    about 10 pc.
  - Mean v_φ ≈ 245 km/s at R = 8 kpc (|z| < 0.5 kpc), so Au18 is MW-like.
  - Bar: A2_max = 0.36 at R = 1.4 kpc; half-length R_bar = 5.75 kpc (where A2 falls to half
    its peak). The phase is rotated from 40.1° to −27.0° and stays flat out to R_bar.
    The edge-on view shows a clear boxy/peanut bulge.
  - Peak memory was about 1 GB.

## 2026-10-26 — Au18 face-on kinematics

- Script: `scripts/plot_au18_velocity_maps.py`
- Figure: [⟨v_R⟩, ⟨v_φ⟩, ⟨v_φ⟩ − azimuthal mean](figures/au18_velocity_maps_faceon.png)
  (|z| < 1 kpc, mass-weighted, 200 pc pixels)
- Results:
  - ⟨v_R⟩ shows a clean quadrupole of about ±40 km/s inside R ≈ 4 kpc. Its zero lines lie
    along the bar's major and minor axes, with the signs expected for bar-aligned orbits in
    clockwise rotation.
  - The non-axisymmetric part of v_φ is a quadrupole of about ±50 km/s, rotated 45° from the
    v_R one: stars are faster along the minor axis and slower along the major axis.
  - Outside the bar (R ≈ 6–10 kpc) there is a weaker v_R pattern of about ±20–30 km/s,
    probably from spirals or lopsidedness. It is not steady in the bar frame.

## 2026-10-26 — Distance-error test (frame and transform validation)

- Scripts: `scripts/observe.py`, `scripts/plot_au18_vR_distance_error.py`
- Figure: [⟨v_R⟩ true vs with σ_d/d = 0.2](figures/au18_vR_distance_error.png)
- Validation:
  - AGAMA agrees with astropy to < 3″ in position, < 10⁻⁴ mas/yr in proper motion and
    10⁻¹² km/s in v_los.
  - A noise-free round trip returns the input to 6×10⁻¹².
- Results (m = 2 part of ⟨v_R⟩, |z| < 1 kpc, 1 < R < 4 kpc):

  | | amplitude | position angle of the zero-v_R line |
  |---|---|---|
  | true | 34.9 km/s | −24.7° (bar axis −27°) |
  | σ_d/d = 0.2 | 43.6 km/s | −6.6° |

  - Distance errors slide stars along their line of sight. This changes their azimuth, so
    rotation leaks into v_R: v_R,obs ≈ v_φ sin(φ_obs − φ_true).
  - The result is a fake quadrupole aligned with the Sun–GC line, with the same signs as the
    bar's real one. The two add, so the inferred bar angle is pulled towards 0°.
  - **Implication:** the steady-state comparison must forward-model the errors. One option is
    to integrate, re-observe the evolved sample with the same noise and compare in
    observable space.

## 2026-10-26 — Test 1: perfect mock (no errors, no selection)

- Scripts: `scripts/make_mock_perfect.py` (default N = 50,000, R < 8 kpc, seed 2026),
  `scripts/plot_mock_overview.py mock/mock_perfect_R8_N50k.hdf5`
- Figure: [counts x–y / x–z, ⟨v_R⟩, ⟨v_φ⟩](figures/mock_perfect_R8_N50k_overview.png)
- Mock:
  - 50,000 of the 1.48M Au18 star particles with cylindrical R < 8 kpc, drawn uniformly by
    number. No z cut: 21.8% have |z| > 1 kpc and 4.0% have |z| > 3 kpc.
  - Heliocentric distances run from 0.39 to 48 kpc.
- Results:
  - The bar and boxy/peanut bulge are visible in the counts.
  - The v_R quadrupole survives the down-sampling: amplitude 33.8 ± 1.2 km/s, angle
    −24.0 ± 1.0° (200 bootstrap resamples). The full particle set gives 34.9 km/s and −24.7°.
  - Per-pixel noise is ≈ ±30 km/s in the outer disc (500 pc pixels).
- Status: catalogue ready. **Next:** integrate in the true and trial potentials and define the
  stationarity statistic.

## 2026-10-26 — Au18 ground-truth potential and pattern speed

- Scripts: `scripts/build_au18_potential.py`, `scripts/measure_au18_pattern_speed.py`,
  `scripts/check_au18_potential.py`
- Figures:
  [stellar density check](figures/au18_potential_density_check.png),
  [rotation curve and asymmetric drift](figures/au18_rotation_curve_check.png),
  [pattern speed and resonances](figures/au18_pattern_speed.png),
  [AGAMA vs Arepo potential](figures/au18_potential_vs_arepo.png)
- **Potential.** AGAMA, units Msun–kpc–km/s, built in the MW-like frame (bar at −27°).

  | component | expansion | hyperparameters | where they come from |
  |---|---|---|---|
  | DM (7.19M particles, r < 500 kpc; no low-res particles inside) | Multipole, `symmetry='spherical'` | `gridSizeR=25, rmin=0.1, rmax=500` | AGAMA `py/example_gizmo_snapshot.py` (FIRE zoom: rmin 0.1, rmax 400–500, default gridSizeR) |
  | stars (2.05M, wind excluded) | CylSpline, `symmetry='none'` | `mmax=8, gridSizeR=30, gridSizez=30, Rmin=0.15, Rmax=50, zmin=0.1, zmax=50` | your `Nexus/get_potential*.py` (30×25, Rmin 0.15, zmin 0.1, Rmax 50, zmax 20, mmax 8); zmax raised to Rmax (see below) |
  | gas (309k cells inside the grid, 2.3×10¹⁰ M☉) | CylSpline, `symmetry='none'` | same as stars | same |
  | central BH (1.38×10⁸ M☉, 41 pc off-centre) | Plummer | `scaleRadius=0.369` kpc (level-4 softening) | added for completeness; contributes 8.6 km/s to v_c at 8 kpc |

  - CylSpline ignores mass outside its grid, and 2.9×10¹¹ M☉ of hot halo gas lies outside it.
    With zmax = Rmax the grid contains the whole sphere r < 50 kpc, so the excluded gas is
    roughly spherical. Its contribution to v_c² at 8 kpc is −1.3 (km/s)², which is negligible.
  - At R = 8 kpc, v_c = 258.5 km/s: DM 181.5, stars 182.5, gas 21.7, BH 8.6 km/s.
  - Bug fixed: AGAMA's `export()` does not store the parameters of analytic potentials.
    `bh.ini` is now written by hand, and the build asserts that every reloaded file reproduces
    its potential.
- **Benchmarks** (`results/au18_potential_checks.json`):
  1. Stellar density implied by the potential vs the particles:
     - face-on median ratio 0.998;
     - 68% of pixels within 0.03 dex (the scatter is Poisson noise);
     - Σ(R) agrees within −3% / +5% over 0.5–15 kpc;
     - ρ(z) at R = 2, 5 and 8 kpc agrees;
     - bar A2 peak 0.355 vs 0.357, phase −26.8° in both.
  2. Rotation curve: the stellar ⟨v_φ⟩ predicted by the Jeans equation from the potential's
     v_c (using measured σ_R, σ_φ, ν and ∂⟨v_R v_z⟩/∂z, |z| < 0.5 kpc) matches the measured
     ⟨v_φ⟩ with median offset −0.1% and rms 1.0% for R_bar < R < 15 kpc.
     - It also holds down to R ≈ 3 kpc.
     - Asymmetric drift at 8 kpc is 13.5 km/s.
     - Gas rotates 1.6% below v_c, consistent with pressure support.
  3. Extra check: the AGAMA potential at the star particles vs the potential Arepo stored for
     them (up to a constant).
     - At r ≲ 2 kpc AGAMA is deeper by up to 1.5×10⁴ (km/s)². This is Arepo's gravitational
       softening (ε ≈ 0.37 kpc); the AGAMA potential is unsoftened.
     - At 3–20 kpc the residual is within ±1000 (km/s)², against a potential range of 2×10⁵.
     - The face-on residual shows an **m = 2 pattern aligned with the bar** (see caveat 1)
       plus a uniform gradient (external tidal field).
- **Pattern speed** (`results/au18_ground_truth.json`):
  - Method: the Dehnen, Semczuk & Schönrich (2023) Fourier method from
    `python_script/patternSpeed-main`, used as in `get_bar_property_ForSingleSnapshot.py`.
    The disc is mirrored to rotate anticlockwise; input is kpc and km/s, output km/s/kpc.
    NumPy 2 removed `np.asfarray`, so the wrapper adds a one-line shim instead of editing the
    package.
  - **Ω_p = 36.27 ± 0.36 km/s/kpc**, using the automatic bar region 0.45–3.70 kpc.
    Fixed radial ranges give 36.13–36.26. In the MW-like frame the bar rotates clockwise:
    φ_bar(t) = −27° − Ω_p t.
  - Resonances: corotation at R_CR = 7.19 kpc, OLR at 11.67 kpc, ILRs at 0.80 and 2.15 kpc.
    R_CR / R_bar = 1.25, a fast bar like the MW's.
- **Caveats for the mock tests:**
  1. *Spherical DM drops the halo's bar response.* A non-spherical DM Multipole (lmax = 8,
     symmetry none) has an m = 2 potential aligned with the stellar bar, at 10–20% of the
     stellar m = 2 amplitude for R = 1–6 kpc (27% at 8 kpc).
     - The spherical-DM ground truth therefore underestimates the non-axisymmetric force the
       stars actually feel.
     - Option: use a non-spherical DM Multipole as the ground truth, or treat the DM's m = 2
       as part of the "bar" when rescaling.
  2. *Softening.* Inside r ≲ 2 kpc the unsoftened AGAMA potential is deeper than the softened
     one the particles moved in. The innermost region may look non-stationary in the null test.
  3. An older script, `get_bar_property_ForSingleSnapshot.py`, multiplies Ω by 0.98. That
     factor is not applied here, because kpc and km/s inputs already give km/s/kpc.

## 2026-10-26 — Trial-potential family (bar strength, length, pattern speed)

- Scripts: `scripts/potential_family.py` (`make_potential`, `to_bar_frame`; run it to build the
  .ini files), `scripts/test_potential_family.py`
- Figure: [potential family checks](figures/potential_family_check.png);
  numbers in `results/potential_family_checks.json`
- Construction: follows `make_potential()` in `python_script/oCen_bar`.
  - The axisymmetrised baryonic potential is rebuilt as a CylSpline from stars + gas with
    `symmetry='axisymmetric'` on the same grid.
  - It is subtracted through a copy with `scale=[-1, 1]`; AGAMA has no `-` operator for
    potentials.

  ```python
  pot = agama.Potential(pot_axi,                                            # DM + BH + axisym. baryons
          agama.Potential(file=Au18_baryon_full.ini, scale=[A, S], rotation=[[0, phi0], [1, phi0 + Omega_b]]),
          agama.Potential(file=Au18_baryon_axi.ini,  scale=[-A, S]))       # A = bar_frac * S
  ```

  - `scale` gives Φ → (A/S) Φ(x/S). With A = bar_frac·S (as in oCen_bar), bar_frac sets the bar
    amplitude and S its length.
  - `rotation` turns the bar by ψ = φ0 + Ω_b t, anticlockwise for Ω_b > 0.
  - Truth: bar_frac = 1, S = 1, Ω_b = −36.27 km/s/kpc (clockwise in the MW-like frame).
  - Time unit: kpc/(km/s) = 0.978 Gyr.
  - Time-dependent tables (bartime, phi_b, bar_frac(t), S(t)) are supported as in oCen_bar.
  - DM stays spherical for now, so the m ≠ 0 part comes only from stars and gas.
- Checks (all pass):
  - bar_frac = S = 1 reproduces `Au18_full.ini` to 4×10⁻¹⁶ at t = 0, and the rotated truth at
    t > 0.
  - v_c changes by ≤ 3×10⁻⁴ for bar_frac ∈ {0, 0.5, 2} and S ∈ {0.8, 1.25}.
  - bar_frac = 0 is axisymmetric to 6×10⁻¹¹ (km/s)².
  - The non-axisymmetric part equals bar_frac·Φ_nonaxi(x/S) to 2×10⁻¹⁴.
  - The m = 2 phase follows −27° + Ω_b t to 10⁻¹³ deg.
  - Orbits integrated in `make_potential` (inertial frame) and mapped with `to_bar_frame` match
    `agama.orbit(static, Omega=Omega_b)` to 3×10⁻⁵ kpc and 0.008 km/s after 0.49 Gyr.
- Conventions confirmed for later steps:
  - `agama.orbit(..., Omega=...)` takes and returns *inertial* velocities expressed along the
    rotating axes, not velocities relative to the rotating frame.
  - `export()` of a composite loses the parameters of analytic components (the Plummer BH).
    The `Au18_*.ini` files are therefore written by concatenating the component files.

## 2026-10-27 — Orbit-integration cost and fast-potential benchmark

- Scripts: `scripts/time_orbit_integration.py`; `scripts/benchmark_fast_potential.py`
  (5000 random mock stars). `make_static_fast()` was added to `scripts/potential_family.py`.
  It re-expands the barred baryons into one CylSpline with a chosen mmax and symmetry, for
  integration in the bar frame with `Omega=Omega_b`.
- Results: `results/orbit_timing.json`, `results/fast_potential_benchmark.json`.
  Machine: Apple M5 Pro, 15 cores (about 13 busy), AGAMA OpenMP.
- **Full run:** all 50k mock stars for 1 Gyr in the true potential (`make_potential` with
  `rotation=`, inertial frame, accuracy 10⁻⁸, snapshots every 10 Myr).
  - Wall time 482 s (8.0 min), 104 orbits/s, peak memory 0.29 GB.
  - Jacobi integral |ΔE_J/E_J|: median 2×10⁻⁷, 99th percentile 1.5×10⁻⁶. One orbit reached
    4×10⁻², probably a close pass by the central black hole.
- **Speed vs accuracy** (5000 random stars, 1 Gyr, projected to 50k; the map change is the rms
  over 1 kpc face-on pixels of ⟨v_R⟩ after 1 Gyr, relative to the exact run):

  | set-up | 50k × 1 Gyr | force error / bar force (rms) | by R: 0–1, 1–3, 3–6, 6–10 kpc | map change ⟨v_R⟩ |
  |---|---|---|---|---|
  | exact, acc 10⁻⁸ | 8.2 min | — | — | — |
  | exact, acc 10⁻⁷ / 10⁻⁶ (chaos floor) | 5.2 / 3.2 min | — | — | 1.5 / 3.1 km/s |
  | merged, mmax 8, no symmetry, 10⁻⁶ | 1.6 min | 0.13% | 0.2, 0.1, 0.1, 0.2% | 4.4 km/s |
  | merged, mmax 8, "reflection", 10⁻⁶ | 1.6 min | 0.13% | same | 4.4 km/s |
  | merged, **mmax 4**, no symmetry, 10⁻⁶ | 0.8 min | **7%** | 3.5, 6, 12, 9% | 16.5 km/s |
  | merged, mmax 8 / 6, bisymmetric, 10⁻⁶ | 0.8 / 0.6 min | 15% | 9, 11, 26, 27% | 21 / 17 km/s |
  | merged, mmax 4, bisymmetric, 10⁻⁶ / 10⁻⁵ | 0.45 / 0.34 min | 17% | 10, 12, 28, 28% | 20 / 22 km/s |
  | merged, mmax 2, bisymmetric, 10⁻⁵ | 0.21 min | 26% | 14, 25, 38, 33% | 25 km/s |

  - Merging into one CylSpline costs 0.1 s per trial potential and loses nothing at mmax 8.
  - Au18's bar has real m = 6–8 content near its ends: mmax 4 loses 12% of the bar force at
    3–6 kpc.
  - "Bisymmetric" also drops the odd-m and z-asymmetric parts, which at 3–10 kpc are a quarter
    of the bar force.
  - Every set-up faster than 1.6 min changes the evolved kinematic maps by 15–25 km/s rms,
    5–8× the chaos floor. That is comparable to the bar's own v_R quadrupole (about 35 km/s).
  - **Conclusion:** at mmax 8 the merged CylSpline at accuracy 10⁻⁶ gives a 5× speed-up and is
    accurate. Lower mmax buys another factor of 2–4 but makes the potential a different galaxy.
    MCMC needs reductions elsewhere: fewer stars, a shorter integration, an emulator
    (see the chat discussion).

## 2026-10-27 — Test 1: steady-state likelihood, first design and diagnosis

- Scripts:
  - `scripts/steady_state_likelihood.py` (per-star KDE likelihood);
  - `scripts/test1_qmc.py` (truth plus 64 Sobol points in |Ω_b|, φ_b, ln S, ln bar_frac);
  - `scripts/test1_gp_emulator.py`;
  - diagnostics: `scripts/diagnose_pattern_speed_maps.py`, `scripts/diagnose_velocity_distributions.py`,
    `scripts/diagnose_moment_likelihood.py`.
- Figures: [⟨v_R⟩/⟨v_φ⟩ maps, observed vs library](figures/test1_omega_maps.png);
  velocity distributions [along the bar axis](figures/test1_vdist_major_axis.png) and
  [at 45°](figures/test1_vdist_45deg.png).
- Likelihood v1 (per-star KDE):
  - Stars are rotated by the trial bar angle so that the assumed bar lies along x; the
    potential's bar is fixed along x.
  - Orbits run for 1 Gyr in the bar frame; snapshots from 0.25 to 1 Gyr, 4-fold folded, give
    124 samples per orbit (6.2M library points), weighted by 1/τ for the R < 8 kpc cut.
  - log p(v_i|x_i) uses the 1000 nearest library points in position (adaptive), leaving out
    star i's own orbit.
  - Cost: about 1 minute per evaluation (50 s integration, 8 s likelihood).
- Pilot (other parameters at the truth): the integrator-noise floor of logL is about ±12.

  | trial | ΔlogL vs truth |
  |---|---|
  | Ω_b = 45 | −30 |
  | Ω_b = 30 | −1094 |
  | φ_b = 40° | −840 |
  | bar_frac = 1.5 | −1085 |
  | S = 1.3 | **+62** |

- Why the KDE likelihood fails:
  - The maps show Ω_b = 45 clearly weakens the v_R quadrupole (24 vs observed 34 km/s) and
    speeds up v_φ; Ω_b = 30 slows v_φ by 10–20 km/s.
  - The per-star KDE nevertheless barely penalises Ω_b = 45, because regional mismatches
    cancel: 0–2 kpc +355, 2–5 kpc −440, 5–6 kpc +223.
  - In the inner kpc every library is 5–8% hotter than the data in all three components,
    because the unsoftened AGAMA centre is deeper than Arepo's. That dispersion mismatch is worth
    about as much as a 10 km/s error in the mean.
  - Per-star Δlog p has an rms of 1.2, and the 1% most extreme (tail) stars swing the total by
    hundreds.
- Moment χ² on the same libraries (bar-frame cells in R, φ mod π and |z|, data folded like the
  library, errors σ/√N, N ≥ 20): ΔlogL vs truth.

  | likelihood | Ω_b = 45 | Ω_b = 30 |
  |---|---|---|
  | means only | **−195** | **−257** |
  | means + dispersions, all R | −45 | −801 |
  | means + dispersions, R ≥ 1.5 kpc | −138 | −494 |

  χ²/dof at the truth: means 1.24, dispersions about 3.6. The dispersion value is inflated
  because σ/√(2N) underestimates the error for non-Gaussian distributions; bootstrap errors
  are needed.
- **KDE log-likelihood surface from the 55 finished Sobol points**
  ([corner plot](figures/test1_logl_corner.png), `scripts/plot_test1_logl_corner.py`;
  [emulator 1D slices](figures/test1_emulator_slices.png)):
  - φ_b is well recovered: the profile peaks at 26–27° (truth 27°).
  - Ω_b is broadly 33–44 km/s/kpc, with bumps at about 37 and 41.
  - S ≥ 1 is preferred, and bar_frac covers 0.6–1.1 with a second mode near 0.65.
  - Two *evaluated* points beat the truth by much more than the ±12 noise:

    | Ω_b | φ_b | S | bar_frac | logL − truth |
    |---|---|---|---|---|
    | 36.9 | 27.7° | 1.33 | 0.81 | +158 |
    | 43.1 | 29.9° | 1.17 | 1.04 | +123 |

    So this likelihood's maximum is not at the truth: it prefers a longer bar, which is
    weaker or faster. That fits the missing DM bar response, which grows outward.
  - The GP with 55 points is too coarse for detail: leave-one-out rms 330 near the maximum and a
    fitted noise term of about 185. The double peak in Ω and the emulator maximum
    (Ω = 41, +373 above the truth) cannot be trusted.
- **Decision (provisional, superseded by the follow-up below):** the primary likelihood becomes a moment-based χ² on cell means (dispersions only
  with bootstrap errors, and R ≥ 1.5 kpc while the centre is unsoftened). The per-star KDE is kept
  only for comparison. The KDE emulator run was stopped at 56/65 points; its totals are in
  `results/test1_qmc/evals.csv`.

## 2026-10-27 — Switch to an isolated N-body galaxy for first-principle tests

- Why: Au18's ground-truth potential is not the one its stars are in equilibrium with. The
  problems are softening of 0.37 kpc (the inner ~2 kpc is wrong) and missing non-axisymmetric
  DM. Every likelihood is biased by this, which is a generic limitation of hydro simulations.
  The N-body model has better inner resolution and no gas.
  Auriga is kept for later tests of age-dependent selection (hotter vs colder populations).
- Code: `scripts/galaxies.py` is a registry, and the analysis scripts take `--galaxy au18|nbody`:
  `plot_au18_density.py`, `plot_au18_velocity_maps.py`, `plot_au18_vR_distance_error.py`,
  `measure_au18_pattern_speed.py`, `check_au18_potential.py`, `make_mock_perfect.py`.
  "au18" in those file names is historical. New: `scripts/nbody.py` (NEMO reader and units),
  `scripts/prepare_nbody_mwframe.py`, `scripts/build_nbody_potential.py`.
- Snapshot: `mock/Nbody/t_t0_7`.
  - Units are kpc, km/s and G = 1, so the mass unit is 232,508 M☉ and t = 7.0 is 6.84 Gyr.
    The units were checked with the enclosed-mass v_c (218–230 km/s) and the stored
    accelerations.
  - Components are identified by particle mass:

    | component | particles | mass |
    |---|---|---|
    | disc | 1.7M | 5.11×10¹⁰ M☉ |
    | bulge | 0.3M | 1.30×10¹⁰ M☉ |
    | DM | 1.0M | 8.72×10¹¹ M☉ |

  - The file stores the simulation's own Potential and Acceleration per particle (float32).
- MW-like frame (same recipe as Au18):
  - The stellar centre is 1.4 kpc from the mean particle position.
  - The disc spins anticlockwise in the file and was flipped to the MW sense.
  - Bar: A2_max = 0.40 at R = 3.4 kpc; R_bar = 5.00 kpc (A2 half max); phase rotated from 41.6°
    to −27.0°.
  - v_φ = 212 km/s at R = 8 kpc.
  - Figures: [density](figures/nbody_stellar_density_mwframe.png),
    [m = 2 profile](figures/nbody_bar_fourier.png),
    [face-on kinematics](figures/nbody_velocity_maps_faceon.png).
  - The v_R quadrupole is about ±25 km/s in the map and 15.8 km/s in the m = 2 fit, weaker than
    Au18's 34.9 km/s. The outer disc is smooth, with almost no spiral or lopsided pattern.
- Distance-error test ([figure](figures/nbody_vR_distance_error.png)): σ_d/d = 0.2 rotates the
  v_R quadrupole from −25.5° to −6.2° and raises its amplitude from 15.8 to 21.1 km/s, the same
  behaviour as in Au18.
- Potential (`scripts/build_nbody_potential.py`; spheroids as Multipole and the disc as
  CylSpline, as in AGAMA's `py/example_actions_nbody.py`):

  | component | expansion | parameters |
  |---|---|---|
  | DM | Multipole, no symmetry | lmax 8, gridSizeR 30, rmin 0.5, rmax 600 (`dm_spherical.ini`: lmax 0) |
  | bulge | Multipole, no symmetry | lmax 8, gridSizeR 30, rmin 0.03, rmax 20 |
  | disc | CylSpline, no symmetry | mmax 8, gridSizeR 30, gridSizez 30, Rmin 0.1, Rmax 50, zmin 0.05, zmax 50 |

  - rmin ≈ the 0.1% radius and rmax just beyond the outermost particle.
  - lmax 8 is where the AGAMA reference documentation says N-body noise saturates.
  - The disc grid is the Au18/Nexus grid.
  - v_c(8 kpc) = 222 km/s.
- Benchmarks (`scripts/check_au18_potential.py --galaxy nbody`, `results/nbody_potential_checks.json`):
  - Stellar density ([figure](figures/nbody_potential_density_check.png)): face-on median ratio
    1.001 with 0.03 dex Poisson scatter; Σ(R) within −3/+5%; A2 0.402 vs 0.406, phase identical.
  - Rotation curve ([figure](figures/nbody_rotation_curve_check.png)): the Jeans-predicted
    stellar ⟨v_φ⟩ matches the measured one at −0.8% median and 0.9% rms for R > R_bar.
    Asymmetric drift is 10 km/s at 8 kpc.
  - Potential vs the simulation's ([figure](figures/nbody_potential_vs_sim.png)): 400 (km/s)² rms
    over 1–20 kpc, 0.25% of the potential range (Au18: 1700 (km/s)², plus offsets of up to
    1.5×10⁴ in the centre).
  - Forces vs the simulation's accelerations ([figure](figures/nbody_force_check.png)):
    - median error 2% at r = 1–20 kpc and 3% at 0.5–1 kpc; it rises sharply inside 0.5 kpc,
      where the simulation is softened (estimated 0.05–0.1 kpc);
    - bar torque F_φ: simulation = 0.9995 × AGAMA, with binned means equal to ±1%;
    - the AGAMA-on-simulation slope of 0.959 is regression dilution from N-body force noise
      (4% of the variance), not a real deficit;
    - torque shares: disc 78.5%, bulge 14%, DM 3%. Multipole `smoothing` (1 → 0) changes nothing.
- **How non-spherical is the N-body DM halo?** (ad hoc analysis; `dm_axisymmetric.ini` added as
  an alternative component)
  - Non-axisymmetry (the halo's bar response):
    - the DM m = 2 potential is 3–5% of the stellar m = 2 for R = 0.5–6 kpc, roughly aligned with
      the bar but twisted by up to about 26°;
    - it carries 3% of the bar torque;
    - beyond 8 kpc its amplitude is only about 50 (km/s)² with an unrelated phase, i.e. noise;
    - the DM particle density A2 is 0.02 inside 4 kpc (Poisson level about 0.01).
  - Shape: b/a = 0.98–1.00. Slightly oblate: c/a = 0.94 within 5 kpc, 0.96 within 10 kpc,
    0.99 within 100 kpc.
  - Against the simulation's forces:

    | DM symmetry | F_z error, R 2–4 kpc | F_z error, R 6–10 kpc (\|z\| 0.5–1.5) | F_z error, R 6–10 kpc (\|z\| 1.5–3) | bar torque k (sim = k × AGAMA) |
    |---|---|---|---|---|
    | spherical | −0.9% | **−2.5%** | **−2.5%** | 1.029 |
    | axisymmetric | +0.6% | 0.0% | +0.5% | 1.029 |
    | none (current) | +0.8% | 0.0% | +0.5% | 0.9995 |

    DM supplies 17–28% of F_z in the outer disc.
  - Conclusion: a spherical halo underestimates the vertical force in the disc by 2.5%, enough to
    put stars slightly out of vertical equilibrium. An axisymmetric halo is accurate vertically
    but drops the 3% DM share of the bar torque.
- **Decision (2026-10-27, user):** the N-body ground truth uses the **spherical DM halo**
  (`dm_spherical.ini`), because the MW set-up will use a spherical halo. The registry was updated
  (`components = dm_spherical, bulge, disc`) and the checks and resonances rerun.
  - v_c(8 kpc) = 221.6 km/s; the Jeans check and density checks are unchanged.
  - Potential residual vs the simulation: 504 (km/s)² rms.
  - Bar torque: simulation = 1.029 × AGAMA.
  - R_CR = 8.61 kpc.
  - Known, deliberate mismatches with what the stars feel: the vertical force in the outer disc
    is 2.5% low, and the halo's 3% share of the bar torque is missing. Expect bar_frac to come
    out about 3% above 1 and possibly small vertical non-stationarity, a realistic level of
    model mismatch for the MW.
- Pattern speed (Dehnen et al. 2023 method, `results/nbody_ground_truth.json`,
  [figure](figures/nbody_pattern_speed.png)):
  - **Ω_p = 26.02 ± 0.19 km/s/kpc**, using the automatic bar region 0.57–6.28 kpc. Fixed ranges
    give 25.4–25.5.
  - R_CR = 8.63 kpc and OLR = 14.8 kpc. R_CR / R_bar = 1.73 using the A2 half-maximum length, or
    1.37 using the method's bar region: a fairly slow bar.
  - A second snapshot (t_t1) would allow a finite-difference cross-check.
- Basic mock ([overview](figures/nbody_mock_perfect_R8_N50k_overview.png)):
  - 50k random star particles with R < 8 kpc (40,023 disc and 9,977 bulge); no errors and no
    selection; 15.5% have |z| > 1 kpc.
  - The v_R quadrupole is 16.9 ± 1.5 km/s with its zero line at −26.1 ± 3.1°.
  - The weaker bar signal means larger mocks (100–200k) may be needed for the likelihood tests.

## 2026-10-27 — Test 1 on the N-body galaxy: pilot, likelihood choice and global search

- Trial potentials (`scripts/potential_family.py --galaxy nbody`, checks in
  `results/nbody_potential_family_checks.json` and [figure](figures/nbody_potential_family_check.png)):
  - The spherical DM halo is fixed. The bulge and disc are each axisymmetrised with their own
    expansion (Multipole for the bulge, CylSpline for the disc), and their non-axisymmetric parts
    are rescaled together with bar_frac and S and rotated as before.
  - The same six checks as Au18 pass: truth reproduced to 4×10⁻¹⁶, v_c changes ≤ 1.3×10⁻⁴,
    exact scaling and rotation, inertial and rotating-frame orbits agree.
- Speed:
  - The exact N-body potential costs 7.2 min per evaluation of 50k × 1 Gyr. The cuspy bulge needs
    many small steps; orbits inside 2 kpc take 80% of the time.
  - Merging the static barred bulge and disc into one CylSpline with a finer inner grid
    (`NBODY_GRID`: 36×36, Rmin 0.03, zmin 0.02) gives a bar-force error of 0.2% rms and runs
    1.6× faster.
  - With integrator accuracy 10⁻⁵, an evaluation takes about 3.5 min.
- `scripts/steady_state_likelihood.py` now also computes, from the same 1000 neighbours per star:
  - a per-star local Gaussian N(v_i | μ_i, C_i);
  - the moment χ² in polar cells;
  - and saves μ_i, C_i, τ and 0.5 kpc box sums (count, mass, Σv, Σvv for v_R, v_φ, v_z).
- **Pilot** (`scripts/test1_nbody_pilot.py`, `scripts/analyse_test1_nbody_pilot.py`;
  [figure](figures/test1_nbody_pilot.png), `results/test1_nbody/pilot_summary.json`).
  ΔlogL = offset − truth; a negative value means the truth is preferred.

  | offset | KDE | **local Gaussian** | Student-t ν=5 | Gaussian + 2% outliers | moments: means | moments: means+disp (R≥1) |
  |---|---|---|---|---|---|---|
  | noise (accuracy 10⁻⁵ vs 3×10⁻⁶) | +26.5 | −5.7 | +1.2 | −4.9 | +0.7 | −3.0 |
  | Ω_b = 20 | −3394 | −1813 | −1032 | −1865 | −907 | −2931 |
  | Ω_b = 32 | −350 | −596 | −1189 | −602 | −378 | −509 |
  | φ_b = 17° | −375 | −265 | −277 | −271 | −110 | −238 |
  | φ_b = 37° | −448 | −281 | −303 | −277 | −94 | −203 |
  | bar_frac = 0.7 | **+200** | −68 | −227 | −69 | −39 | −50 |
  | bar_frac = 1.4 | −468 | −100 | **+137** | −102 | −41 | −159 |
  | S = 0.8 | **+4** | −68 | −164 | −75 | −51 | −80 |
  | S = 1.25 | −481 | −163 | **+6** | −164 | −86 | −205 |

  - The local Gaussian, the outlier mixture and all moment versions prefer the truth on every
    axis, by ≥ 12× the noise.
  - The local-Gaussian penalties come mostly from the bar region (R = 2–6 kpc).
  - The KDE again prefers a weaker bar, gaining at every radius, and has 5× the noise. The
    Student-t prefers a stronger and longer bar.
  - With the N-body potential the moment dispersions behave, which confirms that the Au18
    failures came from its potential mismatch.
- **Decision:** the per-star local-Gaussian p(v|x) is the primary likelihood. It is a p(v|x) form,
  suitable for selection functions and per-star error convolution later.
- **Global search** (`scripts/test1_nbody_qmc.py`):
  - Points: the truth plus 64 Sobol points over |Ω_b| 18–38 km/s/kpc, φ_b 14–44°,
    S 0.75–1.45 and bar_frac 0.55–1.6 (both log-uniform).
  - Launched 2026-10-27 14:06, expected to finish around 18:00.
  - Saved per point: totals in `results/test1_nbody/qmc_evals.csv`; per-star log p, μ, C, τ,
    polar cell moments and box sums in `~/mira_dr4_runs/test1_nbody/NNN.npz`; full trajectories
    in `traj_NNN.npy` (bar frame, float32), all outside Dropbox.

---

## 2026-10-27 — Test 1b: global search results (N-body, perfect mock)

- The global search finished in 1 h 57 min (109 s per point). Totals and bootstrap moment columns
  are in `results/test1_nbody/qmc_evals.csv`; arrays and trajectories in `~/mira_dr4_runs/test1_nbody/`.
- Moment-map likelihood (`scripts/test1_nbody_moments.py`):
  - Folded 3D bar-frame cells (R 0.5 kpc × φ 15° × |z| 0/0.5/1/2/∞), N_obs ≥ 20, data errors from
    200 bootstrap resamplings.
  - χ²/dof at the truth: 1.11 for means (all R) and 1.29 for means + dispersions (R ≥ 1 kpc).
- **Raw evaluations:** the truth is the **best of all 65 points** for the local Gaussian and for
  every moment-map variant. The best other point is 7 lower (Gaussian), 37 lower (means) and
  64 lower (means + dispersions). For the KDE the truth ranks 2nd, behind a point +2 better
  (noise about 26).
- **Corner plots** ([means + dispersions, R ≥ 1](figures/test1_nbody_logl_corner_chi2b_meansdisp_R1.png);
  also `_chi2b_means`, `_logL_gauss`, and `test1_nbody_logl_corner.png` for the KDE):
  - The Ω_b profile peaks at the truth (26), and φ_b at 27–30°.
  - **S and bar_frac are anti-correlated along a ridge:** a shorter, stronger bar resembles a longer,
    weaker one. The ridge runs from (S 0.75, f 1.55) through the truth to (S 1.3, f 0.65). The best
    non-truth evaluations lie on it, e.g. S 0.82, f 1.50.
- **The 64-point emulator is not adequate:**
  - With about 2.8 points per dimension, it cannot resolve a peak 1–2 km/s/kpc wide in Ω.
  - Its leave-one-out error near the maximum is 85–240 in logL, against noise of 1–6.
  - It under-predicts the truth by 44–108 and places its maximum at the box corner along the ridge
    (S = 0.75, f ≈ 1.56), where the evaluated points are actually 64 below the truth.
  - The emulator "posteriors" (`results/test1_nbody/emulator_results*.json`) are therefore
    artefacts. They must not be read as parameter recovery.
- **Next:** a second, focused design (narrow Ω_b and φ_b, keep the full S–bar_frac ridge, or
  reparametrise along and across the ridge), and fit the GP only to points near the maximum.

## 2026-10-27 — Test 1b: tempered χ² and what bar length and strength change

- **Tempered χ²** (Schwarzschild-style):
  - log L = −χ²_meansdisp,R≥1 / (2 √(2 N_data)), with N_data = 6 moments × 451 cells, so
    √(2 N_data) = 73.6. Column `logLs_meansdisp_R1` in `results/test1_nbody/qmc_evals.csv`.
  - [Corner plot](figures/test1_nbody_logl_corner_logLs_meansdisp_R1.png); emulator posterior in
    `results/test1_nbody/emulator_results_logLs_meansdisp_R1.json`.
  - The emulator is now adequate: leave-one-out error 6.7 in tempered units.

  | parameter | posterior | truth | offset |
  |---|---|---|---|
  | Ω_b | 26.19 +1.33/−1.13 km/s/kpc | 26.02 | −0.14σ |
  | φ_b | 27.7 ± 4.5° | 27 | −0.16σ |
  | S | 0.96 +0.22/−0.16 | 1 | +0.21σ |
  | bar_frac | 0.92 +0.40/−0.23 | 1 | +0.25σ |

  - The S–bar_frac anti-correlation ridge is clearly visible.
  - Caveats:
    - √(2N) tempering is a conservative convention, widening errors by 8.6× over the formal
      ones. Rescaling by χ²_min/dof (1.2–1.3) would widen them by only 1.1×.
    - The right tempering should be calibrated from the scatter of best fits over independent
      mock realisations.
    - The emulator still puts its maximum at the box corner (S 0.75, f 1.57, +1.4 tempered
      units above the emulated truth). This is within its error; the evaluated ridge point
      (S 0.82, f 1.50) is −0.7 below the truth.
- **What S and bar_frac change** (`scripts/diagnose_bar_length_strength.py`; Ω_b and φ_b at the
  truth; [maps](figures/test1_nbody_bar_length_strength_polar_pull_maps.png), [radial profiles](figures/test1_nbody_bar_length_strength_radial_profiles.png),
  `results/test1_nbody/diag_SF_chi2.json`). Untempered ΔlogL vs the truth:

  | model | total | ⟨v_R⟩ | ⟨v_φ⟩ | ⟨v_z⟩ | σ_R | σ_φ | σ_z |
  |---|---|---|---|---|---|---|---|
  | ridge S 0.82, f 1.50 | −52 | −13 | −5 | −3 | −9 | −9 | −13 |
  | ridge S 1.25, f 0.70 | −95 | −7 | −37 | 0 | −13 | −35 | −3 |
  | f 0.7 | −61 | −10 | −23 | 0 | −10 | −5 | −12 |
  | f 1.4 | −192 | −8 | −31 | −4 | −59 | −64 | −26 |
  | S 0.8 | −94 | −22 | −25 | −5 | −16 | −14 | −11 |
  | S 1.25 | −236 | −14 | −70 | +1 | −55 | −70 | −28 |

  - The truth is best. The two ridge points cost much less than single offsets of similar size,
    which is the degeneracy.
  - **Correction (2026-10-27):** an earlier version of this entry said the moments carry no
    information on S or bar_frac. That is wrong: only the azimuthal means are identical. The
    m = 2 parts of all four maps, dispersions included, respond to S and bar_frac (see the next
    entry and the table above: dispersions give −123 of −192 for f 1.4 and −125 of −236 for
    S 1.25).
  - Along the ridge, stretching and weakening the bar keeps the m = 2 amplitude at 2–4 kpc similar.
    S 0.82/f 1.5 under-predicts the v_R quadrupole at 3–4 kpc (18 vs 23 km/s); S 1.25/f 0.70 fails
    mainly at 7–8 kpc (ΔlogL ≈ −20 there).

## 2026-10-27 — Face-on mean and dispersion maps for different bar lengths and strengths

- Script: `scripts/plot_bar_length_strength_polar_maps.py`. No new integrations: it reuses the cached library cell
  moments. Numbers are in `results/test1_nbody/SF_maps_numbers.json`.
- Figures (midplane |z| < 0.5 kpc, bar frame):
  [values](figures/test1_nbody_bar_length_strength_polar_maps_values.png),
  [non-axisymmetric part](figures/test1_nbody_bar_length_strength_polar_maps_nonaxisymmetric.png),
  [model − truth model](figures/test1_nbody_bar_length_strength_polar_maps_model_minus_truth.png),
  [m = 2 amplitude and phase profiles](figures/test1_nbody_bar_length_strength_m2_profiles.png).
- **All four maps carry strong m = 2 structure.** Truth model, m = 2 amplitude at
  R = 2.25 / 3.25 / 4.25 / 5.25 kpc:

  | quantity | m = 2 amplitude [km/s] | phase |
  |---|---|---|
  | ⟨v_R⟩ | 17.2 / 26.5 / 16.8 / 6.7 | ≈ 45° |
  | ⟨v_φ⟩ | 15.8 / 41.1 / 30.3 / 8.9 | ≈ ±90° |
  | σ_R | 20.7 / 23.1 / 9.8 / 3.3 | 0°, peaking along the bar |
  | σ_φ | 13.5 / 6.2 / 20.5 / 9.5 | changes sign near R ≈ 3.2 kpc |

- **The m = 2 amplitudes respond to S and bar_frac.**
  - At R = 4.25 kpc the σ_R m = 2 amplitude is 6.1 (f 0.7), 9.8 (truth), 14.2 (f 1.4),
    5.1 (S 0.8) and 12.8 (S 1.25).
  - In ⟨v_R⟩ at 4.25 kpc: 12.1, 16.8, 21.6, 8.6, 23.3.
  - The model − truth maps show coherent m = 2 residuals for the single offsets: a weaker or
    stronger quadrupole in ⟨v_R⟩, ±5–8 km/s in σ_R at the bar ends, and an outward shift of the
    patterns for S 1.25.
- **The degeneracy is in all four maps at once.** rms(model − truth model) over cells with
  |z| < 1, R ≥ 1 and N ≥ 20, for ⟨v_R⟩, ⟨v_φ⟩, σ_R, σ_φ:

  | model | rms [km/s] |
  |---|---|
  | ridge S 0.82, f 1.50 | 3.2, 2.9, 1.8, 2.1 |
  | ridge S 1.25, f 0.70 | 2.9, 3.0, 1.9, 2.0 |
  | single offsets | 3.3–4.6, 3.4–3.9, 2.3–2.7, 2.1–2.5 |

  - Library noise floor for a difference of two libraries: √2 × the orbit-bootstrap error, i.e.
    2.1–3.0 km/s for means and 1.6–1.8 km/s for dispersions.
  - Typical data error per cell: 9.4, 6.9, 6.7, 4.9 km/s.
  - So the differences are 0.3–0.5σ per cell and are detected only by summing about 450 cells.
- **Means only vs means + dispersions** (emulator posteriors, 64 Sobol points; offsets in σ):

  | likelihood | Ω_b | φ_b | S | bar_frac | LOO near max |
  |---|---|---|---|---|---|
  | means, untempered | 25.03 (+6.7σ) | 25.8 (+1.5σ) | 1.025 (−0.8σ) | 0.677 (+11.9σ) | 85 |
  | means + disp R ≥ 1, untempered | 26.29 (−2.0σ) | 29.4 (−5.1σ) | 0.751 (+301σ) | 1.556 (−18σ) | 241 |
  | means, tempered (√2N = 55.6) | 25.7 +1.4/−1.3 | 26.9 ± 5.8 | 1.00 +0.22/−0.16 | 0.82 +0.42/−0.20 | 2.5 |
  | means + disp R ≥ 1, tempered (73.6) | 26.2 +1.3/−1.2 | 27.2 ± 4.3 | 0.95 +0.23/−0.15 | 0.92 +0.40/−0.24 | 6.7 |

  - Both untempered emulators are biased, because their emulator error ≫ the logL scale.
  - Both tempered versions recover the truth within 0.6σ.
  - Adding the dispersions tightens φ_b. In the pilot it increased the penalties for wrong S and
    bar_frac: S 1.25 from −86 to −205 and f 1.4 from −41 to −159.
  - The posterior medians vary by about 0.1σ between emulator and emcee runs (emcee is not seeded).

## 2026-10-27 — Tempered χ² is now the standard moment likelihood

- From now on every moment-map log-likelihood is reported tempered:
  log L = −χ² / (2 √(2 N_data)), with N_data = (number of moments) × (number of cells) at the truth.
  On this scale ΔlogL = −0.5, −2 and −4.5 mark 1σ, 2σ and 3σ.
- Applied to:
  - all four χ² variants: columns `logLs_means` (√2N = 55.6), `logLs_means_R1` (52.0),
    `logLs_meansdisp` (78.6) and `logLs_meansdisp_R1` (73.6) in `results/test1_nbody/qmc_evals.csv`;
  - the S–bar_frac diagnostic (`results/test1_nbody/diag_SF_chi2.json`, profile figure);
  - the pilot table (`results/test1_nbody/pilot_summary.json`).
- Global search: the truth is still the best of 65 evaluated points for every variant. The second
  best is −0.54 to −0.88 tempered, i.e. about 1σ away.
- S–bar_frac diagnostic, tempered ΔlogL (means + dispersions, R ≥ 1 kpc; Ω_b and φ_b at the truth):

  | model | total | ⟨v_R⟩ | ⟨v_φ⟩ | ⟨v_z⟩ | σ_R | σ_φ | σ_z |
  |---|---|---|---|---|---|---|---|
  | ridge S 0.82, f 1.50 | −0.71 | −0.18 | −0.06 | −0.04 | −0.12 | −0.13 | −0.18 |
  | ridge S 1.25, f 0.70 | −1.29 | −0.10 | −0.50 | 0.00 | −0.18 | −0.48 | −0.04 |
  | f 0.7 | −0.82 | −0.13 | −0.31 | 0.00 | −0.14 | −0.07 | −0.17 |
  | f 1.4 | −2.60 | −0.11 | −0.41 | −0.06 | −0.80 | −0.87 | −0.36 |
  | S 0.8 | −1.27 | −0.30 | −0.34 | −0.07 | −0.22 | −0.19 | −0.15 |
  | S 1.25 | −3.20 | −0.19 | −0.95 | +0.02 | −0.75 | −0.96 | −0.38 |

- Pilot, tempered moment ΔlogL (means all R / means R ≥ 1 / means + dispersions R ≥ 1):

  | offset | means all R | means R ≥ 1 | means + disp R ≥ 1 |
  |---|---|---|---|
  | Ω_b = 20 | −16.3 | −17.4 | −39.8 |
  | Ω_b = 32 | −6.8 | −7.3 | −6.9 |
  | φ_b = 17° | −2.0 | −2.0 | −3.2 |
  | φ_b = 37° | −1.7 | −1.6 | −2.8 |
  | bar_frac = 0.7 | −0.7 | −0.6 | −0.7 |
  | bar_frac = 1.4 | −0.7 | −0.9 | −2.2 |
  | S = 0.8 | −0.9 | −1.0 | −1.1 |
  | S = 1.25 | −1.6 | −1.7 | −2.8 |

  The noise floor is about 0.0 on this scale.

## 2026-10-27 — Tempered corner plots and square-pixel maps for bar length and strength

**Tempered corner plots (all R, 64 Sobol points + truth, GP emulator).**
- Figures: [means](figures/test1_nbody_emulator_corner_logLs_means.png) and
  [means + dispersions](figures/test1_nbody_emulator_corner_logLs_meansdisp.png). Profiles of the
  evaluated points: [means](figures/test1_nbody_logl_corner_logLs_means.png),
  [means + dispersions](figures/test1_nbody_logl_corner_logLs_meansdisp.png).
- Numbers: `results/test1_nbody/emulator_results_logLs_{means,meansdisp}.json`.

  | likelihood | √(2N_data) | Ω_b | φ_b [°] | S | bar_frac | LOO rms |
  |---|---|---|---|---|---|---|
  | means | 55.6 | 25.68 +1.53/−1.30 | 26.7 +6.2/−5.7 | 1.008 +0.216/−0.157 | 0.804 +0.428/−0.183 | 2.5 |
  | means + disp | 78.6 | 26.26 +1.32/−1.13 | 27.7 +4.6/−4.6 | 0.941 +0.229/−0.141 | 0.936 +0.403/−0.251 | 6.4 |

- All four truth values lie within 0.65σ in both cases.
- S and bar_frac follow an anticorrelated ridge that runs into the prior box edges:
  - means: the bar_frac marginal peaks at the lower edge (0.55);
  - means + disp: the S marginal peaks at the lower edge (0.75).
- At the edges the emulator is extrapolating. For means + disp its maximum is at the box corner
  (S 0.75, bar_frac 1.56), logL −25.49. That is *below* the evaluated truth (−25.38). The best
  evaluated non-truth point, (S 0.82, f 1.50), is at −26.20.

**Square-pixel face-on maps.**
- Scripts: `scripts/run_bar_length_strength_models.py` integrates S 1.25, S 0.8, f 1.4 and f 0.7 at the true
  Ω_b and φ_b (about 2 min each). `scripts/plot_bar_length_strength_square_maps.py` makes the maps.
- Figures: [bar length](figures/test1_nbody_square_maps_bar_length_vs_data.png) and
  [bar strength](figures/test1_nbody_square_maps_bar_strength_vs_data.png). Pixels are 0.5 kpc, |z| < 1 kpc, in the
  bar frame; the data are folded by point symmetry.
- Rows:
  1. data;
  2. ground-truth model;
  3. the two alternatives;
  4. bootstrap data error;
  5. each model − data;
  6. each alternative − ground-truth model.
- Numbers: `results/test1_nbody/SF_square_maps_numbers.json`.
- Sample: 42,249 stars with |z| < 1; 788 pixels with ≥ 20 stars; median 37 stars per pixel.
- Median bootstrap error per pixel, for ⟨v_R⟩, ⟨v_φ⟩, σ_R, σ_φ: **9.6, 7.0, 5.8, 4.5 km/s**.
- Ground-truth model vs data: rms 11.0, 9.1, 6.5, 6.8 km/s; χ²/pixel 1.35, 1.23, 1.48, 1.80.
  These use data errors only, without library noise.
- **Alternative − ground-truth model:** rms 2.3–4.7 km/s. The pixel-scale library noise in these
  differences is 1.2–2.1 km/s (neighbour-difference estimate). Region averages, in km/s:

  | model | ⟨v_R⟩ quadrupole, R 1.5–3.5 / 3.5–5.5 | σ_R at bar ends, \|x\| ≈ 3.5 / 4.5 | ⟨v_φ⟩ at \|x\| ≈ 4.5 | ⟨v_φ⟩ on minor axis, \|y\| ≈ 2.5 |
  |---|---|---|---|---|
  | (truth's own quadrupole) | 11.3 / 8.0 | | | |
  | S 1.25 | +2.1 / +3.7 | +3.3 / +4.9 | −5.9 | +3.4 |
  | S 0.8 | −3.4 / −4.5 | −4.7 / −4.2 | +6.5 | −4.2 |
  | f 1.4 | +1.1 / +1.7 | +5.6 / +6.4 | −6.9 | +5.1 |
  | f 0.7 | −1.8 / −2.4 | −4.6 / −4.0 | +7.2 | −3.6 |

  "Quadrupole" means the mean of Δ⟨v_R⟩ × sign(sin 2φ), i.e. projected on the truth's own pattern.
  - A longer bar acts like a stronger one in σ_R and ⟨v_φ⟩: same sign, similar size. This is the
    S–bar_frac ridge.
  - ⟨v_R⟩ separates them. ±25% in S changes the ⟨v_R⟩ quadrupole about twice as much as ±40% in
    bar_frac (3.7–4.5 vs 1.7–2.4 km/s at R 3.5–5.5).
- **These differences are below the per-pixel data error.** Model − truth is 2.3–4.7 km/s against
  4.5–9.6 km/s errors. They are not visible by eye in the model − data rows, whose rms changes by only
  −0.04 to +0.37 km/s relative to the truth's.
- Δχ² vs the ground truth on these 2D maps, tempered by √(2·4·788) = 79.4:

  | model | ⟨v_R⟩ | ⟨v_φ⟩ | σ_R | σ_φ | total Δχ² | total ΔlogL |
  |---|---|---|---|---|---|---|
  | S 1.25 | +52 | +186 | +127 | +295 | +661 | −4.16 |
  | S 0.8 | +41 | +47 | +66 | +66 | +220 | −1.39 |
  | f 1.4 | +9 | +98 | +54 | +196 | +356 | −2.24 |
  | f 0.7 | +2 | +44 | +72 | +39 | +157 | −0.99 |

  - This ordering matches the 3D polar-cell diagnostic of the previous entry: S 1.25 −3.20,
    f 1.4 −2.60, S 0.8 −1.27, f 0.7 −0.82.
  - Shorter or weaker bars are penalised about 2–3× less than longer or stronger ones.
  - The mean-velocity maps alone (⟨v_R⟩ + ⟨v_φ⟩) give f 0.7 only Δχ² = +46, i.e. ΔlogL −0.29.

## 2026-10-27 — Does re-binning tighten the S / bar_frac constraints? (no new integrations)

**Set-up.**
- Script: `scripts/test1_binning_study.py`; numbers in `results/test1_nbody/binning_study.json`.
- Every saved library (65 global-search points and the 4 S/f variants) and the data are binned into
  unions of the saved 0.5 kpc boxes. Each box goes to a bin by its centre, with the same mapping for
  data and library.
- Folding: y ≥ 0, z ≥ 0. Boxes used: wholly inside R < 8 kpc, |z| < 4 kpc. Layers: |z| 0–0.5–1–2–4 kpc.
- Errors from 100 bootstraps; N_MIN 20.
- Statistics: the 6 velocity moments, plus **star counts** (library: 1/τ-weighted mass, normalised
  to the data total).
- Check: the box version of the current cells (polar15) gives χ²/N_data = 1.30 at the truth
  (exact polar likelihood: 1.29).

**Means + dispersions.** Untempered Δχ² vs the truth for S 1.25 / S 0.8 / f 1.4 / f 0.7, with the
tempered ΔlogL in brackets:

| binning | N_data | √(2N) | S 1.25 | S 0.8 | f 1.4 | f 0.7 |
|---|---|---|---|---|---|---|
| polar15 (≈ current) | 2526 | 71.1 | +407 (−2.86) | +138 (−0.97) | +339 (−2.38) | +95 (−0.67) |
| polar30 | 1608 | 56.7 | +340 (−3.00) | +114 (−1.01) | +343 (−3.02) | +116 (−1.03) |
| polar45 | 1152 | 48.0 | +323 (−3.37) | +136 (−1.41) | +320 (−3.33) | +124 (−1.29) |
| R 1 kpc × 15° | 1668 | 57.8 | +354 (−3.06) | +133 (−1.15) | +309 (−2.67) | +109 (−0.94) |
| 0.5 kpc squares | 2742 | 74.1 | +488 (−3.29) | +188 (−1.27) | +484 (−3.27) | +150 (−1.02) |
| 1 kpc squares | 1710 | 58.5 | +380 (−3.25) | +160 (−1.37) | +373 (−3.19) | +128 (−1.09) |
| adaptive (≥ 100 stars) | 1392 | 52.8 | +333 (−3.15) | +107 (−1.01) | +351 (−3.32) | +89 (−0.85) |
| Fourier m = 0, 2, 4 | 954 | 43.7 | +186 (−2.13) | +125 (−1.44) | +146 (−1.68) | +85 (−0.98) |
| Fourier m = 0, 2 | 762 | 39.0 | +166 (−2.13) | +93 (−1.19) | +131 (−1.68) | +56 (−0.72) |

- **Noise.** Over 60 data resamplings the realised Δχ² scatters with std 38–47 (polar15),
  30–34 (polar45) and 35–44 (1 kpc squares). In tempered units that is about ±0.3.
- **Untempered Δχ² (information).** It is largest for the finest bins (0.5 kpc squares). Coarser bins
  never raise it beyond the noise.
  - Fourier compression to m ≤ 4 loses about half for S 1.25 and f 1.4 (407 → 186, 339 → 146). The S/f
    signal has structure finer than m = 4, e.g. at the bar ends.
  - Squares beat polar15 (488 vs 407), because 15° sectors are about 1 kpc wide at R = 4.
- **Tempered ΔlogL.** Coarser bins gain ×1.2–1.9, mostly because the denominator shrinks.
  - polar45 vs polar15: √(2526/1152) = 1.48 at fixed Δχ², times the Δχ² retained (0.79–1.31).
  - The S 0.8 and f 0.7 gains are about 1–2× the noise.
- **Ridge point (Sobol #15: Ω 26.77, φ 27.6°, S 0.82, f 1.50).**
  - Means + dispersions Δχ² vs the truth is +3 (polar15), +59 (polar45), +209 (1 kpc squares).
  - The individual statistics swing by ±50–100 between binnings; σ_R ranges from −75 to +14.
  - So separating the ridge is noise-limited. Choosing a binning post hoc to break it would be tuning
    to noise.

**Star counts (density stationarity), a statistic we saved but never used.**
- [Figure](figures/test1_nbody_density_stationarity.png) (`scripts/plot_density_stationarity.py`): the
  time-averaged library density changes coherently in wrong potentials.
  - S 1.25: up to +20% beyond the bar ends (|x| ≈ 6–7 kpc) and −20% on the minor axis at R 5–7.
  - S 0.8: the opposite.
  - f 1.4 and f 0.7: ±10% along the bar and the minor axis at R 3–5.
  - rms change per 0.5 kpc pixel (R < 6, |z| < 1): 6.0–10.0%, vs 16% median Poisson error; the
    patterns span several kpc.
- Counts alone, Δχ² for S 1.25 / S 0.8 / f 1.4 / f 0.7:
  - polar15: +248 / +33 / +116 / +65 (N_data 421);
  - polar45: +188 / +64 / +75 / +78 (192);
  - 1 kpc squares: +253 / +60 / +98 / +99 (285).
  - χ²/N_data at the truth: 1.09–1.46.
- Means + dispersions + counts, tempered ΔlogL:

  | binning | S 1.25 | S 0.8 | f 1.4 | f 0.7 |
  |---|---|---|---|---|
  | polar15 | −4.27 | −1.12 | −2.96 | −1.05 |
  | polar45 | −4.93 | −1.92 | −3.81 | −1.94 |
  | 1 kpc squares | −5.01 | −1.74 | −3.73 | −1.80 |

- Effect on the 64 Sobol points: with counts, only 1 of them is within ΔlogL −2 of the truth for every
  non-Fourier binning (1–5 without counts), and 4–6 are within −4.5 (7–9 without).
- Counts add a positive amount for the ridge point in all 9 binnings (+23 to +76), but the ridge
  stays close: −0.18 (polar15), −1.08 (polar45), −1.84 (1 kpc squares).
- **Caveats.**
  - Counts depend directly on the selection function, so they need S(x) forward-modelled (Test 2a).
  - Library noise is not in the error budget.
  - Bins are box-centre approximations.
  - Fourier rows use diagonal bootstrap errors.

**Conclusion.**
- Re-binning adds no information: the finest well-populated bins keep the most Δχ².
- Under the √(2N_data) tempering, fewer bins give tighter tempered constraints at the same Δχ². The
  tempered posterior width therefore depends on the binning convention.
- ~~The real gain available from the saved data is the density term.~~
- **Retracted (2026-10-27, user):** counts are not usable. Gaia's selection function cannot be worked
  out, and if it could, the counts divided by the selection function would give the bar potential
  directly. The method exists precisely because velocities at fixed position do not need the spatial
  selection function. The density figure and numbers stay only as a record.

## 2026-10-27 — Fourier compression of the moment maps in φ (no new integrations)

**Method.**
- Script: `scripts/test1_fourier_compression.py`; numbers in
  `results/test1_nbody/fourier_compression.json`; [figure](figures/test1_nbody_fourier_compression_vs_mmax.png).
- Each ring (R 0.5 kpc), |z| layer and field is compressed separately. The fields are
  ⟨v_R⟩, ⟨v_φ⟩, ⟨v_z sign z⟩, σ_R, σ_φ, σ_z.
- Its 15° sector values (N ≥ 20) are fitted with even Fourier modes up to m_max by generalised least
  squares, weighted by the data's bootstrap errors.
- The same linear operator is applied to the data and the library, so χ²(m_max) is the part of the
  current sector χ² that lies in modes ≤ m_max.
- Check: with all modes (m_max = 12) it equals the current sector χ² to 10⁻¹². With all modes the
  compression is lossless.
- Inputs: the exact saved polar-cell moments (pilot offsets, ridge points, accuracy twin, all 65
  global-search points). Columns `chi2_fourier_*`, `logLs_fourier_*` in `qmc_evals.csv` (renamed
  2026-10-27 from the cryptic `chi2F*`/`logLs_F*`).

**Does truncation lose information?** Means + dispersions; Δχ² vs the truth on the data, tempered
ΔlogL in brackets, Ω_b and φ_b at the truth:

| m_max | N_data | S 1.25 | S 0.8 | f 1.4 | f 0.7 | ridge S 0.82/f 1.50 | ridge S 1.25/f 0.70 |
|---|---|---|---|---|---|---|---|
| 0 | 288 | +276 (−5.75) | −44 (+0.92) | +278 (−5.79) | −71 (+1.48) | +54 (−1.12) | +69 (−1.44) |
| 2 | 864 | +388 (−4.67) | +132 (−1.59) | +362 (−4.35) | +74 (−0.90) | +88 (−1.05) | +187 (−2.25) |
| 4 | 1434 | +447 (−4.17) | +205 (−1.91) | +383 (−3.57) | +136 (−1.27) | +130 (−1.21) | +213 (−1.99) |
| 12 (= current) | 3090 | +474 (−3.02) | +183 (−1.16) | +381 (−2.42) | +138 (−0.88) | +120 (−0.76) | +204 (−1.29) |

- **The realised Δχ² plateaus by m_max ≈ 4.** m_max = 4 keeps 94–113% of the full value for all six
  models, within the ±30–47 noise, with 46% of N_data.
- **Above m ≈ 4 the extra separation is library noise.** The noise-free separation (library − truth
  library) keeps rising at 0.10–0.11 per added coefficient, the same for every model.
  - Two libraries with independent sampling noise of 20–24% of the data error (measured earlier)
    would give 2 × 0.20²–0.24² = 0.08–0.12.
  - The accuracy twin (same orbits, accuracy 3×10⁻⁶) differs by only 20 in total, so integrator
    chaos is negligible.

**The ring averages (m = 0) are where even the true model fails.**
- Truth vs data χ² per coefficient: 2.59 at m = 0, 1.37 at m = 2, 1.20 at m = 4, then 1.02–1.13.
- The misfit is in the dispersions. Ring-average χ²/N_data is 3.98 for σ_R, 4.26 for σ_φ and 3.41
  for σ_z, against 1.03–1.48 for the means.
- The truth library is hotter than the data at almost every R and |z|: ring-average pulls are mostly
  −1 to −4.
- Part of it is a bug: data dispersions use 1/N, not 1/(N−1), while the library has thousands of
  samples per cell (median N = 57, bias σ/2N = 0.65 km/s against an error of 6.0). Correcting it
  lowers the m = 0 dispersion χ²/N to 3.28 / 3.15 / 2.72, so it explains about 20–25% of the excess.
- The rest is not yet explained. Untested candidates:
  - the spherical halo (F_z 2.5% low);
  - bias of the 1/τ̂ weights estimated from 40 snapshots;
  - residual non-equilibrium.
- **m = 0 drives the preference for weaker or shorter bars.** In m = 0 alone, f 0.7 and S 0.8 fit
  *better* than the truth (Δχ² −71, −44). In modes 2–4 alone the truth beats all of them: S 1.25 +171,
  S 0.8 +249, f 1.4 +105, f 0.7 +207, ridges +76 and +144. Truth χ²/N in modes 2–4 is 1.28.

**Posteriors** (GP emulator, 64 Sobol points + truth; emcee unseeded, so medians vary by about 0.1σ
between runs):

| likelihood | N_data | Ω_b | φ_b [°] | S | bar_frac | LOO | emulator max (S, f) vs evaluated truth |
|---|---|---|---|---|---|---|---|
| sectors (current) | 3090 | 26.26 +1.32/−1.13 | 27.7 ± 4.6 | 0.941 +0.229/−0.141 | 0.936 +0.403/−0.251 | 6.4 | (0.75, 1.56), −25.49 vs −25.38 |
| Fourier m ≤ 4 | 1434 | 26.39 +1.14/−1.01 | 27.3 ± 3.7 | 0.963 +0.293/−0.177 | 0.957 +0.460/−0.251 | 10.1 | (0.75, 1.60), −19.86 vs −20.69 |
| Fourier m = 2–4 only | 1146 | 26.24 +1.96/−1.79 | 26.3 ± 3.7 | 0.974 +0.201/−0.109 | 1.074 +0.316/−0.293 | 2.7 | (0.91, 1.40), −15.42 vs −15.37 |
| means m ≤ 4 + disp m = 2–4 | 1290 | 25.76 +1.32/−1.14 | 26.9 ± 3.7 | 0.972 +0.200/−0.127 | 1.012 +0.382/−0.294 | 3.9 | (0.83, 1.59), −16.74 vs −16.31 |

Corners: `figures/test1_nbody_emulator_corner_logLs_fourier_mmax4_meansdisp.png` (m ≤ 4),
`figures/test1_nbody_emulator_corner_logLs_fourier_m2to4_meansdisp.png` (m = 2–4) and
`figures/test1_nbody_emulator_corner_logLs_fourier_means_m024_sigmas_m24.png` (hybrid). These were regenerated
after the 1/N fix with a seeded emcee, so they match the numbers in the next entry, not this table.

- All truth values lie within 0.35σ in every variant.
- Dropping the dispersion ring averages centres S and bar_frac on the truth (medians 0.97 and
  1.01–1.07, against 0.94 and 0.94).
  - With m = 2–4 only, the emulator maximum moves off the box corner.
  - φ_b tightens from ±4.6° to ±3.7°.
- Ω_b needs the m = 0 means: without them it widens from ±1.2 to ±1.9 km/s/kpc. The hybrid restores
  ±1.2.
- **No variant breaks the S–bar_frac ridge.** Widths change by ≤ 25%, and in the hybrid the ridge
  still reaches (S 0.75–0.85, f 1.4–1.6).

## 2026-10-27 — 1/N dispersion bug fixed; per-field Fourier schemes

**Bug fix.**
- `ssl.cell_moments` now uses the unbiased (reliability-weights) variance: W²/(W² − Σw²) × the 1/W one,
  i.e. N/(N−1) for unit weights. The same fix was made in the data paths of
  `plot_bar_length_strength_square_maps.py`, `test1_binning_study.py` and `diagnose_moment_likelihood.py`.
- The library does not need recomputing. Its effective number of independent orbits per cell has a
  median of 1145 (minimum 128), so its relative bias is 4×10⁻⁴, against 9×10⁻³ for the data (median N 57).
- Rerun: `test1_nbody_moments.py` (all `chi2b_*`/`logLs_*` columns), `test1_fourier_compression.py`
  and the emulators below.
- Earlier entries (binning study, square maps, S/f diagnostics) still use 1/N.
- Effect at the truth:
  - means + dispersions χ²/N_data goes 1.29 → 1.24;
  - ring-average χ²/N goes 3.98 → 3.20 (σ_R), 4.26 → 3.05 (σ_φ), 3.41 → 2.66 (σ_z);
  - the truth is still the best of the 65 points, with the second best at −0.92 (was −0.83).

**Per field** (m_max = 4; Δχ² vs the truth for S 1.25 / S 0.8 / f 1.4 / f 0.7 / ridge 0.82,1.50 /
ridge 1.25,0.70; "m0" = ring average, "m2–4" = modes 2 and 4 with the ring average projected out):

| field | truth χ²/N m0 | truth χ²/N m2–4 | Δχ² m0 | Δχ² m2–4 |
|---|---|---|---|---|
| ⟨v_R⟩ | 1.35 | 1.03 | −3 / −1 / +3 / −3 / +2 / 0 | +36 / +53 / +12 / +24 / +12 / +19 |
| ⟨v_φ⟩ | 1.48 | 1.13 | +64 / −1 / +22 / +11 / −9 / +25 | +71 / +48 / +37 / +38 / +35 / +43 |
| ⟨v_z⟩ | 1.03 | 1.25 | 0 / +3 / +3 / +2 / +4 / +5 | −8 / +9 / −4 / +6 / +11 / −6 |
| σ_R | 3.20 | 1.35 | +47 / −4 / +58 / +1 / −5 / +17 | +42 / +27 / +31 / +27 / −5 / +21 |
| σ_φ | 3.05 | 1.49 | +93 / −13 / +111 / −34 / +41 / +27 | +28 / +69 / +21 / +68 / +4 / +50 |
| σ_z | 2.66 | 1.39 | +33 / −11 / +34 / −21 / +7 / −5 | +5 / +34 / +19 / +33 / +24 / +11 |

- The ring average of ⟨v_R⟩ carries no S/bar_frac information.
- ⟨v_z⟩ carries almost none.
- The σ_φ and σ_z ring averages are what favour the weaker or shorter bars.

**Schemes** (both cos and sin of every m kept):
- `fourier_vR_m24_vphi_sigR_sigphi_m024` (proposed): ⟨v_R⟩ m = 2, 4; ⟨v_φ⟩, σ_R, σ_φ m = 0, 2, 4. N_data 908.
- `fourier_vR_sigR_sigphi_m24_vphi_m024`: the same, but σ_R, σ_φ m = 2, 4 only. N_data 812.

Tempered ΔlogL of the S/f models:

| likelihood | S 1.25 | S 0.8 | f 1.4 | f 0.7 | ridge 0.82,1.50 | ridge 1.25,0.70 |
|---|---|---|---|---|---|---|
| sectors (current, fixed) | −2.77 | −1.22 | −2.20 | −0.98 | −0.72 | −1.25 |
| vR m24, vphi/σ_R/σ_φ m024 (proposed) | −4.46 | −2.11 | −3.42 | −1.59 | −0.87 | −2.35 |
| vR/σ_R/σ_φ m24, vphi m024 | −2.97 | −2.44 | −1.53 | −2.09 | −0.46 | −1.94 |

**Posteriors** (after the fix; emcee seeded from here on, so reruns reproduce; corner =
`figures/test1_nbody_emulator_corner_logLs_<column>.png`):

| likelihood (column `logLs_...`) | Ω_b | φ_b [°] | S | bar_frac | LOO |
|---|---|---|---|---|---|
| sectors, current (`meansdisp`) | 26.16 +1.37/−1.15 | 27.6 ± 4.6 | 0.976 +0.233/−0.162 | 0.912 +0.390/−0.237 | 6.1 |
| all six, m ≤ 4 (`fourier_mmax4_meansdisp`) | 26.25 +1.14/−1.00 | 27.1 ± 3.7 | 0.986 +0.287/−0.192 | 0.924 +0.490/−0.226 | 9.7 |
| all six, m = 2–4 (`fourier_m2to4_meansdisp`) | 26.19 +1.90/−1.83 | 26.1 ± 3.7 | 0.975 +0.187/−0.111 | 1.052 +0.333/−0.280 | 2.7 |
| means m ≤ 4 + all σ m = 2–4 (`fourier_means_m024_sigmas_m24`) | 25.81 +1.31/−1.22 | 26.9 ± 3.6 | 0.987 +0.200/−0.134 | 0.954 +0.416/−0.257 | 3.7 |
| proposed (`fourier_vR_m24_vphi_sigR_sigphi_m024`) | 26.26 +1.11/−0.96 | 27.6 ± 3.4 | 0.929 +0.312/−0.149 | 1.028 +0.431/−0.321 | **10.8** |
| proposed, σ ring averages dropped (`fourier_vR_sigR_sigphi_m24_vphi_m024`) | 25.66 +1.23/−1.08 | 27.2 ± 3.3 | 0.957 +0.194/−0.134 | 0.978 +0.432/−0.276 | 4.0 |

- **Proposed scheme:** the corner is bimodal along the ridge (bar_frac near 0.7 and 1.5, S piled at 0.75).
  The emulator LOO of 10.8 is ≫ the ΔlogL ≈ 1 scale, so that corner is not reliable.
  - Its maximum (S 0.75, f 1.6, −14.92) is an extrapolation above the evaluated truth (−15.57).
  - Of the evaluated points, the truth is the best; the runner-up is −0.72.
- All truth values lie within 0.31σ.

## 2026-10-27 — How much hotter is the ground-truth library? (ring-averaged dispersions)

- Script: `scripts/plot_ring_average_dispersion_residuals.py`.
- Figure: `figures/test1_nbody_ring_avg_dispersion_residuals_vs_R.png`. It plots model − data per 0.5 kpc ring
  and |z| layer, with the ±1σ data band.
- Numbers: `results/test1_nbody/ring_avg_dispersion_residuals.json`.
- "Ring average" is the m = 0 Fourier term of the χ²: the error-weighted mean of the 15° sectors with ≥ 20 stars.
  The data are unbiased (N/(N−1)). The |z| > 2 kpc layer has no usable sector.
- **Ground-truth library − data**, weighted over the 48 ring-layers of each dispersion:

  | | all R | R > 0.5 kpc | median relative | rings hotter |
  |---|---|---|---|---|
  | σ_R | +1.48 ± 0.25 km/s | +1.38 ± 0.25 km/s | +1.6% | 71% |
  | σ_φ | +1.65 ± 0.20 km/s | +1.64 ± 0.20 km/s | +2.4% | 88% |
  | σ_z | +1.00 ± 0.19 km/s | +0.85 ± 0.20 km/s | +1.9% | 71% |

- **The offset is 5–8σ when pooled, but below the error of any single ring** (1.6–1.9 km/s median).
  That is why it is invisible on `figures/test1_nbody_bar_length_strength_radial_profiles.png`, whose σ axes
  run from 40 to 200 km/s and whose data points are biased low by the 1/N bug.
- **S and bar_frac move the ring averages by only a fraction of a km/s**, model − truth mean:
  - σ_R: f 0.7 −0.60, S 0.8 −0.56, f 1.4 +0.68, S 1.25 +0.68 km/s;
  - σ_φ: −0.55, −0.16, +1.06, +0.51 km/s.
  So no single ring separates the models. The χ² sums 48 rings per dispersion.
- **The offset is what makes the ring averages prefer weaker or shorter bars.** A colder library sits closer
  to data that are already 1–1.6 km/s colder than the truth library. With the truth's offset subtracted
  (R > 0.5), the Δχ² of f 0.7 / S 0.8 becomes:
  - σ_R: −1 / −6 → +19 / +12;
  - σ_φ: −34 / −13 → +4 / 0;
  - σ_z: −16 / −14 → −11 / −11.
- The centre is not the main cause. R < 0.5 kpc is hotter by +6 to +11 km/s (the softening region), but
  excluding it barely changes the offset.
- **Excess scatter.** After removing the offset, χ²/N is still 2.44 (σ_R), 1.64 (σ_φ) and 2.10 (σ_z). Ring to
  ring, the residuals scatter 1.3–1.6× more than the bootstrap errors.
- The cause of the offset is not yet known. Untested candidates:
  - the spherical halo (F_z 2.5% low);
  - bias of 1/τ̂ from 40 snapshots;
  - residual non-equilibrium of the N-body.

**Renamed for clarity (2026-10-27).**
- "SF" meant bar length S and strength f; it read like "selection function".
- Scripts:
  - `plot_SF_square_maps.py` → `plot_bar_length_strength_square_maps.py`
  - `plot_SF_model_maps.py` → `plot_bar_length_strength_polar_maps.py`
  - `run_SF_box_models.py` → `run_bar_length_strength_models.py`
- Figures:
  - `test1_nbody_SF_maps` → `test1_nbody_bar_length_strength_polar_pull_maps`
  - `test1_nbody_SF_profiles` → `..._bar_length_strength_radial_profiles`
  - `test1_nbody_SFmaps_{values,nonaxi,diff,m2}` → `..._bar_length_strength_polar_maps_values`,
    `..._polar_maps_nonaxisymmetric`, `..._polar_maps_model_minus_truth`, `..._m2_profiles`
  - `test1_nbody_maps_{length,strength}` → `test1_nbody_square_maps_bar_{length,strength}_vs_data`
  - `test1_nbody_fourier_compression` → `test1_nbody_fourier_compression_vs_mmax`
- Fourier columns and corners: `logLs_F4_inplane` → `logLs_fourier_vR_m24_vphi_sigR_sigphi_m024`, etc.
  The links above were updated.

## 2026-10-27 — Do we need both cos and sin terms? (symmetry-allowed terms only)

- Script: `scripts/test1_fourier_symmetry_terms.py`; numbers in `results/test1_nbody/fourier_symmetry_terms.json`.
- Corner: `figures/test1_nbody_emulator_corner_logLs_fourier_symm_vR_sin24_vphi_sigR_sigphi_cos024.png`.
- **Symmetry argument.** In the bar frame, a steady bar response symmetric under (y → −y, t → −t) has ⟨v_R⟩ odd
  about the bar axis (sin mφ only) and ⟨v_φ⟩, σ_R, σ_φ even (cos mφ only).
  - "Symmetric" scheme: ⟨v_R⟩ sin 2φ, sin 4φ (ring average projected out); ⟨v_φ⟩, σ_R, σ_φ 1, cos 2φ, cos 4φ.
    N_data 528.
  - "Both": cos and sin of every m, as used so far. N_data 908.
  - "Forbidden": the rest. N_data 380.
- **The symmetry holds in the truth library.** The forbidden term carries 0.8% (⟨v_R⟩), 0.4% (⟨v_φ⟩), 0.3% (σ_R)
  and 0.8% (σ_φ) of the m = 2 power (|z| < 1).
- Δχ² vs the truth (tempered ΔlogL in brackets; other parameters at the truth):

  | offset | both | symmetric only | forbidden only |
  |---|---|---|---|
  | S 1.25 | +380 (−4.46) | +352 (−5.41) | +28 (−0.51) |
  | S 0.8 | +180 (−2.11) | +177 (−2.73) | +2 (−0.04) |
  | f 1.4 | +292 (−3.42) | +275 (−4.23) | +17 (−0.31) |
  | f 0.7 | +135 (−1.59) | +113 (−1.74) | +23 (−0.41) |
  | φ_b 17° | +530 (−6.22) | +30 (−0.46) | +500 (−9.07) |
  | φ_b 37° | +394 (−4.62) | +49 (−0.75) | +345 (−6.25) |
  | Ω_b 20 | +5893 (−69.2) | +5874 (−90.4) | +19 (−0.35) |
  | Ω_b 32 | +1168 (−13.7) | +1190 (−18.3) | −23 (+0.41) |

  - S, bar_frac and Ω_b are measured by the symmetric (amplitude) terms.
  - **The bar angle is measured almost only by the forbidden (phase) terms**, which carry 88–94% of its Δχ².
- Posteriors:
  - Symmetric only: Ω_b 25.99 +0.88/−0.70, **φ_b 25.4 +11.7/−7.9°**, S 1.050 +0.241/−0.268,
    bar_frac 0.856 +0.481/−0.179. Emulator LOO 16.1, so the emulator is unreliable here.
  - Both: φ_b 27.6 +3.4/−3.5°.
- **Conclusion.** The forbidden terms are needed whenever φ_b is fitted. They could be dropped only with φ_b fixed
  externally.
  - Also: distance errors rotate the observed ⟨v_R⟩ quadrupole (−25.5° → −6.2° for σ_d/d = 0.2, see the
    N-body entry). This creates forbidden-term power in the data, which the forward model has to reproduce.
- Figure index: add `test1_nbody_emulator_corner_logLs_fourier_symm_vR_sin24_vphi_sigR_sigphi_cos024.png`
  (posterior, symmetric terms only).
- **Check: where do the patterns point when φ_b is wrong?** (`scripts/check_m2_orientation_vs_trial_angle.py`)
  m = 2 orientation relative to the true angle, R 1.5–5 kpc, |z| < 1, in degrees (data / library):

  | trial φ_b | ⟨v_R⟩ | ⟨v_φ⟩ | σ_R | σ_φ |
  |---|---|---|---|---|
  | 17° | −6.9 / +0.4 | −12.6 / +0.6 | −11.1 / +0.5 | −15.7 / +1.2 |
  | 37° | +11.9 / +0.1 | +7.9 / +0.5 | +8.8 / −0.2 | +7.1 / −1.4 |

  - The library patterns always stay on the potential's bar axis (x), within ±1.4°.
  - The data patterns sit where the true bar is in the trial frame (expected −10° / +10°).
  - The phase terms measure exactly this data–model misalignment, which is why they carry the bar-angle
    information; the cos terms change only as cos 2δ.
- **Square maps for a wrong angle**: `figures/test1_nbody_square_maps_wrong_bar_angle_20deg_vs_27deg.png`
  (`scripts/plot_wrong_bar_angle_square_maps.py`). Stars rotated by 20° instead of 27° are integrated in the true
  potential (bar on x); the library is cached in `~/mira_dr4_runs/test1_nbody/maps_phi20.npz`.
  - The library's patterns stay on x: library 20° − library 27° has rms 2.0–3.0 km/s, at the library-noise level.
  - The data's patterns rotate (m = 2 orientation, data / library): ⟨v_R⟩ −4.8° / +0.9°, ⟨v_φ⟩ −6.9° / +0.3°,
    σ_R −6.6° / −0.1°, σ_φ −8.5° / +0.9° (expected data −7°).
  - Data − library rms at the wrong angle vs the true angle: 11.0 vs 11.0 (⟨v_R⟩), 10.4 vs 9.1 (⟨v_φ⟩),
    6.9 vs 6.5 (σ_R), 7.1 vs 6.8 (σ_φ) km/s. A coherent quadrupole residual is visible in ⟨v_φ⟩ at |y| ≈ 2–3 kpc.

## 2026-10-27 (overnight) — Focused global search with the Fourier R–|z| grid (set-up; results in the next entry)

**Integrations.**
- Script: `scripts/test1_nbody_qmc_focused_run.py`; log in `~/mira_dr4_runs/test1_nbody_qmc_focused/run.log`.
- Design (`results/test1_nbody_qmc_focused/design.csv`):
  - the truth and the 64 old Sobol points, reprocessed from their saved trajectories (no re-integration);
  - 192 new scrambled Sobol points (seed 2028) in a box focused on the posterior in Ω_b and φ_b and wider in S and
    bar_frac: |Ω_b| 20–32 km/s/kpc, φ_b 15–39°, S 0.6–1.65, bar_frac 0.45–2.0 (log-uniform). The old box was 18–38,
    14–44°, 0.75–1.45 and 0.55–1.6; the S–bar_frac ridge ran into its corner.
  - Integration as before: accuracy 10⁻⁵, about 90 s per point, so about 5.5 h; started 23:29.
- Saved per point (`~/mira_dr4_runs/test1_nbody_qmc_focused/lib_NNN.npz`): library sums on a fine folded grid
  (R 0.1 kpc to 8 × φ mod π 7.5° × |z| 0.25 kpc to 4 + one overflow bin) — N, W, Σw², Σw v, Σw v_a v_b. Any coarser
  (R, |z|, φ) grid with edges on these is an exact sum.
  - Check: these reproduce the saved polar moments of the truth to 3×10⁻¹² km/s.
  - Also saved: τ, the polar cell moments of the current likelihood, and the trajectories of the new points.

**Fourier grid** (`scripts/test1_nbody_qmc_focused_fourier.py`; per point
`~/mira_dr4_runs/test1_nbody_qmc_focused/fourier_NNN.npz`).
- Rings: R 0–6 kpc in 20 rings of 0.3 kpc (requested), extended by 4 rings of 0.5 kpc to 8 kpc.
- Layers: |z| 0–1, 1–2, 2–3 kpc (folded).
- Per block, a GLS fit of the sector values (data bootstrap errors, ≥ 20 stars per sector) on
  1, cos 2φ, sin 2φ, cos 4φ, sin 4φ for all six fields. Saved: data and library coefficients plus the 5×5 data
  covariance, so any subset of fields or terms can be scored exactly later.
- Star counts per ring-layer: |z| 0–1: 674–5538; |z| 1–2: 85–513; |z| 2–3: 7–60.
  - The |z| 2–3 layer (820 stars, 1.6%) is too sparse for 0.3 kpc rings and drops out.
  - Sectors are chosen once from the data at the true angle: 15° if ≥ 6 usable, else 30°, else 45° (45°: m = 0, 2 only).
  - |z| 0–1 uses 15° everywhere. |z| 1–2 uses 15° at R 0.6–3.0, 45° at 3.0–5.7, and 30° or 15° beyond.
- Columns in `results/test1_nbody_qmc_focused/evals.csv` (tempered `logLs_*`, N_data at the truth):
  - `fourier_R0to6_vR_m24_vphi_sigR_sigphi_m024` (proposed, N_data 669);
  - `fourier_R0to6_vR_sigR_sigphi_m24_vphi_m024` (no σ ring averages, 591);
  - `fourier_R0to6_all6_m024` (1062);
  - `fourier_R0to8_vR_m24_vphi_sigR_sigphi_m024` (821);
  - `sectors_means`, `sectors_meansdisp` (current likelihood).
- Truth χ²/N_data on the proposed scheme: 973/669 = 1.45.

**Fourier moments fitted directly to the stars (main method; replaces the sectors).**
- Script: `scripts/test1_nbody_qmc_focused_fourier_stars.py`; per point
  `~/mira_dr4_runs/test1_nbody_qmc_focused/fourier_stars_NNN.npz`.
- In each (ring, layer) block:
  - stage 1: least squares over the individual stars of v_i = Σ a_k f_k(φ_i), with f = 1, cos 2φ, sin 2φ, cos 4φ,
    sin 4φ, giving ⟨v⟩(φ);
  - stage 2: least squares of r_i²/(1 − h_ii) on the same basis (leverage-corrected; equals N/(N−1) for a constant),
    giving σ²(φ).
- The normal equations are sums over stars, so no sectors are needed. Library: all samples t ≥ 0.25 Gyr from the
  trajectories, weights 1/τ. Data covariance: 5×5 per block from 200 bootstraps. A block needs ≥ 50 stars.
- **Why a least-squares fit and not the plain sum (2/N) Σ v_i cos 2φ_i.** The plain sum measures the density-weighted
  field n⟨v⟩. For ⟨v_φ⟩ m = 2 cos at |z| < 1:
  - plain sum +50 to +84 km/s vs least squares −6 to −45 km/s at R = 1.8–4.8 kpc;
  - the plain sum is dominated by ⟨v_φ⟩₀ × density A₂ (A₂ = 0.45–0.77).
  - Fake selection, removing 60% of the stars within 30° of the bar axis, at R = 3.0–3.3: the plain sum goes
    +65.3 → −8.4 km/s, least squares −43.3 → −41.6 km/s.
- Usable blocks now: all of |z| 0–1 and |z| 1–2 (24 rings each), plus 5 rings at |z| 2–3.
- At the truth, proposed scheme: χ²/N_data = 1170/855 = 1.37 (sectors: 669 terms). Ridge point #15: Δχ² = +46.
- Columns (`logLs_fourier_stars_*` in `results/test1_nbody_qmc_focused/evals.csv`):
  `R0to6_vR_m24_vphi_sigR_sigphi_m024` (855), `R0to6_vR_sigR_sigphi_m24_vphi_m024` (765), `R0to6_all6_m024` (1350),
  `R0to8_vR_m24_vphi_sigR_sigphi_m024` (1007).

- **Why not divide the plain sum by Σ cos mφ_i.** For n = n₀(1 + A₂ cos 2φ) and ⟨v⟩ = v₀ + a₂ cos 2φ,
  Σ v cos 2φ / Σ cos 2φ ≈ v₀ + a₂/A₂: it mixes in the ring mean and diverges as A₂ → 0.
  - Measured for ⟨v_φ⟩ (|z| < 1): +40 to +285 km/s, against least-squares a₂ = −43 to +1 km/s.
  - The correct normalisation is the 5×5 matrix of the density's Fourier moments; least squares is exactly
    a = (Σ f fᵀ)⁻¹ Σ v f.
- **Means and dispersions are correlated** (bootstrap, R 3.0–3.3, |z| < 1):
  - ⟨v_φ⟩ vs ⟨v_φ²⟩ terms: +0.93 (m0), +0.96 (cos 2φ);
  - ⟨v_φ⟩ vs residual σ_φ²: −0.42 / −0.50, from the skewed v_φ distribution.
  - So the χ² now uses the **joint** bootstrap covariance of all kept terms of a block (300 bootstraps, Hartlap
    factor). The block-diagonal version is kept as `chi2_<scheme>_blockdiag`.
  - Truth χ²/N_data (proposed scheme): joint 1.50, block-diagonal 1.31. Ridge #15 Δχ²: +66 joint, +53 block-diagonal.
  - With the joint covariance, fitting ⟨v²⟩ or residual σ² carries the same information.
- **Slow run.** The new integrations take ~300 s each instead of ~90 s, because an unrelated process
  (`validate_kernel.py`, started from another session) uses ~4.7 cores.
  - The post-processing therefore runs on the points finished by 05:00 (`postprocess_partial.log`) and again when
    all points are done (`postprocess_final.log`).

**Post-processing.**
- Runs automatically (see above): `scripts/run_test1_nbody_qmc_focused_postprocess.sh`.
  It runs the sector version too, for comparison.
- Emulator corners use leave-one-out on the 32 best points; there are also log L corners. Emulator registered as run
  `nbody_qmc_focused`.
- Figures: `figures/test1_nbody_qmc_focused_emulator_corner_<column>.png` and
  `figures/test1_nbody_qmc_focused_logl_corner_<column>.png`.

## 2026-10-28 — Focused global search: results on the first 173 points (partial)

**Status at 09:15.**
- 196 of 257 integrations are done (the truth, the 64 old points and 131 new ones).
- The post-processing below used the 173 points finished at 05:12. A final pass runs automatically when the
  integrations end (log `~/mira_dr4_runs/test1_nbody_qmc_focused/postprocess_final.log`).
- **Why the run was late: the Mac went to sleep** (`pmset -g log`).
  - 23:35–00:18: ~300 s per point while `validate_kernel.py` (another session) shared the CPUs.
  - Then 150–175 s per point (01:14–01:41) and 83–107 s (03:08–03:24).
  - 03:25: "Entering Sleep state due to 'Idle Sleep'". After that, only dark wakes of 4–63 s every 5–18 min
    (several ended with "Dark Wake Thermal Emergency"), until a user wake at 08:58.
  - So points 171–187 show 324–2805 s "integration" times. The partial post-processing (started 05:12 in a dark wake)
    took until 08:57.
  - From 08:58: 81–101 s per point again.
  - I did not keep the machine awake. That is fixed now: `caffeinate -i -s -t 14400` started at 09:20.
  - (I first blamed CPU contention with the post-processing; the timings and the power log show that was wrong.)
- **Fix for the final pass.**
  - `test1_nbody_qmc_focused_fourier.py` and `..._fourier_stars.py` now re-use the points already analysed
    (`fourier_NNN.npz`, `fourier_stars_NNN.npz`, previous `evals.csv` rows); the final pass only does new points.
  - Check on a scratch copy: all 28 χ²/logL columns of the 173 points reproduced to 1.4×10⁻¹⁴ in 6 s.
  - `scripts/run_test1_nbody_qmc_focused_postprocess.sh` now also runs the control below.
- Slice and leave-one-out plots in `scripts/test1_gp_emulator.py` were fixed: y range −30…+5 for tempered
  likelihoods (was −3000…+300), LOO axes limited to the left-out points, LOO rms printed to 0.01.

**Evaluated points (172 Sobol + truth; tempered logL; ΔlogL relative to the truth).**

| likelihood (column `logLs_…`) | N_data | truth χ²/N | truth rank | best other (idx) | n within −2 / −4.5 |
|---|---|---|---|---|---|
| `fourier_stars_R0to6_vR_m24_vphi_sigR_sigphi_m024` (proposed, per-star, joint cov.) | 855 | 1.50 | 1 | −0.79 (#15) | 5 / 14 |
| `fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024` (no σ m = 0) | 765 | 1.27 | 1 | −0.56 (#15) | 10 / 21 |
| `fourier_stars_R0to6_all6_m024` | 1350 | 1.65 | 1 | −0.33 (#85) | 7 / 22 |
| `fourier_stars_R0to8_vR_m24_vphi_sigR_sigphi_m024` | 1007 | 1.50 | 1 | −0.66 (#15) | 5 / 14 |
| `fourier_R0to6_vR_m24_vphi_sigR_sigphi_m024` (proposed, sector GLS fit) | 669 | 1.45 | 1 | −0.54 (#15) | 6 / 13 |
| `sectors_meansdisp` (current polar-cell likelihood) | 3090 | 1.25 | 1 | −0.92 (#15) | 5 / 30 |

- #15 is the ridge point (Ω 26.77, φ 27.6°, S 0.82, f 1.50); #85 is (26.40, 29.5°, 0.78, 1.29).
- Block-diagonal versions of the per-star χ² give the same ranking (truth first, #15 second in all four).
- Proposed scheme, best evaluated point in bins of bar_frac (ΔlogL):
  - f 0.45–0.6: −4.84;
  - f 0.6–0.75: −1.08;
  - f 0.75–1.33: −1.20;
  - f 1.33–1.6: −0.79;
  - f 1.6–2.0: −6.09.
  - Without σ m = 0, the f 0.45–0.6 bin reaches −2.80, so that posterior is not closed at the low-f edge of the box.

**GP-emulator posteriors** (172 Sobol points; LOO on the 32 best; seeded emcee; reruns reproduce them exactly).

| likelihood | |Ω_b| | φ_b [°] | S | bar_frac | LOO rms | GP noise σ |
|---|---|---|---|---|---|---|
| per-star, proposed | 26.02 +0.93/−0.80 | 27.3 +2.9/−3.1 | 1.04 +0.22/−0.16 | 0.88 +0.33/−0.24 | 0.86 | 1.17 |
| per-star, no σ m = 0 | 25.67 +1.15/−0.96 | 27.5 +3.2/−3.3 | 1.03 +0.23/−0.18 | 0.95 +0.38/−0.30 | 0.33 | 0.72 |
| sector GLS, proposed (control) | 26.19 +0.81/−0.73 | 27.8 +2.8/−2.8 | 1.11 +0.21/−0.20 | 0.85 +0.33/−0.21 | 0.61 | 1.71 |
| current sector likelihood (means + disp) | 26.07 +1.30/−1.09 | 27.2 +4.3/−4.4 | 0.96 +0.21/−0.15 | 0.93 +0.41/−0.31 | 0.43 | 0.45 |
| *old run (65 points), sector GLS, proposed* | 26.26 +1.11/−0.96 | 27.6 ± 3.4 | 0.93 +0.31/−0.15 | 1.03 +0.43/−0.32 | 10.8* | — |

Truth: 26.02, 27°, 1, 1. All truth offsets are within 0.54σ. (*LOO on the old run was over all points, not the 32 best.)
"GP noise σ" is the square root of the fitted white-noise level, in logL units.

**What this shows.**
- **The surface is well behaved.**
  - In every scheme the truth is the best of the 173 evaluated points.
  - The per-star emulator maximum is at (26.20, 27.6°, 1.006, 0.985), within 0.2 km/s/kpc, 0.6°, 0.6% and 1.5% of the
    truth.
  - The slices through the truth peak at the truth in all four parameters
    (`figures/test1_nbody_qmc_focused_emulator_slices_logLs_fourier_stars_R0to6_vR_m24_vphi_sigR_sigphi_m024.png`).
- **Tighter than the old run.** Same scheme, old 65-point run → this run: σ(Ω) 1.04 → 0.87 (sector GLS 0.77),
  σ(S) 0.23 → 0.19, σ(f) 0.38 → 0.28.
- **The per-star fit is not what tightened it.** On the same 172 points and the same R–|z| grid, the sector GLS
  version of the scheme gives the same widths within ~10% (Ω 0.77 vs 0.87, φ 2.8 vs 3.0, S 0.20 vs 0.19, f 0.27 vs
  0.28). The per-star fit's benefits are that it needs no sectors (all |z| 0–2 blocks and 5 at |z| 2–3 are usable)
  and that it does not depend on the azimuthal density (fake-selection test, previous entry). Its information
  content is the same.
- **Design vs grid: not yet separated** (corrected 2026-10-28; an earlier version of this entry credited the design
  alone).
  - Old → new changes both the design (65 → 173 points, box containing the ridge) and the grid
    (0.5 kpc polar rings, |z| 0/0.5/1/2/∞ → 0.3 kpc rings, |z| 0–1/1–2/2–3).
  - The polar-cell likelihood, identical in both runs, isolates the design. Its widths barely change:
    - Ω 1.26 → 1.20, φ 4.6° → 4.4°, S 0.20 → 0.18, f 0.31 → 0.36;
    - its emulator maximum leaves the box corner: (S, f) = (0.75, 1.56) → (0.91, 1.13).
  - The old Fourier corner was bimodal, with S piled at the box edge 0.75 and f peaks near 0.7 and 1.5. Its
    maximum (0.75, 1.60) was at the box corner.
  - Emulator accuracy near the peak, LOO on the same number of best points (old values recomputed today):
    - best 16: old 1.48, new 0.44;
    - best 32: old 1.90, new 0.86.
    - The 16 best old points span ΔlogL 0 to −12; the new ones span 0 to −3.9.
    - The old LOO of 10.8 was over all 64 points, so it is not comparable.
- **Proposed vs current sector likelihood.** σ(Ω) 0.87 vs 1.20 and σ(φ_b) 3.0° vs 4.4°; S and f are about the same
  (0.19 vs 0.18 and 0.28 vs 0.36).
- **The S–bar_frac degeneracy is still there.** Shorter and stronger, or longer and weaker; see the S–bar_frac panels
  of both corners. The ridge point #15 (S 0.82, f 1.50) is still second best in five of the six likelihoods.

**Caveats.**
- Only 5 evaluated points lie within ΔlogL −2 of the truth (proposed scheme), so the inner contours depend on the
  emulator.
- The fitted GP noise (σ 1.17 in logL for the proposed scheme) is larger than the 1σ step (0.5).
  - The individual evaluations scatter around the smooth surface by about one 1σ step.
  - Library sampling noise is a likely contributor; this has not been tested.
- One LOO outlier: evaluated −5.2, predicted −1.0.

**Figures** (`figures/`, `<column>` as in the table):
- `test1_nbody_qmc_focused_emulator_corner_<column>.png` — posterior corner;
- `test1_nbody_qmc_focused_logl_corner_<column>.png` — evaluated points (upper) and GP profile (lower);
- `test1_nbody_qmc_focused_emulator_slices_<column>.png` — 1D slices through the truth and the emulator maximum;
- `test1_nbody_qmc_focused_emulator_loo_<column>.png` — leave-one-out check.

## 2026-10-28 — Is the per-star Fourier fit right? Check against the true N-body maps

- Script: `scripts/check_fourier_star_fit_vs_true_maps.py`; numbers in
  `results/test1_nbody_qmc_focused/fourier_star_fit_vs_true_maps.json`.
- Figures: `figures/test1_nbody_fourier_star_fit_vs_true_maps_absz_0to1.png` (0.25 kpc pixels) and
  `figures/test1_nbody_fourier_star_fit_vs_true_maps_absz_1to2.png` (0.5 kpc pixels).
  - Columns: true map; m ≤ 4 reconstruction from the 50k mock; their difference in km/s and in units of the error;
    m ≤ 4 fit to all particles minus the truth.
  - Rows: ⟨v_R⟩, ⟨v_φ⟩, σ_R, σ_φ.
- **Ground truth** = all 1,493,610 star particles at R < 8 kpc. The mock is a random 50k subset of these (checked:
  same pool size). Bar frame at 27°.
- A pixel's reconstruction is evaluated at the true particles in that pixel, so the comparison is like for like.
- Re-fitting the mock in this script reproduces the saved coefficients exactly (max difference 0).

**1. The reconstruction agrees with the truth within its errors.**

| layer | field | mock − true rms [km/s] | pulls: mean, std | \|pull\| > 3 |
|---|---|---|---|---|
| \|z\| < 1 | ⟨v_R⟩ / ⟨v_φ⟩ / σ_R / σ_φ | 7.1 / 6.0 / 4.3 / 4.4 | +0.06, 1.07 / +0.01, 1.09 / +0.07, 0.93 / +0.11, 1.09 | 0.7 / 0.8 / 0.2 / 0.9% |
| 1 < \|z\| < 2 | same | 9.1 / 7.8 / 6.0 / 5.3 | +0.13, 1.03 / −0.01, 1.10 / +0.16, 0.94 / +0.11, 1.01 | ≤ 0.4% |

- No bias in the ring averages. Mean pull of the m = 0 coefficients (mock − true) over the 45 blocks:
  - means: ⟨v_R⟩ −0.00, ⟨v_φ⟩ −0.14, ⟨v_z⟩ −0.07;
  - variances: σ_R² +0.08, σ_φ² −0.26, σ_z² −0.02;
  - each ±0.13–0.16.
- The reconstructed maps show ring-to-ring noise (each 0.3 kpc ring is fitted independently); it is consistent with
  the errors (pulls above).

**2. m ≤ 4 truncation is small.**
- Fit to all particles − truth, rms against the truth-pixel noise alone (|z| < 1):
  - ⟨v_R⟩ 5.8 vs 5.2;
  - ⟨v_φ⟩ 4.9 vs 4.3;
  - σ_R 3.4 vs 3.7;
  - σ_φ 3.2 vs 3.0 km/s.
  - So ~2.4 km/s (in quadrature) of unresolved structure in the means, and ≤ 1.2 km/s in the dispersions.
- What is left out, as mode amplitudes of the true maps per ring (|z| < 1, R < 6; median and max; pool noise ≈ 0.9):
  - m = 1: 2.3 (4.5) for ⟨v_R⟩ and 2.1 (4.5) for ⟨v_φ⟩ — a lopsided part of the N-body. An even-m bar model cannot
    produce it, and the even-m fit ignores it by construction. It is visible as a top/bottom pattern in the ⟨v_φ⟩
    truncation panel.
  - m = 6: 1.5 (2.9) and 1.6 (4.2).
  - m = 3 and m = 8: ≈ 1, i.e. at the noise level.
  - All are ≲ 0.5× the mock's per-ring coefficient error (~5 km/s).

**3–4. The joint bootstrap covariance is miscalibrated in sparse blocks.**
- Test: 200 independent 50k mocks drawn from the same particles give the true sampling covariance.
- Proposed scheme, χ²/N of mock − true coefficients (expected 0.97 with a correct covariance):

  | layer (stars per block) | real mock, bootstrap cov | real mock, true cov | 200 independent mocks, bootstrap cov (mean, 16–84%) |
  |---|---|---|---|
  | \|z\| 0–1 (674–5538) | 1.09 | 1.07 | 1.02 (0.94–1.12) |
  | \|z\| 1–2 (85–513) | 1.49 | 1.02 | 1.25 (1.12–1.37) |
  | \|z\| 2–3 (50–60) | 1.52 | 0.64 | 2.19 (1.56–2.90) |
  | all R < 6 | **1.31** | **1.00** | — |

- Diagonal variances (bootstrap / true):
  - 0.96–1.04 at |z| < 1;
  - 0.92–1.10 at |z| 1–2;
  - 0.69–1.02 at |z| 2–3.
- So at |z| 1–2 the excess comes from the estimated correlations. The joint covariance (19 terms) is estimated from
  85–513 stars, and its inverse is too large. Hartlap only corrects for the 300 bootstraps, not for the few stars.
- Same independent mocks:
  - per-field covariance: 0.99 / 1.13 / 1.75;
  - diagonal only: 0.95 / 1.01 / 1.24.
  - Diagonal-only is calibrated on average but ignores the mean–dispersion correlations (−0.4 to −0.5), so it
    double-counts.
- **Consequence 1: the |z| ≥ 1 blocks currently get ~25–50% too much weight in the likelihood.**
- **Consequence 2: the truth's χ²/N = 1.50 is mostly the error model, not the model.**
  - Truth library vs mock 1.50 ≈ mock vs true N-body 1.31 + truth library vs true N-body 0.18 (all with the
    bootstrap covariance).
  - With the true covariance: mock vs true 1.00, truth library vs true 0.16.
  - The library's misfit is concentrated in the m = 0 dispersion terms (σ_R² 0.56, σ_z² 0.50, σ_φ² 0.40 per term,
    against 0.07–0.13 for m = 2, 4). That is the "hot library".
**Why the |z| 1–2 ⟨v_R⟩ reconstruction from the mock looks broken (2026-10-28, user question).**
- Two map columns were added to the figures:
  - the 50k mock binned directly in the same pixels: median 4 stars per 0.5 kpc pixel at |z| 1–2, and 5 per
    0.25 kpc pixel at |z| < 1;
  - the m ≤ 4 reconstruction from all 1.49 M particles.
- From all particles the quadrupole comes out cleanly at both layers. So the method and the phases are right; the
  mock is noise-limited.
- Signal-to-noise per ring (R < 6; true amplitude / mock 1σ error; median, range):

  | term | \|z\| 0–1 | \|z\| 1–2 | \|z\| 2–3 |
  |---|---|---|---|
  | ⟨v_R⟩ m = 2 | 3.9 (0.6–4.8) | **1.1 (0.2–1.7)** | 0.3 |
  | ⟨v_φ⟩ m = 2 | 3.8 (0.4–11) | 1.5 (0.2–7.0) | 0.2 |
  | σ_R² m = 0 | 23 (17–60) | 10 (5.9–18) | 3.7 |
  | σ_R² m = 2 | 6.5 (1.1–8.7) | 1.0 (0.1–4.0) | 0.4 |
  | σ_φ² m = 2 | 3.7 (0.4–11) | 1.9 (0.3–3.1) | 0.6 |

- At |z| 1–2 each 0.3 kpc ring's ⟨v_R⟩ quadrupole is measured at about 1σ, so the per-ring reconstruction is mostly
  noise. Because each ring is fitted independently, that noise shows up as arcs.
- The dispersion maps look good because their contrast is the m = 0 radial profile, measured at S/N 10–23 per ring.
  Their m = 2 parts are as noisy as ⟨v_R⟩.
- The pulls (std 0.94–1.10) confirm these are noise of the stated size, not a bug.
- Options, not yet done:
  - bigger blocks at |z| ≥ 1 (e.g. ~1 kpc rings at |z| 1–2 for ≳ 700 stars per block, drop |z| 2–3);
  - a model-based covariance (mock-sized draws from a reference library, one random snapshot per orbit);
  - shrinking the joint covariance towards per-field.

## 2026-10-28 — Focused global search: final results on all 257 points

- All 257 integrations finished at 11:03. The final post-processing (`postprocess_final.log`) re-used the 173 points
  already analysed.
- Truth still ranks first on the proposed per-star scheme.
  - The best other point is now #235 (Ω 25.71, φ 27.7°, S 1.17, f 0.69) at ΔlogL −0.13.
  - Then #245 (26.04, 28.1°, 1.32, 0.59) at −0.73, and #15 (26.77, 27.6°, 0.82, 1.50) at −0.80.
  - 9 points lie within −2 and 20 within −4.5.

| likelihood (256 Sobol points) | \|Ω_b\| | φ_b [°] | S | bar_frac | LOO (32 best) |
|---|---|---|---|---|---|
| per-star, proposed | 26.06 +0.86/−0.78 | 27.3 +3.0/−3.1 | 1.06 +0.25/−0.17 | 0.87 +0.31/−0.25 | 0.45 |
| per-star, no σ m = 0 | 25.61 +1.17/−0.95 | 27.8 ± 3.3 | 1.01 +0.23/−0.16 | 0.94 +0.38/−0.31 | 0.33 |
| sector GLS, proposed | 26.18 +0.81/−0.76 | 27.8 ± 2.8 | 1.13 ± 0.21 | 0.84 +0.34/−0.21 | 0.57 |
| polar-cell, means + disp | 26.07 +1.25/−1.05 | 27.3 ± 4.3 | 0.98 +0.22/−0.16 | 0.92 +0.41/−0.29 | 0.36 |

- These are within 0.05σ of the 173-point posteriors; the extra 84 points mainly improved the emulator (LOO
  0.86 → 0.45).
- These still use the bootstrap covariance that over-weights |z| ≥ 1 (see the ground-truth check).

## 2026-10-28 — Why is Ω_b well constrained but S and bar_frac are not?

- Script: `scripts/analyse_bar_length_strength_degeneracy.py`.
  - It uses the same emulator and seeds as the corner. Run on the 173-point table, it reproduces the reported
    posterior exactly.
- Numbers: `results/test1_nbody_qmc_focused/bar_length_strength_degeneracy_logLs_fourier_stars_R0to6_vR_m24_vphi_sigR_sigphi_m024.json`.
- Figure: `figures/test1_nbody_qmc_focused_bar_length_strength_degeneracy_logLs_fourier_stars_R0to6_vR_m24_vphi_sigR_sigphi_m024.png`.
  - Left: posterior in (S, bar_frac) with curves of fixed bar m = 2 potential.
  - Middle: fractional width vs R.
  - Right: Q_T(R) posterior.
- All on the 256 Sobol points, proposed per-star scheme.

**1. S and bar_frac trade off: corr(ln S, ln f) = −0.65.**

| parameter | marginal 1σ | conditional 1σ (others fixed at the max) | ratio |
|---|---|---|---|
| \|Ω_b\| | 0.82 km/s/kpc (3.1%) | 0.58 (2.2%) | 1.42 |
| φ_b | 3.0° | 3.1° | 0.99 |
| S | 19% | 9.7% | 1.97 |
| bar_frac | 32% | 17% | 1.90 |

- The degeneracy doubles the S and bar_frac widths.
- Best-measured combination: **bar_frac · S^2.06, to 12.7%**. The orthogonal direction is uncertain to 33%.
- The evaluated points (not the emulator) lie on the same ridge. The best four after the truth have
  f · S^2.06 = 0.95, 1.04, 1.00, 0.95 (#235, #245, #15, #42).
- Ω_b correlates with bar_frac (+0.49) but not with S or φ_b (|r| ≤ 0.04). That is why its marginal width is 1.4× its
  conditional one.

**2. Even with the others fixed, the likelihood is much less sensitive to S and bar_frac than to Ω_b.**
- From the conditional widths, a 10% change gives a tempered ΔlogL of about:
  - −10 for Ω_b;
  - −0.5 for S;
  - −0.2 for bar_frac.

**3. The data do not pin the bar force at any single radius** (my first guess, now ruled out).
- The bar part of a trial potential is bar_frac · Φ_bar(r/S). The AGAMA scale convention was checked to 6×10⁻⁶.
- So Q_T(R) = 2 bar_frac A₂₀(R/S) / (R |dΦ₀/dR|). Its posterior width is ≥ 24% at every R (minimum at R = 4.0 kpc),
  worse than S alone.
- The ridge f ∝ S^−2.06 has the slope of the fixed-potential curve at R ≈ 5–5.5 kpc near S = 1. But those curves bend
  (slope −3.1 to −1.4 over S 0.8–1.6), so no single-radius force is constant along the ridge.
- True Q_T peaks at 0.10 at R = 2.5 kpc. Posterior at 4 kpc: 0.079 +0.020/−0.017 (truth 0.087).

**Context.**
- Tempering inflates every width by (2 N_data)^¼ = 6.4×; the ratios between parameters are unaffected.
- Posterior width relative to the flat prior's in the box: Ω_b 4.2×, φ_b 2.3×, S 1.5×, bar_frac 1.4× narrower.
- Untested idea for the physics: the bar's non-axisymmetric force is at most 10% of the radial force (Q_T ≤ 0.10), so a
  17% change in bar_frac changes the in-plane force by ≤ 1.7%, while Ω_b enters every star's motion in the bar frame.
- A local Fisher analysis would test this. It would use the library coefficients' derivatives with respect to the
  parameters, estimated from the Sobol points near the truth, and show which fields, terms and radii carry the
  information on each parameter.

## 2026-10-28 — Data vs model Fourier coefficients (do the models fit?)

- Script: `scripts/plot_fourier_coefficients_data_vs_models.py`; numbers in
  `results/test1_nbody_qmc_focused/fourier_coefficients_data_vs_models.json`.
- Figures: `figures/test1_nbody_qmc_focused_fourier_coefficients_data_vs_models_absz_0to1.png` and `..._absz_1to2.png`.
  - Rows: ⟨v_R⟩, ⟨v_φ⟩, σ_R, σ_φ. Columns: m = 0, cos 2φ, sin 2φ, cos 4φ, sin 4φ, per 0.3 kpc ring.
  - Data: the 50k mock with bootstrap errors.
  - Models:
    - #0, the truth (best of 257);
    - ridge points #235 (S 1.17, f 0.69) and #15 (S 0.82, f 1.50);
    - #17, rejected: Ω 33.4, near truth otherwise, ΔlogL −26.
  - Grey: the same fit to all 1.49 M N-body particles.
  - σ terms are shown as σ₀ = √c₀ and c_m/2σ₀ in km/s.
- **The truth model fits.** Mean per-panel χ²/N (diagonal errors, R < 6, the 19 panels in the likelihood): 1.11 at
  |z| < 1 and 1.08 at |z| 1–2. It tracks both the data and the N-body line in every term.
- **The symmetry holds in the data.** ⟨v_R⟩ cos terms and the ⟨v_φ⟩/σ sin terms scatter around zero. The bar signal
  is in ⟨v_R⟩ sin 2φ (peak ≈ 22 km/s at R ≈ 3.5 kpc) and in the cos 2φ / cos 4φ terms of ⟨v_φ⟩, σ_R, σ_φ.
- **The rejected pattern speed fails visibly**: mean χ²/N 3.65 (|z| < 1) and 1.73 (|z| 1–2). Worst panels at |z| < 1:
  - ⟨v_φ⟩ cos 2φ: 12.9 (its trough is −22 km/s, against −45 in the data);
  - σ_R cos 2φ: 10.2 (≈ 12 against ≈ 24 km/s);
  - σ_φ cos 2φ: 9.4;
  - ⟨v_φ⟩ m = 0: 8.8 (rotation curve ~10 km/s too high at R 1–4);
  - ⟨v_R⟩ sin 2φ peak: ≈ 10 against 22 km/s.
- **The ridge models are almost indistinguishable from the truth**: mean χ²/N 1.18 and 1.18 at |z| < 1, and 1.07 and
  1.06 at |z| 1–2.
  - Their departures are within the error bars: ⟨v_R⟩ sin 2φ peak ≈ 18–20 against 22, and ⟨v_φ⟩ cos 2φ / cos 4φ near
    R ≈ 1–2 and 4 kpc.
  - In the σ ring averages they do *better* than the truth: σ_R m = 0 1.51 (#15) vs 1.87; σ_φ m = 0 0.84 (#235)
    vs 1.18. That is the hot-library effect.
  - This is the S–bar_frac degeneracy seen directly in the data space.
- The data are plotted at 27°. The models' own angles move the data coefficients by ≤ 0.29σ (#235, #15) and 0.49σ
  (#17), and the per-panel χ² uses each model's own data.

## 2026-10-28 — Test 2b: Mira-like distance errors (mock and first look)

**Error level from the DR3 Mira catalogue** (`data/gaia_dr3_lpv_mira.csv`, column `DM_err`).
- With the usual cut σ_DM < 0.4: 54,573 of 55,074 stars (99.1%).
- **Median σ_DM = 0.2654 mag** (16–84%: 0.233–0.292). That is a fractional distance error of
  ln(10)/5 × 0.2654 = **12.2%**.
- The catalogue's median `luminosity_distance_err / luminosity_distance` is also 0.1222.
- R < 8 kpc subset: 0.2645 mag (12.2%). Stars with a Gaia RV: 0.2115 mag.

**Mock.**
- Script: `scripts/make_mock_distance_error.py` (new helper `observe.scatter_distance_modulus`).
- File: `mock/nbody_mock_distance_error_sigmaDM0.265_R8_N50k.hdf5`.
- Same 50k stars as the perfect mock (selected on true R < 8 kpc).
- Error model: DM_obs = DM_true + 0.2654 N(0, 1) for every star (log-normal in distance); l, b, proper motions and
  v_los are exact.
- Observed x..vz, d are stored under the usual names, and true values as `<name>_true`. Seed 2029.
- Converting back at the true distance reproduces the perfect mock to 6×10⁻¹³.
- Size of the smearing:
  - d_obs / d_true − 1: std 0.124 (16–84%: −0.114 to +0.129);
  - 3D position shift: median 0.66 kpc (84%: 1.48);
  - |R_obs − R_true|: median 0.37 kpc, more than one 0.3 kpc ring;
  - observed R > 8 kpc: 2.7%.

**What the errors do to the Fourier coefficients.**
- Script: `scripts/plot_distance_error_effect_on_fourier_coefficients.py`; numbers in
  `results/test1_nbody_qmc_focused/distance_error_effect_on_fourier_coefficients.json`.
- Figures: `figures/test1_nbody_distance_error_fourier_coefficients_perfect_vs_smeared_absz_{0to1,1to2}.png`.
- χ²/N against the truth model (proposed scheme, joint covariance):
  - perfect data 1.50;
  - **smeared data 4.61** with no correction;
  - **1.41** when the truth library is "observed" with the same errors.
- To observe the library: each sample with true R < 8 is rotated to the MW frame, seen from the Sun, given
  σ_DM = 0.265 and converted back; samples landing at R > 8 drop out, as the data do.
- Without correction, per field and term (smeared / forward-modelled):
  - σ_φ² m = 0: 20.0 / 1.74;
  - σ_z² m = 0: 17.4 / 1.62;
  - σ_R² m = 0: 10.6 / 1.45;
  - ⟨v_φ⟩ m = 0: 7.4 / 1.06 (rotation curve ~10 km/s low at R 1–4).
- The smearing also creates terms that the bar's symmetry forbids, because it runs along lines of sight from the Sun,
  27° from the bar axis:
  - ⟨v_R⟩ cos 2φ down to −20 km/s at R 1–2;
  - σ_R and σ_φ sin 2φ and sin 4φ of +10 to +25 km/s.
  - The forward-modelled truth reproduces all of them.
- Data errors grow by 5% (⟨v_R⟩) to 47–55% (σ_φ², σ_z²).
- **Caveat.** This forward model starts from the true positions (the truth library). Real data give only smeared
  initial conditions, so the orbits themselves start from a smeared, non-equilibrium distribution. That part is not
  yet tested.

## 2026-10-28 — Test 2b: orbits from distance-smeared stars (one orbit per star fails)

- Script: `scripts/test2b_smeared_initial_conditions.py`; numbers in `results/test2b/smeared_initial_conditions.json`.
- Figures: `figures/test2b_smeared_initial_conditions_fourier_coefficients_absz_{0to1,1to2}.png`.
- Set-up:
  - The smeared mock (σ_DM = 0.265) was integrated in the true potential at the true Ω_b and φ_b: one orbit per star,
    accuracy 10⁻⁵, 1 Gyr, 65 s.
  - Trajectory: `~/mira_dr4_runs/test2b/traj_smeared_ics_true_potential.npy`.
  - Everything is compared with the smeared data (per-star Fourier fit, 300 bootstraps).

| library (true potential) | χ²/N, proposed scheme | σ_R² m = 0 | σ_φ² m = 0 | σ_R² m = 2, 4 | ⟨v_φ⟩ m = 0 |
|---|---|---|---|---|---|
| (a) smeared initial conditions, as is | **11.99** | 43.1 | 20.0 | 8.4 | 7.0 |
| (b) smeared initial conditions, observed again | **13.43** | 58.5 | 47.3 | 3.4 | 10.0 |
| (c) true initial conditions, observed (target) | **1.41** | 1.4 | 1.7 | 0.96 | 1.06 |
| (d) true initial conditions, as is (no correction) | 4.61 | 10.6 | 20.0 | 4.5 | 7.4 |

- **(a) is worse than doing nothing (d).** Started from the smeared stars, the library phase-mixes in the bar potential
  into a bar-symmetric state.
  - The terms the symmetry forbids, which the data keep, vanish: σ_R and σ_φ sin 2φ ≈ 0 against +15 to +25 km/s, and
    ⟨v_R⟩ cos 2φ.
  - The bar response weakens: σ_R cos 2φ peaks at ≈ 13 against ≈ 25 km/s, and ⟨v_R⟩ sin 2φ at ≈ 12 against ≈ 20.
  - It is hotter than the data in σ_R at R > 2.5 kpc (by 5–10 km/s).
- **(b) puts the forbidden terms back but applies the errors twice.** The ring-averaged dispersions are far too hot.
- **The drift is fast.** Proposed-scheme χ²/N of (a) by time window:
  - 8.2 in 0–0.1 Gyr;
  - 11.7 in 0.25–0.5 Gyr;
  - 13.2 in 0.5–0.75 Gyr;
  - 13.4 in 0.75–1 Gyr.
  - For (b): 15.8, 13.2, 15.2, 15.7.
  - At t = 0, (a) is the data themselves, so the smeared stars leave their starting distribution within tens of Myr.
- **Conclusion.** One orbit per smeared star does not work: the smeared distribution is far from a steady state of the
  true potential. The orbits need initial conditions whose distribution matches the true one; then (c) shows that
  observing the library with the errors fixes the comparison.
- Candidates, not yet run:
  - several orbits per star, with distances drawn from each star's distance posterior (a prior along the line of
    sight is needed);
  - iterating with the library's own density as that prior;
  - a library that does not start from the data stars.

## 2026-10-28 — Test 2b: posterior distance draws as initial conditions (best case; does not solve it)

- Script: `scripts/test2b_posterior_distance_draws.py`; numbers in `results/test2b/posterior_distance_draws.json`.
- Figure: `figures/test2b_posterior_distance_draws_fourier_coefficients_absz_0to1.png`.
- **Method.** Five distances per smeared star, drawn from its distance posterior on a ±4σ grid in DM. The prior is the
  true N-body: 1.44 M star particles at R < 8, without the mock's own 50k stars; k = 64 nearest-neighbour estimates.
  - A, density prior: likelihood × ρ(x(d)) d².
  - B, full phase-space prior: likelihood × f(x(d), v(d)) d⁴, using the measured proper motions and v_los; 6D metric
    40 km/s ≙ 1 kpc. Exact draws from B would reproduce the true distribution.
  - 250k orbits each in the true potential: 427 s (A) and 402 s (B). Trajectories in `~/mira_dr4_runs/test2b/`.
- Distances: the posterior means are closer to the truth than the observed distances (median |error| 6.0% for A and
  5.4% for B, against 8.2%). Single draws scatter like the errors, as they should.

| initial conditions | t = 0 draws vs perfect data, χ²/N | library observed vs smeared data, χ²/N | by window (0–0.1 / 0.25–0.5 / 0.5–0.75 / 0.75–1 Gyr) |
|---|---|---|---|
| smeared stars, 1 per star | 15.6 | 13.4 | 15.8 / 13.2 / 15.2 / 15.7 |
| draws A, density prior | **19.7** | **8.7** | 12.8 / 8.9 / 9.1 / 9.5 |
| draws B, full phase-space prior | **4.5** | **4.1** | 3.3 / 4.0 / 3.9 / 4.0 |
| true positions (target) | — | 1.41 | 1.57 / 1.52 / 1.48 / 1.40 |

- **Even the best case fails.** B leaves χ²/N ≈ 4, against 1.4 for the true positions.
  - The m = 2, 4 terms are close (1.0–1.3 per field).
  - The ring averages are too hot: σ_R² m = 0 10.6, σ_φ² m = 0 12.6, ⟨v_φ⟩ m = 0 3.7. σ_R and σ_φ are about 5 km/s
    high at R > 2.5 kpc, and the σ_R cos 2φ bar response is weaker.
  - Likely reason (not tested): the k = 64 6D estimate of f is too smooth to pin each star's distance, so draws at wrong
    distances get wrong tangential velocities.
- **A, the version we could use with a Galaxy density model, is worse at t = 0 than the smeared stars themselves**
  (19.7 vs 15.6). It ignores how f depends on velocity.
- **Conclusion.** De-smearing the initial conditions star by star needs an accurate 6D DF prior, which is the thing we
  are modelling. Even with the true N-body it leaves χ²/N ≈ 4. As the user expected, this does not solve the problem.

## 2026-10-28 — Test 2b: choosing among candidate distances by fitting the kinematic field (no discrimination)

- Script: `scripts/test2b_distance_draw_selection.py`; numbers in `results/test2b/distance_draw_selection.json`; log
  `~/mira_dr4_runs/test2b/draws_K10_fit.log`.
- **Idea (user):** integrate several candidate distances per smeared star and choose among them so that the observed
  model reproduces the observed field.
- **Set-up.**
  - Candidates: K = 10 per star at fixed quantiles of the DM error (z = ±0.13 … ±1.64σ). 500k orbits per trial
    potential, 650–750 s each. Potentials: #0 (truth), #17 (|Ω_b| 33.4; perfect data reject it at ΔlogL −26) and #15
    (S 0.82, f 1.50; ridge).
  - Library: every sample (t ≥ 0.25 Gyr, true R < 8, 1/τ) is observed with the distance errors.
  - Stored per (orbit, block): the 35 sums of G and of H for ⟨v_R⟩, ⟨v_φ⟩, ⟨v_R²⟩, ⟨v_φ²⟩.
  - χ²: our likelihood on c = G⁻¹H (19 terms per block, joint bootstrap covariance with Hartlap). 44 blocks,
    N = 836.
- **Fits (no regularisation).**
  - pick1 (user's proposal): one candidate per star; greedy coordinate descent from a random start with exact local
    χ² updates.
  - simplex: weights summing to 1 per star; softmax + L-BFGS with the analytic gradient.
  - free: positive weights (Schwarzschild-like).
- **Checks before the run:**
  - ⟨v⟩ coefficients equal the likelihood code's (difference 0);
  - analytic gradient matches finite differences (relative ≤ 2×10⁻⁶);
  - greedy running χ² equals a full recomputation.

| χ²/N | #0 truth | #17 wrong Ω_b | #15 ridge |
|---|---|---|---|
| uniform weights (all 10 candidates) | 32.4 | 31.3 | 30.7 |
| pick1: random start → final | 35.6 → **0.0002** (22 sweeps) | 31.4 → **0.0002** (16) | 31.9 → **0.0001** (9) |
| simplex | **0.0000** (159 iterations) | **0.0000** (126) | **0.0000** (100) |
| free | **0.0001** (300) | **0.0004** (300) | **0.0000** (300) |
| reference: truth library from true positions | 1.62 | — | — |

- **Every method fits every potential to χ²/N ~ 10⁻⁴**, including a pattern speed that perfect data reject at
  ΔlogL −26. So there is no discriminating power. This confirms the capacity argument: 50k choices against 836 numbers.
  Without fitting, the uniform-weight library does not separate them either (truth 32.4 vs 31.3 and 30.7).
- **The chosen distances are not the true ones.**
  - pick1: median |d/d_true − 1| = 9.5% (#0), 9.4% (#17), 9.4% (#15). That is worse than the observed 8.2%, although
    the nearest candidate is within 1.1% of the truth (median).
  - pick1 slightly prefers the nearest candidate (−1.64σ: 6,247 stars at #0, against 4,600–5,500 for the others).
  - simplex: weighted-mean errors of 7.1%, 7.7% and 7.2%; 4.6, 2.5 and 4.4 effective candidates per star.
- **Conclusion.** Free per-star choices among candidate distances have far more freedom than the moment data constrain.
  Any useful version needs far fewer free parameters than data terms (e.g. weights as a smooth function of orbit
  properties), or many more constraints.
- The per-orbit sums are saved (`~/mira_dr4_runs/test2b/draws_K10_features_NNN.npz`; trajectories
  `draws_K10_traj_NNN.npy`), so other weighting schemes on these libraries need no new integrations.

## 2026-10-28 — Test 2b: how large a distance error can the current method take?

- Scripts: `scripts/test2b_distance_error_truth_only.py` (cheap check, used) and `scripts/test2b_distance_error_tolerance.py`
  (bias scan with ± offsets; stopped after level 0 and three 2.5% points; trajectories kept in
  `~/mira_dr4_runs/test2b/tolerance/`).
- Method: the current method unchanged (orbits from the observed stars, proposed Fourier scheme, joint bootstrap
  covariance), in the true potential. Every level uses the same normal deviates, scaled.

| fractional distance error (σ_DM) | χ²/N at the truth | extra χ² vs perfect data | tempered ΔlogL (1σ = −0.5) |
|---|---|---|---|
| 0% | 1.50 | 0 | 0 |
| 2.5% (0.054 mag) | 1.64 | +89 | **−1.08** |
| 5% (0.109 mag) | 2.69 | +1019 | **−12.3** |
| 12.2% (0.265 mag, DR3 Miras) | 11.99 | ≈ +9000 | ≈ −110 |

- The extra misfit rises steeply: from 2.5% to 5% it grows by 11.5×, about the power 3.5 of the error.
- It reaches the 1σ step of the tempered likelihood (Δχ² = √(2N) ≈ 41) at about **2% distance error
  (σ_DM ≈ 0.04 mag)**, by interpolation.
- Above that, the misfit the distance errors cause at the truth exceeds what a 1σ change of the potential produces.
- This measures the size of the damage, not its direction (bias vs broadening). The bias scan was stopped because the
  machine was shared and the threshold was already clear.
- Perfect-data baseline of the bias scan (level 0, ± offsets): shifts of the maximum from the data noise alone were
  Ω_b +0.30 km/s/kpc (0.46σ), φ_b +0.2° (0.06σ), ln S −0.03 (−0.23σ) and ln bar_frac −0.07 (−0.45σ).
- Side result: the library from the true positions against the 2.5% smeared data gives χ²/N 1.36, lower than 1.50 on
  perfect data, because the smearing heats the data towards the hot library.
- **Conclusion.** With one orbit per observed star, the method needs distances to about 2% (≈ 0.04 mag). DR3 Mira
  distances (12.2%) are about 6× too uncertain.

## 2026-10-28 — Test 2b: are the bootstrap errors still right with distance errors? (7.5%)

- Script: `scripts/check_bootstrap_errors_with_distance_errors.py`; numbers in
  `results/test2b/bootstrap_errors_with_distance_errors.json`.
- Method:
  - Truth: 200 independent 50k mocks drawn from the 1.49 M N-body particles, each with its own σ_DM = 0.163 mag
    errors, fitted like the data at 27°.
  - Population value: all particles, smeared once.
  - Compared with the 300-bootstrap covariance of the 7.5% mock.
- Why the bootstrap should work: each smeared star is an independent draw from the population convolved with the
  error law, so resampling the smeared stars measures sampling noise and distance-error noise together.
- Variance ratio bootstrap/true (median per field):
  - |z| < 1: 0.99–1.04;
  - |z| 1–2: 0.99–1.07;
  - |z| 2–3 (4 blocks, 50–60 stars): 0.58–0.93.
- χ²/N of the mock against the population (proposed scheme):
  - bootstrap covariance: 1.19 / 1.29 / 1.61 for the three layers, 1.28 overall;
  - true covariance: 1.16 / 1.05 / 0.66, 1.06 overall.
  - This is the same sparse-block correlation problem as on perfect data; the distance errors don't cause it.
- Distance errors inflate the coefficient errors (|z| < 1, relative to the perfect mock) by:
  - ⟨v_R⟩ 1.00×, ⟨v_φ⟩ 1.06×, σ_R² 1.08×, σ_φ² 1.20×, σ_z² 1.19×.
- So the data errors include the distance errors correctly. The truth's χ²/N of 5.3 at 7.5% is model misfit (orbits
  from the observed stars), not underestimated errors. These errors cover the data only, not the library's dependence
  on the noisy initial conditions.
- **The "real observation" recipe double-counts** (user's proposal: a Monte Carlo over each star's distance error,
  300 re-draws of DM_obs + σ_DM N(0, 1), co-added to the bootstrap). Variance ratio against the true scatter
  (|z| < 1; |z| 1–2 is similar):

  | field | Monte Carlo alone | bootstrap alone | co-added |
  |---|---|---|---|
  | ⟨v_R⟩ | 0.81 | 1.03 | 1.85 |
  | ⟨v_φ⟩ | 0.88 | 1.04 | 1.96 |
  | σ_R² | 1.00 | 1.02 | 2.05 |
  | σ_φ² | 1.23 | 1.00 | 2.22 |

  - χ²/N of the mock against the population: 0.53 with the co-added covariance, against 1.06 with the true one and
    1.28 with the bootstrap alone.
  - At 7.5% the distance re-draws (median shift 0.41 kpc) move most stars between 0.3 kpc rings. So the Monte Carlo on
    its own already re-samples each ring and reproduces 81–123% of the total variance.
  - A Monte Carlo is the right tool only for errors the bootstrap cannot see: errors correlated between stars, e.g. the
    zero point of the period–luminosity relation (one shift for all stars per draw).

## 2026-10-28 — Test 2b: truth χ²/N at 7.5% with the co-added Fourier error (user's recipe)

- Script: `scripts/test2b_coadded_errors_truth_chi2.py`; numbers in `results/test2b/coadded_errors_truth_chi2.json`.
- Error (user's recipe for a real observation): C_MC + C_boot.
  - C_MC: 300 re-draws of every observed star's distance (DM_obs + σ_DM N(0, 1)) propagated to the Fourier
    coefficients.
  - C_boot: the 300-bootstrap covariance of the unsmeared data, as in Test 1.
  - Hartlap factor with 300 samples.
- Proposed scheme, true potential, library from the observed stars; 817 terms (blocks usable in both data sets).

| error | library observed again | library as is |
|---|---|---|
| **C_MC + C_boot(unsmeared data)** | **2.18** | **2.20** |
| C_MC + C_boot(observed data) | 2.09 | 2.05 |
| C_boot(observed data) only | 5.40 | 5.07 |

- The perfect-data reference is 1.50 (bootstrap). The mock check above found this co-added covariance about 2× the
  true scatter in variance.
- The co-added error needs computing only once. At another trial angle, each mode's (cos, sin) pair rotates by
  m Δφ_b, and rings, layers, v_R and v_φ are unchanged. So c' = T c and C' = T C Tᵀ exactly; checked against the data
  fits saved at each angle (max difference 1.3×10⁻¹⁰). Rescoring: `scripts/test2b_qmc_7p5_rescore_coadded.py` →
  `results/test2b_qmc_7p5/evals_coadded.csv`.
- **First 10 points (truth + 9 old Sobol) with the co-added error:** one point beats the truth.
  - #5 (Ω 29.48, φ 25.8°, S 1.06, f 1.28): χ²/N 2.105 vs 2.176 for the truth, ΔlogL **+0.71** (observed-again
    library); +0.07 with the library as is.
  - On perfect data, #5 was ΔlogL −5.3.
  - The other 8 points are worse than the truth: −3.8 to −26.5.

## 2026-10-29 — Test 2b: the current method on a 7.5% distance-error mock (full focused Sobol grid)

- Scripts: `scripts/test2b_qmc_distance_error_run.py`, `scripts/test2b_qmc_7p5_rescore_coadded.py`.
  - Tables: `results/test2b_qmc_7p5/evals.csv` (bootstrap error) and `evals_coadded.csv` (co-added error).
  - Emulator runs `test2b_qmc_7p5` and `test2b_qmc_7p5_coadded`.
- Set-up:
  - Mock `mock/nbody_mock_distance_error_sigmaDM0.163_R8_N50k.hdf5`: σ_DM 0.163 mag, i.e. 7.5% (std of
    d_obs/d_true 7.54%); median position shift 0.41 kpc.
  - At all 257 points of the focused grid, the observed stars were integrated (9.8 h, finished 07:00).
  - Library: observed again with the same error (user's choice), and as is.
  - Proposed per-star Fourier scheme.
  - Error: co-added (user's recipe: distance Monte Carlo + bootstrap of the unsmeared data), or the bootstrap of the
    observed data.
- Truth: χ²/N 2.18 (co-added, observed again). Points better than the truth: 17 of 256 (observed again) and 22 (as
  is). Best: #248 (Ω 29.1, φ 24.3°, S 0.92, f 1.55) +2.24; #120 (29.0, 19.8°, 0.74, 1.96) +2.03; #180 (27.8, 20.0°,
  0.79, 1.53) +1.88.

| posterior (GP emulator, 256 Sobol) | \|Ω_b\| | φ_b [°] | S | bar_frac | LOO |
|---|---|---|---|---|---|
| perfect data (reference) | 26.06 +0.86/−0.78 | 27.3 ± 3.0 | 1.06 +0.25/−0.17 | 0.87 +0.31/−0.25 | 0.45 |
| **7.5%, co-added error, observed again** | **28.54 +1.95/−1.66** (−1.4σ) | **23.3 +4.7/−4.4** (+0.8σ) | **0.90 +0.23/−0.14** (+0.6σ) | **1.41 +0.38/−0.44** (−1.0σ) | 0.53 |
| 7.5%, co-added error, as is | 27.57 +1.89/−1.40 (−0.9σ) | 22.5 +5.1/−4.3 (+0.9σ) | 0.91 +0.22/−0.15 (+0.5σ) | 1.43 +0.39/−0.46 (−1.0σ) | 0.61 |
| 7.5%, bootstrap error, observed again | 28.52 +1.81/−1.34 (−1.6σ) | 22.7 +3.5/−3.3 (+1.3σ) | 0.84 +0.13/−0.09 (+1.4σ) | 1.63 +0.25/−0.36 (−2.1σ) | 1.31 |
| 7.5%, bootstrap error, as is | 27.39 +1.24/−0.84 (−1.3σ) | 21.4 +3.5/−3.4 (+1.6σ) | 0.87 +0.13/−0.10 (+1.1σ) | 1.55 +0.31/−0.37 (−1.6σ) | 1.55 |

(σ offsets are truth − median in units of the posterior half-width.)
- **All four shift the same way: faster, shorter and stronger bar at a smaller angle.** With the co-added error:
  Ω_b +2.5 km/s/kpc (+10%), φ_b −3.7°, S −10%, bar_frac +41%. The posterior is about 2× wider than on perfect data,
  and the truth lies within 1.4σ in every parameter.
- **The posterior is cut by the grid box.** The Ω_b marginal still rises at the upper edge (32), and bar_frac at 2.0.
  The box was chosen around the perfect-data posterior, so the medians and widths above are box-limited and the real
  shift may be larger.
- Figures: `figures/test2b_qmc_distance_error_7p5_coadded_error_emulator_corner_logLs_{observed,asis}.png`,
  `..._logl_corner_...`, and the bootstrap-error versions
  `figures/test2b_qmc_distance_error_7p5_emulator_corner_logLs_fourier_stars_R0to6_vR_m24_vphi_sigR_sigphi_m024_{observed,asis}.png`.

## 2026-10-29 — Test 2: mock with distance errors and a DR3-Mira-like selection function

- Recipe (user):
  1. smear the distances of all N-body star particles first;
  2. select them so they follow the DR3 Miras in (l, b);
  3. and in their radial distribution.
- Script: `scripts/make_mock_selection.py`; mock `mock/nbody_mock_selection_sigmaDM0.163_N50k.hdf5`.
- Figure: `figures/test2_nbody_mock_selection_vs_dr3_miras_sigmaDM0.163.png`.
- **Steps.**
  - All 2 M star particles are observed with σ_DM = 0.163 mag (7.5%; l, b, proper motions and v_los exact;
    seed 2031). Particles with observed R < 8 kpc enter.
  - Target: DR3 Miras with DM_err < 0.4 and catalogue R < 8 kpc (45,206).
  - Selection function on observed quantities: S(l, b, d) = S_sky[HEALPix nside 32] × S_dist[0.25 kpc bins in
    heliocentric d] × S_R[0.25 kpc bins in Galactocentric R].
  - Fitted by iterative proportional fitting (10 cycles) to the three target margins, scaled to 50k expected stars.
  - Each particle is kept with probability min(S, 1) (seed 2032). The S tables are stored in the file, so S can be
    evaluated anywhere.
- **Result: 50,281 stars; no particle needed S > 1.** Sky-map correlation with the Miras 0.997. Medians:
  - distance: 8.04 vs 8.02 kpc;
  - R: 3.33 vs 3.33 kpc;
  - |b|: 3.41° vs 3.39°.
  - With sky and distance only, R was too concentrated (median 3.08), so R was added as a third margin.
  - True |z| > 1 kpc: 14.6%; disc particles: 89%.
- **Caveat.** The Miras' extinction gap at |b| < 1° is narrower than a HEALPix nside-32 pixel (1.8°), so the mock
  shows only a weak stripe there.
- **Not done yet: the library side.** The library must be weighted by the selection: 1/⟨S⟩ along each orbit and
  S per sample. Because S acts on observed quantities, S has to be evaluated on the library observed with the
  distance errors (or averaged over them).
- Spatial comparison: `figures/test2_spatial_mock_vs_dr3_miras_nbody_mock_selection_sigmaDM0.163_N50k.png`
  (`scripts/plot_mock_vs_dr3_mira_spatial.py`).
  - Fraction at |b| < 1°: Miras 5.1%, mock 9.1% (the extinction lane is under-resolved).
  - Fraction at |z| > 3 kpc: Miras 0.45%, mock 0.06% (absent from the N-body).
  - **Accepted by the user as good enough (2026-10-29).**

## 2026-10-29 — Pattern speed of the N-body run over 2-8 Gyr (snapshot choice for Test 2)

- Script: `scripts/measure_nbody_pattern_speed_evolution.py`; table `results/nbody_pattern_speed_evolution.csv`;
  figure `figures/nbody_pattern_speed_evolution.png`.
- Purpose: pick the snapshots for the planned faithfulness tests (10% distance errors + selection function) at
  several pattern speeds. The whole run `mock/Nbody/t_t0_*` is one secularly evolving galaxy, so different times
  give different Ω_b with the same physics.
- Method, reusing the existing mock machinery: `nbody.read_nemo` / `components` read each NEMO snapshot,
  `prepare_au18_mwframe.shrinking_sphere` centres it, the disc is spun to L_z < 0 (the mocks' MW-like frame), and
  Ω_b comes from the Dehnen, Semczuk & Schönrich (2023) Fourier method exactly as in
  `measure_au18_pattern_speed.py`. The bar is **not** rotated to −27° here, so the m = 2 phase can be compared
  between snapshots. 49 snapshots, ~4 s each.
  - Ω(R) and hence R_CR come from the snapshot's **own accelerations** (azimuthal average of a_R in a |z| < 0.25 kpc
    slab), not a spherical enclosed-mass estimate: at t = 7 this gives R_CR = 8.61 kpc against the 8.61 kpc of the
    AGAMA ground-truth potential, while the spherical estimate is 2 kpc too small.
- **Validation:** at t = 7 the script returns Ω_p = 26.0170 ± 0.1933, R_bar = 5.00 kpc, R_CR = 8.608 kpc, against
  `results/nbody_ground_truth.json`'s 26.0168 ± 0.1926, 5.00 and 8.615 — the same numbers to 4 significant figures.

| t (model) | t [Gyr] | Ω_b [km/s/kpc] | A₂^max | R_bar [kpc] | R_CR [kpc] | R_CR/R_bar |
|---|---|---|---|---|---|---|
| 2.125 | 2.08 | 41.92 | 0.430 | 3.75 | 5.31 | 1.42 |
| 3.125 | 3.06 | 38.23 | 0.455 | 4.00 | 5.84 | 1.46 |
| 4.125 | 4.03 | 33.58 | 0.468 | 4.25 | 6.59 | 1.55 |
| 5.125 | 5.01 | 29.87 | 0.445 | 4.50 | 7.43 | 1.65 |
| 6.125 | 5.99 | 28.25 | 0.423 | 4.75 | 7.86 | 1.65 |
| **7** | **6.84** | **26.02** | **0.397** | **5.00** | **8.61** | **1.72** |
| 8.125 | 7.94 | 24.21 | 0.357 | 5.25 | 9.32 | 1.78 |

- **The bar slows steadily:** 41.9 → 24.2 km/s/kpc over 2.1–7.9 Gyr, a 42% drop, roughly linear at
  −3.1 km/s/kpc per Gyr. It is smooth, so any Ω_b in this range can be had by picking a snapshot.
- As it slows it grows and weakens: R_bar 3.75 → 5.25 kpc, A₂^max peaks at 0.47 near 4 Gyr then falls to 0.36.
  R_CR/R_bar rises 1.42 → 1.78, i.e. the bar goes from fast to slow in the usual classification.
  v_c(8 kpc) stays within 220–227 km/s, so the mass model is near enough unchanged across the range.
- **Consistency check** (`phase_check`): the snapshots are 0.122 Gyr apart, over which the bar turns ~1.25π, so the
  m = 2 phase (defined mod π) is aliased and cannot be differenced to get Ω_b — hence the single-snapshot method.
  Used in reverse, per step, it still tests Ω_b: the median residual is −1.5 ± 6.5°, i.e. a systematic Ω_b offset of
  −0.21 ± 0.91 km/s/kpc, consistent with zero. The per-step scatter (rms 36°) is the bar's own phase wobble, not a
  method error. This must be done per step: integrating across 2–8 Gyr accumulates 60π of phase, where a 1% error in
  Ω_b already wraps.
- **Caveat for the tests ahead.** Ω_b changes by ~0.4 km/s/kpc over the 1 Gyr the steady-state method integrates
  (~1.5% at t = 7). The method assumes a *steady* bar, so this is a real, if small, model mismatch, built into the
  test galaxy at every snapshot and largest at early times where the bar slows fastest.

## 2026-10-29 — Test 2 mocks: 10% distance errors, with and without the selection function, at five pattern speeds

- Scripts: `scripts/prepare_nbody_mwframe.py --time T`, `scripts/make_mock_perfect.py`,
  `scripts/make_mock_distance_error.py --frac 0.10`, `scripts/make_mock_selection.py --galaxy nbody_t<T> --frac 0.10`.
- Purpose: test the faithfulness of the method under a 10% distance error **and** a DR3-Mira-like selection
  function, across the pattern speeds the run provides (previous entry).
- **The snapshot times below are model times** (the `t_t0_<T>` file names), not Gyr: 1 model unit = 0.9778 Gyr,
  so model t = 7 is 6.84 Gyr. Both columns are given.
- **Error level:** 10% in distance, i.e. σ_DM = 0.2171 mag (σ_DM = 0.10 · 5 / ln 10), up from the 7.5%
  (0.1629 mag) of the earlier runs. `make_mock_distance_error.py` and `make_mock_selection.py` now take
  `--frac` directly.
- **Galaxy registry:** each snapshot is its own test galaxy, `nbody_t<T>` (`galaxies.nbody_name(t)`), with all its
  files tagged `nbody_t<T>_...`. `nbody` remains model t = 7 on the original un-tagged names, so every earlier
  result stays valid.

| t (model) | t [Gyr] | Ω_b [km/s/kpc] | A₂^max | R_bar | R_CR | set | N | median R |
|---|---|---|---|---|---|---|---|---|
| 2 | 1.96 | 44.25 | 0.472 | 4.25 | 5.07 | selection | 50,130 | 3.33 |
| 3 | 2.93 | 39.53 | 0.446 | 4.00 | 5.65 | selection | 50,079 | 3.31 |
| 4 | 3.91 | 33.96 | 0.472 | 4.25 | 6.49 | selection | 50,239 | 3.34 |
| 5.5 | 5.38 | 28.84 | 0.448 | 4.50 | 7.72 | selection | 50,077 | 3.32 |
| **7** | **6.84** | **26.02** | **0.397** | **5.00** | **8.61** | **selection** | **50,281** | **3.33** |
| **7** | **6.84** | **26.02** | **0.397** | **5.00** | **8.61** | **benchmark, no selection** | **50,000** | **1.88** |

- Files: `mock/<prefix>_mock_selection_sigmaDM0.217_N50k.hdf5` and, for the benchmark,
  `mock/nbody_mock_distance_error_sigmaDM0.217_R8_N50k.hdf5`
  (prefix = `nbody` for t = 7, `nbody_t<T>` otherwise). Figures
  `figures/test2_<prefix>_mock_selection_vs_dr3_miras_sigmaDM0.217.png`.
- **The selection matters a lot radially:** median R is 3.33 kpc in the selection mocks against **1.88 kpc** in the
  no-selection benchmark. The benchmark draws uniformly from the centrally concentrated R < 8 kpc particles, while
  the Miras' sky + distance selection pushes the sample outwards. This is the main thing the benchmark isolates.
- All five selection mocks reproduce the DR3-Mira target margins: sky-map correlation 0.997–0.998, median distance
  8.02–8.05 vs 8.02 kpc, median R 3.31–3.34 vs 3.33 kpc, median |b| 3.38–3.40 vs 3.39°. Fewer than 0.01% of
  particles needed S > 1.
- **Validation of the refactor.** Re-running the 7.5% selection mock on the new code reproduces the 2026-10-29 entry
  exactly (50,281 stars, sky correlation 0.997, 0.00% capped), and the rebuilt t = 7 products reproduce the recorded
  numbers: pool 1,493,610 particles at R < 8 kpc, mock split 40,023 disc / 9,977 bulge, A₂^max 0.397, R_bar 5.00 kpc.
- **Not done yet:** the potentials for the four new snapshots (`build_nbody_potential.py`, `potential_family.py`) and
  their `*_ground_truth.json`, all of which the orbit-integration stage needs. Ω_b, R_bar and R_CR above come from
  `results/nbody_pattern_speed_evolution.csv` and can serve as the truth values.
- **Still open (unchanged):** the library side of the selection function — orbits weighted by 1/⟨S⟩ and samples by
  S(x_j), with S evaluated on the library *observed* with the distance errors (section 5.2 of PIPELINE.md).

## 2026-10-29 — Test 2 mocks: spatial distribution and the v_R quadrupole

- Script: `scripts/plot_test2_mock_spatial_and_vR.py` (`--frac` picks the error level; `--mocks` any file list).
- Figures: `figures/test2_mock_spatial_10pct.png`, `figures/test2_mock_vR_quadrupole_10pct.png`.
- **Spatial** (x–y, x–z, l–b; 0.2 kpc and 1° pixels), one column per set with the DR3 Miras as reference. The five
  selection mocks track the Miras closely in all three projections. The no-selection benchmark stands out: it is
  visibly more centrally concentrated face-on and much more peaked at l ≈ 0 on the sky, which is the 1.88 vs
  3.33 kpc difference in median R seen before. The Miras' extinction lane at |b| < 1° is sharper than the mocks'
  (the known HEALPix nside-32 resolution limit).
- **v_R quadrupole.** Face-on ⟨v_R⟩ maps (|z| < 1 kpc) show the bar's quadrupole clearly in every set, and the m = 2
  amplitude and node are fitted per ring with `test1_nbody_qmc_focused_fourier_stars.fit` — the same per-star
  least-squares the likelihood uses, which fits ⟨v_R⟩(φ) rather than summing v_R cos 2φ and so is **not** biased by
  the selection function.

| set | N | N(\|z\|<1) | m=2 amp obs | true | change | node obs | node true | shift |
|---|---|---|---|---|---|---|---|---|
| t = 2 | 50,130 | 43,649 | 33.65 | 31.18 | +7.9% | −10.7° | −20.7° | +10.0° |
| t = 3 | 50,079 | 43,347 | 27.43 | 24.94 | +10.0% | −20.9° | −31.7° | +10.8° |
| t = 4 | 50,239 | 43,439 | 23.56 | 24.71 | −4.6% | −15.9° | −25.9° | +10.1° |
| t = 5.5 | 50,077 | 43,007 | 22.04 | 19.60 | +12.4% | −11.7° | −22.9° | +11.2° |
| t = 7 | 50,281 | 42,992 | 21.41 | 19.35 | +10.6% | −16.9° | −24.6° | +7.7° |
| t = 7, no selection | 50,000 | 42,177 | 22.12 | 18.75 | +18.0% | −18.6° | −23.9° | +5.3° |
| DR3 Miras (reference) | 45,206 | — | — | — | — | — | — | — |

(medians over 1 < R < 4 kpc, |z| < 1 kpc; "true" = the same stars at their true positions.)
- **The quadrupole amplitude falls with the bar's pattern speed,** 33.7 km/s at t = 2 (Ω_b 44.3) down to 21.4 at
  t = 7 (Ω_b 26.0), tracking A₂^max.
- **The 10% distance error rotates the measured node by +8 to +11° in every set,** i.e. the quadrupole appears at a
  *smaller* bar angle than the truth. The direction matches the posterior shift already seen at 7.5% (φ_b −3.7°,
  entry of 2026-10-29), so this is the same systematic seen directly in the data rather than through the posterior.
  The no-selection benchmark shifts least (+5.3°), so **the selection function roughly doubles the bias** — worth
  keeping in mind when the library-side weighting is written.
- The amplitude is *not* damped by the distance error; it rises by ~10% (+18% without selection). Smearing along the
  line of sight moves stars in R and φ, which mixes the strong inner quadrupole outwards.
- **Validation of the estimator:** on all 1,493,610 parent particles at their true positions the fit gives a node of
  −26.2° against the bar's −27.0° (the repo's density-weighted `quadrupole_node` gives −25.5°), so the shifts above
  are physical, not an artefact of the fit. On the smeared 50k benchmark the density-weighted estimator moves far
  more (−26.1° → −10.5°) than the least-squares one (−23.9° → −18.6°), another reason to prefer the latter.

## 2026-10-29 — Pipeline rebuilt and run on this machine: ground-truth potential and chi2/N at the truth

- New script: `scripts/run_single_point.py` — the per-point work of the global searches for a single parameter
  point, so one data set can be scored without launching a Sobol design. Integrates, fits the data and library
  Fourier modes, and reports chi2/N for every scheme in `fs.SCHEMES`. Resumable (re-uses a saved trajectory
  unless `--fresh`).
  - Outputs: `$MIRA_DR4_RUNS/single_point/{traj_<tag>.npy, point_<tag>.npz}` and
    `results/single_point/single_point.csv`.
  - Two library variants when the mock has a distance error, as in `test2b_qmc_distance_error_run.py`:
    `asis` (model not smeared) and `observed` (library re-observed with the same error, seed 11).
- **Ground-truth potential rebuilt here** (`build_nbody_potential.py`, `potential_family.py --galaxy nbody`,
  `measure_au18_pattern_speed.py --galaxy nbody`). The disc CylSpline is the expensive part: 172 s of the build.
  - v_c(8 kpc) = 221.1 km/s against the 222 recorded; Omega_p = 26.02 ± 0.19; R_CR = 8.60 kpc (recorded 8.615);
    R_CR/R_bar = 1.72. Resonances: ILR 3.40, CR 8.60, OLR 14.74 kpc.

| data (t = 7, no selection) | N | chi2/N, library as is | chi2/N, library observed | integrate [s] | total [s] |
|---|---|---|---|---|---|
| perfect mock | 50,000 | **1.439** | — | 162.9 | 169.8 |
| 7.5% distance error | 50,000 | **4.612** | 5.265 | 149.0 | 157.0 |
| 10% distance error | 50,000 | **8.411** | 8.910 | 148.2 | 156.1 |

(truth point, |Omega_b| = 26.02, phi_b = 27°, S = bar_frac = 1; scheme
`fourier_stars_R0to6_vR_m24_vphi_sigR_sigphi_m024`, N_data 855 (836 at 7.5%), accuracy 1e-5, 300 bootstraps.)
- **Cost on this machine** (i7-10700KF, 8 cores / 16 threads): ~150 s for 50k orbits x 1 Gyr x 41 snapshots, plus
  4.7 s for the data fit and 2 s for the library fit and chi2 — about **2.6 min per design point**, so a 257-point
  search is roughly **11 h**. The reference Apple M5 Pro took 80–95 s per integration.
- **Thread scaling measured** (10k orbits): 4 threads 178 orbits/s, 8 → 356, 12 → 391, 16 → 426. Hyperthreading is
  worth ~20% over the physical core count, so `common.py` now defaults `OMP_NUM_THREADS` to `os.cpu_count()`
  (an explicit setting or a scheduler's choice still wins). chi2 is bit-identical at 8 and 16 threads.
- **The extra misfit from the distance error** is +2712 chi2 at 7.5% and +5960 at 10% over the perfect-data value,
  a ratio of 2.20 for a 1.33x larger error, i.e. a power of 2.7. That sits between the 3.5 the earlier scan found
  at 2.5–5% and the 2.4 implied by its 5% → 12.2% points, so the steep growth flattens with error, as expected.
- **Smearing the library the same way makes the fit slightly worse, not better** (4.61 → 5.27 at 7.5%,
  8.41 → 8.91 at 10%), for the no-selection data. The 7.5% search saw the opposite ordering on the posterior, so
  this is worth watching when the selection-function runs are scored.
- **Caveat: chi2/N on perfect data is 1.439 here against the 1.498 recorded** (same N_data = 855, same mock — the
  mock reproduces exactly: pool 1,493,610, split 40,023 disc / 9,977 bulge). The likely cause is the AGAMA build:
  1.0 (May 2024) here against 1.0.156 for the recorded runs, which changes the potential expansion coefficients and
  so the orbits slightly. PIPELINE.md section 7 already flagged that bit-identical integration across machines was
  untested; this is the first measurement of the size of the difference, about 4% in chi2/N at the truth.

## 2026-10-29 — Test 2 posterior runs launched: six searches at 10% distance error (in progress)

- Scripts: `scripts/test2b_qmc_distance_error_run.py` (extended), `scripts/selection.py` (new),
  `scripts/run_test2_posteriors.sh`, `scripts/run_test2_posteriors_cluster.sh`.
- Six Sobol searches of 257 points each, then the GP emulator and corner plots, over the 10% mocks:

| run | data | machine |
|---|---|---|
| `test2_t7_nosf_10pct` | t = 7, no selection (benchmark) | workstation |
| `test2_t7_sf_10pct` | t = 7, selection function | workstation |
| `test2_t2_sf_10pct` | t = 2, selection function | workstation |
| `test2_t4_sf_10pct` | t = 4, selection function | workstation |
| `test2_t5.5_sf_10pct` | t = 5.5, selection function | 88-core cluster |
| `test2_t3_sf_10pct` | t = 3, selection function | 88-core cluster |

- **What was extended, following PIPELINE sections 7.7-7.8 rather than writing a new runner:**
  - mock, run directory and galaxy are arguments; `--stride/--offset` give each worker a subset of the design;
    `--merge` builds evals.csv from the per-point files.
  - Points are claimed with an atomic `O_EXCL` lock, so the two machines share one output directory without
    duplicating work; a lock older than 3 h with no result is reclaimed, so a dead worker strands nothing.
  - The data fit and its 300 bootstraps are done **once** at the true bar angle and rotated to every trial angle
    (`fs.rotation`, moved there from the rescore script, which now imports it). Checked on each data set at
    start-up: max |direct - rotated| about 1e-10. Saves a refit at every point.
  - The design's Omega axis is scaled by the galaxy's own pattern speed (`scaled_design`), so the same 257 Sobol
    points cover 20.1-41.8 for t = 5.5 instead of the fiducial 20-32. The other three axes are unchanged.
  - `build_nbody_potential.py` takes `--galaxy`; `potential_family.py` now resolves any `nbody_t<T>` name.
  - The shell script builds a galaxy's trial potential if it is missing, before launching any worker.
- **Library weighting for the selection function (`selection.py`), the piece listed as "not done yet":**
  weight = S(x_j) / tau_i with tau_i = <S> along the orbit, S evaluated on the library *observed* with the mock's
  distance error (bar frame -> MW frame -> l, b, d -> smear -> back). With S replaced by the R < R_SEL indicator
  this is exactly the Test 1 weighting, so the two are one scheme with different S. All three variants
  (`asis`, `observed`, `sf`) are scored from the same trajectory, so the extra ones cost no integration.
  First check at the t = 7 truth: chi2/N 7.82 (`sf`) against 8.17 (`asis`) and 10.23 (`observed`), and a wrong
  design point gives 13.7-17.1, so the scheme discriminates.
- **Cost:** about 150 s per point for the no-selection mock and 110 s for the selection mocks (sparser centre),
  so roughly 10.5 h and 8 h per search. Trajectories are kept (47 MB each, about 12 GB per run); the runner stops
  saving them below 25 GB free rather than filling the disc.
- **Checked before committing two days of compute:** the GP emulator, its corner/slices/LOO figures and
  `plot_test1_logl_corner.py` were all run against the recorded 257-point 7.5% search renamed to the new
  convention. They reproduce the logged posterior (Omega_b 28.52 +1.73/-1.38 against 28.52 +1.81/-1.34;
  bar_frac 1.601 against 1.63), so the whole chain works end to end.
- **Caveat to read the results with: bar_frac will be box-limited.** The focused design caps bar_frac at 2.0 and
  the 7.5% posterior already piles up against that edge; at 10% the shift is larger. Omega was rescaled per
  galaxy but the other axes were left as they are, so the bar_frac medians and widths are lower bounds on the
  shift, not measurements. Widening that axis is a clean follow-up on the same machinery.

## 2026-10-29 — Test 2 results: posteriors at 10% distance error (RUNNING; two of six done)

<!-- TEST2-RESULTS-TABLE -->
Posteriors from the GP emulator of `logLs_fourier_stars_R0to6_vR_m24_vphi_sigR_sigphi_m024_<variant>`; `sf` is the
selection-function library weighting, which is the correct one for a selection mock. Offsets are
(truth − median) in units of the posterior half-width.

| run | Ω_b | φ_b [°] | S | bar_frac | LOO |
|---|---|---|---|---|---|
| **t = 3, SF** (truth Ω 39.53) | 42.33 +1.60/−1.54 (−1.8σ) | 19.80 +4.57/−3.24 (+1.8σ) | 0.784 +0.221/−0.080 (+1.4σ) | 1.375 +0.203/−0.497 (−1.1σ) | 2.15 |
| **t = 5.5, SF** (truth Ω 28.84) | 33.66 +1.13/−1.82 (−3.3σ) | 24.87 +4.08/−5.50 (+0.4σ) | 0.949 +0.158/−0.073 (+0.4σ) | 1.405 +0.233/−0.478 (−1.1σ) | 2.84 |
| **t = 7, no SF** `asis` (truth Ω 26.02) | 27.97 +1.18/−0.98 (−1.8σ) | 18.32 (+2.7σ) | 0.708 (+4.5σ) | 1.730 (−3.2σ) | 3.57 |
| **t = 7, no SF** `observed` | 29.49 +1.67/−1.33 (−2.3σ) | 22.53 (+0.8σ) | 0.728 (+2.2σ) | 1.868 (−5.6σ) | 4.09 |
| **t = 7, SF** `sf` | 28.23 (−2.2σ) | 21.57 (+1.2σ) | 0.823 (+2.3σ) | 1.367 (−1.4σ) | 3.00 |
| **t = 2, SF** `sf` (truth Ω 44.25) | 43.73 (−1%) | 17.0 | 0.986 | 0.846 | 2.93 |
| **t = 4, SF** `sf` (truth Ω 33.96) | 38.48 (+13%) | 24.2 | 0.913 | 1.359 | 2.33 |

All six searches finished 2026-10-31 01:47: 257/257 design points each, 1,542 orbit integrations.
The complete per-variant table is in the entry below.

Truth χ²/N at each point, by library variant:

| run | sf | asis | observed | points beating the truth (sf) |
|---|---|---|---|---|
| t = 3, SF | **6.512** | 7.496 | 8.217 | 14/256 |
| t = 5.5, SF | **7.886** | 8.271 | 9.595 | 18/256 |

- **The selection-function weighting works:** `sf` gives the lowest truth χ²/N on both runs, below both `asis`
  (which ignores the selection) and `observed`. That is the first evidence that the new library weighting in
  `selection.py` is doing what it should.
- **The bias has the same direction as the 7.5% no-selection search: faster, shorter, stronger bar at a smaller
  angle.** bar_frac is the most repeatable, +38% and +41% here against the +41% recorded at 7.5%.
- **Ω_b, the parameter the method exists to measure, is biased high and by a snapshot-dependent amount:** +7.1%
  at t = 3 and +16.7% at t = 5.5. Whether that scatter is the pattern speed itself, the bar strength (A₂ 0.446 vs
  0.448) or just realisation noise needs the remaining four runs.
- **At 10% with a selection function the truth is not recovered within the stated errors** (1.8σ and 3.3σ).
- **Emulator quality is much worse than on perfect data:** LOO rms 2.15 and 2.84 against 0.45, so the likelihood
  surface is noisy and the quoted widths should be treated as approximate.
- **Caveats.** The Ω_b posterior at t = 5.5 reaches the top of the emulator box (35.47); the peak itself is
  contained — the 20 design points that extend to Ω = 41.8 score ΔlogL −1.56 at best against +4.81 inside — but the
  upper tail is clipped, so the + error is a lower bound. bar_frac remains box-affected at 2.0 throughout.

## 2026-10-30 — The selection-function library weighting is NOT yet validated (read `sf` and `asis` together)

`selection.py`'s `sf` weighting lowers χ²/N at the truth on every selection mock, but that does **not** carry over
into better parameter recovery. Both variants, same data, same design:

| run | lib | Ω_b bias | S | bar_frac | worst offset | LOO |
|---|---|---|---|---|---|---|
| t = 3 | asis | +8% | 0.798 | 1.707 | **4.9σ** | 2.86 |
| t = 3 | **sf** | +7% | 0.784 | 1.375 | **1.8σ** | 2.15 |
| t = 5.5 | asis | **−2%** | 0.897 | 1.186 | 3.5σ | 2.12 |
| t = 5.5 | **sf** | **+17%** | 0.949 | 1.405 | 3.3σ | 2.84 |
| t = 7 | asis | +3% | 0.889 | 1.296 | **1.4σ** | 2.24 |
| t = 7 | **sf** | +9% | 0.823 | 1.367 | 2.3σ | 3.00 |

- **No consistent winner.** `sf` wins clearly at t = 3 (worst offset 1.8σ against 4.9σ, mostly through bar_frac),
  loses at t = 7, and at t = 5.5 turns a −2% Ω_b bias into +17%.
- **`sf` biases Ω_b high every time** (+7%, +17%, +9%) while `asis` scatters about zero (+8%, −2%, +3%). A one-sided
  bias in the one parameter the method exists to measure looks more like an implementation artefact than noise.
- **Variance inflation is not the cause** — measured on the t = 7 truth trajectory, the `sf` weights have a *higher*
  effective sample size than the `asis` ones (51.3% of 1.51 M samples against 31.2%) and a smaller max/median
  weight ratio (30.9 against 40.0). 10.6% of library samples fall outside the selection (S = 0).
- **Two untested hypotheses for the one-sided Ω_b bias:**
  1. τ_i = ⟨S⟩ is averaged over the t ≥ 0.25 Gyr snapshots only, while the `asis` τ uses all t > 0; the
     inconsistency sits in the 1/τ normalisation.
  2. The data were selected with one realisation of the distance errors, but the library re-draws its own
     (seed `OBS_SEED` = 11) when evaluating S. Correct in expectation, but not the same S field.
- **How to read the results:** quote `sf` and `asis` side by side for every selection mock, not `sf` alone. A lower
  χ²/N at the truth is not evidence that a weighting recovers parameters better, and it was wrong to present it
  that way.

## 2026-10-30 — It is the library *smearing*, not the selection weighting, that biases Ω_b high

Follow-up to the entry above, which wrongly blamed `selection.py`. Running the emulator on all three library
variants of the same searches separates the two effects: `asis` is neither smeared nor S-weighted, `observed` is
smeared only, `sf` is smeared **and** S-weighted.

| run | `asis` (no smear, no S) | `observed` (smear only) | `sf` (smear + S) |
|---|---|---|---|
| t = 3, SF | +8% | +12% | +7% |
| t = 5.5, SF | −2% | +13% | +17% |
| t = 7, no SF | +7% | +13% | — |
| t = 7, SF | +3% | +7% | +9% |

(Ω_b bias = posterior median / truth − 1.)

- **Smearing the library is the systematic.** `asis` scatters about +4% on average; `observed` is consistently
  +7 to +13%, in all four runs. Adding the selection weighting on top then moves Ω_b only modestly and in both
  directions (+12 → +7, +13 → +17, +7 → +9), so **`selection.py` is not the source of the one-sided bias** and the
  previous entry's suspicion of it was wrong.
- **The effect is already in the recorded 7.5% search**, same sign and similar size: Ω_b 28.54 / 28.52 observed
  against 27.57 / 27.39 as is, i.e. +3.7 and +4.3 percentage points. It was in the numbers but had not been
  identified as a systematic.
- **The τ definition is not involved.** `sf` averages S over the t ≥ 0.25 Gyr snapshots while `asis` uses all
  t > 0; measured on the t = 7 truth trajectory the two τ agree to a median ratio of 0.9999 (5–95% 0.85–1.23),
  unbiased scatter that cannot produce a one-sided bias. Hypothesis 1 of the previous entry is therefore dead.
- **The open question for the user.** Observing the library with the same errors as the data is the principled
  recipe and the one chosen for the 7.5% run, yet it recovers Ω_b *worse* than leaving the library unsmeared, in
  4 of 4 runs at 10% and in both error models at 7.5%. Either the smearing is being applied in a way that biases
  the moments (one error draw per point, seed `OBS_SEED` = 11, rather than an average over draws, is the obvious
  suspect), or the unsmeared library is closer to the truth for a reason that does not generalise. This should be
  settled before the recipe is used on real data.

## 2026-10-31 — Test 2 complete: all six 10% posteriors, and which library weighting to use

All six searches done (257 points each, 1,542 integrations). Every run has `evals.csv`, posteriors and corner
plots under `results/<run>/` and `figures/<run>_emulator_corner_*.png`.

| run | lib | Ω_b | bias | φ_b | S | bar_frac | worst | LOO |
|---|---|---|---|---|---|---|---|---|
| t = 2, SF (truth 44.25) | asis | 43.03 | −3% | 20.2 | 0.937 | 1.311 | 2.1σ | 2.60 |
| t = 2, SF | sf | 43.73 | −1% | 17.0 | 0.986 | 0.846 | 5.3σ | 2.93 |
| t = 3, SF (truth 39.53) | asis | 42.51 | +8% | 23.9 | 0.798 | 1.707 | 4.9σ | 2.86 |
| t = 3, SF | observed | 44.11 | +12% | 20.9 | 0.830 | 1.338 | 2.1σ | 2.32 |
| t = 3, SF | sf | 42.33 | +7% | 19.8 | 0.784 | 1.375 | 1.8σ | 2.15 |
| t = 4, SF (truth 33.96) | asis | 36.37 | +7% | 22.8 | 0.895 | 1.489 | 2.2σ | 2.48 |
| t = 4, SF | sf | 38.48 | +13% | 24.2 | 0.913 | 1.359 | 2.7σ | 2.33 |
| t = 5.5, SF (truth 28.84) | asis | 28.19 | −2% | 17.5 | 0.897 | 1.186 | 3.5σ | 2.12 |
| t = 5.5, SF | observed | 32.62 | +13% | 17.9 | 0.614 | 1.959 | 14.2σ | 2.33 |
| t = 5.5, SF | sf | 33.66 | +17% | 24.9 | 0.949 | 1.405 | 3.3σ | 2.84 |
| t = 7, SF (truth 26.02) | asis | 26.85 | +3% | 20.9 | 0.889 | 1.296 | 1.4σ | 2.24 |
| t = 7, SF | observed | 27.79 | +7% | 17.8 | 0.807 | 1.161 | 2.9σ | 2.68 |
| t = 7, SF | sf | 28.23 | +9% | 21.6 | 0.823 | 1.367 | 2.3σ | 3.00 |
| t = 7, no SF | asis | 27.97 | +7% | 18.3 | 0.708 | 1.730 | 4.5σ | 3.57 |
| t = 7, no SF | observed | 29.49 | +13% | 22.5 | 0.728 | 1.868 | 5.6σ | 4.09 |

| library variant | mean \|Ω_b bias\| | mean worst offset | mean LOO |
|---|---|---|---|
| **asis** (not smeared, no S) | **5.0%** | **3.1σ** | **2.65** |
| observed (smeared, no S) | 11.2% | 6.2σ | 2.85 |
| sf (smeared + S) | 9.4% | 3.1σ | 2.65 |

- **At 10% distance error the method does not recover the truth within its errors.** The best variant, `asis`,
  still misses Ω_b by 5% on average, and the worst parameter is 3σ out in the mean. Ω_b is never recovered to
  better than 1%.
- **The selection function is not the main problem; the distance error is.** At t = 7, where both exist, adding
  the selection function changes Ω_b from +7% (no SF, `asis`) to +3% (SF, `asis`) — no worse, and bar_frac and S
  improve. The 10% smearing dominates.
- **Do not smear the library.** `observed` is the worst variant on every measure, biasing Ω_b to +7…+13% in all
  four runs where it was computed (see the entry below for the isolation of this effect). The `sf` weighting
  inherits the same smearing and most of the same bias.
- **The `sf` weighting is still not validated.** It matches `asis` on worst-offset and LOO but is worse on Ω_b
  (9.4% against 5.0%), and the sign of its advantage flips between snapshots: better at t = 3 (1.8σ against
  4.9σ), much worse at t = 2 (5.3σ against 2.1σ). Quote both variants.
- **No trend of the bias with pattern speed.** `asis` gives −3%, +8%, +7%, −2%, +3% going from Ω_b 44 down to 26,
  i.e. scatter, not a trend. Whatever drives the bias is not the bar's speed.
- **Caveat that limits several rows: bar_frac is box-limited at 2.0.** 1.868, 1.959 and 1.730 sit on the edge with
  no design points beyond it, so those are truncated, not measured; the t = 5.5 `observed` row (14.2σ, S = 0.614)
  is pathological for this reason. A re-run with a wider bar_frac axis is the obvious next step.
- **Emulator quality is the other limit:** LOO rms 2.1–4.1 against 0.45 on perfect data, so all quoted widths,
  and hence the σ offsets, are approximate.

## 2026-10-31 — Why Ω_b came out high: the dispersion ring averages. Scheme B fixes it, and the principled recipes then win

This supersedes the two entries below it, which concluded that smearing the library is harmful and that
`selection.py` does not help. Both conclusions were artefacts of the χ² scheme.

**The mechanism**, measured on the saved coefficients (no new integrations):

1. *Every library is hotter than the data.* Ring-averaged σ_R over 1 < R < 6 kpc, |z| < 1, at the truth point:

   | | σ_R − data |
   |---|---|
   | data (t = 7 SF) | 97.99 km/s |
   | library `asis` | +7.3 |
   | library `sf` | +8.1 |
   | library `observed` | **+11.6** |

   The orbits are seeded from distance-smeared stars, which inflates their energies, so even the unsmeared
   library runs ~7 km/s hot — the "hot library" problem of the perfect-data runs (~1.5 km/s), five times worse at
   10%. Re-observing the library adds another ~4.5 km/s.
2. *Ω_b is the dominant lever on library temperature.* Regressing library σ_R on the design (257 points,
   standardised), in km/s per 1 sd of each parameter:

   | variant | Ω_b | φ_b | ln S | ln bar_frac |
   |---|---|---|---|---|
   | asis | **−3.84** | +0.29 | +0.73 | +0.60 |
   | observed | **−3.46** | +0.51 | +0.45 | +0.36 |
   | sf | **−3.00** | +0.46 | +0.37 | +0.24 |

   Ω_b is about ten times more effective at cooling the library than S or bar_frac.
3. *Scheme A fits the σ_R², σ_φ² m = 0 terms*, i.e. the ring-averaged dispersions, so the fit buys agreement in
   library temperature by raising Ω_b. The hotter the library, the further it goes — which is exactly the ordering
   seen in the posteriors.

**Scheme B** (`fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024`) drops those four coefficients per block and
keeps everything else. It was introduced for the perfect-data hot library; at 10% it is decisive.

| | scheme A | scheme B |
|---|---|---|
| mean \|Ω_b bias\| | 8.1% | **4.2%** |
| mean worst offset | 3.9σ | **1.6σ** |
| mean LOO rms | 2.70 | **1.20** |

**And under scheme B the ordering of the library variants reverses** — the principled recipes win:

| | mean \|Ω_b bias\|, scheme B |
|---|---|
| `sf` (smeared + selection weighting) | **2.1%** |
| `observed` (smeared) | 2.7% |
| `asis` (not smeared, selection ignored) | 6.2% |

`sf` beats `asis` in 5 of 5 selection mocks. Full scheme-B results (truth φ_b 27, S 1, bar_frac 1):

| run | lib | Ω_b | bias | φ_b | S | bar_frac | worst |
|---|---|---|---|---|---|---|---|
| t = 2 | sf | 43.40 | −1.9% | 18.8 | 1.009 | 0.817 | 2.4σ (φ_b) |
| t = 3 | sf | 40.63 | +2.8% | 24.5 | 0.953 | 0.939 | 0.6σ |
| t = 4 | sf | 34.86 | +2.7% | 23.8 | 1.104 | 0.853 | 0.6σ |
| t = 5.5 | sf | 28.06 | −2.7% | 21.3 | 0.991 | 0.897 | 0.9σ |
| t = 7, SF | sf | 25.92 | −0.4% | 22.9 | 0.989 | 0.947 | 0.5σ |
| t = 7, no SF | observed | 26.73 | +2.7% | 27.0 | 1.005 | 1.069 | 0.5σ |

- **S and bar_frac are recovered to about 1σ** (0.95–1.10 and 0.82–0.95), against 0.71–0.95 and 1.2–1.9 under
  scheme A where bar_frac railed at the box edge. The box limit is no longer reached.
- **The t = 7 no-selection run with the correct forward model is essentially perfect** in all four parameters.
- **φ_b is the one surviving bias:** 18.8–24.5 against 27, low by ~4° and worst at t = 2 (2.4σ). This matches the
  quadrupole-node shift measured directly in the mocks (+8 to +11° at 10%), so it is the same effect seen through
  the posterior rather than a separate problem.
- **Recommendation:** use scheme B with the matched forward model (`observed` without a selection function, `sf`
  with one). Scheme A should not be used on data with distance errors at this level.
- Figures: `figures/test2_pattern_speed_recovery_scheme{A,B}.png`
  (`scripts/plot_test2_pattern_speed_recovery.py --scheme ...`).

## 2026-11-01 — Two checks: the pattern speed is 26.1 (not 25), and the Ω_b error bars are too small by ~1.5x

**1. Is the Dehnen Ω_b right?** The simulation directory has its own table,
`SchwarMAX/Bar_model_TG21/model/bar_strength_and_pattern_speed.csv`, which gives 24.64 (its Dehnen column) and
25.20 (its finite-difference column) at t = 7, against our 26.02. Checked with a third, assumption-free method
(`scripts/check_nbody_pattern_speed_independent.py`): track the m = 2 phase between snapshots in a **fixed**
frame and difference it. No velocities, no method, just where the bar is.

| t | measured m = 2 phase |
|---|---|
| 6.750 | +58.07° |
| 6.875 | +49.33° |
| 7.000 | +41.69° |
| 7.125 | +35.56° |
| 7.250 | +30.32° |

Per step the bar turns 180° + (5.2 to 8.7)°, giving Ω_b = 26.35, 26.20, 25.99, 25.86 — a decelerating bar.
Fitting all five: **Ω_b = 26.10 ± 0.05, rms residual 1.0°**, identical (to 0.02) across annuli 0.5–3, 1–4, 1–5
and 2–5 kpc and for disc-only. Per-step residuals are 1.4° at Ω_b = 26.10, but **6.6° at 25.20 and 10.6° at
24.64**, so those are excluded.

- The aliasing is not an escape: the phase is defined mod π and dt = 0.125, so aliases are π/dt = 25.13 km/s/kpc
  apart. The alternatives to 26.10 are 0.97 and 51.2, both far outside any sensible range.
- Snapshot times were verified from the files' own `Time` field: exactly 0.125 model units apart. The units are
  self-consistent too — v_c(8 kpc) = 221.1 km/s and asymmetric drift 9.4 km/s predict a mean stellar v_φ of
  211.7, and the measured value is 211.8.
- **So our two independent methods agree (26.02 Fourier, 26.10 phase) and the simulation's table is low**, by
  +0.91 on average against its Dehnen column and +0.63 against its finite-difference one, with 0.47 rms scatter.
  The mean ratio is 1.021, tantalisingly close to 1/0.9778 = 1.0227 (the model-time-to-Gyr factor), but the
  scatter is ±3% so that is suggestive, not a demonstration — the generating script is not in the directory.
- **Effect on the Test 2 results: negligible.** The truth used throughout is 26.017 against the 26.10 measured
  here, a 0.3% difference, where the biases under discussion are 2–7%.

**2. Why are the Ω_b error bars so small?** Because the tempering assumes the model fits.
`logLs = −χ²/(2√(2 N_data))` normalises χ² by √(2N), its standard deviation *when χ²/N = 1*. It is not.

| run | χ²/N at truth | χ²/N at best | Ω_b width | width × √(χ²/N) | bias | bias / inflated σ |
|---|---|---|---|---|---|---|
| t = 2 | 2.16 | 2.01 | 1.76 | 2.50 | −0.85 | 0.34 |
| t = 3 | 2.24 | 2.24 | 1.91 | 2.86 | +1.10 | 0.38 |
| t = 4 | 2.24 | 2.16 | 1.73 | 2.55 | +0.90 | 0.35 |
| t = 5.5 | 2.35 | 2.35 | 1.13 | 1.74 | −0.78 | 0.45 |
| t = 7 | 2.49 | 2.37 | 0.91 | 1.39 | −0.09 | 0.07 |

(scheme B, `sf`; width = half the 16–84% range.)

- **χ²/N ≈ 2.0–2.4 at the best design point**, so the model does not fit within the bootstrap errors. The usual
  correction is to scale the covariance by χ²_min/N, equivalently χ² → χ²/c, which flattens the curvature by c
  and widens every parameter by **√c ≈ 1.4–1.55**.
- **With that correction every run is consistent with the truth: 0.07–0.45σ.** The apparent >1σ biases are an
  artefact of treating a misspecified model's curvature as if it were statistical.
- **The two runs with the smallest error bars have the largest χ²/N** (t = 5.5 and t = 7: widths 1.13 and 0.91,
  χ²/N 2.35 and 2.49). That is the signature of misspecification rather than of better data — a worse fit makes
  the χ² surface steeper, so the uncorrected posterior is *narrower*, not wider.
- Under scheme A, χ²/N was 7–8, so √c ≈ 2.7; that is a large part of why its posteriors looked so confidently
  wrong.
- **Recommendation:** quote Ω_b errors inflated by √(χ²_min/N), or re-temper with
  `logLs = −χ²/(2 c √(2N))`. Figure: `figures/test2_pattern_speed_recovery_schemeB_inflated.png`
  (`plot_test2_pattern_speed_recovery.py --inflate`).
- **What is left is the residual χ²/N ≈ 2 itself** — the hot library, the sparse-block bootstrap covariance
  (a known 1.25 instead of 1 at |z| 1–2 kpc), and the φ_b quadrupole-node shift. Reducing it is what would
  genuinely tighten the constraint, rather than widening the error bar to cover the bias.

## 2026-11-01 — Emulator audit against the literature: the error bars are narrow because the GP error is not propagated

Follow-up to the entry below, which attributed the narrow Ω_b posteriors to χ²/N > 1 and a √(χ²_min/N) rescaling.
That factor is a **convention**, not a derivation — it is what `scipy.curve_fit` does by default
(`absolute_sigma=False`) and what the PDG uses for discrepant averages, and it assumes the excess χ² comes from
uniformly underestimated errors. If the excess is a localised model defect it is the wrong correction. It should
not have been called "the usual correction".

A second cause is better founded and is standard practice in the emulator literature:

| run | GP LOO rms | GP predictive σ at truth | 1σ of the tempered logL |
|---|---|---|---|
| t = 2 | 0.82 | 1.55 | 0.5 |
| t = 3 | 0.86 | 1.15 | 0.5 |
| t = 4 | 0.78 | 0.82 | 0.5 |
| t = 5.5 | 1.08 | 1.02 | 0.5 |
| t = 7 | 1.07 | 1.04 | 0.5 |

- **The emulator's own uncertainty is 1.6–3.1× the logL difference that defines the 1σ contour**, and
  `test1_gp_emulator.logpost` samples `emu.predict(q)[0]` — the GP **mean only**. The GP variance is computed
  (`return_std=True` is used for the slice plots) but never enters the posterior. The quoted widths are therefore
  the width of a surface known to ±1 in units where the 1σ feature is 0.5.
- **How the peer-reviewed emulators differ.** Our design (scrambled Sobol, quadratic mean + Matérn-5/2 with ARD
  length scales and a white-noise term, LOO validation) is conventional — a polynomial mean plus a GP on the
  residual is exactly the Bayes-linear emulator form of Vernon, Goldstein & Bower, and Matérn-5/2 with ARD is the
  standard emulator kernel. Two things are not conventional:
  1. **A single fixed design with no refinement.** Rogers et al. (2019) show that Bayesian optimisation of the
     training set (GP-UCB acquisition) shrinks the 95% credible volume by 90% *with fewer simulations* than a
     Latin hypercube; Vernon & Bower's history matching uses iterative waves that cut the volume by orders of
     magnitude. We evaluate 257 points once, over a box chosen from an earlier run, and never add points where
     the emulator is uncertain. Our trajectories are saved, so a second wave concentrated on the posterior ridge
     would be cheap and is the obvious improvement.
  2. **We emulate logL itself, not the observable.** Most cosmology emulators (Coyote/CosmicEmu, the Lyman-α
     emulators) emulate the *data vector* and then evaluate an exact likelihood. Emulating logL is done
     (Leclercq 2018; the Bayesian-optimisation-for-evidence line of work) but is harder, because logL spans a
     huge dynamic range and GP accuracy degrades away from the peak — which is what the LOO numbers above show.
- **Recommendation, in order of value:** (i) propagate the GP variance into the posterior, e.g. draw
  logL ~ N(mean, σ) inside `logpost` or marginalise over it; (ii) run a second design wave on the posterior
  ridge; (iii) only then argue about χ²/N rescaling.

**Pattern speed, continued.** Asked to use the simulation directory's tabulated Ω_b as the truth, which the
plots `figures/test2_pattern_speed_recovery_schemeB_truth_tabulated{,_fd}.png` now do
(`plot_test2_pattern_speed_recovery.py --truth tabulated`). On those values the mean |Ω_b bias| of the `sf`
weighting rises from 2.1% to 4.8% (−1.1, +7.0, +9.0, +1.8, +5.2% at t = 2, 3, 4, 5.5, 7), i.e. the method looks
worse, not better. Our own measurement was checked further: the m = 2 phase agrees with the inertia-tensor major
axis to 0.2°, a direct image cross-correlation of consecutive snapshots gives Ω_b = 26.05, and the snapshot time
unit was confirmed by integrating 3000 near-circular outer-disc stars in the axisymmetrised potential — dt =
0.1250 model units fits best (5.1° median error) against 0.1278 (7.1°) for the "Time field is in Gyr"
hypothesis. Four independent routes give 26.0–26.1.

## 2026-11-01 — Truth switched to the tabulated Ω_b; emulating the coefficients fails, and why; library noise found

**Truth.** Adopted the simulation directory's **finite-difference** column as the truth (user's decision;
`plot_test2_pattern_speed_recovery.py --truth tabulated_fd`, now the default). Scheme B, `sf` weighting:

| run | truth (fd) | recovered | bias | σ |
|---|---|---|---|---|
| t = 2 | 43.90 | 43.40 | −1.1% | −0.28 |
| t = 3 | 38.67 | 40.63 | +5.1% | +1.02 |
| t = 4 | 33.28 | 34.86 | +4.7% | +0.91 |
| t = 5.5 | 28.21 | 28.06 | −0.5% | −0.13 |
| t = 7 | 25.20 | 25.92 | +2.9% | +0.80 |

Mean |bias| 2.9% (against 2.1% on our own measurement, 4.8% on the tabulated Dehnen column).
Our independent value stands at 26.0–26.1 for t = 7 by four routes, but is not used.
Figure `figures/test2_pattern_speed_recovery_schemeB_fdtruth.png`.

**Emulating the Fourier coefficients instead of logL — tried, and it is worse.**
`scripts/emulate_fourier_coefficients.py` emulates the library coefficient vector (663 numbers for scheme B),
whitened by the data covariance so that PCA truncation error maps directly onto χ², then evaluates χ² exactly.
This is what the cosmology emulators do (emulate the data vector, keep an exact likelihood), so it was expected
to win.

| n PC | variance explained | held-out logLs error rms |
|---|---|---|
| 16 | 75.4% | 2.75 |
| 48 | 84.4% | 2.74 |
| 128 | 95.2% | 2.72 |
| direct logL emulator | — | **1.07** |

- **The error is flat in the number of components**, so it is not PCA truncation: the coefficient variation
  itself is not a smooth function of θ. The unpredictable part is per-point **library sampling noise**, which
  enters χ² = h|e|² quadratically (and with a positive bias) and so cannot be emulated away, whereas the direct
  logL emulator absorbs it into its WhiteKernel.
- Conclusion: **keep emulating logL** for this problem. The usual argument for emulating the data vector assumes
  a noise-free simulator; ours is not.

**The library noise is real, and the likelihood ignores it.** Bootstrapping the 50k orbits 100 times at the
t = 7 truth point (selection weighting, scheme B) gives the library's own coefficient covariance C_lib:

- C_lib / C_data, median over blocks: **0.091** (16–84%: 0.045–0.202).
- χ²/N at the truth: **2.489** with C_data alone, **1.931** with C_data + C_lib.

So neglected library noise accounts for **37% of the excess** of χ²/N above 1. It is a genuine likelihood
misspecification, it is cheap to fix (one orbit bootstrap per run), and fixing it changes the posterior itself,
not just the error bar — it down-weights the blocks where the library is noisiest. The remaining χ²/N ≈ 1.93 is
still unexplained (hot library, sparse-block bootstrap covariance, the φ_b quadrupole shift).

**On reframing as simulation-based inference.** Not the right tool here: the likelihood is explicit (Gaussian in
the coefficients with a bootstrap covariance), the simulator is deterministic in θ given fixed initial
conditions, and NPE/NLE/NRE want 10³–10⁵ simulations against our 257 at 150 s each. The useful part of the SBI
instinct — "characterise the simulator's own stochasticity" — is precisely the C_lib measurement above, which
costs one bootstrap rather than 10⁴ integrations.

## 2026-11-01 — Emulator error is NOT why the Ω_b errors look small (negative result; retracts the entry below)

The entry below claimed the narrow Ω_b posteriors came from not propagating the GP uncertainty, on the grounds
that the GP's predictive σ ≈ 1.0 exceeds the 0.5 that defines the 1σ contour. That reasoning was wrong and the
measurement says so. Recorded so nobody repeats it.

**What the GP's σ actually is.** The fitted kernel for `test2_t7_sf_10pct` (scheme B, `sf`) is

    103² × Matérn(length_scale=[1.97, 6.89, 1.53, 1.73], ν=2.5) + WhiteKernel(0.731)

so σ ≈ 1.05 splits into **white noise 0.855** (scatter in the logL *values*, i.e. library sampling noise — the
same thing measured as C_lib) and **interpolation 0.608** (genuine "not sampled here"). `return_std` is the
predictive σ for a *new observation*; it is not the uncertainty of the fitted surface, which is far smaller
because 256 points average the noise down.

**Three ways to propagate it, all tested, all negligible:**

| treatment | Ω_b width |
|---|---|
| GP mean only (current) | 0.93 |
| + ½σ²_total (log-normal mean) | 0.94 |
| + ½σ²_interp only | 0.94 |
| 24 refits on logL jittered by σ_white, pooled | 0.94 (**1.01×**) |

The realisation test also gives a median scatter of only **±0.07** against a width of 0.93. Jittering 256
points by 0.855 and refitting moves the surface by ≈ 0.855/√256 ≈ 0.05, which is exactly what is seen.

**Why the naive argument failed.** logL spans ≈ 100 across the design box (kernel amplitude 103) while the
emulator uncertainty is ≈ 0.7. Near the peak the design is dense, so adding ½σ² lifts only regions that are
already excluded, and the posterior barely moves.

**So the error bars are not obviously too small.** The tempering `−χ²/(2√(2N))` already inflates parameter
widths by √(√(2N)) ≈ 6 over the naive Δχ² = 1 criterion. The problem is not the width but the **bias**: the
systematic offset in Ω_b (2–5%) is comparable to the tempered width (3–4%), which is a model-misspecification
problem, not an error-bar one. Of the two candidate corrections raised earlier, √(χ²_min/N) is a fitting
convention rather than a derivation, and emulator-error propagation is now measured to be a 1% effect. Neither
should be used to explain away the bias.

**Still worth doing** (for correctness, not for the error bars): add C_lib to the covariance — it removes 37%
of the χ² excess and changes the posterior, not just its width.

## 2026-11-01 — Is sqrt(2N) the right temperature? No: it is ~4x too wide, and it hides the bias

`scripts/calibrate_posterior_temperature.py` (uses saved coefficients only, no integrations).

**The stated justification for sqrt(2N) does not hold.** sqrt(2N) is the standard deviation of the *absolute*
chi2 over data realisations. A posterior width depends instead on the scatter of the *difference* between two
models on the *same* data, where the data fluctuation is common to both and cancels. For predictions m1, m2:

    Delta^2 = (m1-m2)^T C^-1 (m1-m2),   E[dchi2] = +/- Delta^2,   std[dchi2] = 2 Delta

so the noise scale is **2*Delta, set by the model separation, not by N**.

**Numerically it happens to land close.** For the 20 design points nearest the truth (t = 7, scheme B, `sf`),
Delta = 17.9–22.7, so 2*Delta = 35.9–45.4 against sqrt(2N) = 36.4. That is a coincidence of this design's
density, not a principle — halve the design spacing and 2*Delta halves while sqrt(2N) does not move.

**What the statistical error actually is.** Fisher matrix from the saved library coefficients (local linear fit
of the whitened predictions over the 60 nearest design points, marginal over the other three parameters):

| run | Fisher sigma(Omega_b) | tempered posterior width | ratio | observed bias |
|---|---|---|---|---|
| t = 7, SF | **0.234** (0.90%) | 0.93 | **4.0x** | +0.72 |
| t = 5.5, SF | **0.273** (0.95%) | 1.13 | **4.1x** | −0.15 |

**Coverage test.** 400 synthetic data sets drawn from the truth model, posterior built from the 256 Sobol
points by importance weighting:

| temperature | coverage of the 68% interval | median width |
|---|---|---|
| 8 | 41% | 0.07 |
| 16 | 87% | 0.28 |
| **36.4 = sqrt(2N)** | **100%** | 0.85 |
| 64 | 100% | 1.40 |

- **The current tempering is far too conservative**, not too tight: 100% coverage where 68% is wanted.
- *Caveat:* with only 256 discrete points a narrow posterior is under-resolved, so the widths below T ≈ 16 are
  underestimates and the low-T coverage numbers are not trustworthy. The T = 36.4 row is reliable (its width,
  0.85, matches the 0.93 that emcee on the GP gives).
- **The consequence matters: the tempering is absorbing the systematic into the error bar.** The t = 7 bias of
  +0.72 is **3.1 sigma** against the Fisher error but only 0.8 sigma against the tempered width. Shrinking the
  temperature to its statistically correct value would not fix the method - it would reveal the bias as highly
  significant.

**How to get a faithful posterior (recommendation).** Separate the two errors instead of conflating them:
1. **Fix the covariance, then use T = 1.** Add C_lib (worth 37% of the chi2 excess) and address the sparse-block
   bootstrap miscalibration. The width is then the statistical one, about 0.9% in Omega_b.
2. **Measure the systematic separately** by running the method over several mock realisations and quoting the
   scatter/offset as a systematic error, rather than inflating the statistical error until it covers.

**One real correlation issue the user raised.** The covariance is block-diagonal. For the *data* that is
correct: each star belongs to exactly one (ring, layer) block, so the bootstrap noise is independent between
blocks. For the *library* it is not: every orbit visits many blocks, so C_lib has cross-block terms that the
per-block bootstrap measured here does not capture. Any C_lib added to the likelihood should be estimated with
those cross-block terms, or the correlated part of the library noise will still be unaccounted for.

## 2026-11-01 — Error budget for Ω_b, S and bar_frac; and the bar angle from the v_R quadrupole instead

**Error budget** (`scripts/quantify_test2_errors.py`, scheme B, `sf`, truth = tabulated finite-difference
column, mean over the five snapshots). Statistical = Fisher 1σ of the likelihood itself (correct covariance,
T = 1); systematic = mean(recovered − truth) across the five runs, ± scatter/√5.

| parameter | statistical | tempered (quoted) | ratio | systematic | sys/stat |
|---|---|---|---|---|---|
| Ω_b | 0.317 (0.9%) | 1.489 | 4.7× | **+0.72 ± 0.47** (+2.1%) | 2.3 |
| φ_b | 1.205° | 5.838° | 4.8× | **−4.76 ± 1.01°** | **3.9** |
| S | 3.4% | 16.0% | 4.7× | **+0.8 ± 2.5%** | **0.2** |
| bar_frac | 6.4% | 32.6% | 5.1× | **−11.7 ± 2.8%** | 1.8 |

- The tempering inflates every parameter by a consistent 4.7–5.1×, confirming it is a global temperature and
  not a per-parameter effect.
- **S is the one parameter recovered without bias** (+0.8 ± 2.5%, sys/stat 0.2).
- **bar_frac is biased low by 12%** and Ω_b high by 2%; both are 2σ-level systematics.
- **φ_b is the worst by far** — but *not* through degeneracy: its statistical precision is excellent (1.2°).
  It is a −4.8° bias, 3.9× the statistical error. Written to
  `results/test2_error_budget_sf_schemeB.json`.

**The bar angle does not need the orbit library.** A bar drives a quadrupole in ⟨v_R⟩ whose node lies along its
major axis, so φ_b is directly visible — the distance error just rotates the node, and if σ_DM is known that
rotation can be calibrated out. `scripts/plot_bar_angle_vs_distance_error.py`, t = 7, 10 independent error
draws per level, node fitted per ring with the per-star least squares (so the selection does not bias it):

| fractional distance error | node [deg] | scatter | shift from the true −27° |
|---|---|---|---|
| 0% | −23.90 | — | +3.10 |
| 2.5% | −24.68 | 2.28 | +2.32 |
| 5% | −22.11 | 2.53 | +4.89 |
| 7.5% | −20.48 | 3.97 | +6.52 |
| 10% | −17.67 | 2.81 | +9.33 |
| 12.5% | −14.26 | 1.93 | +12.74 |
| 15% | −12.05 | 1.69 | +14.95 |
| 20% | −8.69 | 2.21 | +18.31 |

- **The relation is linear and steep:** shift = 1.4° + 0.81° per 1% distance error (fit over 0–12.5%), with a
  1.07° rms residual about the line.
- **The selection function barely matters** — the with/without curves agree to about 2°, well inside the
  realisation scatter, which is the same conclusion the posteriors reached.
- **Measured against true positions the node does not move** (−23.9° at every error level, by construction),
  confirming the whole shift comes from the distance smearing.
- **Precision of the calibrated angle: about 2.3°** (the single-realisation scatter), against the library
  method's −4.8° bias. So this is the better route to φ_b, with two caveats:
  1. there is an **intrinsic +1.4 to +3.1° offset at zero distance error** — the quadrupole node is not exactly
     the bar's density axis, so that offset has to be calibrated from a simulation and is not model-free;
  2. σ_DM must be known well: a 1% error in the assumed distance error moves the recovered angle by 0.81°.
- Figure `figures/test2_bar_angle_vs_distance_error_nbody.png`,
  table `results/nbody_bar_angle_vs_distance_error.csv`.

## 2026-11-01 — The bar-angle calibration is NOT universal: it depends on the true bar angle

`scripts/plot_bar_angle_calibration_universality.py`. The galaxy is rotated about z so the bar sits at a
chosen angle to the Sun–GC line, re-observed from the fixed Sun, smeared, and the v_R quadrupole node
remeasured. The same 50k stars are used at every angle (the R < 8 kpc pool is rotation-invariant), so only the
geometry relative to the Sun changes — which is exactly what the line-of-sight distance error couples to.

Node − true bar angle [deg], 5 error draws per cell:

| distance error | 15° | 20° | 25° | 27° | 30° | 35° |
|---|---|---|---|---|---|---|
| 0% | 3.10 | 3.10 | 3.10 | 3.10 | 3.10 | 3.10 |
| 5% | 2.96 | 3.71 | 4.25 | 5.16 | 5.67 | 4.79 |
| 10% | 6.60 | 7.97 | 10.12 | 10.22 | 11.61 | 12.58 |
| 15% | 8.72 | 11.06 | 14.08 | 15.03 | 17.34 | 18.35 |
| 20% | 9.27 | 13.58 | 16.81 | 17.17 | 19.11 | 23.20 |

- **The bias roughly doubles from 15° to 35°** (6.6° → 12.6° at a 10% distance error). The spread across bar
  angles is 4.3° median and 13.9° maximum, against a single-realisation scatter of only 1.8°, so the dependence
  is real, not noise. A single calibration curve therefore cannot be applied without already knowing the angle.
- At 0% the shift is identical (3.10°) at every angle, as it must be for the same stars rigidly rotated — a
  useful check that the rotation and the measurement are consistent.
- **It is still invertible, just less sensitive.** The measured node remains monotonic in the true angle, but
  the gradient flattens as the error grows:

  | distance error | d(node)/d(φ_true) | φ error per 1° of node error |
  |---|---|---|
  | 0% | −1.00 | 1.00 |
  | 5% | −0.88 | 1.13 |
  | 10% | −0.69 | 1.45 |
  | 15% | −0.49 | 2.05 |
  | 20% | −0.34 | 2.97 |

- **At a 10% distance error, φ_b is recoverable to about 2.7°** (node scatter 1.8° × 1.45), against the
  library's −4.8° ± 1.0° bias. So the quadrupole route still wins, but it needs the full two-dimensional
  calibration surface node(φ_true, σ_DM) rather than a single curve, and it degrades quickly beyond ~15%.
- Figure `figures/test2_bar_angle_calibration_universality_nbody.png`,
  table `results/nbody_bar_angle_calibration_universality.csv`.

**Correction to the previous entry.** With 10 realisations now run for the selection-function curve too, the
no-selection and with-selection calibrations agree within 1–2° at every error level, inside their ±1.7–3.0°
scatter, so "the selection function barely matters" is now supported rather than asserted. The claimed
"intrinsic +1.4 to +3.1° offset at zero error" was overstated: it is a property of the particular 50k draw
(scatter ±2.3°), and on all 1,493,610 parent particles the zero-error offset is only **+0.8°**.

## 2026-11-01 — The inversion curve: observed quadrupole node against true bar angle at 10% distance error

`scripts/plot_bar_angle_inversion.py`, t = 7, bar rotated to 15–35 deg in 2.5 deg steps, 15 distance-error
realisations per angle. The selection function is applied as a property of the *survey* — the same S(l, b, d)
tables at every bar angle, since a footprint does not know where the bar is — giving ~50,100 selected stars
from the full 2 M each time.

| true angle | node, no selection | node, with selection |
|---|---|---|
| 15° | −9.02 ± 1.91 | −8.88 ± 2.18 |
| 20° | −13.06 ± 2.75 | −12.02 ± 2.35 |
| 25° | −16.03 ± 2.66 | −15.77 ± 1.92 |
| 27.5° | −18.50 ± 3.12 | −16.20 ± 1.38 |
| 30° | −20.15 ± 3.30 | −18.81 ± 1.54 |
| 35° | −21.89 ± 3.85 | −22.16 ± 2.03 |

| | fitted relation | node scatter | φ_b recoverable to |
|---|---|---|---|
| no selection | node = −0.664 φ_true + 0.42 | 2.75° | **4.1°** |
| with selection | node = −0.669 φ_true + 1.29 | 2.14° | **3.2°** |

- **The relation is flatter than 1:1** — slope −0.66 to −0.67, not −1. The node under-reports the bar angle
  (a true 35° reads about −22°), and because the mapping is compressed a given node error becomes a 1.5×
  larger angle error. The node is therefore not a direct readout at 10% error; it has to be inverted through
  this curve.
- **The selection function makes no significant difference** to either the slope (−0.664 vs −0.669) or the
  scatter, consistent with everything else we have found about it.
- **φ_b is recoverable to 3–4°**, against the orbit library's −4.8° ± 1.0° bias. Better, but not dramatically,
  and the calibration is specific to this galaxy and this error level.

**Correction.** An earlier 5-realisation run of the same script gave scatters of 3.44° (no selection) and
1.29° (with), implying 5.6° and 1.9°, and suggested the selection case was much the better one. With 15
realisations the two agree (2.75° and 2.14°). A standard deviation from 5 samples carries about 30%
uncertainty, so that apparent factor of 2.7 was noise and should not have been quoted as a difference.

## 2026-11-01 — Does the bar-angle calibration transfer between snapshots? Mostly, with a −1.9° bias

`scripts/plot_bar_angle_transfer_test.py`. The relation fitted at t = 7 is applied to the measured quadrupole
nodes of t = 4 — a genuinely different bar (A₂ 0.472 vs 0.397, R_bar 4.25 vs 5.00 kpc, Ω_b 33.3 vs 25.2), both
with 10% distance errors and the DR3-Mira-like selection, 15 realisations per angle.

| | fitted relation |
|---|---|
| t = 7 (the calibration) | node = **−0.669** φ_true **+1.29** |
| t = 4 (its own relation) | node = **−0.639** φ_true **+1.79** |

Applying the t = 7 calibration to the t = 4 nodes:

| true φ_b | node | inferred φ_b | error |
|---|---|---|---|
| 15.0 | −7.77 | 13.54 | −1.46 |
| 20.0 | −10.92 | 18.24 | −1.76 |
| 25.0 | −14.22 | 23.17 | −1.83 |
| 30.0 | −17.45 | 28.00 | −2.00 |
| 35.0 | −20.60 | 32.71 | −2.29 |

- **Mean error −1.86°, rms 1.89°**, against a per-measurement scatter of 2.20°. So a single measurement would
  be consistent with the truth at about 1σ — the calibration does transfer in that practical sense.
- **But the offset is a genuine systematic, not noise.** All nine residuals have the same sign and their
  scatter about the mean is only 0.34°, so it will not average down with more stars or more realisations. The
  slopes differ by 4.5% (−0.669 vs −0.639) and the intercepts by 0.5°, and together these produce the −1.9°
  shift across 15–35°.
- **Budget for the transferred method:** about 1.9° systematic plus 2.2° statistical, so **≈2.9° in
  quadrature**, against the orbit library's −4.8° ± 1.0° bias. Still the better route, but the margin is
  narrower than the 3.2° within-snapshot figure implied.
- **Implication for real data.** A calibration taken from a simulation and applied to the Milky Way would
  carry a systematic of at least this order, and plausibly more: t = 4 and t = 7 are the same galaxy 2.9 Gyr
  apart, which is far closer to each other than either is to the MW. The quadrupole route is not calibration-free.
- Figure `figures/test2_bar_angle_transfer_nbody_to_nbody_t4.png`;
  tables `results/nbody{,_t4}_bar_angle_inversion_10pct.csv`.

## 2026-11-01 — The transfer offset IS the selection function interacting with a different bar

Follow-up to the transfer test. The −1.86° offset when the t = 7 bar-angle calibration is applied to t = 4 was
attributed to "the bars being different". Re-running the same transfer with the selection function switched
off separates the two causes:

| transfer t = 7 → t = 4 | mean error | rms | slopes (t7 / t4) | intercepts |
|---|---|---|---|---|
| **with** selection | **−1.86°** | 1.89° | −0.669 / −0.639 | +1.29 / +1.79 |
| **without** selection | **−0.35°** | 0.47° | −0.664 / −0.645 | +0.42 / +0.16 |

- **Without the selection the calibration transfers almost perfectly** (−0.35°, residuals −0.07 to −1.11°),
  even though the two bars are genuinely different (A₂ 0.472 vs 0.397, R_bar 4.25 vs 5.00 kpc, Ω_b 33.3 vs
  25.2). The intrinsic difference between the bars costs only ~0.35°.
- **The selection contributes the other −1.5°**, and roughly doubles both the slope difference (2.9% → 4.5%)
  and the intercept difference (0.26° → 0.50°). The same fixed S(l, b, d) selects a different *part* of each
  bar, because the two have different density distributions, so it weights the kinematic maps differently and
  shifts the node by a different amount.
- **This reconciles two statements that looked contradictory.** At a *fixed* galaxy the selection is almost
  irrelevant — it adds +0.54° to the bias and leaves the calibration slope unchanged to 1%. *Across* galaxies
  it is the dominant term in the transfer error. So the selection is harmless when calibrating and applying on
  the same galaxy, and harmful exactly in the configuration real data forces: calibrate on a simulation, apply
  to the Milky Way, whose bar differs from any snapshot by far more than t = 4 differs from t = 7.
- Practical consequence: the calibration systematic cannot be reduced by choosing a snapshot with the right
  pattern speed; it is set by how well the simulation reproduces the bar's *density distribution* as seen
  through the survey's selection.

## 2026-11-01 — Testing Zhang et al. (2024): <|v_R|/v_tot> beats the v_R quadrupole, but is not galaxy-free

Zhang et al. (2024) propose the m = 2 phase of <|v_R|/v_tot> as a bar-orientation proxy, more robust to
distance error than a <v_R> map; the GaiaNIR follow-up (arXiv:2604.18329) quotes 1–7° accuracy.
`scripts/compare_bar_angle_estimators.py` and `scripts/test_estimator_transfer.py` test it here.

**1. Robustness to distance error at a fixed galaxy — the claim holds, strongly.** t = 7, native bar angle,
with the selection function, 15 realisations:

| | median drift over 5–20% | median scatter |
|---|---|---|
| ⟨v_R⟩ quadrupole node | **9.06°** | 3.08° |
| ⟨\|v_R\|/v_tot⟩ m = 2 phase | **0.55°** | 1.79° |

Better on accuracy *and* precision. The raw phase (true axis −27.0°) reads −27.71, −27.76, −27.80, −26.89 at
0, 5, 10, 15% error — within 0.9° of the truth with **no calibration at all** — and only breaks down at 20%
(−23.69).

**Why.** ⟨v_R⟩ is *signed*: its inflow and outflow lobes partially cancel when distance smearing mixes
azimuths, and because the smearing is along the line of sight rather than isotropic the cancellation is
asymmetric, which rotates the node. ⟨\|v_R\|/v_tot⟩ is unsigned — it tracks σ_R/v_tot, which peaks along the
bar major axis — so mixing dilutes the amplitude without turning the phase.

**2. But the direct read-out is galaxy-dependent.** Taking the measured phase as the bar angle, 10% error plus
selection, over φ_true = 15–35°:

| | mean error | rms | max |
|---|---|---|---|
| t = 7, ⟨v_R⟩ node | +8.41° | 8.59° | 11.05° |
| **t = 7, ⟨\|v_R\|/v_tot⟩** | **+0.44°** | **0.62°** | **0.96°** |
| t = 4, ⟨v_R⟩ node | +10.97° | 11.28° | 14.63° |
| **t = 4, ⟨\|v_R\|/v_tot⟩** | **+4.44°** | 4.59° | 6.22° |

At t = 7 the estimator is essentially exact without calibration; at t = 4 it over-reports by 3–6°. The fitted
relations show why — the slope is near −1 but not equal to it, and it differs between snapshots:

| estimator | t = 7 slope | t = 4 slope |
|---|---|---|
| ⟨v_R⟩ node | −0.731 | −0.594 |
| ⟨\|v_R\|/v_tot⟩ | **−0.947** | **−0.825** |

**3. Transfer between snapshots: no better than the quadrupole.** Applying the t = 7 relation to t = 4 gives a
mean error of −3.49° (⟨v_R⟩) and −4.23° (⟨\|v_R\|/v_tot⟩). The slope *ratio* favours
⟨\|v_R\|/v_tot⟩ (0.87 vs 0.81, i.e. less compression) but the intercept difference works against it, and the
two end up comparable. So the estimator removes the distance-error sensitivity but **not** the galaxy
dependence — which, per the entry above, is the selection function interacting with each bar's density
distribution.

**Caveats.** The 9 angles in each scan share the same 10 distance-error seeds, so they are correlated and the
formal slope errors (±0.01–0.02) understate the true uncertainty; an earlier independent run gave −0.669 for
the t = 7 ⟨v_R⟩ slope against −0.731 here, a ~1.8σ difference by the formal errors. The transfer numbers in
particular carry roughly ±1.5° of realisation noise, so −3.49 vs −4.23 should not be read as a real ordering.
What is robust across runs is the factor ~16–22 difference in distance-error drift and the slope being much
closer to −1 for ⟨\|v_R\|/v_tot⟩.

Figures `figures/test2_bar_angle_estimators_nbody{,_sf}.png`,
`figures/test2_estimator_transfer_nbody_to_nbody_t4.png`.

## 2026-10-31 — Estimating the selection function from the data instead of knowing it (BACKFILLED log entry)

`scripts/selection.py` (`empirical_tables`, `ratio_tables`), `scripts/rescore_empirical_selection.py`.
The `sf` weighting used the S tables stored in the mock, i.e. perfect knowledge of the selection, which no
survey has. Two estimators built from the data alone, both rescoring the finished searches from saved
trajectories (no integrations):

- **`sfratio`** — the direct ratio ρ_obs/ρ_lib per (HEALPix nside 16 × 1 kpc distance) cell (user's proposal).
- **`sfemp`** — a separable S = s_sky × s_dist × s_R fitted to the data's three margins by weighted IPF.

Settings came from a scan at the truth: nside 32 and a **single** IPF pass for `sfemp`; iterating to
self-consistency through the 1/τ feedback makes it worse (correlation with the true S falls 0.73 → 0.55).

| how S is obtained | mean \|Ω_b bias\| | mean worst offset | mean LOO |
|---|---|---|---|
| none (`asis`) | 7.3% | 2.6σ | 1.34 |
| **ρ_obs/ρ_lib** (`sfratio`) | **3.6%** | 1.5σ | 1.05 |
| separable fit (`sfemp`) | 4.0% | 1.5σ | 0.94 |
| true S (`sf`) | 2.1% | 1.0σ | 0.92 |

- **An estimated S recovers about 70% of the gain from knowing S exactly**, and the direct ratio beats the
  separable fit in 4 of 5 snapshots.
- **The better estimate of S is the worse estimator of the parameters.** The separable fit reproduces the true
  S much better (correlation 0.73 against 0.48) yet recovers Ω_b slightly worse. The likelihood does not need
  S to be right, only right enough to fix the weighting within each block — which is why the noisy cell-by-cell
  ratio is good enough.
- Posteriors and a README in `figures/test2_schemeB_selection/` (20 corner plots, four treatments × five
  snapshots).

## 2026-11-01 — Combining ring phases by amplitude, not by median: the v_R bias becomes universal (BACKFILLED)

The per-ring m = 2 phases were being combined with a plain **median over a fixed 1–4 kpc window**, which gives
a ring with no bar signal the same vote as one with a strong signal. Replacing that with the **sum of the
complex m = 2 coefficients** (each ring weights itself by its own amplitude) changes the conclusions.

Drift of the measured angle from 0 to 10% distance error, selection on, 8 realisations:

| scheme | t = 2 | t = 3 | t = 4 | t = 5.5 | t = 7 | spread |
|---|---|---|---|---|---|---|
| ⟨\|v_R\|/v_tot⟩, median 1–4 | +4.87 | +7.40 | +4.17 | +2.97 | −0.37 | 7.77 |
| ⟨\|v_R\|/v_tot⟩, vecsum >30% peak | +3.85 | +5.98 | +3.95 | +3.09 | +2.06 | **3.92** |
| ⟨v_R⟩ node, median 1–4 | +9.95 | +8.88 | +9.18 | +9.05 | +11.08 | 2.20 |
| **⟨v_R⟩ node, vecsum 1–4** | +10.77 | +10.45 | +10.36 | +9.58 | +10.61 | **1.19** |

- Weighting halves the snapshot spread for ⟨\|v_R\|/v_tot⟩ — the user's suggestion was right that signal-free
  rings were voting.
- **It also removes t = 7's apparent immunity** (−0.37 → +2.06). The earlier "⟨\|v_R\|/v_tot⟩ is unbiased"
  result was an artefact of the median combination at one unrepresentative snapshot.
- **The decisive number is the scatter across snapshots, because that is what survives calibration:**
  ⟨v_R⟩ node **+10.35° ± 0.46°**, ⟨\|v_R\|/v_tot⟩ +4.01° ± 2.52°. The ±0.46° is comparable to the individual
  measurement errors, so the ⟨v_R⟩ drift is consistent with being *perfectly* universal across a factor-1.8
  range of pattern speed. **A large known bias beats a small unknown one**, so the ⟨v_R⟩ quadrupole is the
  better estimator after all — reversing the recommendation of the entry below.

**Verification** (`scripts/bar_angle_vecsum_verification.py`, 12 realisations, independent seeds per point):

| estimator | direction | mean error | rms |
|---|---|---|---|
| **⟨v_R⟩ node** | t = 7 → t = 4 | **−0.89°** | 1.05 |
| **⟨v_R⟩ node** | t = 4 → t = 7 | **+0.93°** | 1.25 |
| ⟨\|v_R\|/v_tot⟩ | t = 7 → t = 4 | −3.71° | 3.79 |
| ⟨\|v_R\|/v_tot⟩ | t = 4 → t = 7 | +4.16° | 4.26 |

The errors are antisymmetric under swapping source and target, as a real transfer bias must be — a useful
internal check. **With amplitude weighting the ⟨v_R⟩ calibration transfers between snapshots to ~1°**, against
the 1.9–3.5° found with the median combination.
Figures `figures/test2_bar_angle_vecsum_{drift,transfer}.png`.

**Methodological fix that made this measurable.** The earlier scripts used the *same* distance-error seeds at
every bar angle, correlating the points. Measured effect on the fitted slope: spread 0.125 across four seed
choices, against a formal fit error of 0.019 — 6.6×. With independent seeds per angle the spread halves to
0.064. This is why two transfer runs of the same quantity disagreed (−1.86 vs −3.49) and why slopes quoted to
three decimals earlier in this log should be read as ±0.05.

## 2026-11-01 — Why the <|v_R|/v_tot> drift differs between snapshots (BACKFILLED; inconclusive on cause)

With the median combination, the ⟨\|v_R\|/v_tot⟩ drift at 10% ranged from −1.05° (t = 7) to +5.98° (t = 3).
Measured bar properties against that drift, all five snapshots:

| snapshot | A₂ | R_bar | kinematic twist (1–4 kpc) | drift 0→10% |
|---|---|---|---|---|
| t = 2 | 0.472 | 4.25 | 17.2° | +3.86 ± 0.46 |
| t = 3 | 0.446 | 4.00 | 10.1° | +5.98 ± 0.79 |
| t = 4 | 0.472 | 4.25 | 9.1° | +2.70 ± 0.34 |
| t = 5.5 | 0.448 | 4.50 | 4.7° | +1.22 ± 0.64 |
| t = 7 | 0.397 | 5.00 | 4.8° | −1.05 ± 0.43 |

| correlation with drift | |
|---|---|
| bar length R_bar | **−0.96** |
| kinematic twist | +0.65 |
| bar strength A₂ | +0.66 |

- "Kinematic twist" is the peak-to-peak variation of the per-ring ⟨\|v_R\|/v_tot⟩ phase over 1–4 kpc at zero
  distance error. t = 7's bar is almost untwisted (−27.3 to −26.1°, 2.1° with finer binning); t = 4's runs from
  −30.4° at 1 kpc to −20.3° at 4 kpc. Smearing mixes radii, so a twisted bar has its phase rotated while a flat
  one does not — the natural mechanism.
- **But the cause is not established.** These five snapshots are one secular sequence, so R_bar, A₂, twist and
  Ω_b all co-vary; with n = 5 and mutually confounded predictors, −0.96 against +0.65 does not single out bar
  length. The obvious mechanism — the fixed 1–4 kpc window sitting at different fractions of the bar — was
  tested and **ruled out**: rescaling to 0.2–0.8 R_bar changed t = 7 from −1.17 to −1.17 and t = 4 from +2.97
  to +2.73.
- Superseded in practice by the amplitude-weighted combination (entry above), which shrinks the spread and
  makes the ⟨v_R⟩ node the preferred estimator regardless.

## 2026-11-02/03 — Test 2 at a 12.5% distance error, and the selection function you can actually have

The 10% campaign repeated at **12.5%** (σ_DM = 0.125·5/ln10 = 0.2714 mag). Nothing about the method
changed: same 257-point focused Sobol design, same DR3-Mira-like selection, same χ² schemes. Six
searches, 1,542 integrations: four on the cluster (t = 2, 3, 4, 5.5), two on the workstation
(t = 7 with and without the selection function). Scripts `run_test2_12p5pct_{local,cluster}.sh`;
`run_test2_posteriors.sh` is now parameterised by `SIGMA`/`TAG` and its `ONLY` is an ordered queue,
so the 10% defaults reproduce the old behaviour exactly.

**All biases below are against the tabulated finite-difference column** (the convention adopted
2026-11-01), scheme B, five snapshots.

| how S is obtained | available for real data? | 10% | 12.5% |
|---|---|---|---|
| none (`asis`) | — control | 5.3% | 9.3% |
| **ρ_obs/ρ_lib (`sfratio`)** | **yes** | **2.0%** | **3.1%** |
| separable fit (`sfemp`) | yes | 2.2% | 3.1% |
| true S (`sf`) | no — upper bound | 2.9% | 4.1% |

Per snapshot at 12.5% (Ω_b bias): t = 2 −4.1%, t = 3 +2.5%, t = 4 +2.3%, t = 5.5 −4.7%, t = 7 −2.0%
for `sfratio`; the 68% half-width grows 1.55 → 1.74 km/s/kpc (×1.13) from 10% to 12.5%.

**The method degrades gracefully**: a 25% larger distance error costs about one point of bias and
13% of posterior width.

**An estimated S beats the exact S — and the earlier claim to the contrary was a truth-convention
artefact.** The 2026-10-31 entry and `figures/test2_schemeB_selection/README.md` report
`sf` 2.1% against `sfratio` 3.6%, i.e. "an estimated S recovers about 70% of the gain from knowing
S exactly". Those numbers are scored against **our own measured Ω_b**, not the fd column. The same
posteriors scored against fd give `sfratio` 2.0% against `sf` 2.9% — the ordering **reverses**.
Both the README and that entry's table should be read as superseded. *(Retraction.)*

The mechanism (user, 2026-11-03): what the likelihood needs is for the library's spatial
distribution to match the data's, not for S to be recovered correctly. ρ_obs/ρ_lib forces exactly
that, cell by cell. The exact S cannot, because the library is not the simulation — it is orbits
integrated in a *trial* potential, time-sampled from t ≥ 0.25 Gyr and folded, so weighting it by the
true S still leaves a density mismatch. This also explains the "better S estimate, worse parameters"
puzzle recorded on 2026-10-31 (`sfemp` reproduces the true S at correlation 0.73 against `sfratio`'s
0.48, yet recovers Ω_b no better): fidelity to S is the wrong target.

**`sf` carries a positive Ω_b bias that the estimated S removes**: at 12.5%, t = 3 +6.0%, t = 4
+9.5%, t = 7 +2.6% with the true S, against +2.5%, +2.3%, −2.0% with the ratio. The t = 4 outlier
reported mid-campaign (+4.7% → +9.5% from 10% to 12.5%) is largely a known-S artefact — with the
ratio it is +0.2% → +2.3%.

**Trajectory time cadence: 50 Myr costs nothing measurable** (`scripts/test_time_cadence.py`,
rescoring finished searches on `traj[:, ::k]`). Storing every other snapshot halves the trajectory
files, which are 98% of a run's bytes.

| t = 2, scheme B, `sf` | Ω_b | bias |
|---|---|---|
| 25 Myr (30 library samples) | 42.96 [41.26–44.91] | −2.1% |
| 50 Myr (15) | 43.14 [41.32–45.19] | −1.7% |
| 100 Myr (8) | 42.87 [40.89–45.15] | −2.3% |

Medians move by < 0.2 km/s/kpc, a tenth of the error bar; the emulator's LOO rms is unchanged. What
*does* grow is χ²/N at the truth — +3.6% at t = 7 but **+12.4% at t = 2**, the fast bar, where a
coarser sampling thins the phase coverage more. The posterior barely notices because the extra
library noise is close to common across design points. `test2b_qmc_distance_error_run.py --cadence-step K`
thins before scoring *and* before saving, so the stored file and any later rescoring share one grid.

**The fd truth column is itself noisy**, which caps how well a per-snapshot bias can be measured:
over the 49 snapshots in 2 ≤ t ≤ 8 the residual about a smooth fit is **0.66 km/s/kpc (2.1%)**, and
adjacent snapshots 122 Myr apart differ by up to 4.15 — far more than a bar's pattern speed can
physically change. Against a mean |bias| of 3.1% (≈1.0 km/s/kpc), roughly two-thirds of what we
quote may be the method and one-third the truth column. Individual outliers deserve correspondingly
less weight.

**In progress.** Seven fill-in snapshots (t = 2.375, 2.625, 3.375, 3.625, 4.5, 5.0, 6.25), two per
interval between the four fastest runs and one between t = 5.5 and 7, launched on the cluster
2026-11-03 12:11 at the 50 Myr cadence. Twelve points from 25.2 to 43.9, largest gap 5.4 → 3.0, the
range deliberately unchanged. Purpose: separate a systematic trend in Ω_b from snapshot scatter,
which n = 5 cannot do. **Caveat that does not go away with more points** — these are one galaxy in a
secular sequence, so Ω_b, A₂ and R_bar co-vary; twelve snapshots is not twelve independent galaxies,
and this gives a systematic *along this sequence*, not a Milky Way systematic.

Figures: `figures/key_results_12p5pct/` (summary, corner plots per snapshot, README),
`figures/test2_error_level_comparison{,_sfratio}.png`, `figures/test2_snapshot_coverage.png`,
`figures/mock_validation/test2_mock_grid_12.5pct.png`. `figures/` itself was re-filed — see
`figures/README.md` and `scripts/organise_figures.py`.

## 2026-11-04 — The galaxy set goes from one simulation to 25 galaxies, and the bar-angle systematic is 4.2° (not 2.7°)

Two things happened today: the test set grew from the N-body run to 13 independent Auriga galaxies, and the
radial window used to sum the m = 2 phase was scanned instead of assumed.

**1. The Auriga set.** `scripts/survey_auriga_bars.py` measures A2_max, the radius of the m = 2 peak and the
bar radius for all 28 level-4 haloes, for reference; the 15 with MW-frame stars and selection-function mocks
here are Au2, 5, 9, 10, 12, 13, 14, 17, 18, 20, 22, 24, 26, 27, 28. Of those, Au2 and Au13 are interacting —
`scripts/check_auriga_interactions.py` reproduces the cut independently, flagging a companion above 5% of the
host stellar mass inside R200 at 0.175 and 0.060 — in agreement with the interaction classification in
Fagkoudi et al. (2025). An interaction breaks the steady state and drives its own m = 2, so both are dropped.
That leaves the 13 in `scripts/galaxies.py:AURIGA`: Au5, 9, 10, 12, 14, 17, 18, 20, 22, 24, 26, 27, 28.

`scripts/measure_auriga_pattern_speed.py` gives their pattern speeds: 16.8–65.1 km/s/kpc, with
R_CR/R_bar = 1.11–2.38 (11 of 15 below 2.0, i.e. mostly fast bars). Tables `results/auriga_bar_survey.csv`,
`results/auriga_interactions.csv`, `results/auriga_pattern_speed.csv`.

**2. The window scan.** `scripts/scan_bar_angle_windows.py` caches the per-ring m = 2 coefficients once for
every (galaxy, bar angle, realisation, estimator) — 25 x 6 x 8 x 2 x 24, `results/bar_angle_ring_cache.npz` —
then scores 17 window rules over the cache at no further cost. The score is the leave-one-out transfer rms:
calibrate on each galaxy in turn, infer the other 24, take the rms error. That is the systematic a user incurs
applying a simulation calibration to a galaxy they did not calibrate on.

⟨|v_R|/v_tot⟩ beats the ⟨v_R⟩ quadrupole for **every one of the 17 rules** (4.18–9.05° against 7.93–45.6°),
confirming the 2026-11-01 entry on a set that is no longer one galaxy. Best rules, ⟨|v_R|/v_tot⟩:

| rule | slope | LOO mean | LOO worst | time corr |
|---|---|---|---|---|
| **`self:0.4`** (rings above 0.4 of their own peak amplitude) | 0.844 | **4.18°** | 12.58° | +0.30 |
| `self:0.5` | 0.838 | 4.40° | 12.11° | +0.42 |
| `vR:0.5` (rings chosen from the ⟨v_R⟩ amplitude profile) | 0.821 | 4.91° | 18.66° | **−0.06** |
| `self:0.7` (what was used before today) | 0.825 | 5.68° | 12.95° | +0.56 |
| `fixed:1-4` (fixed kpc window) | 0.785 | 7.02° | 30.82° | −0.14 |

So a window scaled to the data's own amplitude is worth ~2.8° over a fixed kpc window, and the threshold
matters: 0.4 beats the 0.7 in use by 1.5°. Table `results/bar_angle_window_scan.csv`.

**The `time_corr` column in this table is not trustworthy and has been retracted.** It was meant to be the
correlation of a galaxy's offset with snapshot time across the N-body sequence, but the code took
`np.arange(len(snaps))[:-1]` against the galaxy list: the index is not the time ordering (the list starts at
t = 7, then runs t = 2 upward), and `[:-1]` assumed the only non-N-body galaxy was Au18 sitting last, which
stopped being true once the 13 Auriga haloes were added — so the 25-galaxy column correlated an arbitrary
index against a mixture of two suites. Fixed in `scan_bar_angle_windows.py` to correlate against the actual
snapshot time over the N-body galaxies only; **the scan must be re-run before any time_corr number is
quoted**, and no conclusion about which rule family removes the time-ordered trend should be drawn from the
numbers in the table above. The LOO columns are unaffected — they never used the ordering.

**3. Retraction of the number quoted from the N-body-only scan.** An earlier run of the same scan over the
N-body snapshots alone (13 galaxies) gave a best LOO mean of **2.74°**, and that number was quoted. On the
25-galaxy set it is **4.18°**. The N-body-only figure understated the systematic by ~1.5x, because snapshots
of one secularly evolving galaxy share its structure and the leave-one-out test leaks across them — exactly
the galaxy dependence the 2026-11-01 entry identified. **4.18° is the number to quote.** The ranking also
moves: `vR:0.5` was top on the N-body-only set and is third here, and the time_corr signs flip, so neither the
ordering nor the trend diagnosis from the N-body-only scan should be carried forward.

**Caveats.** 8 realisations per (galaxy, angle) and 6 angles spanning 15–35°, with shared distance-error seeds
across angles as before, so the rules at the top differ by less than their own spread — `self:0.4` against
`self:0.5` (4.18 vs 4.40) is not a real ordering, and choosing finely among the leaders would over-fit these
25 galaxies. The Auriga bar radii come from the A2(R) profile without a visual check. The blind test in
`results/bar_angle_blind_test.csv` (13:14, so N-body only, before the Auriga set existed) is superseded on
the numbers but still shows the shape of the result: the amplitude correction helps ⟨|v_R|/v_tot⟩
(mean |error| 1.87° to 0.79°) and interval coverage 1/6 to 5/6, while leaving ⟨v_R⟩ no better.

## 2026-11-04 — The 13 Auriga galaxies go into the transfer test: the bar-strength hypothesis fails, and the bias tracks corotation instead

The ⟨|v_R|/v_tot⟩ angle bias looked bar-strength dependent on the N-body sequence plus Au18 (r = −0.73,
p = 0.007, entry above), and correcting for it narrowed the calibration band from ±1.53° to ±1.10°. The
N-body run spans almost no bar strength on its own, so the 13 non-interacting barred Auriga galaxies were
added to test the relation on galaxies that actually differ. **It does not survive.**

**The set-up.** `test_bar_angle_transfer_12p5.py` was generalised from "12 N-body snapshots + Au18" to any
mixture of the two suites: `t_of`/`label` no longer special-case Au18, pattern speeds come from
`results/auriga_pattern_speed.csv` for Auriga and the snapshot table for the N-body run, and the two suites
are drawn apart (viridis circles along the N-body time sequence, warm squares for Auriga, Au18 black).
Serially the 25 galaxies take about six hours, so `run_transfer_parallel.py` farms the 150
(galaxy, angle) measurements over a process pool — same seeds, identical table, about four minutes.

**1. Adding Auriga makes the transfer worse, as it should.** Calibration fitted on t = 7, applied to
everything else:

| estimator / window | 13 galaxies (rms, max) | **25 galaxies (rms, max)** |
|---|---|---|
| ⟨v_R⟩ / fixed 1–4 kpc | 3.22°, 11.63° | 5.32°, 18.41° |
| ⟨v_R⟩ / kinematic window | 4.30°, 8.84° | 8.01°, 31.84° |
| ⟨\|v_R\|/v_tot⟩ / fixed 1–4 kpc | 4.15°, 9.84° | 6.35°, 23.69° |
| **⟨\|v_R\|/v_tot⟩ / kinematic window** | **3.05°, 7.91°** | **4.26°, 15.03°** |

⟨|v_R|/v_tot⟩ with the kinematic window stays the best combination, and the ordering of all four is
unchanged, so the estimator choice is robust. But the numbers rise across the board: snapshots of one
galaxy share its structure, and the 13-galaxy figures were measuring that, not galaxy-to-galaxy transfer.
The leave-one-out mean for ⟨|v_R|/v_tot⟩ / kinematic window is 5.68°, which is exactly the `self:0.7` row
of the independent window scan over the same 25 galaxies — two code paths, same number.

**2. The bar-strength correlation collapses.** Re-running `plot_bar_angle_amplitude_correction.py` on 25
galaxies:

| | 13 galaxies | **25 galaxies** |
|---|---|---|
| offset vs bar-strength proxy | r = **−0.73** (p = 0.007) | r = **+0.22** (p = 0.30) |
| leave-one-out systematic | 3.55° → **2.81°** with the term | 3.30° → **3.44°** with the term |
| calibration band half-width | ±1.53° → **±1.10°** | ±1.60° → **±2.08°** |

The sign flips, the significance vanishes, and the correction now makes both the systematic and the band
*worse*. **This is not a failure of the proxy.** `results/bar_strength_proxy_check.csv` checks it directly:
across the 13 Auriga galaxies the observed density m = 2 amplitude tracks the true A2_max at r = +0.89
(p < 0.001). It is compressed — true A2_max spans a factor 1.90 (0.299–0.566), the observed proxy only 1.26
(0.301–0.379) — but it ranks the galaxies correctly. The offset simply is not a function of bar strength
across galaxies: on the 13 Auriga alone, r = +0.26 (p = 0.40), and −0.10 with Au5 removed. Au12, Au14 and
Au5 have the same proxy value to within 0.001 and offsets of +0.9°, −0.0° and −7.6°.

What the earlier r = −0.73 was measuring is the N-body sequence's own evolution: as that one bar grows, its
strength and its structure change together, and Au18 supplied a single extra point. That is an intra-galaxy
trend, not a transferable law.

**3. What the bias does track: corotation radius.** Correlating the per-galaxy offset against eight
candidates over the 13 Auriga galaxies (⟨|v_R|/v_tot⟩, `self:0.4`):

| quantity | Pearson r | p | Spearman ρ |
|---|---|---|---|
| **R_CR** | **+0.79** | 0.001 | **+0.92** |
| pattern speed Ω_p | −0.59 | 0.035 | −0.85 |
| R_bar | +0.46 | 0.111 | +0.41 |
| true A2_max (bar strength) | +0.26 | 0.399 | +0.19 |

R_CR and Ω_p are the same statement. The relation is not a leverage artefact: Au20 sits at R_CR = 11.3 kpc,
3.6σ from the median, but removing it leaves Pearson +0.61 / Spearman +0.90, and removing both Au20 and Au5
leaves **+0.90 / +0.91**. Spearman stays between +0.90 and +0.93 in every subset. Physically this is the
more natural axis anyway: ⟨|v_R|/v_tot⟩ traces the radial-motion lobes, whose phase relative to the bar is
set by which orbit families are populated — that is, by where the resonances sit — not by how strong the
bar is. The N-body sequence on its own gives only r = +0.47 (p = 0.12) over R_CR = 5.1–8.2 kpc, so the
relation is visible across galaxies, not within one galaxy's evolution.

**Caveat on using it.** Bar strength was attractive because the same data provides it; R_CR is not directly
observable and needs Ω_p, which for the Milky Way comes from a separate measurement (this pipeline's own, or
the literature). Whether a correction in R_CR is usable in practice is a different question from whether the
dependence is real, and only the second is settled here.

**4. Au5 is a persistent outlier and should probably be dropped.** It is the worst galaxy in every test:
leave-one-out transfer error 11.62° against 8.67° for the next worst and 3.38° for the mean; offset −7.6°
against a −1.0 to +2.6 range for the other twelve; and it is the galaxy that drags the corotation
correlation from +0.98 to +0.79. It also has the weakest bar in the sample, A2_max = 0.299, essentially on
the bar/no-bar boundary of `survey_auriga_bars.py` — its measured phase in the bottom panels of
`figures/test2_bar_angle_transfer_12p5.png` is flat and non-monotonic in φ_b, i.e. it is not tracking a bar
at all. It is in the sample because the selection criterion is non-interaction (Fagkoudi et al. 2025), not
bar strength. **Not dropped — flagged for a decision**, since excluding it on the basis of the result it
spoils needs a stated, independent criterion (an A2_max floor would be one).

**5. Ground-truth potentials.** `build_auriga_potential.py --halo N` was run for all 13, following the Au18
and N-body setups unchanged: spherical Multipole for the dark halo (a triaxial halo would contribute its own
m = 2, degenerate with the bar), CylSpline with no symmetry for stars and gas, a Plummer black hole at the
level-4 softening. Output `mock/auN_potential/{dm,stars,gas,bh}.ini` plus `summary.json`; about 3.5 minutes
per halo. `measure_au18_pattern_speed.py --galaxy auN` then writes `results/auN_ground_truth.json` in the
same format as `nbody_ground_truth.json`, with the resonance radii computed from the new potential. Cross-
check on Au5: Ω_p = 45.11 ± 0.57 from the Dehnen Fourier method against 45.113 measured independently in
`results/auriga_pattern_speed.csv`, and R_CR = 5.39 kpc from the AGAMA potential against 5.30 kpc from the
particle-based Ω(R).

**Two bugs found and fixed.**
- `scan_bar_angle_windows.py`: the `time_corr` column correlated `np.arange(len(snaps))[:-1]` against the
  offsets. The index is not the time ordering (the list starts at t = 7, then runs t = 2 upward) and `[:-1]`
  assumed the only non-N-body galaxy was Au18 sitting last. Now correlates against the actual snapshot time
  over the N-body galaxies only. Corrected values are **+0.48 to +0.96 for every rule** — the time-ordered
  residual is real, universal, and removed by no window rule; the earlier reading that the `vR:*` rules
  removed it was an artefact of the broken statistic. `self:0.4` has both the lowest systematic (4.18°) and
  the weakest residual trend (+0.48), so it remains the adopted window.
- `build_auriga_potential.py`: the "force from the gas outside the CylSpline grid" check built a Multipole
  with rmin = 1 kpc from particles that all sit beyond 50 kpc, so AGAMA extrapolated inward over a decade
  and a half with no mass to constrain it — for Au5 it reported −1.27e5 (km/s)² at R = 8 kpc, twice the
  whole galaxy's v_c² and the wrong sign. Replaced with direct summation. The exported potentials were never
  affected: the bad object was only ever used for this printed diagnostic. **Au5, Au9, Au10 and Au12 were
  built before the fix and still carry the old number in their `summary.json`.**

Figures `figures/test2_bar_angle_transfer_12p5.png`, `figures/test2_bar_angle_amplitude_correction.png`,
`figures/test2_bar_angle_calibration_band.png`, `figures/auN_pattern_speed.png`.
Tables `results/bar_angle_transfer_12p5.csv` (150 rows), `results/bar_strength_proxy_check.csv`,
`results/auN_ground_truth.json`.

## 2026-11-05 — THE PIPELINE, written down: the exact configuration a Test 2 run must use

Read this before launching anything. Every choice below is one that was tested, decided and recorded
somewhere else in this file, and every one of them was then got wrong in the Auriga campaign of
2026-11-04 by rebuilding the configuration from a run script's defaults instead of from the record.
Four of five were wrong; the cost was a full overnight cluster run and most of a morning.

**The configuration.**

| | value | why, and where it was decided |
|---|---|---|
| design | `results/test1_nbody_qmc_focused/design.csv`, **257 points** | the focused Sobol grid; shared by every galaxy |
| Ω axis | rescaled by Ω_true / **26.02** (`OMEGA_REF`) | `scaled_design()`; only the Ω box moves, per galaxy |
| mock | `<gal>_mock_selection_sigmaDM0.271_N50k.hdf5` | 12.5% distance error, σ_DM = 0.125·5/ln10 |
| χ² scheme | **B** = `fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024` | σ **ring averages dropped**. See below — this is the big one |
| library weighting | **`sfratio`** = ρ_obs/ρ_lib per (HEALPix **nside 32** × **1 kpc** distance) cell | 2026-11-02/03: 3.1% mean \|Ω_b bias\| at 12.5%, against 4.1% for the true S and 9.3% for none |
| distance draws | **K = 10**, pooled | `selection.observed_library(n_draw=10)`; K=1 biases χ² high parameter-dependently and costs LOO 1.47 → 0.65 |
| orbit sampling | **50 Myr** (`--cadence-step 2`, 21 of 41 snapshots over 1 Gyr) | posterior cost < 0.2 km/s/kpc, halves the bytes |
| truth | N-body: the simulation table's **finite-difference** column. Auriga: our own Dehnen measurement | adopted 2026-11-01; Auriga has no such table |

The emulated column is therefore
`logLs_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024_sfratio`, and the scoring is a **re-score**
(`rescore_empirical_selection.py --estimator ratio --n-draw 10 --cadence-step 2`), which needs only the
saved trajectories — no orbit integration. `run_test2_posteriors.sh` and `run_auriga_posteriors.sh`
produce `observed`, `asis` and `sf` on **scheme A** during the search; none of those three is the
answer, they are controls.

**Scheme A is biased high in every single run, and the mechanism is understood** (user, 2026-11-05):
*the distance error makes the stars look hotter, and the pattern speed rises to compensate*. Scheme A
keeps the σ ring averages, which carry that inflation; scheme B drops them. Measured over the twelve
N-body snapshots at 12.5%, same `sf` weighting:

| | mean bias | mean \|bias\| | higher than B |
|---|---|---|---|
| scheme A (σ m = 0 kept) | **+11.4%** | 11.4% | **12 of 12 runs** |
| scheme B (σ ring averages dropped) | +2.4% | 3.2% | — |

Per-snapshot A−B runs +1.0 to +22.7 points, never negative. Any uniformly positive Ω_b bias of order
10% is this, and nothing else, until scheme B has been checked.

**Traps.**
- `run_meta.json` records the **integration** metadata. After a re-score it still says
  `cadence_step: 1, snapshot_dt_myr: 25.0` even though the `sfratio` columns were scored at 50 Myr.
  The metadata does not describe the scored column.
- The variant name `sfratio` does **not** encode K. `test2_t7_sf_12p5pct` carries `sfratio`,
  `sfratioK1` and `sfratioK10`, and the plain one matches neither (max \|Δ logL\| 7.5 against K1,
  2.9 against K10). The Auriga `sfratio` columns are K = 10. Resolve before comparing suites.
- `claim()` uses an `O_EXCL` lock with **no expiry and no stale-lock reclamation**. A killed worker
  leaves a lock and that design point is skipped for ever — it merges as NaN and the emulator dies on
  `Input y contains NaN`. Delete the run's `*.lock` before any restart. This cost au9 an hour.
- `potential_family` and `steady_state_likelihood` used to special-case the literal name `"au18"`;
  generalised 2026-11-05 to any `au<N>` (`_is_auriga`). Au18 and the N-body paths are provably
  unchanged: `POT_DIR == galaxy("au18")["pot_dir"]` and `FILES == files("au18")`.

## 2026-11-05 — The seven Auriga galaxies in the correct configuration: Ω_b to 2.3%, and the Ω_b baseline doubled

Batch 1 (Au9, 10, 17, 18, 24, 26, 27) ran overnight on the cluster, 257 points each, then was
re-scored into the configuration above. `figures/test2_pattern_speed_recovery_12p5pct_12pt_plus_auriga.png`
overplots them on the twelve N-body snapshots.

| galaxy | Ω_b truth | recovered | bias | φ_b | S | bar_frac | LOO | scheme A / `sf` |
|---|---|---|---|---|---|---|---|---|
| Au9 | 36.77 | 36.31 | −1.3% | 19.6 | 1.08 | 0.73 | 0.66 | +6.2% |
| Au10 | 56.65 | 56.87 | +0.4% | 16.5 | 1.02 | 0.78 | 1.20 | +1.4% |
| Au17 | 50.95 | 49.09 | −3.7% | 18.2 | 1.25 | 0.59 | 0.67 | +4.0% |
| Au18 | 36.27 | 36.48 | +0.6% | 23.3 | 1.10 | 0.94 | 0.42 | +11.2% |
| Au24 | 32.78 | 34.11 | +4.0% | 20.8 | 1.15 | 0.72 | 0.50 | +14.3% |
| Au26 | 65.14 | 66.17 | +1.6% | 18.9 | 1.12 | 0.75 | 0.74 | +6.4% |
| Au27 | 39.16 | 41.05 | +4.8% | 21.0 | 1.06 | 0.79 | 0.41 | +10.4% |

- **Ω_b: mean \|bias\| 2.3%, mean bias +0.9%, five high and two low** — against the N-body's 2.8% on the
  same axes. The method transfers to galaxies it has never seen, and the sign asymmetry of the
  scheme-A numbers (+7.7%, 7 of 7 high) is gone.
- **The Ω_b baseline roughly doubles**: the N-body set spans 25–44 km/s/kpc; Au26 at 65.1 recovers to
  +1.6% and Au10 at 56.7 to +0.4%. Nothing breaks at the fast end.
- **The emulator is much better behaved**: LOO 0.41–0.74 for five of seven, against 0.88–1.62 on the
  K = 1 scoring. That is the K = 10 pooling doing what `selection.py` predicted.
- **φ_b is not fixed and is not an artefact of any of this.** It recovers at 16.5–23.3° against a truth
  of 27°, mean **−7.3°**, and barely moved under any of the four corrections. It is continuous with the
  kinematic compression measured on 2026-11-04: the cheap ⟨\|v_R\|/v_tot⟩ estimator gives −4.0° on the
  same mocks and the full model −9.7°, i.e. **the dynamical model is biased about twice as hard as the
  estimator it was meant to improve on**, and very consistently (0.9° galaxy-to-galaxy scatter). This
  is the open problem.
- **bar_frac is low**: mean 0.76 against a truth of 1. S is mild at 1.11.

**Caveats.** The Auriga truths are our own Dehnen measurements, a different convention from the N-body
finite-difference column on the same axes, and the convention is not cosmetic (2026-11-02/03 shows it
reversing the `sf`/`sfratio` ordering). The N-body `sfratio` column's K is unresolved, affecting
smoothness rather than location. Both are to be cleaned up in a self-consistent re-run. The campaign
itself was integrated at 25 Myr and thinned to 50 Myr at scoring, rather than integrated thinned.

**The grid maximum, the emulator maximum and the posterior median are three different answers.** Over
the twelve N-body snapshots: best evaluated point mean \|error\| 1.24 km/s/kpc, emulator maximum 1.53,
**posterior median 0.88**. The median — an integral over the ridge and the other three parameters — is
the best conditioned and is what should be quoted; an argmax on a ridge this flat is set by structure
below the emulator's own noise floor (LOO 0.7–1.3 in logL), which is why a grid point can land on the
truth by luck while the emulator maximum sits 2 km/s/kpc away. But the spread between the three is a
real unreported systematic: median (spread)/(68% half-width) = 0.62, and **in 3 of 12 runs the spread
exceeds the quoted 1σ half-width** (worst, t = 4: three answers spanning 31.6–35.2 against a half-width
of 2.44). Quote that as a floor on the method's internal consistency.

Scripts added: `run_auriga_posteriors{,_cluster}.sh`, `archive_auriga_runs.sh`,
`watch_auriga_progress.sh`, `rescore_auriga_sfratio.sh`, `emulate_auriga_schemeB.sh`,
`watch_rescore.sh`.

## 2026-11-04/05 — Bar angle: what the galaxy-to-galaxy offset depends on (OPEN), and the Auriga-calibrated band

**OPEN QUESTION, to be settled before any bar angle is quoted: which bar property does the
calibration depend on?** The compression of the measured m = 2 phase differs from galaxy to galaxy
by up to 15°, and three candidate mechanisms have been tested and refuted. Nothing below should be
read as a mechanism; the dependence is empirical.

**1. It is not bar strength, and the earlier claim that it was is retracted.** On 12 N-body
snapshots plus Au18 the per-galaxy offset correlated with the observed m = 2 density amplitude at
r = −0.73 (p = 0.007), and correcting for it narrowed the band from ±1.53° to ±1.10°. On the
25-galaxy set that becomes **r = +0.22 (p = 0.30)**, the sign flips, and the correction makes both
the systematic (3.30° → 3.44°) and the band (±1.60° → ±2.08°) *worse*. This is not a proxy failure:
the observed amplitude still tracks the true A2_max at r = +0.89 across the 13 Auriga. The original
r = −0.73 was the N-body run's own bar growth over time, with Au18 as a single extra point — an
intra-galaxy trend, not a transferable law. *(Retraction of the 2026-11-01 amplitude correction.)*

**2. It is not intrinsic misalignment; it is all in the distance-error drift.** Splitting each
galaxy's error into the zero-error misalignment of the kinematic quadrupole from the bar axis, and
the drift the 12.5% smearing adds (`diagnose_bar_angle_outliers.py`):

| | intrinsic | drift | transfer offset |
|---|---|---|---|
| Au5 | +2.7° | **+10.9°** (largest of 25) | −7.6° |
| Au20 | −0.1° | **−1.0°** (only non-positive) | +7.7° |
| Au14 (control) | +1.1° | +4.7° | −0.0° |
| 13 Auriga range | −1.0 to +2.7 | −1.0 to +10.9 | −7.6 to +7.7 |

Across the 13, the transfer offset is explained by the drift (r = −0.94, ρ = −0.91) and barely at
all by the intrinsic misalignment (r = −0.54, ρ = −0.31). Every galaxy's kinematic quadrupole sits
within a couple of degrees of its bar when distances are perfect — the problem is created by the
observation, not by the galaxies.

**3. The drift tracks corotation radius, with no mechanism.** Over the 13 Auriga, drift vs R_CR
gives r = −0.81 (p = 0.0007), ρ = −0.84, robust to dropping either leverage point (Au20 at
R_CR = 11.3 kpc, or Au5): ρ stays between −0.82 and −0.93 in every subset. It also reproduces
*within* the single N-body galaxy as its own bar slows, R_CR 5.4 → 8.6 kpc: r = −0.84, ρ = −0.89
(excluding t = 2). Bar strength over the same 13 gives r = −0.09 (p = 0.76).

Three mechanisms were tested and all fail:
- **sigma/R azimuthal scrambling.** If smearing of ~1 kpc scrambles azimuth as sigma/R, the drift
  should track where the signal sits. It does not: R_eff gives r = −0.29 (p = 0.34), and
  corr(R_CR, R_eff) = +0.20, so R_CR is not proxying for signal radius. Partial correlations:
  R_CR survives controlling for R_eff (−0.80, p = 0.001), R_eff does not survive controlling for
  R_CR (−0.21, p = 0.49). The quantitative sigma/R_eff prediction leaves an rms residual of 2.45°
  against a 2.81° spread, and predicts +4.2° for Au20, which measures −1.0°.
- **Radial phase twist** across the measurement window: r = −0.06 (p = 0.86).
- **Position error vs velocity error.** The distance error corrupts v_t = 4.74 mu d as well as
  position. Isolating them (`diagnose_drift_position_vs_velocity.py`, rescaling the proper motions
  so the same stars sit in the right place with the wrong velocity and vice versa) shows both
  contribute comparably (mean |pos| 3.6°, |vel| 4.2°) but **neither alone correlates with R_CR**
  (−0.36 and +0.12); only the full combination does (−0.78). The decomposition is strongly
  non-additive — for Au5 the velocity-only drift is −23.8° against a full drift of +11.2°.

**4. It is not the selection function** (user's test, 2026-11-05). Switching the DR3-Mira-like
selection off and keeping the distance error does not shrink the galaxy-to-galaxy spread — it grows
slightly, 2.79° → 3.36° (sd), range 12.35° → 13.82° — and the R_CR correlation *strengthens*,
−0.76 → −0.83. The two arms agree galaxy-by-galaxy at r = +0.95. So the effect lives in the
smearing acting on each galaxy's own kinematics, not in the selection-galaxy pairing. **This
supersedes the 2026-11-01 attribution of the transfer offset to "the selection function
interacting with a different bar"** for this component. Removing the selection *raises* the mean
drift 5.02° → 6.18°, consistent with (not proof of) outer-disc stars scattering inward: beyond
corotation the bar-driven m = 2 velocity response flips sign, so contaminants from outside R_CR
would rotate the measured phase, and the Mira selection suppresses them. **The direct test — tag
the stars in the window by their true radius relative to R_CR and see whether the phase shift is
carried by the beyond-corotation population — has not been run.**

**5. The calibration band, from Auriga, with the N-body as a blind check**
(`plot_bar_angle_auriga_calibration.py`). Because the dependence is on a bar property we cannot
name, the calibration must be a band over a sample spanning a wide range of bar properties. The 13
Auriga are separate galaxies in cosmological environments spanning Omega_b 16.8–65.1 km/s/kpc and
R_CR 4.8–11.3 kpc; the 12 N-body points are one bar at 12 epochs, with every property correlated
through time. So: calibrate on Auriga, infer the N-body through it, compare with its known truth.

| estimator / window | band | slope | ±phi_b (formal) | blind mean | blind rms |
|---|---|---|---|---|---|
| ⟨v_R⟩ / fixed 1–4 kpc | 5.71° | 0.42 | ±6.79° | +1.04° | **3.36°** |
| ⟨v_R⟩ / kinematic | 4.76° | 0.40 | ±5.96° | −1.80° | 3.58° |
| ⟨\|v_R\|/v_tot⟩ / fixed | 4.98° | 0.76 | ±3.28° | +2.91° | 3.98° |
| ⟨\|v_R\|/v_tot⟩ / kinematic | **4.22°** | **0.94** | **±2.25°** | **−3.92°** | 4.70° |

- **The tightest calibration is the worst blind performer.** ⟨|v_R|/v_tot⟩ with the kinematic
  window has a near-1:1 slope and the narrowest band, so its formal uncertainty is ±2.25° — but its
  blind error is 4.70° rms, because the N-body snapshots sit as a *family* ~3.9° below the Auriga
  median rather than scattered through the band. **The band width underestimates the true transfer
  error by about a factor of two.** The ⟨v_R⟩ panels look better blind only because a slope of 0.4
  makes their medians coincide by accident; their formal ±6–7° is useless for a measurement.
- A suite-to-suite offset of this size is what the unnamed bar-property dependence predicts, and is
  the strongest argument that it must be identified rather than marginalised over.
- Caveats: Au5 sits along the bottom of both ⟨|v_R|/v_tot⟩ panels and inflates the 16th percentile;
  a percentile band over 13 galaxies has poorly determined tails. `--drop au5` gives the sensitivity.

**Au5 and Au20 are the two extremes and should be kept in view.** Au5 has the weakest bar in the
set (A2_max = 0.299, essentially the bar/no-bar boundary of `survey_auriga_bars.py`), the shortest
(R_bar = 3.0 kpc), the largest drift, and a leave-one-out transfer error of 11.6° against a 3.4°
mean. Au20 is the only galaxy with corotation beyond the solar circle (11.3 kpc against 4.8–7.2 for
the rest) and is essentially immune to the smearing. Neither has been dropped: excluding a galaxy
on the basis of the result it spoils needs an independent criterion, and the non-interaction cut
(Fagkoudi et al. 2025) is the one in force.

Figures `test2_bar_angle_auriga_calibration.png`, `test2_smeared_velocity_maps_auriga_outliers.png`,
`test2_bar_angle_amplitude_correction.png`, `test2_bar_angle_calibration_band.png`.
Tables `bar_angle_auriga_calibration.csv`, `bar_angle_outlier_diagnosis.csv`,
`bar_angle_drift_mechanism.csv`, `bar_angle_drift_pos_vs_vel.csv`,
`bar_angle_drift_no_selection.csv`, `bar_strength_proxy_check.csv`.

## 2026-11-05 — A kinematic prior on φ_b breaks the φ_b–bar_frac degeneracy, and bar_frac's bias with it

The corner plots all show the same structure: the dynamical model constrains φ_b weakly, and because
φ_b and bar_frac are degenerate, the weak angle drags the bar strength with it. But φ_b is also
measurable *independently* of the model, from the m = 2 phase of ⟨|v_R|/v_tot⟩ — no orbit library,
no trial potential, just the kinematics — and that measurement is three times tighter than the
model's own. So feed it in as a prior (user's proposal, 2026-11-05).

**Method** (`plot_corner_with_kinematic_prior.py`). The kinematic angle is measured with the adopted
window (⟨|v_R|/v_tot⟩, `self:0.3`) and inverted through the Auriga calibration median; σ is the
band half-width over the slope, ±1.88°. The prior is applied to the finished chain by **importance
weighting**, w_i = exp(−½((φ_i − φ_kin)/σ_kin)²) — exact, because the target is the same likelihood
times a bounded prior, and it costs 28 s a galaxy instead of re-sampling. Effective sample size is
reported: mean 3150 of 12800, minimum 807.

**Circularity is handled.** The calibration is built from the 13 Auriga, so an Auriga galaxy's prior
is derived **leave-one-out** from the other twelve; the N-body priors use the full calibration and
are genuinely blind. 19 galaxies have posteriors so far (12 N-body + 7 Auriga of batch 1).

| | \|error\| | bias | width | within 1σ |
|---|---|---|---|---|
| **φ_b** | 5.82 → **1.60**° | −5.82 → **−0.40**° | 5.41 → 1.83° | 9/19 → 14/19 |
| **bar_frac** | 0.160 → **0.137** | −0.143 → **+0.031** | 0.287 → 0.252 | 13/19 → 15/19 |
| Ω_b | 0.924 → 1.062 | −0.168 → +0.319 | 2.242 → 2.201 | 17/19 → 17/19 |
| S | 0.077 → 0.081 | +0.029 → +0.032 | 0.172 → 0.148 | 18/19 → 14/19 |

- **φ_b: 3.0× tighter, 3.6× more accurate, and the −5.8° systematic essentially vanishes.** That
  much is almost tautological — the prior is tighter than the posterior.
- **The real result is bar_frac.** Its width barely moves (14%) but its **bias collapses by a factor
  4.6**, −0.143 → +0.031. This is the degeneracy working as the user described: the model was
  pulling φ_b low, and bar_frac came down the degeneracy with it. Pin φ_b and bar_frac returns to
  the truth. Visible directly in `t5`: the flat bar_frac histogram peaks near 0.8, the re-weighted
  one straddles 1.0.
- **Ω_b and S barely move**, which is the control: the prior is not smuggling information into the
  parameters it should not touch. Ω_b's \|error\| rises slightly (0.92 → 1.06) and its bias turns
  mildly positive, so the prior is not free.
- **The blind case is no worse than the leave-one-out one**: N-body φ_b \|error\| **1.48°** with the
  full Auriga calibration, Auriga **1.80°** leave-one-out. The calibration does transfer at this
  level.

**Caveats.**
- **The prior inherits the calibration's bias.** Au10 and Au17 reach only 23.0° and 24.2° against a
  truth of 27°, because their *kinematic* angles are low to begin with. A prior cannot repair a
  galaxy the calibration mis-describes, which is the unidentified-bar-property problem reappearing
  one level up. It is also why the φ_b \|error\| floors at 1.6° rather than at the ±1.88° the band
  would suggest for a perfect calibration.
- **S coverage falls, 18/19 → 14/19.** The S posterior tightens 14% without its median moving, so
  error bars that were comfortable become marginal. Watch it; n = 19 is too small to act on.
- Batch 2's six galaxies are not in these numbers; the script takes `--run`, so they drop straight
  in.

Figures `figures/paper_figures/test2_12p5pct/corner_kinematic_prior/` (19, blue = flat prior,
orange = kinematic prior, grey = truth). Tables
`results/test2_<run>/kinematic_prior_logLs_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024_sfratio.json`.

**Evidence that the offset tracks a bar property** (`plot_bar_angle_offset_vs_bar_property.py`,
`figures/paper_figures/bar_angle/07_offset_vs_bar_property.png`). Each galaxy's departure from the
Auriga calibration against three candidates, both suites:

| | Auriga (13) | N-body (12) |
|---|---|---|
| R_CR | r = **+0.87** (p = 0.0001), slope **+1.90** deg/kpc | r = +0.53 (p = 0.080), slope **+0.77** deg/kpc |
| Ω_b | r = −0.63 (p = 0.021) | r = −0.56 (p = 0.061) |
| A2_max | r = +0.25 (p = 0.41) | r = **−0.65** (p = 0.021) |

The R_CR correlation survives every leverage cut (without Au20 r = +0.67, without Au5 r = +0.99,
without both r = +0.93; Spearman +0.84 to +0.88 throughout). But **the two suites follow R_CR lines
differing by a factor 2.5 in slope**, which is exactly why fitting the correction on Auriga and
applying it to the N-body makes the blind transfer worse (1.80 → 2.40° rms). And **bar strength
correlates with opposite signs in the two suites** (+0.25 against −0.65) — the cleanest statement of
why the 2026-11-01 bar-strength correction was a mirage. R_CR is closer to the real variable than
A2 is, but it is not the variable: if it were, one relation would describe both suites.
## 2026-11-06 — Animations of the central idea: the ⟨v_R⟩ quadrupole stays put only in the correct potential

- Script: `scripts/make_animation_vR_quadrupole_correct_vs_wrong_potential.py --wrong pattern_speed|bar_strength`.
- Outputs (MP4 1860×990, 6 fps, 8.8 s; GIF; stills at 0, 0.5, 1 Gyr): `figures/animations/vR_quadrupole_correct_vs_wrong_{pattern_speed,bar_strength}.*`.
- **Set-up.**
  - The 50k perfect N-body mock, rotated by the true bar angle (27°), integrated for 1 Gyr (41 snapshots) with the
    current code. Trajectories: `~/mira_dr4_runs/animations/traj_{truth,pattern_speed,bar_strength}.npy`; 180–263 s
    each.
  - Left panel: the true potential (|Ω_b| 26.02, S 1, bar_frac 1).
  - Right panel: |Ω_b| = 33.0 (+27%), or bar_frac = 0.5. Everything else is true.
  - Same stars in both panels, so the first frame is identical.
  - Map: bar-frame ⟨v_R⟩, |z| < 1 kpc, folded (x, y) → (−x, −y), 0.25 kpc grid. Sums and counts are each smoothed
    with a Gaussian (σ = 0.5 kpc) before dividing. One snapshot per frame.
  - The box in each panel: the m = 2 term of ⟨v_R⟩ in 1 < R < 4 kpc (least squares over the stars), its amplitude
    relative to t = 0, and its turn since t = 0.
- **Numbers** (amplitude at 0.5 / 1 Gyr; turn):

  | potential | amplitude at 0.5 / 1 Gyr | turn at 0.5 / 1 Gyr |
  |---|---|---|
  | correct | 0.93 / 0.96 | +0.5° / +2.3° |
  | Ω_b + 27% | 0.66 / 0.59 | −6.1° / +5.4° |
  | half-strength bar | 0.61 / 0.50 | −1.7° / −1.9° |

  - With the wrong bar strength, the pattern stays on the bar axis (the potential's bar traps the orbits) but fades.
  - With the wrong pattern speed, it fades and wobbles.

### Remake with all 1.49 M stars, contours that read the strength, and the background removed

User asked for more stars, then for contours to guide the eye, then whether the large red/blue background is
physical, then (on the first contour version) "the current contour doesn't read the strength of the pattern well".

- **Outputs** (the ones to show): `figures/animations/vR_quadrupole_correct_vs_wrong_{pattern_speed,bar_strength}_N1493k.{mp4,gif}`,
  stills `..._N1493k_t{0000,0500,1000}Myr.png`. The 50k versions above are kept as the first version.
- **Stars.** Every N-body star particle with R < 8 kpc (1,493,610; the pool the 50k mock was drawn from), rotated
  to 27°, integrated in 15 random chunks of 100k (permutation seed 7) for all three potentials
  (`--stage integrate`; `~/mira_dr4_runs/animations/traj_pool_<case>_cNN.npy`, 1.47 GB per potential).
  Map: 0.1 kpc pixels, σ = 0.15 kpc smoothing.
- **The background.** Measured in the libraries, not guessed:
  - the ring-averaged ⟨v_R⟩ (m = 0) stays within ±1.6 km/s in the correct potential (50k run), so there is no net
    in- or outflow;
  - the large red/blue lobes at 6–8 kpc are an outer m = 2 pattern of 3–7 km/s that turns by 40–60° over 1 Gyr
    **even in the correct potential**. It is not stationary there; trial-potential mismatch near corotation is the
    likely cause, but I have not tested that.
  - Removed for the illustration by cropping at R < 6 kpc, the radial range the likelihood uses.
- **Contours that read the strength.** Solid red/blue contours at ±10 and ±20 km/s for the current frame, dashed
  grey contours at the same levels for t = 0 (±20 thicker). A weaker pattern shows as the solid contours shrinking
  inside the dashed ones: in the half-strength bar the ±20 contour has disappeared by 1 Gyr while its dashed t = 0
  version is still there. A strip below the maps plots A(t)/A(0) of the 1 < R < 4 kpc quadrupole for both
  potentials, drawn up to the current frame.
- **Numbers** (1,493,610 stars; |A(0)| = 17.35 km/s; curves saved to
  `~/mira_dr4_runs/animations/quadrupole_vs_time_pool.npz`):

  | potential | A/A0 at 0.5 / 1 Gyr | mean A/A0, 0.25–1 Gyr (range) | turn at 0.5 / 1 Gyr | largest turn |
  |---|---|---|---|---|
  | correct | 0.94 / 0.91 | 0.93 (0.87–0.99) | +0.1° / +1.4° | +3.2° (50 Myr) |
  | Ω_b + 27% | 0.68 / 0.64 | 0.73 (0.63–0.86) | −4.5° / +0.1° | −19.3° (100 Myr) |
  | half-strength bar | 0.68 / 0.73 | 0.67 (0.61–0.73) | +2.4° / +0.6° | +4.3° (50 Myr) |

  - The wrong pattern speed first overshoots (A/A0 = 1.08 at 50 Myr), then collapses to 0.46 at 175 Myr while the
    pattern swings from −19° (100 Myr) to +15° (225 Myr), then settles at ~0.7 back on the bar axis.
  - The half-strength bar fades monotonically to 0.61 by 275 Myr and stays on the axis (|turn| ≤ 4.3°).
  - In the correct potential the amplitude drifts down by 6–9%, so the library is not perfectly stationary even
    there. The trial family's spherical halo (known ~3% torque mismatch) is a candidate cause, not tested. The gap
    to either wrong potential is 0.2–0.3.
  - The 50k run gave 0.96 at 1 Gyr in the correct potential against 0.91 here. In the 50k run the quadrupole is
    fitted to 15,063 stars (1 < R < 4, |z| < 1) and has a formal error of 1.65 km/s on |A(0)| = 17.26 km/s (10%), so
    the difference is within its noise; the 1.49 M numbers supersede it.
## 2026-11-06 — Auriga complete: all 13 galaxies, Ω_b to 3.4%, and the baseline out to 65 km/s/kpc

Batch 2 (Au5, 12, 14, 20, 22, 28) finished on the second cluster and was re-scored into the adopted
configuration, so all 13 Auriga galaxies now have scheme B + sfratio + K = 10 posteriors. This
supersedes the seven-galaxy entry of 2026-11-05 on every number.

| galaxy | Ω_b truth | recovered | bias | φ_b | S | bar_frac | LOO |
|---|---|---|---|---|---|---|---|
| Au5 | 45.11 | 46.68 | +3.5% | 23.2 | 1.04 | 0.90 | 0.38 |
| Au9 | 36.77 | 36.31 | −1.3% | 19.6 | 1.08 | 0.73 | 0.66 |
| Au10 | 56.65 | 56.87 | +0.4% | 16.5 | 1.02 | 0.78 | 1.20 |
| Au12 | 40.06 | 42.95 | +7.2% | 21.6 | 1.14 | 0.82 | 0.46 |
| Au14 | 51.89 | 55.51 | +7.0% | 20.2 | 1.04 | 0.79 | 0.41 |
| Au17 | 50.95 | 49.09 | −3.7% | 18.2 | 1.25 | 0.59 | 0.67 |
| Au18 | 36.27 | 36.48 | +0.6% | 23.3 | 1.10 | 0.94 | 0.42 |
| Au20 | 16.76 | 15.58 | −7.0% | 25.9 | 1.07 | 0.95 | 0.37 |
| Au22 | 49.00 | 48.68 | −0.6% | 18.9 | 0.97 | 0.77 | 0.68 |
| Au24 | 32.78 | 34.11 | +4.0% | 20.8 | 1.15 | 0.72 | 0.50 |
| Au26 | 65.14 | 66.17 | +1.6% | 18.9 | 1.12 | 0.75 | 0.74 |
| Au27 | 39.16 | 41.05 | +4.8% | 21.0 | 1.06 | 0.79 | 0.41 |
| Au28 | 43.26 | 42.11 | −2.7% | 19.1 | 1.04 | 0.75 | 0.78 |

- **Ω_b: mean |bias| 3.4%, mean bias +1.1%, 8 high and 5 low** — against the N-body's 2.8% on the
  same axes. The 2.3% quoted from the first seven was small-sample luck; this is the number.
- **The Ω_b baseline runs 16.8–65.1 km/s/kpc**, against the N-body's 25–44. Nothing breaks at
  either end: Au20 at 16.8 is the worst at −7.0% and has the widest error bar, Au26 at 65.1 gives
  +1.6%.
- **Au20 recovers φ_b = 25.9°**, much the closest to the truth of 27° of any galaxy — it is the one
  whose kinematic phase barely drifts under distance smearing, so the model is not fighting a
  compressed angle. The overall φ_b mean is 20.5°, still −6.5° low.
- bar_frac mean 0.79, S mean 1.08 (truth 1 for both).

Figure `figures/paper_figures/test2_12p5pct/06_pattern_speed_recovery_12pt_plus_13_auriga.png`.

## 2026-11-06 — Bar strength as a profile: A2/A0(R) recovered from the posterior, and where the Milky Way sits

`bar_frac` is an amplitude on a difference of two potentials, so it has no monopole and therefore no
mass; there is no "bar mass" to read off it, and the bar strength it does set is entangled with S.
The way round it (user, 2026-11-06) is not to interpret the parameter at all but to **rebuild the
trial potential at each posterior draw and measure the thing directly**.

`plot_bar_strength_profile_recovery.py` does that: 300 draws per galaxy, A2/A0 of the midplane
density on a 0.3–8 kpc grid. The profile depends only on (S, bar_frac) — φ_b rotates the stars and
Ω_b is a pattern speed, neither changes it — and the truth is the family at (1, 1), which is
identically the galaxy's own potential. 300 draws pins the 16–84 band edges to ~7% of the posterior
width (quantile SE ≈ 1.3σ/√n) at 0.35 s a draw.

Over the 25 galaxies: **peak A2/A0 recovered to 8% mean |error| (+3% bias), and the truth lies
inside the 16–84 band over 81% of 1–6 kpc** — mildly conservative, which is the right direction.
The shapes track, including the secondary bump from spiral structure beyond the bar end in
t3.625, t6.25 and Au18. The weakest bars are overestimated (t5 +29%, t6.25 +34% against ≤10% for
the rest), and the Auriga galaxies are recovered better than the N-body ones.

**The φ_b prior does not help this observable**: coverage 81% → 80% and the band slightly wider,
0.123 → 0.136. Pinning φ_b moves bar_frac along the degeneracy without sharpening the physical
strength. Useful negative — the prior's value is in φ_b and bar_frac's bias, not here.

**The Milky Way is typical in strength but not in shape** (`plot_portail17_bar_strength.py`).
AGAMA's `Portail17.ini` is a full MW model (v_c(8 kpc) = 241 km/s, M(<20 kpc) = 1.7e11), so its
midplane density includes halo and disc exactly as the mocks do and A2/A0 is diluted the same way —
no rescaling needed. Its peak A2/A0 = **0.68 is the 48th percentile** of the 25 (median 0.686,
range 0.53–1.23). But it peaks at **0.7 kpc** where the simulations peak at 1–3, it is the
strongest of all inside 0.5 kpc, and beyond 5 kpc it falls below **every one** of the 25
(0.004 at 7.5 kpc against a median of 0.114).

The central difference is only partly a missing round component. Decomposing: Portail17's barred
CylSpline is 99% of the midplane density at R = 0.3 and its halo contributes A2/A0 = 0.000, so
nothing dilutes it; the N-body there is 70% bulge, 24% disc, 6% DM, and the bulge's own A2/A0 is
0.036. But removing every round component still leaves the N-body disc alone at A2/A0 = 0.058
against 0.47 — an eightfold difference. So the bars themselves differ: the Portail+17 quadrupole
switches on by ~0.3 kpc, the simulated ones by ~1 kpc. *Caveats: the M2M model is least constrained
at its centre, and the real nuclear stellar disc and cluster inside ~0.2 kpc are not in it and
would bring its A2/A0 down.* The sharp outer truncation is at least partly that it is a smooth
equilibrium model with no live spiral arms.

Figures `paper_figures/test2_12p5pct/07_bar_strength_profile_recovery.png`,
`figures/test2_portail17_bar_strength.png`. Tables `bar_strength_profile_recovery.npz`,
`portail17_bar_strength.csv`.

## 2026-11-07 — TEST 3: a per-star distance error, modelled as uniform. No bias.

Every mock before this gave every star exactly 12.5%, and the model assumes that. The real Mira
sample does not work that way: each star has its own distance error, roughly Gaussian about the
mean. This tests what that mismatch costs (user, 2026-11-06).

**Set-up.** `make_mock_selection.py --sigma-dm-scatter 0.0543` scatters each star by its own draw
σ_i ~ N(0.2714, 0.0543) mag = **12.5% ± 2.5%** fractional; verified in the files at 0.272 ± 0.054,
individual stars spanning ~1.6% to 24%. The per-star values go in the existing `DM_err` column,
which was always per-star in the format and merely filled with a constant. The file's `sigma_DM`
attribute still records the **nominal 0.2714**, and that is the single number
`selection.load_tables` hands the model — so the orbit library is smeared uniformly at 12.5% and
the ρ_obs/ρ_lib weighting is built on the same assumption. Nothing else differs from the fiducial
run of the same galaxy: same design, scheme B, sfratio, K = 10, 50 Myr.

13 galaxies on two clusters, spanning Ω_b 16.8–65.1: t3, t5.5, t7, Au18, Au26 (batch 1) and Au20,
Au24, Au12, Au5, Au17, Au10, t4.5, t2 (batch 2).

| galaxy | Ω_b truth | fiducial | per-star | shift |
|---|---|---|---|---|
| Au20 | 16.76 | −7.0% | −10.6% | −3.6% |
| t7 | 26.02 | −4.5% | −5.6% | −1.1% |
| t5.5 | 28.84 | −7.2% | −5.7% | +1.5% |
| t4.5 | 32.39 | +1.8% | −1.5% | −3.3% |
| Au24 | 32.78 | +4.0% | +3.8% | −0.2% |
| Au18 | 36.27 | +0.6% | +1.4% | +0.8% |
| t3 | 39.53 | −1.1% | +1.3% | +2.3% |
| Au12 | 40.06 | +7.2% | +5.7% | −1.5% |
| t2 | 44.25 | −4.8% | −2.2% | +2.7% |
| Au5 | 45.11 | +3.5% | +4.0% | +0.5% |
| Au17 | 50.95 | −3.7% | −3.9% | −0.2% |
| Au10 | 56.65 | +0.4% | +1.7% | +1.3% |
| Au26 | 65.14 | +1.6% | +0.9% | −0.7% |

- **Ω_b: mean |bias| 3.65% → 3.70%, mean shift −0.11%, 6 up and 7 down.** No coherent direction.
- **The other three move by 0.05–0.12σ**: φ_b 21.34 → 20.87 (−0.05σ), S 1.078 → 1.054 (−0.11σ),
  bar_frac 0.822 → 0.839 (+0.12σ). All far inside their own error bars.
- **Conclusion: assuming a uniform 12.5% when the data is 12.5% ± 2.5% per star costs nothing
  measurable.**

**Caveat, stated before the test was run and still standing.** The two mocks use different
distance-error draws, so the 1.86% rms per-galaxy scatter is what re-drawing alone would produce,
independent of whether the errors are uniform. A sub-2% effect is not separable from the draw with
one realisation per galaxy. What is firm is the absence of a coherent shift. Pinning the noise
down would need a repeat at a different `--seed-err`; on this evidence it is not worth the time.

Figure `paper_figures/scatter_test/01_pattern_speed_fiducial_vs_per_star.png`, corner plots in
`paper_figures/scatter_test/corner_sfratio/` and `.../corner_kinematic_prior/` (13 each).
Table `results/scatter_test_comparison.csv`. Scripts `run_scatter_test_cluster{,2}.sh`,
`postprocess_scatter_test.sh`, `plot_scatter_test_comparison.py`.

## 2026-11-07 — The kinematic φ_b prior was measured on 8 realisations, not 1. Corrected, everywhere.

The prior's measured angle was being read from the ring cache, which averages **8** distance-error
realisations of each galaxy. You only ever get one realisation of the real Galaxy, so that was
quietly optimistic — and for the Test 3 runs it was simply wrong, since the cache was built from
the *fiducial* mocks and would have described data that was never modelled.

`plot_corner_with_kinematic_prior.py --measure-from-mock` now measures the ⟨|v_R|/v_tot⟩ phase on
the run's own mock, one dataset, as for real data. The calibration it is inverted through is
unchanged: still the external Auriga band. All 38 corners (25 fiducial + 13 Test 3) were
regenerated this way so everything is measured identically.

| | φ_b \|error\| | bar_frac bias |
|---|---|---|
| fiducial (25) | 5.74 → **1.98°** | −0.150 → **+0.001** |
| per-star (13) | 6.13 → **3.37°** | −0.161 → **−0.002** |

- **Retraction:** the 1.60° quoted on 2026-11-05 becomes **1.98°**. The 0.38° difference was the
  8-realisation averaging flattering the prior.
- **The headline survives and is cleaner**: bar_frac's bias collapses to ~0.00 in both arms. The
  degeneracy-breaking works identically whether or not the distance errors are uniform.
- **The prior is less precise under per-star errors**, 3.37° against 1.98°: a single-realisation
  kinematic angle is noisier when the stars have heterogeneous distance quality. The pattern speed
  is unaffected either way.

## 2026-11-07 — Dynamical bar length (Petersen et al. 2021): machinery found, cuts still OPEN

The photometric length is not what a dynamicist means by the bar; Petersen, Weinberg & Katz (2021)
argue for the radial extent of the orbits actually trapped by it. That is computable from what this
project already fits — the trial potential's shape is set by (S, bar_frac) and the frame by Ω_b —
so a posterior sample gives a potential and a pattern speed and the length follows. **Not
finished**; recording what was established so the next attempt does not repeat it.

**Two AGAMA conventions, verified numerically and worth not rediscovering.** A circular orbit in an
axisymmetric potential must keep r fixed, and a star whose angular speed equals the pattern speed
must sit at a fixed azimuth in the rotating frame. Those two tests give:
- `agama.orbit(..., Omega=)` takes the initial conditions in the **INERTIAL** frame;
- it returns the trajectory in the **ROTATING** frame.
Passing rotating-frame velocities instead sends orbits plunging to the centre and reports no
trapped orbits at all — which is exactly what happened first.

**Use the saved library, not a synthetic launch grid** (user, 2026-11-07). `traj_NNN.npy` is
(50325, 41, 6) float32, 50 MB a design point, **already in the bar frame** and integrated with the
pipeline's own scheme (`ssl.integrate`, accuracy 1e-6). 257 design points a galaxy, each with its
emulator logL, so the posterior weighting is free and there are no launch conditions to tune. This
removes the invented initial conditions that caused the trouble.

**The two things that block it.**
1. *The cuts.* An azimuth-winding test (unwrap 2φ, trapped if it stays within 2π) is too crude: it
   first admitted near-radial plungers out past corotation (L_dyn/R_CR ≈ 1.5, physically
   impossible) and then rejected everything once tightened. The literature classifies by orbital
   **frequency** in the bar frame. `/data/hz420/OSARGs/x1_orbits_obs.py` has the machinery — FFT
   periodogram peak (`fourier_periodogram` + `find_peaks`) of x, y, z and R in the rotating frame,
   each also as the complex signal x + i·v to give a *signed* frequency — and
   `bar_dynamics/x1_orbits_obs_omega34.pkl` holds 33,394 orbits × 31 columns of output. **The x1
   selection cuts themselves are in none of the .py files and no notebook references the pickle.**
   Portail et al. (2015) classify bulge orbits by frequency ratios in the bar frame and are the
   right reference; the numerical tolerances still need to come from there or from the user.
2. *Time resolution.* The library is 1 Gyr at 41 snapshots. The OSARGs frequencies were measured
   over ~2 Gyr at 1000 samples and are quantised at 0.4995/Gyr = 1/T. Ours would be ~1/Gyr, twice
   as coarse, and for the fast bars the sampling is marginal: nbody (Ω_b = 26) gives 4.2 bar
   periods at 9.4 samples/period, **Au26 (Ω_b = 65) gives 10.6 periods at only 3.8 samples** —
   Nyquist sits on top of the bar frequency. Libration-vs-circulation would survive that; a
   frequency-ratio criterion would not, at the fast end. Re-integrating the library at finer
   cadence is cheap per point but is no longer free.

## 2026-11-07 — The x1 cut is Zhang et al. (2024)'s own, and the library CANNOT supply it: cadence, not baseline

Two things settled, one of them a correction to the entry above.

**The cut was never missing — it is in the paper, not the code.** Zhang et al. (2024, arXiv:2406.06678),
which is this group's own LPV paper and the source of the `/data/hz420/OSARGs` machinery, classifies an
orbit as bar-supporting by

    Omega_R / Omega_x = 2 +- 0.2    with    r_apo < 7 kpc

(~90% of those also satisfy Omega_x/Omega_y ~ 1; x1v1 "bananas" are Omega_z/Omega_x = 2 and brezels
5:3). The dynamical length is then the extent of the orbits that pass, R_x1 ~ 3.8 kpc for the MW,
against Rb ~ 4.0 kpc from the kinematic <|v_R|/v_tot> = 0.3 threshold in the same paper. The
numerical tolerance is the one thing that was never written down in `measure_Rfreq.py`,
`orbital_integration_MC.py` or `x1_orbits_obs.py` — those compute the four ratios
(`Omega_*_withv`, i.e. the signed complex-signal frequencies) and stop. *Unverified:* a page summary
also gave an 11 Gyr integration time for that paper; `x1_orbits_obs.py` on disk uses `time=2`
(1.96 Gyr) evaluated at 2000 points, dt ~ 1 Myr, and that is the number the test below needs.

**Correction: the blocker is the sampling CADENCE, not the time baseline.** The entry above blamed
frequency resolution (1 Gyr gives df = 1/Gyr, "twice as coarse" as OSARGs). That is the wrong
diagnosis and would have sent the next attempt off to integrate for longer, which does not help.
`diagnose_x1_frequency_sampling.py` integrates one set of 600 orbits once at 2 Gyr / 1 Myr in the
galaxy's own potential, then re-measures the frequencies on thinnings of that *identical*
trajectory, so only the sampling differs:

| sampling | f_Nyq | df | x1 recovered | median \|d(Omega_R/Omega_x)\| | Omega_R aliased |
|---|---|---|---|---|---|
| reference 2 Gyr / 1 Myr | 500/Gyr | 0.50 | — | — | 0% |
| **baseline only** 1 Gyr / 1 Myr | 500/Gyr | 1.00 | **139/167, 209/226, 125/140** | **0.06–0.09** | 0% |
| **cadence only** 2 Gyr / 25 Myr | 20/Gyr | 0.50 | **35/167, 67/226, 49/140** | **0.41–0.48** | 73–95% |
| library as saved 1 Gyr / 25 Myr | 20/Gyr | 1.00 | 25/167, 63/226, 38/140 | 0.80, 0.40, 0.94 | 73–95% |
| library as scored 1 Gyr / 50 Myr | 10/Gyr | 1.00 | 21/167, 30/226, 26/140 | 0.99–1.17 | 96–99% |

(three numbers per cell = nbody / Au20 / Au26.) **Halving the baseline costs almost nothing**
(83–93% of the x1 set survives, median ratio error 0.06–0.09, well inside the +-0.2 tolerance);
**coarsening the cadence destroys it** (21–41% survive, ratio error 2–2.5x the whole tolerance),
and it does so even with a *better* df than the reference.

**Why, with numbers.** The frequencies are far higher than the library samples. Over the x1 set:

| galaxy | Omega_b | Omega_x median | Omega_R median | Omega_R 99th | aliased at 25 Myr | at 50 Myr |
|---|---|---|---|---|---|---|
| nbody | 26.0 | 20.0/Gyr | 41.5/Gyr | 299 | 88% | 98% |
| Au20 | 16.8 | 14.2/Gyr | 28.5/Gyr | 70 | 73% | 96% |
| Au26 | 65.1 | 44.2/Gyr | 88.5/Gyr | 142 | 95% | 99% |

Omega_R is by construction ~2 Omega_x, so it is the radial frequency that aliases first, and the
library's Nyquist (20/Gyr at 25 Myr, 10/Gyr at 50 Myr) sits *below the median* Omega_R in every
galaxy. **The saved trajectories cannot be re-used for this, at any pattern speed — this is not a
fast-bar problem.** Five samples per radial period at the 99th percentile needs dt = 0.7 Myr
(nbody), 2.9 (Au20), 1.4 (Au26).

**What it would cost instead.** A fresh integration, but a cheap one: the length needs the stars in
a handful of posterior potentials, not the 257-point design. AGAMA's `trajsize` sets output
sampling only, so the force evaluations are unchanged; the cost is bytes and the frequency loop.
Measured here: 120–300 orbits/s for 2 Gyr at 1 Myr on 8 threads. 10k stars x ~30 potentials x 25
galaxies is of order an hour on 12 workers. Nothing needs to be stored if the frequencies are
computed streaming.

**Still open, and a user/paper call:** how the length is read off the trapped set. The maximum
R_apo is one orbit and is visibly noisy here (nbody 5.69 kpc at reference, 5.92/6.75 under the two
library thinnings); a high percentile would be steadier. Zhang et al. (2024) quote the extent of
the spatial distribution, which is not the same statistic.

Script `diagnose_x1_frequency_sampling.py`, table `results/x1_frequency_sampling.csv`.

## 2026-11-07 — Re-integration for the dynamical length: frequencies cost +12%, and the trajectory is bitwise unchanged

The library cannot supply the frequencies (entry above), so they get re-integrated. Two things were
measured first, because both decide the design.

**Dense output is nearly free, and provably harmless.** AGAMA's `trajsize` sets only how often the
interpolator is sampled; the force evaluations are unchanged. On 5000 orbits, 8 threads:

| | integrate | AGAMA output |
|---|---|---|
| 1 Gyr, trajsize 41 (the pipeline today) | 20.27 s | 0.005 GB |
| 1 Gyr, trajsize 1001 (dt = 1 Myr) | **20.70 s (+2%)** | 0.112 GB |
| 2 Gyr, trajsize 2001 | 40.70 s (+101%) | 0.224 GB |

plus 0.40 ms/orbit for five frequencies — 20 s against ~207 s of integration for a 50k point, so
**+2% integration, +10% FFT, ~+12% all in**, and nothing dense is stored. And sampling at 1001 then
thinning by 25 gives a trajectory **bitwise identical** to integrating at trajsize 41: on 800 Au26
orbits in a (0.8, 1.1) potential, `max |diff| = 0.000e+00`, `np.array_equal` True. So recording
frequencies cannot move a single fitted number. 1 Gyr is enough — the test above gives 83–93%
x1 recovery at +-0.06–0.09 — so the baseline does not change either.

**What is being run.** `integrate_orbit_frequencies.py`, two modes per galaxy:
- *truth*: the family at (bar_frac, S) = (1, 1) with the tabulated Omega_b, which is identically the
  galaxy's own potential, integrating **original snapshot particles — no distance error, no
  selection function** (user, 2026-11-07). This is the true dynamical length.
- *draws*: `N_DRAW = 30` potentials from the posterior **re-weighted by the kinematic phi_b prior**,
  each integrating the run's own mock stars **as observed**, which is the analogue of what Zhang et
  al. (2024) integrate for the real Miras.

Star pool is R < 8 kpc in both, so a truth-model difference is the potential and not which stars
were available. Five frequencies are stored (Omega_x, y, z, R from the complex signal
coordinate + i velocity, as Zhang et al. use for the ratios, plus Omega_phi from the unit vector
(x + iy)/R since phi wraps), with the bare-coordinate versions of x, y, z, R as well, and
r_apo / R_apo / x_max / y_max / z_max.

**It needs no trajectories.** The emulator reads `results/<run>/evals.csv`, the prior reads the ring
cache, the stars read `mock/`. The cluster never touches `runs/` — 83 GB that previous campaigns had
to ship. Output is ~0.5 MB a draw.

**First sanity check passes on physics, not just on plumbing.** Au26 truth, 3000 particles: the x1
set has median y_max/x_max = **0.52** (elongated along the bar, which is what makes an orbit
bar-supporting) against **0.96** for everything else, and 39.8% of snapshot particles classify as x1
against 18.9% of the distance-smeared, selection-weighted mock stars in a posterior potential.

**The length statistic is still a choice, and the max is now known to be unusable.** The maximum
R_apo of the x1 set lands at 6.95 kpc for Au26 — i.e. pinned by the `r_apo < 7` cut itself, not by
the bar. Percentiles of the same set: p99 4.35, p95 3.42, p90 2.90, median 1.51 kpc. Zhang et al.
quote the extent of the spatial distribution (R_x1 ~ 3.8 kpc for the MW); a high percentile is the
steady analogue. **To be decided before the comparison plot is made.**

**Why fresh posterior draws and not the design points** (user's question, 2026-11-07). Re-using
the 257 Sobol points weighted by their own posterior weight is valid importance sampling — the
design is uniform over the box, so w_i is just the posterior density — but the effective sample size
says it is too thin. Over the 25 galaxies, ESS of the 257 points under the posterior is **median
14.2 (range 7.1–84.7)**, and under the posterior *times the kinematic phi_b prior*, which is the one
we use, **median 7.2 (range 3.3–26.3)**: for t5.5 and Au10 a 16–84 band would rest on 3–5 potentials.
It is also not cheaper — the points carrying 99% of the weight number **median 67 (range 13–180)**,
against 30 fresh draws. So: fresh draws now.

The idea pays off in the other direction though. With `--freq-snap` on, a normal 257-point search
produces frequencies at **every design point for free**, and then L_dyn(theta) can be emulated over
the design exactly as logL is and evaluated at posterior draws with no integration at all. It should
be an easier function to emulate than logL: the trial potential's shape depends only on (S,
bar_frac), Omega_b only sets the frame, and phi_b only rotates which stars are launched where.

**Stored per star** (17 columns): the nine frequencies, `r_apo`, `R_apo`, `R_apo_mean` (mean over the
individual apocentre passages, steadier than the max for an unclosed orbit), `n_apo`, `x_max`,
`y_max`, `z_max`, `R_ini`. The 1 Myr trajectory is **never written** — it lives in a 2000-orbit chunk
(96 MB) and is discarded. Keeping it would be 240 MB a draw, 180 GB for the campaign, against ~500 MB
for everything actually saved. `n_apo` over the Au26 x1 set is median 92, minimum 11, so even the
worst-sampled trapped orbit covers 11 radial periods in the 1 Gyr — the baseline is ample.

**The pipeline can now record this itself**: `test2b_qmc_distance_error_run.py --freq-snap 1001`
integrates once densely, writes `freq_NNN.npz` beside the trajectory, and saves the usual 41-snapshot
trajectory unchanged. Off by default so nothing already run is affected.

**TRAP, hit for the SECOND time: `potential_family.omega_true` is not the pipeline's truth.** It
reads `results/<galaxy>_ground_truth.json`, which exists for all 13 Auriga and for `nbody` (t7) but
**not for the other 11 N-body snapshots** — their pattern speed is in
`nbody_pattern_speed_evolution.csv`. `integrate_orbit_frequencies.py` used it, so on the first
launch (2026-11-07 15:00) those 11 truth integrations raised `FileNotFoundError`, wrote nothing, and
pass 1 reported "14/25 done" and moved on. The 2026-11-05 entry records the identical mistake in a
preflight. **Use `test2b_qmc_distance_error_run.truth_omega(name)` — the function the pipeline
actually scores against — and in any preflight CALL it rather than checking that its file exists;
checking files is what let this pass silently both times.** Both are now fixed and the comment in
each names both dates. The draws were unaffected (they take Omega_b from the posterior chain), so
only ~17 min of idle worker time was lost; the 11 truths were refilled on the workstation while the
cluster carried on with pass 2.

Scripts `integrate_orbit_frequencies.py`, `run_bar_dynamics_cluster.sh`, `watch_bar_dynamics.sh`;
`plot_corner_with_kinematic_prior.weighted_posterior()` factored out so the draws and the corner
plots come from one chain (verified: the Au26 JSON is identical before and after the refactor).

## 2026-11-07 — Everything in one pass on t = 7, and two controls that say --freq-snap is free

`run_t7_freq_local.sh`: the ordinary 257-point search on the t = 7 mock Miras at 12.5%, with
`--freq-snap 1001` added so the five bar-frame frequencies come out of the same integration, and
`--cadence-step 2` so the stored trajectory stays 50 Myr (user, 2026-11-07: no new ingredient, just
the old code plus the frequency code). Search -> merge -> re-score (sfratio, K = 10) -> scheme B
emulator -> kinematic-prior corner, unattended. Measured 148 s integrate + 2 s score per point.

**Two controls, because the first comparison looked alarming and the alarm was mine.** Point 000 of
the new run disagreed with `test2_t7_sf_12p5pct` by up to 7.8% in chi2, which would have meant
either that `--freq-snap` perturbs the fit or that the code had regressed since November. Both were
tested at the same design point:

| control | against | max relative difference |
|---|---|---|
| cadence 2, `--freq-snap` **off** | the new run | **8.3e-15** (and `coef_lib_sf` 6.0e-12) |
| cadence 1, `--freq-snap` on | the original campaign | **2.9e-13** (`coef_lib_sf` 5.3e-09) |

So `--freq-snap` moves nothing, and today's code reproduces the November campaign. The 7.8% is the
**cadence**: 30 library snapshots then against 15 now. (Not bitwise in either case — AGAMA's adaptive
integrator is not reproducible to the last bit across runs — but 1e-13 is round-off.)

**THE TRAP THAT CAUSED IT, hit twice in ten minutes: `run_meta.json` lies about the cadence.** It
says `cadence_step: 2, snapshot_dt_myr: 50.0` for `test2_t7_sf_12p5pct`, but that run's saved
trajectory is **(50218, 41, 6)** — 41 snapshots, 25 Myr. The code thins *before* saving, so a
cadence-2 search would have written 21. The file is rewritten by later invocations (a `--merge` at a
different cadence) and does not describe the integration; this is already recorded for 2026-11-05 and
was ignored anyway. **Read `np.load(traj_000.npy).shape[1]`, never the metadata.** Reading it once
led to "the cadence explains it" being wrongly retracted, and reading it again led to a wrongly
claimed code regression.

Consequence for the comparison: the search-time scheme-A columns of the two runs are NOT comparable
(25 vs 50 Myr libraries), but the re-scored `sfratio` column is — 21 snapshots at the same times in
both — and that is the column the posterior uses.

## 2026-11-08 — Dynamical bar length on all 25, and the single-pass run validated

**The single-pass experiment works.** `test2_t7_sf_12p5pct_freq` ran the ordinary 257-point search
on the t = 7 mock Miras at 12.5% with `--freq-snap 1001` and `--cadence-step 2`, producing in ONE
integration the 50 Myr trajectory, the chi2 for the fit, and the five bar-frame frequencies for all
50,218 stars. Against the original campaign on the same mock:

| | truth | original (searched at 25 Myr) | single-pass (50 Myr + frequencies) |
|---|---|---|---|
| \|Omega_b\| | 26.017 | 24.833 +0.892/-0.830 | **24.777** +0.890/-0.818 |
| phi_b | 27.0 | 23.210 +6.72/-5.68 | **23.009** +6.76/-5.50 |
| S | 1.0 | 1.087 +0.270/-0.191 | **1.097** +0.251/-0.191 |
| bar_frac | 1.0 | 0.784 +0.530/-0.244 | **0.763** +0.530/-0.227 |

Omega_b bias -4.55% -> -4.76%, a shift of **0.21%**, about an eighth of the posterior half-width and
consistent with the known 50-vs-25 Myr cadence cost. **So every future run can carry the frequencies
for +2% integration and ~10% FFT, and the dynamical length comes free at all 257 design points - no
separate campaign.**

**Dynamical length, all 25 galaxies** (`bar_dynamical_length.csv`, figure
`paper_figures/test2_12p5pct/08_bar_dynamical_length_recovery.png`). Zhang et al. (2024) cut,
p95 of R_apo over the trapped set:

**mean bias +9.5%, mean \|bias\| 9.5%, rms 10.4%, and 25 of 25 POSITIVE.** Truth spans 2.80-5.58 kpc
(Au5 shortest, Au20 longest), recovered 3.11-6.21. Auriga (+5.4 to +19.3%) behaves like the N-body
epochs (+3.1 to +16.6%), so this is not one simulation's correlated snapshots.

Against the other recovered quantities it is much the worst, and uniquely one-sided:

| quantity | mean \|bias\| | sign |
|---|---|---|
| Omega_b | 3.1% | balanced (-0.20% mean) |
| peak A2/A0 | 6.2% | balanced (-3.2% mean) |
| **L_dyn (p95)** | **9.5%** | **one-sided, 25/25 high** |

**Most of it is the OBSERVATION, not the fitted potential.** Design point 000 of the single-pass run
sits exactly at truth parameters, so it gives the truth potential applied to the *observed* stars for
free. Same potential, two star samples:

| | n_x1 | f_x1 | p95 | p90 |
|---|---|---|---|---|
| snapshot particles, no error/selection | 18364 | 36.7% | 5.05 | 4.41 |
| mock Miras, 12.5% error + selection | 13623 | 27.1% | **5.41** | **5.03** |

**+7.0% in p95 with the potential held exactly at truth**, which is the bulk of the +9.5%. Distance
smearing plus the Mira selection drop roughly half the trapped orbits (truth f_x1 23-48%, model
12-40%) and the survivors are biased outward. *Consequence: comparing a model length against a
snapshot-particle truth measures method and observation together. The fair comparison is against
truth-potential-on-observed-stars; that needs one short integration per galaxy (~20 min for all 25),
not a re-run.* NOT YET DONE.

**max_R_apo is dead as a statistic**: 21 of 25 truths sit within 0.2 kpc of the r_apo < 7 kpc cut, so
it measures the cut. p95 spans a real 2.80-5.58 kpc range and is what is plotted; `--stat` switches
to any of seven candidates without re-running.

**TRAP: never edit a shell script while it is running.** `run_t7_freq_local.sh` was edited at 16:52
(a comment fix) while executing. `sh` reads a script incrementally by byte offset, so when the shell
returned after the 8 h search it resumed at a stale position and died with `unexpected EOF`. The
search itself had completed and merged; only the re-score handover was lost, ~1 h idle. `bash -n`
after the edit passed, because the file on disk was valid - it cannot see that a running shell's
offset has been invalidated. **Copy the script, edit the copy, launch that.** Recovered with
`finish_t7_freq.sh`.

## 2026-11-08 — Why the dynamical length is biased: it is the SELECTION FUNCTION, not the smearing

The +9.5% one-sided bias (entry above) needed a cause. User's test, 2026-11-08: make a mock with
distance smearing but no selection function and see whether it is biased the same way. The mocks for
the full 2x2 already existed, including a selection-only one at sigma_DM = 0, so all four cells were
run. **Every cell integrates the same t = 7 truth potential** (bar_frac = 1, S = 1,
Omega_b = 26.017, phi_b = 27) — only the observation changes.

| star sample | n_x1 | f_x1 | p95 | bias | p90 | bias |
|---|---|---|---|---|---|---|
| snapshot particles (reference) | 18364 | 36.7% | 5.05 | — | 4.41 | — |
| no error, **no selection** | 18077 | 36.2% | 4.98 | −1.4% | 4.35 | −1.2% |
| no error, **selection** | 15933 | 31.9% | 5.41 | **+7.0%** | 5.03 | **+14.2%** |
| 12.5% error, **no selection** | 15866 | 32.6% | 5.07 | **+0.5%** | 4.49 | **+1.8%** |
| 12.5% error, **selection** | 13604 | 27.2% | 5.41 | +7.0% | 5.03 | +14.1% |

Relative to the error-free unselected mock:

| | p95 | p90 | p99.5 |
|---|---|---|---|
| selection alone | **+8.5%** | **+15.7%** | +2.3% |
| smearing alone | +1.8% | +3.1% | +0.6% |
| both | +8.5% | +15.5% | — |

**The smearing is almost innocent; the selection does essentially all of it**, and the two together
give what selection alone gives (interaction −1.9%). This **corrects the 2026-11-08 attribution
above**, which said "distance smearing plus the Mira selection … drop roughly half the trapped
orbits" and implied the smearing was a major part. Both reduce the trapped count about equally
(f_x1 36% → 32% either way) — but only the selection moves the *length*. Losing orbits is not the
mechanism; losing **which** orbits is.

*Hypothesis, not claim:* the DR3-Mira selection is distance- and sky-dependent and under-weights the
inner Galaxy, where the small tightly-closed x1 orbits live, so the surviving set is biased outward.
It hitting p90 harder than p95 (+15.7% vs +8.5%) fits — a deficit of short orbits moves the middle
of the distribution more than its tail. Untested: weight the trapped set by 1/S(l, b, d), reusing
the rho_obs/rho_lib machinery already in the likelihood, and see whether the bias closes.

**p99.5 instead of p95** (user, 2026-11-08: the literature's usual choice). It removes most of the
selection systematic — **+2.3% against +8.5%** — exactly as a tail-only statistic should if the
selection suppresses inner orbits. But the 25-galaxy recovery gets much WORSE:
**mean +13.6%, mean |bias| 15.9%, rms 25.2%**, against p95's +9.5 / 9.5 / 10.4. Outliers are
extreme (au5 **+82.8%**, t2.375 +57.3%, au10 +47.2%, au26 **−22.7%**). Two reasons:

1. *Small numbers.* At n_x1 ≈ 1400 the 99.5th percentile is the top ~6 orbits. Bootstrap sd on one
   draw 2.3%, and the draw-to-draw half-width rises 4.3% → 6.4%.
2. *It collides with the `r_apo < 7 kpc` cut.* The model's p99.5 exceeds 6.5 kpc in **4 of 25**
   galaxies (0 of 25 at p95), so `max_R_apo`'s failure mode creeps back — the statistic starts
   measuring the cut. It does so **asymmetrically**, because the model's trapped sets are smaller
   and more extended than the truth's, which is what produces the +40–80% outliers: their truth
   p99.5 sits at 3.4–4.6 kpc while the model's piles up at 6.0–6.8.

*Reasoning, not established:* p99.5 works in the literature because those analyses are not fighting
a strong selection function and are not imposing a 7 kpc apocentre cut on bars 3–5 kpc long. Here
the cut is only ~1.3x the longest true length, so the tail has no headroom.

**Two ways forward, neither needing new integrations:** raise the `r_apo` cut so p99.5 has room (it
is a parameter of the classification, not physics), or keep p95 and correct the selection with a
1/S(l, b, d) weight. The second attacks the +8.5% directly. UNDECIDED.

Scripts: `integrate_orbit_frequencies.py --truth --mock-file NAME --tag TAG` integrates any mock's
observed stars in the true potential, which is what makes this decomposition cheap.
`bar_dynamical_length.py --stat` now offers p99.5 as well. Tables `truth_nbody_{noerr,err}_{nosel,sel}.npz`.

## 2026-11-11 — Real data in hand: the Zhang et al. (2024) LA-LPV (OSARG) sample

Downloaded for a first real-data application before DR4 (user request).

- **Source.** Zenodo record 13285574 (CC-BY-4.0), the published sample of Zhang et al. (2024, MNRAS 534,
  1175; arXiv:2406.06678). One file, `gaia_dr3_lpv_withdist.fits`, 89.6 MB, MD5
  b53b8af943d2f476c252227525d4e2b6 (matches Zenodo). Saved to `data/osarg_zhang2024/` (git-ignored, like all of `data/`).
- **Contents.** 107,845 rows, 195 columns: Gaia DR3 source + LPV + 2MASS columns, and the paper's PL distance
  (`DM`, `M_JKs_sigma`, `luminosity_dist` in kpc). It is the sample *before* the paper's last two cuts.
- **The paper's final sample reproduces exactly.** `M_JKs_sigma < 0.4` leaves 45,819 stars (paper: 45,819); with a
  Gaia DR3 RV, 33,704 (paper: 33,704).
- **That sample, measured here.**
  - Distance error from `M_JKs_sigma`: median 9.6% (σ_DM 0.208), mean 10.2%, 16–84% range 7.9–12.6%. This is inside
    the range Tests 2 and 3 cover (10% and 12.5%, per-star scatter ±2.5%).
  - RV error: median 0.83 km/s.
  - Positions in the astropy-default Galactocentric frame (Sun at x = −8.122 kpc, as in the mocks):
    20,161 stars at R < 6 kpc (14,694 at |z| < 1, 4,671 at 1–2, 594 at 2–3); 26,630 at R < 8 kpc.
  - For comparison, the local 10% selection mock (`mock/nbody_mock_selection_sigmaDM0.163_N50k.hdf5`) has 41,348
    stars at R < 6 kpc, so OSARGs give 0.49x the stars inside the likelihood's radial range.
- Same solar parameters as the mocks (`common.py`: R0 8.122 kpc, v_sun = (12.9, 245.6, 7.78) km/s); the paper uses these too.

## 2026-11-11 — First real-data run: OSARGs in the Hunter+24 family. The pipeline works; the likelihood is too flat to measure Ω_b

User request: a preliminary result for a public talk. The adopted pipeline (2026-11-05 entry) on the OSARG data, with
the median OSARG distance error as the representative one, in a new Sobol box.

**Set-up.**
- **Data.** `make_osarg_data.py` → `mock/osarg_zhang2024_observed_R8.hdf5`: the paper's 33,704-star sample
  (`M_JKs_sigma < 0.4` + RV), observed R < 8 kpc, **26,630 stars**. Representative error = median `M_JKs_sigma` of
  the 33,704 = **σ_DM 0.2084 mag (9.60%)**. Galactocentric conversion checked against astropy (max |Δv| 1.4e-3 km/s).
- **Trial potentials.** `build_mw_potential.py` → `mock/mw_potential/`, galaxy `mw`: Hunter+24 (Sormani+22 bar, an
  analytic fit to Portail+17; spherical Einasto halo). Fixed: the Multipole (halo, SgrA*, NSC, NSD). Rescaled: the
  bar + disc + gas CylSpline, as bar_frac·[Φ(x/S) − Φ_axi(x/S)]. Bar along x in the file, so no rotation; re-expanded
  with triaxial symmetry. Checks: at bar_frac = S = 1 against the source model, relative force error median 1e-6,
  max 8e-4; m = 2 density phase 0.00°; v_c(R0) 228.9 km/s. Corner caveat: bar_frac 1.5, S 0.5 gives A2/A0 = 1.13 at
  2 kpc (negative density at some azimuths).
- **Orbits checked.** 300 orbits of point 0 against a 1e-8 integration in the unexpanded composite: position
  difference median 1.3e-4 kpc at 100 Myr, 5.6e-3 kpc at 1 Gyr.
- **Design.** `make_sobol_design.py`: 256 scrambled Sobol points (seed 2041), |Ω_b| 25–45, φ_b 20–30°, S and
  bar_frac 0.5–1.5 log-uniform (the emulator's prior). `results/osarg_zhang2024_mw_hunter24/design.csv`.
- **Pipeline.** `run_osarg_mw_local.sh`: search at 50 Myr (`--cadence-step 2`) → `sfratio` re-score, K = 10 →
  scheme B emulator. Code changes, none affecting the mock runs: `--design` (a run's own table, no Ω scaling, no
  truth); tempering N_data = the most common value when there is no truth row (here 697 at every point); emulator
  box from `run_meta.json`, no truth lines.
- **Cost.** 9.9 s integration per point (26.6k stars, 7 threads), 6 s per re-scored point; 28 min end to end on the
  M5 Pro. Trajectories 13.4 MB per point, 3.4 GB in `~/mira_dr4_runs/osarg_zhang2024_mw_hunter24/`.

**Result (column `logLs_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024_sfratio`).**

| | posterior p50 (p16–p84) | emulator max | best evaluated point |
|---|---|---|---|
| \|Ω_b\| [km/s/kpc] | 31.5 (27.1–37.9) | 31.7 | 32.1 |
| φ_b [deg] | 23.5 (20.9–27.6) | 20.0 (box edge) | 20.5 |
| S | 0.98 (0.79–1.22) | 0.91 | 0.95 |
| bar_frac | 1.10 (0.78–1.36) | 1.43 | 1.49 (box edge) |

**This is not a measurement of Ω_b.** Read off the 256 evaluated points, not the emulator:
- The whole box spans only **8.0** in logLs, and 163 of the 256 points lie within 4.5 of the best. The 12.5% mocks
  span 20–255, with the flattest (Au5, Au20, Au12) at 20–28.
- Best evaluated logLs per eighth of the Ω box, 25 → 45: −0.3, −1.3, 0.0, −0.4, −1.5, −1.1, −1.6, −3.1. Only Ω_b ≳
  42.5 is disfavoured, and the low side does not fall at all: the posterior's lower bound is the box edge. In the
  mocks the same profile falls on both sides of the truth, e.g. Au18 −9.4 … 0.0 … −11.4, Au24 −6.9 … −6.5.
- φ_b piles against the lower edge, 20°; bar_frac against the upper edge, 1.5. S is the best-constrained parameter
  (logL −4 at S = 0.5, −2.7 at 1.5 along the slices).
- Emulator: LOO rms 0.79 over the top 32 points, which span only 2 in logLs. The GP's Ω length scale is 0.076 of
  the box (1.5 km/s/kpc), so the two Ω peaks in the corner (27 and 31.5) are not to be trusted.
- Goodness of fit: best χ²/N 1.58, median 2.01, worst 2.44 (N_data 697). The mock runs score 1.4–2.5 at their truth,
  so χ² alone shows no sign of a family that cannot fit the Milky Way.
- Zhang et al. (2024) find 34.1 ± 2.4 from the continuity equation on these stars; this run neither confirms nor
  contradicts it.

**Why so flat: not established.** Measured differences from the mocks: 0.49× the stars inside R < 6 kpc; a different
potential family (Hunter+24 instead of the galaxy's own); real data instead of a steady-state mock. Which of them
flattens the surface has not been tested.

Figures: `figures/osarg_zhang2024_mw_hunter24_emulator_{corner,slices,loo}_logLs_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024_sfratio.png`.
Results: `results/osarg_zhang2024_mw_hunter24/{design.csv,design_box.json,run_meta.json,evals.csv,evals_sfratio.csv,emulator_results_*.json}`.

### A coarser Fourier grid for the OSARGs: same information, no real gain (user's suggestion)

User: drop the |z| 2–3 layer and broaden the rings, to raise the constraining power. Re-scored from the saved
trajectories (`rescore_empirical_selection.py --ring-width 0.5 --z-max 2`, new `fs.set_grid`; variant
`sfratio_r0.5_z2`, default columns untouched), 0.5 kpc rings to 6 kpc, layers 0–1 and 1–2.

- **Stars per block, OSARG data at φ_b = 27°** (counts that motivated it):

  | grid | \|z\| 0–1 median (min) | \|z\| 1–2 median, blocks < 500 | \|z\| 2–3 median, blocks < 50 |
  |---|---|---|---|
  | 0.3 kpc rings | 742 (161) | 224, 20/20 | 30, 18/20 |
  | 0.5 kpc rings | 1,236 (498) | 378, 10/12 | — dropped |

  The |z| 2–3 layer was already almost entirely below the 50-star block minimum (2 blocks used). The 10% t7 mock has
  1,598 / 314 / 26 at 0.3 kpc.
- **Result** (scheme B, sfratio, K = 10):

  | | 0.3 kpc, 3 layers | 0.5 kpc, 2 layers |
  |---|---|---|
  | N_data | 697 | 408 |
  | χ² span over the design | 601 | 567 |
  | logLs span (tempered) | 8.04 | 9.93 |
  | points within 4.5 of best | 163 / 256 | 127 / 256 |
  | best χ²/N (median) | 1.58 (2.01) | 1.76 (2.39) |
  | Ω profile, best ΔlogLs per eighth, 25 → 45 | −0.3 −1.3 0.0 −0.4 −1.5 −1.1 −1.6 −3.1 | 0.0 −0.8 −0.1 −0.3 −1.6 −2.0 −2.2 −3.5 |
  | \|Ω_b\| posterior | 31.5 (27.1–37.9) | 30.4 (26.8–35.3) |
  | φ_b | 23.5 (20.9–27.6) | 23.1 (20.8–27.0) |
  | S | 0.98 (0.79–1.22) | 0.99 (0.82–1.21) |
  | bar_frac | 1.10 (0.78–1.36) | 1.10 (0.79–1.36) |
  | emulator LOO rms (top 32) | 0.79 | 0.71 |

- **What changed and what did not.**
  - The discriminating power is the same: the χ² span fell 6% (601 → 567).
  - The logLs span rose by 1.24×. That is the tempering, not information: √(697/408) = 1.31, times the 6% smaller χ²
    span.
  - The ranking of the 256 models is unchanged (Spearman 0.957 between the grids).
  - The Ω profile still does not fall on the low side (0.0 at 25–27.5), so the lower bound is still the box edge.
    The upper side tightened, 37.9 → 35.3.
  - Best χ²/N rose (1.58 → 1.76). Larger blocks have smaller errors, so whatever the models miss counts for more; why
    is not established.
- **Conclusion.** The grid is not what limits the OSARG constraint.

Figures: `figures/osarg_zhang2024_mw_hunter24_emulator_{corner,slices,loo}_logLs_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024_sfratio_r0.5_z2.png`.

### Ω_b box extended down to 15: the low side closes. Ω_b ≈ 30 ± 6 km/s/kpc (preliminary)

User: extend the lower bound of the pattern speed. `make_sobol_design.py --append`: 128 new Sobol points (seed 2042,
idx 256–383) in |Ω_b| 15–25 with the other ranges unchanged. That is the same point density as the first 256 over
25–45, so the combined 384-point design covers 15–45 evenly. The first 256 rows were checked unchanged (max |Δ| 0.0).
Searched and re-scored on both grids. Of the 384 points, one (Ω 22.1) loses a block (N_data 680 instead of 697).

**Best evaluated ΔlogLs per 2.5 km/s/kpc bin of |Ω_b|** (profile over the other three parameters):

| \|Ω_b\| | 15 | 17.5 | 20 | 22.5 | 25 | 27.5 | 30 | 32.5 | 35 | 37.5 | 40 | 42.5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.3 kpc grid (adopted) | −4.2 | −2.9 | −2.0 | −1.1 | −0.3 | −1.3 | 0.0 | −0.4 | −1.5 | −1.1 | −1.6 | −3.1 |
| 0.5 kpc rings, \|z\| < 2 | −4.7 | −3.3 | −1.7 | −1.3 | 0.0 | −0.8 | −0.1 | −0.3 | −1.6 | −2.0 | −2.2 | −3.5 |

**Posterior** (emulator, 384 points, tempered):

| | 0.3 kpc grid (adopted) | 0.5 kpc rings, \|z\| < 2 |
|---|---|---|
| \|Ω_b\| [km/s/kpc] | **29.8 (23.9–36.7)** | 29.2 (24.4–34.7) |
| φ_b [deg] | 23.4 (20.9–27.4) | 23.1 (20.8–26.9) |
| S | 0.98 (0.75–1.21) | 0.98 (0.78–1.19) |
| bar_frac | 1.03 (0.70–1.33) | 1.04 (0.70–1.34) |
| emulator max | Ω 31.2, φ 20.0, S 0.92, f 1.50 | Ω 31.6, φ 20.0, S 0.98, f 1.37 |
| LOO rms (top 32) | 0.64 | 0.58 |
| best χ²/N | 1.58 | 1.76 |

- With the low side sampled, the Ω_b posterior is bounded on both sides inside the box. The profile falls by 4.2 at
  15–17.5 and by 3.1 at 42.5–45. It is shallow: within 2 of the best from 20 to 42.5.
- Low Ω_b goes with a weaker bar: the Ω–bar_frac correlation over the 50 best points is +0.57, also visible in the
  corner. The 1D slices through the best point fall to −30 at Ω = 15 because they hold bar_frac at 1.5; the profile
  frees it.
- φ_b still piles at the lower edge (20°) and bar_frac at the upper one (1.5), both shallowly (≤ 1.1 in the profile
  across the range). S peaks at 0.92–0.98.
- With the box extended the GP is smoother: Ω length scale 0.69 of the box (was 0.076), LOO 0.64.
- Against Zhang et al. (2024), 34.1 ± 2.4 (continuity equation, same stars): consistent, with an error about 2.5×
  larger.
- **Status: preliminary.** One potential family (Hunter+24); the grid is the validated one, but no mock has been
  run with this star count, this footprint or a potential family other than the galaxy's own. The φ_b and bar_frac
  edges are not closed.

Figures (the 384-point versions overwrite the 256-point ones of the same name; the 256-point numbers are in the two
sections above): `figures/osarg_zhang2024_mw_hunter24_emulator_{corner,slices,loo}_logLs_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024_sfratio{,_r0.5_z2}.png`.

### A φ_b = 25 ± 2° prior, as in the simulation tests: only φ_b moves

User: put the bar-angle prior on, 25 ± 2°, and see what changes. `plot_corner_with_kinematic_prior.py` gained
`--prior MEAN SIGMA` (and truth-free plotting). The prior is applied by importance-weighting the emulator chain, as for
the mocks; it is exact here because 25 ± 2° lies inside the 20–30° box. Effective samples: 8,474 of 12,800 (adopted
grid) and 8,416 (0.5 kpc grid).

| | flat prior | φ_b = 25 ± 2° |
|---|---|---|
| \|Ω_b\| (adopted grid) | 29.76 (+6.98 −5.91) | 29.64 (+6.97 −5.85) |
| φ_b | 23.37 (+4.01 −2.49) | 24.46 (+2.09 −1.95) |
| S | 0.98 (+0.23 −0.23) | 0.97 (+0.23 −0.23) |
| bar_frac | 1.03 (+0.29 −0.34) | 1.03 (+0.29 −0.34) |
| \|Ω_b\| (0.5 kpc rings, \|z\| < 2) | 29.16 (+5.50 −4.77) | 29.08 (+5.65 −4.77) |

- **Why nothing else moves.** In the OSARG posterior, φ_b is uncorrelated with the other three parameters. The
  correlation coefficients of the flat-prior chain are: φ_b–Ω −0.03, φ_b–S −0.11, φ_b–bar_frac −0.06.
- In the simulations the prior worked through the φ_b–bar_frac degeneracy (2026-11-05 entry). It moved bar_frac,
  and by design hardly moved Ω_b or S. The OSARGs show no such degeneracy, so there is nothing for it to break.
- **What limits Ω_b here.** The correlations that matter are Ω–bar_frac +0.40 and Ω–S +0.35. A prior on the bar
  strength or length would narrow Ω_b; a prior on the angle does not.

Figures: `figures/osarg_zhang2024_mw_hunter24_corner_phib_prior_25pm2deg_logLs_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024_sfratio{,_r0.5_z2}.png`.
Tables: `results/osarg_zhang2024_mw_hunter24/phib_prior_25pm2deg_*.json`.


## 2026-11-20 — Which Miras will have a Gaia RV? In DR3 it was template temperature, not magnitude

User question: to what G_RVS can DR4 give Mira RVs. Measured on `data/gaia_dr3_lpv_mira.csv` (G_RVS measured, else
G_RP − 0.64; see `plot_presentation_mira_grvs_distribution.py`):

- **DR3 RV completeness of Miras is low at every magnitude.** 3,284 of 55,074 have an RV. By G_RVS: 9–10 21%, 10–11
  14%, 11–12 7%, 12–13 5%, 13–14 2%, 14–15 0.2%. The coolest `rv_template_teff` among them is exactly 3100 K, the
  DR3 floor (Katz et al. 2023 removed combined RVs of stars with rv_template_teff < 3100 K).
- **It is a period cut.** At fixed brightness (G_RVS < 12), the DR3 RV fraction falls with period: 100–200 d 49.5%,
  200–250 d 9.2%, 250–300 d 2.6%, 300–400 d 1.9%, 400–500 d 0.6%, > 500 d 0 of 283. The median template Teff of the
  survivors falls from 3600 K to the 3100 K floor. Period tracks age for Miras, so a DR3-like RV selection would be
  an age selection.
- **DR4 (2 Dec 2026, 66 months; ESA content page, list dated 14 Sep 2026).** It will have `all_source_rvs`
  (312 M rows) and transit-level `rvs_epoch_parameters_single` (6.9 G rows). It will also have `rvs_epoch_spectrum`
  (6.9 G transit-level spectra) and `rvs_mean_spectrum` (250 M). The page gives no G_RVS limit and no statement on
  cool-star templates. DR3 papers aim for the RVS limit G_RVS ≈ 16 in DR4.
- **The FPR LPV RV time series** (Trabucchi et al. 2023; 9,614 LPVs, all G_RVS < 12) used O-rich templates of
  3100–7500 K and note the template mismatch for cooler LPVs; no relaxation of the floor is stated.
- **Implication, untested.** Magnitude will not limit DR4: an estimated 98% of these Miras are brighter than G_RVS = 15.
  The template floor may, and it would select short-period (older) Miras. Every mock so far gives every star an RV.
- **The floor is a publication cut, not a missing template.** The RVS synthetic library (GDR3 doc 6.2.3) is MARCS
  2500–8000 K, 100 K steps below 3900 K; the radial velocity uses the closest of its 6,772 spectra. Only the
  28-model restricted library used to estimate parameters stops at 3100 K. Katz et al. (2023) removed the ~243,000
  stars with templates below 3100 K, saying validation was good down to 3100 K; no reason is given for the cut.
  Of the 963 Miras with a faint-pipeline RV (G_RVS 12–14), 105 carry the default 5500 K template.


## 2026-11-21 — Fewer RVs: the t = 7 mock thinned to Gaia-RV sub-samples. Neither sample size nor coverage explains OSARG

User: DR4 may give RVs for fewer Miras than assumed. Drop stars from the existing mock and library instead of
re-integrating, then ask what limits the OSARG constraint: spatial coverage, or sample size.

**Method: no new integrations.** Orbits are test particles, so dropping a star = dropping its row from the mock and
from every `traj_NNN.npy`. Row order was checked: `runs/test2_t7_sf_12p5pct/traj_000.npy` (on the USB copy of the
cluster runs, 257 files, 50,218 × 41 × 6) matches the mock's stars to 3e-5.
- `rescore_empirical_selection.py --keep MASK --keep-tag TAG` re-scores the sub-sample (data fit and bootstrap,
  library, sfratio, K = 10). Results go to `results/test2_t7_sf_12p5pct_<TAG>/`.
- Masks: `make_rv_selection_masks.py`. A mock star is kept with the probability measured on the real catalogues among
  its 32 nearest real stars in observed (x, y, z): the fraction of DR3 Miras with G < 14/15/16 or G_RVS < 14; the
  OSARG/Mira density ratio scaled to the OSARG count at R < 8 (`osarg_cover`); or a constant giving the same count
  (`random_osargN`). Kept fractions match the real ones: G < 14 29% (real 30%), G < 15 56% (57%), G < 16 78% (78%),
  G_RVS < 14 85% (85%). G_RVS < 15 and < 16 keep 98% and ~100% of the real Miras, so they were not run.
  Period/age is not modelled (user: only equilibrium matters, not self-gravity).
- Run: `run_rv_scenarios_t7.sh`, 6 × 257 points, about 5 min each.
- **Control.** The all-stars mask reproduces the run's plain `sfratio` χ² exactly at 3 design points (1883.9047,
  1880.4807, 2045.4117), not its `sfratioK10` column (1841.1, 1864.1, 1961.3). So the plain column is what today's
  pipeline (K = 10, 50 Myr) gives. This settles the 2026-11-05 trap ("matches neither") for t = 7. The presentation
  figures were switched back to the plain column.

**Result** (scheme B, sfratio, K = 10, 50 Myr; truth 25.20):

| sample | stars | at R < 6 | R < 6, \|z\| 1–2 | x > 0 | \|Ω_b\| (16–84%) | width | bias | logLs span | LOO |
|---|---|---|---|---|---|---|---|---|---|
| full mock | 50,218 | 41,274 | 5,497 | 21,108 | 24.83 (24.00–25.73) | 6.9% | −1.5% | 99 | 1.06 |
| G_RVS < 14 | 42,579 | 35,215 | 5,373 | 16,103 | 24.68 (23.81–25.64) | 7.4% | −2.1% | 94 | 0.88 |
| G < 16 | 39,157 | 32,344 | 5,294 | 13,989 | 24.52 (23.63–25.45) | 7.4% | −2.7% | 86 | 0.94 |
| G < 15 | 28,034 | 22,957 | 4,628 | 7,790 | 24.57 (23.61–25.59) | 8.1% | −2.5% | 78 | 0.89 |
| G < 14 | 14,569 | 11,241 | 2,945 | 2,173 | 24.57 (23.41–25.85) | 9.9% | −2.5% | 60 | 0.56 |
| OSARG coverage, OSARG N | 26,544 | 20,820 | 4,415 | 7,660 | 24.49 (23.48–25.63) | 8.8% | −2.8% | 70 | 0.57 |
| random, OSARG N | 26,686 | 21,911 | 2,863 | 11,213 | 24.87 (23.73–26.12) | 9.6% | −1.3% | 55 | 0.99 |
| *OSARG, real (Hunter+24, 384 pts)* | 26,630 | 20,161 | | | 29.8 (23.9–36.7) | 43% | — | | 0.64 |

- **Losing stars costs little.** The width grows roughly as 1/√N (random at OSARG N: 9.6% against 9.5% from the
  scaling). Even G < 14, with 29% of the stars and the far side almost gone (2,173 at x > 0 against 21,108), only
  goes from 6.9% to 9.9%. Every sub-sample stays within its 16–84% of the truth. Biases are −1.3 to −2.8% against
  −1.5% for the full mock; the sub-samples share stars, so these are not independent.
- **G_RVS < 14 is close to free:** 7.4% against 6.9%.
- **Neither sample size nor spatial coverage explains OSARG.** The mock with OSARG's coverage and star count
  constrains Ω_b to 8.8%; the real OSARG run gives 43%, about 5× wider.
- **Untested candidates** for the gap, in no order: the potential family (the mocks are fitted with their own
  family, OSARG with Hunter+24); the real Galaxy not being in equilibrium in any trial potential; and data
  systematics (PL-distance scale, contamination). OSARG's distance error (9.6%) is smaller than the mock's (12.5%),
  so that is not it. Best χ²/N: OSARG 1.58 against 1.73 for the OSARG-coverage mock, so the fit is not worse per
  point; the real-data surface is flatter, not poorer.
- **Next, the cleanest test of the first candidate:** fit a mock with the Hunter+24 family instead of its own. This
  needs new integrations.

Figures: `figures/test2_t7_mock_thinned_to_gaia_rv_scenarios_face_on.png`,
`figures/test2_t7_pattern_speed_constraint_vs_gaia_rv_subsample.png`, and
`figures/test2_t7_sf_12p5pct_<TAG>_emulator_{corner,slices,loo}_*.png`. Tables:
`results/rv_selection_masks/{*__summary.csv, test2_t7_sf_12p5pct__constraints.csv}`; masks `results/rv_selection_masks/*.npy`.


## 2026-11-21 — The t = 7 mock in the Hunter+24 family: a wrong family biases and worsens the fit, it does not flatten it

User's hypothesis: the OSARG constraint is weak because no trial potential puts the data in equilibrium. Test: the
t = 7 mock (12.5%, Mira-like selection; truth 25.20) integrated in the Milky Way family (`mw`, Hunter+24) on EXACTLY
the OSARG 384-point design (|Ω_b| 15–45, φ_b 20–30, S and bar_frac 0.5–1.5). Same pipeline (sfratio, K = 10,
50 Myr, scheme B); only the data differ from the OSARG run.
`run_t7_in_mw_hunter24_family.sh`, run `test2_t7_sf_12p5pct_mwH24_osargdesign`. Trajectories (9.7 GB) are on the
USB drive. 17 s per point (2 workers × 7 threads); 1 h 23 min end to end.

**How big the mismatch is** (the family rescales only the bar; the axisymmetric part is Hunter+24's own):
- v_c of t = 7 / Hunter+24 at R = 1, 2, 3, 4, 5, 6, 8 kpc: 275/180, 263/196, 243/207, 229/218, 220/225, 218/228,
  222/229 km/s. Hunter+24 is 25–35% short inside 2 kpc.
- Bar A2/A0 peak: 0.55 for t = 7 against 0.42 for Hunter+24.
- This is far larger than the Milky Way–Hunter+24 mismatch should be, since Hunter+24 is fitted to the Milky Way.

**Result** (best evaluated logLs per 1.25 km/s/kpc bin; `plot_family_mismatch_test.py`):

| case | best χ²/N (median) | logLs span | \|Ω_b\| posterior | profile within 2 of best |
|---|---|---|---|---|
| t = 7 mock, own family (focused design) | 2.66 (4.03) | 99 | 24.83 (24.00–25.73) | ≈ 23–27 |
| t = 7 mock, Hunter+24 family | 5.12 (7.27) | 34 | 19.56 (17.92–21.21), −22% | ≈ 17–22.5 (−3.1 at the 15 edge) |
| OSARG data, Hunter+24 family | 1.58 (2.01) | 46 | 29.8 (23.9–36.7) | ≈ 20–42.5 |

- **The wrong family biases Ω_b and worsens the fit.** Ω_b is 22% low, best χ²/N doubles (2.66 → 5.12), and the
  profile goes ragged at high Ω_b. φ_b 22.3 (20.6–25.0), S 1.13 (1.02–1.27), bar_frac 1.12 (0.85–1.38). The
  surface is still bounded: it falls 14–21 within 5–10 km/s/kpc above the best.
- **That is not OSARG's signature.** OSARG's best fit is the BEST of the three (χ²/N 1.58), with a profile flat to
  within ~3 over 17–45. A family that cannot put the data in equilibrium shows up as a poor fit, as for t = 7. So
  "no trial potential is close to equilibrium" does not explain OSARG.
- **Caveat.** This was a near-worst-case mismatch (inner v_c 25–35% off). A milder mismatch that keeps χ²/N low
  while flattening the surface has not been ruled out.
- **What is left:** the OSARG data carry less discriminating information per star than the mock, at the same N and
  coverage (2026-11-21 entry above). Untested, cheap, no integration needed: compare per-block signal-to-noise of
  the bar Fourier terms (⟨v_R⟩ m = 2, ⟨v_φ⟩ m = 2, …) and the bootstrap errors between the OSARG data and the
  OSARG-coverage mock.

Figure: `figures/test2_t7_family_mismatch_omega_profile_vs_osarg.png`; emulator figures
`figures/test2_t7_sf_12p5pct_mwH24_osargdesign_emulator_*.png`.


## 2026-11-21 — OSARGs re-scored as if their distances were 12.5% off: the constraint does not change

User: perhaps the OSARG distance errors are underestimated; what does the Milky Way posterior look like at 12.5%?
No new integration: only the library smearing depends on σ_DM (K = 10 draws, and the sfratio selection estimated
from the smeared library). The 384 OSARG points were re-scored with σ_DM = 0.2714 (12.5%) instead of 0.2084
(9.6%), using the new `rescore_empirical_selection.py --sigma-dm` (variant `sfratio_sdm0.2714`); 6 min.

| assumed distance error | best χ²/N (median) | \|Ω_b\| | φ_b | S | bar_frac | LOO |
|---|---|---|---|---|---|---|
| 9.6% (σ_DM 0.208, measured) | 1.575 (2.010) | 29.76 (23.85–36.74) | 23.4 (20.9–27.4) | 0.98 (0.75–1.21) | 1.03 (0.70–1.33) | 0.64 |
| 12.5% (σ_DM 0.271) | 1.477 (1.846) | 30.65 (24.84–38.31) | 24.0 (21.1–27.9) | 0.95 (0.72–1.19) | 0.98 (0.66–1.30) | 0.56 |

- **The Ω_b constraint is unchanged:** 44% width against 43%. The profile is still flat: best ΔlogLs per 2.5 km/s/kpc
  bin from 15 to 45 is −4.6 −2.7 −1.8 −1.3 0.0 −1.2 −0.3 −0.8 −1.1 −1.1 −1.2 −2.5. The ranking of the 384 models
  barely moves (Spearman 0.938).
- **But the data fit better with more smearing.** χ² is lower at 362 of 384 points (median Δχ² 108). At the best
  points χ² goes 1097.7 → 1029.8, Δχ² = 68, a tempered ΔlogL of 0.91. The data look more smeared than a 9.6%
  library. Larger true distance errors are one explanation; contamination or extra velocity noise would act alike.
  Not established which.
- So an underestimated distance error does not explain the weak constraint either. Ruled out so far: sample size,
  spatial coverage, (near-worst-case) potential-family mismatch, distance error.
- Cheap next checks, no integration: (1) a σ_DM scan on the best ~30 points to find the distance error the data
  prefer; (2) per-block signal-to-noise of the bar Fourier terms, OSARG data against the OSARG-coverage mock.


## 2026-11-21 — Do the OSARG model moments not change with the potential? (the "Hunter+24 is degenerate in Ω_b" conclusion below is WITHDRAWN)

**Withdrawn (user, same day).** The degeneracy argument rested on D minimised over S, bar_frac and φ_b together.
That is not evidence that Ω_b trades off against them. The posterior correlations are mild (Ω_b–S +0.35,
Ω_b–bar_frac +0.40), and the emulator slice at the best (φ_b, S, bar_frac) is still broad on the high side
(within ~1.5–2 of the best from Ω_b ≈ 30 to 42). The design-wide spread in the first table mixes all four
parameters, so it does not show that the moments react to Ω_b. Superseded by the fixed-bar Ω_b scan (next entry).

User: the flat OSARG likelihood suggests the kinematic moments barely change with the potential; true? Why would
they change for the mock but not for the real data? `diagnose_library_sensitivity.py` uses the saved library
coefficients of every design point, rotated to the data frame, and separates the two ingredients of χ².
(1) The library-vs-library distance D_i = χ²(library_i vs best library | data covariance), with no data values:
the best the data could ever do. (2) The spread of the predicted moments against the data errors.

**The predicted moments change at least as much for OSARG.** For the ⟨v_R⟩ m = 2 amplitude, rings 1 < R < 4 kpc,
|z| < 1, medians over rings:

| case | 16–84% spread across the design | data bootstrap error | ratio | data amplitude | typical predicted amplitude |
|---|---|---|---|---|---|
| OSARG data, Hunter+24 | 11.5 km/s | 5.0 | **2.25** | 21.1 | 14.2 |
| t = 7 mock, Hunter+24 (OSARG design) | 7.8 | 4.4 | 1.76 | 24.2 | 8.2 |
| t = 7 mock, own family | 9.0 | 4.4 | 2.06 | 24.2 | 19.2 |
| t = 7 mock, own family, OSARG coverage + N | 9.8 | 6.1 | 1.66 | 22.5 | 19.6 |

- So the statement is false for the predictions, and OSARG's errors are not larger (5.0 vs 6.1 km/s for the matched
  mock).
- **The data quadrupole is fitted as well as the mock's.** It exceeds every model in the design in 1 of 10 rings
  (mock: 1), and the best model by > 2σ in 2 of 10 (mock: 3). Phases agree similarly. The data are not beyond the
  models' reach.

**What differs: the Hunter+24 family can mimic one Ω_b with another.**
- The smallest D per Ω_b bin (other parameters free), tempered, away from the best:
  - OSARG in Hunter+24: only ~4–8 over 15–45.
  - t = 7 in its own family: 10–35 (e.g. 21–39 at Ω 18–19, 15–20 at 35–38).
  - t = 7 in Hunter+24: a similar ~5–6 floor on the low side (−5.6 … −4.3 over 15–21), deeper (9–14) above.
- So in the Hunter+24 family, a change in Ω_b can largely be undone by S, bar_frac and φ_b. That caps the
  attainable constraint, whatever the data. The own family is more distinguishable despite its WIDER nuisance
  ranges (φ_b 15–39, S 0.6–1.65, bar_frac 0.45–2 against 20–30, 0.5–1.5, 0.5–1.5), so this belongs to the family,
  not the box.
- The t = 7 mock in Hunter+24 shows the same thing in its data profile: within 3.1 of the best over 15–22
  (2026-11-21 entry above).
- **Correction to the previous entry.** "Mismatch ruled out" holds only in the narrow sense: a wrong family makes the
  fit worse and biases Ω_b rather than flattening it. The Hunter+24 family's OWN Ω_b–(S, bar_frac) degeneracy is a
  separate effect, and a large part of OSARG's flatness.
- **Still unexplained.** The real OSARG profile (0.3–3 below the best across the box) is flatter than even that
  best-case limit (4–8): the data realise roughly a third of what the family allows. Not established why.
- **Cheap next step.** Hunter+24's bar is a fit to the Milky Way's bar density, so S ≈ 1 and bar_frac ≈ 1 are
  physically motivated. Priors on them (importance weighting the existing chain, like the φ_b prior) would show how
  much of the Ω_b width is the degeneracy.

Figure: `figures/test2_library_sensitivity_osarg_vs_mock.png`; table `results/library_sensitivity_osarg_vs_mock.csv`.


## 2026-11-21 — Ω_b scanned at a fixed bar: OSARG's predicted kinematics barely react to a FASTER bar, and the data react less

User: even at fixed bar strength and length the OSARG Ω_b error is large, so the kinematics do not react to the
models (and my degeneracy argument above was unsupported; withdrawn). Direct test, no emulator:
`scan_omega_at_fixed_bar.py`. (φ_b, S, bar_frac) are held at each search's best point; only |Ω_b| is varied. At
every value the stars are integrated and scored exactly as the pipeline does. `library_fit_empirical`, factored out
of the re-score, reproduces the 12.5% OSARG re-score to 0.0.
Recorded: χ² against the data, and the change of the PREDICTION, D = χ²(library(Ω) vs library(Ω_ref) | data
covariance), both tempered.

**Library noise floor.** Repeating the same Ω gives D = 0.00 exactly. But ±0.25 km/s/kpc gives D = 2.3–2.5 (OSARG),
2.7–3.1 (t = 7 in Hunter+24), 2.5–2.9 (t = 7 own); ±1 gives 3.2, 3.6–5.1, 3.7–4.4. A genuine change would scale
like ΔΩ². So D ≈ 2.5–3 is the library's own noise: a tiny Ω change scrambles the orbital phases at the 15 snapshots.
Changes below ~3 tempered (Δχ² ≈ 200 for N ≈ 700) cannot be read as model differences.

**Scan** (tempered ΔlogL; `figures/test2_omega_scan_at_fixed_bar_osarg_vs_mock.png`):

| case (bar fixed at) | Ω grid | data vs best | model change D |
|---|---|---|---|
| OSARG, Hunter+24 (φ 20.5, S 0.95, f 1.50) | 15 … 45 by 2.5 | −27.8 −18.0 −10.7 −6.0 −2.2 −2.4 0.0 −1.0 −0.5 −2.0 −1.4 −2.7 −2.6 | −28.9 −19.6 −13.0 −9.1 −6.2 −4.5 −3.9 **0** −4.0 −5.1 −6.0 −7.1 −8.1 |
| t = 7, Hunter+24 (φ 21.9, S 1.16, f 1.29) | 15 … 45 | −24.6 −5.3 −2.6 0.0 −7.3 −12.3 −19.6 −14.0 −10.6 −11.6 −14.5 −14.8 −21.0 | −22.7 −9.4 −5.8 **0** −5.5 −6.7 −9.9 −10.0 −8.9 −9.7 −11.9 −12.9 −15.9 |
| t = 7, own family (φ 26.2, S 0.90, f 1.33) | 15 … 40 | −64.6 −51.0 −23.6 −5.0 0.0 −3.3 −8.0 −12.1 −12.7 −17.7 −22.3 | −45.0 −35.4 −17.2 −6.9 **0** −5.7 −9.2 −13.4 −14.5 −18.5 −24.0 |

- **Low side (slower bar):** OSARG's predictions change strongly (D 29 at Ω = 15) and the data follow (−27.8). The
  lower bound is real.
- **High side (faster bar):** OSARG's predictions change little. D only climbs from the ~3 noise floor to 8 at
  +12.5 km/s/kpc, against 24 at +15 for t = 7 in its own family. The data register even less (0.5–2.7). The
  user's statement holds there, and this is what leaves the upper side of the OSARG posterior open.
- **Which moment carries Ω_b: ⟨v_φ⟩, not the ⟨v_R⟩ quadrupole.** Tempered contributions for a +10 km/s/kpc step,
  R < 3 | R ≥ 3 kpc (field-by-field covariance, an apportioning approximation):

  | moment | OSARG/H24 model | OSARG data | t = 7 own model | t = 7 own data | t = 7 H24 model | t = 7 H24 data |
  |---|---|---|---|---|---|---|
  | ⟨v_R⟩ m = 2, 4 | 0.25 \| 0.57 | 0.12 \| 0.21 | 0.13 \| 0.43 | 0.12 \| 0.24 | 0.20 \| 0.69 | 0.47 \| 0.55 |
  | ⟨v_φ⟩ m = 0, 2, 4 | 0.79 \| 2.12 | 0.82 \| −0.30 | 2.38 \| 5.84 | 5.22 \| 5.19 | 1.11 \| 1.73 | 0.36 \| 7.44 |
  | σ_R² m = 2, 4 | 0.49 \| 0.79 | −0.08 \| 0.58 | 1.08 \| 2.03 | 0.22 \| −0.11 | 0.43 \| 2.95 | 1.46 \| 0.33 |
  | σ_φ² m = 2, 4 | 0.30 \| 0.78 | 0.14 \| 0.48 | 0.69 \| 1.35 | 0.55 \| 0.46 | 0.43 \| 1.83 | 1.02 \| 0.80 |

  In the mock, the predicted mean rotation ⟨v_φ⟩ changes by 8.2 and the data notice 10.4. For OSARG in Hunter+24,
  ⟨v_φ⟩ changes by 2.9 and the data notice 0.5. The ⟨v_R⟩ quadrupole contributes ≤ 0.7 in every case.
- **The t = 7 stars in Hunter+24 also show a weak ⟨v_φ⟩ response (2.8),** about 3× below the same stars in their
  own family. So the weak response to a faster bar comes with the Hunter+24 potential, not only with the OSARG data.
  The bar parameters and starting Ω differ between those two Hunter+24 scans, so this comparison is indicative.
  What differs between the datasets is the data's own reaction: t = 7's data move with the models, OSARG's barely.
- **Not established:** why ⟨v_φ⟩ responds weakly in Hunter+24. One possibility, consistent with A2/A0 but untested:
  Hunter+24's bar is weak beyond 4 kpc (A2/A0 0.13 at 5 kpc against 0.33 for t = 7), exactly where ⟨v_φ⟩ at
  R ≥ 3 kpc carries the information. Cheap test: the same scan with a longer bar (S = 1.5).

Tables: `results/omega_scan_fixed_bar_{osarg_h24,t7_h24,t7_own}.npz`.


## 2026-11-21 — Hunter+24's bar is Sormani+22's; a longer bar makes the OSARG kinematics react; Δχ² scatter (Wang+2026) measured

**The bar model.** AGAMA's `example_mw_potential_hunter24.py` imports `makeBarDensity` from `example_mw_bar_potential.py`
(the Sormani+22 three-component analytic fit to Portail+17) and calls it unchanged. Hunter+24 replaces only the rest:
SgrA*, NSC, NSD (instead of a central mass concentration), thin and thick stellar discs with a 2.7 kpc hole plus HI
and H₂ discs (instead of one disc with a 4.7 kpc hole), and a spherical Einasto halo (instead of a flattened one,
q = 0.8). Measured on the two exported potentials (`Portail17.ini` from the Sormani+22 script,
`MWPotentialHunter24_full.ini`):
- v_c at R = 1, 2, 3, 4, 5, 6, 8 kpc: Sormani+22 191, 194, 197, 208, 219, 228, 239; Hunter+24 180, 196, 207, 218,
  225, 228, 229 km/s.
- Bar force Q_T: 0.24/0.21, 0.28/0.27, 0.31/0.28, 0.18/0.17, 0.09/0.09, 0.04/0.04, 0.01/0.01.
- The density A2/A0 differs inside 3 kpc only through the different axisymmetric density.
- Our trial family rescales only the non-axisymmetric part, which comes from the bar alone, so it is essentially the
  same in both. The weak bar beyond 4 kpc (Q_T 0.09 at 5 kpc) belongs to the Portail+17 bar, not to Hunter+24
  (corrects the wording of the fixed-bar entry).

**A longer bar: the same OSARG scan at S = 1.5** (φ_b 20.46, bar_frac 1.495; `scan_omega_at_fixed_bar.py --S 1.5`;
figure `test2_omega_scan_at_fixed_bar_osarg_vs_mock_osarg_S1.5.png`):
- Data ΔlogL, Ω = 15 … 45 by 2.5: −77.9 −47.7 −31.0 −20.2 −12.0 −7.7 −3.5 −1.3 0.0 −0.4 −2.5 −5.9 −9.6.
- Model change D: −73.7 −42.7 −27.0 −17.6 −11.9 −7.9 −4.5 0 −4.0 −5.6 −7.8 −12.1 −16.6.
- The response to a faster bar doubles: D = 16.6 at +12.5 km/s/kpc against 8.1 at S = 0.95. The data now bound
  Ω_b from above (−9.6 at 45 against −2.6), mostly through ⟨v_φ⟩ at R ≥ 3 kpc (model change 4.56 against 2.12;
  data 1.27 against −0.30).
- But the longer bar fits worse: best χ²/N 1.80 against 1.55 at S = 0.95.
- So the short Portail+17 bar limits how much a faster bar changes the predicted kinematics, and the data prefer
  that short bar.

**The statistic (user: use the scatter of model differences, as Wang, Thomas, Lipka et al. 2026, arXiv:2603.26894,
§ "Statistical criterion"; Thomas & Lipka 2022, MNRAS 514).** Wang et al.: 200 mocks from the best model + noise.
The AIC of one model scatters by ~42 ≈ √(2N), but the difference between two models on the same noise realisation by
only ~11. They take ΔAIC ≈ 11 as 1σ and keep ΔAIC ≤ 22.
`delta_chi2_bootstrap.py` does this on our saved libraries (no integration): every design point's prediction is
whitened with the data covariance (reproducing evals.csv: exactly for t = 7; within 36 for OSARG, where one block
invalid at some point is dropped), with 500 mocks = best prediction + noise.
- **σ(Δχ²) = 2Δ is confirmed:** measured / (2Δ) = 0.99 (OSARG) and 1.01 (t = 7) for the 20 nearest points, where
  2Δ = 35 and 39. That 2Δ ≈ √(2N) = 37 is a coincidence of the design spacing (as found on 2026-11-01).
- **On this design the bootstrap threshold collapses to Δχ² = 0.** Neighbouring design points differ by Δ² ≈
  300–380, so in every mock the generating model is the grid minimum, and the confidence region is the single best
  point. This holds for both runs, with or without library noise. The statistical error is far below the design
  spacing (Fisher σ(Ω_b) ≈ 0.9%, 2026-11-01); resolving it needs the emulator at T = 1 or a dense local design.
- **Alone, it would report a biased mock as certain.** For t = 7 the single-point region (Ω 25.61) excludes the truth
  25.20: the −1.5% systematic is far larger than the statistical error. A systematic term calibrated on the 25-galaxy
  suite is needed alongside (2026-11-01 recommendation).
- **Wang's null model fails for OSARG and holds for the mock.** If the data were the best model + noise, a point at
  separation Δ would sit at Δχ² = Δ² ± 2Δ above the best. Observed Δχ² / Δ², and the median z:
  - t = 7: 1.01 within ±5 km/s/kpc of the best (z = 0.2), 1.14 for faster bars and 1.20 for slower.
  - OSARG: 0.61 within ±5 (z = −4.1), 0.53 faster (−5.9), 0.65 slower (−3.7).
  Library noise inflates Δ² by about the floor (~180–230) for both datasets, which biases this ratio low; the mock
  still gives ~1.0. So the OSARG data lie systematically closer to the other models than "best model + noise"
  allows: the measured form of "the data do not react".


## 2026-11-21 — Decision: the √(2N) tempering is not a likelihood and is not carried forward (user)

The user defined logL = −χ²/(2√(2N_data)) on 2026-10-27 only to smooth the posterior surface while the method was
being set up. It was never meant as the statistical model, and it is statistically flawed:
- √(2N) is the scatter of the absolute χ², while a posterior width depends on the scatter of χ² differences between
  models on the same data (2Δ, confirmed to 1% by `delta_chi2_bootstrap.py`).
- It gave 100% coverage for nominal 68% intervals (2026-11-01).
- It absorbed the method's systematic bias into the error bar.

Every `logLs_*` column and every "tempered" number in this file is on that scale and stays as a historical record.
No replacement "temperature" is to be introduced. The direction under discussion:
- the actual likelihood −χ²/2;
- an error model that includes the library's own Monte Carlo noise (Δχ² ≈ 180–230 between libraries at essentially
  the same potential);
- Δχ² thresholds from a parametric bootstrap (Wang, Thomas, Lipka et al. 2026);
- the systematic error measured separately on the 25-galaxy mock suite.

It needs a design or emulator fine enough to resolve a posterior narrower than the current design spacing. Not yet
decided or implemented.


## 2026-11-21 — How much tempering is justified? About T ≈ 11, a third of √(2N), from coverage over the 25 galaxies

User: some tempering is needed, because χ² treats its terms as independent Gaussians when they are not; but it should
be far smaller than √(2N).
- **Where the dependence is.** For the DATA the χ² is right: stars are independent between blocks, and within a block
  the joint covariance is used. The over-counting is on the MODEL side: library Monte Carlo noise correlated across
  blocks and missing from the covariance (Δχ² ≈ 180–230 between libraries at essentially the same potential); smooth
  systematic misfit (best χ²/N 1.6–2.7); and the sparse-block bootstrap miscalibration (χ²/N 1.25–1.49 at |z| 1–2).
  The standard treatment is the composite-likelihood magnitude adjustment (T = score variance / curvature, the
  sandwich estimate).
- **Measured.** Coverage of the |Ω_b| 16–84% interval over the 25 galaxies. The existing posteriors were made at
  T0 = √(2N) = 36.9; posterior width is scaled as √(T/T0) with the medians held fixed (an approximation), and the side
  of the interval the truth lies on is used:

  | T | 1 | 2 | 4 | 6 | 8 | 12 | 16 | 24 | 36.9 | 60 |
  |---|---|---|---|---|---|---|---|---|---|---|
  | all 25 | 0.16 | 0.28 | 0.36 | 0.44 | 0.48 | **0.68** | 0.72 | 0.92 | 0.96 | 1.00 |
  | N-body (12) | 0.08 | 0.25 | 0.25 | 0.42 | 0.50 | 0.67 | 0.75 | 0.92 | 0.92 | 1.00 |
  | Auriga (13) | 0.23 | 0.31 | 0.46 | 0.46 | 0.46 | 0.69 | 0.69 | 0.92 | 1.00 | 1.00 |

  68% coverage at T ≈ 11.3 (N-body 11.7, Auriga 11.0). Median |z| at √(2N) is 0.48.
- **Independent check.** The 2026-11-01 single-galaxy test (data noise including library noise, t = 7) gave 87% at
  T = 16 and 100% at 36.4, with the 68% point between T ≈ 8 and 16 (grid-limited). It is consistent.
- **What T ≈ 11 means.** Ω_b widths shrink by √(11.3 / 36.9) = 0.55. Calibrated this way, T already includes the
  method's systematic scatter across galaxies, so a separate systematic term on top would double count.
- **Caveats.** With 25 galaxies, a coverage fraction carries ±9% binomial uncertainty, so T for 68% is roughly 8–16.
  The √T scaling is an approximation; re-emulating at T = 11.3 would check it. Only Ω_b is calibrated; φ_b
  (Auriga −7°) and bar_frac need their own check. The mocks use their own potential family; OSARG uses Hunter+24.


## 2026-11-22 — One model covariance from the best fit (user's design): OSARG's χ² excess is mostly model noise

User: a covariance computed per model would differ between models, and χ² would then partly reward the noisier
models. Instead, compute ONE model uncertainty at the best-fit model, by re-drawing the stars' distances from their
errors and re-integrating, and use it for every model, so the comparison stays homogeneous. (The coverage-on-mocks
calibration of T in the previous entry is not adopted: the user wants T from statistics, not from the mock suite.)

`model_uncertainty_best_fit.py --case osarg_h24 --n-real 100`: OSARG best point (Ω 32.06, φ_b 20.46, S 0.949,
bar_frac 1.495).
- In each realisation every star's distance is re-drawn with its own σ_DM (median 0.2075), it is integrated in the
  best-fit potential, and the library is scored exactly as the pipeline does, against the OBSERVED data (fixed); the
  K = 10 seed changes per realisation.
- A second covariance adds multinomial star weights to the same integrations.
- Block-diagonal C_model, 17 × 17 scheme B terms per block; 30 min.
- `library_fit_empirical` gained `star_w`/`seed` (reproduces the saved scores to 1e-11).
- `rescore_with_model_covariance.py` re-scores all 384 points with C_data + C_model, no integration
  (`results/osarg_zhang2024_mw_hunter24/evals_modelcov.csv`).

**Size of the model noise.** Median over blocks of √(C_model / C_data) on the diagonal:

| moment | distance re-draws | + star bootstrap |
|---|---|---|
| ⟨v_R⟩ m = 2, 4 | 0.29 | 0.42 |
| ⟨v_φ⟩ m = 0, 2, 4 | 0.30 | 0.43 |
| σ_R² m = 2, 4 | 0.38 | 0.52 |
| σ_φ² m = 2, 4 | 0.33 | 0.46 |

That is 8–14% of the data variance (18–27% with the star bootstrap).

**Goodness of fit at the best point** (N = 680; the Hartlap factor is ambiguous for a sum of two estimated
covariances: 0.94 for the 300 bootstraps, 0.82 for the 100 realisations):

| covariance | χ²/N, Hartlap 0.94 | χ²/N, Hartlap 0.82 |
|---|---|---|
| C_data | 1.570 | 1.37 |
| C_data + C_model | 1.29 | 1.119 |
| C_data + C_model (star bootstrap) | 1.13 | 0.986 |

So most of the χ² excess is the model's own noise. Little is left for a goodness-of-fit scaling: χ²/N ≈ 1.0–1.3.

**But model noise also scatters χ² between models.** Over the 100 realisations of the SAME best-fit potential, with
C_data + C_model, χ² has a std of 22–26 (distance re-draws) and 30–35 (+ star bootstrap). The difference between two
models therefore scatters by σ ≈ 31–36 and 42–49 from model noise alone, independent of how different the models are.
The data-noise part between neighbouring design points is 2Δ ≈ 35, comparable.

**Raw Δχ² profile in Ω_b** (C_data + C_model, Hartlap 0.82, smallest per 2.5 km/s/kpc bin, 15 → 45):
247 160 87 62 14 72 0 25 86 76 93 182.
- Within about ±5 km/s/kpc of the best (14–86), the differences are 0.4–2.7 times the model-noise σ(Δχ²).
- Only the ends (Ω ≲ 20, Ω ≳ 42.5) stand clear of it.

At T ≈ 1 the shape of the posterior near the best would be set largely by library noise, not by the data. The jitter
needs handling: quieter libraries (more orbits, snapshots, draws), or the measured σ entered as a fixed noise term in
the emulator instead of a fitted one. Re-drawn realisations have χ²/N 1.70 against the original best's 1.57 with
C_data, because they add a second distance error on top of the observed one.


## 2026-11-22 — χ² jitter between models: σ ≈ 27 per model, ≈ 38 for a difference (≈ √(2N) = 37)

User: the jitter is what should be measured; σ_χ², how uncertain the model is under small perturbations, could be the
denominator. Two different "bootstraps" answer different questions:
- **Re-drawing the stars' distances at the best fit** (100 realisations, previous entry). The std of χ² is 39 with
  C_data (72 with the star bootstrap added; 26 and 35 with C_data + C_model). But every design point uses the same
  stars and the same draw seed, so this noise is largely common to all models and cancels in a χ² difference.
- **Tiny perturbations of the best point**, the jitter a Δχ² comparison actually faces:
  `chi2_jitter_small_perturbations.py --case osarg_h24`. Same stars and seeds; 18 integrations at |Ω_b| ±0.1, 0.25,
  0.5 km/s/kpc, φ_b ±0.1, 0.25°, S and bar_frac ±0.005, 0.01, far below the statistical resolution. Control: repeating
  the best point gives χ² = 1097.7, exactly the pipeline's value. (A first run summed the 6–8 kpc rings outside
  scheme B and gave 1864; fixed.)

| covariance | best χ² (χ²/N) | std of χ² over the 18 | range | std by parameter: Ω_b, φ_b, S, bar_frac |
|---|---|---|---|---|
| C_data (pipeline) | 1097.7 (1.575) | **26.6** | −38 to +70 | 29.9, 27.6, 21.9, 12.3 |
| C_data + C_model | 903.0 (1.296) | 17.3 | −19 to +49 | 19.6, 22.1, 11.0, 4.2 |

- With the pipeline covariance, one model's χ² jitters by σ ≈ 27. A difference between two models (independent
  jitter) scatters by √2 · 27 ≈ 38, which is numerically the old √(2N) = 37. That temperature was justified for the
  wrong reason (the absolute data-noise scatter of χ²), but it lands on the scale below which χ² differences
  between models are jitter.
- Taken as the denominator, the measured jitter gives T ≈ 38 (C_data) or ≈ 24 (C_data + C_model), not a much smaller
  T. Use one covariance or the other with its own T: putting C_model in the covariance AND using the jitter as T
  would count the model noise twice.
- **Caveats.** 18 perturbations give the std to ±17%. It is measured at one point of one dataset and assumed
  homogeneous (the user's design). The largest steps (Ω ±0.5) may carry a small genuine change.


## 2026-11-22 — σ(Δχ²) from 100 random tiny perturbations as the χ² scale (the "posterior does not change" conclusion is WITHDRAWN; see the correction at the end)

User: launch N runs that perturb the best-fit parameters slightly, take σ of Δχ², and use it as the χ² scale.
`chi2_jitter_small_perturbations.py --case osarg_h24 --random 100`: all four parameters perturbed together, drawn from
Gaussians of width 0.25 km/s/kpc (Ω_b), 0.15° (φ_b) and 0.007 (S, bar_frac), far below the statistical resolution.
Same stars and seeds; control repeat = 1097.7 = the pipeline's χ². `results/chi2_jitter_osarg_h24_random.csv`.

| covariance | Δχ² = χ² − χ²(best run): mean, σ, 16/50/84% | σ between two perturbed runs |
|---|---|---|
| C_data (pipeline) | +10.3, **29.3**, −18.5/+7.1/+39.2 | **41.3** (= √2 × 29.2) |
| C_data + C_model | +7.2, 20.6, −11.7/+4.8/+28.8 | 29.0 (= √2 × 20.5) |

- The jitter is mildly skewed (0.39), ranges from −60 to +103, and correlates only weakly with the offsets
  (0.06–0.25), so it is nearly all jitter.
- 39% of the perturbed runs score below the best run: the best design point is partly a lucky draw (mean +10).
- The two-run σ is √2 × the one-run σ, as expected for independent jitter. σ₂ is the relevant scale for comparing any
  two design points, since both jitter; σ₁ applies against a fixed reference.

**Posterior with logL = −χ² / (2σ)** (`posterior_with_jitter_scale.py`; emulator refitted on the 384 χ² for each
scale; figure `osarg_zhang2024_mw_hunter24_posterior_vs_chi2_scale.png`):

| scale | \|Ω_b\| | φ_b | S | bar_frac |
|---|---|---|---|---|
| √(2N) = 37.3 (old) | 29.84 (24.32–36.66) | 23.28 (20.82–27.24) | 0.98 (0.77–1.21) | 1.04 (0.70–1.34) |
| σ₁ = 29.3 | 30.00 (24.56–36.92) | 22.92 (20.79–26.89) | 0.99 (0.80–1.19) | 1.06 (0.73–1.35) |
| σ₂ = 41.3 | 30.08 (24.04–37.58) | 23.61 (20.99–27.67) | 0.97 (0.74–1.21) | 1.01 (0.67–1.32) |

- The measured jitter scale (29–41) brackets the old √(2N) = 37, and the posterior is essentially unchanged across
  it. Even σ₁, 21% below √(2N), does not narrow Ω_b (12.4 against 12.3 km/s/kpc); the surface is not quadratic, it is
  flat over a range and bounded by steep sides.
- So OSARG's weak Ω_b constraint is not a tempering artefact. The χ² surface is flat compared with the model's own
  jitter.
- Caveat: σ is measured at one point and assumed homogeneous across the design (the user's design).

**Correction (same day, user).** "The posterior is essentially unchanged across 29–41" and "not a tempering artefact"
are withdrawn.
- The three scales differ by at most a factor of 1.4, so their widths can only differ by ~√1.4 ≈ 1.19. The first
  comparison (12.36 against 12.34) was within the sampler's Monte Carlo noise; a rerun gives 11.72 at σ = 29.3.
- Refitting the emulator for each scale is mathematically a rescaling: the GP length scales come out identical
  ([0.689, 10, 1.51, 3.2]), the amplitude scales as 1/σ and the white noise as 1/σ². So the posterior is
  exp(f(θ)/σ) with one f, and its width depends strongly on σ:

  | σ | \|Ω_b\| | width | φ_b | bar_frac |
  |---|---|---|---|---|
  | 1 (T = 1) | 31.10 (30.64–31.57) | 0.94 | 20.07 (box edge) | 1.44 |
  | 4 | 30.99 (30.00–32.01) | 2.0 | 20.31 | 1.38 |
  | 10 | 30.75 (28.42–32.87) | 4.5 | 20.88 | 1.27 |
  | 29.3 | 29.98 (24.53–36.25) | 11.7 | 22.95 | 1.05 |
  | 41.3 | 29.62 (23.50–37.13) | 13.6 | 23.44 | 1.00 |

  The width grows roughly as √σ (×2.1 from 1 to 4, ×1.16 from 29.3 to 41.3), faster at the large end where the
  surface flattens.
- At T = 1 the GP's own fitted white noise, 456 in logL², corresponds to a χ² jitter of 2√456 ≈ 43, matching the
  directly measured two-run σ₂ = 41.3. The emulator sees the same jitter, smooths it, and at T = 1 reports only the
  curvature of the smoothed surface. φ_b and bar_frac then sit on the box edges (20.0, 1.5).
- So the OSARG Ω_b error is set by the choice of σ: about ±0.5 km/s/kpc at T = 1 and about ±6 at the measured jitter
  scale. Which is the right statistical error is the open question; T = 1 treats the smoothed surface as exact and
  ignores the jitter's uncertainty in where the minimum lies.


## 2026-11-21 — The 25 Test 2 galaxies at T = 1 (no tempering): Ω_b intervals shrink ~7x and miss the truth in 16 of 25

User: redo the 25 mock galaxies with T = 1 and show the pattern speed comparison and the A2/A0 profile plots.
`rerun_emulators_T1.py` refits the same emulator (quadratic mean + Matérn-5/2 ARD GP + white noise, emcee, fixed
seeds) on each run's raw scheme B sfratio χ² (12.5% distance error, K = 10, 50 Myr), once with logL = −Δχ²/2
(T = 1) and once with the old √(2N) scale for comparison. No new integration and no new χ². Outputs:
`results/test2_*_sf_12p5pct/emulator_results_T1.json` and `posterior_chains_T1.npz`;
`results/T1_vs_tempered_summary.csv`. Figures:
`figures/test2_pattern_speed_recovery_12p5pct_T1_vs_tempered.png` and
`figures/test2_bar_strength_profile_recovery_T1_vs_tempered.png`. Truth convention as in the presentation figure:
finite-difference pattern speed for the N-body snapshots, our own measurement for Auriga.

The recomputed tempered numbers reproduce the logged ones: N-body mean |bias| 2.80%; Auriga 3.29% and +0.93%,
against the logged 3.4% and +1.1%. The small gap is the sampler and the use of one N per run.

**Pattern speed** (all 25):

| | mean \|bias\| | mean bias | median 16–84% width | coverage of 16–84% | median \|z\| |
|---|---|---|---|---|---|
| tempered √(2N) | 3.05% | +0.55% | 12.3% | 0.96 | 0.46 |
| **T = 1** | 3.37% | −1.27% | **1.8%** | **0.36** | **3.9** |

- At T = 1 the median half-width is 0.33 km/s/kpc, against 2.28 tempered. The medians barely move: |bias| goes from
  3.05% to 3.37% and is larger at T = 1 in 14 of 25.
- The interval misses the truth in 16 of 25 galaxies, with |z| up to 14.3 (t5: 27.96 ± 0.19 against 30.60).
- **φ_b collapses onto the lower box edge.** The T = 1 median of φ_b lies within 3% of the 15° edge in 18 of 25
  galaxies; the median over galaxies is 15.2° against a truth of 27°. Tempered: 0 of 25, median 21.1°.
- **The emulator cannot resolve a T = 1 posterior.** Leave-one-out rms over the 32 best points is a median 29.8 in
  T = 1 logL (≈ 60 in χ²), against a posterior that spans ΔlogL ~ 1. That χ² is the same as the measured
  model-to-model jitter (OSARG: σ = 41 between two runs). So the T = 1 interval is the curvature of the GP's smoothed
  mean, not a resolved likelihood.

| galaxy | truth | tempered: median (16–84%), bias | T = 1: median (16–84%), bias, z | T = 1 φ_b | T = 1 bar_frac |
|---|---|---|---|---|---|
| t2 | 43.90 | 42.23 (40.12–44.52), -3.8% | 41.63 (41.36–41.91), -5.2%, z +8.1 | 15.1 | 0.71 |
| t2.375 | 40.87 | 41.53 (39.21–44.28), +1.6% | 41.13 (40.82–41.45), +0.6%, z -0.8 | 15.5 | 0.64 |
| t2.625 | 40.21 | 40.26 (38.10–42.70), +0.1% | 39.05 (38.69–39.43), -2.9%, z +3.1 | 15.1 | 0.64 |
| t3 | 38.67 | 39.12 (37.14–41.27), +1.2% | 38.57 (38.26–38.86), -0.3%, z +0.4 | 15.1 | 0.56 |
| t3.375 | 36.83 | 37.77 (35.91–40.04), +2.6% | 36.98 (36.72–37.24), +0.4%, z -0.6 | 15.8 | 0.82 |
| t3.625 | 34.79 | 35.81 (33.90–38.08), +2.9% | 34.89 (34.55–35.21), +0.3%, z -0.3 | 15.1 | 0.54 |
| t4 | 33.28 | 35.14 (32.64–37.34), +5.6% | 35.13 (34.79–35.49), +5.5%, z -5.5 | 29.9 | 1.23 |
| t4.5 | 32.07 | 33.25 (30.79–35.23), +3.7% | 34.21 (33.81–34.60), +6.7%, z -5.4 | 29.6 | 1.18 |
| t5 | 30.60 | 29.32 (27.70–32.11), -4.2% | 27.96 (27.77–28.15), -8.6%, z +14.3 | 15.1 | 0.75 |
| t5.5 | 28.21 | 26.70 (25.75–27.82), -5.3% | 26.35 (26.19–26.51), -6.6%, z +11.7 | 19.1 | 0.70 |
| t6.25 | 26.58 | 26.28 (25.11–27.67), -1.1% | 25.73 (25.55–25.90), -3.2%, z +5.0 | 15.2 | 0.77 |
| t7 | 25.20 | 24.81 (23.98–25.71), -1.6% | 24.57 (24.45–24.71), -2.5%, z +4.7 | 15.1 | 0.48 |
| au5 | 45.11 | 46.68 (41.89–51.61), +3.5% | 45.46 (44.61–46.32), +0.8%, z -0.4 | 15.3 | 0.63 |
| au9 | 36.77 | 36.48 (34.27–38.97), -0.8% | 34.85 (34.54–35.17), -5.2%, z +6.1 | 15.1 | 0.73 |
| au10 | 56.65 | 56.91 (54.75–59.31), +0.5% | 56.32 (55.98–56.66), -0.6%, z +0.9 | 15.0 | 0.74 |
| au12 | 40.06 | 42.63 (38.91–46.30), +6.4% | 41.95 (41.38–42.54), +4.7%, z -3.3 | 16.7 | 0.63 |
| au14 | 51.89 | 55.42 (51.42–59.40), +6.8% | 54.34 (53.70–54.99), +4.7%, z -3.9 | 15.5 | 0.73 |
| au17 | 50.95 | 49.18 (47.07–51.39), -3.5% | 48.63 (48.31–48.95), -4.6%, z +7.3 | 15.1 | 0.47 |
| au18 | 36.27 | 36.53 (34.14–39.32), +0.7% | 34.97 (34.64–35.30), -3.6%, z +4.0 | 17.4 | 0.80 |
| au20 | 16.76 | 15.56 (14.26–17.11), -7.2% | 15.38 (15.15–15.63), -8.2%, z +5.5 | 26.5 | 0.93 |
| au22 | 49.00 | 48.50 (45.63–51.67), -1.0% | 48.25 (47.70–48.75), -1.5%, z +1.5 | 15.7 | 0.84 |
| au24 | 32.78 | 34.15 (31.46–36.82), +4.2% | 33.12 (32.74–33.48), +1.0%, z -0.9 | 15.2 | 0.58 |
| au26 | 65.14 | 65.98 (62.17–69.86), +1.3% | 65.38 (64.75–66.04), +0.4%, z -0.4 | 15.2 | 0.66 |
| au27 | 39.16 | 40.77 (37.25–44.45), +4.1% | 39.60 (39.04–40.16), +1.1%, z -0.8 | 15.1 | 0.79 |
| au28 | 43.26 | 42.04 (39.89–44.45), -2.8% | 41.04 (40.72–41.36), -5.1%, z +6.8 | 15.1 | 0.79 |

**Bar strength A2/A0(R)**: trial potential rebuilt at 300 draws of each chain. Only 13 galaxies: the 12 N-body
snapshots and Au18. The other 12 Auriga potentials are not on this machine; they were computed elsewhere for the
2026-11-06 figure. Seven N-body potentials (t = 2.375, 2.625, 3.375, 3.625, 4.5, 5, 6.25) were rebuilt from the
USB snapshots with the pipeline scripts, with the same expansion settings as t = 2, 3, 7. The outputs are on the USB
drive, symlinked into `mock/`.
- **Tempered:** the truth at its peak lies inside the 16–84% band in 12 of 13; mean |error| 11.8%, mean −8.3%.
- **T = 1:** inside in **1 of 13**; mean |error| 24.4%, mean **−20.3%**. The band is a thin line (e.g. t7: 0.254,
  0.242–0.266, against a truth of 0.548).
- The underestimate goes with the φ_b collapse: low φ_b pairs with low bar_frac (T = 1 median 0.73),
  the φ_b–bar_frac degeneracy logged on 2026-11-06. The two exceptions show the same pairing in the other direction:
  t4 and t4.5 land at φ_b 29.9 and 29.6 with bar_frac 1.23 and 1.18, and they are the two galaxies whose A2/A0 is
  over-estimated at T = 1 (0.715 against 0.644; 0.759 against 0.654).


## 2026-11-22 — OSARG corner plot at T = 1

User: show the OSARG corner plot at T = 1. `rerun_emulators_T1.py --runs osarg_zhang2024_mw_hunter24` refits the
emulator on the 384 raw χ² (Hunter+24 family; prior box Ω 15–45, φ_b 20–30, S and bar_frac 0.5–1.5).
`plot_corner_T1.py --run osarg_zhang2024_mw_hunter24` draws two figures:
`figures/osarg_zhang2024_mw_hunter24_corner_T1.png`, with the box edges marked and no contour smoothing (smoothing
drew contours past the edges where there are no samples), and `figures/osarg_zhang2024_mw_hunter24_corner_T1_vs_tempered.png`.

| | \|Ω_b\| | φ_b | S | bar_frac |
|---|---|---|---|---|
| T = 1 | 31.10 (30.64–31.57) | 20.07 (20.02–20.19) | 0.930 (0.904–0.957) | 1.437 (1.376–1.481) |
| tempered √(2N) | 29.84 (24.32–36.66) | 23.28 (20.82–27.24) | 0.983 (0.772–1.211) | 1.042 (0.704–1.341) |

- φ_b sits on the 20° lower edge and bar_frac against the 1.5 upper edge; none of the 12,800 samples is outside
  the box. Two of the four parameters are bounded by the prior, not the data.
- **No evaluated design point lies inside the T = 1 16–84% box** (0 of 384). The posterior is centred 0.065 (in
  the unit cube) from the single best design point (Ω 32.06, φ_b 20.46, S 0.95, bar_frac 1.49; χ² 1097.7). The next
  nearest is 0.158 away, at Δχ² = 29. So the T = 1 posterior is the emulator's smoothed peak around one point.
- Emulator leave-one-out rms 24.0 in T = 1 logL (≈ 48 in χ²), against a posterior that spans ΔlogL ~ 1.
- Five evaluated points lie within Δχ² < 60 of the best, which is about the emulator's error and the measured
  two-run jitter (41). They span Ω 26.0–33.6.


## 2026-11-22 — OSARG at T = 1 with a φ_b prior of 25 ± 2°: the prior cannot move it

User: add the φ_b prior 25 ± 2° to the T = 1 OSARG posterior. The prior goes into the log-posterior and the chain is
re-sampled (`rerun_emulators_T1.py --runs osarg_zhang2024_mw_hunter24 --phi-prior 25 2`). Reweighting would not
work: the flat-prior T = 1 chain lies entirely at φ_b 20.0–20.2°, where the prior weight is almost constant.
Figures (`plot_corner_T1.py --suffix _phiprior25pm2`):
`figures/osarg_zhang2024_mw_hunter24_corner_T1_phiprior25pm2.png` and
`figures/osarg_zhang2024_mw_hunter24_corner_T1_vs_tempered_phiprior25pm2.png`.

| | \|Ω_b\| | φ_b | S | bar_frac |
|---|---|---|---|---|
| T = 1, flat φ_b | 31.10 (30.64–31.57) | 20.07 (20.02–20.19) | 0.930 (0.904–0.957) | 1.437 (1.376–1.481) |
| **T = 1, φ_b 25 ± 2°** | 31.13 (30.66–31.59) | 20.08 (20.02–20.21) | 0.930 (0.905–0.957) | 1.442 (1.384–1.483) |
| tempered, φ_b 25 ± 2° | 29.81 (23.82–37.19) | 24.64 (22.63–26.63) | 0.975 (0.757–1.201) | 1.017 (0.688–1.332) |

Why: T = 1 emulator profile in φ_b (maximised over the other three parameters):

| φ_b | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 30 |
|---|---|---|---|---|---|---|---|---|---|---|
| Δχ² | 0 | 19 | 37 | 54 | 70 | 85 | 98 | 111 | 122 | 140 |

- Moving from 20° to 25° costs ΔlogL = 42 on the emulator, against a prior penalty of 3.1 for staying at 20°. The
  likelihood term is ~14× the prior.
- At the tempered scale the same Δχ² costs 85/(2 × 37.3) = 1.1 in logL, so the prior wins there.
- The evaluated design points do not show this smooth slope. The smallest Δχ² per 1° bin of φ_b (≈ 38 points each)
  is 0, 19, 80, 58, 144, 83, 111, 83, 155, 77 from 20–21° to 29–30°. The emulator's ~17 χ² per degree is anchored on
  the single best point (φ_b 20.46). Beyond 21° the bin minima scatter between 58 and 155, around 2σ of the measured
  two-run jitter (41).


## 2026-11-23 — Did the emulator's peak move between T = 1 and the tempered scale? No; the T = 1 posterior only exposes where that peak is

User: T = 1 is too much of a stretch, and the emulator may be broken since the peak is not the same as at T ~ 30.
Checked with the saved maxima of all 26 runs (25 mocks + OSARG; `emulator_results_T1.json`). No new runs.
- **The emulator maximum is the same at both scales:** the largest difference over the 26 runs is 0.002 km/s/kpc
  in Ω_b, 0.005° in φ_b, 1e-4 in S and 4e-4 in bar_frac. The refit is a pure rescaling (identical length scales).
- **What moves is the posterior median.** At the tempered scale the posterior is broad and its median sits away from
  the peak: Ω_b by a mean of 0.84 km/s/kpc (max 1.64), and φ_b by a mean of +4.1° (into the box).
- **The peak sits on the φ_b box edge more often than the evaluations do.** The emulator peak is within 1° of the
  15° edge in 20 of 25 mocks. The best evaluated design point is within 3° of it in only 7 of 25, and the median
  φ_b of the 10 best evaluated points is 20.7° (truth 27°). So the peak's φ_b comes from the emulator's smooth trend
  carried to the boundary, not from the evaluated minima. T = 1 reports only the peak, so it shows this directly.


## 2026-11-24 — Why OSARG constrains Ω_b 5× worse than the mocks: the Milky Way family's rotation curve, not the data

User: at the same tempering, the OSARG constraint (43%) and the mocks' (~9% at OSARG's coverage and N) differ hugely.
Make apple-to-apple comparisons and find out why; think of OSARG as a random sample from a Milky Way simulation.

**1. "OSARG sampled from a Milky Way simulation"** (`make_mw_hunter24_mock_from_osarg.py`).
- **Construction:**
  - the 26,630 OSARG stars, as observed, are phase-mixed for 6 Gyr in the Hunter+24 family at a known bar:
    |Ω_b| 32.5, φ_b 25°, S = bar_frac = 1 (Jacobi integral drift: median 2e-5, 99% 2.5e-4);
  - each orbit is sampled at 61 phases (3–6 Gyr, 50 Myr apart);
  - observed with OSARG's σ_DM 0.2084;
  - selected to OSARG's observed (x, y, z) distribution by 32-nearest-neighbour density ratio, at R_obs < 8.
- **Result:** 26,564 stars from 16,428 distinct orbits (7,096 orbits used more than once).
  `mock/mw_hunter24_mock_from_osarg_ics_sigmaDM0.208.hdf5`.
- **Kinematics against OSARG** (R bins, |z| < 1):
  - within 2–5 km/s beyond 4 kpc;
  - inside 4 kpc the mock is hotter: σ_R 118.7 against 106.8 at R < 2, and σ_z 10–15 km/s higher. The initial
    conditions already carry OSARG's distance errors and get smeared again, so if anything the mock is harder to
    constrain.
- **Run** EXACTLY as the OSARG data: galaxy mw, the OSARG 384-point design, 50 Myr, sfratio with K = 10, scheme B,
  tempered emulator (`run_mw_hunter24_mock_from_osarg.sh`, run `mw_hunter24_mock_from_osarg_ics`; 1 h end to end).

| run (same pipeline) | \|Ω_b\| (16–84%) | width | φ_b | S | bar_frac | best χ²/N |
|---|---|---|---|---|---|---|
| **steady-state mock, Hunter+24** (truth 32.5, 25, 1, 1) | 31.66 (23.54–38.12) | **46%** | 24.5 (21.3–28.2) | 0.86 (0.61–1.18) | 0.80 (0.59–1.17) | 1.36 |
| real OSARG, Hunter+24 | 29.76 (23.85–36.74) | 43% | 23.4 (20.9–27.4) | 0.98 (0.75–1.21) | 1.03 (0.70–1.33) | 1.57 |
| t = 7 mock, own family, OSARG coverage + N | 24.49 (23.48–25.63) | 8.8% | | | | 1.73 |

- **A perfect steady-state sample of the Hunter+24 family, with OSARG's stars, coverage, N and errors, constrains
  Ω_b as weakly as the real data.** Every truth is recovered within its 16–84% interval.
- So the real data are not anomalous: not out of equilibrium, not a mixture, not a systematic.

**2. Do the data follow the models?** (`compare_data_reaction_osarg_vs_mocks.py`; saved libraries whitened with the
data covariance; Δ² = model separation from the best point; Δχ² = how much worse the data find it; tempered medians
over design points 10–20% away in Ω_b, other parameters as the design gives them.)

| case | Δ² slower / faster | Δχ²/Δ² slower / faster | posterior width |
|---|---|---|---|
| OSARG data, Hunter+24 | 6.1 / 7.0 | 0.63 / 0.62 | 43% |
| steady-state mock, Hunter+24 | 4.0 / 4.6 | 0.40 / 0.52 | 46% |
| t = 7, own family, OSARG coverage + N | 12.7 / 7.6 | 0.96 / 1.02 | 8.8% |
| t = 7, own family, all stars | 15.9 / 10.2 | 0.98 / 1.14 | 6.9% |

- **The "Wang null fails for OSARG" finding (2026-11-21) is reproduced by the steady-state mock,** so it is not
  peculiar to the real data.
- Small model separations sit near the library noise floor (~2.4 tempered between near-identical potentials), which
  pulls Δχ²/Δ² below 1: (4.0 − 2.4)/4.0 ≈ 0.4 for the mock, (6.5 − 2.4)/6.5 ≈ 0.63 for OSARG.

**3. Stars or potential?** (`cross_response_stars_vs_potential.py`; |Ω_b| changed in fractional steps at a fixed
bar S = bar_frac = 1, around each family's own reference: t = 7 at 26.0, Hunter+24 at 32.5, both with corotation at
~1.6 bar lengths.)
- **Star sets,** all with OSARG's N and coverage:
  - the t = 7 mock thinned to OSARG's coverage;
  - OSARG;
  - the steady-state mock.
- **Hybrid families,** which swap the axisymmetric part (rotation curve) and the non-axisymmetric part
  (baryon_full − baryon_axi, what bar_frac rescales).
- **Metric:** D is the change of the PREDICTION, tempered. The library noise floor (D at ±0.8%) is 1.9–3.0 in every
  cell.

| family | D at −30% / −20% / +20% / +40% (range over star sets) | ⟨v_φ⟩ part at −20% |
|---|---|---|
| t = 7 rotation curve + t = 7 bar | 15.2–26.1 / 8.3–12.7 / 5.8–7.6 / 10.8–15.2 | 3.5–5.8 |
| t = 7 rotation curve + Milky Way bar | 18.8–20.0 / 10.8–12.5 / 5.5–7.0 / 9.5–13.3 | 5.5 |
| Milky Way rotation curve + t = 7 bar | 6.3–8.0 / 4.7–5.6 / 4.9–6.4 / 6.9–8.1 | 1.0–1.5 |
| Milky Way family (Hunter+24 + Portail+17 bar) | 5.7–8.2 / 4.5–5.8 / 4.9–5.9 / 6.2–6.9 | 0.9–2.4 |

- **The response follows the axisymmetric potential, not the bar and not the stars.** OSARG's stars in t = 7's
  potential respond as strongly as t = 7's own stars (−30%: 22.9 against 26.1). Any star set in the Milky Way
  rotation curve responds weakly, whichever bar it has.
- **What it is not:**
  - **The bar's force:** at S = bar_frac = 1 the Milky Way bar is a typical member of the suite
    (`compare_bar_strength_and_resonances.py`):
    - Q_b 0.31 against 0.12–0.28 (N-body) and 0.33 (Au18);
    - Q_T at 4–6 kpc 0.096 against 0.065–0.117;
    - R_CR/R_bar 1.59 at Ω_b = 32.5 against 1.18–1.65 (N-body) and 1.10–2.59 (Auriga, ground-truth files).
  - **The tracers' temperature:** the t = 7 stars are hotter than OSARG (σ_R 156 against 107 km/s at R < 2 kpc, 120
    against 90 at 2–4 kpc) and still constrain to 8.8%.
- **What differs in the rotation curve:**
  - v_c(2 kpc)/v_c(5 kpc) is 1.12–1.20 for all 12 N-body snapshots (peaked inner rotation curves) and 0.99 for Au18,
    against 0.875 for Hunter+24 (rising; v_c 196 km/s at 2 kpc).
  - Resonances (`resonances_vs_pattern_speed.py`):
    - **t = 7 at 26.0:** the ILR is at 3.41 kpc, inside the fitted region, and moves 4.03 → 2.95 kpc for −20% →
      +20%. Ω − κ/2 is 30.6, 21.0, 14.7 at R = 3, 4, 5 kpc, close to Ω_b.
    - **Milky Way at 32.5:** the ILR is at 1.51 kpc (2.12 → 1.03), and Ω − κ/2 is 15.0, 12.9, 11.7, 10.4 at
      R = 3–6 kpc, far below Ω_b. Corotation is at 7.04 kpc (8.8 → 5.8), at or outside the R < 6 kpc edge. So
      2–6 kpc is non-resonant for any Ω_b within ±20%.
    - This also matches the asymmetric OSARG scan of 2026-11-21: the response turns strong only for slow bars,
      Ω_b → 15–20, where Ω_b meets the Ω − κ/2 plateau (12–15) at 3–6 kpc.
  - **Not established:** that the ILR location is THE channel. Across the 25 mocks the ILR radius does not predict the
    posterior width (Spearman −0.20, p = 0.33; the 25 ILRs are 1.72–3.46 kpc). Some galaxies with ILRs below 2 kpc
    (Au10, Au12, Au14) still reach 8–18%. What IS established, by the hybrids, is that the Milky Way's axisymmetric
    potential makes the R < 6 kpc kinematics insensitive to Ω_b.

**What this means.**
- The 25-galaxy suite does not sample a Milky-Way-like rotation curve: all 12 N-body snapshots have peaked inner
  rotation curves. The Auriga rotation curves are not on this machine; only Au18 was measured (flat, 0.99). So the
  suite's ~9% at OSARG's N and coverage does not transfer to the Milky Way.
- Within this pipeline (R < 6 kpc, scheme B), OSARG-like data in a Hunter+24-like Galaxy give a ~45% Ω_b width.
  More stars of the same kind (DR4 Miras) shrink the tempered width only as the data separate the models above the
  library noise floor. That floor (D ≈ 2.4) is comparable to the whole Ω_b signal here (D − floor ≈ 2–5 at ±20–40%).
- Candidate remedies: fitting beyond 6 kpc was tested and does not help (next entry). Untested: reducing the
  library noise floor (more phases/draws per orbit). A prior on the rotation curve does not help, since the family's
  axisymmetric part is already fixed.

Figures: `figures/data_reaction_osarg_vs_mocks.png`, `figures/cross_response_stars_vs_potential.png`,
`figures/bar_strength_and_resonances_mw_vs_mocks.png`, `figures/resonances_vs_pattern_speed_mw_vs_nbody.png`,
`figures/mw_hunter24_mock_from_osarg_ics_emulator_{corner,slices,loo}_logLs_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024_sfratio.png`.
Tables: `results/data_reaction_osarg_vs_mocks.csv`, `results/cross_response_<stars>_<family>.npz`,
`results/bar_strength_and_resonances.csv`, `results/resonances_vs_pattern_speed.csv`,
`results/mw_hunter24_mock_from_osarg_ics/`.


## 2026-11-24 — Remedy test: scheme B out to R < 8 kpc (corotation sweeps 5.8–8.8 kpc). It does not help

`rescore_scheme_b_to_8kpc.py` re-scores the saved library coefficients with the 6–8 kpc rings added. No integration:
- the same terms, joint block covariance, Hartlap factor and per-point block validity as scheme B;
- column `logLs_fourier_stars_R0to8_vR_sigR_sigphi_m24_vphi_m024_sfratio` in evals.csv;
- control: the R < 6 χ² recomputed this way matches evals.csv to 3e-12.

Emulator as the pipeline (`test1_gp_emulator.py --column logLs_…R0to8…`).

| run | R < 6: \|Ω_b\|, width, best χ²/N | R < 8: \|Ω_b\|, width, best χ²/N |
|---|---|---|
| steady-state mock, Hunter+24 (truth 32.5) | 31.66 (23.54–38.12), 46%, 1.36 | 32.76 (21.38–40.82), 59%, 1.52 |
| OSARG, Hunter+24 | 29.76 (23.85–36.74), 43%, 1.58 | 34.46 (22.96–39.97), 49%, 1.77 |

- **Wider, not narrower, and the fit worsens even for the mock** whose truth is in the family. The larger N alone
  (√(2N) 40 → 45) would broaden by only ~6% (46 → ~49%).
- So the 6–8 kpc rings add misfit rather than pattern-speed information. That matches the 2026-11-12 observation that
  the libraries' outer m = 2 pattern at 6–8 kpc drifts even in the correct potential, near corotation.
- Not adopted. evals.csv backups before the new columns: `~/mira_dr4_runs/evals_backup_{mw_hunter24_mock,osarg}.csv`.


## 2026-11-24 — Three follow-up tests: Sormani+22 as the Milky Way family, the library noise floor, and dropping ⟨v_φ⟩ m = 0

Interruption first: from 10:05 to 10:29 every Terminal process was denied the Dropbox folder (macOS "System Policy"
refusals; Dropbox itself healthy). It was cleared by a privacy-settings change. Nothing in the repo caused it; see
memory `reference-dropbox-eperm-stale-tcc`.

### (a) Rotation curves: Sormani+22 and the Auriga suite

Measured on the published potentials (no runs). Note that ILR/CR is ~0.29 for a flat curve, lower for a rising one,
higher for a falling one.

| | v_c(2)/v_c(5) | Ω − κ/2 at R = 3–6 kpc | ILR / CR at Ω_b 32.5 | ILR/CR |
|---|---|---|---|---|
| Sormani+22 (Portail17.ini) | 0.884 | 15.1, 11.2, 9.5, 8.4 | 1.85 / 7.27 | 0.25 (0.25 at 37.5) |
| Hunter+24 | 0.875 | 15.0, 12.9, 11.7, 10.4 | 1.51 / 7.04 | 0.21 (0.19 at 37.5) |
| t = 7 N-body (at 26.0) | 1.195 | 30.6, 21.0, 14.7, 11.0 | 3.41 / 8.62 | 0.40 |
| 12 N-body / 13 Auriga (ground-truth files) | 1.12–1.20 / Au18 0.99 | | | 0.38–0.41 / 0.28–0.43 |

- The Milky Way families lie below the whole suite (lowest: Au20 0.28, Au18 0.30, Au28 0.30).
- Within the suite, ILR/CR against posterior width gives Spearman −0.32 (p = 0.12): a weak trend only.

### (b) The OSARG data in the Sormani+22 family

`build_sormani22_potential.py` builds the family from Portail17.ini as `build_mw_potential.py` does from Hunter+24.
Its halo is made spherical per the project rule (lmax 0 re-expansion of the q = 0.8 halo), which changes v_c by
≤ 1 km/s. Forces agree with the published model to 2.6% (median), the bar lies along x, and the family is registered
as galaxy `sormani22`. Run: `run_osarg_sormani22_local.sh`, the OSARG 384-point design, the same pipeline,
1 h 5 min end to end.

| family | \|Ω_b\| (16–84%) | width | φ_b | S | bar_frac | best χ²/N |
|---|---|---|---|---|---|---|
| Hunter+24 | 29.76 (23.85–36.74) | 43.3% | 23.4 (20.9–27.4) | 0.98 (0.75–1.21) | 1.03 (0.70–1.33) | 1.575 |
| Sormani+22 | 31.77 (26.77–38.89) | 38.1% | 23.5 (21.0–27.6) | 1.01 (0.77–1.25) | 1.01 (0.67–1.34) | 1.567 |

- **Equally weak, as the matching rotation curve predicts.**
- **The fixed-bar response matches too:** OSARG stars, `cross_response_stars_vs_potential.py --cells osarg:sormani22`,
  tempered change D at −30 / −20 / +20 / +40%:
  - Sormani+22: 8.1, 5.1, 5.1, 7.3;
  - Hunter+24: 8.2, 5.8, 5.7, 6.8.

### (c) The library noise floor (`library_noise_floor_test.py`)

Each Ω_b is integrated once for 4 Gyr at 25 Myr cadence, and the libraries are built from the same trajectories with
the pipeline's float32 time grid (t = 0.25 Gyr excluded). `base` reproduces the earlier pipeline scans exactly.
Hunter+24 family, φ_b 25°, Ω_ref 32.5.

| library | phases | floor (mock / OSARG) | D −30% / +40%, mock | D −30% / +40%, OSARG | χ²/N at Ω_ref, mock (= truth) / OSARG |
|---|---|---|---|---|---|
| base: 1 Gyr, 50 Myr, K = 10 | 15 | 2.47 / 2.68 | 5.72 / 6.52 | 8.23 / 6.85 | 1.388 / 1.740 |
| 1 Gyr, 25 Myr | 30 | 1.37 / 1.51 | 4.38 / 5.52 | 6.91 / 6.78 | 1.398 / 1.776 |
| 4 Gyr, 100 Myr | 38 | 1.34 / 1.27 | 4.47 / 4.07 | 6.34 / 4.68 | 1.260 / 1.676 |
| 4 Gyr, 50 Myr | 75 | **0.65 / 0.67** | 3.68 / 3.29 | 5.45 / 3.74 | **1.233 / 1.574** |
| 1 Gyr, 50 Myr, K = 30 | 15 | 1.89 / 1.90 | 5.00 / 6.08 | 7.36 / 6.33 | 1.385 / 1.723 |

- **The floor is phase sampling.** It falls roughly as 1/phases: 2.5 → 1.4 → 0.65 for 15 → 30 → 75 phases. Three
  times the distance draws only take it to 1.9.
- **The pattern-speed signal does not grow.** D − floor at ±30–40% is about the same: mock 3.3 / 4.1 (base) against
  3.0 / 2.6 (75 phases). The Milky Way family's Ω_b differences are intrinsically ~3 tempered.
- **A 4 Gyr window fits better:** χ²/N at the mock's truth falls 1.39 → 1.23, so a 1 Gyr library is not fully phase
  mixed. More phases within 1 Gyr (25 Myr) do not help.
- **The mock data reaction with 75 phases is still broad:** Δ (tempered) at −30 … +40% is 4.2, 2.6, 0.9, 0.7, 0.1, 0,
  0.1, 0.4, 0.3, 0.7, 1.8, 2.6. A full-design run with this library is not done (about 4× the integration time).

### (d) Without the ⟨v_φ⟩ m = 0 term (user: is the mocks' constraint just the mean rotation?)

**Which terms carry the fixed-bar response** (from the saved cross-response libraries; D tempered at −30 / −20 / +20 /
+40%; floor 1.9–3.0):

| family | all of scheme B | ⟨v_φ⟩ m = 0 alone | scheme B without it |
|---|---|---|---|
| t = 7 rotation curve (6 cells) | 15–26 / 8–13 / 5.5–7.6 / 9.5–15 | 2.3–11.8 / 1.9–3.7 / 0.6–2.0 / 1.5–5.6 | 8.5–16.5 / 5.9–8.3 / 4.0–5.0 / 5.4–7.1 |
| Milky Way rotation curve (5 cells incl. Sormani+22) | 5.7–8.2 / 4.5–5.8 / 4.9–6.4 / 6.2–8.1 | 0.4–1.8 / 0.2–0.6 / 0.2–0.3 / 0.2–0.6 | 4.5–6.5 / 3.9–5.1 / 4.0–6.0 / 5.7–7.5 |

- The mean-rotation term responds only in the N-body rotation curve, carrying up to ~45% of the change there.
- Without it, the fast side is the same in both rotation curves; the slow side stays ~2× stronger in t = 7's.

**Posteriors without it.** `rescore_without_vphi_m0.py` re-scores the saved libraries with 16 terms per block. The
control reproduces scheme B's χ² to ≤ 5e-12 in every run; the Milky-Way-family runs need the data fit recomputed from
the mock, since their fourier_000.npz data differ by up to Δχ² 53. One corrupt pre-existing row in test2_au22's
evals.csv (idx 50675415794, kind "−234.27…") is skipped. Emulators were refitted via `run_without_vphi_m0_all.sh`;
comparison in `compare_without_vphi_m0.py`.
- **Runs:** 18 mock galaxies whose libraries are on the USB drive (12 N-body and Au5, 12, 14, 20, 22, 28). The
  libraries of Au9, 10, 17, 18, 24, 26 and 27 are not on this machine.

| 18 mocks | Ω_b width / mean \|bias\| / inside 16–84% | S width / mean bias / inside | bar_frac width / mean bias / inside | φ_b width / mean bias / inside |
|---|---|---|---|---|
| scheme B | 11.9% / 3.44% / 0.94 | 0.37 / +0.004 / 1.00 | 0.64 / −0.115 / 0.89 | 12.0° / −5.2° / 0.72 |
| without ⟨v_φ⟩ m = 0 | 15.8% / 6.56% / 0.67 | 0.39 / +0.039 / 0.94 | 0.73 / −0.053 / 1.00 | 12.5° / −3.2° / 0.83 |

- **Ω_b widens by a third and the N-body snapshots develop a low bias.** All 12 move down, to −2.8 … −13.1%
  (t7 −1.5 → −4.3%; t2 −4.1 → −13.1%). The six Auriga barely move (−2.5 … +7.1%).
- **The bar's shape parameters do not get worse.** S is unchanged. bar_frac and φ_b become LESS biased (−0.115 →
  −0.053; −5.2° → −3.2°): the m = 0 term was pulling the φ_b–bar_frac degeneracy.
- **The mocks still constrain Ω_b at ~16% without it, against OSARG's ~45–50%.** So the m = 0 term is a real part of
  the mocks' advantage, not all of it.
  - OSARG without it: 29.10 (22.96–37.72), 50%.
  - The steady-state Hunter+24 mock: 27.83 (20.30–35.15), 53% (truth 32.5 inside).
  - t7 at OSARG coverage + N: 24.92 (23.38–26.81), 14%.

Figures: `figures/test2_pattern_speed_and_bar_recovery_without_vphi_m0.png`; emulator figures
`figures/<run>_emulator_*_logLs_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m24_sfratio*.png`;
`figures/osarg_zhang2024_sormani22_emulator_*`. Tables: `results/without_vphi_m0_summary.csv`,
`results/library_noise_floor_{h24mock,osarg}_mw.npz`, `results/cross_response_osarg_sormani22.npz`. evals.csv backups
before the new columns: `~/mira_dr4_runs/evals_backups/`.


## 2026-11-24 — Decision: Sormani+22 is the Milky Way family. Its temperature T from the model jitter at the best fit

**Decision (user).** From now on the real-data runs use the Sormani+22 family (galaxy `sormani22`; halo made
spherical). It gives the tighter constraint, 31.8 (26.8–38.9) against Hunter+24's 29.8 (23.9–36.7), and the value
is more consistent with other Milky Way estimates. Hunter+24 runs stay for comparison.

**T from the jitter, as for Hunter+24 on 2026-11-22.**
`chi2_jitter_small_perturbations.py --case osarg_s22 --random 100`:
- 100 runs at the best evaluated point, all four parameters perturbed together by Gaussians of 0.25 km/s/kpc,
  0.15°, 0.007, 0.007 (seed 2123);
- χ² with the pipeline's data covariance (no model covariance has been measured for this family);
- control: the repeat gives 1092.1, the pipeline's value. `results/chi2_jitter_osarg_s22_random.csv`.

| family | best point (Ω_b, φ_b, S, bar_frac) | σ₁: Δχ² vs best run | **σ₂: between two perturbed runs** | mean Δχ² vs best run | runs below best |
|---|---|---|---|---|---|
| Hunter+24 | 32.06, 20.46, 0.949, 1.495 | 29.3 (27.0–31.2) | 41.3 (38.0–44.0) | +10.3 | 39% |
| **Sormani+22** | the same design point | 31.7 (29.6–33.4) | **44.8 (41.6–47.1)** | +54.2 | 5% |

(Ranges: 68%, bootstrap over the 100 runs. √(2N) = 37.3, N = 697.)
- **T = σ₂ = 44.8** is the scale on which two design points' χ² differ by noise alone, since both carry their own
  library jitter. σ₁ is the scale against one fixed reference run.
- **The Sormani+22 best run is a lucky draw.** A linear-plus-quadratic fit of Δχ² in the four offsets explains only
  26% of the scatter, and its value at zero offset is +49.9 (Hunter+24: +5.1). So the best point's χ² sits ~50, or
  1.6σ₁, below what the same model typically scores: the minimum of 384 noisy evaluations. σ₂ is unaffected.
- The best evaluated point lies at the edge of the φ_b and bar_frac box (20.46 of 20–30; 1.495 of 0.5–1.5), as for
  Hunter+24.

**Posterior at that T** (`posterior_with_jitter_scale.py --run osarg_zhang2024_sormani22 --case osarg_s22`;
emulator refitted per scale; `figures/osarg_zhang2024_sormani22_posterior_vs_chi2_scale.png`):

| χ² scale | \|Ω_b\| (16–84%) | width | φ_b | S | bar_frac |
|---|---|---|---|---|---|
| √(2N) = 37.3 (old) | 31.72 (26.67–39.15) | 39% | 23.4 (20.9–27.4) | 1.01 (0.77–1.25) | 1.03 (0.70–1.34) |
| σ₁ = 31.7 | 31.57 (26.76–38.90) | 38% | 23.1 (20.8–26.9) | 1.04 (0.82–1.25) | 1.01 (0.67–1.34) |
| **σ₂ = 44.8** | **31.66 (26.31–39.45)** | **42%** | 23.7 (21.0–27.6) | 1.01 (0.76–1.25) | 0.99 (0.66–1.31) |

- With T = σ₂ the Milky Way pattern speed from OSARG is **|Ω_b| = 31.7 (+7.8 / −5.4) km/s/kpc**.
- The three scales differ by ≤ 1.4×, so the posteriors differ little (widths 38–42%).
- Caveats: σ is measured at one point and assumed to hold across the design; it uses the data covariance only; and the
  posterior is still bounded by the φ_b and bar_frac box on one side.


## 2026-11-24 — The second |Ω_b| peak (~38–39) of the OSARG Sormani+22 posterior: real or emulator?

User: the marginal posterior has a second peak near 37–39, not seen in the mocks, and the emulator's leave-one-out
plot is poor (rms 0.57 tempered, with the 32 best points hardly ranked). `check_bimodality_sormani22.py` and
`check_bimodality_peaks_direct.py`; numbers in `results/osarg_zhang2024_sormani22/bimodality_*.json`. One run's jitter
is σ₁/T = 31.7/74.7 = 0.42 tempered, and 0.60 for a difference of two runs.

1. **Evaluated points only, no emulator.** The best logLs per 2.5 km/s/kpc bin from 15 to 45 is −6.46 −4.05 −2.96
   −2.38 −0.32 −0.81 0.00 −1.19 −0.57 −0.85 −0.41 −2.54. That is flat from 25 to 42.5 to within ~1.2, about twice
   the jitter. The 20 best points spread over 25.2–40.9, with no gap.
2. **The emulator has one maximum, at |Ω_b| 37.6** (φ_b on the 20° box edge, S 1.16, bar_frac 1.43). Within
   25–33.5 its best value lies at the window's upper edge. So the peak near 30 is NOT a local maximum: it holds more
   posterior mass because a larger volume of (φ_b, S, bar_frac) fits nearly as well there. The second peak is a
   narrower, slightly higher region pinned to the φ_b edge.
3. **Jackknife** (10 refits, each without a random 10% of the design): the second peak recurs in every refit at
   ~39.5, holding 20–22% of the chain above 38.5. The main peak sits at 28.5–31.5. It is a stable feature of the
   emulator fit, which does not by itself make it a feature of the likelihood.
4. **Direct χ²** (integrated and scored as the pipeline, 12 runs each: the point plus 11 tiny perturbations):

   | point | where | χ² (s.e.) | scatter over the 12 runs | emulator logL |
   |---|---|---|---|---|
   | Ω 30.07, φ 23.65, S 0.942, f 1.013 | median of the chain in 28–32 | 1186.5 (6.2) | 21.6 | −1.20 |
   | Ω 33.50, φ 20.00, S 1.052, f 1.473 | emulator max in 25–33.5 | 1129.5 (7.4) | 25.5 | −0.21 |
   | Ω 34.51, φ 22.94, S 1.087, f 1.190 | median of the chain in 33.5–35.5 | 1205.8 (7.0) | 24.1 | −1.11 |
   | Ω 37.64, φ 20.00, S 1.158, f 1.432 | emulator global max | 1130.5 (8.6) | 29.8 | −0.03 |
   | Ω 39.44, φ 22.95, S 1.144, f 1.161 | median of the chain in 38–41 | 1171.6 (12.1) | 42.1 | −0.92 |

   - **The emulator's relative heights hold.** Peak ~39 against peak ~30: directly +0.20 ± 0.18 tempered, predicted
     +0.28. The two maxima at 33.5 and 37.6: −0.01 ± 0.15, predicted +0.19.
   - **The second peak is not a fake high spot,** but it is not significantly better than the first.
   - **The dip between them** scores 0.26 ± 0.13 below peak ~30 at its chain-median parameters. Chain medians in a
     window can fall between two nuisance ridges, though, so this does not cleanly test the marginal's dip.
   - **The library jitter is NOT homogeneous.** The scatter of χ² over the 12 runs grows with |Ω_b|: 22 (30), 24–26
     (33.5–34.5), 30 (37.6), 42 (39.4), each ±~20%. Faster bars move corotation to ~6 kpc (6.1 at 37.5 in Sormani+22),
     at the fitted region's edge, where libraries are noisier. So the single T measured at the best point
     understates the noise at high |Ω_b|.

**Answer.** The true χ² differs by ≤ ~0.5 tempered (≤ ~35 in χ², below the two-run jitter σ₂ = 45) across
|Ω_b| ≈ 30–39. The emulator's leave-one-out error (0.57) is the same size. So whether the posterior is two bumps or one
broad plateau is not resolved by these evaluations, and the bimodality should not be interpreted; the 16–84% range
(26.3–39.5 at T = σ₂) is the robust statement.

**Why the mocks do not show this.** Their surfaces are steep (Ω_b widths ~12%, the tempered logL falls by several
units over the posterior), so emulator errors of ~0.5–1 cannot create a second mode. Here the whole 26–41 range
spans ≲ 1 logL.

**Possible remedies (not run).** A second-stage design concentrated in the high-posterior region (lowers the
emulator error where it matters); the 4 Gyr library (floor 2.5 → 0.65); widening the φ_b box below 20°, since both
emulator maxima sit on that edge.


## 2026-11-24 — Fourier-grid strategies for signal/noise, each judged at its own T: one |z| < 2 layer helps by ~20%

User: test grid strategies to raise the signal/noise and see whether the constraint improves.
- **Reasoning.** Library (Monte Carlo) noise adds roughly a fixed amount per data term, so its χ² floor grows with N,
  while a pattern-speed signal that varies smoothly over neighbouring blocks keeps its χ² when blocks are merged.
- **Pitfall.** The old √(2N) tempering favours coarse grids for no reason (fewer terms, less tempering). So every grid
  is judged at its OWN T = σ₂, the χ² jitter between two near-identical models.
- **How σ₂ was measured** (`chi2_jitter_per_grid.py`): 40 runs at the best point, the same tiny perturbations as
  before, trajectories integrated once and scored on every grid.
- **Grids** (`fs.set_grid` gained a layer width; `run_grid_tests.sh <run>` re-scores saved trajectories, no
  integration): G1 0.5 kpc rings, |z| 0–1, 1–2; G2 0.5 kpc, one layer |z| < 2; G3 1 kpc, |z| < 2; G4 0.5 kpc, |z| < 3;
  G5 0.3 kpc, |z| < 2.
- **Comparison:** `compare_grid_strategies.py`.

**OSARG, Sormani+22** (`figures/osarg_zhang2024_sormani22_pattern_speed_posterior_by_grid.png`):

| grid | N_data | best χ²/N | T = σ₂ (√2N) | \|Ω_b\| at T (16–84%) | width | at √(2N) | S | bar_frac |
|---|---|---|---|---|---|---|---|---|
| current: 0.3 kpc, 3 layers | 697 | 1.567 | 45.4 (37.3) | 31.59 (26.12–39.38) | 42.0% | 38.1% | 0.98 (0.74–1.24) | 1.01 (0.67–1.32) |
| 0.5 kpc, 2 layers | 408 | 1.790 | 31.9 (28.6) | 31.19 (27.07–38.30) | 36.0% | 33.4% | 1.02 | 0.99 |
| 0.5 kpc, \|z\| < 2 | 204 | 1.851 | 19.5 (20.2) | 31.05 (27.40–37.34) | 32.0% | 31.7% | 1.05 | 1.04 |
| 1 kpc, \|z\| < 2 | 102 | **2.602** | 13.6 (14.3) | 30.69 (27.73–36.03) | 27.0% | 27.1% | 1.06 | 1.08 |
| 0.5 kpc, \|z\| < 3 | 204 | 1.919 | 21.0 (20.2) | 30.96 (27.34–37.02) | 31.3% | 31.5% | 1.02 | 1.06 |
| **0.3 kpc, \|z\| < 2** | 340 | **1.579** | 21.8 (26.1) | **31.88 (27.54–38.37)** | **34.0%** | 33.8% | 1.04 (0.82–1.27) | 1.03 (0.71–1.33) |

- **Emulator-free check:** the best evaluated χ² per 2.5 km/s/kpc bin, above the best, in units of the grid's σ₂.
  - At Ω_b 15–17.5 it rises from 10.6 (current grid) to 17.9 (0.3 kpc, |z| < 2) and 25.2 (1 kpc).
  - At 42.5–45 it rises from 4.2 to 6.6 and 13.3.
  - Across 25–42 it stays within ~1–2 σ₂ for every grid.
- **So the gain is in the tails;** the flat middle remains.

**Validation on the steady-state OSARG-like mock** (Hunter+24 family, truth |Ω_b| 32.5, φ_b 25, S = bar_frac = 1;
`figures/mw_hunter24_mock_from_osarg_ics_pattern_speed_posterior_by_grid.png`):

| grid | best χ²/N | T = σ₂ (√2N) | \|Ω_b\| at T | width | bias | S | bar_frac |
|---|---|---|---|---|---|---|---|
| current | 1.363 | 32.4 (40.0) | 31.38 (23.39–37.00) | 43.4% | −3.5% | 0.84 | 0.82 |
| 0.5 kpc, 2 layers | 1.353 | 20.8 (28.6) | 32.26 (24.44–36.47) | 37.3% | −0.7% | 0.92 | 0.85 |
| 0.5 kpc, \|z\| < 2 | 1.393 | 14.8 (20.2) | 32.32 (24.94–36.40) | 35.5% | −0.5% | 0.93 | 0.85 |
| 1 kpc, \|z\| < 2 | **1.654** | 12.6 (14.3) | 33.17 (25.76–36.35) | 31.9% | +2.1% | 0.97 | 0.86 |
| 0.5 kpc, \|z\| < 3 | 1.366 | 13.9 (20.2) | 32.58 (25.36–36.37) | 33.8% | +0.2% | 0.96 | 0.86 |
| **0.3 kpc, \|z\| < 2** | **1.291** | 14.9 (26.1) | 32.68 (25.32–36.66) | 34.7% | +0.5% | 0.93 | 0.82 |

- **Every grid stays unbiased,** with the truth inside 16–84%. Widths fall from 43% to 32–37%.
- **The 1 kpc rings fit worse even for a mock whose truth is in the family** (χ²/N 1.65 against 1.36), so they are too
  coarse: mixing the radial gradients within a ring makes the moments depend on the in-ring distribution of stars.
- **The mock's posterior also has a secondary bump** (near 23–25 on the current grid), so the lumpiness of the OSARG
  posterior belongs to the flat Milky Way likelihood, not to the data.
- **Recommendation (not yet adopted):** 0.3 kpc rings with ONE layer |z| < 2.
  - It keeps the radial resolution and the fit quality (OSARG χ²/N 1.579 against 1.567; mock 1.291 against 1.363),
    halves the jitter, and narrows Ω_b by ~20% (OSARG 42% → 34%, mock 43% → 35%) without bias on the mock.
  - OSARG would then give |Ω_b| = 31.9 (27.5–38.4) km/s/kpc.
  - Caveat: one mock realisation.

**Bug found and fixed.** Every `rescore_empirical_selection.py` worker merged its results into the run's evals.csv
on finishing. With six workers finishing together, OSARG's evals.csv was corrupted on the second grid (one row with
144 fields, one with 45; kept at `~/mira_dr4_runs/evals_backups/osarg_zhang2024_sormani22__evals_corrupted_2026-11-24.csv`).
- Workers with stride > 1 no longer merge; only the caller's explicit `--merge` writes.
- evals.csv was restored from git and the five grids folded one at a time. The default χ² is unchanged (best 1092.1),
  and a control matched (0.5 kpc / 2 layers best χ² 730.4 = the jitter run at the same point).
- Earlier runs are unaffected: their final explicit `--merge` always wrote last, and a corrupted table cannot be
  parsed.


## 2026-11-24 — Degeneracies: the Milky Way family couples the bar to Ω_b, not to φ_b; and the OSARG bar profile with a φ_b prior

**User:** in the mocks a bar-angle prior constrains bar length and strength, and Ω_b is constrained either way; for
the OSARGs neither holds. Why?

**1. Posterior degeneracies, measured the same way for every run** (`posterior_degeneracies.py`; emulator chains at
the pipeline's √(2N); a φ_b prior N(φ_0, 2°) by importance weighting; `results/posterior_degeneracies.csv`,
`figures/posterior_degeneracies_mocks_vs_osarg.png`). Medians:

| group | r(φ_b, bar_frac) | r(S, bar_frac) | r(Ω_b, S) | r(Ω_b, bar_frac) | Ω_b width | bar_frac width with / without the φ_b prior |
|---|---|---|---|---|---|---|
| 12 N-body, own family | +0.60 | −0.58 | 0.00 | +0.23 | 11% | 0.75 |
| 13 Auriga, own family | +0.47 | −0.43 | +0.04 | +0.14 | 14% | 0.79 |
| t7 at OSARG coverage + N, own family | +0.50 | −0.66 | −0.05 | +0.14 | 9% | 0.86 |
| t7 stars in Hunter+24 | −0.03 | −0.42 | +0.28 | +0.51 | 17% | 1.02 |
| steady-state mock, Hunter+24 | +0.02 | −0.24 | +0.41 | +0.23 | 46% | 1.01 |
| OSARG, Hunter+24 / Sormani+22 | −0.11 / −0.06 | −0.14 / −0.12 | +0.31 / +0.30 | +0.37 / +0.41 | 43% / 38% | 1.00 / 1.00 |

- **The pattern belongs to the potential family, not to the data.** The same t7 stars switch to the Milky Way pattern
  in Hunter+24, and the steady-state mock (truth in the family) reproduces OSARG's exactly. In the mocks' families
  bar_frac trades against φ_b; in the Milky Way family bar_frac and S trade against Ω_b instead.
- **The φ_b box is narrower in the Milky Way runs** (20–30° against 15–39°). Cut to that box, the mocks' r(φ_b,
  bar_frac) falls to 0.36 (N-body) and 0.30 (Auriga) but stays positive. r(S, bar_frac) −0.59 / −0.49 and r(Ω_b, S)
  0.02 / 0.05 are unchanged by the cut, so the coupling to Ω_b is not a box effect.

**2. What a prior buys** (`conditional_priors_bar_shape.py`; S and bar_frac with flat, φ_b ±2°, Ω_b ±2 priors):
- **In the mocks the φ_b prior mainly REMOVES A BIAS; it narrows little.**
  - t7: bar_frac 0.79 → 1.04 (truth 1), width 0.78 → 0.68; S width unchanged (0.44 → 0.45).
  - Au18: bar_frac 0.96 → 1.07, width 0.57 → 0.47; S 0.55 → 0.55.
  - This agrees with 2026-11-06 (bar_frac bias −0.143 → +0.031).
- **In the Milky Way family the φ_b prior changes nothing,** and the steady-state mock has no angle bias to remove
  (φ_b 24.5, truth 25).
- **What narrows the bar there is an Ω_b prior.** OSARG with Ω_b 37.5 ± 2: S 1.13 (0.93–1.32), width 0.47 → 0.39;
  bar_frac 1.18 (0.90–1.40), width 0.67 → 0.51.
- **The Milky Way bar-shape widths are only modestly wider than the mocks'.** OSARG: S ±0.24, bar_frac ±0.33.
  Mocks with the φ_b prior: S ±0.22–0.28, bar_frac ±0.24–0.34. The large shortfall is Ω_b.

**3. Do any simulations look like the Milky Way?** Partly: features appear singly, never together.
- Weak φ_b–bar_frac coupling: Au10 0.17, Au22 0.21, Au12 0.30, Au5 0.37; for Au5, Au12 and Au22 the φ_b prior
  shrinks bar_frac by only 7–11%.
- Ω_b–bar_frac coupling: Au18 +0.45, t5 +0.44, t6.25 +0.42, Au20 +0.35.
- Ω_b–S coupling ≥ 0.3 (Milky Way +0.34): none; the largest is t4.5 at +0.27.
- Widest Ω_b: Au5 21%, Au20, Au27 and Au12 17–18% (Milky Way 42%).
- The galaxies with the most Milky-Way-like rotation curves (lowest ILR/CR: Au20, Au12, Au27) are among the closest.
  Spearman(ILR/CR, distance to the Milky Way pattern) +0.38 (p = 0.06).

**4. The OSARG bar strength profile with a φ_b prior** (`plot_bar_strength_profile_osarg.py`; Sormani+22,
T = σ₂ = 44.8, φ_b N(25, 2°), ESS fraction 0.67; 300 weighted draws, trial potential rebuilt per draw;
`figures/osarg_zhang2024_sormani22_bar_strength_profile_phib25pm2.png`):
- **Posterior:** |Ω_b| 33.1 (26.5–39.1), φ_b 24.4 (22.4–26.4), S 1.03 (0.80–1.27), bar_frac 0.97 (0.65–1.29).
- **Negative densities:** 13 of 300 draws (4%; all bar_frac ≥ 1.24, with S < 1) have negative midplane density
  somewhere. They are unphysical and left out; at S = 1, no bar_frac up to 1.5 goes negative.
- **Profile against the published bar:**
  - The median follows the published Sormani+22 bar: peak 0.62 at 0.7 kpc against 0.68.
  - Peak A2/A0 is 0.745 (0.49–0.99), at R 0.9 (0.7–2.1) kpc.
  - Half-peak radius beyond the peak: 3.1 (2.3–3.9) kpc, against 3.86 published.
  - The published bar's secondary bump at 2.7–3 kpc (0.52) lies above the median (0.40) but inside the 68% band.
- The 95% band exceeds 1 near 2 kpc for compressed strong bars (S < 1). With the factor-2 normalisation, A2/A0 > 1
  is possible for a strongly elongated, non-negative density.

**5. Why — gradients of the predictions** (`fisher_gradients_by_family.py`; at S = bar_frac = 1, the star set's φ_b,
Ω_ref 26 for the t7 rotation curve and 32.5 for the Milky Way's; central differences Ω_b ±10%, φ_b ±3°, S ±0.15,
bar_frac ±0.25; 4 Gyr, 75-phase libraries; whitened with each star set's data covariance;
`results/fisher_gradients_by_family.json`).

| cell (stars in family) | change for one step: Ω / φ / S / f | noise of a difference | cos(Ω, f) | cos(S, f) | Fisher corr Ω–S / Ω–f / φ–f | Fisher sd Ω, S, f |
|---|---|---|---|---|---|---|
| t7 in t7 | 1.52 / 0.32 / 0.83 / 0.61 | 0.59 | −0.60 | +0.57 | +0.16 / +0.47 / +0.05 | 10.3%, 0.20, 0.45 |
| OSARG in t7 | 1.69 / 0.35 / 0.60 / 0.84 | 1.02 | −0.19 | +0.51 | +0.09 / +0.12 / +0.04 | 7.9%, 0.23, 0.32 |
| OSARG in t7 rotation curve + Milky Way bar | 1.41 / 0.30 / 0.94 / 0.91 | 0.81 | −0.23 | +0.59 | +0.25 / +0.04 / −0.01 | 9.0%, 0.20, 0.33 |
| OSARG in Sormani+22 | 0.61 / 0.22 / 0.42 / 0.45 | 0.63 | −0.25 | +0.46 | −0.07 / +0.25 / +0.01 | 13.2%, 0.26, 0.43 |
| steady-state mock in Hunter+24 | 0.42 / 0.16 / 0.32 / 0.38 | 0.65 | −0.28 | +0.44 | −0.02 / +0.26 / +0.01 | 16.1%, 0.30, 0.47 |
| OSARG in Milky Way rotation curve + t7 bar | 0.57 / 0.23 / 0.38 / 0.52 | 0.69 | −0.28 | +0.37 | −0.11 / +0.30 / +0.05 | 13.9%, 0.26, 0.39 |

- **The pattern speed follows the rotation curve.** A ±10% step changes the prediction by 1.4–1.7 (tempered) with the
  t7 rotation curve, whatever the stars or bar, and by 0.42–0.61 with the Milky Way's. That gives a local Ω_b sd of
  13–16% against 8–10%. This confirms the hybrids of the morning.
- **There is no LOCAL φ_b–bar_frac degeneracy in any family,** the mocks' own included (Fisher corr ≤ 0.05).
  Caveat: ±3° in φ_b changes the prediction by only 0.16–0.35, below the library noise of a difference (0.6–1.0), so
  the φ_b gradient is noise-dominated. Noise also biases every cosine toward 0, more so for the weaker Milky Way
  gradients.
- **The mocks' posterior φ_b–bar_frac correlation comes with a φ_b BIAS.** φ_b posterior medians minus the truth:
  N-body −5.1° (−2.1 … −9.6), Auriga −6.5° (−1.4 … −10.5), t7 variants −4.3°. Across the 25 mocks, the lower φ_b,
  the lower bar_frac (Spearman +0.70, p < 0.001). The φ_b prior pulls φ_b back and bar_frac with it: a bias
  correction (section 2).
- **The steady-state mock, an exact equilibrium of its family, has no φ_b bias** (−0.5°), so the prior has nothing to
  correct. That the mocks' bias comes from their snapshots not being steady states of their trial families is
  consistent with this one case but not established.
- **Bar length and strength are locally ~30% less constrained** with the Milky Way rotation curve (S sd 0.26–0.30
  against 0.20–0.23), matching the posteriors.
- **Ω_b–bar_frac:** the Ω_b gradient partly aligns with bar_frac's in every family (cos −0.19 to −0.60). Where the
  Ω_b signal is strong this does not matter; where it is weak (Milky Way) it appears as a posterior Ω_b–bar_frac
  correlation (Fisher +0.25–0.30; posterior +0.23–0.41).
- **Ω_b–S:** the posterior correlation (+0.30–0.41) does not appear locally (Fisher −0.11 to −0.02). It comes from the
  posterior's broad extent over Ω_b 24–40 (e.g. the Ω_b ~ 38 region prefers S ~ 1.15).

**Summary for the user's question.**
- In the mocks, "a φ_b prior constrains the bar" was mostly the prior removing a φ_b bias and the bar_frac bias that
  follows it; widths changed by 10–20%.
- The Milky Way family has no such bias to remove.
- Its bar shape is only ~30% less constrained than the mocks'.
- What really differs is the pattern speed, through the rotation curve.


## 2026-11-25 — Is the weak Milky Way pattern-speed signal an integration-time effect? No

User: the libraries use 0.25–1 Gyr in every potential; if Milky Way stars complete fewer orbits or bar passages in that
window, the library might not yet show the pattern-speed differences.

**1. Orbit counts in the window** (`count_orbits_in_library_window.py`; 3,000 random stars per case, 1 Gyr at 1 Myr,
reference bar; `results/orbit_counts_in_library_window.csv`). Median revolutions relative to the bar in 0.25–1 Gyr (each
is two bar passages), and radial oscillations:

| mean R | Milky Way family (OSARG in Sormani+22 / steady-state mock in Hunter+24) | t7 family (t7 stars / OSARG stars) |
|---|---|---|
| 0–2 kpc | 8.1 / 8.3 revolutions; 26–27 oscillations | 14.1 / 15.3; 38–41 |
| 2–4 kpc | 4.0 / 4.1; 12–13 | 6.6 / 6.4; 15 |
| 4–6 kpc | 1.3 / 1.4; 8 | 2.4 / 2.3; 7 |
| 6–8 kpc (not fitted) | 0.2 (87–91% not circulating: near corotation at ~7 kpc) | 0.8 (16–20%) |

- **The premise holds.** In the Milky Way potential stars pass the bar about half as often in the window (at
  4–6 kpc: ~3 passages against ~5). It is set by the potential: OSARG's stars in t7's family circulate as fast as
  t7's own.

**2. But a 4× longer window does not raise the signal, in either family** (`library_noise_floor_test.py --cells
t7cov:nbody`, the same variants as 2026-11-24; `results/library_noise_floor_t7cov_nbody.npz`). Change of the
prediction D (tempered) at −30 / −20 / +20 / +40%, and what lies above the noise floor at −20 / +40%:

| cell | 1 Gyr, 15 phases (pipeline) | above floor | 4 Gyr, 75 phases | above floor | χ²/N at ref, 1 → 4 Gyr |
|---|---|---|---|---|---|
| t7 stars, t7 family | 26.1 / 12.7 / 6.5 / 10.8 (floor 2.18) | 10.5 / 8.6 | 22.0 / 9.6 / 3.9 / 8.1 (floor 0.68) | 8.9 / 7.4 | 1.825 → 1.616 |
| steady-state mock, Milky Way | 5.7 / 4.5 / 4.9 / 6.5 (floor 2.47) | 2.1 / 4.1 | 3.7 / 2.3 / 1.6 / 3.3 (floor 0.65) | 1.6 / 2.6 | 1.388 → 1.233 |
| OSARG, Milky Way | 8.2 / 5.8 / 5.7 / 6.9 (floor 2.68) | 3.1 / 4.2 | 5.5 / 2.8 / 1.8 / 3.7 (floor 0.67) | 2.1 / 3.1 | 1.740 → 1.574 |

- **Five times the phases and four times the bar passages leave each family's pattern-speed signal the same.** The
  1 Gyr library already represents the time-averaged response, in both families.
- **The gap between the families persists and sharpens once the noise is removed:** above the floor at −20%,
  t7 8.9 against 1.6–2.1 (×4–5); at +40%, 7.4 against 2.6–3.1 (×2.4–2.8).
- **What the longer window does improve is the fit** (χ²/N −0.15 to −0.21 in all three), so 1 Gyr libraries are not
  fully phase mixed. More phases within 1 Gyr (25 Myr cadence) do not do this.
- **Conclusion:** fewer bar passages per Gyr is a property of the Milky Way potential, but it is not why its
  kinematics respond weakly to Ω_b. The time-averaged response itself is weaker, as the rotation-curve hybrids
  showed.


## 2026-11-25 — How a rotation curve sets the pattern-speed sensitivity: the resonance denominator

**User:** could it matter that stars at different radii complete different numbers of orbits (fix the number of periods
per star and reweight)? Otherwise, how can the rotation curve's shape affect χ² at all?

**Reweighting by periods.** The library samples each orbit equally in time and gives every orbit the same total weight
(1/τ per orbit, whatever its number of snapshots). Different numbers of completed periods therefore change only the
Monte Carlo noise of each orbit's contribution, not its expectation; a fixed-number-of-periods scheme converges to the
same time average. The 4 Gyr test (2026-11-25) already gives every star in the fitted region several bar revolutions
(~6.5 at 4–6 kpc in the Milky Way potential), and the pattern-speed signal did not change. Not run separately.

**The mechanism** (`linear_response_sensitivity.py`; rotation curves only, no stars, no integration;
`results/linear_response_sensitivity.csv`):
- **The response.** A near-circular orbit forced by an m = 2 bar responds ∝ 1/D, with D = κ² − 4(Ω − Ω_b)², which is
  0 at the Lindblad resonances.
- **Its sensitivity to the pattern speed** is s(R) = |d ln(1/D) / d ln Ω_b| = |8 Ω_b (Ω − Ω_b) / D|. It is large near
  a resonance and small far from one.

| family (Ω_b) | ILR | s at R = 2 / 3 / 3.5 / 4 / 5 kpc | median s, 2–6 kpc | 2–6 kpc with s > 5 | Q_T·s peak |
|---|---|---|---|---|---|
| t7 N-body (26.0) | 3.40 kpc | 1.5 / 5.9 / 32 / 4.8 / 1.8 | 2.6 | 26% | 3.7 at 3.5 kpc |
| Sormani+22 (32.5) | 1.84 kpc | 17 / 1.5 / 1.2 / 1.0 / 0.7 | 1.0 | 6% | 4.8 at 2.0 kpc |
| Hunter+24 (32.5) | 1.50 kpc | 5.9 / 1.5 / 1.3 / 1.1 / 0.8 | 1.1 | 2% | at 1.5 kpc |

- **Where the sensitive zone falls.** The rotation curve sets where Ω − κ/2 meets Ω_b. In the N-body potential (v_c
  peaked at 1 kpc, falling) this ILR lies at 3.4 kpc, in the middle of the fitted disc. A ±10–20% change of Ω_b moves
  it through densely populated rings, where the response is 2–30× more sensitive than elsewhere.
- **In the Milky Way potentials** (rising v_c) the ILR sits at 1.5–1.8 kpc, inside the hot central region, where
  epicyclic theory and resonant trapping are diluted by σ ~ 105–120 km/s and distance errors are largest. The whole
  2.5–6 kpc band is non-resonant: s ≈ 0.4–2.5.
- **This is how the rotation curve reaches χ².** It decides how far the fitted stars sit from a resonance, hence how
  much their time-averaged orbits change when Ω_b changes. That is independent of integration time, consistent with
  the 4 Gyr test.
- Linear theory is only indicative near resonances (it diverges where orbits are actually trapped), but it reproduces
  the ordering measured directly: the hybrid with t7's rotation curve responds like t7's family, the hybrid with the
  Milky Way's like the Milky Way family.


## 2026-11-25 — Decision: temperature T1 (= σ₁, per grid); and how much of the Ω_b width is the unconstrained bar

**Decision (user).** The temperature is T1 = σ₁: the std of χ² − χ²(best run) over tiny random perturbations at the
best fit, measured for each Fourier grid (`chi2_jitter_per_grid.py`). σ₂ (between two perturbed runs, ≈ √2 T1) is no
longer used.
- T1 per grid, OSARG in Sormani+22: current 0.3 kpc / 3 layers 32.1; 0.5 kpc / 2 layers 22.6; 0.5 kpc |z| < 2 13.8;
  1 kpc |z| < 2 9.7; 0.5 kpc |z| < 3 14.9; 0.3 kpc |z| < 2 15.4.
- Steady-state mock: current 25.2; 0.3 kpc |z| < 2 10.7.

**Is the weak Ω_b mainly the unconstrained bar strength? (user)** `bar_strength_prior_effect.py`: posteriors at T1,
importance-weighted with priors on bar_frac and S (1 ± 0.1, the published bar; the truth for the mock) and φ_b
(25 ± 2°); `results/bar_strength_prior_effect.csv`.

| case | grid | no prior | bar_frac ±0.1 | S ±0.1 | both | both + φ_b |
|---|---|---|---|---|---|---|
| OSARG, Sormani+22 | current | 32.09 (26.91–39.30), 38.6% | 36.0% | 38.7% | 31.58 (27.88–39.21), 35.9% | 35.9% |
| OSARG, Sormani+22 | 0.3 kpc, \|z\| < 2 | 32.14 (28.15–37.81), 30.1% | 28.8% | 28.8% | 30.63 (28.30–35.60), 23.8% | 25.2% |
| steady-state mock (truth 32.5) | current | 31.43 (23.52–36.14), 40.1%, −3.3% | 35.5% | 35.2% | 33.32 (30.28–36.90), 19.9%, +2.5% | 20.3% |
| steady-state mock | 0.3 kpc, \|z\| < 2 | 32.92 (26.07–36.01), 30.2%, +1.3% | 22.7% | 20.2% | 34.23 (31.75–36.96), 15.2%, +5.3% | 14.8% |

- **Yes for the mock:** fixing the bar's length and strength to ±10% halves the Ω_b width, and the truth stays inside.
- **Partly for OSARG:** 30% → 24% on the single-layer grid, 39% → 36% on the current one. The real data constrain
  less even with the bar fixed.
- **The φ_b prior adds nothing,** as expected from the degeneracy analysis.
- **Ways to constrain the bar strength (proposed, not run):**
  1. Literature priors on the bar's length and mass (the Sormani+22 / Portail+17 bar is itself a fit to star counts).
  2. Extra kinematic terms from the saved libraries (all six fields, the dispersions' m = 0, the vertical terms), each
     scheme at its own T1.
  3. Use the tracers' m = 2 density structure, which the empirical selection function (sfratio) now absorbs.


## 2026-11-25 — Radial rings refined around the Milky Way ILR: no gain from resolving the ILR; all grids at T1

**Question (user).** Would finer rings near the Milky Way's ILR (1.5–1.8 kpc), e.g. a geometric grid in R, constrain
Ω_b better?

**Schemes.** All have one |z| < 2 layer and were scored on the saved trajectories (no new integrations;
`run_grid_tests_radial.sh`, `RING_SCHEMES` in `test1_nbody_qmc_focused_fourier_stars.py`):
- `geo20`: 20 geometric rings 0.2–6 kpc, ratio 1.20. Ten rings inside 1 kpc, ~0.3 kpc at 1.6 kpc, only two rings over
  4.2–6 kpc.
- `geo32`: 32 rings, ratio 1.115; 0.17 kpc wide at 1.6 kpc.
- `ilr01`: 0.1 kpc rings over 1.2–2.4 kpc, 0.3 kpc elsewhere.

T1 per scheme from `chi2_jitter_per_grid.py --only-schemes`. All nine grids were compared at their own T1 with
`compare_grid_strategies.py`, now at T1 (`results/<run>/grid_strategies.csv`).

| grid | OSARG (Sormani+22): T1, χ²/N | OSARG Ω_b, width | mock (truth 32.5): T1, χ²/N | mock Ω_b, width, bias |
|---|---|---|---|---|
| current: 0.3 kpc, 3 layers | 32.1, 1.567 | 32.09 (26.91–39.30), 38.6% | 25.2, 1.363 | 31.43 (23.53–36.14), 40.1%, −3.3% |
| 0.5 kpc, 2 layers | 22.6, 1.790 | 30.96 (27.47–36.87), 30.4% | 14.8, 1.353 | 32.55 (24.73–35.73), 33.8%, +0.2% |
| 0.5 kpc, \|z\| < 2 | 13.8, 1.851 | 31.31 (28.20–37.30), 29.0% | 10.5, 1.393 | 33.11 (27.15–36.01), 26.8%, +1.9% |
| 1 kpc, \|z\| < 2 | 9.7, 2.602 | 30.76 (28.23–36.02), 25.3% | 9.0, 1.654 | 33.34 (27.10–35.91), 26.4%, +2.6% |
| 0.5 kpc, \|z\| < 3 | 14.9, 1.919 | 31.20 (27.86–36.84), 28.8% | 9.8, 1.366 | 33.14 (26.51–36.09), 28.9%, +2.0% |
| 0.3 kpc, \|z\| < 2 | 15.4, 1.579 | 32.15 (28.15–37.81), 30.1% | 10.7, 1.291 | 32.92 (26.08–36.01), 30.2%, +1.3% |
| **geo20, \|z\| < 2** | 11.6, 1.624 | **30.53 (28.10–36.07), 26.1%** | 10.6, 1.282 | **33.37 (28.68–36.03), 22.0%, +2.7%** |
| geo32, \|z\| < 2 | 13.4, 1.413 | 31.37 (28.15–36.70), 27.3% | 14.0, 1.305 | 32.79 (25.95–36.33), 31.6%, +0.9% |
| ilr01, \|z\| < 2 | 17.7, 1.475 | 31.35 (27.88–37.04), 29.2% | 12.2, 1.237 | 32.93 (26.75–36.33), 29.1%, +1.3% |

The truth is inside the 16–84% interval for every grid. S and bar_frac barely change across grids:
- OSARG: S 1.03–1.06, ±~0.19; bar_frac 1.05–1.12, ±~0.29;
- mock: S 0.87–1.01, bar_frac 0.81–0.89.

**Findings.**
- **Resolving the ILR does not help.** At 1.6 kpc, `ilr01` (0.1 kpc rings) and `geo32` (0.17 kpc) give 29.2% /
  27.3% for OSARG and 29.1% / 31.6% for the mock. The 0.3 kpc rings give 30.1% / 30.2%.
  - So finer rings there add terms (476 vs 340) and jitter without adding pattern-speed signal.
  - This is consistent with the ~0.8 kpc distance smearing at the Galactic centre (9.6% errors), though that is not
    tested separately.
- **geo20 is the narrowest of the grids that keep the fit:** OSARG 26.1%, mock 22.0% (truth inside, +2.7%).
  - It has the same ring width as linear 0.3 kpc at 1.6 kpc but differs at both ends: finer inside 1 kpc, coarser at
    4–6 kpc. This test cannot say which end gives the gain.
  - The gain over 0.3 kpc |z| < 2 is 4 points on OSARG and 8 on the mock. The run-to-run uncertainty of a posterior
    width has not been measured, so a 4-point difference may not be significant.
- **The 1 kpc grid** is as narrow on OSARG (25.3%) but fits much worse: χ²/N 2.60 for OSARG, 1.65 for the mock
  against 1.24–1.39 for the other single-layer grids.
- **The posteriors keep their shape.**
  - OSARG keeps a shoulder at 35–39 on every grid; it is most visible for geo32, ilr01 and 0.3 kpc |z| < 2.
  - The steady-state mock has a secondary bump at 23–26 on every grid, strongest on the current grid. So in the
    Milky Way family a secondary mode also appears in a mock with a known single truth.

Figures (each grid at its own T1):
- `figures/osarg_zhang2024_sormani22_pattern_speed_posterior_by_grid.png`
- `figures/mw_hunter24_mock_from_osarg_ics_pattern_speed_posterior_by_grid.png`

**All four posteriors per grid, with each grid's design drawn to scale** (user request; `plot_posteriors_by_grid.py`).
- **Samples:** `compare_grid_strategies.py` now saves them to `results/<run>/grid_strategies_chains.npz` (not in git).
  A rerun reproduced every printed number exactly.
- **Figures:**
  - `figures/osarg_zhang2024_sormani22_all_posteriors_by_grid_design.png`
  - `figures/mw_hunter24_mock_from_osarg_ics_all_posteriors_by_grid_design.png`

What the four columns show:
- **φ_b, mock (truth 25°):** flat across the whole prior box 20–30° on every grid, e.g. 25.1 (21.4–28.6) on the
  current grid. The kinematics carry no bar-angle information in the Milky Way family.
- **φ_b, OSARG:** piled against the lower edge of the box (20°) on every grid. The median is 21.7–23.5 with the 16th
  percentile at 20.5–20.9. Given the mock, this is a preference of the data (or of a model mismatch), and the box
  truncates it. Widening the box below 20° needs new library integrations; not run.
- **bar_frac, mock (truth 1):** leans low on every grid, median 0.81–0.89 with mass up to the 0.5 edge. The truth is
  inside the 16–84% interval, near its top.
- **bar_frac, OSARG:** broad, 1.05–1.12 (0.71–1.38), with mass up to the 1.5 edge.
- **S:** about ±0.2 everywhere: OSARG 1.03–1.06; mock 0.87–1.01.
- **|Ω_b|:** as in the table above, including the OSARG shoulder at 35–39 and the mock's secondary bump at 23–26.

**Corner plots, one per grid** (user request; `plot_corner_by_grid.py`, from the same T1 samples).
- **Folders:** `figures/corner_plots_by_grid/osarg_zhang2024_sormani22/` and
  `figures/corner_plots_by_grid/mw_hunter24_mock_from_osarg_ics/`.
- **Files:** `01_current_default_0.3kpc_rings_3_layers.png` … `09_0.1kpc_rings_at_ILR_one_layer_z2.png`.
- **Layout:** every corner is drawn on the full prior box, so all grids share axes. The empty corner carries the grid's
  name, its design, N_data, T1, χ²/N, the |Ω_b| width and a to-scale drawing of the grid. Truths are in orange for the
  mock.

**The secondary Ω_b modes are bar-strength degeneracies, on every grid** (median S and bar_frac inside and outside
each mode, from the same samples):
- **Mock, mode Ω_b < 28:** 15–36% of the posterior (36% on the current grid, 15% on geo20). In it the bar is short and
  weak: S 0.71–0.81, bar_frac 0.64–0.69. The main mode has S 0.94–1.05, bar_frac 0.86–0.94 (truth 1, 1).
- **OSARG, mode Ω_b > 34.5:** 22–38% of the posterior. In it the bar is long and strong: S 1.12–1.20, bar_frac
  1.17–1.32. The main mode has S 0.96–1.03, bar_frac 0.96–1.03.
- **So the shoulder and the bump are where a different bar (length and amplitude together) trades against the pattern
  speed.** In the Milky Way family a faster pattern pairs with a bigger, stronger bar. Constraining the bar's length
  and amplitude should remove these modes. This is consistent with the ±10% bar prior test, which halved the mock's
  Ω_b width.


## 2026-11-25 — Decision (user): working rules recorded in CLAUDE.md; catch-up after every compaction

**User:** catch up by re-reading the transcript, the Markdown files and the scripts. Results are recorded in
PROGRESS.md. Never claim anything without evidence (numbers or figures), and show it every time; guesses and hypotheses
are fine if labelled clearly. Record these as the project's rules, and redo the catch-up after every compaction.

**Rules.** `CLAUDE.md` (new, repo root; loaded by Claude Code at every session start and after compaction):
1. evidence;
2. PROGRESS.md bookkeeping;
3. the catch-up procedure;
4. deliver what was asked (e.g. a "corner plot" is a full corner plot);
5. the standing technical decisions: astro312, spherical halo, Sormani+22, scheme B / sfratio / K = 10 / 50 Myr, T1
   per grid, and the bar strength and length as goals.

**Catch-up tooling.**
- `scripts/extract_user_messages.py <transcript.jsonl> [--since-last-compaction]` prints every user message with
  timestamps and compaction marks.
- The catch-up done now: 179 user messages and 5 compactions (2026-10-27, 10-28, 11-06, 11-21, 11-25) in the
  210 MB transcript. Also re-read: README.md, PIPELINE.md, PROGRESS.md (conventions, the 2026-11-05 pipeline entry,
  the mock-suite results and every entry since 2026-11-11), and the docstrings of all 165 scripts.
- A local SessionStart hook (matcher `compact`; `.claude/settings.local.json` → `.claude/hooks/catch_up_after_compact.py`)
  injects the procedure after every compaction. It is gitignored because it is personal, so it does not fire for the
  cluster agents. Pipe-tested: exit 0, valid SessionStart output, the transcript path filled in.

**Stale records found during the catch-up.**
- `PIPELINE.md` describes the 2026-10-29 state: √(2N) tempering, and no library selection weighting. It is not yet
  updated to the 2026-11-05 configuration or to T1.
- `chi2_jitter_per_grid.py`'s docstring still said T = σ₂; corrected (code unchanged).
- `plot_bar_strength_profile_osarg.py` (the OSARG A2/A0 profile) still uses σ₂ and the default grid. It is already
  listed under next steps to redo at T1.


## 2026-11-25 — Decision (user): back to Hunter+24; a wider bar box; the low-Ω_b / weak-bar tail examined (RUNNING)

**Decisions (user).**
- **The Milky Way family is Hunter+24 again** (galaxy `mw`); Sormani+22 is kept for comparison.
  - The user's reason: its posteriors look better apart from a small tail at low bar strength and low pattern speed.
  - Note for the record: the corner plots showing that shape are the steady-state mock in Hunter+24
    (`figures/corner_plots_by_grid/mw_hunter24_mock_from_osarg_ics/`). For the OSARG data on the default grid,
    Hunter+24 has been the wider of the two: at √(2N) 43% against 38% for Sormani+22; at σ₁ 41% against 38%.
- **Wider prior box for bar_frac and S,** because the posterior is cut by the box edges:
  - **bar_frac 0.1–2.0, S 0.4–1.7;** Ω_b (15–45) and φ_b (20–30) unchanged;
  - OSARG in Hunter+24 only;
  - all bulky output on the portable drive.
- **New grid:** geometric 20 rings with two 1 kpc layers (|z| 0–1, 1–2): `set_grid(0.3, 2, 1, "geo20")`, tag
  `_geo20_z2`.
- **Open questions (user), not yet worked on:**
  1. why the ILR/CR ratio, i.e. the rotation curve, sets the constraining power;
  2. why the bar strength cannot be constrained here as it is in the simulations.

**Evidence for the box change** (posterior at T1, default grid):
- **bar_frac:** for OSARG (both families), the density at the 1.5 edge equals the peak density; 16–17% of the chain
  lies in the top tenth of the box, against 10% for a flat prior.
- **φ_b:** for OSARG, 20% of the chain lies within 1° of the 20° edge (the mock: 12%, i.e. flat).
- **The mock:** density at the 0.5 edge is 0.84 of the peak for bar_frac and 0.53 for S.

**Physical check** of the wider box (fraction of the midplane with negative density, and peak A2/A0, Hunter+24
family; `bar_aligned_potential(f, S, "mw").density`):
- None at S ≥ 1 up to bar_frac 2.5. At S = 1, bar_frac 2.0, the peak A2/A0 is 0.83.
- Negative density appears only for short bars: S 0.4 with bar_frac ≥ 1.25 (0.2–3.9% of the grid at bar_frac
  1.25–2.0), and S 0.7 with bar_frac ≥ 2.0 (0.6%).
- Such draws are to be screened out after the fact, as for the A2/A0 profile.

**The wide-box design** (`make_sobol_design.py --from-run`, new mode):
- `results/osarg_zhang2024_mw_hunter24_widebar/design.csv`, 1,374 points: the old 384 (idx 0–383, unchanged) plus
  990 new ones from 1,379 scrambled Sobol draws (seed 2043) that fall outside the old box.
- Point density is kept: 318 against 317 per unit ln S × ln bar_frac. With the prior log-uniform, 741 of the new
  points have bar_frac < 0.5, 132 have bar_frac > 1.5, 212 have S < 0.5 and 119 have S > 1.5.
- **Outputs on the drive:**
  `/Volumes/USB/hanyuan/projects/mira_dynamics_dr4/Mira_dynamical_modelling_dr4/runs/osarg_zhang2024_mw_hunter24_widebar/`.
  The 384 finished points (trajectories, fourier and sfratio files) were copied in and checked (1,152 files,
  5.43 GB, 0 md5 mismatches), so they are not recomputed.
- **Chain** (unattended, launched 13:21; log `logs/widebar_chain.log` in that folder):
  1. the OSARG bimodality test;
  2. `RUN=osarg_zhang2024_mw_hunter24_widebar run_osarg_mw_local.sh` (search, sfratio re-score, emulator);
  3. the geo20 grids (one and two layers);
  4. T1 per grid at the new best point (`chi2_jitter_per_grid.py --case osarg_h24w`);
  5. `compare_grid_strategies.py`.
- Expected about 3 h after the current jobs.

**Is the low-Ω_b / weak-bar part real?** (`bimodality_spatial_origin.py`; RUNNING)
- **What it does.** Finds the emulator maximum in a low-Ω_b window and in the rest, at T1, and says whether each is
  interior (a separate mode) or on the window edge (a tail). Then integrates 12 replicate runs at each point (the
  point plus 11 tiny perturbations), plus the truth for the mock. Each run is scored as the pipeline on three grids
  (default, geo20 one layer, geo20 two layers). Every block's χ² is split exactly into fields
  (χ²_block = Σ_t h d_t (C⁻¹d)_t), which gives Δχ² per (R band, |z| layer) and per field, with errors.
- **First output, the steady-state mock (truth 32.5, 25, 1, 1), default grid, T1 = 25.2.** 36% of the chain lies
  below Ω_b = 28, where S is 0.71 and bar_frac 0.69 (rest: 0.94 and 0.88). The emulator has two separate maxima:
  - low: Ω_b 23.95, φ_b 20.00, S 1.129, bar_frac 0.500 (logL −0.14);
  - main: Ω_b 33.71, φ_b 30.00, S 1.151, bar_frac 0.798 (logL −0.33).
  The low maximum sits ON the bar_frac = 0.5 box edge (and φ_b on an edge), so the false mode leans out of the old
  box. Widening the box may strengthen it rather than remove it.
- **OSARG in Hunter+24, default grid, T1 = σ₁ = 29.3** (no new runs): Ω_b 30.00 (24.56–36.92), φ_b 22.92, S 0.99
  (0.80–1.19), bar_frac 1.06 (0.73–1.35).
  - 29% of the chain lies below Ω_b = 27, with S 0.89 and bar_frac 0.81 (rest: 1.02 and 1.15); a shoulder at 36–39.
  - Best evaluated χ² per 2.5 km/s/kpc bin (15 → 45), in T1 above the best: 10.8 7.4 5.0 2.7 0.7 3.4 0.0 1.0 3.8 2.8
    4.2 7.8. Each bin minimum carries about ±1 T1 of jitter, so this alone does not settle it.


## 2026-11-25 (afternoon) — Decision (user): back to Sormani+22; Hunter+24 work stopped; what the stopped work left

**Decision (user).** The Milky Way family is **Sormani+22** again. The user had mistaken the corner-plot folder of
the steady-state mock (a Hunter+24 equilibrium) for OSARG-in-Hunter+24. All Hunter+24 jobs were stopped at 13:33.

**What finished before the stop** (kept as results):
- OSARG in Hunter+24, re-scored on geo20 |z| < 2 (`_geo20_z2_dz2`) and on geo20 with layers 0–1, 1–2 (`_geo20_z2`).
  The columns are merged into `results/osarg_zhang2024_mw_hunter24/evals.csv`. No T1 was measured for them.
- The steady-state mock, re-scored on `_geo20_z2` (merged). It was stopped at its pipeline-emulator step, which does
  not affect the merged χ².
- The direct second-mode test on the steady-state mock (below).

**Stopped before it started:**
- the OSARG-in-Hunter+24 second-mode test;
- the T1 jitter of OSARG in Hunter+24 per grid;
- the Hunter+24 wide-bar-box search. Its design (`results/osarg_zhang2024_mw_hunter24_widebar/`) and a verified
  5.43 GB copy of the 384 finished points (`…/runs/osarg_zhang2024_mw_hunter24_widebar/` on the drive) remain,
  unused; delete on request.

**Finished result: the steady-state mock's false low-Ω_b mode is real in χ², and on the default grid it is carried by
the sparse |z| 2–3 kpc layer** (`bimodality_spatial_origin.py --case h24mock --split 28`; 12 replicate runs per
point; `results/bimodality_origin_h24mock.{json,npz}`; figure `figures/bimodality_spatial_origin_h24mock.png`).
- **The points:**
  - low mode (emulator max below 28): Ω_b 23.95, φ_b 20.0, S 1.13, bar_frac 0.50 (both on box edges);
  - main mode: Ω_b 33.71, φ_b 30.0 (edge), S 1.15, bar_frac 0.80;
  - truth: 32.5, 25, 1, 1.

| grid | χ² main / low / truth (mean ± s.e.) | low − main | main − truth |
|---|---|---|---|
| default (T1 25.2) | 1133.3 ± 10.4 / 1139.3 ± 8.7 / 1174.5 ± 11.0 | **+6.0 ± 13.6 (+0.24 T1)** | −41.2 ± 15.1 (−1.63 T1) |
| geo20, \|z\| < 2 (T1 10.6) | 414.9 ± 2.6 / 439.8 ± 2.1 / 432.0 ± 2.9 | **+25.0 ± 3.3 (+2.35 T1)** | −17.2 ± 3.9 (−1.61 T1) |
| geo20, \|z\| 0–1, 1–2 (T1 not measured) | 750.9 ± 3.2 / 786.8 ± 4.3 / 788.5 ± 5.8 | **+35.9 ± 5.4** | −37.7 ± 6.6 |

- **Not an emulator artefact.** On the default grid the true χ² of the false mode equals the main mode's
  (+6 ± 14).
- **Where it comes from, default grid** (Δχ² low − main per R band and layer; negative = prefers the false mode):
  - The |z| 2–3 layer at R 3–6 kpc gives −16.7 ± 2.7 and −18.5 ± 9.0.
  - The inner disc (R < 2, |z| < 1) gives −1.4 and −3.0.
  - Against them, R 2–3 at |z| 1–2 gives +20.1 ± 2.5 and R 4–6 at |z| < 1 gives +11.2 ± 4.6.
  - By field: σ_R² −18.1 favours the false mode; σ_φ² +18.7 and ⟨v_φ⟩ +7.1 favour the main mode.
- **Without the |z| 2–3 layer the false mode is disfavoured.** Removing those blocks from the default-grid sum gives
  +38 (arithmetic on the table above). The geo20 grids, which have no |z| > 2 data, give +25 ± 3 and +36 ± 5.
  - Hypothesis, untested: the |z| 2–3 blocks are sparse (often < 50 stars for OSARG, where most are dropped), so
    their 17-term bootstrap covariances are poorly estimated. That is the known sparse-block problem (χ²/N 1.25 at
    |z| 1–2).
- **The data prefer the main mode over the truth** by 1.6 T1 on every grid. Almost all of it is ⟨v_φ⟩ at R 4–6 kpc,
  |z| < 1 (−43 ± 7 default, −19 ± 3 and −39 ± 4 on the geo20 grids).
  - Hypothesis, untested: the library re-observes stars that already carry their observed distance error (double
    smearing), which changes its ⟨v_φ⟩ in the outer disc relative to the data. The 2026-11-22 entry measured that
    re-drawn libraries score χ²/N 1.70 against 1.57.

**Running (Sormani+22), unattended from 13:35.** Bulky outputs on the drive under
`…/runs/osarg_zhang2024_sormani22_widebar/`; log `logs/s22_chain.log`. Steps:
1. geo20 with layers 0–1, 1–2 on `osarg_zhang2024_sormani22`;
2. T1 for the radial schemes (existing jitter trajectories);
3. the grid comparison at T1;
4. the second-mode test on OSARG in Sormani+22: the high-Ω_b shoulder, `--split 34.5 --second high`;
5. the wide-bar-box run `osarg_zhang2024_sormani22_widebar`: bar_frac 0.1–2.0, S 0.4–1.7; the same 1,374-point
   design (identical to the abandoned Hunter+24 one). The 384 finished Sormani+22 points (traj, fourier, sfratio,
   geo20 one-layer) were copied to the drive and checked (1,536 files, 5.47 GB, 0 md5 mismatches). Then the search,
   the two geo20 grids, T1 per grid at the new best point (`--case osarg_s22w`), and the comparison.


## 2026-11-25 — OSARG in Sormani+22 on the geometric grid with two 1 kpc layers: looser than one layer

User: try the geo20 rings with |z| split into 0–1 and 1–2 kpc (2 kpc felt too coarse). Re-scored from the existing
Sormani+22 library (`run_grid_test_scheme.sh osarg_zhang2024_sormani22 geo20 2 1`); T1 from the 40 jitter
trajectories (`chi2_jitter_per_grid.py --case osarg_s22 --only-schemes`); posterior at T1
(`compare_grid_strategies.py`); corner `figures/corner_plots_by_grid/osarg_zhang2024_sormani22/10_geometric_20_rings_two_layers_z0to1_z1to2.png`.

| grid | N_data | best χ²/N | T1 | Ω_b at T1 | width | S | bar_frac |
|---|---|---|---|---|---|---|---|
| geo20, \|z\| < 2 | 323 | 1.624 | 11.6 | 30.53 (28.10–36.07) | 26.1% | 1.05 (0.88–1.24) | 1.08 (0.80–1.34) |
| geo20, \|z\| 0–1, 1–2 | 544 | 1.667 | 24.8 | 31.87 (28.11–38.24) | 31.8% | 1.04 (0.82–1.26) | 1.08 (0.74–1.35) |

- **Splitting the layer loosens Ω_b** (26 → 32%).
- **The jitter more than doubles** (T1 11.6 → 24.8) for 1.7× the terms, while the separation does not grow.
- **The high-Ω_b side flattens.** Best evaluated χ² per 2.5 bin above the best, in T1, Ω 15 → 45:
  - two layers: 16.9 10.5 7.1 5.1 1.0 0.0 0.6 1.0 0.5 1.2 0.5 5.8;
  - one layer: 30.8 20.7 11.0 9.5 0.6 0.0 1.3 2.9 2.5 2.4 2.9 14.9.
- Hypothesis, untested: the sparse 1–2 kpc blocks add library noise of their own without adding pattern-speed signal,
  as in the mock, where the sparse high-|z| blocks carried the false mode.
- **The one-layer geo20 remains the narrowest grid that keeps the fit.**


## 2026-11-25 (afternoon, Dropbox lockout 13:56–14:34) — Milky Way rotation curves; the ILR explanation withdrawn; a defect in the cluster-built trial families

From ~13:56 the repo was unreadable to every Terminal-launched process: "Operation not permitted", the same as on
2026-11-24 (memory `reference-dropbox-eperm-stale-tcc`). New files could be created, but existing ones could not be
read. Lost: the OSARG-in-Sormani+22 second-peak test (stage 4) and the wide-bar-box run (stages 5–6); they failed at
13:57. Nothing was half-written. Stages 1–3 (geo20 with two layers, its T1, the comparison) had finished and are in
c2f0c98.

### 1. Rotation curves of published Milky Way potentials (user request)

- **Scripts:** `scripts/plot_milky_way_rotation_curves.py` → `figures/milky_way_rotation_curves_and_resonances.png`,
  `results/milky_way_rotation_curves_and_resonances.csv`.
- **Models:**
  - McMillan17, Sormani+22 (Portail17_axi), Hunter+24 (MWPotentialHunter24_axi);
  - two post-2017 Gaia-DR2-based models shipped with AGAMA: Cautun+20 (contracted halo fitted to the Gaia DR2
    rotation curve; arXiv:1911.04557) and gala MilkyWayPotential2022 (disc fitted to the Eilers+2019 circular
    velocities inside ~15 kpc).
- **Resonances at Ω_b = 30.53** (OSARG, Sormani+22, geo20 |z| < 2, T1):

| model | v_c 1 / 2 / 5 / 8.1 / 15 kpc | v_c(2)/v_c(5) | ILR (band 28.1–36.1) | CR |
|---|---|---|---|---|
| McMillan17 | 165 / 196 / 226 / 233 / 227 | 0.865 | 1.11 (0.83–1.29) | 7.63 |
| Sormani+22 | 191 / 194 / 219 / 239 / 219 | 0.884 | 2.01 (1.61–2.17) | 7.80 |
| Hunter+24 | 180 / 196 / 224 / 229 / 216 | 0.875 | 1.67 (1.23–1.89) | 7.50 |
| Cautun+20 | 173 / 197 / 230 / 237 / 219 | 0.859 | 1.37 (1.05–1.56) | 7.78 |
| gala MWP2022 | 153 / 180 / 225 / 229 / 217 | 0.802 | 1.15 (0.99–1.24) | 7.53 |

All five Milky Way models rise in the inner 5 kpc, and their ILR lies at 1.1–2.0 kpc.

### 2. N-body test galaxies against the Milky Way (user request)

- **Script:** `scripts/plot_rotation_curves_mocks_vs_milky_way.py` → `figures/rotation_curves_nbody_mocks_vs_milky_way.png`,
  `results/rotation_curves_nbody_mocks_vs_milky_way.csv`.
- **Curves:** each snapshot's trial-family axisymmetric part (spherical halo + baryons), azimuthally averaged (see 5).
- **The 12 snapshots:** v_c peaks at 255–274 km/s at R ≈ 1–1.5 kpc and falls to 220–228 at 5 kpc;
  v_c(2)/v_c(5) = 1.13–1.19, ILR 1.95–3.48 kpc, ILR/CR 0.36–0.41.
- **The Milky Way models:** 153–191 km/s at 1 kpc, rising to 219–230 at 5 kpc; v_c(2)/v_c(5) 0.80–0.88.
- **Beyond ~4.5 kpc** all agree to ~10 km/s.

### 3. Resonances against the constraint, all 25 simulations (user: "are none of the Auriga Milky-Way-like?")

- **Script:** `scripts/plot_resonances_vs_constraint_simulations_and_milky_way.py` →
  `figures/resonances_vs_pattern_speed_constraint_simulations_and_milky_way.png`.
- **Data:** Auriga ILR and CR from the cluster ground-truth files (tabulated 2026-11-23/24); widths at the √(2N)
  tempering.
- **No simulation reaches the Milky Way's ILR/CR** (0.15–0.26). The lowest Auriga values are Au20 0.28, Au18 0.30,
  Au28 0.30, Au12 0.31 and Au27 0.31.
- **But the ILR radius does not explain the gap.** Au12 1.72, Au10 1.79, Au14 1.85, Au5 1.92, Au26 1.93 and Au22
  1.97 kpc have Sormani+22-like ILRs (2.01) yet widths of 8–22%, against 38–46% for every Milky Way run.
  - Au28 (ILR 2.16, CR 7.10, 0.30) gives 10.5%; Au18 (2.15, 7.19, 0.30) 14.3%; Sormani+22 (2.01, 7.80, 0.26) 38.1%.
- **"The ILR lies outside the fitted disc" is WITHDRAWN as the mechanism.**

### 4. The frequency gap does not explain it either

- **Script:** `scripts/frequency_gap_nbody_vs_milky_way.py` → `results/frequency_gap_nbody_vs_milky_way.csv`.
- **N-body t = 2 against Sormani+22:**
  - ILR 1.95 / 2.01;
  - (Ω − κ/2)/Ω_b at 2–5 kpc: alike;
  - mean gap 0.51 / 0.56; median linear sensitivity 0.91 / 1.09;
  - width 10% / 38%.
- **Over the 12 snapshots,** none of ILR, gap, median s, fraction s > 5 or the v_c slope correlates with the width
  (|Spearman| ≤ 0.30, p ≥ 0.34).
- **The linear epicyclic picture does not separate a 10% galaxy from a 38% one.**

### 5. DEFECT FOUND: the cluster-built N-body "axisymmetric" baryon files are not axisymmetric

| N-body potential files (portable drive) | built | m=2(baryon_axi)/m=2(baryon_full), R 3–5 kpc | m=2(full − axi)/m=2(full) |
|---|---|---|---|
| t = 2, 3, 4, 5.5, 7 | 2026-10-29/30, cluster (copy of 11-02) | **1.000** | **0.000–0.001** |
| t = 2.375, 2.625, 3.375, 3.625, 4.5, 5, 6.25 | 2026-11-21, rebuilt on this laptop | 0.000 | 1.000 |

- The headers of the cluster files say `symmetry=None`. The building code (`potential_family.build_files`, commit
  3215b45) asks AGAMA for `symmetry="axisymmetric"`.
  - Hypothesis, untested: the cluster's older AGAMA (1.0, May 2024, numpy 1.26) ignored that keyword; the laptop
    rebuilds (AGAMA 1.0.156) are correct.
- **Effect on the trial family** (cluster code and files from the drive; m=2/m=0 of F_R at 5 kpc):
  - t = 7 (cluster-built): 0.057, 0.064, 0.082 at bar_frac 0.5, 1.0, 1.5.
  - t = 4.5 (rebuilt): 0.046, 0.092, 0.138.
  - Fitting m2 = c + bar_frac·d gives, for t = 7, **62% of the bar FIXED at the truth and 38% rescaled**, at R = 3,
    4 and 5 kpc alike. In the rebuilt family, 100% is rescaled.
  - The Milky Way `_axi` files are exactly axisymmetric (m = 2 = 0.0000), so their whole bar varies.
- **Hypothesis, to be tested:** if the mock runs used such families, the trial bar was largely pinned to the truth.
  That removes the bar–Ω_b degeneracy that loosens the Milky Way runs, and makes the mocks' bar recovery partly
  circular. It would explain why the mocks constrain Ω_b, and the bar, much better.
- **Unknown:**
  - which files the cluster runs of the other 7 snapshots and the 13 Auriga used (not on this machine);
  - whether the laptop's own `mock/nbody_potential` (used for the 11-24 hybrids, the A2/A0 profiles and the cross
    response) is affected.
- **Correction:** the N-body rotation curves above were first drawn from `dm_spherical + Nbody_baryon_axi` at one
  azimuth, which for the cluster-built files includes the bar. They are now azimuthal averages (the m = 0 parts of
  axi and full agree to 0.003%). Changes are small (t = 2: ILR 1.89 → 1.95, v_c(2)/v_c(5) 1.116 → 1.129).
- **Construction check for the requested hybrid test** (simulation rotation curve rescaled to the Milky Way +
  Sormani+22 bar):
  - bar = Portail17 − Portail17_axi reproduces the published non-axisymmetric force to 1.6e-12 and has zero m = 0;
  - rescaling the N-body axisymmetric part by k² ≈ 0.79 matches Sormani+22's mean v_c over 2–6 kpc (208.1 km/s)
    with the shape unchanged.
  - The hybrid test itself needs the repo (OSARG data, `cross_response_stars_vs_potential.py`) and the Auriga
    potentials from the cluster.

### 6. Queued (watcher started; launches when the repo is readable; memory-capped, RS_WORKERS=4, sequential)

- **A.** The second-peak test on OSARG in Sormani+22 (`--split 34.5 --second high`). Already from its emulator stage:
  the only interior maximum is at Ω_b 37.64 (φ_b on the 20° edge, S 1.16, bar_frac 1.43); the main window's maximum
  sits on the window edge at 34.5.
- **B.** The wide-bar-box run `osarg_zhang2024_sormani22_widebar` (bar_frac 0.1–2.0, S 0.4–1.7; 1,374 points, 990
  new; outputs on the portable drive), geo20 |z| < 2, T1 per grid at the new best point, comparison at T1.
- **C (next, after B; needs code written once the repo is readable).** Re-run the t = 7 mock (12.5%, sfratio, K =
  10, scheme B, focused 257-point design) with a correctly axisymmetrised trial family. Compare Ω_b, S and bar_frac
  with the original cluster run: the direct test of section 5.

### 7. Provenance: the original t = 7 mock run used the defective family

- **The test:** 2,000 of the mock's stars re-integrated at design point 0 (the truth, bar_frac = S = 1), compared
  with that run's saved `traj_000.npy` after 1 Gyr (`/tmp/provenance_check.py`).
  - The drive's cluster code and files: median offset 0.012 kpc (90%: 0.51, chaotic growth). They reproduce the run.
  - The laptop's t = 7 family: median 1.7 kpc. It is a different model.
- **Where the laptop and cluster t = 7 families differ:**
  - the baryon files are byte-identical in size and force (bar orientation identical);
  - the spherical halo is not: the laptop's pulls 24% harder at 1 kpc, 4.7% at 3 kpc and 2% at 5 kpc;
  - and only the cluster's axi baryons are defective.
- **Laptop-built families are correctly axisymmetric** (m = 2 = 0.000): `au18`, `mw`, `nbody` (t = 7), `sormani22`
  and the seven 11-21 rebuilds. So the hybrids, cross-response, Fisher and OSARG analyses on this laptop are clean.
  - The cluster-built t = 2, 3, 4 and 5.5, symlinked into `mock/`, are defective. They enter the 11-21 A2/A0
    profiles of those snapshots.

### 8. The corrected cluster t = 7 family, and the decisive re-run (RUNNING)

- **The family:** galaxy `nbody_clusteraxifix` (`galaxies.py`). Folder
  `mock/nbody_clusteraxifix_potential` → the drive. It is the cluster's t = 7 files with only `bulge_axi`,
  `disc_axi` and `Nbody_baryon_axi` rebuilt by `potential_family.build_files` with this laptop's AGAMA.
- **Checks:**
  - the axi baryons have m = 2 = 0.000 and m = 0 equal to the full baryons to 1e-4;
  - the halo and full baryons are byte-identical to the cluster's;
  - bar_frac 0.5 / 1 / 1.5 gives a bar force m=2/m=0 at 5 kpc of 0.032 / 0.064 / 0.097 (fully proportional;
    identical to the cluster family at bar_frac = 1);
  - the truth-point orbits reproduce the original run's saved trajectory (median 0.011 kpc).
- **Re-run** `test2_t7_sf_12p5pct_clusteraxifix`: the original configuration (12.5% mock, focused 257-point design,
  50 Myr, sfratio, K = 10, scheme B) with only the defect fixed. Then compare Ω_b, S, bar_frac and φ_b with
  `test2_t7_sf_12p5pct`.
  - Chain `chain_C_then_B.sh`: memory-capped, sequential, log on the drive. After it, the Sormani+22 wide-box run (B).


## 2026-11-25 — OSARG in Sormani+22: the second Ω_b peak is real, and it is a tension inside the data

**User:** is the second peak an emulator bug or a genuine bimodality, and if genuine, which part of the OSARG sample
produces it?
- **Script:** `bimodality_spatial_origin.py --case osarg_s22 --split 34.5 --second high --peak-window 28 32`.
  - New option `--peak-window`: adds the posterior's main peak, the T1 chain median in 28 < Ω_b < 32.
- **Method:** 12 replicate runs per point (the point + 11 tiny perturbations), scored as the pipeline on three grids.
  Per-block χ² is split exactly into fields.
- **Outputs:** `results/bimodality_origin_osarg_s22.{json,npz}`; figure `figures/bimodality_spatial_origin_osarg_s22.png`.

**The points:**
- posterior main peak: Ω_b 30.02, φ_b 23.49, S 0.938, bar_frac 1.032 (27% of the chain);
- the emulator's best point below 34.5, which sits ON the window edge: Ω_b 34.50, φ_b 20.0, S 1.081, bar_frac 1.500,
  i.e. the main peak is not an emulator maximum (as on 2026-11-24);
- the second peak, the emulator's global maximum: Ω_b 37.64, φ_b 20.0, S 1.158, bar_frac 1.432.

| χ² (mean ± s.e., 12 runs) | default (T1 32.1) | geo20, \|z\| < 2 (T1 11.6) | geo20, \|z\| 0–1, 1–2 (T1 24.8) |
|---|---|---|---|
| main peak (Ω_b 30.0) | 1183.8 ± 7.7 | 551.5 ± 2.9 | 933.9 ± 5.9 |
| ridge (Ω_b 34.5, bar_frac 1.50) | 1144.0 ± 6.9 | 529.2 ± 3.8 | 944.5 ± 5.7 |
| second peak (Ω_b 37.6) | 1147.0 ± 7.1 | 530.6 ± 4.0 | 934.7 ± 10.2 |
| second − main peak | **−36.8 ± 10.4 (−1.15 T1)** | **−20.9 ± 4.9 (−1.80 T1)** | +0.7 ± 11.8 (+0.03 T1) |

- **Not an emulator artefact.** In true χ² the fast, strong-bar solution is as good as the main peak (two-layer
  grid) or better (−1.2 and −1.8 T1). χ² is flat along the strong-bar ridge from Ω_b 34.5 to 37.6.
- **The main peak at ~30 holds more posterior mass by volume,** not by a better fit.
- **Which data prefer which** (second − main peak; negative = the second; the same signs on all three grids):
  - **⟨v_R⟩ m = 2, 4:** −22.4 / −36.2 / −26.7. The quadrupole wants the fast, strong, long bar.
  - **⟨v_φ⟩ m = 0, 2, 4:** +16.3 / +32.2 / +28.1. The rotation field wants the main peak.
  - **σ_R², σ_φ² m = 2, 4:** −16 / −11 / −7 and −15 / −6 / +6. Mostly with the quadrupole.
  - **By radius:** the outer disc favours the second peak. Default grid: R 3–4 kpc, |z| < 1 −18.0 ± 1.9; R 4–6 kpc,
    |z| 1–2 −49.1 ± 6.0. geo20, |z| < 2: 3–4 kpc −14.9, 4.2–5.0 kpc −16.2.
  - **The inner rings R 1–2 kpc favour the main peak:** +8.5 and +11.5; +16.5; +14.4 and +9.9. So does the outermost
    geometric ring (5.0–6.0 kpc, |z| < 1: +17 and +19).
- **Reading.** The two Ω_b peaks are the two ends of a tension between data components.
  - The ⟨v_R⟩ quadrupole and the dispersions, mostly from 3–5 kpc, prefer a fast (Ω_b ~35–38), strong (bar_frac
    ~1.4–1.5, against the box edge) and long (S ~1.1–1.2) bar at the φ_b = 20° edge.
  - The mean rotation and the inner 1–2 kpc prefer Ω_b ~30 with the published bar (S, bar_frac ≈ 1).
  - This is also why the bar strength is not pinned.
- **Hypothesis, untested:** the sparse |z| 1–2 blocks at 4–6 kpc contribute strongly to the default-grid number
  (−49), as sparse blocks did for the Hunter+24 mock's false mode. But the merged-layer grid keeps the sign
  (−16 at 4.2–5.0 kpc), so they are not the whole effect.
- **Next, already running:** the wide bar box (bar_frac to 2.0) will show whether the strong-bar ridge continues
  beyond 1.5.


## 2026-11-25 — The decisive re-run: fixing the bar defect does NOT loosen the mock's Ω_b; it removes the φ_b–bar_frac degeneracy

`test2_t7_sf_12p5pct_clusteraxifix`:
- **Configuration:** the original run's exactly (12.5% mock, focused 257-point design, 50 Myr, sfratio, K = 10,
  scheme B); only the trial family's axisymmetric baryons were rebuilt (galaxy `nbody_clusteraxifix`, previous entry).
- **Run:** chain `chain_C_then_B.sh`, 14:39–18:53. Integration dominated (110–141 s per point per worker, 2 workers ×
  7 threads, 50k stars).
- **Memory:** free + inactive never below 6.4 GB; Python RSS at most 5.6 GB, during the 3-worker re-score
  (`…/runs/test2_t7_sf_12p5pct_clusteraxifix/logs/memory.log`).
- **Comparison:** posteriors from the same emulator and sampler on the same √(2N) column. Figures
  `figures/test2_t7_sf_12p5pct_clusteraxifix_emulator_{corner,slices,loo}_logLs_…_sfratio.png`.

| t = 7 mock | original (cluster family, 62% of the bar fixed) | corrected (whole bar free) |
|---|---|---|
| Ω_b (truth 25.20) | 24.78 (23.99–25.69), 6.9%, −1.7% | 25.40 (24.39–26.50), 8.3%, +0.8% |
| φ_b (truth 27°) | 23.2 (17.5–29.8) | 25.9 (21.9–30.0) |
| S (truth 1) | 1.10 (0.91–1.35) | 0.90 (0.80–1.14) |
| bar_frac (truth 1) | 0.76 (0.53–1.29) | 1.32 (0.91–1.68) |
| corr. Ω–S / Ω–f / φ–f / S–f | −0.15 / +0.16 / **+0.70** / −0.69 | +0.18 / +0.19 / **+0.09** / −0.72 |
| best χ² per Ω_b octile above the best | 760 199 117 0 173 314 645 637 | 843 357 177 0 128 195 384 596 |
| best χ² per bar_frac sextile above the best | 70 107 14 83 0 173 | 316 207 92 195 0 128 |
| emulator LOO rms | 1.06 | 0.96 |

- **The defect does not explain the mock-vs-OSARG Ω_b gap:** 6.9% → 8.3%, against OSARG's 38%. The Ω_b profile stays
  steep on both sides. The hypothesis of the 2026-11-25 lockout entry is WITHDRAWN for Ω_b.
- **It did shape the bar-angle results.** With the whole bar free, the φ_b–bar_frac correlation vanishes
  (+0.70 → +0.09) and the φ_b bias shrinks (−3.8° → −1.1°).
  - The mock suite's φ_b–bar_frac degeneracy (median +0.60 N-body, +0.47 Auriga) and its φ_b bias (−5 to −7°),
    treated since 2026-11-05 as properties of the method, were at least partly the defect for t = 7.
  - Hypothesis, untested: the same holds for the other cluster-built families. The Auriga files are built by the same
    code with the same `symmetry="axisymmetric"` request on the same machine; that needs checking on the cluster.
- **The bar strength is not better constrained with the whole bar free:** bar_frac width 0.77 against 0.76. The
  evaluated χ² now discriminates low bar_frac more (316 against 70 in the lowest sextile).
- **Still unexplained:** why the Milky Way family is loose for Ω_b. Ruled out so far:
  - the data (the steady-state mock in Hunter+24 is as loose);
  - the bar defect (above);
  - the ILR position and the linear frequency gap (t = 2, Au28, Au18 counterexamples).
  - Established: the axisymmetric potential matters (the 2026-11-24 hybrids).


## 2026-11-25 — Rotation-curve swap, rescaled to the Milky Way's magnitude: the curve's SHAPE doubles the Ω_b response, independent of the ILR

**User:** redo the rotation-curve swap with the simulations' curves rescaled to the Milky Way's magnitude, to see
whether the rotation curve is the real cause. Auriga's potentials are on the cluster, so the N-body snapshots were used.

**Hybrids** (`cross_response_stars_vs_potential.py`, families `hyb_<snapshot>axi_s22bar`):
- **Axisymmetric part:** the snapshot's spherical halo plus its baryons re-expanded here with
  `symmetry="axisymmetric"` (the cluster-built axi files of t = 2 and 5.5 are defective). Both are multiplied by k²
  so that the mean v_c over 2–6 kpc equals Sormani+22's, 209.4 km/s (k² = 0.817, 0.819, 0.808 for t = 2, 5.5, 7).
- **Bar:** Sormani+22's baryon_full − baryon_axi, unchanged (m = 2 force ratio to the Sormani+22 family 1.000 at
  2–5 kpc).
- **Run:** OSARG stars, φ_b 25°, Ω_ref 32.5, the pipeline's scoring.
- **Log:** `…/runs/osarg_zhang2024_sormani22_widebar/logs/cross_response_rescaled_hybrids.log`. Tables:
  `results/cross_response_osarg_hyb_{t2,t5.5,t7}axi_s22bar.npz`.

| OSARG stars in | D at −30 / −20 / +20 / +40% | floor (±0.8%) | above floor, −20% / +40% | data at −30 / −20 / +20 / +40% | χ²/N at Ω_ref |
|---|---|---|---|---|---|
| Sormani+22 itself (control, 2026-11-24) | 8.14 / 5.07 / 5.13 / 7.25 | 2.51 | 2.56 / 4.74 | 3.04 / 0.26 / 0.06 / 2.24 | 1.758 |
| Hunter+24 itself | 8.23 / 5.77 / 5.68 / 6.85 | 2.68 | 3.08 / 4.16 | 2.74 / 0.05 / 0.95 / 2.20 | 1.741 |
| t = 2 curve (ILR 1.95 kpc), rescaled + S22 bar | 15.77 / 10.27 / 6.07 / 10.00 | 2.91 | **7.36 / 7.09** | 14.43 / 7.70 / −0.46 / 2.95 | 2.231 |
| t = 5.5 curve, rescaled + S22 bar | 15.33 / 9.59 / 6.74 / 10.73 | 2.95 | **6.64 / 7.77** | 15.63 / 7.71 / −0.44 / 1.68 | 2.373 |
| t = 7 curve (ILR 3.48 kpc), rescaled + S22 bar | 15.56 / 9.65 / 5.88 / 9.60 | 2.58 | **7.07 / 7.02** | 15.88 / 11.08 / 0.62 / 2.37 | 2.292 |

(D = change of the predicted kinematics, tempered by 2√(2N) as on 2026-11-24.)

- **The rotation curve's shape is a real cause.** With the same stars, the same Sormani+22 bar and the same mean v_c
  over 2–6 kpc, the N-body curves make the predictions respond 2.6–2.9× more to a slower bar and ~1.5× more to a
  faster one (above the noise floor).
- **It does not act through the ILR position.** t = 2 (ILR 1.95 kpc, like Sormani+22's 2.01) responds as strongly
  as t = 7 (3.48 kpc).
- **What still differs after rescaling:** the N-body curves keep much more central mass (v_c(1 kpc) ≈ 233–245
  against 191) and fall over 2–5 kpc, where the Milky Way's rise. Being tested next: Sormani+22 with a compact
  central mass.
- **The OSARG data fit these hybrids worse** (χ²/N 2.23–2.37 against 1.76). The data rows show the data reacting
  strongly to slower bars in the hybrids, but that reaction is not a constraint the Milky Way potential would give.


## 2026-11-25 — Which part of the rotation curve: the mass inside ~2 kpc explains most of the stronger Ω_b response

**Variants** of the previous test (`cross_response_stars_vs_potential.py`, families `s22_core_*`):
- **Construction:** Sormani+22's axisymmetric part plus a central Dehnen γ = 1 (Hernquist) mass. Its mass is chosen
  so that v_c(R_match)/⟨v_c⟩(2–6 kpc) reaches a target. Then the whole axisymmetric part is rescaled by k² to keep
  ⟨v_c⟩(2–6) = 209.4 km/s. The Sormani+22 bar is unchanged.
- **Logs:** `…/osarg_zhang2024_sormani22_widebar/logs/cross_response_s22_core{,_extended}.log`.

| OSARG stars in (midplane v_c at 1 / 2 / 5 kpc) | added mass (after k²) | above floor: −30 / −20 / +20 / +40% | χ²/N at Ω_ref |
|---|---|---|---|
| Sormani+22 (192 / 195 / 220) | — | 5.63 / 2.56 / 2.62 / 4.74 | 1.758 |
| + compact, a = 0.3 kpc, v_c(1)/⟨v_c⟩ 1.00 (209 / 203 / 217) | 4.2e9 | 6.50 / 3.00 / 2.78 / 5.41 | 1.739 |
| + compact, a = 0.3 kpc, 1.11 (232 / 213 / 212) | 1.0e10 | 6.84 / 3.36 / 4.13 / 8.37 | 2.040 |
| + extended, a = 1.0 kpc, v_c(2)/⟨v_c⟩ 1.09 (238 / 228 / 202) | 4.1e10 (k² 0.34) | **10.96 / 4.66** / 2.76 / **6.56** | 2.321 |
| t = 2 curve, rescaled (233 / 229 / 203) | — | 12.86 / 7.36 / 3.16 / 7.09 | 2.231 |
| t = 7 curve, rescaled (245 / 237 / 199) | — | 12.98 / 7.07 / 3.30 / 7.02 | 2.292 |

- **A compact central mass explains the fast side only:** +40% goes from 4.7 to 8.4, matching the N-body curves'
  7.0–7.1. The slow side barely moves (−20%: 2.6 → 3.4, against 7.1–7.4).
- **An extended central mass that reproduces the N-body midplane curve recovers most of the gap:** 74% at −30%,
  44% at −20%, 77% at +40%.
- **Reading.** The stronger Ω_b response of the N-body families comes mostly from their mass distribution inside
  ~2 kpc: a rotation curve peaked at ~1–1.5 kpc and falling, against the Milky Way models' rising curve. It does not
  come from the ILR radius.
  - Hypothesis, untested: the remainder lies in parts of the axisymmetric potential the midplane curve does not fix
    (vertical structure, the shape of the inner mass).
- **Caveats:**
  - These variants are not Milky Way models: the extended one scales Sormani+22's halo and disc by 0.34.
  - The real Galaxy's inner mass is constrained by the bulge kinematics that Portail+17 / Sormani+22 were fitted to;
    nothing here says it differs from theirs.
  - The 13 Auriga rotation curves have not been checked (their potentials are on the cluster). Au18's is flat:
    v_c(2)/v_c(5) = 0.99.


## 2026-11-25 (evening) — The defect's exact mechanism: bar_frac ROTATES the trial bar; Auriga potentials not on the drive; repeated lockouts

**User:** what is "the defect", and what did I change?

**The mechanism** (cluster code from the drive, `steady_state_likelihood.bar_aligned_potential`, N-body branch):
- The trial baryons are `baryon_axi + bar_frac·[baryon_full(x/S) rotated by 27° − baryon_axi(x/S)]`. The 27° rotation
  brings the bar, which the files hold at the Milky-Way-like angle, onto the x-axis. The axisymmetric file needs no
  rotation, if it is axisymmetric.
- In the cluster-built files (t = 2, 3, 4, 5.5, 7; 10-29/30), `bulge_axi.ini` and `disc_axi.ini` carry the full bar
  (m = 2 force ratio to `bulge.ini` / `disc.ini` 1.000 at 2–5 kpc; header `symmetry=None`). They are not rotated.
- So at S = 1 the trial bar is (1 − bar_frac) × the bar at the original angle + bar_frac × the bar on x.
  `bar_frac` rescales AND rotates the bar. Measured, R = 3, 4, 5 kpc identical, matching the prediction
  |(1 − f) e^{−2i·27°} + f| to three decimals:

  | bar_frac | bar amplitude / truth | bar rotated by |
  |---|---|---|
  | 0.5 | 0.891 | +13.5° |
  | 1.0 | 1.000 | 0° |
  | 1.5 | 1.272 | −9.3° |

- **At bar_frac = 1 the potential is exactly right,** so truth-point checks never caught it. Away from 1, a change of
  bar strength turns the bar, which φ_b can undo. That is the φ_b–bar_frac correlation of those runs (+0.70; +0.09 once
  fixed) and part of their φ_b bias. (The earlier "62% fixed" was a fit to the amplitude alone.)
- **Rebuilt files** (`nbody_clusteraxifix`): `symmetry=Axisymmetric`, m = 2 ratio 0.000.
- **What was changed:** nothing in the existing files, runs or results. A copy of the cluster t = 7 folder
  (`mock/nbody_clusteraxifix_potential` → the drive) had only its three axi files regenerated with
  `potential_family.build_files`. One entry was added to `galaxies.py`. The new run is
  `test2_t7_sf_12p5pct_clusteraxifix`.

**The Auriga potentials are not on the portable drive.** Searched all 74,558 files under `/Volumes/USB/hanyuan`
(477 GB):
- `.ini` files exist only in the N-body potential folders (and `mock/Nbody/potential_ic.ini`);
- the only archive is the conda environment;
- the Auriga material is run output only (`runs/` and `results/test2_au*_sf_12p5pct{,_scat}`: trajectories, fourier and
  sfratio files, posteriors).
- Not transferred: `mock/au*_potential/` and the Auriga mock catalogues. The laptop has only `mock/au18_potential`.
- Needed from the cluster for the Auriga rotation curves and the Auriga defect check.

**Repeated Dropbox lockouts:** 13:56–14:34, ~19:58–20:04, and again from ~20:06. The wide-box search stopped at 1,023 of
1,374 points the second time. It was resumed with `chain_B_resume.sh`: every stage waits for repo access and repeats
until its per-point outputs are complete.


## 2026-11-25 — Which runs the bar defect touches: NOT Test 1, NOT the OSARG runs; the cluster-built Test 2 families

**User:** does the defect affect the OSARG application, and Test 1 (whose bar angle was well constrained)?

- **The OSARG families are correct.** Current code and this laptop's files: `sormani22` and `mw` (and the laptop's
  `nbody`) rescale the bar exactly, amplitude ×0.500 / 1.500 / 2.000 at R = 2–5 kpc for bar_frac 0.5 / 1.5 / 2.0, with
  rotation 0.0°. All OSARG runs, the steady-state mock and the Sormani+22 / Hunter+24 posteriors used correct families.
- **Test 1 used the correct family** (laptop, 2026-10-27/28; provenance by reproduction).
  - Method: 2,000 stars restarted from each saved trajectory's own first snapshot, integrated in the correct t = 7
    family and in a two-bar replica of the defect built from the same local files.
  - Points (bar_frac far from 1): idx 6 and 9 (first batch, `~/mira_dr4_runs/test1_nbody`), idx 65 and 68 (focused
    batch); bar_frac 0.57, 0.59, 1.95, 0.45.
  - Median position offset from the saved orbits at 100 Myr: correct family 1.6–2.3e-4 kpc (0.02–0.07 kpc at 1 Gyr);
    two-bar replica 0.45–1.2 kpc (1.7–2.5 kpc at 1 Gyr).
  - So Test 1's single bar was correctly rescaled, and its bar-angle constraint is genuine.
- **Affected:** runs with the families built on the cluster/workstation on 2026-10-29/30, confirmed for t = 2, 3, 4,
  5.5 and 7. That includes their Test 2 mock-suite runs (the original t = 7 run verified by reproduction).
  - **Unknown:** the cluster families of the other seven snapshots and of the 13 Auriga galaxies; their potential
    files are not on this machine.
  - Their orbit libraries are on the drive, so a library-only check is possible: does the time-averaged library m = 2
    phase follow bar_frac?


## 2026-11-25 — Does a larger distance error make a mock as unresponsive as the Milky Way? t = 4 at 12.5% vs 20%: only on the fast side

**User:** would a mock with 20% distance errors (instead of 12.5%) lose constraining power like the Milky Way? Use
t = 4, whose pattern speed (33.3) is closer to the Milky Way's.
- **Mocks:** `make_mock_selection.py --galaxy nbody_t4 --frac 0.125 / 0.20` → `mock/nbody_t4_mock_selection_sigmaDM{0.271,0.434}_N50k.hdf5`.
  - Same seeds, so the 20% errors are the 12.5% draws scaled. The DR3-Mira-like selection is matched for both
    (median distance 8.0 kpc, median R 3.33 kpc).
  - Each thinned at random to OSARG's 26,630 stars (`results/t4_distance_error_test/*__osargN.npy`).
- **Trial family:** t = 4's own, its cluster files with the axi files rebuilt: galaxy `nbody_t4_clusteraxifix`. It
  passes `check_axisymmetric`; bar_frac rescales the bar exactly (×0.500 / 1.500, rotation 0.0°).
- **Measurement:** `cross_response_stars_vs_potential.py --cells t4m12p5:nbody_t4_clusteraxifix t4m20:nbody_t4_clusteraxifix`.
  The bar is held at the truth; Ω_b is stepped around 33.28; the pipeline's scoring is used.
  - Tables: `results/cross_response_t4m{12p5,20}_nbody_t4_clusteraxifix.npz`; log
    `…/osarg_zhang2024_sormani22_widebar/logs/cross_response_t4_distance_error.log`.

| stars in their family (N 26,630) | data Δχ² at −30 / −20 / +20 / +40% | prediction change above the floor | floor (D at ±0.8%) | χ²/N at the truth |
|---|---|---|---|---|
| t = 4 mock, 12.5% | 18.98 / 6.21 / 3.00 / 5.12 | 15.3 / 6.4 / 5.0 / 6.2 | 4.88 | 2.154 |
| t = 4 mock, 20% | 13.60 / 8.62 / 0.18 / 0.84 | 10.6 / 8.7 / 2.7 / 4.7 | 3.97 | 2.225 |
| OSARG, Sormani+22 (9.6%) | 3.04 / 0.26 / 0.06 / 2.24 | 5.6 / 2.6 / 2.6 / 4.7 | 2.51 | 1.758 |
| steady-state mock, Hunter+24 (9.6%) | 2.90 / 1.87 / 1.67 / 2.31 | 3.3 / 2.1 / 2.4 / 4.1 | 2.47 | 1.388 |

(Tempered by 2√(2N), as all cross-response numbers.)

- **Slow side:** the 20% mock still rejects a slower bar strongly (13.6 / 8.6), 4–30× OSARG's 3.0 / 0.3. A larger
  distance error does not reproduce OSARG's flat low side.
- **Fast side:** at 20% the data barely notice a faster bar (0.18 / 0.84), like OSARG (0.06 / 2.24); at 12.5% they did
  (3.0 / 5.1). Suggestive, not established: the 12.5% values lie close to this measurement's noise (D floor ~4–5;
  data Δχ² at ±0.8% up to 2.3).
- **So** distance error can mimic the Milky Way's weak response to a faster bar but not its two-sided flatness. That
  is reproduced only by the Milky Way potential (the steady-state mock).
- **Caveat:** t = 4's own rotation curve is N-body-like (peaked; v_c(2)/v_c(5) = 1.16), not Milky-Way-like.
- **Not run:** full posteriors of both t = 4 error levels in the corrected family (257 points each, ~1.5–2 h each at
  OSARG's N).


## 2026-11-25 — Bug fixed: merges and completeness checks ignored design points with index ≥ 1000

The wide-bar-box run (1,374 points) stalled at "search: 1000/1374 … FAILED search", so its re-score never ran:
- **Cause 1, the bug.** The merges and run-script checks matched exactly three digits
  (`fourier_[0-9][0-9][0-9].npz`, `{variant}_[0-9][0-9][0-9].npz`). Points 1000–1373 were never merged or counted.
  This is the first design with more than 1,000 points, so earlier runs are unaffected.
- **Cause 2:** four claim locks (points 1023, 1024, 1033, 1034) were orphaned by workers killed in the Dropbox lockouts,
  so those points were skipped for ever.
- **Fixed in** `test2b_qmc_distance_error_run.py`, `rescore_empirical_selection.py`, `test_time_cadence.py`,
  `test2b_qmc_7p5_rescore_coadded.py` (regex `^<variant>_\d+$`, which also excludes other variants' files) and in
  `run_osarg_sormani22_local.sh`, `run_mw_hunter24_mock_from_osarg.sh`, `run_rv_scenarios_t7.sh`,
  `run_t7_in_mw_hunter24_family.sh`.
- **Recovery:** the four orphaned locks (no .npz beside them) were removed; the finish chain clears such locks before
  every attempt.
- **Result:** the search now merges 1374/1374; the default re-score, the geo20 grid, T1 and the comparison are running.


## 2026-11-25 (night) — Sormani+22 with the WIDE bar box (bar_frac 0.1–2, S 0.4–1.7): the bar strength runs to the new edge along the Ω_b ridge

**Run:** `osarg_zhang2024_sormani22_widebar`, 1,374 points (384 old + 990 new outside the old box; outputs on the
portable drive).
- Searched and re-scored (sfratio, K = 10, scheme B) on the default grid and on geo20 |z| < 2; T1 per grid at the best
  point (`chi2_jitter_per_grid.py --case osarg_s22w`); posteriors at T1 (`compare_grid_strategies.py`).
- The best point is unchanged on both grids (idx 207 default, idx 51 geo20), so T1 is the same: 32.1 and 11.6.
- The best point in the NEW region is idx 846: Ω_b 38.32, φ_b 21.4, S 1.107, bar_frac 1.607. It is +21.9 in χ² on
  the default grid (0.7 T1) and +26.6 on geo20 (2.3 T1).
- Interrupted by two Dropbox lockouts and the ≥1000-index bug (previous entries); recovered without re-integration.

| OSARG, Sormani+22, T1 | Ω_b | width | S | bar_frac | chain with bar_frac > 1.5 / < 0.5 |
|---|---|---|---|---|---|
| default, old box | 32.09 (26.91–39.30) | 38.6% | 1.03 (0.79–1.24) | 1.05 (0.71–1.35) | (box edge 1.5) |
| default, wide box | 32.63 (26.04–39.85) | 42.3% | 1.02 (0.78–1.30) | 1.13 (0.54–1.61) | 0.23 / 0.14 |
| geo20, old box | 30.53 (28.10–36.07) | 26.1% | 1.05 (0.88–1.24) | 1.08 (0.80–1.34) | (box edge 1.5) |
| geo20, wide box | 32.03 (28.46–37.81) | 29.2% | 1.02 (0.86–1.21) | 1.22 (0.84–1.65) | 0.25 / 0.02 |

- **The old box truncated the bar strength.** A quarter of the posterior now lies above bar_frac 1.5, and on geo20 the
  95% contour reaches the new edge at 2.0. The data do not bound bar_frac from above.
- **Ω_b and bar_frac lie on one ridge,** from about (26, 0.6) to (40, 2.0) (corner below). The two Ω_b peaks (~30 and
  ~37–38) are its two ends, as found by the second-peak test. The wider box lets the ridge continue, so Ω_b widens a
  little (geo20 26.1 → 29.2%) and its median rises (30.5 → 32.0).
- **S (bar length)** is unchanged and well inside the box (1.02, 0.86–1.21); it was never box-limited.
- **φ_b still piles at the 20° edge** (not widened, per the user).
- **Figures:**
  - `figures/corner_plots_by_grid/osarg_zhang2024_sormani22_widebar/{01_current_default_0.3kpc_rings_3_layers,07_geometric_20_rings_one_layer_z2}.png`;
  - `figures/osarg_zhang2024_sormani22_widebar_pattern_speed_posterior_by_grid.png`.
  - `plot_corner_by_grid.py` now reads the run's own prior box from `design_box.json`.


## 2026-11-26 — Extreme bar-strength test: no bug; at fixed Ω_b the bar strength is constrained and the mock's truth is recovered

**User:** the bar strength cannot be unconstrained if bar_frac → 0 removes the bar; run extreme tests for a bug.

**Free check first** (wide-box design, no emulator): best evaluated χ² per bar_frac bin above the overall best, in T1.
- Default grid: 0.1–0.2: 6.1; 0.2–0.3: 4.8; 0.3–0.5: 3.0; 0.9–1.1: 1.3; 1.3–1.5: 0.0; 1.7–2.0: 1.1.
- geo20: 10.8, 10.6, 6.8, …, 0.0 at 0.9–1.1, …, 2.8 at 1.7–2.0.
- Each weak-bar bin's best point pairs with a slow bar (Ω_b 19.8–26) and each strong-bar bin's with a fast one (38–42):
  compensation along the Ω_b ridge.

**The extreme test** (`extreme_bar_strength_test.py`): (Ω_b, φ_b, S) fixed, bar_frac = 0 … 4, integrated and scored as
the pipeline on both grids. `results/extreme_bar_strength_{osarg_s22,h24mock}.csv`; figure
`figures/extreme_bar_strength_test_osarg_and_mock.png` (`plot_extreme_bar_strength.py`).

| bar_frac | bar force m2/m0 (3 kpc), OSARG | OSARG: library ⟨v_R⟩ m=2 (data 21.05) | OSARG Δχ² default / geo20 | mock: ⟨v_R⟩ m=2 (data 16.58) | mock Δχ² default / geo20 |
|---|---|---|---|---|---|
| 0 | 0.0000 | 6.48 | +590 / +496 | 6.98 | +254 / +237 |
| 0.25 | 0.0236 | 8.97 | +366 / +314 | 8.39 | +197 / +129 |
| 0.5 | 0.0472 | 13.51 | +196 / +163 | 10.29 | +32 / +67 |
| 1.0 | 0.0944 | 17.88 | +59 / +2 | 14.73 | **0 / 0** |
| 1.5 | 0.1416 | 19.39 | **0 / 0** | 17.10 | +80 / +47 |
| 2.0 | 0.1888 | 18.49 | +108 / +41 | 16.20 | +263 / +192 |
| 3.0 | 0.2831 | 15.22 | +534 / +360 | 14.45 | +848 / +666 |
| 4.0 | 0.3775 | 8.59 | +2054 / +1427 | 8.20 | +2293 / +1683 |

- **OSARG** was run at its best point: Ω_b 32.06, φ_b 20.46, S 0.949. **The mock** was run at its truth: Ω_b 32.5,
  φ_b 25, S 1.
- **No bug.**
  - The bar force scales exactly with bar_frac.
  - No bar is rejected strongly: OSARG 18 T1 (default) and 43 T1 (geo20) worse than the minimum.
  - At fixed (Ω_b, φ_b, S) the **steady-state mock's χ² minimum is exactly at its true bar_frac = 1** on both grids
    (±0.5 costs 1–6 T1 on geo20).
  - For OSARG, bar_frac is constrained to ~1.0–1.8 at fixed Ω_b (within ~2–4 T1 of the minimum at 1.5).
- **Why the marginal is loose anyway:**
  1. **The Ω_b ridge.** Moving Ω_b with bar_frac restores most of the fit; the free check shows weak bars only
     3–11 T1 worse once paired with slow pattern speeds.
  2. **The quadrupole saturates.** The library's ⟨v_R⟩ m = 2 rises with bar_frac only up to ~1.5 (OSARG 19.4, mock
     17.1 km/s), then FALLS (15.2 at 3, 8.6 at 4). Between ~1 and ~2 the quadrupole barely changes. OSARG's data
     quadrupole (21.05) exceeds every library at this (Ω_b, φ_b, S); the mock's (16.58) is matched near the truth.
- **A quadrupole remains with no bar** (6.5–7.0 km/s in both). Hypothesis, untested: the signature of observing an
  axisymmetric disc with distance errors and the sfratio weighting.


## 2026-11-26 — Mis-specified distance error: 20% data modelled as 10%: a much worse fit, a weaker low side, still not OSARG-like

**User:** what if the 20% distance error were interpreted as 10%?
- **Set-up:** the same 20% t = 4 stars (N 26,630, `nbody_t4_clusteraxifix` family, bar at the truth), with the
  library re-observed with σ_DM 0.2171 (10%) instead of 0.4343. New star set `t4m20as10` in
  `cross_response_stars_vs_potential.py` (option `sigma_dm_lib`).
- **Outputs:** `results/cross_response_t4m20as10_nbody_t4_clusteraxifix.npz`.
- **Measure:** the data Δχ² is taken relative to the mean of the ±0.8% neighbours, which removes each cell's
  reference-library draw (here the reference sat 2.25–2.74 above its neighbours). Tempered by 2√(2N).

| t = 4 mock | χ²/N at the truth | −30 / −20% | +10 / +20 / +30 / +40% | best-scoring step | D floor |
|---|---|---|---|---|---|
| 12.5% data, 12.5% library | 2.154 | 17.43 / 4.65 | −1.73 / 1.44 / 2.21 / 3.57 | +5% | 4.88 |
| 20% data, 20% library | 2.225 | 13.60 / 8.62 | 0.04 / 0.19 / −0.07 / 0.85 | −0.8% | 3.97 |
| 20% data, library as 10% | **3.289** | 8.97 / 5.31 | −0.34 / 1.18 / 0.31 / 3.03 | +5% | 7.24 |
| OSARG, Sormani+22 | 1.758 | 3.02 / 0.24 | 0.23 / 0.04 / 1.21 / 2.22 | −10% | 2.51 |

- **The mis-specification shows in the fit:** χ²/N 2.23 → 3.29 (~+700 in χ² for N 663). OSARG fits at 1.76, better than
  either matched mock, so it shows no such sign. Re-scoring OSARG as if 12.5% (2026-11-21) improved it only to 1.48.
- **The low side weakens by ~35–40%** (13.6 → 9.0 at −30%) but stays 3–20× OSARG's. The fast side stays flat, as it
  already was at 20% with the right model.
- **Bias:** the best-scoring step is +5%, the same as the matched 12.5% cell. With this cell's larger noise floor
  (7.2), the measurement cannot resolve a bias of that size.
- **So** an underestimated distance error is not a plausible explanation for OSARG's weak constraint: it would show as
  a much worse fit.


## 2026-11-26 — The 13 Auriga potentials copied from the cluster: every Auriga trial family has the bar defect, and every Auriga run used it

**User:** where are the Auriga potentials on the cluster? Copy them to the portable drive, then check them.
- **Copied** (user, rsync from `hz420@calx207.ast.cam.ac.uk`):
  - `/data/hz420/mira_dynamics_dr4/Mira_dynamical_modelling_dr4/mock/au<N>_potential/` →
    `<drive>/mock/au<N>_potential/`: 13 folders × 9 files, 69.8 MB;
  - `results/au<N>_ground_truth.json` → `<drive>/results/`: 13 files.
  - N = 5, 9, 10, 12, 14, 17, 18, 20, 22, 24, 26, 27, 28. au2 and au13 have mocks on the cluster but no potential.
- **The "axisymmetric" baryon files carry the whole bar** (`check_auriga_family_axisymmetry.py` →
  `results/auriga_family_axisymmetry_check.csv`).
  - In all 13: m=2(Au<N>_baryon_axi)/m=2(Au<N>_baryon_full) = 0.996–1.005 at R = 3–5 kpc, phase difference ≤ 0.04°,
    and m=2/m=0 of the axi file 0.11–0.26 (laptop-built Au18: 1.4e-16).
  - File sizes give it away too: cluster `Au<N>_baryon_axi.ini` 1.16 MB; laptop `Au18_baryon_axi.ini` 46 KB.
  - Headers say `symmetry=None`, as in the cluster-built N-body files.
- **Effect on the trial potential**, built exactly as the pipeline does (`ssl.bar_aligned_potential`: barred file
  turned 27° onto x, axi file not turned). The bar force at R = 4 kpc is identical in all 13 galaxies, and identical
  to the N-body t = 7 defect:

  | bar_frac | 0 | 0.5 | 1 | 1.5 | 2 |
  |---|---|---|---|---|---|
  | bar force / truth, cluster files | 1.000 | 0.891 | 1 | 1.272 | 1.628 |
  | bar turned [deg], cluster files | +27.0 | +13.5 | 0 | −9.3 | −14.9 |
  | bar force / truth, laptop-built Au18 | 0.000 | 0.500 | 1 | 1.500 | 2.000 (never turned) |

  So bar_frac rescales AND rotates the bar, and "no bar" is not in the family.
  - **WITHDRAWN:** my first statement in the reply, that the bar force "doesn't change with bar_frac at all". That
    check omitted the pipeline's 27° turn of the barred file.
- **Every Auriga Test 2 run used these files** (`which_files_did_the_auriga_runs_use.py` →
  `results/which_files_auriga_runs_used_au<N>.csv`).
  - Saved orbits (`<drive>/runs/test2_au<N>_sf_12p5pct/traj_NNN.npy`) were restarted from their own t = 0 snapshot,
    400 stars, at design points 65 and 120 (bar_frac 1.95/1.96; S 1.55/0.74) for all 13, also 98 and 132 for Au9.
  - Median position offset from the saved orbits after 1–4 saved steps (batch 1 saves every 25 Myr, batch 2 every
    50 Myr):
    - **cluster files: ≤ 4e-4 kpc (batch 1: Au9, 10, 17, 18, 24, 26, 27) and ≤ 2e-3 kpc (batch 2: Au5, 12, 14, 20,
      22, 28)**, i.e. integration accuracy;
    - correctly axisymmetrised family: 0.12–5.2 kpc.
  - Control at bar_frac = 1, S = 1 (design point 0), where both families are the same potential: identical offsets.
- **Consequences** (to be measured by the cluster re-run; next step 0):
  - The Auriga Ω_b widths (8–22% at √(2N)) and the φ_b / bar_frac results were obtained with the defective family,
    like the N-body ones.
  - The one corrected re-run so far (N-body t = 7) changed Ω_b little (6.9 → 8.3%) and removed the φ_b–bar_frac
    degeneracy (+0.70 → +0.09). Hypothesis, untested: the Auriga widths change similarly little.
  - The Auriga comparisons with OSARG (e.g. the resonance figure of 2026-11-25) rest on these runs.
- **Safeguards for the cluster re-run** (code only, nothing re-run):
  - The campaign scripts (`run_auriga_posteriors.sh`, `run_test2_posteriors.sh`) reused existing family files after
    only checking that they load, so a re-run on the cluster would have silently kept the defective files. Both now
    call `potential_family.check_family(galaxy)` before reusing files (rebuilding if it fails) and again after
    rebuilding (skipping the galaxy if it still fails).
    - Tested: passes laptop-built Au18 and N-body t = 2.375 (1.4e-16); stops on cluster-built Au9 and N-body t = 4.
  - `potential_family.build_files` now also passes `mmax=0` to both axisymmetric re-expansions. This forces m = 0
    whatever the AGAMA version honours, and is identical to round-off on the laptop: max |ΔΦ/Φ| 0, 1.2e-15 and 0 for
    Au18 stars+gas, t = 2.375 bulge and t = 2.375 disc.
- **User decision:** the re-runs go to the cluster; not run on the laptop.


## 2026-11-26 — Every test affected by the defective trial families, and the correct approach (DRAFT for the user to check)

**User:** list all the problematic simulation tests and give the correct approach; show the instructions and the
whole pipeline for checking.

**How each run was classified.**
- Integration date of `traj_000.npy` (drive or `~/mira_dr4_runs`) for every `results/test*` run.
- File checks: cluster-built N-body t = 2, 3, 4, 5.5, 7 (2026-11-25); 13 Auriga (2026-11-26).
- Orbit replays: t = 7 at 12.5% (2026-11-25); all 13 Auriga (2026-11-26); Test 1 clean (2026-11-25).
- Every Test 2 integration is dated 2026-10-29 … 11-07, i.e. on the cluster and before any correct rebuild (laptop
  rebuilds of the seven intermediate snapshots: 2026-11-21).

**A. Runs integrated in a defective family**

| group | runs | integrated | status |
|---|---|---|---|
| Test 2, 12.5%, Auriga | `test2_au{5,9,10,12,14,17,18,20,22,24,26,27,28}_sf_12p5pct` | 11-04 … 11-06 | CONFIRMED (files + replay) |
| Test 2, 12.5%, N-body | `test2_t{2,3,4,5.5,7}_sf_12p5pct` | 11-02 | CONFIRMED (files; t = 7 also replay) |
| Test 2, 12.5%, N-body | `test2_t{2.375,2.625,3.375,3.625,4.5,5,6.25}_sf_12p5pct` | 11-03 / 11-04 | LIKELY: cluster-built in the same campaign; those cluster files are not on this machine |
| no selection, t = 7 | `test2_t7_nosf_12p5pct`, `test2_t7_nosf_10pct` | 11-02, 10-29 | CONFIRMED family (t = 7) |
| 10% error | `test2_t{2,3,4,5.5,7}_sf_10pct` | 10-29 / 10-30 | CONFIRMED families |
| magnitude scatter 0.054 | `test2_au{5,10,12,17,18,20,24,26}_sf_12p5pct_scat`, `test2_t{2,3,4.5,5.5,7}_sf_12p5pct_scat` | 11-06 / 11-07 | same families as their parents (t = 4.5: likely) |
| re-scores of t = 7 orbits | `test2_t7_sf_12p5pct_{all,freq,g14,g15,g16,grvs14,osarg_cover,random_osargN}` | no new orbits | inherit the t = 7 defect |

**B. Results that rest on A** (to be redone from the re-run, not separately):
- the 25-galaxy pattern-speed recovery figures and tables (2026-11-05, 11-21 T = 1 vs tempered);
- the φ_b bias and bar-angle calibration (`plot_bar_angle_auriga_*`);
- the A2/A0 profile recovery (`test2_bar_strength_profile_recovery`, and the 11-21 profiles of t = 2, 3, 4, 5.5);
- the 10% vs 12.5% comparison;
- the magnitude-cut sample-size tests (G < 14 / 15 / 16, G_RVS < 14);
- "not the data": the t = 7 mock thinned to OSARG's N (`random_osargN`) and footprint (`osarg_cover`), 8.8%;
- the mock-suite widths in the resonance / frequency-gap comparisons with the Milky Way (2026-11-25).

**C. Not affected** (evidence):
- Test 1, perfect N-body mock (laptop family; replay 2026-11-25).
- The Au18 Test 1 work (laptop `au18`, axi m2/m0 1.4e-16).
- Laptop `test2b` distance-error runs of 10-28. These are by date and machine only (laptop `nbody` family, before
  the cluster builds); not replay-checked.
- Every OSARG run and the steady-state mock (`sormani22`, `mw`: exact rescaling, 2026-11-25), and t = 7 stars in the
  Hunter+24 family (`test2_t7_sf_12p5pct_mwH24_osargdesign`).
- The laptop tests of 2026-11-24 … 26:
  - the corrected t = 7 re-run and the t = 4 distance-error tests (`*_clusteraxifix`);
  - the cross-response with the laptop `nbody` family;
  - the rotation-curve hybrids (axi rebuilt with mmax = 0);
  - the extreme bar-strength test.

**A second, older laptop/cluster difference (open; not part of the fix).** For t = 7 the laptop's `dm_spherical.ini`
pulls 24% harder at 1 kpc than the cluster's (4.7% at 3 kpc, 2% at 5 kpc), while the baryon files are identical
(2026-11-25 entry, section 7).
- The re-run must keep each galaxy's existing component files (halo, bulge, disc / dm, bh, stars, gas) and rebuild
  ONLY the axisymmetrised files. Otherwise two things change at once.
- Which halo is right is a separate question for the user.

**Decision (user, 2026-11-26):** re-run ONLY the main Test 2 suite at 12.5%: all 25 galaxies, full searches. The
10% runs, the scatter runs and the t = 7 re-scores (rest of list A) are not re-run.

**Instructions:** next step 0 (rewritten 2026-11-26 for this scope).

## 2026-11-26 (Linux workstation) — Test 2 suite re-run locally: G < 16 mocks (36k), trial families fixed (RUNNING)

**User:** run the 25-galaxy 12.5% re-run (next step 0) on this machine, with the library outputs on the portable
drive. Keep exactly the same set-up, including the cadence, except for the correct potential build. Also build the
mocks to match the G < 16 Miras instead of the whole Mira sample, and use those for the orbit libraries. Every
result needs numbers and figures.

**Decision (user, 2026-11-26):**
- G < 16 mocks with **N = 36k** expected stars, the real G < 16 count in the modelling volume.
- Run on the Linux workstation, not the cluster. Next step 0's cluster commands are therefore not run; this entry
  replaces them.

**1. Why 35,824 and not ~43,000 G < 16 Miras.** The ~43k is the whole catalogue. The mock target adds the modelling
volume, R < 8 kpc, which removes 6,864 G < 16 Miras. The target has always been R < 8 kpc, and particles enter a mock
only if their observed R < 8 kpc.

| cuts on `data/gaia_dr3_lpv_mira.csv` | all G | G < 16 |
|---|---|---|
| none | 55,074 | 43,161 |
| DM_err < 0.4 | 54,573 | 42,688 |
| DM_err < 0.4, \|z\| < 3 kpc | 53,693 | 41,915 |
| DM_err < 0.4, R < 8 kpc (**mock target**) | 45,206 | **35,824** |

Within the target, G < 16 vs all G: median distance 7.67 vs 8.02 kpc; 13,209 vs 19,163 stars beyond the Galactic
centre (x > 0); median |b| 4.05° vs 3.39°.

**2. Trial families fixed on the drive** (the drive's `mock/`, symlinked into the workstation repo).
- **Backed up:** the 18 defective families (N-body t = 2, 3, 4, 5.5, 7 and the 13 Auriga), each to
  `mock/<galaxy>_potential_defective_2026-11/`.
- **Rebuilt:** only their axisymmetrised files, with `potential_family.py --galaxy <g>` (`mmax = 0`; component files
  kept).
- **Kept:** the 7 intermediate snapshots were already correct. They are laptop builds of 2026-11-21, of both the
  components and the axisymmetrised files.
- **Check:** `scripts/check_trial_families_after_axi_rebuild.py` → `results/trial_family_check_after_axi_rebuild.csv`,
  for all 25 families:
  - `check_family` 1.27–1.85e-16;
  - m = 2 radial force at R = 4 kpc (relative to bar_frac = 1) at bar_frac 0 / 0.5 / 1.5 / 2 is
    0.000100 / 0.500000 / 1.500000 / 2.000000 (max deviation 3e-6);
  - bar turned by at most 1.5e-5°. Before the fix: bar_frac 0.5 gave 0.891, turned +13.5°.
- **Rebuilt t = 7 vs `nbody_clusteraxifix`** (same component files, axi rebuilt on the laptop 2026-11-25), max
  relative difference at 2,000 points with R < 8 kpc, |z| < 3 kpc:
  - axisymmetric file: potential 5.8e-14, force 1.0e-11;
  - trial potential at bar_frac 0.5 and 1.5: potential 2.4e-14, force 3.6e-12 and 3.8e-12.
- **Still open: the components of the 7 intermediate snapshots** are laptop builds, while the other 18 families use
  cluster-built components. For t = 7 the laptop halo pulls 24% harder at 1 kpc than the cluster's (2026-11-25); for
  the intermediates this is unmeasured. The cluster copies can be put in before their turn in the queue (section 4).

**3. G < 16 mocks** (`make_mock_selection.py`, new option `--g-max G`).
- The target is the DR3 Miras with phot_g_mean_mag < G. Files get `_g16` after `mock_selection`.
- Command: `python make_mock_selection.py --galaxy <g> --sigma-dm 0.271 --g-max 16 --n 36000` →
  `mock/<g>_mock_selection_g16_sigmaDM0.271_N36k.hdf5`.
- Figures: `figures/mock_validation/test2_<g>_mock_selection_vs_dr3_miras_G_below_16_sigmaDM0.271.png`, one per
  galaxy. Each shows the l–b maps, the distance and R histograms, and the face-on maps.
- Same seeds as before (2031 / 2032). Particles with S > 1: 0.00% (t = 2.375: 0.01%).

| galaxy | stars | sky-map corr. | median d [kpc] | median R [kpc] | median \|b\| [°] |
|---|---|---|---|---|---|
| **target (DR3, G < 16)** | **35,824** | — | **7.67** | **3.34** | **4.05** |
| t = 7 (`nbody`) | 36,140 | 0.995 | 7.69 | 3.33 | 4.07 |
| t = 2 | 36,185 | 0.996 | 7.67 | 3.35 | 4.05 |
| t = 2.375 | 36,183 | 0.996 | 7.69 | 3.35 | 4.07 |
| t = 2.625 | 36,089 | 0.995 | 7.66 | 3.36 | 4.05 |
| t = 3 | 36,150 | 0.996 | 7.69 | 3.34 | 4.05 |
| t = 3.375 | 36,203 | 0.995 | 7.68 | 3.36 | 4.03 |
| t = 3.625 | 35,988 | 0.995 | 7.69 | 3.35 | 4.02 |
| t = 4 | 36,214 | 0.995 | 7.66 | 3.36 | 4.04 |
| t = 4.5 | 36,327 | 0.996 | 7.72 | 3.34 | 4.03 |
| t = 5 | 36,180 | 0.996 | 7.69 | 3.36 | 4.03 |
| t = 5.5 | 36,198 | 0.995 | 7.64 | 3.33 | 4.03 |
| t = 6.25 | 35,788 | 0.995 | 7.65 | 3.37 | 4.08 |

- **Auriga mocks: not built yet.** The star files `mock/au<N>_stars_mwframe.hdf5` are not on the drive (only the
  potentials were copied). The run driver builds each mock when its file appears.

**4. The runs** (`scripts/run_test2_g16_local.sh`; RUNNING since 2026-11-26 16:35).
- **Names:** run `test2_<t|auN>_sf_12p5pct_g16_axifix`, case `<galaxy>_g16_axifix` (added to
  `scan_omega_at_fixed_bar.CASES`).
- **Outputs:**
  - orbits and per-point files: `$MIRA_DR4_RUNS/<run>/`, on the drive's `runs/`;
  - logs: `runs/logs_test2_g16_axifix/`;
  - tables: `results/<run>/`.
- **Set-up,** as the 2026-11-05 pipeline:
  - 257-point focused design, Ω axis × Ω_true/26.02;
  - σ_DM 0.271;
  - search `--cadence-step 2`: saved at 50 Myr, 21 of 41 snapshots; the library keeps the 15 at t ≥ 0.25 Gyr;
  - rescore `sfratio`, K = 10, on the default grid and on geo20 (`--ring-scheme geo20 --z-max 2 --layer-width 2`);
  - √(2N) emulator posteriors of both columns, only for comparison with the old runs;
  - T1 per grid: `chi2_jitter_per_grid.py --case <galaxy>_g16_axifix --n 40`;
  - posteriors at T1: `compare_grid_strategies.py --truth <Ω_true> 27 1 1`.
- **Truth Ω_b:** for N-body, the simulation table's finite-difference column (Conventions), e.g. t = 7 25.20; for
  Auriga, `omega_truth` from `run_meta.json`.
- **Two queues:**
  - `search` runs 2 workers × 10 OpenMP threads;
  - `post` waits for each search, then rescores (3 workers) and runs the emulator, T1 and the posteriors.
  - Both run under `systemd-inhibit --what=idle:sleep`. `caffeinate` is macOS only.
- **Order:**
  1. t = 7, the PILOT: its T1 and posteriors are checked before the rest are trusted;
  2. t = 2, 3, 4, 5.5 (cluster-built components);
  3. the 7 intermediate snapshots;
  4. the 13 Auriga.
- **Correction to next step 0, step 4:** `rescore_empirical_selection.py --cadence-step K` thins whatever it loads.
  On a trajectory already saved at 50 Myr, `--cadence-step 2` therefore samples 100 Myr. The old t = 7 and Au18
  files hold 41 snapshots, so step 4 was right for them. The old t = 2.375 file holds 21, so `--cadence-step 2` would
  have thinned it to 100 Myr; whether its rescore did is unchecked. The new runs are rescored without it.
- **Machine:**
  - Intel i5-14500 (14 cores, 20 threads), 30 GB RAM.
  - AGAMA 1.0.156 integrates 877 orbits/s at 20 threads, 627 at 10.
  - The sfratio K = 10 rescore takes ~1 s per 10k orbits per grid.
- **Estimate** for 25 × 257 points plus rescores and T1: ~4–5 days. Disk: ~5 GB per run, ~130 GB in all, against
  446 GB free.

## 2026-11-27 — Pilot of the G < 16 re-run (t = 7): Ω_b recovered to −1%, 9.2% wide at T1 (6.8% on geo20); bug fixed in the T1 posterior step

**Run** `test2_t7_sf_12p5pct_g16_axifix`, from the 2026-11-26 (Linux workstation) entry.
- Mock: 36,140 stars, G < 16.
- Family: rebuilt t = 7.
- Timing:
  - search 16:36 → 20:15 (257 points);
  - rescore of both grids and √(2N) emulators by 20:56;
  - T1 (41 integrations, 10 grids) by 01:23.

**Bug fixed: `compare_grid_strategies.py` crashed** (`min()` of an empty array).
- The Ω bins used OSARG's fixed 15–45 grid whenever a run lay inside 15–45. The t = 7 design covers 18.2–37.7, so
  bins outside that were empty.
- The fixed grid is now used only when the run spans 15–45 (OSARG and steady-state runs: 15.01–44.95/44.98,
  unchanged). Any other run gets its own range, and an empty bin gives NaN.
- Re-run by hand for t = 7; the queue picks up the fixed file for the next galaxies.

**Also changed: `plot_corner_by_grid.py`.** For a mock-suite run without `design_box.json`, it now draws the run's
own prior box (focused box, Ω scaled) instead of OSARG's.
- t = 7 box: Ω 20.0–32.0, φ_b 15–39°, S 0.60–1.65, bar_frac 0.45–2.0.
- The driver now makes these corner plots too, but only in launches after 2026-11-27 01:40. The queues already
  running do not, so the corner plots of galaxies they finish are made separately.

**T1 per grid** (`results/chi2_jitter_per_grid_nbody_g16_axifix.csv`):
- default 34.0 (√(2N) 36.4);
- geo20 one layer 16.7 (√(2N) 26.1).
- For comparison, OSARG T1: 32.1 and 11.6.

**Posteriors.** Truth = the finite-difference value, 25.20.

| run | stars | family | grid, T | Ω_b | width | bias | φ_b [°] | S | bar_frac | LOO |
|---|---|---|---|---|---|---|---|---|---|---|
| `test2_t7_sf_12p5pct` (old) | 50,218 | defective | default, √(2N) | 24.83 (24.00–25.73) | 6.9% | −1.5% | 23.2 (17.5–29.9) | 1.09 | 0.78 | 1.06 |
| `..._clusteraxifix` (laptop, 11-25) | 50,218 | fixed | default, √(2N) | 25.40 (24.39–26.50) | 8.3% | +0.8% | 25.9 (21.9–30.0) | 0.90 | 1.32 | 0.96 |
| **`..._g16_axifix`** | 36,140 | fixed | default, √(2N) | 24.94 (23.83–26.22) | 9.6% | −1.0% | 25.7 (21.6–29.9) | 0.90 | 1.20 | 0.58 |
| **`..._g16_axifix`** | 36,140 | fixed | **default, T1 = 34.0** | **24.95 (23.86–26.16)** | **9.2%** | **−1.0%** | 25.8 (21.8–30.0) | 0.88 (0.76–1.20) | 1.25 (0.80–1.66) | 0.58 |
| **`..._g16_axifix`** | 36,140 | fixed | geo20, √(2N) | 24.98 (23.96–26.14) | 8.7% | −0.9% | 25.6 (21.9–29.8) | 0.97 | 1.09 | 0.51 |
| **`..._g16_axifix`** | 36,140 | fixed | **geo20, T1 = 16.7** | **24.97 (24.16–25.86)** | **6.8%** | **−0.9%** | 25.4 (22.5–28.6) | 0.93 (0.81–1.18) | 1.14 (0.79–1.51) | 0.51 |

- **Truth recovered.** The truth (25.20, 27°, 1, 1) lies inside 16–84% for all four parameters, on both grids.
- **φ_b–bar_frac correlation stays gone.** At T1 it is +0.08 (default) and +0.12 (geo20); the laptop fixed-family
  run had +0.09, the old defective one +0.70. S and bar_frac are anti-correlated, the bar length–strength trade (in
  the corner plot).
- **Hypothesis, untested:** the width ratio to the 50k fixed-family run at √(2N), 9.6 / 8.3 = 1.16, is about
  √(50,218 / 36,140) = 1.18. A sample-size effect would explain it, but this single pair does not establish it.
- **Pilot verdict:** the pipeline runs end to end on a mock-suite run, and the numbers agree with the laptop
  fixed-family run. The queue continues (t = 2 searched by 00:36; t = 3 running).

**Figures:**
- `figures/test2_t7_sf_12p5pct_g16_axifix_pattern_speed_posterior_by_grid.png`: Ω_b posteriors at T1, default and
  geo20.
- `figures/corner_plots_by_grid/test2_t7_sf_12p5pct_g16_axifix/01_current_default_0.3kpc_rings_3_layers.png`, and
  `.../07_geometric_20_rings_one_layer_z2.png`: full corner plots at T1.
- `figures/test2_t7_sf_12p5pct_g16_axifix_emulator_{corner,slices,loo}_logLs_<B>_sfratio{,_geo20_z2_dz2}.png`:
  √(2N) emulator corner, slices and leave-one-out checks.

**Speed:** 3 h 40 min (t = 7) and 4 h 21 min (t = 2) per search, running alongside the post-processing. That puts
the end of the 25 searches at ~4.2 days, around 2026-11-30/12-01 if the Auriga star files arrive in time.
**Corrected 2026-11-27 (next entry):** the post-processing, not the search, sets the pace, so the end is later.

## 2026-11-27 — G < 16 re-run, galaxy 2 of 25 (t = 2): Ω_b −2.3% at T1, truth inside, 16.6% wide; post-processing is the bottleneck

**Run** `test2_t2_sf_12p5pct_g16_axifix`.
- Mock: 36,185 stars, G < 16.
- Family: rebuilt t = 2 (check_family 1.63e-16).
- Timing:
  - search 2026-11-26 20:15 → 11-27 00:36;
  - post 01:23 → 05:59 (rescore and √(2N) emulators by 02:02, T1 02:02 → 05:57).
- Truth = finite-difference value 43.90. The old run's `run_meta.json` carried 44.25.
- Corner plots made by hand, since the running queue's driver predates that step:
  `python plot_corner_by_grid.py --run test2_t2_sf_12p5pct_g16_axifix --truth 43.89851037726599 27 1 1 --label "t2 G < 16 mock (36k), 12.5% distance error, own family (axi fixed)"`.

**T1 per grid** (`results/chi2_jitter_per_grid_nbody_t2_g16_axifix.csv`):

| grid | T1 | √(2N) |
|---|---|---|
| default | 54.8 | 36.4 |
| geo20 one layer | 23.6 | 26.1 |
| r0.5_z2 | 49.4 | |
| r0.5_z2_dz2 | 27.9 | |
| r1_z2_dz2 | 23.4 | |
| r0.5_z3_dz3 | 27.6 | |
| r0.3_z2_dz2 | 30.4 | |
| geo32 | 27.0 | |
| ilr01 | 30.2 | |
| geo20_z2 | 35.1 | |

On the default grid T1 is 1.5 × √(2N); for t = 7 it was 0.93 × (34.0 vs 36.4).

**Posteriors:**

| run | stars | family | grid, T | Ω_b | width | bias vs 43.90 | φ_b [°] | S | bar_frac | LOO |
|---|---|---|---|---|---|---|---|---|---|---|
| `test2_t2_sf_12p5pct` (old) | 50k | defective | default, √(2N) | 42.11 (40.03–44.46) | 10.5% | −4.1% | 17.6 (15.7–21.5) | 1.05 (0.92–1.17) | 0.76 (0.64–0.90) | |
| **`..._g16_axifix`** | 36,185 | fixed | default, √(2N) | 42.96 (39.98–46.21) | 14.5% | −2.1% | | | | 1.02 |
| **`..._g16_axifix`** | 36,185 | fixed | **default, T1 = 54.8** | **42.89 (39.42–46.55)** | **16.6%** | **−2.3%** | 23.1 (18.5–28.2) | 1.08 (0.88–1.29) | 0.80 (0.60–1.14) | 1.02 |
| **`..._g16_axifix`** | 36,185 | fixed | geo20, √(2N) | 42.27 (39.92–44.97) | 12.0% | −3.7% | | | | 0.78 |
| **`..._g16_axifix`** | 36,185 | fixed | **geo20, T1 = 23.6** | **42.00 (39.80–44.58)** | **11.4%** | **−4.3%** | 22.0 (18.2–26.3) | 1.13 (0.94–1.36) | 0.82 (0.66–1.12) | 0.78 |

- **Truth inside.** On the default grid, the truth (43.90, 27°, 1, 1) lies inside 16–84% for all four parameters.
  On geo20 the same holds except φ_b: 27° is just above 18.2–26.3.
- **The bar angle is no longer piled at the box edge.** The old run's φ_b was 17.6°, against the 15° edge; now it is
  23.1°. The φ_b–bar_frac correlation at T1 is +0.12 (default) and +0.21 (geo20).
- **The constraint is wide.** The emulator-free χ² profile (best χ² per 2.77-wide Ω bin above the best, in T1, Ω
  30.9 → 64.1) reads 12.0 4.1 1.8 **0.0 0.3 1.5 0.9** 7.2 9.5 13.0 13.9 19.0: flat within ~2 T1 from ~36 to ~50.
- **Hypothesis, untested:** the larger width than the old run (16.6% at T1 vs 10.5% at √(2N)) comes from the larger
  T1 and the smaller sample. The old run's narrower width came with φ_b against the box edge, so it may not be a
  real constraint.

**Figures:**
- `figures/corner_plots_by_grid/test2_t2_sf_12p5pct_g16_axifix/01_current_default_0.3kpc_rings_3_layers.png` and
  `.../07_geometric_20_rings_one_layer_z2.png`: full corner plots at T1, truth in orange.
- `figures/test2_t2_sf_12p5pct_g16_axifix_pattern_speed_posterior_by_grid.png`: Ω_b posteriors at T1.
- `figures/test2_t2_sf_12p5pct_g16_axifix_emulator_{corner,slices,loo}_logLs_<B>_sfratio{,_geo20_z2_dz2}.png`:
  √(2N) emulator checks.

**Timing correction: the post-processing sets the pace, not the search.**
- Post-processing takes 4 h 36 min per galaxy (t = 2), of which T1 takes 3 h 55 min (41 integrations of ~300 s on 4
  threads, beside the 20-thread search). A search takes 4.2–4.3 h (t3 4 h 13 min, t4 4 h 14 min).
- So the post queue falls behind by ~0.4 h per galaxy, and the earlier end date (2026-11-30/12-01) counted only the
  searches. Corrected end: around 2026-12-01/02.
- Status at 10:10 on 11-27:
  - searched: t7, t2, t3, t4;
  - t5.5 search 26% done;
  - fully done: t7, t2;
  - t3 at the last T1 integration, expected done ~11:00.

## 2026-11-27 — Auriga stars and potentials now on the laptop (`mock/`), with correct trial families for all 13

**User:** copy the Auriga potential and star files from the cluster to the laptop; check they are in place.
- **Copied by the user** (rsync from calx207 into the repo's git-ignored `mock/`):
  - `--exclude '*_axi.ini'`, so the cluster's defective axi files were not copied;
  - `--ignore-existing`, so the laptop's own Au18 files (2026-10-26/27, correct) were kept.
- **Star files:** `au{2,5,9,10,12,13,14,17,18,20,22,24,26,27,28}_stars_mwframe.hdf5`, 1.3 GB.
  - All open, with keys ParticleIDs, Z, age, mass, x, y, z, vx, vy, vz, all finite.
  - 1.48–3.00 M particles; 2.7–9.0e10 M☉ at R < 8 kpc, |z| < 3 kpc.
  - Au2 and Au13 have stars but no potential (as on the cluster). The mock catalogues were not copied.
- **Potentials:** `au<N>_potential/{dm,bh,stars,gas}.ini`, `summary.json`, `Au<N>_full.ini`, `Au<N>_baryon_full.ini`
  for the 12 cluster galaxies.
  - All 84 files have exactly the sizes of the cluster listing.
  - Each loads, and `Au<N>_full` = dm + bh + stars + gas exactly.
  - v_c at 1 / 3 / 5 / 8 kpc ranges from Au20 (181 / 206 / 196 / 205) to Au26 (382 / 385 / 327 / 310 km/s).
  - (A first comparison against the portable drive reported all 84 as different. The drive was not mounted, so every
    comparison failed on a missing file. WITHDRAWN.)
- **Axi files rebuilt on the laptop** (`potential_family.py --galaxy au<N>`, with `mmax=0` and the built-in check):
  - `check_family` gives m2/m0 = 1.2–1.8e-16 for all 13 (Au18: its existing laptop files); `Au<N>_baryon_axi.ini`
    is 45 KB (the cluster's was 1.16 MB).
  - Through `ssl.bar_aligned_potential`, the bar force at 4 kpc is 0.000 / 0.500 / 1.500 / 2.000 × the truth at
    bar_frac 0 / 0.5 / 1.5 / 2, turned 0.0°, in all 13.
  - So the laptop's 13 Auriga trial families are correct, which the cluster's are not.

## 2026-11-30 — G < 16 re-run, 19 of 25 done: Ω_b truth inside 16–84% in 18/19 on the default grid (T1), rms bias 3.7%; Auriga bar_frac below 1

**Status at 09:54 on 11-30**
- Searched: 22 of 25. au27 is searching; au28 is next.
- Fully done: 19:
  - all 12 N-body snapshots;
  - au5, au9, au10, au12, au14, au17, au18.
- au20 is in post-processing (T1).
- The Auriga star files arrived on 11-27, and the driver built each Auriga G < 16 mock in its turn. Each mock has
  35,686–36,260 stars, sky correlation 0.995–0.996, and median d / R / |b| within 0.05 kpc / 0.04 kpc / 0.04° of the
  DR3 G < 16 Miras (`queue_search.log`).
- The cluster components of the 7 intermediate snapshots were not copied. Those runs used the laptop-built
  components on the drive, whose families pass check_family (entry 2026-11-26, Linux workstation).
- Expected end: around the morning of 2026-12-01. Auriga post-processing takes 3.5–4.2 h per galaxy.

**Ω_b posteriors at T1** (truth: finite-difference Ω_b for N-body, `omega_truth` for Auriga). Old =
`test2_<g>_sf_12p5pct` (50k mock, defective family) at √(2N), the only temperature it has.

| galaxy | truth | default grid at T1 | width | bias | geo20 at T1 | bias | old (√(2N)) bias, width |
|---|---|---|---|---|---|---|---|
| t7 | 25.20 | 24.95 (23.86–26.16) | 9.2% | −1.0% | 24.97 (24.16–25.86) | −0.9% | −1.5%, 6.9% |
| t2 | 43.90 | 42.89 (39.42–46.55) | 16.6% | −2.3% | 42.00 (39.80–44.58) | −4.3% | −4.1%, 10.5% |
| t3 | 38.67 | 39.15 (36.84–41.72) | 12.5% | +1.3% | 38.58 (37.19–40.20) | −0.2% | +1.1%, 11.0% |
| t4 | 33.28 | 34.58 (31.35–37.39) | 17.5% | +3.9% | 34.42 (32.79–36.09) | +3.4% | +5.7%, 13.9% |
| t5.5 | 28.21 | 27.63 (25.42–30.81) | 19.5% | −2.0% | 28.71 (25.99–31.55) | +1.8% | −5.1%, 8.5% |
| t2.375 | 40.87 | 41.28 (38.16–44.60) | 15.6% | +1.0% | 41.17 (38.82–43.98) | +0.7% | +2.0%, 11.8% |
| t2.625 | 40.21 | 40.58 (37.56–43.89) | 15.6% | +0.9% | 39.79 (37.62–42.30) | −1.1% | +0.3%, 11.3% |
| t3.375 | 36.83 | 37.88 (35.48–40.93) | 14.4% | +2.9% | 37.66 (36.18–39.34) | +2.3% | +2.6%, 10.3% |
| t3.625 | 34.79 | 37.63 (34.64–40.65) | 16.0% | +8.2% | 37.28 (35.86–38.93) | +7.2% (outside) | +3.4%, 12.0% |
| t4.5 | 32.07 | 32.76 (30.25–35.03) | 14.6% | +2.1% | 33.23 (31.49–34.94) | +3.6% | +2.8%, 13.5% |
| t5 | 30.60 | 30.66 (27.87–33.15) | 17.2% | +0.2% | 30.32 (27.62–32.61) | −0.9% | −4.5%, 14.0% |
| t6.25 | 26.58 | 26.98 (24.89–29.68) | 17.7% | +1.5% | 27.04 (25.06–29.56) | +1.7% | −0.9%, 9.8% |
| au5 | 45.11 | 45.84 (41.45–50.57) | 19.9% | +1.6% | 45.14 (41.74–48.84) | +0.1% | +3.5%, 20.8% |
| au9 | 36.77 | 35.66 (33.89–37.81) | 11.0% | −3.0% | 35.36 (33.90–36.98) | −3.8% | −1.3%, 12.5% |
| au10 | 56.65 | 53.62 (50.68–56.78) | 11.4% | −5.3% | 53.11 (50.90–55.47) | −6.2% (outside) | +0.4%, 8.0% |
| au12 | 40.06 | 40.85 (36.44–45.27) | 21.6% | +2.0% | 40.67 (37.21–44.20) | +1.5% | +7.2%, 17.0% |
| au14 | 51.89 | 54.09 (50.10–57.94) | 14.5% | +4.3% | 54.83 (51.76–57.72) | +5.7% | +7.0%, 14.8% |
| au17 | 50.95 | 46.46 (43.79–48.91) | 11.0% | **−8.8% (outside)** | 46.60 (44.62–48.35) | −8.5% (outside) | −3.7%, 9.0% |
| au18 | 36.27 | 37.58 (33.33–40.53) | 19.1% | +3.6% | 39.25 (34.89–41.12) | +8.2% | +0.6%, 14.6% |

**Summary of the 19** (`python summarise_test2_g16_rerun.py`, also writing `results/test2_g16_axifix_summary.csv`;
re-run once all 25 are done):

| set | grid | mean bias | rms bias | median width | truth inside 16–84% | median T1 / √(2N) |
|---|---|---|---|---|---|---|
| N-body (12) | default, T1 | +1.4% | 3.0% | 15.8% | 12/12 | 1.15 |
| Auriga (7) | default, T1 | −0.8% | 4.7% | 14.5% | 6/7 | 0.55 |
| all 19 | default, T1 | +0.6% | 3.7% | 15.6% | **18/19** | 1.00 |
| all 19 | geo20, T1 | +0.5% | 4.2% | 10.9% | 16/19 | 0.57 |
| all 19, new | default, √(2N) | | 3.5% | 15.9% | | |
| all 19, old (50k, defective) | default, √(2N) | +0.8% | 3.7% | 11.8% | | |

**Findings:**
- **Accuracy unchanged, precision lower.** At the same temperature (√(2N)), the rms bias is 3.5% (new) vs 3.7%
  (old), but the median width is 15.9% vs 11.8%: a median ratio of 1.35.
  - **Hypothesis, untested:** sample size alone predicts √(50k / 36k) ≈ 1.18. The rest may be the defective family's
    spurious φ_b–bar_frac constraint going away. A test would be one galaxy with a 50k G < 16-shaped mock and the
    fixed family.
- **Coverage at T1, default grid: 18/19.** For calibrated 68% intervals one expects about 13, and P(≥ 18 | 19, 0.68)
  ≈ 0.007 if the runs were independent (they share the design). So on this suite the T1 intervals look
  conservative. This is not used to change T: CLAUDE.md, T is not calibrated on the mock suite.
- **The bar-angle problem stays gone.** The median |corr(φ_b, bar_frac)| at T1 is 0.05 (default) and 0.08 (geo20);
  the old t = 7 run had +0.70.
- **The worst case is au17, at −8.8%:** 46.46 (43.79–48.91) against 50.95, outside on both grids. The old run had
  −3.7%. au10 also moved, from +0.4% (old) to −5.3% (new).
- **Auriga bar_frac sits below 1.** The default-grid median is 0.58–0.71 for au5, au9, au10, au12, au14 and au17
  (au18: 1.04). Truth 1 lies outside 16–84% for au9, au10, au14 and au17. N-body runs all contain it: medians
  0.76–1.25.
  - Coverage, default grid: Ω_b 18/19, φ_b 17/19, S 17/19, bar_frac 15/19.
  - geo20: 16 / 11 / 13 / 13.
  - Cause not established. Hypothesis, untested: the Auriga trial potential's bar (the expansion of the particle
    bar) is stronger than what sets the stars' kinematics, so the stars prefer a weaker bar. A test: fit the
    Auriga potential's bar amplitude directly against the particles' density, m = 2 by radius.
  - Two facts from the T1 chains (default grid), checked on 11-30:
    - In au5, au9, au10, au12, au14 and au17, 9–24% of the bar_frac posterior lies within 0.05 of the box's lower
      edge (0.45). For au18, t7 and t4 it is 2%. So the box cuts these posteriors.
    - Ω_b correlates with bar_frac: +0.34 to +0.52 for those six, +0.70 for au18, +0.22 for t7 and +0.52 for t4.
      A low bar_frac therefore comes with a low Ω_b, as in au17 (corner plot).
    - Whether the low bar_frac causes au17's −8.8% is not established. A test would be the Ω_b posterior with
      bar_frac fixed at 1 (emulator conditional).

**Figures:**
- `figures/key_results_12p5pct/test2_g16_rerun_pattern_speed_recovery_by_galaxy.png`: Ω_b − truth (% of truth),
  median and 16–84%, per galaxy. It shows the default grid at T1, geo20 at T1, and the old run at √(2N).
- `figures/corner_plots_by_grid/test2_<g>_sf_12p5pct_g16_axifix/{01_current_default_0.3kpc_rings_3_layers,07_geometric_20_rings_one_layer_z2}.png`:
  full corner plots at T1, truth in orange. All 19 finished runs. For t3 onward they were drawn by hand on 11-30,
  since the running driver predates the corner step.
- `figures/test2_<g>_sf_12p5pct_g16_axifix_pattern_speed_posterior_by_grid.png`: Ω_b posteriors at T1, per galaxy.
- `figures/mock_validation/test2_<g>_mock_selection_vs_dr3_miras_G_below_16_sigmaDM0.271.png`: each G < 16 mock
  against the DR3 G < 16 Miras.

## 2026-11-30 — Were the Auriga re-runs done in the rebuilt families? Yes (orbit replay). The low bar_frac was there before, hidden by the defect; controlled experiments started

**User:** check that the Auriga runs really were changed correctly. The bar strength of most Auriga galaxies is
underestimated and the posteriors look abnormal, which the previous runs did not show. If the code is right, find
out with controlled-variable experiments why the kinematics favour the low bar strength. Also: the libraries must be
saved.

**The libraries are saved.**
- The 24 runs that have finished searching each hold 257 `traj_NNN.npy` and 257 `fourier_NNN.npz` in
  `<drive>/runs/test2_<g>_sf_12p5pct_g16_axifix/`, 4.8–5.3 GB per run. The trajectories cover 36k stars × 21
  snapshots (0–1 Gyr, 50 Myr), float32.
- au27 is searching (228 so far), and au28 is next. The drive has 306 GB free.
- **WITHDRAWN (said in chat only):** "the new runs saved no trajectories". That came from a listing truncated to
  10 lines.

**1. The runs used the rebuilt families: orbit replay** (`check_g16_rerun_used_fixed_families.py` →
`results/g16_rerun_family_replay.csv`).
- Method: 400 saved orbits per design point, restarted from t = 0 and integrated 4 saved steps (200 Myr) through
  `ssl.bar_aligned_potential`. Each orbit was run in the rebuilt family (`mock/<g>_potential`) and in the defective
  one kept beside it (`mock/<g>_potential_defective_2026-11`).

| galaxy | design points | rebuilt: median offset at 50 / 200 Myr | defective: at 50 / 200 Myr |
|---|---|---|---|
| au17 | bar_frac 2.00 (S 0.88), 1.97 (S 1.24) | 1.4e-6 / 9.5e-4; 9.9e-7 / 6.9e-4 kpc | 0.75 / 2.0; 1.5 / 3.2 kpc |
| au9 | same | ≤ 7.2e-7 / ≤ 4.5e-4 kpc | 0.60 / 1.6; 1.1 / 3.0 kpc |
| au10 | same | ≤ 1.0e-6 / ≤ 6.9e-4 kpc | 0.78 / 1.9; 1.7 / 3.7 kpc |
| N-body t = 4 | same | ≤ 3.0e-6 / ≤ 6.6e-4 kpc | 0.52 / 1.5; 0.90 / 2.9 kpc |
| control, all four | bar_frac 1, S 1 (both families the same potential) | identical in both | identical in both |

- The family files themselves (`results/trial_family_check_after_axi_rebuild.csv`, all 13 Auriga): the bar force
  at R = 4 kpc relative to bar_frac = 1 is 1.0e-4, 0.500, 1.500, 2.000 at bar_frac 0, 0.5, 1.5, 2. The bar turns by
  ≤ 1.5e-5°.

**2. The old runs ALSO put Auriga's bar_frac below 1.** Entry 2026-11-05, √(2N), defective family:
- Au17 0.59, Au9 0.73, Au10 0.78, Au24 0.72, Au26 0.75, Au27 0.79, Au18 0.94.
- New run, at T1: Au17 0.60, Au9 0.58, Au10 0.58, Au18 1.04.
- What changed is what bar_frac means. In the defective family, bar_frac 0.5 kept 0.89 of the true bar force and
  turned the bar by 13.5° (entry 2026-11-26). So the old low bar_frac hardly weakened the bar, and the old A2/A0
  recovery looked right.
- In the rebuilt family, bar_frac scales the bar force exactly, so the same preference now shows as a bar that is
  20–36% too weak in A2/A0.
- So the preference for a weak bar is not new; the defect hid it.

**3. Controlled-variable experiments** (`bar_strength_bias_experiments.py`, running; results in
`results/bar_strength_bias/`).
- Each experiment is a scan in bar_frac (0.4, 0.6, 0.8, 1, 1.25) at fixed truth Ω_b, φ_b = 27°, S = 1, scored
  exactly as the pipeline does. It records where χ² has its minimum and which moments pull it there.
- Arms, each changing one thing:
  - `observed`: the run's data.
  - `noerror`: the same stars at true positions.
  - `perfect`: no error, no selection, 36k uniform stars.
  - `steady`: the perfect stars mixed 2 Gyr in the true potential, a steady state by construction.
- Galaxies: au17 and au9 (biased), au18 (unbiased Auriga), N-body t = 4 (control).
- Estimated time: ~1 h per galaxy, longer while the suite's queues share the machine.

## 2026-11-30 — Pattern-speed recovery and A2/A0 profiles of the 19 finished galaxies (user's figures)

**User:** a new pattern-speed comparison (white background; N-body and Auriga in two colours and markers) and the bar
A2 profile plot, for the galaxies that have finished.
- Script: `python plot_test2_g16_recovery_figures.py --n-draw 300 --workers 8`, taking 8.5 min. The profiles rebuild
  the trial potential at 300 T1-posterior draws per galaxy (default grid).
- Figures:
  - `figures/key_results_12p5pct/test2_g16_rerun_pattern_speed_recovered_vs_true_nbody_and_auriga.png`;
  - `figures/key_results_12p5pct/test2_g16_rerun_bar_strength_profile_A2_over_A0_truth_vs_recovered.png`.
- Tables: `results/test2_g16_axifix_bar_strength_peaks.csv`; curves in `results/test2_g16_axifix_bar_strength_profiles.npz`.

**Pattern speed:**
- N-body (12): mean |bias| 2.3%, truth inside 16–84% in 12/12.
- Auriga (7): mean |bias| 4.1%, truth inside in 6/7.
- All 19: mean bias +0.6%, rms 3.7%.

**A2/A0 peak** (peak of the median curve vs the true peak):

| set | mean error | mean \|error\| | truth inside the 16–84% band, share of 1–6 kpc | mean band width |
|---|---|---|---|---|
| N-body (12) | −9.1% | 13.6% | 94% | 0.32 |
| Auriga (7) | **−27.5%** | 27.5% | **59%** | 0.25 |

- Auriga, per galaxy:
  - au5 −37%, au9 −36%, au10 −33%, au12 −29%, au14 −28%, au17 −30%, au18 −0%.
  - Coverage over 1–6 kpc: au9 16%, au10 44%, au14 48%, au17 48%.
- N-body:
  - t2 −33% and t2.375 −45% are low too, but inside wide bands (coverage 88% and 92%).
  - The rest lie between −21% and +15%, with coverage 88–100%.

## 2026-11-30 — Why is A2/A0 underestimated? First findings: it tracks the true bar strength (N-body too), and the dispersion quadrupoles pull it

**User:** many galaxies have the A2 profile underestimated; find out why, and what causes it.

**1. It is the strongest bars, not Auriga as such.** Peak error against the true peak A2/A0
(`results/test2_g16_axifix_bar_strength_peaks.csv`; inline analysis, numbers below):
- True peak ≤ 0.65 (au18, au5 and 11 N-body): −21% to +15%, except au5 at −37%.
- True peak ≥ 0.69: all seven are low by 29–45%.
  - Auriga: au12 (0.74) −29%, au14 (0.83) −28%, au17 (0.86) −30%, au9 (0.96) −36%, au10 (1.09) −33%.
  - N-body: t2.375 (0.69) −45%, t2 (0.89) −33%.
- Rank correlation over all 19: −0.63 (p = 0.004). Within each suite: N-body −0.38 (p = 0.23), Auriga −0.39
  (p = 0.38).

**2. At the truth, au17's own data prefer bar_frac ≈ 0.8** (`bar_strength_bias_experiments.py`, `observed` arm, at
Ω_b 50.95, φ_b 27°, S 1).

| bar_frac | 0.4 | 0.6 | 0.8 | 1.0 |
|---|---|---|---|---|
| χ² (N = 697) | 1544.7 | 1215.3 | **1110.4** | 1225.5 |

- Δχ² = 115 between 0.8 and 1, i.e. 5.6 T1 (T1 20.7).
- The χ² change from bar_frac 1 to 0.8, per moment (field blocks, so an approximation; sum −92 vs joint −115):

  | moment | R < 3 kpc | 3–6 kpc |
  |---|---|---|
  | σ_R² m2,4 | −13.5 | −27.7 |
  | σ_φ² m2,4 | −7.4 | −26.2 |
  | ⟨v_R⟩ m2,4 | −15.4 | +0.4 |
  | ⟨v_φ⟩ m0,2,4 | −3.3 | +1.6 |

- So mostly the m = 2,4 structure of the velocity DISPERSIONS at 3–6 kpc, and the inner ⟨v_R⟩: the f = 1 model
  makes more of it than the data have.

**3. Candidates checked without integration:**
- **Young stars (Auriga forms stars, the N-body does not).** Not supported. The mass fraction younger than 2 Gyr
  (R < 8, |z| < 3) is au17 7.6%, au9 3.4%, au10 18.8%, and au18 (unbiased) 5.7%. The au17 G < 16 mock has 8.3%.
- **An evolving bar (N-body).** Not supported by the bar table (`mock/Nbody/bar_strength_and_pattern_speed.csv`).
  The rank correlation of the A2 error with the change in bar strength over the previous 0.5 or 1 Gyr, the next
  0.5 Gyr, or with dΩ/dt is +0.19, +0.15, −0.06 and +0.20 (all p > 0.5). The table's global bar strength is
  0.41–0.48 at all twelve snapshots.
- **Halo shape.** Not testable here: the model's Auriga halo is spherical by design (`build_auriga_potential.py`),
  the real one is not, and the DM particles are not on the drive.

**Running:**
- Steady-state and perfect-data arms for au17, then t = 4, au9 and au18.
- N-body t = 2 (strong bar, −33%), starting when the suite's search queue ends.
- The steady-state arm decides between a method bias at strong bars and real kinematics that are not a steady state
  of the rigidly rotating potential.

## 2026-11-30 — A2/A0 underestimate: the pipeline is unbiased on a steady state; the real strong-bar kinematics are not one (au17), and the potential's bar force is right (N-body)

**1. au17, bar_frac scan at the truth** (Ω_b 50.95, φ_b 27°, S 1; `bar_strength_bias_experiments.py --galaxy au17`;
`results/bar_strength_bias/au17_{observed,perfect,steady}.csv`). χ² minus the arm's minimum:

| arm | stars | 0.4 | 0.6 | 0.8 | 1.0 | 1.25 | minimum |
|---|---|---|---|---|---|---|---|
| observed (G < 16, 12.5%, selection) | 36,012 | 434.3 | 104.9 | **0** | 115.1 | 359.3 | 0.8 |
| perfect (no error, no selection) | 36,000 | 814.8 | 33.1 | **0** | 164.2 | 1158.7 | 0.8 |
| steady (perfect stars mixed 2 Gyr in the true potential) | 34,303 | 734.0 | 353.0 | 42.4 | **0** | 363.5 | 1.0 |

- **The distance errors and the selection are not the cause:** perfect data prefer 0.8 as well.
- **The method recovers the truth when the data are a steady state of the trial potential.**
- So au17's real stars are not a steady state of their own potential rotating rigidly. They look like the steady
  state of a weaker bar.

**2. The N-body potential's bar force matches the simulation's own forces** (inline check; per 0.5-kpc ring,
0.5–6 kpc, star particles with |z| < 0.5; the simulation's softened `acc_sim` against the trial potential at
bar_frac = S = 1, spherical halo):

| snapshot | A2 error | actual / model torque F_φ | actual / model non-axisymmetric F_R |
|---|---|---|---|
| t = 2 | −33% | 1.04–1.09 | 0.99–1.04 |
| t = 2.375 | −45% | 0.99–1.06 | 0.93–1.06 |
| t = 3 | −21% | 1.02–1.06 | 0.99–1.04 |
| t = 4 | +5% | 1.01–1.04 | 0.99–1.05 |
| t = 7 | 0% | 1.00–1.05 | 0.98–1.06 |

- Correlations between actual and model torque are 0.97–0.99 inside 4 kpc.
- The stars feel the bar the model has at bar_frac = 1; if anything the actual torque is 0–9% stronger.

**3. The real halo's m = 2 is small and along the bar** (inline check; N-body `dm.ini` against the baryons, F_R m = 2
at R = 1–5 kpc):
- The halo is 2–7% of the baryons' (13–23% only at R = 2, where the bar's own m = 2 F_R passes through a node).
- Projected onto the bar it is +0.02 to +0.07 at R = 3–5 kpc.
- Omitting it would make the model need bar_frac > 1, not < 1.

**4. The real system fluctuates fast.** In the simulation's own snapshots, t = 2.000 → 2.125 (0.12 Gyr):
- σ_R² m = 2 at 3–6 kpc 1019 → 525 (km/s)²;
- σ_φ² m = 2 866 → 584;
- A2_max 0.472 → 0.430.
- The full comparison of real and rigid evolution is running (`real_vs_rigid_bar_evolution.py --times 2 7`).

## 2026-11-30 — Auriga potentials against the Arepo snapshots: the density (and its A2/A0 ≈ 1) is right; the bar POTENTIAL inside 1.5 kpc is 15–40% stronger than the one Arepo's stars felt

**User:** check whether the Auriga galaxies whose bar strength is underestimated have their bar potential computed
correctly; A2/A0_max ≈ 1 looks implausibly strong. The z = 0 snapshots are on `/run/media/hanzhang/Extreme SSD/
Auriga_simulation/halo_<N>/snapdir_127`; they store every particle's Arepo `Potential`, but no acceleration or run
parameters.

**Check:** `check_auriga_bar_potential_vs_arepo.py --halos 5 9 10 12 14 17 18 20 22 24 26 27 28`, ~15 s per halo →
`results/auriga_bar_potential_vs_arepo.csv`, `figures/bar_strength_bias/auriga_bar_potential_and_density_vs_arepo.png`.
Everything is in the MW-like frame of each stars file.
- **Potential.** At the star particles (no wind) with |z| < 0.5 kpc, per 0.5-kpc ring, compare
  Φ_Arepo − Φ_model,axi (minus its ring mean) with Φ_model − Φ_model,axi. The least-squares slope is the
  Arepo-to-model ratio of the bar potential. The model is the trial family at bar_frac = S = 1.
- **Density.** A2/A0 of the star + gas particles in the slab |z| < 0.25 kpc, against the model's baryon density in
  the same slab.

| galaxy | re-run A2 peak error | Arepo/model bar potential, 0.5–1 / 1–1.5 / 1.5–2 kpc | 3–6 kpc | slab A2/A0 peak, particles vs model |
|---|---|---|---|---|
| au5 | −37% | 0.63 / 0.76 / 0.87 | 1.01–1.19 | 0.765 vs 0.764 |
| au9 | −36% | 0.71 / 0.78 / 0.90 | 0.98–1.09 | 1.185 vs 1.174 |
| au10 | −33% | 0.62 / 0.75 / 0.88 | 0.95–1.14 | 1.248 vs 1.232 |
| au12 | −29% | 0.61 / 0.76 / 0.89 | 1.07–1.29 | 0.839 vs 0.834 |
| au14 | −28% | 0.61 / 0.76 / 0.91 | 1.02–1.04 | 0.865 vs 0.874 |
| au17 | −30% | 0.68 / 0.79 / 0.91 | 1.03–1.09 | 1.044 vs 1.002 |
| **au18** | **0%** | **0.84 / 0.90 / 1.01** | 1.07–1.13 | 0.680 vs 0.689 |
| au20 | (pending) | 0.76 / 0.84 / 1.01 | 1.29–1.65 | 1.099 vs 1.077 |
| au22 | | 0.79 / 0.83 / 0.89 | 1.00–1.15 | 0.866 vs 0.873 |
| au24 | | 0.69 / 0.68 / 0.81 | 0.94–0.96 | 1.389 vs 1.394 |
| au26 | | 0.64 / 0.78 / 0.90 | 0.98–1.10 | 0.885 vs 0.892 |
| au27 | | 0.58 / 0.77 / 0.88 | 0.98–1.05 | 0.952 vs 0.953 |
| au28 | | 0.67 / 0.82 / 0.91 | 0.96–1.02 | 1.113 vs 1.114 |

- **The density is computed correctly.** The model's slab A2/A0 matches the particles' to ≤ 0.04 at the same
  radius. So A2/A0 ≈ 1 (up to 1.39 for au24) is real: the thin baryonic midplane of these bars. The A2/A0 profile
  figure divides by the total midplane density, spherical halo included, which gives 0.52–1.24.
- **The bar potential is not the one the stars moved in.** Inside 1.5 kpc, Arepo's non-axisymmetric potential is
  0.58–0.84 (0.5–1 kpc) and 0.68–0.90 (1–1.5 kpc) of the model's, in all 13 galaxies.
  - The central well is shallower as well: the ring-mean Φ relative to 3 kpc has an Arepo/model ratio of
    0.87–0.92 at 0.5–1 kpc.
  - Outside 2 kpc they agree to within ~10% (au12 and au20 have Arepo stronger at large R).
- **The unbiased au18 has the smallest inner mismatch** (0.84 / 0.90). The six biased galaxies have 0.61–0.71 /
  0.75–0.79.
- **Hypothesis, being tested:** Arepo's gravitational softening. At level 4 it is ε = 369 pc (Plummer-equivalent;
  spline kernel radius 1.03 kpc). The model's CylSpline is the unsoftened potential of the particles.
  - The test: a softened family for au17 (`build_softened_auriga_family.py`, particles smeared over the spline
    kernel, in `mock/au17_potential_softened_test`). First check it against Arepo, then rerun the bar_frac scan in it.
- **N-body contrast:** the N-body family matched the simulation's own (softened) forces to 1.00–1.09 in every ring
  down to 0.5 kpc. Its bars also peak further out (2.5–3.5 kpc).

## 2026-11-30 — The two recovery figures redrawn from the geometric 20-ring grid's posterior (user); bar_frac scans stopped

**User:** which posterior did the A2/A0 profile figure use? It should be the geometric grid. Also: stop the other
bar-strength scans and leave the computing power to the softening tests, but do not touch the suite's runs.
- **Both figures had used the default grid** (0.3 kpc rings, 3 layers, at its T1).
- `plot_test2_g16_recovery_figures.py` now takes `--grid geo20|default`, with geo20 as the default. The geo20 files
  carry `_geometric20_grid`; the default-grid files keep their names.
- Redrawn for the 20 finished galaxies (au20 added; 300 draws):
  - `figures/key_results_12p5pct/test2_g16_rerun_bar_strength_profile_A2_over_A0_truth_vs_recovered_geometric20_grid.png`
  - `figures/key_results_12p5pct/test2_g16_rerun_pattern_speed_recovered_vs_true_nbody_and_auriga_geometric20_grid.png`
- Geo20 numbers, against the default grid (19 galaxies):

  | set | peak A2/A0, mean error | truth inside the band, share of 1–6 kpc |
  |---|---|---|
  | N-body (12) | −10.6% (default −9.1%) | 87% (default 94%) |
  | Auriga (8) | −19.3% | 49% |
  | Auriga, the six biased ones | −24% to −37% | 8–56% |

  - au18 +16% and au20 +9% (inside the band over 100% and 92% of 1–6 kpc).
  - Ω_b: N-body mean |bias| 2.3%, truth inside 11/12; Auriga 4.6%, inside 6/8. All 20: mean +0.4%, rms 4.2%.
- The final-figures job at the end of the queue now makes both grid versions for all 25.
- **Stopped** (user): the bar_frac scan batches and the real-vs-rigid run. The suite's queues were not touched.
  - Saved: au17 (three arms), N-body t = 4 `observed` (χ² − min: 0.4 388.2, 0.6 205.2, 0.8 107.4, **1.0 0**,
    1.25 10.4 — the unbiased snapshot comes out at the truth), and the t = 2 real-vs-rigid series
    (`results/real_vs_rigid_bar_evolution_t2.csv`).
  - In the real t = 2 simulation, σ_R² m = 2 at 3–6 kpc runs 1019, 525, 661, 592, 741, 462, 813, 584, 834 (km/s)² at
    0.12-Gyr steps. The same stars in the rigid potential give 986, 741, 1006, 940, 904, 815, 854, 914, 860. Not
    interpreted further (stopped).

## 2026-11-30 — Softening test 1: with Arepo's softening, au17's trial potential matches Arepo's at all radii

**User:** this is probably the main reason. Stop the other scans and run the two softening tests.

**Built:** `python build_softened_auriga_family.py --halo 17` (118 min) → `mock/au17_potential_softened_test/`; the run's
own family is untouched.
- Every star (2,127,531) and gas cell (420,515) inside the CylSpline grid is replaced by 8 copies drawn from the
  cubic-spline kernel of radius 2.8ε. ε = 0.369 kpc, the Auriga level-4 Plummer-equivalent softening (Grand et al.
  2017).
- stars.ini and gas.ini were rebuilt from these with the same grid, dm.ini and bh.ini copied, and the family files made
  by `potential_family.build_files`. check_family 1.55e-16.

**Check:** `python check_auriga_bar_potential_vs_arepo.py --halos 17 --pot-suffix _softened_test` →
`results/auriga_bar_potential_vs_arepo_softened_test.csv`,
`figures/bar_strength_bias/auriga_bar_potential_and_density_vs_arepo_softened_test.png`.

| R [kpc] | 0.5–1 | 1–1.5 | 1.5–2 | 2–2.5 | 2.5–6 |
|---|---|---|---|---|---|
| Arepo/model bar potential, run's family (unsoftened) | 0.68 | 0.79 | 0.91 | 1.00 | 1.03–1.09 |
| Arepo/model bar potential, softened family | **1.08** | **1.07** | **1.08** | **1.09** | **1.09–1.11** |

- The correlation is 1.00 in every ring.
- The ring-mean Φ relative to 3 kpc now has an Arepo/model ratio of 0.977–0.999 (unsoftened: 0.897 at 0.5–1 kpc).
- So the softening accounts for the whole inner mismatch.
- What remains is a uniform ~9% excess of Arepo's bar potential at all radii. Hypothesis, untested: the real halo's
  m = 2, which the spherical model halo leaves out.
- The softened model's total midplane A2/A0 peak is 0.732 at 1.7 kpc (unsoftened 0.863 at 1.1 kpc). Its thin-slab
  baryon A2/A0 peak is 0.951, against 1.044 for the particles, since softening also smooths the density the
  potential corresponds to.

**Test 2, running:** the bar_frac scan of au17 in the softened family, `perfect` and `observed` arms
(`bar_strength_bias_experiments.py --galaxy au17 --arms <arm> --pot-suffix _softened_test`).

## 2026-11-30 — The softened A2/A0 truth against the recovery: the mean offset disappears (−19% → +1%), the per-galaxy scatter stays

**User:** plot the softened (smoothed) A2/A0 profile of the model and compare it with the recovery.

**Method:** `python plot_softened_truth_vs_recovered_A2.py`, 30 s →
`figures/bar_strength_bias/auriga_A2_softened_truth_vs_recovered.png`, `results/softened_truth_A2_profiles.csv`.
- Arepo's softened potential is the potential of the kernel-smoothed mass. So the softened truth is the midplane
  A2/A0 of the star + gas mass, binned at 0.05 kpc for |z| < 1.2 kpc and convolved by FFT with the spline kernel
  (h = 1.03 kpc). The model's spherical halo and black hole are added, as in the A2/A0 figure's truth.
- Check against the fully rebuilt softened au17 family: peak 0.722 vs 0.732, both at 1.7 kpc; max |difference|
  0.034 over 0.3–8 kpc.
- Recovered: the geo20 T1 bands of `plot_test2_g16_recovery_figures.py`, i.e. the unsoftened family at 300
  posterior draws.

| galaxy | truth peak unsoftened → softened | recovered peak | error vs unsoftened → vs softened | truth inside the band, 1–6 kpc |
|---|---|---|---|---|
| au5 | 0.638 (1.5) → 0.487 (1.7) | 0.419 (1.7) | −34% → −14% | 44% → 92% |
| au9 | 0.960 (2.5) → 0.814 (2.3) | 0.603 (1.9) | −37% → −26% | 8% → 20% |
| au10 | 1.095 (2.5) → 0.941 (2.5) | 0.813 (4.1) | −26% → −14% | 24% → 20% |
| au12 | 0.741 (1.5) → 0.557 (1.5) | 0.497 (1.7) | −33% → −11% | 56% → 80% |
| au14 | 0.829 (1.1) → 0.574 (1.5) | 0.634 (1.3) | −24% → +11% | 32% → 100% |
| au17 | 0.861 (1.1) → 0.722 (1.7) | 0.637 (4.9) | −26% → −12% | 36% → 52% |
| au18 | 0.530 (1.1) → 0.465 (1.5) | 0.618 (1.5) | +16% → +33% | 100% → 68% |
| au20 | 0.930 (1.3) → 0.713 (1.5) | 1.010 (1.5) | +9% → +42% | 92% → 100% |
| **mean** | | | **−19.3% → +1.1%** | **49% → 66%** |

(Peak positions in kpc in brackets.)
- **Softening lowers the true peak by 12–31%.** The softened peaks are 0.47–0.94, so the bars are still strong but
  no longer ≈ 1.1.
- **The systematic offset goes away:** mean peak error −19% → +1%. The scatter does not: rms 27% → 23%.
  - Four of the six biased galaxies come within ±14% (au5, au10, au12, au17), and au14 goes to +11%.
  - au9 stays 26% low.
  - au18 and au20, which matched the unsoftened truth, now sit above the softened one at the peak (+33%, +42%).
    Their bands still contain it over 68% and 100% of 1–6 kpc.
- **Hypothesis, untested:** the remaining galaxy-to-galaxy differences come partly from the family. It is the
  unsoftened bar rescaled by bar_frac and stretched by S, so it cannot take the softened shape (centre smoothed,
  outside unchanged); a posterior can only compromise between the two.
  - The clean test is to fit with softened families. au17's scan is running (test 2).

## 2026-11-30 — Softening test 2: in the softened family au17's kinematics prefer bar_frac ≈ 1. CAUSE of the Auriga A2/A0 underestimate: the trial potentials ignore Arepo's softening

**Run:** `bar_strength_bias_experiments.py --galaxy au17 --arms perfect|observed --pot-suffix _softened_test`, in
parallel, 60–106 s per point → `results/bar_strength_bias/au17_{perfect,observed}_softened_test.csv`. Fixed at the
truth: Ω_b 50.95, φ_b 27°, S 1. χ² minus the arm's minimum:

| family | arm | 0.4 | 0.6 | 0.8 | 1.0 | 1.25 | parabola minimum | χ² at the best point |
|---|---|---|---|---|---|---|---|---|
| unsoftened (the run's) | perfect | 814.8 | 33.1 | 0 | 164.2 | 1158.7 | 0.73 | 1144.3 |
| **softened** | perfect | 1508.5 | 585.1 | 116.0 | **0** | 239.2 | **0.98** | **994.5** |
| unsoftened (the run's) | observed | 434.3 | 104.9 | 0 | 115.1 | 359.3 | 0.80 | 1110.4 |
| **softened** | observed | 691.5 | 326.1 | 131.4 | **0** | 22.7 | **1.10** | **1041.5** |

(The parabola is through the three lowest points.)
- **In the softened family the data prefer the true bar strength:** 0.98 on perfect data, 1.10 on the run's mock.
  - 1.10 matches the uniform ~9% by which Arepo's bar potential exceeds the softened model's (test 1).
- **The softened family also fits the same stars better:** Δχ² = 150 (perfect) and 69 (observed) at the best
  point.
- **Conclusion (au17, with tests 1 and 2):** the Auriga trial potentials are unsoftened expansions, while Arepo moved
  the stars with ε = 369 pc softening. Inside ~1.5 kpc the stars felt a bar 15–40% weaker than the model's, and the
  fit lowered bar_frac to match.
  - The Auriga A2/A0 underestimate in the G < 16 re-run, and the low Auriga bar_frac of the old runs (hidden there by
    the defect), come from this.
  - All 13 Auriga galaxies have the same inner mismatch (0.58–0.84 at 0.5–1 kpc). au18, the unbiased one, has the
    mildest.
- **Not explained by this:** the N-body t = 2 and t = 2.375 underestimates. There the family matched the
  simulation's own (softened) forces to 1.00–1.09.
- **Consequence for the Auriga results of the re-run:**
  - Ω_b, φ_b, S and bar_frac all come from libraries integrated in the unsoftened families.
  - Ω_b correlates with bar_frac (+0.34 to +0.70 in the Auriga T1 posteriors), so the Auriga Ω_b may shift too.
  - To be redone with softened families: proposal to the user, not started.

## 2026-11-30 (22:15) — G < 16 re-run COMPLETE, 25 of 25. Final numbers; the Auriga ones carry the softening problem

**Status:**
- Searches ended at 15:06 (au28), post-processing at 22:08. Once the searches were over, post-processing took about
  1.5 h per galaxy instead of 3.5–4.6 h.
- No galaxy was skipped.
- The final-figures job ran at 22:10–22:15: the T1 corner plots of au20–au28, `summarise_test2_g16_rerun.py`, and
  `plot_test2_g16_recovery_figures.py` on both grids.
- Libraries on the drive: 25 × 257 `traj_NNN.npy` + `fourier_NNN.npz` in `runs/test2_<g>_sf_12p5pct_g16_axifix/`.

**Pattern speed at T1** (`results/test2_g16_axifix_summary.csv`):

| set | grid | mean bias | rms bias | median width | Ω_b inside 16–84% (φ_b, S, bar_frac) |
|---|---|---|---|---|---|
| N-body (12) | default | +1.4% | 3.0% | 15.8% | 12 (12, 12, 12) |
| Auriga (13) | default | −2.3% | 4.8% | 14.9% | 10 (9, 9, 6) |
| all 25 | default | −0.5% | 4.1% | 15.6% | 22 (21, 21, 18) |
| N-body (12) | **geo20** | +1.1% | 3.0% | 10.9% | 11 (9, 11, 12) |
| Auriga (13) | **geo20** | −2.2% | 5.4% | 11.7% | 9 (5, 5, 2) |
| all 25 | **geo20** | −0.6% | 4.4% | 11.4% | 20 (14, 16, 14) |

- **Against the old runs, same temperature √(2N), default grid, all 25:** rms bias 3.85% now vs 3.78% before; median
  width 16.0% vs 12.0% (ratio 1.35).
- **Auriga Ω_b outside 16–84% on geo20** (all four also have bar_frac 0.50–0.60):

  | galaxy | Ω_b, geo20 | truth | bias | bar_frac |
  |---|---|---|---|---|
  | au10 | 53.11 | 56.65 | −6.2% | 0.54 |
  | au17 | 46.60 | 50.95 | −8.5% | 0.60 |
  | au22 | 45.29 | 49.00 | −7.6% | 0.54 |
  | au26 | 60.35 | 65.14 | −7.4% | 0.50 |

- **Across the 13 Auriga the Ω_b bias tracks the bar_frac median:** Spearman +0.63 (p = 0.021) on geo20, +0.54
  (p = 0.055) on the default grid. On geo20 the 10 galaxies with bar_frac < 0.7 average −2.9%, the 3 above +0.3%.
  - **Hypothesis, untested:** the softening problem also pulls the Auriga Ω_b low, through the Ω_b–bar_frac
    correlation. The softened re-run would test it.

**A2/A0 peak** (`results/test2_g16_axifix_bar_strength_peaks[_geometric20_grid].csv`):

| set | grid | mean error | truth inside the band, share of 1–6 kpc |
|---|---|---|---|
| N-body | geo20 | −10.6% | 87% |
| Auriga | geo20 | −21.4% | 46% |
| N-body | default | −9.1% | 94% |
| Auriga | default | −23.6% | 65% |

**Softened truth, all 13 Auriga** (`plot_softened_truth_vs_recovered_A2.py`, geo20 bands;
`figures/bar_strength_bias/auriga_A2_softened_truth_vs_recovered.png`):
- Mean peak error −21.4% → **−1.9%**; truth inside the band 46% → 64%.
- The last five galaxies, error vs unsoftened → vs softened:

  | galaxy | error | truth inside the band |
  |---|---|---|
  | au22 | −42% → −32% | 40% → 48% |
  | au24 | +8% → +37% | 56% → 60% |
  | au26 | −35% → −15% | 0% → 0% |
  | au27 | −31% → −11% | 68% → 88% |
  | au28 | −23% → −13% | 48% → 100% |

**Figures:**
- `figures/key_results_12p5pct/test2_g16_rerun_pattern_speed_recovered_vs_true_nbody_and_auriga[_geometric20_grid].png`
- `figures/key_results_12p5pct/test2_g16_rerun_bar_strength_profile_A2_over_A0_truth_vs_recovered[_geometric20_grid].png`
- `figures/key_results_12p5pct/test2_g16_rerun_pattern_speed_recovery_by_galaxy.png`
- `figures/corner_plots_by_grid/test2_<g>_sf_12p5pct_g16_axifix/` (all 25)
- `figures/bar_strength_bias/auriga_A2_softened_truth_vs_recovered.png`

**Standing:**
- The 12 N-body results stand.
- The 13 Auriga results (bar_frac, S, A2/A0, and possibly Ω_b) were obtained in unsoftened trial potentials, which
  do not describe the forces Arepo's stars felt (entries above).
- Redoing them with softened families is proposed, not started.

## 2026-12-01 — Grid strategies on the 25 G < 16 libraries: five more grids (RUNNING); the default grid is already 0.3 kpc × 2 layers

**User:** try more grids on the 25 galaxies (linear 0.5 and 0.3 kpc rings with 1 or 2 |z| layers inside |z| < 2;
geometric 20 rings with 2 layers) to find the best strategy.

**Run:** `MIRA_DR4_RUNS=<drive>/runs bash run_test2_g16_grid_strategies.sh`, started 10:06; logs in
`runs/logs_test2_g16_grids/`.
- New grids: `_r0.5_z2_dz2`, `_r0.5_z2`, `_r0.3_z2_dz2`, `_r0.3_z2` and `_geo20_z2`, alongside the re-run's
  `default` and `_geo20_z2_dz2`.
- No new orbits. Each grid re-scores the saved 257-point libraries exactly as the pipeline does
  (`rescore_empirical_selection.py`: sfratio, K = 10, scheme B), with 18 workers.
- Then each grid's posterior is taken at its own T1 (`compare_grid_strategies.py`, all grids), and full corner plots
  are drawn (`figures/corner_plots_by_grid/<run>/`).
- T1: four of the grids were already in `results/chi2_jitter_per_grid_<case>.csv`. `_r0.3_z2` is new, scored from
  the saved jitter trajectories (`chi2_jitter_per_grid.py --only-tags _r0.3_z2`).
- Code: `_r0.3_z2` added to the grid lists of `chi2_jitter_per_grid.py`, `compare_grid_strategies.py`,
  `plot_posteriors_by_grid.py` and `plot_corner_by_grid.py` (`11_0.3kpc_rings_two_layers_z0to1_z1to2`).
- Estimated time ~5–6 h. **Corrected the same day:** ~15 h, to about 2026-12-02 02:00–03:00. A grid takes 6–8 min per
  galaxy, and there are ~120 grid × galaxy rescores.
- **Memory, 10:44:**
  - 18 workers at 1.3–1.7 GB each left 4 GB of 30 GB free, and Claude Code killed two idle watcher shells for lack of
    memory. The run itself was intact: T1 of `_r0.3_z2` was done for all 25, and t = 7 had 2 of its 5 grids.
  - To avoid an out-of-memory kill during an `evals.csv` merge, the driver was stopped (losing < 1 min) and relaunched
    with `WORKERS=12`: ~15 GB used, 13–15 GB free.
  - The 18 stale `sfratio_r0.3_z2_dz2_NNN.lock` files of the points in progress were removed. The 24 points of that
    variant already saved were kept and reused, and finished grids are skipped.

- **Reordered grid by grid** (user, 11:00), so that each grid's suite result arrives as soon as it is done.
  - Order: `_r0.5_z2_dz2`, `_r0.5_z2`, `_r0.3_z2_dz2`, `_r0.3_z2`, `_geo20_z2`; t = 7 already had the first four.
  - After each grid, the posteriors of all galaxies on every grid scored so far run in the background, then
    `summarise_grid_strategies_suite.py` (per grid, N-body and Auriga separately: Ω_b mean / rms bias, median width,
    truth inside 16–84% for all four parameters).
  - Outputs: `results/test2_g16_grid_strategies_{suite,summary}.csv`,
    `figures/key_results_12p5pct/test2_g16_grid_strategies_bias_vs_width_nbody_and_auriga.png`; marker
    `grid<tag>.done`. Corner plots at the end.
  - Expected: grid 1 ~13:40, then one every ~2.7 h, the last ~01:00 on 12-02.

**Finding on the way: the "3-layer" default grid is in practice 0.3 kpc rings with 2 layers.**
- A block needs ≥ 50 stars (`fs.N_MIN_BLOCK`). In the |z| 2–3 kpc layer, R < 6 kpc, the mocks have 199–431
  (N-body) and 521–695 (Auriga) stars in all.
  - The fullest 0.3-kpc ring holds 15–43 (N-body) and 47–61 (Auriga).
  - So no layer-3 block is usable in any N-body mock, and 0–4 of 20 are in each Auriga mock.
- t = 7, `_r0.3_z2` against the default: N_data 663 and 663, χ² of the best point 1406.1 and 1406.1, T1 34.0 and
  34.0.
- So for the N-body snapshots `_r0.3_z2` reproduces the default exactly; for Auriga it differs by those few blocks.

## 2026-12-01 (laptop) — Independent audit of the 25-galaxy G < 16 re-run: done correctly; 22/25 contain the truth at T1

**User:** get the full 25-galaxy results from GitHub and check the run was done correctly.
- **Pulled** to 62ae973: all 25 `results/test2_<g>_sf_12p5pct_g16_axifix/` folders (re-run complete in 6405a2c).
- **Audit:** `audit_test2_g16_rerun.py` → `results/audit_test2_g16_rerun.csv`.
  - Written on the laptop from the files in git only (the libraries and mocks are on the drive, not mounted).
  - It does not reuse the workstation's summary script.

**Checks: all 25 runs pass.**
- **Driver** (`run_test2_g16_local.sh`). Its commands match the pipeline:
  - search with `--cadence-step 2`;
  - re-score `--estimator ratio --n-draw 10` on the default grid and `--ring-scheme geo20 --z-max 2 --layer-width 2`;
  - emulator; `chi2_jitter_per_grid.py --n 40`; `compare_grid_strategies.py` at T1;
  - `check_family` before each search, and no component rebuild.
- **Configuration** (`run_meta.json`): every run has
  - mock `<g>_mock_selection_g16_sigmaDM0.271_N36k.hdf5`, σ_DM 0.271;
  - the focused 257-point design, cadence step 2 (50 Myr);
  - Ω scale = omega_truth / 26.02.
- **Design evaluated** (`evals.csv`): 257 rows, idx 0–256 (idx 0 = the truth point, 256 Sobol points, as in the old
  runs and the design file). Parameters are identical to the scaled design (max deviation < 1e-6). The χ² of both
  grids is finite at all 257 points, with constant N_data (default 697 for au17, geo20 340).
- **Truths.**
  - Independent: N-body from the finite-difference values of the 25-galaxy table; Auriga from
    `results/au<N>_ground_truth.json`.
  - Each truth sits at 0.36–0.41 of the Ω box. The best evaluated points are at 0.22–0.67, and the 16th / 84th
    percentiles are ≥ 0.21 of the box from its edges, so no posterior is cut by the Ω box.
  - For 7 N-body snapshots the box was centred on the ground-truth-file Ω (e.g. t = 7: 26.02 vs the
    finite-difference 25.20). This is the documented convention (box from `truth_omega`, bias against the
    finite-difference value) and is harmless here.
- **T1:** recomputed from `results/chi2_jitter_per_grid_<g>_g16_axifix.csv` (41 runs per grid). It equals the T1 the
  posterior used, on both grids, with the same N_data. Default 18.1–54.8; geo20 8.7–44.1.
- **Bias and coverage,** recomputed against the independent truths: they agree with the reported values to < 0.05%.
- **Potential sets.**
  - `check_family` gives 1.3–1.8e-16 for all 25 (`results/trial_family_check_after_axi_rebuild.csv`), with the bar
    force exactly ×0.5 / ×1.5 and no turn.
  - Orbit replay (`results/g16_rerun_family_replay.csv`) for au9, au10, au17 and t = 4: the rebuilt family reproduces
    the saved orbits to ≤ 1e-3 kpc; the defective one misses by 1.5–3.7 kpc.
  - The other 21 rest on the `check_family` gate at search time.
- **Not checkable from the laptop:** the mocks' star counts (35,686–36,260 per the workstation log) and the libraries
  themselves (on the drive).
- **Two mistakes in my first audit version, fixed before these results.** It required 257 'qmc' rows (there are 256
  plus the truth row). It selected the geo20 jitter rows by grid geometry, which matched 4 grids (164 rows) instead of
  the `_geo20_z2_dz2` tag.

**Results** (Ω_b at T1; same numbers as the workstation's summary):

| set | grid | mean bias | rms bias | median width | truth inside 16–84% |
|---|---|---|---|---|---|
| N-body (12) | default | +1.4% | 3.0% | 15.8% | 12/12 |
| Auriga (13) | default | −2.3% | 4.8% | 14.9% | 10/13 |
| all 25 | default | −0.5% | 4.1% | 15.6% | 22/25 |
| N-body (12) | geo20 | +1.1% | 3.0% | 10.9% | 11/12 |
| Auriga (13) | geo20 | −2.2% | 5.4% | 11.7% | 9/13 |
| all 25 | geo20 | −0.6% | 4.4% | 11.4% | 20/25 |

- **Outside on the default grid:** au17 (−8.8%), au22 (−7.3%) and au26 (−7.6%), all three also on geo20. Outside
  on geo20 only: au10 (−6.2%) and t = 3.625 (+7.1%).
- **The Auriga misses are all low and come with a low bar_frac.** The default-grid median bar_frac is 0.52–0.79 in
  11 of 13 (au18 1.04, au20 1.18). This is consistent with the softening diagnosis of 2026-11-30 (au17); not yet
  tested for the others.
- **Emulator leave-one-out rms** (tempered): 0.30–1.21 on the default grid. The largest is au10 (1.21), which is
  also the geo20 miss.

## 2026-12-01 (16:45) — Grid strategies: two of five new grids done for all 25

**Progress:**
- `_r0.5_z2_dz2` done 13:36, `_r0.5_z2` done 16:05 (posteriors of all 25 and the suite summary each time).
- `_r0.3_z2_dz2` is running (through t = 4.5 at 16:38, ~6 min per galaxy). `_r0.3_z2` and `_geo20_z2` follow;
  expected ~18:35, ~21:00, ~23:40, then the corner plots.

**Suite at T1, the grids complete for all 25** (`summarise_grid_strategies_suite.py` →
`results/test2_g16_grid_strategies_summary.csv`,
`figures/key_results_12p5pct/test2_g16_grid_strategies_bias_vs_width_nbody_and_auriga.png`). The figure was redrawn
to show only grids complete for the whole suite, with names in a legend.

| grid | suite | mean bias | rms bias | median width | inside: Ω_b / φ_b / S / bar_frac | median T1 | N_data |
|---|---|---|---|---|---|---|---|
| default (0.3 kpc × 3 → 2 layers) | N-body | +1.38% | 3.04% | 15.8% | 12 / 12 / 12 / 12 | 41.8 | 663 |
| 0.5 kpc × 2 layers | N-body | +1.49% | 3.44% | 14.0% | 11 / 11 / 11 / 12 | 34.5 | 408 |
| 0.5 kpc × 1 layer | N-body | +1.36% | 3.01% | 10.7% | 11 / 9 / 10 / 12 | 19.9 | 204 |
| geometric 20 × 1 layer | N-body | +1.14% | 2.94% | 10.8% | 11 / 9 / 11 / 12 | 20.6 | 340 |
| default | Auriga | −2.27% | 4.82% | 14.9% | 10 / 9 / 9 / 6 | 21.6 | 697 |
| 0.5 kpc × 2 layers | Auriga | −2.86% | 5.15% | 13.4% | 9 / 8 / 8 / 3 | 15.3 | 408 |
| 0.5 kpc × 1 layer | Auriga | −2.21% | 4.93% | 13.1% | 9 / 7 / 7 / 2 | 12.1 | 204 |
| geometric 20 × 1 layer | Auriga | −2.21% | 5.40% | 11.7% | 9 / 5 / 5 / 2 | 11.2 | 340 |

- **N-body so far:** the two one-layer grids (0.5 kpc and geometric) give the same rms bias as the default, 2.9–3.0%,
  at two-thirds of the width (10.7–10.8% vs 15.8%). The price is coverage of φ_b and S: 9–11 of 12 against 12.
  - 0.5 kpc × 2 layers is in between in width (14.0%) and has the largest rms (3.44%).
- **Corner plots of the finished grids drawn early** (user, ~17:00), in 1.5 min:
  - `figures/corner_plots_by_grid/test2_<g>_sf_12p5pct_g16_axifix/02_0.5kpc_rings_2_layers.png` and
    `03_0.5kpc_rings_one_layer_z2.png` for all 25, next to `01_current_default…` and `07_geometric_20…`.
  - t = 7 also has `06_0.3kpc_rings_one_layer_z2.png` and `11_0.3kpc_rings_two_layers_z0to1_z1to2.png`.
  - The remaining grids are drawn as they finish, and all again at the end of the run.
- **Noise floor of these comparisons, measured:** for t = 7 the 0.3 kpc × 2-layer grid has χ² identical to the
  default at all 256 scored points and the same T1 (34.033).
  - Its posterior still differs: 24.875 (23.848–26.125) vs 24.954 (23.865–26.158), width 9.15% vs 9.19%.
  - So per galaxy, differences below ~0.3% in median and ~0.1% in width are sampler noise.
  - Hypothesis, untested: multi-threaded arithmetic in the emulator fit (OMP 2) is not bit-reproducible, and the MCMC
    amplifies it. The emulator seed is fixed (random_state 0).

## 2026-12-02 — Gaia DR4 LPV catalogue, first look: the period – apparent G magnitude plane of the LMC LPVs

**User:** the DR4 LPV catalogue is down (`~/Desktop/PhD_projects/spectroscopic_catalogues/GaiaDR4/gaiadr4_vari_long_period_variable.fits`,
4,437,454 rows, 46 columns; see the README there); show the period – apparent magnitude plane of the LPVs in the LMC region.
- **Script:** `scripts/plot_dr4_lpv_lmc_period_magnitude.py` (default `--radius 8 --centre 80.89 -69.76`; about 5 s).
- **Figure:** `figures/gaia_dr4_lpv/lmc_lpv_period_vs_apparent_G_magnitude.png`
  - (a) the sky selection;
  - (b) the dominant period vs G;
  - (c) every fundamental period vs G.

**Choices.**
- **Positions.** The table has no RA/Dec yet. The position used is the centre of the HEALPix level-12 nested pixel
  `source_id // 2**35` (~0.86′).
- **Region.** A circle of 8° radius about (80.89°, −69.76°). LPV counts inside r: 2° 70,971; 4° 116,531; 6° 139,965;
  8° 148,083; 10° 150,157; 12° 150,976; 15° 152,020.
- **Foreground.** Estimated from the 12–15° annulus:
  - all LPVs: 1,044, i.e. 4.14 /deg², or ~831 expected in the 201 deg² circle (0.6%);
  - LPVs with a model: 333, i.e. 1.32 /deg², or ~265 expected (0.7% of the plotted stars).
  - No parallax or proper-motion cut is possible until the astrometry is fetched.
- **Period.** `model_phot_frequency` holds (f, 2f) pairs; the harmonic/fundamental ratio is exactly 2.000000 for every
  pair. The "dominant" period is the fundamental (index 0, 2 or 4) with the largest `model_g_amplitude`. It is not
  index 0 for 2,035 of 38,285 stars (5.3%).
- **Magnitude.** G is `model_g_mean_mag`, the constant term of the G Fourier model.

**Numbers (r < 8°).**
- **Coverage.** 148,083 LPVs, but only 38,285 have a photometric model, hence a period and a model G. The other
  109,798 have neither in this table.
  - Fundamentals per modelled star: 1: 22,806; 2: 10,346; 3: 5,133.
  - score_lpv 1/2/3/4: 115,203 / 9,840 / 22,805 / 235. The modelled stars number 5,405 / 9,840 / 22,805 / 235, so every
    score ≥ 2 star is modelled.
  - chemical_type of the modelled stars: O 15,140; C 7,260; unclassified 15,885.
- **Ranges.**
  - Dominant P percentiles 0/1/50/99/100: 33.2 / 35.6 / 301.9 / 1644.6 / 5118 d.
  - G percentiles: 6.83 / 12.45 / 15.72 / 17.66 / 20.47.
  - 137 stars (panel b) and 575 periods (panel c) fall outside the plotted range: log P 1.5–3.36, G 9–20.
- **What the plane shows.** A nearly flat band at G ≈ 15–16.5 over the whole period range. Discrete P–L sequences are
  not resolved in apparent G.
- **Narrow period stripes.** These are 0.005-dex bins holding more than 1.8× the running median of the counts:
  - in the LMC, at P = 46.2–47.3, 62.4–63.1 and 94.4–96.6 d, 2.6–4.4× the local level, for the dominant and for the
    index-0 period alike; a weaker one at 35.1–35.5 d (1.8–1.9×) is where the shortest periods pile up (min 33.2 d);
  - in the whole sky (index-0 period), none.
  - Their median G amplitude is low: 45–48 d 0.016 mag (N 972), 62–64 d 0.039 (465), 93–99 d 0.018 (1,136), against
    0.063 for all modelled LMC stars.
  - *Hypothesis, untested:* these are spurious periods tied to Gaia's sampling of the LMC field, which lies near the
    south ecliptic pole. 63 d is Gaia's spin-axis precession period. Test: compare the time sampling and
    the light curves of the stripe stars once the epoch photometry is available.
- **Faint long-period plume** (log P 2.5–2.8, G > 17.5): 305 stars.
  - Median BP−RP 3.39 and median G amplitude 0.83 mag, against 2.20 and 0.06 for the 10,442 stars at the same
    periods with G < 17.
  - chemical_type: 268 unclassified, 36 C, 1 O.
  - *Hypothesis, untested:* dust-obscured, large-amplitude AGB stars (Miras), faint in G because of circumstellar
    extinction. Test: their position in a near-infrared (2MASS/VISTA K_s) P–L diagram.

## 2026-12-02 — Gaia DR4 LPVs × 2MASS (J, H, Ks): cross-match through Gaia DR3; whole sky COMPLETE (18:54): 4,321,737 of 4,437,454 matched (97.4%)

**User:** is 2MASS photometry available for the DR4 LPVs? If not, cross-match to get J, H, Ks.

**Answer: not available.**
- The DR4 LPV table has no 2MASS columns.
- DR4 publishes no external cross-match. The archive's `tap_schema` lists 123 `gaiadr4` tables and none of them is a
  2MASS match; it does include `gaiadr4.lmc_smc_members`, not yet used.
- No local copy existed. The `mira_lc` downloads running today, 10–13 (astrometry, photometry flags, RVs,
  vari_summary), carry no 2MASS.

**Method.** `scripts/fetch_dr4_lpv_2mass.py`, the chain from `mira_lc/scripts/dr4_adql/02_tmass.adql` without its
amplitude pre-filter:
1. `gaiadr4.vari_long_period_variable` → `gaiadr4.dr3_neighbourhood` (< 200 mas);
2. → `gaiadr3.tmass_psc_xsc_best_neighbour` → `gaiadr3.tmass_psc_xsc_join`;
3. → `gaiadr1.tmass_original_valid` (left join), for `j_m, h_m, ks_m`, `*_msigcom`, `ph_qual`, `j_date`, 2MASS ra/dec.

Details:
- Run as the logged-in user (`~/.gaia_credentials`). The anonymous queue was full: HTTP 429, "maximum number of jobs
  allowed per user in the queue (50)".
- 23 async jobs over source_id ranges of 192,932–192,933 LPVs each, LMC chunks first (15, 16, 17), then three at a
  time (`--workers 3`). Each chunk takes 565–768 s.
- Chunks are written to `~/Desktop/PhD_projects/spectroscopic_catalogues/GaiaDR4/2mass_crossmatch_chunks/`.
- `merge` keeps the nearest DR3 neighbour per DR4 source and writes `…/GaiaDR4/gaiadr4_lpv_2mass_psc.fits`.

**LMC check** (r < 8° as in the previous entry): `scripts/check_dr4_lpv_2mass_crossmatch_lmc.py` →
`figures/gaia_dr4_lpv/lmc_lpv_period_vs_2mass_J_H_Ks.png`.

| | LPVs | with a 2MASS best neighbour |
|---|---|---|
| all | 148,083 | 146,181 (98.7%) |
| with a period | 38,285 | 38,094 (99.5%) |
| without a period | 109,798 | 108,087 (98.4%) |

- **Separations.**
  - DR4→DR3, percentiles 50/90/99: 0.0 / 0.3 / 1.9 mas (max 194.4).
  - `probable_match` is true for 145,658 of 146,181.
  - Gaia→2MASS, percentiles 50/90/99: 0.086 / 0.18 / 0.308″ (max 1.717″).
- **PSC photometry and duplicates.**
  - PSC photometry for 146,176; the other 5 are XSC-only matches.
  - 34 LPVs share a 2MASS source with another LPV.
  - 1 LPV has more than one DR3 neighbour with a 2MASS match.
- **ph_qual:**

  | band | A | B | C | D | E | U |
  |---|---|---|---|---|---|---|
  | J | 144,104 | 197 | 32 | 27 | 1,062 | 754 |
  | H | 143,595 | 308 | 82 | 32 | 934 | 1,224 |
  | Ks | 142,588 | 921 | 182 | 67 | 394 | 2,024 |

- **Figure.** Dominant period against J, H, Ks (quality A–C in that band; 37,643 / 37,591 / 37,618 stars):
  - Several parallel P–L sequences appear in Ks, and less sharply in H and J. They were not resolved in apparent G.
  - The 47 / 63 / 96 d period stripes of the previous entry are still there, as vertical lines across Ks ≈ 12–14.
- 2MASS is single-epoch: the LPV amplitude adds scatter, and `j_date` is kept for a phase correction.

**Whole sky:** ~~RUNNING~~ COMPLETE, merged at 18:54. `python scripts/fetch_dr4_lpv_2mass.py merge` gives
`~/Desktop/PhD_projects/spectroscopic_catalogues/GaiaDR4/gaiadr4_lpv_2mass_psc.fits` (752 MB; peak memory 5.5 GB).
- **Matches:** 4,321,952 DR4 × DR3 pairs, so 4,321,737 of 4,437,454 DR4 LPVs (97.4%) have a 2MASS best neighbour.
  - J finite for 4,321,718; H 4,321,666; Ks 4,321,472.
  - 215 have more than one DR3 neighbour with a 2MASS match; 1,708 share a 2MASS source with another DR4 LPV.
- **Speed:** chunk times rose from 565–883 s before 14:05 to 1,461–2,069 s in the afternoon (the archive was crowded on
  release day), then fell back to 633–861 s after 15:50.
- **Chunk 10** (bulge, l ≈ −3° to 22°) went wrong three times:
  - its first job sat QUEUED from 14:36 to 16:36 without starting (abort returned HTTP 500). I stopped the fetch, deleted
    that job and relaunched with `--workers 1`;
  - the second job (392bb7d1) completed at 16:53, but the laptop's network dropped (about 17:00–18:50), so the script
    never saw it;
  - after reconnecting, the script submitted a third job. I downloaded the completed result of 392bb7d1 by hand
    instead: 189,162 rows, 189,153 distinct LPVs of the chunk's 192,933, all source_ids inside the chunk's range, same
    header as the other chunks.
  - I installed it as `chunk_10.csv` with its `.done`, stopped the fetch, and deleted both leftover jobs.
- **Script weakness (not fixed):** in `run_chunk`, a connection error while polling resubmits the chunk without
  aborting the job it was waiting on.
- **Check:** the merged file reproduces the LMC O-rich numbers exactly (2,966 / 1,343 / σ 0.212).

## 2026-12-02 — LMC period – Ks plane of the DR4 LPVs, split at ΔG = 0.3 mag

**User:** plot the period–luminosity plane split into ΔG < 0.3 and > 0.3.
- **Decision (user):** ΔG is the **semi-amplitude of the dominant G fundamental**: `model_g_amplitude` at the
  fundamental (index 0, 2 or 4) with the largest G amplitude, i.e. half the peak-to-peak of that component. The
  alternatives offered were QR5(G) (`trimmed_range_mag_g_fov`) and the Fourier peak-to-peak.
- **Inputs.**
  - Luminosity: single-epoch 2MASS Ks, quality A–C (previous entry). Period: the dominant fundamental's.
  - LMC: r < 8°, all three LMC chunks of the 2MASS fetch done.
- **Script:** `scripts/plot_dr4_lpv_lmc_period_ks_by_g_amplitude.py` (`--threshold 0.3`). The LMC + 2MASS loader is now
  `load_lmc_2mass()` in `check_dr4_lpv_2mass_crossmatch_lmc.py`.
- **Figure:** `figures/gaia_dr4_lpv/lmc_lpv_period_luminosity_Ks_G_semi_amplitude_below_and_above_0.3.png`, each panel on
  its own colour scale.

**Numbers.**
- ΔG of the 38,285 LMC LPVs with a period, percentiles 1/16/50/84/99: 0.006 / 0.019 / 0.063 / 0.174 / 0.945 mag.
- 37,618 of them have Ks quality A–C (38,094 matched).

| | stars | dominant P median | Ks median | log P < 2.0 | 2.0–2.75 | ≥ 2.75 |
|---|---|---|---|---|---|---|
| ΔG < 0.3 | 34,614 (92.0%) | 303 d | 11.66 | 9,871 | 16,311 | 8,432 |
| ΔG ≥ 0.3 | 3,004 (8.0%) | 293 d | 11.12 | 42 | 2,616 | 346 |

- **The ΔG ≥ 0.3 stars form one narrow sequence.** At 2.0 ≤ log P < 2.75, a 3σ-clipped line gives
  Ks = 11.154 − 3.421 (log P − 2.4), rms 0.270 mag (2,377 of 2,616 kept).
  - The 346 at log P ≥ 2.75 lie a median 1.69 mag fainter than the extrapolated line.
  - The 47 / 63 / 96 d stripes are absent from this panel. The stripe stars have small amplitudes (medians 0.016–0.039).
- **ΔG < 0.3** holds all the other sequences. 4,715 of its stars lie within 3σ of the large-amplitude line at
  2.0 ≤ log P < 2.75, so that sequence also extends to small amplitudes.
- *Interpretation, untested:*
  - the large-amplitude sequence is the fundamental-mode (Mira) sequence, "C" in Wood et al. 1999;
  - the populous long-period sequence at fainter Ks in panel (a) is the long-secondary-period sequence "D";
  - the 346 long-period, Ks-faint large-amplitude stars are dust-obscured AGB stars.
  - Test: cross-match OGLE-III LMC LPV classifications (Soszyński et al. 2009), and their chemical types and colours.

## 2026-12-02 — The DR3 Mira catalogue's cut vs ΔG ≥ 0.3, applied to the DR4 LMC LPVs, and its period – Ks relation

**User:** what cut defined the DR3 Mira catalogue? Is it looser or stricter than ΔG ≥ 0.3? What does the PLR look like
with it?

**The DR3 cut.** `data/gaia_dr3_lpv_mira.csv` (55,074 O-rich Miras) was built with the cuts documented in
`mira_lc/README.md`. Verified on the file today: none of its stars fails any of them.
1. 80 ≤ P ≤ 1000 d (file: 80.0–813.3 d).
2. DR3 `amplitude` (G semi-amplitude) ≥ 0.35 (min 0.3501; median 1.077).
3. amplitude > 1.2 log P − 2.22. The floor is 0.35 up to 139 d, then 0.54 at 200 d, 0.75 at 300 d, 0.90 at 400 d,
   1.11 at 600 d.
4. BP − RP > 7 log P − 13.20: 0.80 at 100 d, 2.91 at 200 d, 4.14 at 300 d, 5.01 at 400 d.
5. XP class not C (`C_or_O` = O for all).
6. 2MASS J and Ks.
7. `best_class_score` > 0.8 (min 0.800005).
- 234 of the file's stars are within 8° of the LMC.

**Script:** `scripts/compare_dr3_mira_cut_on_dr4_lmc.py`. It uses DR4 equivalents (dominant period, ΔG, DR4 mean-flux BP − RP
from `mira_lc`'s `11_lpv_photometry_flags`, DR4 `chemical_type` ≠ C, 2MASS J & Ks) plus the DR3 classifier score of the DR3
counterpart.
**Figure:** `figures/gaia_dr4_lpv/lmc_lpv_dr3_mira_catalogue_cut_vs_G_semi_amplitude_0.3_period_luminosity.png`
- (a) ΔG vs log P with both amplitude cuts;
- (b) BP − RP vs log P with the colour cut;
- (c) period – Ks of the ΔG ≥ 0.3 stars, the DR3-cut subset in blue.

**Numbers (LMC r < 8°, 38,285 LPVs with a period).**
- **Same amplitude scale.** On 15,109 stars with both, the DR4 ΔG / DR3 amplitude ratio has median:

  | DR3 amplitude (mag) | 0.2–0.3 | 0.3–0.4 | 0.4–0.6 | 0.6–1.0 | > 1.0 |
  |---|---|---|---|---|---|
  | median ratio | 0.910 | 0.959 | 0.991 | 0.994 | 0.992 |

  At 0.35 in both: 2,118 pass both, 148 only DR3, 124 only DR4. So 0.35 means about the same in the two releases,
  and the difference between the cuts comes from the other criteria.
- **Cut flow:**

  | cut | stars left |
  |---|---|
  | 80–1000 d | 27,587 |
  | ΔG ≥ 0.35 | 2,542 |
  | ΔG > 1.2 log P − 2.22 | 1,184 |
  | BP − RP cut | 620 |
  | not C | 607 |
  | J & Ks | 605 |
  | DR3 best_class_score > 0.8 | 252 |

- **The DR3 cut is much stricter.** It is a strict subset of ΔG ≥ 0.3: it keeps 252 of the 3,073 ΔG ≥ 0.3 stars, and
  none with ΔG < 0.3.
  - First cut failed by the ΔG ≥ 0.3 stars it removes: P window 213, ΔG ≥ 0.35 318, period–amplitude 1,358, colour 564,
    C 13, J & Ks 2, classifier 353.
- **By period** (ΔG ≥ 0.3, 80–1000 d; failing the period–amplitude cut / the colour cut / either):

  | log P | stars | period–amplitude | colour | either |
  |---|---|---|---|---|
  | 2.0–2.3 | 829 | 25% | 19% | 33% |
  | 2.3–2.5 | 825 | 60% | 88% | 92% |
  | 2.5–2.6 | 524 | 75% | 98% | 98% |
  | 2.6–2.75 | 499 | 87% | 99% | 99% |
  | > 2.75 | 156 | 74% | 100% | 100% |

  The colour cut is the one that empties the long-period end. This matches the earlier `mira_lc` finding: LMC O-rich
  Miras are bluer than the MW-calibrated colour cut.
- **PLR with the DR3 cut.** 245 stars with Ks A–C, log P 2.07–2.63 (one above 2.6, none above 2.75).
  - Fit: Ks = 11.130 − 3.610 (log P − 2.4), rms 0.228 mag (236 of 245 kept).
  - With ΔG ≥ 0.3 alone: 11.154 − 3.421 (log P − 2.4), rms 0.270 over 2.0–2.75.
- **The DR3 catalogue's own LMC-region Miras:** 232 of the 234 are DR4 LPVs with a period; 214 pass the DR4-equivalent cut.
- **Bug caught before reporting.** The left join turned the 19-digit `dr3_source_id` into float64. That float64 is
  lossy: 4657715305614862208 → 4657715305614862336. Only 1,855 DR3 counterparts were found instead of 15,109. Fixed in
  `load_lmc_2mass()`, which now keeps the column as nullable Int64; nothing wrong was reported.
- **Side numbers.**
  - DR4 dominant period and DR3 period agree within 0.02 dex for 54.3% of the 15,109.
  - DR4 model BP − RP minus mean-flux BP − RP: median −0.001 (16–84%: −0.013 / +0.011); +0.022 for ΔG ≥ 0.3.

## 2026-12-02 — What are the outliers from the Mira PLR among the large-amplitude LMC LPVs? And why ZS23's period–amplitude / period–colour cuts

**User:** find out what the outliers off the Mira PLR at large amplitude are. Colour the ΔG > 0.3 stars by G
semi-amplitude and by colour. Are they C-rich, or LSP contamination? (User's expectation: not C-rich, because C-rich
Miras should be brighter.) And what was the motivation for the period–amplitude cut: was it to clean C/O-rich Miras (ZS23)?

**Inputs.**
- **Script:** `scripts/diagnose_lmc_large_amplitude_pl_outliers.py`.
- **Sample:** LMC r < 8°, ΔG ≥ 0.3, Ks quality A–C: 3,004 stars.
- **Mira line:** fitted at log P 2.0–2.75, Ks = 11.154 − 3.421 (log P − 2.4), σ 0.270. Outliers are |dKs| ≥ 3σ = 0.81 mag.
- **OGLE-III LMC LPV catalogue** (Soszyński et al. 2009):
  - `mira_lc/data/ogle/ogle3_lmc/ident.dat` gives the type and O/C for 91,995 LPVs;
  - `remarks.txt`, downloaded today to `data/ogle3_lmc_lpv_remarks/`, gives 6,951 LSP flags;
  - matched within 1″ via the 2MASS positions: 1,948 of 3,004 matched, median separation 0.06″. OGLE-III covers only
    the central ~40 deg².
- **Figure:** `figures/gaia_dr4_lpv/lmc_large_amplitude_lpv_period_Ks_outliers_by_amplitude_colour_chemistry_ogle.png`
  - (a) coloured by ΔG; (b) by J − Ks; (c) by BP − RP;
  - (d) DR4 chemical_type; (e) OGLE type with the LSP flags;
  - (f) outliers with another DR4 period on the Mira line.

**Groups.**

| group | N | log P median | ΔG median | J − Ks median | DR4 chemistry | OGLE (matched) | LSP-flagged | another DR4 period on the line |
|---|---|---|---|---|---|---|---|---|
| on the line | 2,447 | 2.40 | 0.58 | 1.36 | C 930, O 667, uncl. 850 | 1,620 matched: Mira C 594, Mira O 410, SRV C 187, SRV O 429 | 0 | 32% of multi-period stars |
| faint, log P < 2.75 | 172 | 2.63 | 0.81 | 3.50 (93% > 2.0) | uncl. 123, C 40, O 9 | 103 matched: Mira C 96 | 3 (3%) | 10% |
| faint, log P ≥ 2.75 | 264 | 3.12 | 0.57 | 2.20 | C 169, uncl. 76, O 19 | 163 matched: Mira C 75, SRV C 64, SRV O 10, OSARG 14 | 35 (21%) | 65%, P_dom / P_other median 4.50 |
| bright | 121 | 2.65 | 0.50 | 1.32 | O 79, uncl. 25, C 17 | 62 matched: Mira O 24, SRV O 17, Mira C 11, SRV C 8 | 0 | 54%, P_dom / P_other median 0.49 |

- **On the line (2,447):** for 961 of the 1,004 OGLE Miras, the DR4 dominant period is within 0.02 dex of OGLE's.
- **Faint, log P < 2.75 (172):** the DR4 period agrees with OGLE's for 81 of 96 OGLE Miras. These are **dust-obscured
  C-rich Miras**, with the right period, not LSPs.
- **Faint, log P ≥ 2.75 (264):**
  - for 69 of the 75 OGLE Miras, the DR4 dominant period is > 0.2 dex *longer* than OGLE's pulsation period;
  - so these are mostly **C-rich Miras and SRVs whose DR4 "dominant" (largest G amplitude) period is not the pulsation
    period** but a ~4.5× longer one: an LSP or a long-term trend.
- **Bright (121):** about half have the DR4 period at about half the true one.
  - *Hypothesis, untested:* the remaining long-period bright O-rich stars are the ones that ZS23's steeper
    relation above log P 2.6 describes (O-rich offset in the next table: −0.63 in DR4, −0.84 in OGLE, above log P 2.75).
- **Dust signature:** Spearman(J − Ks, dKs) = +0.34 for all, +0.47 at log P ≥ 2.5.

**C-rich vs O-rich offsets (median dKs, OGLE Miras):**

| log P | Ks: O | Ks: C | W_KJK about ZS23's O-rich relation, DM 18.477: O | W_KJK: C |
|---|---|---|---|---|
| 2.0–2.3 | +0.05 (N 170) | −0.20 (N 17) | +0.01 (N 169) | −0.38 (N 16) |
| 2.3–2.5 | −0.05 (168) | −0.04 (221) | −0.03 (161) | −0.32 (218) |
| 2.5–2.75 | −0.19 (63) | +0.20 (450) | −0.03 (61) | −0.24 (442) |
| > 2.75 | −0.84 (33) | +1.81 (72) | +0.21 (31) | +0.48 (14) |

- So "C-rich Miras are brighter" holds in W_KJK (0.24–0.38 mag at log P < 2.75), not in Ks. In Ks, C-rich Miras are
  equal or fainter, and much fainter at long periods.
- The O-rich OGLE Miras sit on ZS23's W_KJK relation (+0.01 / −0.03 / −0.03): this checks both the cross-match and
  the relation.

**Outlier fraction:** ΔG ≥ 0.3: 18.5% (557 of 3,004); ≥ 0.4: 17.6% (420 of 2,384); ≥ 0.5: 19.5% (368 of 1,892).
Zhang et al. 2024 quote ~5% outside the Mira sequence at DR3 amplitude > 0.4. That uses a different period, band and
definition, so not like for like.

**Motivation of the cuts (from the papers, read today).**
- **Zhang & Sanders 2023** (MNRAS 521, 1462, Sect. 2.1; `~/Desktop/PhD_projects/paper_mine/Mira_period_age_relation.pdf`):
  - C-rich stars are removed with the Sanders & Matsunaga XP classification where available, and with
    W_BPRP − W_JKs < 1 (Lebzelter et al. 2018);
  - "Aided by the XP spectrum classifications, we have found that O-rich and C-rich sources are separated in the
    period-amplitude plane and period-colour plane (Fig. 3). Hence, we make a further two cuts to remove those C-rich
    Mira variables when an XP classification is not available: amplitude > 1.2 log10(P) − 2.22; GBP − GRP >
    7 log10(P) − 13.20", which gave 46,107 stars.
- **Zhang et al. 2024** (MNRAS 535, 2873; `paper_mine/Bar_chrono_kinematics.pdf`) adopts the same cuts "to clean the
  C-rich Mira contamination".
- So yes: both cuts were designed against C-rich contamination.
- In the LMC they remove 92–100% of the ΔG ≥ 0.3 stars at log P > 2.3. That includes O-rich Miras, which are bluer in
  this metal-poor galaxy (previous entry).

## 2026-12-02 — O-rich Miras only, by the Gaia–2MASS diagram (Lebzelter et al. 2018): the LMC period – Ks / W_KJK relation, no ZS23 cut

**User:** to calibrate a narrow PLR in the LMC for the MW Miras, apply the W_JKs / W_BPRP C/O classification of
the Gaia DR3/DR4 LPV papers, keep only the O-rich Miras, and show the PLR. Do NOT apply the ZS23
period–amplitude / period–colour cuts yet ("too strict").

**Boundary, read from the source.**
- The DR4 LPV paper (`~/Desktop/PhD_projects/paper_gaia_dr4/DR4-DPACP-254-Long_Period_Variables.pdf`, Sect. 4.3 and
  Fig. 17) draws the "boundary between C-rich and O-rich stars defined in Lebzelter et al. (2018) for the LMC".
- Lebzelter et al. 2018 (A&A 616, L13; arXiv:1808.03659), Table A.1, LMC, apparent Ks:
  - O-rich if ΔW = W_RP,BP−RP − W_Ks,J−Ks < 0.7 + 0.15 (Ks − 10.8)²;
  - C-rich otherwise, and extreme C-rich if ΔW > 1.7;
  - with W_RP = G_RP − 1.3 (G_BP − G_RP) and W_Ks = Ks − 0.686 (J − Ks).

**Sample and inputs.**
- **Sample:** LMC r < 8°, ΔG ≥ 0.3, 2MASS J and Ks quality A–C, DR4 mean G_BP and G_RP from the `mira_lc` DR4
  photometry download: 2,966 of 3,073.
- **Script:** `scripts/plot_lmc_orich_mira_plr_gaia_2mass_classification.py`.
- **Figure:** `figures/gaia_dr4_lpv/lmc_orich_mira_period_luminosity_gaia_2mass_diagram_classification.png`
  - (a) Gaia–2MASS diagram with the boundary;
  - (b) period–Ks of the O-rich, with the fit and ±3σ;
  - (c) period–W_KJK with the ZS23 O-rich relation + 18.477.

**Classification.**
- **Counts:** 1,343 O-rich and 1,623 C-rich (958 of them extreme C).
- **Against OGLE-III O/C** (1,917 matched within 1″):

  | | OGLE O | OGLE C |
  |---|---|---|
  | Gaia–2MASS O | 865 | 18 |
  | Gaia–2MASS C | 23 | 1,011 |

  So O-rich purity is 98.0% and completeness 97.4%.
- **Against DR4 chemical_type:** the Gaia–2MASS O-rich are O 765, C 27, unclassified 551. The C-rich are C 1,120,
  O 5, unclassified 498.
- **OGLE types of the 1,343 O-rich:** SRV 450, Mira 425, OSARG 8; 460 lie outside OGLE-III.
  - So at ΔG ≥ 0.3 about half of the OGLE-matched O-rich are OGLE *SRVs*. OGLE's Mira class uses an I-band amplitude
    > 0.8 mag.

**PLR of the 1,343 O-rich.**
- **Periods:** log P percentiles 1/16/50/84/99 are 1.95 / 2.12 / 2.27 / 2.51 / 2.97.
- **Ks line,** log P 2.0–2.75, 3σ-clipped: Ks = 11.084 − 3.859 (log P − 2.4), **σ 0.212** (kept 1,147 of 1,225).
  - The same fit to all ΔG ≥ 0.3 stars without the C/O split gave σ 0.270 (previous entry).
- **Outliers:** 141 (10.5%) lie outside ±3σ (46 faint, 95 bright), against 18.5% before the split.
  - For comparison, 516 of the 1,623 C-rich lie outside ±3σ of this O-rich line.
- **W_KJK** = Ks − 0.473 (J − Ks) about the ZS23 O-rich relation at DM 18.477:

  | log P | median | robust sd | N |
  |---|---|---|---|
  | 1.9–2.2 | −0.026 | 0.210 | 441 |
  | 2.2–2.4 | −0.034 | 0.211 | 597 |
  | 2.4–2.6 | −0.108 | 0.287 | 142 |
  | 2.6–2.8 | −0.171 | 0.588 | 99 |
  | 2.8–3.4 | +0.686 | 1.237 | 56 |
  | all, 1.9–3.0 | −0.032 | 0.235 | 1,324 |

  65 stars have |residual| > 1 mag.
- **By OGLE type,** at log P < 2.6, W_KJK residual median / robust sd:
  - OGLE Miras (N 370): −0.025 / 0.271;
  - OGLE SRVs (N 429): −0.045 / 0.179.
  - *Hypothesis, untested:* the Miras scatter more because the single-epoch 2MASS Ks samples a larger Ks amplitude.

**Reading.**
- The Gaia–2MASS split alone cuts the Ks scatter from 0.270 to 0.212 and the outlier fraction from 18.5% to 10.5%.
- Below log P 2.4 the O-rich stars sit on the ZS23 W_KJK relation to within 0.03 mag.
- What still widens the relation:
  - (i) log P > 2.6, where the scatter grows to 0.59 and then 1.24 mag. Both the bright long-period O-rich group and
    faint stars at log P 2.8–3.2 are there (figure, panel b).
  - (ii) The single-epoch 2MASS.

## 2026-12-02 — The same O-rich selection on the Galactic field (PARTIAL: 2MASS fetched for 11 of 23 chunks): 27,557 O-rich candidates, but the Gaia–2MASS split fails in the plane

**User:** the O/C split cleaned the LMC sequence. Apply the same selection to the Galactic field Miras to keep the
O-rich ones: how many, and where are they?

**Script:** `scripts/select_galactic_field_orich_miras_gaia_2mass.py` (`lmc-check`, then `field`).

**Figure:** `figures/gaia_dr4_lpv/galactic_field_orich_mira_candidates_gaia_2mass_classification_sky_and_face_on.png`
- (a, b) ΔW against log P at |b| ≥ 3° and at |b| < 3°;
- (c) ΔW against J − Ks for the DR4 chemical_type O stars;
- (d) sky, with the grey footprint of every ΔG ≥ 0.3 LPV;
- (e) face-on and (f) edge-on, with ZS23 W_KJK distances.

**Table:** `data/gaia_dr4_galactic_field_orich_mira_candidates.csv` (partial footprint).

**Making it distance-free, tested on the LMC first (`lmc-check`).**
- The Lebzelter+2018 boundary needs Ks as a luminosity, which field stars do not have yet.
- The DR4 all-source BP/RP of the field are not all downloaded, so I used the LPV table's Fourier-model BP and RP.
- Scored against OGLE-III O/C on the LMC sample (2,966 stars, 1,917 OGLE-matched):

| variant | O-rich | OGLE O / C among them | purity | completeness |
|---|---|---|---|---|
| all-source BP/RP, boundary at observed Ks (reference) | 1,343 | 865 / 18 | 98.0% | 97.4% |
| Fourier-model BP/RP, observed Ks | 1,354 | 871 / 21 | 97.6% | 98.1% |
| Fourier-model BP/RP, Ks predicted from the period (LMC O-rich fit) | 1,447 | 871 / 82 | 91.4% | 98.1% |
| same, boundary capped at 0.8 | 1,340 | 863 / 20 | 97.7% | 97.2% |
| Fourier-model BP/RP, constant ΔW < 0.7 | 1,328 | 858 / 19 | 97.8% | 96.6% |
| **Fourier-model BP/RP, constant ΔW < 0.8 (adopted for the field)** | 1,348 | 866 / 24 | **97.3%** | **97.5%** |
| Fourier-model BP/RP, constant ΔW < 1.0 (the ZS23 threshold) | 1,432 | 876 / 62 | 93.4% | 98.6% |

- Model minus all-source mean: BP −0.015 mag, RP −0.042 mag (medians).
- The period-predicted Ks lets in C-rich stars. The 82 OGLE C have median log P 3.09 and ΔW 1.14: their Ks is not
  that of an O-rich star of the same period.

**Field counts** (11 of 23 2MASS chunks, minus 12° around the LMC and 6° around the SMC).
- **Footprint:** 42,827 of the 108,944 field ΔG ≥ 0.3 LPVs (39.3%).
  - It misses most of the inner Galaxy: l ≈ +50° to −60°, apart from a bulge patch near (0°, −5°) (panel d).
- **2MASS:** 42,457 have a counterpart (99.1%); 38,881 have J and Ks quality A–C.
  - The 3,576 that fail have median Ks 4.50 (bright or saturated; EAA 512, DDD 360, AAE 298).
- **ΔW < 0.8:** 27,557 O-rich and 11,324 C-rich (8,341 with ΔW > 1.7).

**Check against DR4 chemical_type** (from RP spectra, independent of 2MASS).
- The O-rich include 38 DR4 C, 22,489 DR4 O and 5,030 unclassified.
- The C-rich include 1,800 DR4 C, **3,896 DR4 O** and 5,628 unclassified.

| \|b\| | N | Gaia–2MASS C-rich | DR4 C | DR4 C called C | DR4 O called O |
|---|---|---|---|---|---|
| 0–3° | 20,805 | **42.7%** | 3.7% | 99.5% | **73.4%** |
| 3–10° | 15,245 | 13.8% | 5.3% | 97.8% | 95.2% |
| > 10° | 2,831 | 11.8% | 9.7% | 94.2% | 99.5% |

- **DR4 chemical_type O at log P 2.3–2.5 (10,832):**
  - by |b|: ΔW median −0.88 (> 10°), −0.87 (5–10°), −0.80 (3–5°), −0.69 (2–3°), −0.27 (1–2°), +0.38 (0–1°);
  - over the same bins, J − Ks runs from 1.32 to 2.47, and the share failing ΔW < 0.8 rises from 0.1% to 45.5%;
  - by J − Ks: ΔW is flat (−0.81, −0.88, −0.74) up to J − Ks 2.2, then +0.04 (2.2–2.6), +2.37 (2.6–3.0) and
    +5.48 (> 3.0);
  - Spearman(J − Ks, ΔW) = +0.44.
- **Result:** the Gaia–2MASS split works off the plane. At |b| ≥ 3° it agrees with DR4 chemical_type (95–99.5% of
  DR4 O called O). In the plane, red O-rich stars are pushed to the C side. *Hypotheses, untested:*
  - (i) the Wesenheit coefficients do not cancel heavy extinction for these SEDs. This is the DR4 LPV paper's own
    suggestion for its 3% of O-rich at |b| ≤ 3° within 3 kpc (Sect. 4.3).
  - (ii) BP is biased in faint, crowded, reddened fields.
  - The steep, non-linear rise above J − Ks 2.2 is not what a linear coefficient error alone would give.
  - Test: ΔW against an independent extinction map (none downloaded; the `dustmaps` folder is empty) and against
    G_BP magnitude and BP blending at fixed J − Ks.

**Where the 27,557 O-rich are** (ZS23 W_KJK distances, single-epoch 2MASS).
- **Periods:** log P percentiles 1/16/50/84/99 are 2.01 / 2.28 / 2.46 / 2.59 / 2.76; 3,586 lie above log P 2.6.
- **Heliocentric distance:** percentiles 1/16/50/84/99 are 2.43 / 5.27 / 8.29 / 11.28 / 29.14 kpc; 264 lie beyond
  30 kpc.
- **Galactocentric R:** < 5 kpc: 14,905; 5–10 kpc: 8,502; ≥ 10 kpc: 4,150.
- **Sgr dSph:** 41 lie within 10° of its core at 20–35 kpc (not removed).
- **Panel e:** the disc wedges at l ≈ 50–120° and −30 to −120°, and a finger through the bulge patch, elongated
  along the line of sight.

**DR3 Mira catalogue in the same footprint.**
- 22,410 of its 55,074 stars fall in the footprint.
- 21,451 (95.7%) are in the DR4 ΔG ≥ 0.3 sample; 18,701 (83.4%) are in the DR4 O-rich selection.
- 8,856 of the 27,557 DR4 O-rich are not in the DR3 catalogue.

## 2026-12-02 — How many DR4 LPVs have ΔG > 0.3; and the LMC O-rich PLR with ΔG ≥ 0.2 instead of 0.3

**User:** (1) how many LPVs have a G-band semi-amplitude > 0.3? (2) Try the LMC O/C classification with ΔG > 0.2.

**(1) Count** (`scripts/select_galactic_field_orich_miras_gaia_2mass.py count`).
- **Total:** of 4,437,454 DR4 LPVs, 1,208,338 have a G Fourier model.
  - **112,625** have ΔG > 0.3, where ΔG is the dominant-fundamental semi-amplitude (none sits exactly at 0.3).
  - Using the largest of all six components instead (`mira_lc`'s amp_g_max): 112,767.
- **By region:** LMC r < 8°: 3,073; SMC r < 6°: 531; outside 12° of the LMC and 6° of the SMC: 108,944.
- **chemical_type:** O 77,877, C 4,439, unclassified 30,309.
- **Periods:** dominant log P percentiles 1/16/50/84/99 are 2.03 / 2.32 / 2.51 / 2.63 / 2.93; P < 100 d: 808;
  P > 1000 d: 934.
- **Amplitudes:** ΔG percentiles 16/50/84 are 0.51 / 0.95 / 1.20; > 0.5: 95,171; > 1.0: 49,797.

**(2) LMC, ΔG ≥ 0.2** (`scripts/plot_lmc_orich_mira_plr_gaia_2mass_classification.py --min-amp 0.2`).
- **Figure:** `figures/gaia_dr4_lpv/lmc_orich_mira_period_luminosity_gaia_2mass_diagram_classification_delta_g_0.2.png`.
- **The threshold is now an option** (default 0.3). The ΔG ≥ 0.3 run reproduces the earlier entry exactly (1,343 O-rich,
  σ 0.212).
- **Sample:** 4,824 stars (4,982 before the 2MASS / BP / RP requirement), against 2,966 at 0.3.
  - 2,519 O-rich and 2,305 C-rich.
  - Against OGLE-III (3,100 matched): Gaia–2MASS O are 1,623 OGLE O and 30 OGLE C. Purity is 98.2% and completeness
    98.1%, so the C/O split works as well as at 0.3.
- **The 1,176 O-rich added at ΔG 0.2–0.3 are not Miras:**
  - OGLE types: SRV 429, OSARG 336, **Mira 5**; 406 lie outside OGLE-III;
  - median log P 2.54;
  - W_KJK residual about the ZS23 O-rich relation (all periods): 37.1% within ±0.75 mag (Mira sequence), **48.6% more
    than 1.25 mag fainter** (the sequence-D / LSP position, a parallel sequence at log P 2.6–3.0 in the figure), and
    13.9% more than 1 mag brighter (overtone sequences); robust sd 2.52.
  - For comparison, ΔG ≥ 0.3: 93.0% / 2.4% / 3.2%, robust sd 0.235.
- **Effect on the fit:** the single straight Ks line at log P 2.0–2.75 is pulled by sequence D (slope −1.21, σ 0.499).
  That σ is not a PLR scatter.
- **Result:** for one narrow Mira PLR, ΔG ≥ 0.3 is the better threshold. Going down to 0.2 needs a further cut that
  removes sequence D and the overtone sequences, e.g. an LSP / period–amplitude criterion. Not tested.

**Housekeeping.** At 14:48 the `mira_lc` session merged its DR4 photometry CSV chunks into
`~/Desktop/PhD_projects/spectroscopic_catalogues/GaiaDR4/gaiadr4_lpv_photometry_flags.fits` (all 4,437,454 LPVs) and
deleted the chunks.
- New loader `dr4_photometry()` in `scripts/compare_dr3_mira_cut_on_dr4_lmc.py` now feeds all readers.
- The all-source BP/RP is therefore now available for the whole field.

## 2026-12-02 — Scatter of the 2MASS Wesenheit at fixed period for the LMC O-rich Miras (ΔG ≥ 0.3): the per-star distance error; and why the field sky map has a hole

**User:** ΔG > 0.2 mixes several PL sequences. Give σ(W_JKs) at fixed period with the ΔG > 0.3 cut, to get a sense of
the distance uncertainty from this PLR. Also: why is there a hole in the l–b map?

**Inputs.**
- **Script:** `scripts/lmc_orich_mira_wesenheit_scatter_at_fixed_period.py`.
- **Sample:** the 1,343 LMC O-rich, ΔG ≥ 0.3, of the earlier entry.
- **Relation:** a continuous broken line in log P (break at 2.6, as in ZS23), fitted over 1.9–2.8 with 3σ clipping.
  Residuals are then measured per 0.1-dex bin.
- **Distance error per star:** σ_d/d = 0.4605 σ.
- **Figure:** `figures/gaia_dr4_lpv/lmc_orich_mira_wesenheit_jks_scatter_at_fixed_period_delta_g_0.3.png`.

**Fits.**
- W_JKs = Ks − 0.686 (J − Ks) = 9.429 − 4.169 min(log P − 2.6, 0) − 7.918 max(log P − 2.6, 0).
  - Clipped σ 0.220 (kept 1,215 of 1,279); M = −9.048 at log P 2.6.
- W_KJK = Ks − 0.473 (J − Ks) = 9.720 − 4.027 min(·) − 7.973 max(·).
  - Clipped σ 0.217; M = −8.757 at log P 2.6. ZS23: M_KJK = −8.75, slope −4.05.

**Scatter per bin** (robust σ; distance error per star in brackets; N; fraction beyond 3 robust σ):

| log P | W_JKs | W_KJK | N | beyond 3σ |
|---|---|---|---|---|
| 1.9–2.0 | 0.155 (7.1%) | 0.134 (6.2%) | 26 | 4–8% |
| 2.0–2.1 | 0.224 (10.3%) | 0.207 (9.5%) | 130 | 1.5% |
| 2.1–2.2 | 0.212 (9.8%) | 0.211 (9.7%) | 285 | 3.5% |
| 2.2–2.3 | 0.205 (9.4%) | 0.216 (9.9%) | 330 | 1.5–1.8% |
| 2.3–2.4 | 0.202 (9.3%) | 0.206 (9.5%) | 267 | 3.0% |
| 2.4–2.5 | 0.264 (12.2%) | 0.264 (12.1%) | 82 | 6.1% |
| 2.5–2.6 | 0.343 (15.8%) | 0.357 (16.5%) | 60 | 8.3% |
| 2.6–2.7 | 0.582 (26.8%) | 0.620 (28.5%) | 53 | 7.5% |
| 2.7–2.8 | 0.519 (23.9%) | 0.491 (22.6%) | 46 | 11% |
| 2.8–3.0 | 0.829 (38.2%) | 0.949 (43.7%) | 45 | 2–11% |

- **Over log P 2.0–2.6** (N 1,154): robust σ 0.221 (W_JKs) and 0.220 (W_KJK); clipped σ 0.209 for both.
- **The two indices perform the same** in the low-extinction LMC.
- **LMC geometry is a small term.**
  - r < 3°: W_JKs 0.218 / W_KJK 0.214;
  - r 3–8°: 0.239 / 0.231.
- **By OGLE type** (log P 2.0–2.6):
  - OGLE Miras: 0.269 / 0.278 (N 370);
  - OGLE SRVs: 0.178 / 0.177 (N 406);
  - not in OGLE-III: 0.233 / 0.226.
  - *Hypothesis, untested:* the single-epoch 2MASS phase dominates the Miras' scatter. Test: phase/amplitude-correct the
    2MASS epoch with the Gaia light curve, or use mean NIR magnitudes.
- **Reading:**
  - per-star distance error ≈ 9–10% at log P 2.0–2.4, 12–16% at 2.4–2.6, and 23–44% above 2.6;
  - the Galactic field O-rich have median log P 2.46 (16–84%: 2.28–2.59), and 13% lie above 2.6;
  - systematics not included: the LMC distance (18.477 ± 0.026, about 1.2%), extinction-law residuals in the MW, and
    metallicity (DR4 LPV paper: Galactic and LMC O-rich Miras agree within 0.1 mag in W_JKs).

**The hole in the l–b map** (`scripts/select_galactic_field_orich_miras_gaia_2mass.py coverage`).
- The 2MASS fetch is split into 23 chunks of about 193k LPVs each. Each chunk is a contiguous source_id range, i.e. a
  contiguous HEALPix sky patch. The LPVs are concentrated in the bulge and inner disc, so 17 chunks lie mostly within
  |l| < 60°, |b| < 20°, while chunks 0, 1 and 16 each cover a large part of the outer sky.
- When the figure was made, 11 chunks were done: 0–7, 15, 16, 17. The blue island at the Galactic centre is chunks 3–7
  (l −6 to +6°, b −9 to +4°). The grey ring around it is the chunks still pending then: 8–14 and 18–22.
- Now 17 of 23 are done. Still pending:

  | chunk | l (°) | b (°) |
  |---|---|---|
  | 10 | −3 to 22 | −6 to 7 |
  | 18 | −55 to −33 | −3 to 4 |
  | 19 | −44 to −20 | −8 to 7 |
  | 20 | −19 to −8 | −7 to 4 |
  | 21 | −30 to −5 | −2 to 6 |
  | 22 | −62 to 7 | −24 to 18 |

  (5–95% ranges.) The hole closes when the fetch completes.

## 2026-12-02 (18:55) — Galactic field O-rich selection on the FULL sky: 69,080 candidates

**Run:** `scripts/select_galactic_field_orich_miras_gaia_2mass.py field` on the merged 2MASS file. Same method as the
partial run: ΔG ≥ 0.3, J and Ks A–C, Fourier-model BP and RP, ΔW < 0.8.

**Figure:** `figures/gaia_dr4_lpv/galactic_field_orich_mira_candidates_gaia_2mass_classification_sky_and_face_on.png`
(overwritten; the hole is gone).

**Table:** `data/gaia_dr4_galactic_field_orich_mira_candidates.csv` (69,080 rows).

**Counts.**
- **Field sample:** 108,944 ΔG ≥ 0.3 LPVs outside the MCs.
  - 108,241 have a 2MASS counterpart (99.4%); 101,294 have J and Ks A–C.
  - The 6,947 that fail have median Ks 6.61: bright or saturated (EAA 1,202, AAE 703, DDD 556).
- **Split:** **69,080 O-rich** and 32,214 C-rich (24,731 with ΔW > 1.7).
- **Against DR4 chemical_type:**
  - the O-rich include 52 DR4 C, 58,989 DR4 O and 10,039 unclassified;
  - the C-rich include 2,574 DR4 C, **13,248 DR4 O** and 16,392 unclassified.

| \|b\| | N | Gaia–2MASS C-rich | DR4 C | DR4 C called C | DR4 O called O |
|---|---|---|---|---|---|
| 0–3° | 57,219 | **48.9%** | 2.0% | 99.5% | **66.7%** |
| 3–10° | 37,472 | 10.1% | 2.9% | 97.6% | 95.6% |
| > 10° | 6,603 | 7.4% | 5.8% | 94.8% | 99.5% |

- **DR4-O stars at log P 2.3–2.5 (28,877).**
  - ΔW median by |b|: −0.88 (> 10°), −0.89 (5–10°), −0.83 (3–5°), −0.70 (2–3°), −0.11 (1–2°), +1.65 (0–1°).
  - Failing ΔW < 0.8 by |b|: 0.1% (> 10°), 0.4% (5–10°), 2.2% (3–5°), 8.1% (2–3°), 29.8% (1–2°), 57.1% (0–1°).
  - By J − Ks: flat at −0.80 to −0.89 up to 2.2, then +0.11 (2.2–2.6), +2.61 (2.6–3.0), +5.43 (> 3.0).
  - Spearman(J − Ks, ΔW) = +0.45.
  - The plane failure of the partial run holds on the full sky, and it is stronger: the added inner-Galaxy chunks are the
    most reddened.

**Where they are** (ZS23 W_KJK distances).
- **Periods:** log P percentiles 1/16/50/84/99 are 2.01 / 2.29 / 2.47 / 2.59 / 2.74; 9,391 lie above log P 2.6.
- **Heliocentric distance:** percentiles 2.53 / 5.24 / 8.32 / 12.16 / 25.69 kpc; 488 lie beyond 30 kpc.
- **Galactocentric R:** < 5 kpc: 40,923; 5–10 kpc: 21,724; ≥ 10 kpc: 6,433.
- **Sgr dSph:** 163 lie within 10° of its core at 20–35 kpc (not removed).
- **Face-on:** a concentration on the Galactic centre and a disc out to R ≈ 15 kpc.
- **Edge-on:** a thin gap at z ≈ 0 beyond the Galactic centre (x > 3 kpc).
  - *Hypothesis, untested:* that is the plane misclassification (reddened stars labelled C) plus extinction; same test as
    before.

**DR3 Mira catalogue.**
- 53,235 of its 55,074 stars (96.7%) are in the DR4 ΔG ≥ 0.3 sample; 46,769 (84.9%) are in the DR4 O-rich selection.
- 22,311 of the 69,080 DR4 O-rich are not in the DR3 catalogue.

## 2026-12-02 — How many of the 69,080 field O-rich candidates have DR4 radial velocities

**User:** how many of these O-rich Miras have an RV derived in Gaia DR4?

**Inputs.**
- **Script:** `scripts/select_galactic_field_orich_miras_gaia_2mass.py rv`.
- **Catalogue files:** `gaiadr4_lpv_rvs.fits` (all_source_rvs for the LPVs), the LPV table's RV Fourier model, and
  `has_epoch_rv` from `gaiadr4_lpv_photometry_flags.fits`.

| RV product | N of 69,080 | % |
|---|---|---|
| combined RV `radial_velocity_single`, any value | 66,313 | 96.0% |
| **combined RV flagged valid** (`radial_velocity_single_is_valid`) | **30,093** | **43.6%** |
| robust mean of the epoch RVs (`rv_mean_robust`) | 56,959 | 82.5% |
| epoch RV time series published (`has_epoch_rv`) | 69,024 | 99.9% |
| **LPV RV Fourier model** (`model_rv_num_frequencies` > 0, systemic `model_rv_mean`) | **3,590** | **5.2%** |
| `has_systemic_rv` (binary-orbit systemic velocity; not relevant to LPVs) | 0 | 0% |

- **Valid combined RV:** error median 1.62 km/s, 16–84% 0.72–29.33 km/s; median 22 transits.
- **RV Fourier model:** `model_rv_mean` error median 0.49 km/s; 3,297 of the 3,590 also have a valid combined RV.
- **Why the rest are invalid** (`rv_invalid_reason`, from the DR4 draft data model,
  `mira_lc/data/gaia_dr4/draft_datamodel/datamodel.txt`):
  - bit 23, high outlier probability: 20,737;
  - bit 20, template mismatch: 12,180;
  - bit 24, no pipeline RV: ~2,046;
  - bit 26, faint star outside the 3700–6500 K template range of the outlier test: 1,391;
  - bit 9, spurious cross-correlation peak: 1,060;
  - bits 24 + 23: 316.
  - The column is stored as float in our FITS, so the lowest bits are not reliable.
- **By region** (valid combined RV / RV model):

| region | N | valid combined RV | RV model |
|---|---|---|---|
| \|b\| < 3° | 29,262 | 8,305 (28.4%) | 369 (1.3%) |
| \|b\| 3–10° | 33,701 | 17,616 (52.3%) | 1,699 (5.0%) |
| \|b\| ≥ 10° | 6,117 | 4,172 (68.2%) | 1,522 (24.9%) |
| R < 5 kpc | 40,923 | 17,916 (43.8%) | 1,535 (3.8%) |
| R 5–10 kpc | 21,724 | 9,257 (42.6%) | 1,471 (6.8%) |
| R ≥ 10 kpc | 6,433 | 2,920 (45.4%) | 584 (9.1%) |

## 2026-12-02 — Are the DR4 RVs of the O-rich candidates systemic velocities? (Maser test.) And the 6D phase space of the 30,093 with a valid RV

**User:** do these 30k RVs represent the stars' intrinsic line-of-sight velocity? If so, show their spatial distribution
and derive x, y, z, R, φ, v_x, v_y, v_z, v_R, v_φ.

**Inputs.**
- **Script:** `scripts/dr4_orich_mira_rv_6d_phase_space.py` (`maser-check`, then `6d`).
- **Figure:** `figures/gaia_dr4_lpv/galactic_field_orich_mira_dr4_rv_sample_spatial_distribution_and_velocity_maps.png`
  - (a) sky; (b) face-on; (c) edge-on;
  - (d) median v_R map; (e) median v_φ map; (f) v_φ, v_R, v_z against R.
- **Table:** `data/gaia_dr4_galactic_field_orich_mira_rv_6d.csv` (30,093 rows).
- **Offset:** `results/dr4_mira_rv_minus_maser_offset.json`.

**Maser test (`maser-check`).**
- **Reference velocities:** mira_lc's circumstellar maser velocities (OH 1612 double-peak centre or SiO), which stand in
  for the systemic velocity: `mira_lc/data/masers/maser_gaia_dr3_all.csv`, joined to the O-rich candidates by DR3 id.
- **Hold-out excluded:** mira_lc's maser hold-out half (`dr4_prep/maser_split.csv`, 322 stars) is EXCLUDED, following
  mira_lc `progress_RVS.md` l. 807: "Use 'holdout' only for the final accuracy comparison".
  - 392 candidates have a maser velocity; 169 are hold-out; **223 used** (OH 82; 180 with separation < 1″).

| DR4 RV product | N | Gaia − maser, median | robust sd | within 20 km/s |
|---|---|---|---|---|
| `radial_velocity_single`, valid | 74 | **+6.99** | 15.82 | 53% |
| `radial_velocity_single`, invalid | 129 | −695.8 | 173.8 | 3% |
| `rv_median_robust` (epoch RVs) | 175 | −16.7 | 144.9 | 6% |
| `rv_mean_robust` (epoch RVs) | 189 | −57.9 | 242.1 | 7% |
| `model_rv_mean` (LPV RV model) | 4 | +34.0 | 37.2 | 2 of 4 |

- **Valid combined RV by G_RVS:** "good" means within 20 km/s of the G_RVS < 11 offset of +7.7 km/s.

| G_RVS | N | good | robust sd of the good |
|---|---|---|---|
| < 11 | 34 | 26 (76%) | 3.64 |
| 11–12 | 30 | 10 (33%) | 2.41 |
| 12–13 | 7 | 3 (43%) | 5.33 |
| ≥ 13 | 3 | 1 | — |

  The maser stars have median periods of 400–440 d.
- **The 30,093 valid RVs by G_RVS:** 8,884 at < 11, 12,630 at 11–12, 5,022 at 12–13, 2,242 at 13–14, 1,315 at ≥ 14.
  - At G_RVS ≥ 14, 38% have |RV| > 400 km/s; at G_RVS < 14 that is under 1%.
  - Error median 32.9 km/s at G_RVS < 11 and 0.9 km/s at 11–12. The two regimes report their errors differently; not
    investigated.
- **Answer.** Not as published.
  - A valid DR4 combined RV of a Mira is either close to systemic after a constant offset (+7.7 km/s, scatter about
    3–5 km/s), or catastrophically wrong.
  - The wrong fraction in the maser test is 24% at G_RVS < 11 and about 60–67% fainter, with small N.
  - *Hypothesis, untested:* the maser stars (long-period, dusty) are harder than the typical field Mira (median
    P ≈ 295 d), so the field failure rate may be lower.
  - The offset agrees with mira_lc's DR3 calibration (+7.1 km/s) and its earlier DR4 number (+9.9 km/s, N 62, including
    hold-out).
  - Epoch means and medians are not usable.

**6D (`6d`), all 30,093 valid-RV stars.**
- **Inputs:**
  - all have a DR4 proper motion; 123 are flagged `unreliable_astrometry`; 4,929 have RUWE > 1.4;
  - positions from DR4 ra/dec;
  - ZS23 W_KJK distances;
  - v_los = RV − 6.99 km/s (the raw value is kept);
  - `observe.to_galactocentric` (AGAMA, project frame); φ = arctan2(y, x); v_φ positive along rotation.
- **Spatial spread** (d < 30 kpc: 29,822):
  - d percentiles 1/16/50/84/99: 2.4 / 4.8 / 7.7 / 10.9 / 22.6 kpc;
  - R percentiles: 0.3 / 1.3 / 4.0 / 8.1 / 17.6 kpc;
  - R < 5 kpc: 17,915; 5–10 kpc: 9,256; ≥ 10 kpc: 2,651.
- **Sanity check** (|z| < 1 kpc): median v_φ rises 34 → 74 → 128 → 162 → 186 km/s over R 0–5 kpc, then 202–225 km/s from
  5 to 15 kpc (flat). Median v_R stays within ±7 km/s and v_z within ±5 km/s.
  - Robust σ_φ falls from 110 (R < 1) to 33 km/s (R 10–15).
  - The RV offset moves the median v_φ and v_R by ≤ 3 km/s.
- **Not done:** removing the catastrophic RVs (e.g. a G_RVS < 11 cut, or mira_lc's own epoch-spectrum RVs); any bar
  analysis of the v_R and v_φ maps.

## 2026-12-02 — Is the DR4 Mira v_R fake? No butterfly by eye, but a quadrupole is there; its orientation follows the distance scale and the long-period Miras ~~, not the RVs~~ (RV part WITHDRAWN, see the next entry)

**User:** the bar shows no butterfly pattern in v_R, which probably means these v_R are fake.

**Scripts.**
- `scripts/test_dr4_mira_vR_quadrupole_vs_osarg.py`:
  - Test 1: m = 2 of ⟨v_R⟩, least squares with m = 0, 2, 4, |z| < 1 kpc, 200 bootstraps; node 45° behind the maximum, which
    is −26° for a MW-like bar in this frame;
  - 1b: matched footprints; 1c: period split and distance rescaling;
  - Test 2: RV-error test.
- `scripts/test_dr4_mira_vR_quadrupole_ingredient_swap.py`: DR3 against DR4 for the same stars.

**Figures.**
- `figures/gaia_dr4_lpv/dr4_mira_vR_quadrupole_test_vs_osarg_and_rv_error_by_grvs.png`: OSARG and DR4 Mira ⟨v_R⟩ maps,
  amplitude and node per ring, dispersion against G_RVS.
- `figures/gaia_dr4_lpv/dr3_vs_dr4_mira_vR_quadrupole_ingredient_swap.png`.

**Test 1, quadrupole at R 1–4 kpc.**

| sample | N | amplitude | node |
|---|---|---|---|
| OSARG (Zhang+24, DR3 RVs) | 7,924 | 20.1 ± 1.5 km/s | −11 ± 2° |
| DR4 Miras, all valid RVs | 8,612 | 10.6 ± 1.9 km/s | −44 ± 4° |
| DR4 Miras, G_RVS < 14 | 8,210 | 11.3 ± 1.5 km/s | −43 ± 4° |
| DR4 Miras, G_RVS < 11 | 1,652 | 2.5 ± 3.0 km/s | undefined |
| DR4 Miras, G_RVS 11–12 | 4,055 | 12.4 ± 2.3 km/s | −41 ± 5° |
| DR4 Miras, G_RVS ≥ 12 | 2,905 | 10.5 ± 3.6 km/s | −43 ± 12° |

- **Per ring:** OSARG 19–24 km/s at −5° to −13°; DR4 Miras (all) 10–11 km/s at −37° to −52°.

**Test 1b, matched footprints** (OSARG | DR4 Miras with G_RVS < 14):

| footprint | OSARG | DR4 Miras |
|---|---|---|
| \|b\| ≥ 3° | 20.8 ± 1.7 at −12° | 10.1 ± 1.8 at −42° |
| \|b\| < 3° | 16.3 ± 4.2 at −9° | 14.6 ± 3.4 at −45° |
| near side, x < 0 | 19.8 ± 2.2 at −13° | 13.0 ± 2.0 at −51° |
| far side, x > 0 | 21.4 ± 2.8 at −7° | 12.6 ± 2.7 at −20° |

The difference is not due to the footprint.

**Test 1c, DR4 Miras with G_RVS < 14.**

| log P | N | amplitude | node |
|---|---|---|---|
| 1.9–2.3 | 2,336 | 14.1 ± 3.0 | **−28 ± 6°** |
| 2.3–2.45 | 2,771 | 11.9 ± 2.4 | **−23 ± 7°** |
| 2.45–2.6 | 2,445 | 14.5 ± 2.8 | −59 ± 5° |
| 2.6–3.0 | 621 | 31.8 ± 6.0 | −73 ± 4° |

| all distances × | amplitude | node |
|---|---|---|
| 0.90 | 14.2 ± 1.6 | −25 ± 3° |
| 0.95 | 12.9 ± 1.5 | −33 ± 3° |
| 1.00 | 11.3 ± 1.5 | −43 ± 4° |
| 1.05 | 9.7 ± 1.7 | −52 ± 4° |
| 1.10 | 8.0 ± 1.7 | −54 ± 6° |

**Test 2, bulge** (R < 3, \|z\| < 1.5 kpc), robust σ after the median per 1° l bin:
- σ(v·n, line of sight) is 90 / 92 / 86 / 83 / 98 / 100 / 92 km/s for G_RVS 9–10, 10–11, 11–11.5, 11.5–12, 12–12.5,
  12.5–13 and 13–14, against OSARG 99.7 in the same region. It is flat.
- σ(v·l) rises from 97 to 129 km/s, as expected from distance errors that grow with distance.
- Only G_RVS ≥ 14 explodes: σ(v·n) 432 km/s, with 47% beyond 300 km/s.
- ~~So below G_RVS 14 the RVs are not dominated by large errors at the population level. The maser test's ~60% failure
  at G_RVS 11–12 does not carry over to the field Miras; its masers are long-period and dusty.~~ **WITHDRAWN (2026-12-02, next entry: the dispersion test is blind to random-replacement RV failures; RV-based bulge rotation is 0.74 of the proper-motion-based one).**

**Ingredient swap** (2,291 stars in both the DR3 Mira catalogue with a DR3 RV and the DR4 6D table).
- Only 3,284 of the 55,074 DR3 Miras have a DR3 RV.
- DR4 − DR3 RV: median −0.28 km/s, robust sd 2.79; 1.2% differ by > 20 km/s. By G_RVS (< 11, 11–12, ≥ 12): sd 2.3 /
  3.2 / 4.2.
- Proper motions agree to 0.09–0.10 mas/yr; distances to a ratio of 1.002 ± 0.012; periods agree.
- The quadrupole of the about 555 stars in the region is 7–11 ± 5–6 km/s in all 8 DR3/DR4 combinations. That is too few
  to separate the variants, but nothing changes between releases.

**Conclusions.**
- ~~The v_R are not fake: the RVs pass the dispersion test and agree with DR3.~~ **WITHDRAWN (2026-12-02, next entry: the dispersion test is blind to random-replacement RV failures; RV-based bulge rotation is 0.74 of the proper-motion-based one).** A 7σ quadrupole is present (11.3 ± 1.5 km/s);
  the 0.5 kpc median maps are too noisy to show it by eye.
- Its node is −23° to −28° for log P < 2.45, which matches the bar.
- The long-period Miras and the distance scale rotate it. Distances × 0.90 give −25°.
- *Hypothesis, untested:* the PL distances of long-period Miras are biased (the LMC PL scatter is 0.26–0.6 mag above
  log P 2.4, there is LSP-like period confusion, and ZS23 is steep above 2.6), and/or the overall MW zero point is off by
  about 5–10%.
- **Test proposed:** DR4 parallaxes of nearby O-rich Miras against their PL distances, by period.
- **Also:** the Mira quadrupole amplitude (12–14 km/s for log P < 2.45) is lower than the OSARGs' 20 km/s; not explained.
- **Remove** the G_RVS ≥ 14 RVs.

## 2026-12-02 — Gaia DR4's published Mira RVs on the mira_lc maser benchmark, and a coherent-signal test in the field: about a quarter of the field Mira RVs behave as random values (the earlier "RVs not fake" is WITHDRAWN)

**User:** there are masers in mira_lc; check against that benchmark.

**Inputs.**
- **Script:** `scripts/benchmark_dr4_published_rv_on_mira_lc_masers.py`.
- **Benchmark:** mira_lc `data/dr4_rv/benchmark/stars.csv`: 337 maser Miras with DR4 epoch RVS (calib 157, hold-out 145,
  unsplit 35); truth is the maser systemic velocity (`progress_RVS.md` Sect. 12d).
- **Protocol (12d):** dev (calib + unsplit) and hold-out reported separately; zero point = median(V − maser) on calib
  stars with G_RVS < 12; failure = no velocity or |V − maser − ZP| > 20 km/s.
  - Gaia values are published numbers, so nothing is tuned on the hold-out.
- **Outputs:** `data/dr4_published_rv_mira_lc_maser_benchmark_summary.csv`; figure
  `figures/gaia_dr4_lpv/dr4_published_rv_vs_mira_lc_maser_benchmark_by_grvs.png`.

**Benchmark results.**
- 194 of the 337 benchmark stars are in our field O-rich candidates. Benchmark period median 439 d; field O-rich 292 d.
- Valid flag per bin: < 11: 50/98; 11–12: 36/59; 12–13: 15/78; 13–14: 3/59; ≥ 14: 7/43.
- Zero points: valid +9.66, any flag +7.58, `rv_median_robust` +8.43 km/s.
- **Failure %, dev | hold-out:**

| G_RVS | Gaia valid | Gaia any flag | `rv_median_robust` | LPV RV model | mira_lc stack | mira_lc default |
|---|---|---|---|---|---|---|
| < 11 | 61 \| 61 | 46 \| 55 | 44 \| 55 | 98 \| 100 | 0 \| 2 | 4 \| 7 |
| 11–12 | 75 \| 67 | 72 \| 67 | 88 \| 74 | 100 | 0 \| 0 | 0 \| 4 |
| 12–13 | 92 \| 85 | 92 \| 85 | 92 \| 90 | 100 | 8 \| 5 | 8 \| 8 |
| 13–14 | 100 \| 96 | 100 \| 96 | 97 \| 92 | 100 | 30 \| 12 | 30 \| 15 |
| ≥ 14 | 97 \| 100 | 97 \| 100 | 100 | 100 | 91 \| 62 | 89 \| 62 |

  - mira_lc stack robust sd: 1.8–3.6 km/s at G_RVS < 13. Gaia's robust sd is > 50 km/s wherever ≥ 50% fail; Gaia any
    flag dev < 11: 24.9; `rv_median_robust` dev < 11: 16.9.
- **Among stars WITH a valid Gaia RV,** failure dev | hold-out: < 11 22% (N 27) | 26% (23); 11–12 60% (20) | 44% (16);
  12–13 50% (6) | 33% (9).
  - By period (pooled): < 350 d 29% (14); 350–450 d 44% (62); > 450 d 40% (35).
  - Benchmark stars in our O-rich sample: 43% (67).
- **The failures are random values, not noisy or shrunk ones** (45 of 111 valid fail):
  - |error| percentiles 16/50/84: 61 / 109 / 225 km/s;
  - Gaia (minus ZP) against maser: slope −0.18, correlation −0.05;
  - robust sd of the failed Gaia values 88.9 km/s, against 58.2 for their maser values;
  - good valid RVs: slope 0.97, correlation 0.99.

**Consequence for the earlier test.** Replacing a velocity by an uncorrelated one with a spread like the intrinsic
dispersion barely changes a dispersion. So the bulge σ(v·n) test (previous entry, Test 2) could not see these failures.
Its conclusion is WITHDRAWN.

**Coherent-signal test** (`scripts/test_dr4_mira_vR_quadrupole_vs_osarg.py`, Tests 2b and 2c). Random failures dilute
coherent signals by (1 − f).
- **Bulge line-of-sight rotation:** slope of the median v·n per 2° in l, |l| < 10°, R < 3 kpc, |z| < 1.5 kpc.

| sample | N | slope (km/s per deg) | ratio to OSARG |
|---|---|---|---|
| OSARG | 7,663 | 9.45 ± 0.31 | — |
| DR4 Miras, G_RVS < 14 | 8,421 | 7.02 ± 0.24 | **0.74 ± 0.03** |
| G_RVS < 11 | — | — | 0.77 ± 0.06 |
| G_RVS 11–12 | — | — | 0.76 ± 0.04 |
| G_RVS 12–14 | — | — | 0.70 ± 0.06 |
| G_RVS ≥ 14 | — | — | 0.27 ± 0.82 |

- **Rotation from proper motions only** (no RV): far − near side median v·l, |l| < 5°.
  - OSARG −141.7 ± 5.3 km/s; DR4 Miras (G_RVS < 14) −143.6 ± 4.3, ratio **1.01 ± 0.05**.
  - Per G_RVS bin: 0.94 ± 0.13 / 0.98 ± 0.05 / 0.96 ± 0.07.
- **Result:** Miras and OSARGs rotate the same in proper motion, so neither the population nor the distances explain the
  RV-based shortfall.
  - About a quarter (1 − 0.74) of the field DR4 Mira RVs behave as random values. That matches the benchmark's 22–26%
    among valid RVs at G_RVS < 11.
  - The rate is flat across G_RVS 9–14 in the field, unlike the benchmark's higher 11–12 rate (N 16–20, maser stars).
  - Caveat: the OSARGs' own DR3 RVs are the reference; any OSARG failures would make the Mira fraction larger.
- **Effect on the quadrupole:** the RV dilution (0.74) explains part of the Mira/OSARG quadrupole ratio
  (11.3 / 20.1 = 0.56). *Hypothesis:* the rest, and the node rotation, come from long-period distances (previous entry).
- **Recommendation (not done):** replace Gaia's published RVs for the field Miras with mira_lc's stack RVs (0–8% failure,
  2–4 km/s at G_RVS < 13) once mira_lc runs on the field sample. Otherwise model a ~25% random-RV contamination.

## 2026-12-02 — The Zhang et al. (2024) LA-LPV (OSARG + LSP) selection redone on Gaia DR4: periods 37× sharper, but per-star distances no better; the recipe's extra DR4 stars are contaminated

**User:** repeat the Zhang et al. 2024 steps to select OSARGs (and SRVs) and verify their distances as we did for the
Miras; is there an improvement since DR3?
- The paper selects OSARGs (sequence B, 1.6 < log P < 1.9) and LSPs (sequence D, 2.4 < log P < 2.9). SRVs are what its
  G amplitude < 0.15 cut removes, so I followed the paper.

**Inputs.**
- **Script:** `scripts/zhang2024_lalpv_selection_dr3_vs_dr4.py`, with the DR4 dominant period by default; `--period first`
  as a sensitivity run.
- **Paper:** MNRAS 533, 3395, Sect. 2.
- **Figures:**
  - `figures/gaia_dr4_lpv/lalpv_zhang2024_selection_dr3_vs_dr4_distances_lmc_and_parallax_validation.png` (and
    `..._first_period.png`): σ_M distributions, DR3 vs DR4 periods, LMC W_JKs–log P, LMC scatter at fixed period, PL vs
    parallax distance per distance bin, DR4 parallax M_JKs–log P;
  - `figures/gaia_dr4_lpv/lalpv_zhang2024_dr4_pl_minus_parallax_distance_modulus_and_lmc_residual_by_amplitude.png`.
- **Table:** `data/gaia_dr4_lalpv_zhang2024_selection.csv` (602,174 DR4 candidates).

**Paper's recipe, checked on its own file** (`data/osarg_zhang2024/gaia_dr3_lpv_withdist.fits`, 107,845 rows).
- **Cuts:** AAA, gal_contam 0, best_class_score > 0.8, amplitude < 0.15, the two log P windows.
- **Relation actually used:** M_JKs = −3.96 log P − 0.322 (OSARG) and −4.40 log P + 4.629 (LSP), reproduced to 5e-5 mag.
  The printed β (−17.95 / −23.41) are apparent LMC values before the ~0.2 mag Gaia offset the paper describes.
- **Error:** σ_M = √((α σ_logP)² + (σ_α log P)² + σ_β²), with (σ_α, σ_β) = (0.04, 0.13) and (0.11, 0.23); matches the file.
- **Sample:** σ_M < 0.4 gives 45,819 (OSARG 45,504, LSP 315), of which 33,704 have a DR3 RV. Both reproduced.

**DR4, the same steps.**
- **Inputs:** the dominant period and its G semi-amplitude; 2MASS from our DR3-neighbour cross-match.
- **Not available:** gal_contam and best_class_score. No DR4 classifier table is downloaded; mira_lc has
  `scripts/dr4_adql/04_classifier.adql` but did not run it for all LPVs.
  - Measured on DR3 with our 2MASS: the YSO cut removes 22.3% (121,752 → 94,610).
- **Cut flow:**
  - 1,208,338 LPVs with a photometric model;
  - AAA 1,141,323; amplitude < 0.15: 965,088;
  - windows **602,174** (OSARG 307,684, LSP 294,490);
  - σ_M < 0.4: **601,045**, against the paper's 45,819.
- **First period instead:** 607,444 / 606,252. It equals the dominant one for 92%, and every conclusion below is the same.

**1. Period precision.** For the 76,630 stars in both catalogues:
- median σ_logP is 0.1347 in DR3 and **0.0036** in DR4;
- median σ_M is 0.695 in DR3 and 0.361 in DR4.
- By sequence:
  - OSARG σ_M median 0.206 (DR3) and 0.147 (DR4), against a floor of 0.148 set by the PL parameters;
  - LSP 1.191 (DR3, 0.5% pass) and 0.372 (DR4, 99.6% pass).
- So σ_M < 0.4 no longer selects anything, and the LSP sequence passes it.

**2. Per-star distance accuracy for the paper's stars: no improvement.**
- **Method:** DR4 parallaxes corrected by `tentative_parallax_bias` (median −0.052 mas, subtracted as the DR4 data model
  says); OSARG window, outside the MCs.

| DR4 parallax_over_error | N | DR3 periods: median d_PL/d_plx, robust sd ln | DR4 periods: same |
|---|---|---|---|
| > 10 | 12,166 | 1.006, 0.150 | 1.008, 0.147 |
| > 20 | 5,268 | 0.977, 0.115 | 0.979, 0.113 |
| > 50 | 264 | 0.971, 0.083 | 0.966, 0.085 |

- **Distance moduli** (poe > 20): μ_PL − μ_plx median −0.049 (DR3 periods) and −0.046 (DR4 periods); robust σ 0.250 and
  0.244 mag; 10.6% beyond 0.6 mag in both.
- **PL part** after removing the median parallax error in quadrature: 0.30 / 0.24 / 0.18 mag for poe > 10 / 20 / 50, the
  same for both. *Hypothesis, untested:* the trend with poe means the quadrature subtraction underestimates the parallax
  term, so the PL width is ≲ 0.18–0.24 mag (8–11% in distance).
- **Periods:** 73.5% of the paper's OSARGs keep their period within 0.02 dex in DR4. The width comes from the relation,
  not from period errors.

**3. Distance scale.**
- DR4 parallaxes confirm the paper's scale to 0–3%: ratio 1.006 / 0.977 / 0.971.
- Without `tentative_parallax_bias` the ratio is 0.747 (poe > 10). The correction matters.
- DR4 parallaxes validate **12,166** of the paper's σ_M < 0.4 OSARGs at poe > 10; DR3 parallaxes validated 1,985 (6×).

**4. The extra DR4 stars do not follow the relation.**
- **All DR4 OSARG candidates** (poe > 10): median ratio 1.205, sd 0.336 (N 126,946).
  - In the paper's file: 1.010, 0.151 (N 15,715).
  - Not in it: 1.256, 0.355 (N 111,231).
- **Stars not in the paper's file, poe > 20,** μ_PL − μ_plx by G semi-amplitude:

| G semi-amplitude | N | median | robust σ | beyond 0.6 mag |
|---|---|---|---|---|
| < 0.02 | 25,494 | **+0.79** | 0.64 | 35% |
| 0.02–0.05 | 20,503 | +0.15 | 0.60 | 31% |
| 0.05–0.15 | 8,214 | +0.02 | 0.33 | 21% |

- **score_lpv** does not clean them: median ratio 1.13–1.30 and sd 0.28–0.40 for every value.
- **Why the extra stars:** DR3's SOS required QR5(G) > 0.1 mag; DR4 goes an order of magnitude lower (DR4 LPV paper,
  App. C). The DR4-only stars are mostly very low amplitude, and the YSO cut is missing.
  - *Hypotheses, untested:* spurious scan-law periods, or other sequences. Test: the DR4 classifier, and periods against
    OGLE in the bulge.
- **Paper's recalibration step redone with DR4 parallaxes** (poe > 20): OSARG offset +0.340 mag with robust sd 0.703;
  LSP +0.129 with 0.526. That is contamination, not a usable recalibration.

**5. LMC.**
- **DR3:** the LMC test is impossible. 468 candidates within 8°, sitting −1.7 mag off the relation; they are not OSARGs
  and LSPs.
- **DR4:** 17,666 candidates, but the OSARG window mixes several sequences. Overall robust σ 0.75 mag, with peaks near
  −1.1, −0.3, +0.3 and +0.8 mag.

| G semi-amplitude | N | median | robust σ |
|---|---|---|---|
| < 0.02 | 1,726 | +0.57 | 0.61 |
| 0.02–0.05 | 2,434 | −0.35 | 0.57 |
| 0.05–0.1 | 1,250 | −0.06 | 0.53 |
| 0.1–0.15 | 318 | +0.25 | 0.29 (narrow core) |

  - There is a vertical stripe of spurious periods at log P ≈ 1.67.
- **LSP window:** robust σ 0.33–0.42 mag at log P > 2.55, and 0.72–1.30 at 2.40–2.50.

**Answer.**
- **Improved:** period precision (37×); the σ_M cut now keeps LSPs; DR4 parallaxes give 6× more validation stars and
  confirm the paper's distance scale to ≤ 3%.
- **Not improved:** the per-star distance accuracy of the paper's sample (0.24–0.25 mag robust σ at poe > 20 with either
  period), because it is set by the PL relation's width.
- **The recipe applied naively to DR4** gives 13× more stars, most of them low-amplitude stars off the relation. A DR4
  version needs extra cuts: the DR4 classifier (YSO), an amplitude floor, and removal of spurious periods. Not done.

## 2026-12-02 — DR4 LA-LPVs: how many are new since DR3, and their spatial and kinematic maps against DR3

**User:** how many of the DR4 LA-LPV candidates are not in DR3; spatial and kinematic maps of DR4 against DR3.

**Inputs.**
- **Script:** `scripts/dr4_lalpv_new_stars_and_maps_vs_dr3.py`.
- **DR3:** the paper's final 6D sample from `make_osarg_data.final_sample`.
- **DR4:** the recipe sample of the previous entry (σ_M < 0.4, dominant period, no YSO / gal_contam cut), with DR4
  astrometry and DR4 `radial_velocity_single` where it is flagged valid.
- MCs removed (12° around the LMC, 6° around the SMC).

**Figures.**
- `figures/gaia_dr4_lpv/lalpv_dr4_vs_dr3_sky_face_on_density_and_mean_vR_vphi_maps.png`: rows DR3 / DR4 all / DR4 new
  only; columns sky, face-on density, mean v_R, mean v_φ (|z| < 1 kpc, 0.5 kpc pixels with ≥ 15 stars).
- `figures/gaia_dr4_lpv/lalpv_dr4_mean_vR_maps_by_g_amplitude.png`.

**1. How many are new.** The 601,045 DR4 candidates (all have a DR3 counterpart through our 2MASS route):

| status in DR3 | N | % |
|---|---|---|
| in the paper's final sample | 32,129 | 5.3% |
| in the paper's file, σ_M ≥ 0.4 in DR3 | 44,444 | 7.4% |
| in the DR3 LPV catalogue, not in the paper's file | 303,916 | 50.6% |
| not in the DR3 LPV catalogue | 220,556 | 36.7% |

- **New** (not in the paper's file): **524,472 (87.3%)**; 503,787 outside the MCs.
- **Why the DR3-catalogued ones were not in the paper** (first DR3 cut they fail): no DR3 period 248,923; DR3 period
  outside the windows 19,948; DR3 amplitude ≥ 0.15: 13,213; best_class_score ≤ 0.8: 21,797; other 35.
- **New stars by G semi-amplitude:** < 0.02: 140,845 (100% new); 0.02–0.05: 187,694 (90%); 0.05–0.1: 146,690 (77%);
  0.1–0.15: 49,243 (78%).
- **New stars by sequence:** OSARG 276,534; LSP 247,938.
- **Lost by DR4:** 13,690 of the paper's 45,819 final stars.
  - DR4 period outside the windows 6,813; DR4 LPV without a published period 6,248; DR4 amplitude ≥ 0.15: 542;
    no DR4 LPV with 2MASS 63; σ_M ≥ 0.4: 24.

**2. RVs.** 478,146 of the 580,045 field candidates (82.4%) have a valid DR4 RV; 419,649 of them had no DR3 RV.
- **DR4 − DR3 RV** for 58,497 stars with both: median −0.04 km/s, robust sd 0.97; 0.06% differ by > 20 km/s.
  - By G_RVS (< 11, 11–12, 12–13, ≥ 13): sd 0.69 / 0.99 / 1.54 / 3.08.
- The LA-LPV RVs do not have the Mira problem.

**3. Maps and numbers** (outside the MCs).

| sample | N | R < 5 kpc | v_R m = 2 at R 1–4 kpc | bulge l.o.s. slope (km/s/deg) | median v_φ, R 4–6 |
|---|---|---|---|---|---|
| DR3, Zhang+24 final | 33,606 | 16,735 | 20.1 ± 1.5 at −11.3 ± 2.2° | 9.45 ± 0.29 | 200.8 |
| DR4, all | 478,146 | 215,745 | 22.3 ± 0.4 at −8.5 ± 0.5° | 9.57 ± 0.09 | 200.4 |
| DR4, new only | 408,035 | 180,504 | 22.3 ± 0.5 at −8.3 ± 0.6° | 9.56 ± 0.09 | 200.7 |
| DR4, in the paper's file | 70,111 | 35,241 | 22.9 ± 1.1 at −9.2 ± 1.2° | 9.69 ± 0.22 | 198.6 |
| DR4, amplitude ≥ 0.05 (provisional) | 171,625 | 95,935 | 25.2 ± 0.7 at −10.3 ± 0.7° | 9.69 ± 0.13 | 197.7 |

- **Distances:** d percentiles 16/50/84 are 4.13 / 7.13 / 10.52 kpc for DR3 and 4.18 / 7.77 / 12.99 for DR4 all.
- **Face-on density (DR4):** fills the far side out to R ≈ 15–20 kpc, with line-of-sight streaks. A streak at
  y ≈ 2.5 kpc, x > 5 kpc sits where the Sgr dSph projects (l 5.6°, b −14°, d ≈ 26.5 kpc → x ≈ 17.5, y ≈ 2.5).

**4. The far-side v_R pattern in the DR4-all map is a distance artefact of the low-amplitude stars.**
- **R 1–4 kpc, near side (x < 0) vs far side (x > 0):**

| sample | near side | far side |
|---|---|---|
| DR3 | 19.8 ± 2.1 at −13° | 21.4 ± 2.8 at −7° |
| DR4, amplitude ≥ 0.05 | 25.4 ± 0.7 at −11° | 23.9 ± 1.3 at −11° |
| DR4, 0.02–0.05 | 14.0 ± 0.8 at −16° | 38.6 ± 1.2 at −3° |
| DR4, < 0.02 | 28.5 ± 1.4 at −85° | 68.0 ± 1.5 at −1° |

- **Per ring for amplitude ≥ 0.05**, R 1–2 … 7–8: 25.6, 26.2, 23.8, 14.6, 7.6, 4.6, 2.4 km/s, all at −6° to −12°.
  DR3: 18.9, 19.6, 23.9, 15.7, 6.9, 3.6, 5.2.
- **Why an artefact:** the < 0.02 stars have PL distances +0.79 mag too far (previous entry). Their v_R map is a
  far-side pattern aligned with the Sun–GC line. That is the signature found in the 2026-10 mock test (distance errors
  rotate rotation into v_R; fake quadrupole along the Sun–GC line, same signs as the bar).
- **The amplitude ≥ 0.05 subset:**
  - near and far sides agree, and its node matches DR3's (−10° to −11°);
  - its amplitude is 25.2 ± 0.7 against DR3's 20.1 ± 1.5, a 3σ difference that is not explained.
  - The 0.05 floor is my provisional choice, not a decision.

## 2026-12-02 — The LA-LPV distance errors measured against DR4 parallaxes, and whether they make the Sun–GC-aligned v_R pattern

**User:** verify the distance error of the LA-LPV sample. A 10% error should not give a v_R pattern aligned with the
x-axis; that pattern signals a very large distance error.

**Inputs.**
- **Script:** `scripts/measure_lalpv_distance_error_vs_dr4_parallax.py`.
- **Figure:** `figures/gaia_dr4_lpv/lalpv_distance_error_from_dr4_parallaxes_and_nbody_vR_artefact_test.png`:
  - (a) ln(d_PL ϖ) histograms with the fitted distributions;
  - (b) core error and fraction > 20% off per sample;
  - (c), (d) N-body near/far quadrupole amplitude and node per error model;
  - bottom row: N-body v_R maps with no error, Gaussian 10%, the fitted amplitude ≥ 0.05 model and the fitted
    amplitude < 0.02 model.

**Method.**
- **Error model:** δ = ln(d_PL/d_true) ~ (1 − f) N(μ1, s1) + f N(μ2, s2), with s2 > s1. The observed DR4 parallax
  (minus `tentative_parallax_bias`) ~ N(e^δ/d_PL, 1.1 σ_ϖ). δ is marginalised on a grid; maximum likelihood.
- **Stars:** outside the MCs, RUWE < 1.4, predicted parallax/error (1/d_PL)/σ_ϖ > 5. The cut is never on the observed
  parallax. At most 30,000 per sample.
- **Synthetic recovery:** a true core of 0.12 is recovered as 0.118 with k fixed at its true value. With k free the fit is
  degenerate (core 0.103, k running to 2), hence k is fixed at 1.1 (DR4 classical-pulsator paper).
  - k = 1.0 / 1.3 moves the core by +0.7 / −1.1 points (paper's stars) and the fraction > 20% off by ≤ 0.03.
- **Stability:** the two random halves agree to within 2 points in the core and 0.09 in f.
- **Distances probed:** d_PL median 5.5–8.3 kpc depending on the sample, so these are bulge-distance stars.
- **Caveat:** a residual parallax zero point of 0.01 mas shifts the bias by about 7% at 7 kpc.

**Results** (core = the narrow component; mixture statistics are model-independent summaries):

| sample | N | core bias | core error | f (outlier mean, width) | 68% half-width | > 20% off | > 50% off |
|---|---|---|---|---|---|---|---|
| paper's stars, DR3 PL | 26,528 | −1.9% | 8.1% | 0.45 (×0.98, 0.27) | 14.0% | 26% | 6% |
| paper's stars, DR4 PL | 26,592 | −0.8% | 10.0% | 0.41 (×0.92, 0.30) | 16.1% | 29% | 8% |
| DR4 amplitude ≥ 0.05 | 30,000 / 135,120 | −3.8% | 17.3% | 0.22 (×0.61, 0.65) | 24.0% | 44% | 16% |
| DR4 0.02–0.05 | 30,000 / 129,128 | +2.4% | 22.9% | 0.08 (×1.12, 0.80) | 24.6% | 48% | 12% |
| DR4 < 0.02 | 30,000 / 90,214 | **+33.9%** | 27.1% | 0.12 (×1.52, 0.60) | 29.3% | **72%** | **37%** |

- **Per sequence, amplitude ≥ 0.05:** OSARG core 14.4%, > 20% off 30%; LSP core 19.8%, 51% (22% of them with d_PL ×0.47).
- **Amplitude < 0.02:** OSARG +40.7% bias, 78% > 20% off; LSP +18.3%, 63%.
- **Dependence on d_PL:**
  - amplitude ≥ 0.05: bias −21% / −11% / −5.5% at d_PL < 2 / 2–3.5 / 3.5–6 kpc;
  - amplitude < 0.02: −3% / +10% / +21%.
  - The error depends on d_PL, so these are P(δ | d_PL), not one number.

**N-body test** (`mock/nbody_stars_mwframe.hdf5`, bar at 27°, 600,000 particles drawn by mass; distances × e^δ;
v_R m = 2 at R 1–4 kpc, |z| < 1 kpc):

| error model | all | near (x < 0) | far (x > 0) | far/near |
|---|---|---|---|---|
| none | 17.2 at −26° | 15.8 at −28° | 18.6 at −24° | 1.18 |
| Gaussian 10% | 21.1 at −13° | 20.1 at −14° | 22.1 at −12° | 1.10 |
| Gaussian 20% | 25.9 at −8° | 24.9 at −8° | 26.7 at −8° | 1.07 |
| Gaussian 40% | 26.6 at −4° | 25.3 at −5° | 27.7 at −4° | 1.10 |
| fitted, paper's stars (DR4 PL) | 22.9 at −8° | 24.0 at −8° | 21.6 at −10° | 0.90 |
| fitted, DR4 amplitude ≥ 0.05 | 23.5 at −8° | 23.4 at −7° | 23.5 at −9° | 1.00 |
| fitted, DR4 0.02–0.05 | 24.5 at −6° | 22.5 at −6° | 26.3 at −6° | 1.17 |
| fitted, DR4 < 0.02 | 27.1 at −4° | 9.6 at −17° | 38.0 at −3° | **3.95** |

- **Data** (maps entry): DR3 near 19.8 at −13°, far 21.4 at −7° (1.08); DR4 amplitude ≥ 0.05: 25.4 at −11°, 23.9 at −11°
  (0.94); 0.02–0.05: 14.0 at −16°, 38.6 at −3° (2.76); < 0.02: 28.5 at −85°, 68.0 at −1° (2.39).

**Conclusions.**
- **The user's premise holds only in part.** A symmetric 10% error already rotates the N-body node from −26° to −13° and
  raises the amplitude by 23%. The Sun–GC alignment itself does not need large errors. The strong far-side excess
  (far/near ≫ 1) does: it needs a systematic over-estimate. The fitted amplitude < 0.02 model (+34% bias) gives
  far/near 3.95 and a far-side node of −3°, the pattern in the data.
- **Not reproduced:** the 0.02–0.05 data show far/near 2.76, but the fitted model gives 1.17. *Hypothesis, untested:* the
  error grows with d_PL (as for amplitude < 0.02) and the parallax-informative stars under-represent the far side; the
  N-body's spatial distribution also differs from the data.
- **The paper's own stars are not "10%":** the core is 8–10%, but 68% half-width 14–16%, 26–29% of stars > 20% off,
  6–8% > 50% off. Their measured error turns the N-body node from −26° to −8°.
  - *Hypothesis, untested:* the DR3 OSARG node (−11°) is mostly this artefact.
  - The dynamical pipeline forward-models a single Gaussian σ_DM = 0.208 mag (9.6%), narrower than the measured
    distribution. Test proposed (not run): re-run the OSARG mock with the measured mixture error.
- **DR4 recipe stars:** errors 2–3× the paper's (68% half-width 24–29%). Amplitude < 0.02 is unusable for kinematics.

## 2026-12-02 — DR4 LA-LPV distances brought back to DR3 quality: Tier 1 = Zhang+24 recipe + 5–95% G range ≥ 0.15 mag (92k stars with a valid RV, 2.7× DR3)

**User:** make the DR4 LA-LPV distance errors better; it was possible in DR3, so it should be possible in DR4.

**Scripts.**
- `scripts/dr4_lalpv_feature_scan_for_distance_quality.py`: builds `data/gaia_dr4_lalpv_features_for_distance_quality.parquet`
  (1,141,323 DR4 LPVs with a G model and 2MASS AAA), then scans features.
- `scripts/dr4_lalpv_improved_selection_and_pl_recalibration.py`: stages `steps`, `variants`, `final --relation
  zhang24|dr4recal`, `slopecheck`.

**Protocol.**
- **MW metric:** δ = ln(d_PL ϖ), with ϖ = DR4 parallax − `tentative_parallax_bias`, clipped at 1e-3 so negative parallaxes
  count as bad. Stars outside the MCs, RUWE < 1.4, predicted ϖ/σ > 10. f20 = |δ| > ln 1.2, f50 = |δ| > ln 1.5.
- **LMC metric:** residual about the relation + 18.48.
- **Tuning and held-out halves:** cuts are chosen on the tuning half (source_id // 7 even); all final numbers are on the
  held-out half.
- **No colour cuts** (J−Ks, ΔW): they help slightly, but J−Ks is reddened in the plane, which would make the selection
  depend on position.

**What separates good from bad distances** (tuning half; reference: the paper's stars with DR3 distances, f20 0.290,
f50 0.073).
- **OSARG window, G semi-amplitude:**

| G semi-amplitude | f20 | median δ |
|---|---|---|
| < 0.01 | 0.83 | +0.40 |
| 0.01–0.02 | 0.69 | +0.27 |
| 0.02–0.03 | 0.52 | |
| 0.03–0.05 | 0.38 | |
| 0.05–0.07 | 0.28 | |
| 0.07–0.10 | 0.27 | |
| 0.10–0.15 | 0.34 | |

- **5–95% G range (`trimmed_range_mag_g_fov`):** f20 0.83 below 0.05 mag, 0.42 at 0.10–0.15, 0.26–0.31 at 0.15–0.5.
- **DR3 classifier score > 0.8:** f20 0.316, f50 0.074, essentially the DR3 quality. Stars with no DR3 LPV entry:
  f20 0.671.
- **LSP window:** worse everywhere (f20 ≥ 0.41). `phot_variable_best_class` is LPV for 601,891 of 602,174 candidates, so
  it is no YSO filter.

**Variants** (tuning half, OSARG window, f20 / f50, field stars):
- 5–95% range ≥ 0.15: **0.287 / 0.076, 124,595**;
- amplitude ≥ 0.05: 0.281 / 0.076, 99,079;
- amplitude ≥ 0.04 and range ≥ 0.15: 0.283 / 0.074, 115,205.
- LSP, log P ≥ 2.5, not C, range 0.1–0.3: 0.371 / 0.079, 132,998.

**Adopted.**
- **Tier 1 (OSARG):** recipe plus 5–95% G range ≥ 0.15 mag. This is DR3's own catalogue condition (> 0.1), tightened.
- **Tier 2 (LSP):** log P ≥ 2.5, chemical_type not C, range 0.1–0.3 mag.

**Held-out half, with the Zhang+24 relation.**
- **Quick metric:**

| sample | N | rsd | f20 | f50 |
|---|---|---|---|---|
| paper's stars, DR3 PL | 8,048 | 0.155 | 0.295 | 0.071 |
| Tier 1 | 16,107 | 0.152 | **0.292** | 0.078 |
| Tier 2 | 18,275 | 0.204 | 0.373 | 0.077 |
| DR4 recipe | 85,932 | 0.261 | 0.491 | 0.192 |

- **Mixture fit by PL distance** (68% half-width; fraction > 20% off; fraction > 50% off):

| d_PL | paper's stars (DR3) | Tier 1 | Tier 2 |
|---|---|---|---|
| 2–3.5 kpc | 19.7%; 34%; 15% | 17.1%; 31%; 11% | 22.6%; 47%; 12% |
| 3.5–6 kpc | 14.6%; 26%; 8% | 14.1%; 25%; 9% | 20.0%; 38%; 8% |
| 6–10 kpc | 14.9%; 26%; 4% | 15.6%; 27%; 3% | 16.9%; 32%; 4% |

  - 0–2 kpc: Tier 1 25.7% / 46% / 26%; too few paper stars to compare (185).
- **Tier 1 equals DR3 at 3.5–10 kpc and is better at 2–3.5 kpc.**
- **Counts (field):** Tier 1 124,595, with a valid DR4 RV 92,068 (DR3 paper 6D: 33,606); R < 5 kpc with RV 49,467 (DR3:
  16,735). Tier 2: 132,998 / 104,046. 20,500 of Tier 1 are in the paper's final sample.
- **v_R m = 2 at R 1–4 kpc:**

| sample | all | near side | far side |
|---|---|---|---|
| Tier 1 | **25.2 ± 1.0 at −12.1 ± 1.0°** | 24.9 at −14° | 24.7 at −10° |
| Tier 2 | 23.6 at −8.9° | 19.9 | 30.2 (far excess) |
| Tier 1 + 2 | 24.3 ± 0.6 at −10.5° | | |
| DR3 | 20.1 at −11° | | |

  - Tier 1's near and far sides agree: the far-side artefact is gone.

**PL recalibration with DR4 parallaxes: NOT adopted.** *(REVISED later on 2026-12-02: the parallax-free bulge-width test shows the flat slope gives smaller errors in the MW sample; the adopted relation is now the DR4 slope with the LMC zero point. See "Best DR4 LA-LPV distances and a distance-error model for the pipeline".)*
- **The fit:** slopes OSARG −2.08 and LSP −2.12 (paper −3.96 / −4.40). Zero points at the pivot: −7.162 (vs −7.252) and
  −7.151 (vs −7.251).
- **Robust in the MW:** the slope is −1.6 to −2.5 for predicted poe > 5 / 10 / 20 and for d_PL 2–4 and 4–8 kpc. With the
  paper relation, the held-out median δ rises with log P: Tier 1 −0.13 → +0.09 (1.60 → 1.85); Tier 2 −0.17 → +0.18
  (2.50 → 2.85). The median d_PL is about 5 kpc in every bin.
- **Contradicted by the LMC:** Tier 2 has clipped sd 0.25 mag and slope **−3.97 ± 0.03**, with M(log P 2.7) = −7.258
  against the paper's −7.251. Tier 1 in the LMC is mixed (slope −0.07, sd 0.72), so it cannot test the OSARG slope.
- **Cause unresolved.** *Hypotheses, untested:* (i) period-dependent contamination by other sequences in the MW sample;
  (ii) a colour-dependent residual parallax zero point for these very red stars. Test: δ against BP−RP / nu_eff at fixed
  period.
- **Recalibrated version, for the record** (`--relation dr4recal`):
  - held-out Tier 1 f20 0.287, f50 0.067; Tier 2 0.323, 0.054;
  - 6–10 kpc: Tier 1 14.2% / 22% / 2%;
  - v_R: Tier 1 near 29.3 at −10°, far 18.0 at −14° (unbalanced); Tier 2 near 23.2, far 25.3.

**Outputs.**
- `data/gaia_dr4_lalpv_improved_selection_zhang24_relation.csv` (257,593 field stars, tier, distances, RV-valid flag).
- `figures/gaia_dr4_lpv/lalpv_dr4_improved_selection_distance_error_vs_dr3_and_vR_map_zhang24_relation.png` and
  `..._dr4recal_relation.png`.

**Still open.**
- Tier 1's v_R amplitude (25.2) is above DR3's (20.1). The same is true of every DR4 subset; unexplained.
- The OSARG-window LMC still mixes sequences, so the OSARG relation is validated only by parallaxes.

## 2026-12-02 — Best DR4 LA-LPV distances and a distance-error model for the pipeline: DR4 slope with the LMC zero point; core 13.6% (0.295 mag) plus 5–11% outliers; full 6D for 92,068 (Tier 1) and 196,114 (Tier 1 + 2) stars

**User:** "If the job is to get the distance of the LALPV as good as possible and I need a robust distance uncertainty
error for my dynamical modelling pipeline. Can you give me this, and how many stars will we have in the LALPV sample
with full 6D phase space?"

**Script:** `scripts/dr4_lalpv_distance_error_model_for_pipeline.py`. Stages:
- `diagnose`;
- `bulge --relation zhang24|dr4recal|plc|plc_dwl|plc2`;
- `evaluate [--only-new]`;
- `periods`;
- `counts`;
- `final`, which makes every adopted number below;
- `syst`, written but not run.

Samples: Tier 1 and Tier 2 of the previous entry, field stars only.

**Figure:** `figures/gaia_dr4_lpv/lalpv_dr4_final_distances_error_model_for_pipeline_bulge_test_and_6d_sample.png`. Panels:
- (a) bulge peak vs log P quartile, with the expectation for an unbiased scale;
- (b) held-out parallax test, Zhang+24 vs final relation;
- (c) measured error vs PL distance, with both models injected;
- (d) the error models in distance modulus, against Gaussian σ_DM 0.208 and 0.271;
- (e) Tier 1 mean v_R map with the final distances;
- (f) R distribution of the 6D stars, DR3 vs DR4.

**Outputs.**
- `data/gaia_dr4_lalpv_final_distances_and_6d.csv`: 257,593 field stars. Columns: tier, d_final, d_zhang24, DR4 proper motions,
  RV, valid-RV flag, has_6d (196,114), and x, y, z, vx, vy, vz, R for the 6D stars.
- `data/dr4_lalpv_pipeline_distance_error_model.json`: relation and error models.
- `data/dr4_lalpv_final_relation_distance_error_fits_and_injection.csv`: every mixture fit, data and injections.

### 1. Where the Zhang+24-relation distances disagree with DR4 parallaxes (`diagnose`)

Tuning half, RUWE < 1.4, predicted poe > 5. Median δ = ln(d_PL ϖ) per bin.

**Tier 1, d_PL 2–4 kpc** (N 7,722; median −0.087):

| variable | trend in median δ |
|---|---|
| J−Ks | +0.006 at 1.1–1.2 → −0.290 at 2.2–4 |
| \|b\| | −0.177 at 0–2° → −0.004 at > 20° |
| G | +0.020 at 9–10 → −0.272 at 14–16 |
| RUWE | none (−0.08 to −0.12) |
| log P at fixed ν_eff, red half | −0.347 → −0.047 |
| log P at fixed ν_eff, blue half | −0.112 → +0.021 |

- **Tier 1, 4–8 kpc** (N 20,751): log P at fixed colour −0.212 → +0.023 (red half) and −0.073 → +0.095 (blue half).
- **Tier 2, 2–4 kpc:** log P at fixed colour −0.429 → +0.001 (red half).
- *Hypothesis, untested:* the J−Ks / |b| / G trends are largely produced by slicing in d_PL where the density changes
  along the line of sight (see §6: the injection reproduces a d_PL-dependent bias of the right size). They are not
  distance errors: in the bulge, the Zhang+24 distances show almost no J−Ks dependence (§2).

### 2. Parallax-free test: the PL-distance peak toward the bulge (`bulge`, `final`)

Peaks are KDE modes (bandwidth 0.35 kpc, 4–13 kpc), |l| < 4°. The "range" columns are max − min over |b| bins
(1–2 / 2–3 / 3–4 / 4–6°) and over quartiles at 3° < |b| < 8°.

| relation | tier | peak by log P quartile (kpc) | range: log P | range: J−Ks | range: \|b\| | mean peak \|b\| 1–6° |
|---|---|---|---|---|---|---|
| Zhang+24 | 1 | 6.66, 7.72, 7.94, 8.40 | 1.74 | 0.36 | 0.30 | 7.76 |
| DR4 parallax slope and zero point | 1 | 7.06, 7.66, 7.48, 7.30 | 0.60 | 1.16 | 0.38 | 7.34 |
| **final** (DR4 slope, LMC zero point) | 1 | 7.42, 8.02, 7.78, 7.54 | 0.60 | 1.30 | 0.42 | 7.64 |
| Zhang+24 | 2 | 6.82, 7.82, 8.10, 9.26 | 2.44 | 0.26 | 0.38 | 7.84 |
| DR4 parallax slope and zero point | 2 | 7.54, 7.96, 7.70, 7.76 | 0.42 | 1.36 | 0.64 | 7.46 |
| **final** | 2 | 8.10, 8.40, 8.04, 7.92 | 0.48 | 1.56 | 0.84 | 7.82 |

- **Expected peak for an unbiased scale.** N-body (`mock/nbody_stars_mwframe.hdf5`, bar 27°, R0 8.122):
  - no error: 8.14 kpc;
  - with the Tier 1 / Tier 2 corrected error models: 8.02 / 7.97 at |b| 1–6°, 8.00 / 7.94 at 3–8°.
  - Read against this, the final relation is 4.7% (Tier 1) and 1.9% (Tier 2) short, Zhang+24 3.2% / 1.6% short, and the
    parallax-only zero point 8.5% / 6.4% short.
- **Neither slope removes every trend.** The flat slope removes the period trend and adds a J−Ks / ν_eff trend
  (Tier 1 ν_eff range 1.68; Tier 2 2.32). OPEN: *hypothesis, untested:* a colour (temperature / metallicity) term in the
  MW relation. The reddening-free attempts at one failed (§3).

### 3. Variants tried and rejected

| variant | held-out parallaxes (Tier 1; f20 / f50) | why rejected |
|---|---|---|
| PL + J−Ks colour + parallax offset (`plc`) | — | bulge peaks 10.64 → 7.04 kpc from \|b\| 1–2 to 8–12; reddening enters the colour term |
| PL + RP-spectrum index `median_delta_wl_rp` (`plc_dwl`) | — | Tier 2 bulge peaks 8.4–9.6 kpc; ν_eff trend unchanged |
| PL + index + J−Ks (`plc2`) | — | bulge peaks 10.60 → 6.86 with \|b\| |
| PL + index, shared offset (`dwl_shared`) | 0.253 / 0.058, then 0.295 / 0.063 | depends on the random subset (slope −1.771 vs −1.506) |
| PL + index + estimated reddening E(J−Ks) (`dwl_ered`) | **0.243 / 0.039** | best on parallaxes, but bulge peak 9.32 kpc, 10.40 → 8.44 with \|b\|: fits something in the parallax sample, not the distances |
| secondary DR4 periods as mis-pick flags (`periods`) | — | no group stands out: median δ −0.05 to +0.15, f20 0.31–0.51, single-period stars −0.025 / 0.43 |
| DR4 slope with free zero point and free offset (first `final` run) | 0.270 / 0.062 | Tier 1 not stable: subsets give M(1.75) −7.114 / −7.332, slope −1.750 / −2.060, offset −2.1 / +11.1 µas (zero point degenerate with the offset) |

### 4. Adopted relation (`final`)

- **Form:** zero points fixed at Zhang+24's LMC-calibrated values at the pivots. The LMC Tier 2 sequence itself gives
  M(2.7) = −7.258 against −7.251. Slope and parallax offset are fitted to DR4 parallaxes on the tuning half, in two
  disjoint 20k subsets.
- **Tier 1:** M_WJKs = −7.252 − 1.920 (log P − 1.75); offset +6.7 µas.
  - The subsets agree on the offset (7.4 / 5.9 µas) but not on the slope (−1.692 / −2.149).
  - Effect on distances: ≤ 0.457 × 0.15 × 0.46 = 3.2% at the window edges, about 1.7% rms. This is negligible against a 14%
    error.
- **Tier 2:** M_WJKs = −7.251 − 1.762 (log P − 2.7); offset +23.9 µas (subsets −1.784 / −1.739, 23.1 / 24.6 µas).
  - The mixture needs f = 0.6 here, so the Tier 2 parallaxes are not well described with the LMC zero point. The fits with
    a shared or free offset give −2.09 to −2.12. Distance effect ≤ 3%.
- **Held-out parallaxes** (the same 16,107 / 18,275 stars for every relation):

| relation | Tier 1 rsd | Tier 1 f20 | Tier 1 f50 | Tier 2 rsd | Tier 2 f20 | Tier 2 f50 |
|---|---|---|---|---|---|---|
| Zhang+24 | 0.152 | 0.292 | 0.078 | 0.204 | 0.373 | 0.077 |
| DR4 parallax slope and zero point | 0.147 | 0.288 | 0.067 | 0.184 | 0.323 | 0.054 |
| **final** | 0.148 | **0.265** | **0.061** | 0.186 | 0.353 | 0.051 |

### 5. The decisive parallax-free test: the width of the bulge (`final` → `bulge_widths`)

Toward the bulge the true depth is the same whatever relation is used, so the relation with smaller errors gives a
narrower PL-distance distribution. Half-width of the 16–84% range of ln d, 4–13 kpc, |l| < 4°, 200 bootstraps:

| relation | Tier 1, \|b\| 1–3° | Tier 1, 3–6° | Tier 1, 1–6° | Tier 2, 1–3° | Tier 2, 3–6° | Tier 2, 1–6° |
|---|---|---|---|---|---|---|
| Zhang+24 (LMC slope) | 21.8% | 22.4% | 22.3% | 23.3% | 23.6% | 23.6% |
| DR4 slope (any of the three zero points) | 19.3–19.4% | 20.6–20.7% | 20.1–20.2% | 20.8–20.9% | 21.8–21.9% | 21.4–21.5% |

- Bootstrap errors are 0.1–0.3%.
- **The DR4 slope narrows the bulge in every bin, at about 10σ.** This is equivalent to removing about 9–10% of error in
  quadrature at bulge distances. It is the evidence for adopting the flat slope.

### 6. Distance-error model for the pipeline

- **Measured.** Mixture in δ = ln(d_PL/d_true); parallax errors × 1.1; held-out half; RUWE < 1.4; predicted poe > 5 from
  the final distance. Format below: core bias, core, f (outlier mean, width), 68% half-width, > 20% off, > 50% off.

| d_PL (kpc) | Tier 1 | Tier 2 |
|---|---|---|
| 1–2.5 | −6.8%, 8.1%, 0.41 (×0.73, 0.29); 20.2%; 36%; 16% | −7.3%, 17.8%, 0.18 (×0.50, 0.49); 24.3%; 46%; 16% |
| 2.5–4 | −6.1%, 9.1%, 0.24 (×0.79, 0.33); 12.5%; 24%; 8% | −3.2%, 16.1%, 0.08 (×0.61, 0.35); 17.8%; 33%; 6% |
| 4–6 | −3.1%, 11.4%, 0.13 (×0.81, 0.46); 13.1%; 21%; 5% | +2.5%, 14.2%, 0.15 (×0.79, 0.28); 16.5%; 29%; 5% |
| 6–9 | +2.7%, 13.0%, 0.04 (×0.91, 0.62); 13.6%; 21%; 2% | +8.6%, 13.6%, 0.12 (×0.89, 0.27); 15.1%; 32%; 3% |
| 9–14 | +11.0%, 16.5%, 0.04 (×2.84, 1.00); 17.1%; 41%; 6% | +16.3%, 14.3%, 0.03 (×0.95, 0.56); 14.6%; 48%; 5% |
| **5–11 (model slice)** | **+2.2%, 13.4%, 0.056 (×0.94, 0.62); 14.2%; 23%; 3%** | **+8.8%, 14.5%, 0.120 (×0.90, 0.29); 15.9%; 34%; 3%** |

- **Is the estimator right? Injection-recovery.**
  - **Set-up.** Held-out stars keep their sky positions. True distances are drawn from the N-body density along each line
    of sight (HEALPix nside 8). δ is drawn from a known model. σ_ϖ is scaled by d_true/d_PL, and ϖ = 1/d_true + N(0, 1.1σ).
    Then the same selection and fits are applied.
  - **The d_PL dependence is mostly the estimator.** A distance-independent error reproduces most of the bias trend:
    injected −5% at 2 kpc to +7% at 10 kpc, measured −7% to +11%.
  - **At 5–11 kpc the fit under-recovers the input.** Tier 1 input (as measured): core 13.4%, f 0.056, 68% half-width
    14.2%, > 50% off 3.1%. Recovered: 13.2%, 0.033, 13.5% and 1.2%.
  - **Correction, Tier 1** (iterated until recovered = data; it converges): core 13.6%, f 0.111 (×0.94, width 0.62). True
    68% half-width 15.3%, > 20% off 26%, > 50% off 5.9%.
  - **Correction, Tier 2:** does NOT converge, and it depends on the random subset.
    - Run 1: f 0.12 → 0.31 → 0.14 → 0.07, ending at core 15.6%, f 0.070.
    - Run 2: f 0.12 → 0.33 → 0.13 → 0.11, ending at core 15.1%, f 0.113 (×0.90, 0.29).
    - Both runs: 68% half-width 16.2%, > 20% off 28%, > 50% off 2.1–2.7%.
    - The injection never reproduces the data's 34% > 20% off: the data's core is offset by +8.8%, the injection's is not.
  - **The corrected Tier 1 model over-predicts the near slices:** 68% half-width 36.1% / 24.2% at 1.9 / 3.3 kpc, against
    20.2% / 12.5% measured. The as-measured model, injected, is closer there (17.0% / 16.7%).
  - **Far slices:** at 6–9 kpc both models come back a little narrower than the data (12.8–13.2% against 13.6%). At
    9–14 kpc both are much narrower (13.0–14.1% against 17.1%); *hypothesis, untested:* parallax systematics at large
    distance.
- **Adopted error model.**
  - **Core: robust.** σ_δ = 0.134–0.136 (σ_DM 0.29–0.30 mag) for Tier 1; 0.145–0.156 (0.31–0.34 mag) for Tier 2.
  - **68% half-width:** 14.2–15.3% for Tier 1; 15.7–16.2% for Tier 2.
  - **Outlier fraction: bracketed.**
    - Tier 1: f = 0.056–0.111 (×0.94, width 0.62 in ln d = 1.35 mag). The lower bracket is as measured; the upper is
      injection-corrected.
    - Tier 2: f = 0.07–0.12 (×0.90, width 0.29), poorly determined.
    - The JSON holds `tierN_as_measured` (lower bracket) and `tierN` (corrected, upper; Tier 2 from run 2).
  - **Single-Gaussian fallback** (matching the 68% half-width): σ_DM ≈ 0.31–0.33 mag for Tier 1 and 0.34–0.35 for Tier 2.
  - **Against the pipeline as it stands.** It uses 0.208 mag (9.6%) for the DR3 OSARG runs and 0.271 (12.5%) in the mock
    tests. The DR4 Tier 1 core alone (0.295 mag) is wider than both, and the outliers come on top.
  - **Proposed, not run:** a mock re-score with the mixture at both brackets, to see whether the outlier fraction matters
    for Ω_b.

### 7. Full 6D (valid DR4 RV + DR4 proper motion + PL distance), final distances

| sample | all | R < 8 | R < 6 | R < 6, \|z\| < 2 | R < 5 |
|---|---|---|---|---|---|
| DR3 paper sample (Zhang+24 final) | 33,704 | 26,630 | 20,161 | 19,365 | 16,735 |
| DR4 Tier 1 (OSARG) | **92,068** | 76,500 | 59,620 | **58,159** | 49,725 |
| DR4 Tier 2 (LSP) | 104,046 | 80,622 | 61,892 | 60,005 | 51,563 |
| DR4 Tier 1 + 2 | **196,114** | 157,122 | 121,512 | **118,164** | 101,288 |

- With the Zhang+24 relation instead: Tier 1 at R < 6, |z| < 2 is 57,894; Tier 1 + 2 is 119,029.
- The RVs are the DR4 `radial_velocity_single` values with `radial_velocity_single_is_valid`. LA-LPV RVs agree with DR3 to
  0.97 km/s (earlier entry). The Mira RV problem does not apply to them as far as tested.

### 8. v_R m = 2 check (R 1–4 kpc, |z| < 1 kpc), final distances

| sample | all | near side | far side |
|---|---|---|---|
| Tier 1 | 24.1 ± 0.9 at −13.3° | 24.7 at −15° | 22.0 at −12° |
| Tier 2 | 23.0 at −12.9° | 18.2 | 30.5 (far excess remains) |
| Tier 1 + 2 | 23.5 ± 0.6 at −13.1° | 21.4 | 26.8 |
| Tier 1, Zhang+24 relation | | 24.9 | 24.7 |

**Revision of the previous entry.**
- The previous entry said "DR4-parallax PL recalibration … NOT adopted (contradicted by the LMC)". That decision is
  **REVISED**: the bulge-width test (§5) shows, without parallaxes, that the flat slope gives smaller errors in the MW
  sample.
- The LMC fact stands: Tier 2 slope −3.97 there. *Hypothesis, untested:* the MW and LMC LA-LPV populations differ, through
  metallicity or sequence mixing.
- The zero point stays the LMC one.

**Open.**
- The cause of the MW/LMC slope difference.
- The J−Ks / ν_eff trend of the bulge peak under the flat slope.
- Tier 2's large parallax offset (+24 µas) and its non-converging correction.
- The outlier fraction, which the mock re-score above would settle.

## 2026-12-02 — Period – (J − Ks) diagram of the LMC Miras (DR4 + 2MASS)

**User:** "can you draw me a period – J-Ks colour plot for Mira in LMC?"

**Inputs.**
- **Script:** `scripts/plot_lmc_mira_period_jks_colour.py`.
- **Figure:** `figures/gaia_dr4_lpv/lmc_mira_period_jks_colour_orich_crich.png`:
  - (a) O- and C-rich Miras on the density of all LMC LPVs with a period;
  - (b) O-rich only, by OGLE-III type, with the running median and a fit.
- **Sample:** the same as the O-rich PLR entry. LMC (r < 8°) DR4 LPVs with ΔG ≥ 0.3, 2MASS J, Ks quality A–C, G_BP, G_RP:
  2,966. The Gaia–2MASS split (Lebzelter+2018) gives **O-rich 1,343, C-rich 1,623**.

**Results.**
- **O-rich: a tight period–colour sequence.**
  - Clipped linear fit over 2.0 < log P < 2.6 (N 1,154, 1,123 kept): **J−Ks = 1.161 + 0.632 (log P − 2.3)**, robust
    scatter **0.084 mag**.
  - Running median per 0.05 dex: 1.017 at 2.025; 1.156 at 2.275; 1.247 at 2.425. It flattens to 1.26–1.36 at
    log P 2.5–2.85.
  - All O-rich: median J−Ks 1.157 (5–95%: 0.90–1.39).
- **C-rich:** median J−Ks 2.225 (5–95%: 1.40–3.63). They fan up to J−Ks ≈ 3.6 at log P 2.5–2.7.
- **OGLE-III check (1″ via 2MASS).**
  - O-rich: 865 OGLE O, 18 C. Types: Mira 425, SRV 450, OSARG 8; not in OGLE-III 460.
  - C-rich: 1,011 OGLE C, 23 O.
- *Suggestion, untested:* the O-rich sequence could give E(J−Ks) for field O-rich Miras from their periods. The LMC is
  metal-poor, so the calibration may not transfer to the bulge.

## 2026-12-03 — Mira 6D phase space with the mira_lc re-measured DR4 RVs, and kinematic maps: the v_R butterfly is back, but the far side is twice the near side

**User:** "We have some Mira RV recalculated now:
mira_lc/data/dr4_rv/vlos/snapshots/dr4_mira_vlos_v0_20261203_1324.csv. Can you use them to derive the 6D phase space of
Mira and draw the kinematic maps?"

**Inputs.**
- **Script:** `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py` (`--vlos` takes later snapshots).
- **Figures:**
  - `figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps.png`: |z| < 1 kpc, 0.5 kpc square pixels with
    ≥ 10 stars: density, median v_R, median v_φ, robust σ_R, σ_φ, median v_z;
  - `figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_vR_butterfly_vs_gaia_rv_and_lalpv.png`: mean v_R for the Miras with V0,
    the same Miras with Gaia's own DR4 RVs, and DR4 LA-LPV Tier 1; m = 2 amplitude per 1 kpc ring.
- **Table:** `data/gaia_dr4_mira_6d_mira_lc_vlos_v0_20261203_1324.csv`.

**Velocities.** The snapshot's V0 is barycentric, in the maser frame, with the global zero point applied.
- 54,892 rows; reliable (flag 0) 48,570. Outside the LMC aperture (428 removed) and not GC members (29): 48,113.
- Snapshot README: the extraction is still running. The uncorrected zero-point systematics are −2 to +1.8 km/s with period
  and about +1 km/s at G_RVS ≥ 11, negligible against σ of 40–120 km/s.

**Distances and proper motions.** As for the DR4 O-rich candidates:
- ZS23 O-rich W_KJK relation, DR4 dominant period (47,042; 1,071 use the snapshot's period because DR4 has no G model),
  2MASS J, Ks quality A–C via the DR4–2MASS cross-match;
- DR4 proper motions (48,096; DR3 for 9). No Gaia–2MASS O/C split: all stars are O-rich by the DR3 catalogue.
- **Check:** for the 42,655 stars in the candidate table, d / d_candidate = 1.0000 (100% within 0.1%).
- **Bug found and fixed before any result was used.** Merging with missing values turned the DR4 source_id into float64,
  which cannot hold 19-digit ids, so only 10,623 stars got their DR4 period and 10,927 their DR4 proper motion. Fix:
  nullable Int64 ids, with an assert.

**Sample.**
- **Full 6D: 45,997 Miras** (d < 30 kpc: 45,863). At |z| < 1 kpc: 37,524, with R < 5: 23,694 and R < 6: 27,260.
- 19,285 also have a valid Gaia DR4 RV. V0 − Gaia (offset-corrected): median −1.81 km/s, robust sd 4.03, and 15.0% differ by
  more than 20 km/s.

**Kinematics** (|z| < 1 kpc, per R bin: median v_φ (robust σ_φ), median v_R (σ_R), median v_z (σ_z)):

| R (kpc) | N | v_φ (σ_φ) | v_R (σ_R) | v_z (σ_z) |
|---|---|---|---|---|
| 0–1 | 4,739 | 43.4 (117.2) | 1.0 (120.7) | −1.8 (103.7) |
| 1–2 | 6,437 | 86.5 (100.7) | −0.7 (113.4) | −3.2 (92.9) |
| 2–3 | 4,538 | 146.2 (85.8) | 4.7 (93.4) | −3.4 (69.4) |
| 3–4 | 3,919 | 179.5 (63.2) | 3.1 (72.9) | −1.0 (49.3) |
| 4–5 | 4,061 | 200.4 (47.4) | −1.5 (62.3) | 0.4 (36.7) |
| 6–7 | 3,153 | 218.2 (36.5) | −0.5 (47.8) | −0.8 (27.8) |
| 8–9 | 1,789 | 222.2 (34.8) | −3.3 (41.8) | −1.0 (22.7) |
| 12–15 | 464 | 225.4 (41.7) | 3.5 (35.4) | 1.1 (23.2) |

**v_R m = 2 at R 1–4 kpc, |z| < 1 kpc:**

| sample | N | all | near (x < 0) | far (x > 0) |
|---|---|---|---|---|
| Miras, mira_lc V0 | 14,894 | **22.5 ± 1.1 at −19.7 ± 1.4°** | 16.1 ± 1.5 at −32° | **34.6 ± 1.8 at −11°** |
| Miras, log P < 2.45 | 6,527 | 19.3 ± 1.9 at −20.3° | 15.7 at −29° | 24.7 at −13° |
| Miras, log P ≥ 2.45 | 8,367 | 25.1 ± 1.4 at −19.4° | 16.6 at −35° | **43.1 at −10°** |
| same stars as the Gaia-RV sample, V0 | 5,880 | 19.0 ± 1.9 at −24.2° | 15.7 at −34° | 27.5 at −12° |
| same stars, **Gaia DR4 RV** | 5,880 | **11.9 ± 2.0 at −42.6°** | 12.6 at −54° | 14.8 at −22° |
| DR4 LA-LPV Tier 1 (reference) | 25,775 | 24.1 ± 1.0 at −13.3° | 24.7 at −15° | 22.0 at −12° |

- **Per 1 kpc ring** (R 0–1 … 5–6):
  - V0 Miras: 16.6, 25.6, 21.1, 19.6, 10.0, 4.9 km/s; nodes −2° to −25°.
  - LA-LPV Tier 1: 18.9, 24.5, 25.9, 21.5, 13.0, 6.8; nodes −4° to −14°.
  - Gaia-RV Miras: 5.1, 12.2, 10.5, 14.0, 9.4, 0.9; nodes −34° to −60°.

**Conclusions.**
- **The re-measured RVs restore the bar's v_R quadrupole.** With the same stars and distances, the amplitude goes from 11.9
  to 19.0 km/s and the node from −43° to −24°. Over all 14,894 V0 Miras it is 22.5 km/s, as for the LA-LPVs (24.1).
  - This confirms that Gaia's own Mira RVs were the problem (2026-12-02 entry): they gave no butterfly.
- **The far side is 2.2× the near side** (34.6 vs 16.1), and 2.6× for log P ≥ 2.45 (43.1 vs 16.6), against 1.6× for
  shorter periods. Tier 1 LA-LPVs are balanced (0.9×).
  - In the N-body test (2026-12-02), far/near ≫ 1 appears only with distances biased high. *Hypothesis, untested:* the ZS23
    W_KJK distances of long-period Miras are overestimated in the bulge, through the steep log P ≥ 2.6 branch,
    circumstellar dust, or extinction. The earlier entry already found the quadrupole tracking the distance scale and the
    long periods.
  - Test proposed: the near/far ratio after scaling the long-period distances, and DR4 parallaxes vs ZS23 distance by period.

**Figure corrected (user: "why is the spatial coverage of the kinematic maps smaller than the density map?").**
- **By design:** the velocity panels use pixels with ≥ 10 stars, the density panel every pixel with ≥ 1. That is 711 of
  1,678 pixels, but they hold 33,864 of the 37,197 stars at |z| < 1 (91%).
- **My display error:** pixels with data were drawn white and looked empty.
  - σ panels: values below the 40 km/s colour floor became white (`common.CMAP_SEQ` has `set_under("white")`). That hit 180
    of 711 σ_R pixels and 324 of 711 σ_φ pixels, i.e. the outer disc, where σ_φ is 27–34 km/s and σ_R 36–44 km/s at
    R 6–10 kpc.
  - Diverging panels: near-zero values are near-white on a white background (285 of 711 v_R pixels have |v_R| < 8 km/s).
- **Fixed:** grey background for pixels with < 10 stars; σ scale 20–160 km/s with no white floor; the ≥ 10-star footprint
  outlined on the density panel. All five velocity panels now show the same 711 pixels. No number changed.

**Pixel threshold and size.**
- **User:** "Include all the pixels with more than 5 stars and maybe make the pixel larger."
- **Tried:** 0.75 kpc pixels with ≥ 5 stars (591 pixels, 98.4% of the stars). **Rejected by the user:** "pixel is too large.
  All the signals are gone."
- **Decision (user):** the face-on maps keep 0.5 kpc pixels, the butterfly maps 0.4 kpc. Both are now centred on the
  Galactic centre. Velocity statistics need **≥ 5 stars** per pixel (was 10): 1,000 pixels, 96.2% of the |z| < 1 stars.
- The pixel size and threshold are now options (`--pix`, `--pix-butterfly`, `--nmin`). No number changed.

**Bar outline added to every map, for illustration** (user: "Draw a bar contour to the kinematic map for demonstration purpose").
- **What it is:** the bar of the pipeline's own Milky Way trial potential (Sormani+22, `mock/sormani22_potential/MW_baryon_full.ini`,
  bar_frac = S = 1). It is the baryonic surface-density isophote (|z| < 2 kpc) that reaches **5.0 kpc** along the major
  axis, the long-bar half-length of Wegg et al. (2015). Σ = 2.0 × 10⁸ M☉/kpc², minor-axis radius 2.12 kpc, axis ratio 0.42;
  rotated to 27°, near end at y > 0 (function `sormani22_bar_outline`).
- **Tried first:** the contour where the surface density is 30% above its azimuthal average (half-length 4.9 kpc, half-width
  1.0 kpc). The relative excess must vanish at the centre, so that contour pinches into two lobes; dropped.
- **Other change:** the ≥ 5-star footprint on the density panel is now drawn dotted, to tell it from the bar outline.

**Decision (user):** "Okay remove the bar contour, just make the dash line stronger would be good."
- The bar outline is removed (the function too).
- The bar major axis (27°, ±5 kpc) is now a bold dashed line (lw 2.4, dashes 6:3) on every map.

## 2026-12-03 — The DR4 Mira-candidate catalogue (ΔG ≥ 0.3) and its overlap with the Mira sample in use

**User:** "Can you give me the catalogue of the Mira candidate in Gaia DR4 LPV, those large amplitude LPV we selected before.
How many are there, and how much they overlap with the Mira sample we using now."

**Inputs.**
- **Script:** `scripts/make_dr4_large_amplitude_mira_candidate_catalogue.py`.
- **Catalogue:** `data/gaia_dr4_large_amplitude_mira_candidates_delta_g_0.3.csv`, 112,625 rows, 41 columns:
  - DR4 and DR3 ids; position; region; dominant period and ΔG; DR4 chemical_type;
  - 2MASS; ΔW and the Gaia–2MASS class (O / C / C_extreme); ZS23 O-rich distance and x, y, z, R;
  - DR4 parallax, proper motion, RUWE; Gaia RV and its valid flag;
  - membership flags: field O-rich table, DR3 Mira catalogue, mira_lc V0 snapshot, reliable V0, our 6D table; mira_lc V0
    and e_V0.
- **Selection:** as before (2026-12-02 entries): DR4 LPVs with a G model and ΔG ≥ 0.3, where ΔG is the dominant-fundamental
  semi-amplitude.

**How many.**
- **All:** 112,625. Field 108,944; LMC 3,073; SMC 531; MC outskirts 77.
- **Field:**
  - 2MASS J, Ks A–C: 101,294.
  - Gaia–2MASS O 69,080 (= the field O-rich table), C 7,483, extreme C 24,731.
  - DR4 chemical_type: O 77,022, C 2,954, unclassified 28,968.
  - DR4 proper motion: 108,943; valid Gaia DR4 RV: 34,897.
- **DR3 counterpart** (via the 2MASS cross-match): 111,909 of 112,625.

**Overlap with the Mira samples in use** (mira_lc's sample is O-rich DR3-catalogue Miras):

| sample | N | in DR4 ΔG ≥ 0.3 |
|---|---|---|
| DR3 Mira catalogue | 55,074 | 53,500 (97.1%) |
| mira_lc V0 snapshot, all processed | 54,892 | 52,661 (95.9%) |
| mira_lc V0 reliable | 48,570 | 46,559 (95.9%) |
| **our 6D Mira table** | **45,997** | **44,124 (95.9%)** |

- **DR3 Miras missing from the DR4 list (1,574):** in DR4 but no G model 1,132; ΔG < 0.2 176; ΔG 0.2–0.3 159; not matched to
  a DR4 LPV 107.
- **Our 6D Miras outside the list (1,873):** ΔG < 0.3 884; no DR4 G model 989.
- **The plane labels:** of the 44,124 6D Miras in the list, 1,448 are Gaia–2MASS "C" but only 19 are DR4 chemical_type C. This
  is the known failure of the split in the plane.

**The other way: how much of the DR4 list the sample uses** (field, 108,944):
- 53,235 are in the DR3 Mira catalogue; 52,142 in mira_lc V0; 46,117 reliable; **44,103 in our 6D table (40.5%)**.
- Field Gaia–2MASS O (69,080): 46,769 in the DR3 catalogue (67.7%); 42,655 in our 6D table (61.7%).
- Field DR4 chemical_type O (77,022): 45,385 in the DR3 catalogue (58.9%); 39,267 in our 6D table (51.0%).

**Not in the DR3 Mira catalogue: 55,709 field candidates.**
- Gaia–2MASS class: extreme C 22,945, C 4,750, O 22,311; no 2MASS A–C 5,703.
- DR4 chemical_type: O 31,637, C 2,940, unclassified 21,132.
- **69% lie at |b| < 3°** (38,665): 3–10°: 14,124; ≥ 10°: 2,920.
- Lower amplitudes: ΔG percentiles 16/50/84 are 0.40 / 0.77 / 1.15, against 0.84 / 1.07 / 1.23 for those in the DR3 catalogue.
- Median log P 2.54, against 2.48.
- 55,006 of them have a DR3 counterpart.
- These O-rich new candidates are the pool a mira_lc RV extension would have to cover. *Not tested:* how many have DR4
  epoch RVS spectra.

## 2026-12-03 — Mira 6D and kinematic maps redrawn with the mira_lc RV release v1

**User:** "Here is an update on the Mira RV catalogue. Redraw the kinematic figures.
mira_lc/data/dr4_rv/release/dr4_mira_vlos_v1_20261203/"

**The release** (its README).
- 57,898 Miras with DR4 epoch RVS spectra; v0 measured for 57,702; reliable (flag 0) 51,797 (89.5%). Extraction about 88%
  complete.
- All-DR4 pipeline: DR4 period-bin templates. Zero point depends on period (−0.9 to +1.5 km/s) and is set by
  centre-of-mass references only.
- e_v0 is 1.9 / 2.6 / 3.1 / 3.4 / 4.3 km/s from G_RVS < 11 to ≥ 14.
- Columns renamed: `v0`, `e_v0`, `chem_dr3`. DR4 astrometry is included.

**Script change.**
- `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py` now defaults to the v1 file. It renames the v1 columns and drops
  v1's own astrometry columns, which collided with the DR4 astrometry the script reads by DR4 id (same values).
- The v0 snapshot still runs with `--vlos`.
- **Ids:** v1's source_id matches the DR3 column of the DR4–2MASS cross-match for 57,879 of 57,898. DR4 id = DR3 id for
  96.5% of cross-match rows.

**v1 against v0.**
- 54,892 stars are in both, 48,253 reliable in both. v1 − v0: median +0.70 km/s, robust sd 0.96 km/s, 2.4% differ by more
  than 5 km/s.
- 3,006 stars are new (2,991 reliable).

**Sample.**
- Reliable 51,797; outside the LMC aperture (431) and not GC (29): 51,337.
- 2MASS J, Ks A–C (distance): 48,859, with DR4 ΔG ≥ 0.3 46,857, ΔG < 0.3 940 and no DR4 G model 1,062.
- **Full 6D: 48,859** (v0: 45,997); |z| < 1 kpc 39,050; R < 5: 23,994; R < 6: 27,698.
- Distances match the candidate table for all 45,256 shared stars.
- V0 − Gaia (offset-corrected), 20,810 stars: median −0.86 km/s, robust sd 4.31, 14.5% beyond 20 km/s.

**Kinematics** (|z| < 1 kpc; essentially as with v0).
- Median v_φ (σ_φ): 44.1 (117.3) at R 0–1, 200.1 (47.4) at 4–5, 221.5 (34.4) at 8–9, 218.9 (35.2) at 12–15 km/s.
- Median v_R within ±5 km/s in every ring.

**v_R m = 2 at R 1–4 kpc, |z| < 1:**

| sample | N | all | near | far |
|---|---|---|---|---|
| Miras, v1 | 15,086 | 22.3 ± 1.0 at −19.6° | 15.8 at −33° | 34.9 at −11° |
| log P < 2.45 | | 19.0 at −19.6° | 14.5 | 25.4 |
| log P ≥ 2.45 | | 25.0 at −19.7° | 16.9 | 43.1 |
| same 5,934 stars, v1 | 5,934 | 18.7 at −24° | | |
| same 5,934 stars, Gaia RV | 5,934 | 11.9 at −44° | | |

- Rings 0–1 … 5–6 kpc: 16.5, 25.5, 21.1, 19.0, 10.5, 5.2 km/s.
- **Conclusion:** the far/near asymmetry (2.2×, 2.6× at long periods) is unchanged, so it does not come from the RV zero
  point. That fits the distance hypothesis of the v0 entry (untested).

**Outputs.**
- Figures overwritten: `figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps.png` and
  `figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_vR_butterfly_vs_gaia_rv_and_lalpv.png`.
- Table: `data/gaia_dr4_mira_6d_mira_lc_vlos_v1.csv`.

## 2026-12-03 — Are the Mira distances ZS23's, and is the near/far v_R asymmetry a distance bias? (Partly: long-period ZS23 distances are too far.) And the m > 0 part of v_φ

**User:** "Are you using the period-luminosity relation used in ZS23? The butterfly pattern looks very asymmetric in the near
and far side, could that be a distance bias issue?" Then: "when draw vphi, can you draw <vphi> − <vphi>_m=0 to isolate m>0
mode?"

**Inputs.**
- **Script:** `scripts/test_dr4_mira_distance_bias_and_near_far_asymmetry.py`, on the v1 6D table (48,696 at d < 30 kpc).
- **Figure:** `figures/gaia_dr4_lpv/dr4_mira_zs23_distance_bias_by_period_parallax_bulge_and_near_far_vR_quadrupole.png`.

**1. The relation is ZS23's.**
- Our distances (M_KJK = −7.53 − 4.05 (log P − 2.3) below 2.6, −8.75 − 6.99 (log P − 2.6) above; W_KJK = Ks − 0.473 (J − Ks)) against
  the DR3 Mira catalogue's ZS23 `luminosity_distance`, 40,207 stars: ln(ours / catalogue) median 0.000, robust sd 0.014.
- With the DR3 period in our relation: median −0.001, sd 0.0007, |median| ≤ 0.0012 in every log P bin. So the formula is
  identical, and the 1.4% scatter is DR4 vs DR3 periods.

**2. DR4 parallaxes.**
- Selection: parallax − `tentative_parallax_bias`, RUWE < 1.4, predicted poe > 5 (11,951 stars). Values are median
  ln(d ϖ); positive means the distance is too far.

| log P | d 2–4 kpc | d 4–6 kpc | d 6–9 kpc | pooled 2–14 kpc: factor exp(−median) |
|---|---|---|---|---|
| 1.9–2.2 | −0.025 | −0.054 | +0.016 | 1.011 |
| 2.2–2.3 | −0.002 | +0.022 | +0.016 | 0.979 |
| 2.3–2.4 | +0.013 | +0.048 | +0.042 | 0.962 |
| 2.4–2.45 | +0.014 | +0.070 | +0.044 | 0.963 |
| 2.45–2.5 | +0.016 | +0.045 | +0.013 | 0.974 |
| 2.5–2.55 | +0.034 | +0.046 | +0.051 | 0.960 |
| 2.55–2.6 | +0.032 | +0.032 | +0.012 | 0.969 |
| 2.6–2.7 | +0.069 | +0.082 | +0.067 | 0.927 |
| 2.7–3.1 | | +0.119 (39 stars) | | 0.845 |

- **A trend with period at fixed distance:** about +0.1 from short to long periods in the 4–6 kpc slice.
- **Caveat:** the overall +0.03 to +0.05 at 4–9 kpc may partly be a residual parallax zero point. The LA-LPV fit wanted
  +6.7 µas, which is about +0.03 at 5 kpc. The difference between periods at the same distance does not depend on it.

**3. Bulge peak (parallax-free).**
- KDE mode at |l| < 4°, 1° < |b| < 6°: log P < 2.2: 7.74; 2.2–2.3: 7.76; 2.3–2.4: 8.78; 2.4–2.45: 8.52; 2.45–2.5: 8.28;
  2.5–2.55: 8.30; 2.55–2.6: 7.92; 2.6–2.7: 8.66 kpc (± 0.1–0.4).
- At 3° < |b| < 8°: 7.86 / 7.94 / 8.06 / 8.38 / 8.16 / 8.26 / 7.76 / 8.82.
- An unbiased scale gives 7.9–8.0 (N-body). So the short periods are about right; the longer ones are 3–10% too far.

**4. Rescaling per log P bin, then v_R m = 2 at R 1–4 kpc** (near / far, km/s):

| distances | all | log P < 2.45 | log P ≥ 2.45 |
|---|---|---|---|
| ZS23 as used | 15.8 / 34.9 (2.21) | 14.5 / 25.4 (1.75) | 16.9 / 43.1 (2.55) |
| × parallax factor | 20.5 / 31.3 (1.53) | 16.9 / 22.8 (1.35) | 23.1 / 38.6 (1.67) |
| × bulge factor (8.0 / peak) | 20.5 / 31.0 (1.51) | **20.5 / 19.1 (0.93)** | 21.2 / 40.7 (1.92) |

**Answer.**
- The asymmetry is partly a distance bias. ZS23 places Miras with log P ≳ 2.3 about 3–4% too far, and those with log P > 2.6
  7–15% too far.
- Correcting the mean bias per period halves the excess of the far/near ratio. For short periods it removes it.
- Long periods remain 1.7–1.9×. *Hypotheses, untested:* period-dependent scatter or tails; or a bias that grows with
  extinction or distance (the far side is more extincted). A per-bin factor corrects only the mean.
- Next test proposed: the N-body with the measured period-dependent bias plus scatter, to see which far/near ratio it gives.

**v_φ, m > 0 part** (user request).
- Map (c) of `figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps.png` now shows the per-pixel median of
  v_φ − ⟨v_φ⟩_{m=0}(R).
- ⟨v_φ⟩_{m=0} is the m = 0 term of an m = 0, 2, 4 Fourier fit to v_φ(φ) in each 0.5 kpc ring, |z| < 1 kpc (the pipeline's v_φ
  basis; odd terms not fitted).
- **m = 0** (km/s): 22.8 at R 0.25, 80.6 at 1.25, 132.5 at 2.25, 170.9 at 3.25, 193.8 at 4.25, 205.8 at 5.25, 217.2 at 7.25,
  224.1 at 8.25.
- **|m = 2|:** 11.4 / 15.5 / 23.4 / 21.1 / 5.0 / 1.5 / 3.0 / 5.5.
- **Map:** slower than the ring average along the bar's major axis, faster across it on both sides (the bar's v_φ
  quadrupole), at R ≲ 4 kpc.

## 2026-12-03 — The Mira PL relation against Sanders (2023): ours is his LMC relation exactly. His MW relation fixes the middle periods but neither fixes the long periods

**User:** "Check whether this relation is consistent with Sanders J. 2023 for his table in the appendix calibrate the
period-luminosity relation in the LMC... We need a good distance model for the dynamical modelling work, right?"

**Source and outputs.**
- **Source:** Sanders (2023, MNRAS 523, 2369; arXiv:2304.01671), LaTeX source.
  - Appendix table "Period–luminosity relations for LMC O-rich Mira", plus the main-text Milky Way table.
  - Form: a + b (log P − 2.3) for log P ≤ 2.6, a + 0.3b + c (log P − 2.6) above.
  - Scatter: σ = e^{ln σ_2.3} + m_σ− (log P − 2.3), then + m_σ+ above 2.6.
- **Script:** `scripts/compare_mira_pl_relations_sanders2023_lmc_vs_mw.py`.
- **Figure:** `figures/gaia_dr4_lpv/mira_pl_relation_sanders2023_lmc_vs_mw_parallax_bulge_and_near_far_test.png`.

**1. Consistency.**
- Our relation is the appendix's **full-LMC O-rich W_{Ks,J−Ks}** row: a = −7.53 ± 0.03, b = −4.05 ± 0.06, c = −6.99 ± 0.34.
- Same Wesenheit coefficient (0.473, Wang & Chen 2019) and LMC modulus (18.477, Pietrzyński+2019).
- The only difference is a rounding: our long-branch constant is −8.75 instead of a + 0.3b = −8.745 (0.005 mag).
- With −8.745 the distances reproduce ours: median ratio 1.0000.
- The same row gives the scatter: ln σ_2.3 = −1.47 (0.230 mag), m_σ− = 0.20, m_σ+ = 0.89.
  σ = 0.170 / 0.230 / 0.290 / 0.379 / 0.468 mag at log P 2.0 / 2.3 / 2.6 / 2.7 / 2.8 (8 / 11 / 13 / 17 / 22% in distance).

**2. Against his Milky Way relation** (main table, W_{Ks,J−Ks}: a −7.40, b −4.52, c −7.06; ln σ_2.3 −1.90, m_σ− 0.01,
m_σ+ 1.42; disc Miras with EDR3 parallaxes, bulge and |b| < 3° excluded).
- **Offset:** M(MW) − M(LMC) = +0.271 / +0.177 / +0.130 / +0.083 / +0.036 / −0.011 / −0.025 mag at log P 2.0 / 2.2 / 2.3 / 2.4 /
  2.5 / 2.6 / 2.8. So the MW relation puts stars 12% / 8% / 6% / 4% / 2% closer, and 1% farther above 2.6.
- **MW scatter:** 0.147–0.153 mag up to log P 2.6, then 0.295 / 0.437 at 2.7 / 2.8.
- **Sample period distribution:** log P percentiles 5/25/50/75/95 are 2.20 / 2.38 / 2.48 / 2.56 / 2.67.

**3. Tests on the v1 6D Miras.**

| log P | DR4 parallax, median ln(dϖ): LMC | MW | bulge peak (kpc): LMC | MW |
|---|---|---|---|---|
| 1.9–2.2 | −0.011 ± 0.009 | −0.105 ± 0.008 | 7.74 ± 0.10 | 6.98 ± 0.10 |
| 2.2–2.3 | +0.021 | −0.047 | 7.76 ± 0.10 | 7.24 ± 0.12 |
| 2.3–2.4 | +0.039 | −0.012 | 8.78 ± 0.39 | 8.34 ± 0.34 |
| 2.4–2.45 | +0.038 | +0.009 | 8.52 ± 0.23 | 8.24 ± 0.23 |
| 2.45–2.5 | +0.027 | +0.006 | 8.28 ± 0.19 | 8.12 ± 0.17 |
| 2.5–2.55 | +0.041 | +0.030 | 8.30 ± 0.10 | 8.20 ± 0.15 |
| 2.55–2.6 | +0.032 | +0.031 | 7.92 ± 0.20 | 7.90 ± 0.20 |
| 2.6–2.7 | +0.073 ± 0.010 | +0.078 ± 0.010 | 8.64 ± 0.44 | 8.74 ± 0.44 |
| 2.7–3.1 | +0.166 ± 0.038 | +0.174 ± 0.039 | — | — |

- Parallax selection: RUWE < 1.4, predicted poe > 5, d 2–14 kpc. Overall median ln(dϖ): LMC +0.032, MW −0.006. Bulge:
  |l| < 4°, 1° < |b| < 6°; an unbiased scale gives 7.9–8.0 kpc.
- **v_R m = 2 far/near ratio** (R 1–4 kpc): LMC 2.19 (short 1.75, long 2.52); MW **1.78** (short **0.97**, long 2.38).

**Conclusions.**
- **Neither published relation is right for this sample over all periods.**
  - Below log P 2.3 the LMC relation agrees with parallaxes and the bulge. The MW relation is 5–10% too close there.
  - At 2.3–2.55 the MW relation does better: parallax −0.01 to +0.03, bulge 8.1–8.3 kpc. The LMC relation is 3–4% too far
    by parallax and 4–10% by the bulge.
  - Above 2.6 both are too far: 7% at 2.6–2.7, about 17% above 2.7. The relations differ by only 0.01–0.03 mag there.
- **Caveat on the overall offsets:** a residual DR4 parallax zero point of about +7 µas (LA-LPV fit) would add about +0.03 at
  5 kpc to every bin. The trends with period and the bulge test do not depend on it.
- **The near/far asymmetry:** with the MW relation the short-period Miras are balanced (0.97). The long periods stay at 2.4×,
  consistent with the long-period distances being too far whichever published relation is used.
  - *Hypothesis, untested:* circumstellar dust in long-period, metal-rich Miras with A_K/E(J−K) > 0.473. The Wesenheit then
    under-corrects, and those stars look fainter and farther.
  - Test: δ against the J−Ks excess at fixed period.
- **Proposed (not run):** a distance model fitted for this sample. Fit a broken-linear W_{Ks,J−Ks} relation (free a, b, c,
  the break slope, a DR4 parallax offset, the period-dependent scatter σ(P) and an outlier fraction, Sanders' model) to the
  DR4 parallaxes, with the Sanders LMC / MW relations as priors. Validate on the bulge peak and near/far symmetry.
  Deliverable: a per-star distance and σ_DM(P) for the pipeline. Estimated 30–60 min of compute.

## 2026-12-03 — Mira kinematic maps with the Sanders (2023) Milky Way PL relation

**User:** "If we use his MW relation, can we see what's the kinematic map looks like?"

**Run.**
- `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py --relation mw`: Sanders (2023) main-table O-rich W_{Ks,J−Ks},
  a −7.40, b −4.52, c −7.06. Same stars and velocities (mira_lc release v1) and same maps.
- The default (`--relation lmc`) is unchanged.
- **Figures:**
  - `figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps_sanders2023_mw_relation.png`;
  - `figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_vR_butterfly_vs_gaia_rv_and_lalpv_sanders2023_mw_relation.png`.
- **Table:** `data/gaia_dr4_mira_6d_mira_lc_vlos_v1_sanders2023_mw_relation.csv`.

**Numbers.**
- **Distances:** median d_MW / d_LMC = 0.979. 6D 48,859; |z| < 1 kpc 39,631 (LMC relation: 39,050).
- **v_R m = 2 at R 1–4 kpc** (near / far, km/s):

| sample | MW relation | LMC relation |
|---|---|---|
| all | **22.8 ± 1.1 at −19°; 18.1 at −27° / 32.2 at −12°; far/near 1.78** | 22.3; 15.8 / 34.9; 2.21 |
| log P < 2.45 | 19.8 at −19°; **19.9 / 19.3 (0.97)** | 14.5 / 25.4 (1.75) |
| log P ≥ 2.45 | 25.2 at −20°; 17.5 / 41.6 (2.38) | 16.9 / 43.1 (2.55) |

- **Rings 0–1 … 5–6 kpc:** 17.9, 25.8, 22.6, 18.9, 10.4, 6.1 km/s; nodes −2, −15, −21, −26, −10, −10°.
- **v_φ m = 0:** 78.1 / 132.7 / 172.3 / 193.8 / 211.6 / 221.1 km/s at R 1.25 / 2.25 / 3.25 / 4.25 / 6.25 / 8.25.
- **|m = 2| of v_φ:** 17.7 / 23.2 / 19.4 / 4.2 / 2.0 / 6.5.

**Reading.**
- The maps look like the LMC-relation maps, with a stronger near-side lobe of the butterfly.
- The short-period Miras become near/far symmetric.
- The asymmetry that remains comes from the long periods (log P ≥ 2.45: far 2.4× near), where the two relations agree
  (§ previous entry).

## 2026-12-03 — Our own O-rich Mira PL relation, calibrated in the LMC with DR4 periods (no parallaxes): it agrees with the Sanders (2023) LMC relation in use

**User:** "Fit relation to parallax is insecure because Gaia parallax has known zero-point issue in DR3, don't know if the
problem persist in DR4, so the parallax should not be trusted. If we calibrate our own relation, we should calibrate it from
the LMC field, and you can then see if our relation is agreed to what we used currently."

**Decision (user):**
- Period–luminosity relations are calibrated in the LMC, not on Gaia parallaxes.
- Parallax-based results are cross-checks only, labelled as depending on the zero point.
- Saved to memory (`feedback-no-parallax-calibration`).
- **Consequences for earlier entries:**
  - The LA-LPV relation adopted 2026-12-02 took its slope from DR4 parallaxes; it needs revisiting. The bulge-width test
    supporting the flat slope was parallax-free.
  - The parallax half of today's Mira long-period-bias test depends on the zero point. The bulge-peak half does not.

**Inputs.**
- **Script:** `scripts/calibrate_mira_pl_relation_lmc_dr4.py`.
- **Figure:** `figures/gaia_dr4_lpv/mira_pl_relation_lmc_calibration_dr4_vs_sanders2023.png`:
  - (a) LMC data with both relations;
  - (b) M_ours − M_Sanders for each variant, with the bootstrap band;
  - (c) the Milky Way near/far v_R test.
- **Sample:** LMC DR4 LPVs within 8°, ΔG ≥ 0.3 (dominant-fundamental semi-amplitude; our Mira definition), 2MASS J and Ks
  A–C, Gaia–2MASS O-rich (Lebzelter+2018 LMC boundary), 1.9 ≤ log P ≤ 3.0: **1,324 stars**.
  - log P percentiles 5/50/95: 2.05 / 2.27 / 2.77.
  - Only 144 stars lie above log P 2.6 (53 / 46 / 35 / 10 per 0.1 dex).
- **Model** (Sanders 2023 appendix form):
  - W_KJK = Ks − 0.473 (J − Ks); DM 18.477.
  - Mean: a + b (log P − 2.3) below 2.6, a + 0.3b + c (log P − 2.6) above.
  - Scatter σ(P) with ln σ_2.3, m_σ−, m_σ+, added in quadrature to the 2MASS errors.
  - Gaussian outlier component (f, s_out). Maximum likelihood, 300 bootstraps.

**Fits** (Sanders 2023 LMC: a −7.53 ± 0.03, b −4.05 ± 0.06, c −6.99 ± 0.34; ln σ −1.47 ± 0.03, m− 0.20 ± 0.04, m+ 0.89 ± 0.27):

| variant | N | a | b | c | ln σ_2.3 | m− | m+ | outlier f |
|---|---|---|---|---|---|---|---|---|
| ΔG ≥ 0.3, r < 8° | 1,324 | −7.549 ± 0.007 | −4.008 ± 0.050 | −5.96 ± 0.63 | −1.522 | 0.172 | 4.79 ± 0.60 | 0.036 |
| + LMC disc geometry | 1,324 | −7.566 ± 0.007 | −4.010 ± 0.047 | −5.92 ± 0.61 | −1.518 | 0.194 | 4.72 | 0.036 |
| ΔG ≥ 0.43 (≈ Sanders' 0.865 peak-to-peak) | 902 | −7.535 ± 0.009 | −3.986 ± 0.064 | **−6.86 ± 0.35** | **−1.473** | 0.210 | **0.91 ± 0.32** | 0.023 |
| r < 3° | 809 | −7.550 ± 0.010 | −4.024 ± 0.064 | −7.06 ± 0.62 | −1.549 | 0.166 | 3.58 | 0.045 |
| r 3–8° | 515 | −7.550 ± 0.012 | −3.987 ± 0.091 | −3.99 ± 1.19 | −1.513 | 0.161 | 6.05 | 0.041 |

- **M_ours − M_Sanders** (ΔG ≥ 0.3): −0.032 ± 0.013 / −0.019 ± 0.007 / −0.011 ± 0.015 / −0.007 ± 0.020 mag at log P 2.0 / 2.3 /
  2.5 / 2.6. Above the break: +0.10 ± 0.06 at 2.7 and +0.20 ± 0.13 at 2.8.
- **With ΔG ≥ 0.43:** within 0.025 mag at every period from 2.0 to 2.9, and the scatter model is the same.
- **The disc geometry** shifts a by −0.017 mag, which Sanders quotes as about 0.015.

**Conclusions.**
- **Our DR4 LMC calibration agrees with the relation in use below log P 2.6**, to ≤ 0.03 mag (≤ 1.5% in distance). With
  Sanders' amplitude cut it reproduces his whole relation, scatter included.
- **Above 2.6 the LMC constrains the relation weakly.** There are only 144 stars, c is uncertain by ± 0.6, and ΔG 0.3–0.43
  stars inflate the scatter (m+ 4.8 vs 0.9). The inner and outer LMC disagree (c −7.06 vs −3.99).
- **Effect on the Milky Way 6D Miras** (v1): d_ours / d_Sanders median 1.005. By log P: 1.012 (1.9–2.2), 1.008 (2.2–2.4),
  1.006 / 1.004 (2.4–2.6), 0.987 (2.6–2.7), 0.943 (> 2.7).
  - v_R m = 2 near / far: 16.2 / 35.4 (2.18) against 15.9 / 34.9 (2.19) with the current relation.
  - Short periods: 14.4 / 26.4 (1.84); long: 17.6 / 43.3 (2.47).
- **The LMC calibration neither changes the distances nor removes the near/far asymmetry.**
  - If the MW long-period Miras are biased, the LMC relation cannot show it; their luminosity at long period may differ
    from the LMC's (population; Sanders 2023 Sect. on MW vs LMC).
  - The remaining parallax-free evidence is the bulge peak (long periods 8.6–8.8 vs 7.9–8.0 kpc, ± 0.4) and the near/far
    asymmetry itself.

## 2026-12-03 — Decision (user): Mira distances from the Sanders (2023) Milky Way relation; the remaining near/far asymmetry is not a height effect

**User:** "The parallax in Sanders 2023 has been calibrated very carefully, and the Milky Way are more metal-rich and the
metallicity dependence of the Mira variables are unknown, so using the MW calibrated relation should be more confident, and
it did gives better kinematic pattern than the LMC relation. The rest of the asymmetric could also be that the far-side of
the bar are more populated at large |z|, so the amplitude goes higher accordingly."

**Decision (user).**
- Mira distances use the **Sanders (2023) Milky Way O-rich W_{Ks,J−Ks} relation**: a −7.40, b −4.52, c −7.06; scatter
  ln σ_2.3 −1.90, m− 0.01, m+ 1.42.
- `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py` now defaults to `--relation mw`.
- The adopted 6D table is `data/gaia_dr4_mira_6d_mira_lc_vlos_v1_sanders2023_mw_relation.csv`.
- **Rationale:** his carefully modelled parallax zero point; the MW is more metal-rich than the LMC; the metallicity
  dependence is unknown; the butterfly is more symmetric (far/near 1.78 vs 2.19).
- **The no-parallax rule** of the previous entry applies to our own fits to raw parallaxes, not to Sanders' calibration.
- Memory: `project-mira-distance-relation`; `feedback-no-parallax-calibration` updated.
- **Known caveats of the MW relation** (2026-12-03 entries): the bulge peak is 5–10% too close for log P < 2.3 (12% of the
  sample); long periods (> 2.6, 16%) are too far with either relation.

**Test of the height hypothesis.**
- **Inputs:** `scripts/test_mira_near_far_asymmetry_vs_height.py`, MW-relation 6D table, R 1–4 kpc, |z| < 1 kpc.
- **Figure:** `figures/gaia_dr4_lpv/mira_vR_quadrupole_near_far_asymmetry_vs_height_sanders2023_mw_relation.png`.
- **The far side does sit higher.**
  - Near side (x < 0): 9,525 stars, |z| 16/50/84% 0.22 / 0.42 / 0.73 kpc, 22.1% at |z| < 0.25, median d 6.5 kpc.
  - Far side (x > 0): 5,883 stars, 0.36 / 0.57 / 0.82 kpc, **4.2%** at |z| < 0.25, median d 9.7 kpc.
  - KS D = 0.245, p ≈ 1e−192.
- **But the far side is larger at every height.** v_R m = 2 amplitude (km/s):

| \|z\| (kpc) | all | near | far | far/near |
|---|---|---|---|---|
| 0–0.25 | 17.0 ± 3.0 | 15.6 ± 3.7 | 38.2 ± 9.9 (248 stars) | 2.4 |
| 0.25–0.5 | 25.8 ± 1.7 | 21.3 ± 2.1 | 35.6 ± 3.4 | 1.7 |
| 0.5–0.75 | 23.5 ± 2.1 | 16.4 ± 2.5 | 31.8 ± 2.9 | 1.9 |
| 0.75–1.0 | 19.3 ± 2.2 | 14.2 ± 3.3 | 27.4 ± 3.3 | 1.9 |

- **The amplitude falls with |z| above 0.5 kpc on both sides**, so higher stars do not carry a larger quadrupole.
- **Matching the heights:**
  - far side reweighted to the near side's |z| distribution: far 31.0 ± 3.2, **far/near 1.72**;
  - near side reweighted to the far side's: 1.83;
  - same |z| range on both sides: 1.77 (0.25–1.0), 1.91 (0.4–1.0), 1.67 (0–0.4);
  - as observed: 1.78.
- **Conclusion:** the height difference is real but does not explain the asymmetry. Matching heights changes far/near by
  ≤ 0.1, and the far side is 1.7–2.4× the near side within every |z| bin.
- **Other differences between the sides:**
  - The nodes differ: far −11° to −13°, near −22° to −36°.
  - The far side is 3 kpc farther from the Sun, so the same fractional distance error is a 1.5× larger error in kpc there.
  - *Hypotheses, untested:* period- or distance-dependent distance bias; the selection of the far side (brighter, longer
    periods). Test: the N-body with the same far/near selection and a measured error model.

## 2026-12-03 — Mira v_R butterfly by period bin: the near/far asymmetry comes from log P ≥ 2.4, where only the far side grows

**User:** "Can you make the plot in different period bins, and see if this asymmetry is induced by some period bins in
particular?"

**Inputs.**
- **Script:** `scripts/plot_mira_vR_butterfly_by_period_bin.py`, on the adopted 6D table (mira_lc v1, Sanders 2023 MW
  relation), |z| < 1 kpc.
- **Figure:** `figures/gaia_dr4_lpv/mira_vR_butterfly_by_period_bin_near_far_sanders2023_mw_relation.png`: mean v_R maps per
  log P bin (0.5 kpc pixels, ≥ 5 stars) and the near/far m = 2 amplitudes per bin.

**v_R m = 2 at R 1–4 kpc** (km/s at node; far/near with bootstrap error; median heliocentric d and |z|, near / far):

| log P | N (\|z\| < 1) | near | far | far/near | d near / far (kpc) | \|z\| near / far |
|---|---|---|---|---|---|---|
| < 2.3 | 4,429 | 20.6 ± 4.5 at −20° | 14.8 ± 6.3 at −20° | **0.72 ± 0.37** | 6.51 / 9.48 | 0.47 / 0.61 |
| 2.3–2.4 | 5,574 | 18.3 ± 3.4 at −25° | 16.9 ± 4.2 at −18° | **0.92 ± 0.32** | 6.56 / 9.69 | 0.47 / 0.57 |
| 2.4–2.5 | 10,539 | 21.0 ± 2.8 at −21° | 33.7 ± 3.0 at −11° | 1.61 ± 0.27 | 6.67 / 9.76 | 0.44 / 0.56 |
| 2.5–2.6 | 12,030 | 15.7 ± 2.4 at −30° | 38.2 ± 3.2 at −12° | **2.43 ± 0.48** | 6.55 / 9.74 | 0.41 / 0.56 |
| ≥ 2.6 | 6,964 | 21.1 ± 2.9 at −46° | 49.6 ± 4.9 at −9° | **2.35 ± 0.41** | 6.30 / 9.77 | 0.31 / 0.57 |
| all | 39,536 | 18.1 ± 1.4 at −27° | 32.2 ± 1.8 at −12° | 1.78 ± 0.18 | 6.54 / 9.72 | 0.42 / 0.57 |

- **Leave one bin out** (far/near of all other periods): without < 2.3: 1.90; without 2.3–2.4: 1.97; without 2.4–2.5: 1.84;
  without 2.5–2.6: **1.57**; without ≥ 2.6: **1.60**.

**Conclusions.**
- **The asymmetry is induced by the longer periods.** Below log P 2.4 the two sides agree within errors (0.72 ± 0.37,
  0.92 ± 0.32). From 2.4 up the far side grows with period, 34 → 38 → 50 km/s, while the near side stays at 16–21 km/s.
- **It is not a sampling difference between the sides.** The near/far distance and |z| medians are about the same in every
  bin (d 6.3–6.7 vs 9.5–9.8 kpc; |z| 0.3–0.5 vs 0.56–0.61), yet the asymmetry changes from about 0.7–0.9 to about 2.4.
- **The nodes split too.** At long periods the far-side node is −9° to −12° and the near-side node −30° to −46°. At short
  periods both are −18° to −25°.
- **What would cause it** (*hypotheses, untested*):
  - A distance bias for the long-period Miras (too far). The bulge peak (parallax-free) puts log P 2.6–2.7 at 8.7 kpc, against
    7.9–8.0. In the N-body, a high distance bias raises the far side much more than the near side (2026-12-02 test). A real
    kinematic difference between periods would change both sides alike.
  - Circumstellar dust in long-period Miras. If their dust follows a different extinction law, the Wesenheit under-corrects
    and the stars look farther.
- **Test proposed:** the N-body with a period-dependent bias put only on the long-period stars, and the bias that makes the
  far side match the near side.

## 2026-12-03 — Miras with log P ≤ 2.6 only: counts and kinematic maps

**User:** "If we discard logP > 2.6, how many star will be left (at all |z|, or |z| < 3) and how its kinematics maps looks like?"

**Run.**
- `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py --logp-max 2.6 [--zmax 3]`, with two new options:
  - `--logp-max`: keep log P ≤ X;
  - `--zmax`: the maps' |z| cut. The m = 2 fits stay at |z| < 1.
- Adopted Sanders (2023) MW relation, mira_lc release v1.
- **Figures:**
  - `figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps_sanders2023_mw_relation_logp_le_2.6.png` (|z| < 1)
    and `..._logp_le_2.6_zmax3.png` (|z| < 3);
  - `figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_vR_butterfly_vs_gaia_rv_and_lalpv_sanders2023_mw_relation_logp_le_2.6.png`
    and `..._zmax3.png`.

**Counts** (6D, d < 30 kpc):

| sample | all \|z\| | \|z\| < 3 | \|z\| < 2 | \|z\| < 1 | R < 6, \|z\| < 3 | R < 6, \|z\| < 1 | R 1–4, \|z\| < 1 |
|---|---|---|---|---|---|---|---|
| all periods | 48,704 | 48,245 | 47,139 | 39,631 | 33,492 | 28,280 | 15,408 |
| **log P ≤ 2.6** | **40,948** | **40,515** | 39,480 | 32,667 | 28,499 | 23,712 | 13,114 |

- The cut keeps 84% of the stars, and 85% at R < 6, |z| < 3.

**Kinematics, log P ≤ 2.6.**
- **v_R m = 2 at R 1–4, |z| < 1:** 22.6 ± 1.2 km/s at −18°. Near 18.5 at −24°, far 29.7 at −13°: **far/near 1.61**
  (all periods: 1.78).
  - log P < 2.45: 19.9 / 19.3 (0.97).
  - **2.45 ≤ log P ≤ 2.6: 17.2 / 39.2 (2.28).** The asymmetry left is in this bin (cf. the period-bin entry: 2.5–2.6 gives 2.43).
- **Rings** 0–1 … 5–6 kpc: 16.9, 25.5, 23.0, 18.0, 11.7, 6.9 km/s; nodes −4, −14, −19, −27, −10, −7°.
- **Gaia's own RVs for the same stars:** 12.7 ± 2.0 at −35°.
- **Maps:** the butterfly, the v_φ m > 0 pattern and the high σ_R / σ_φ along the bar are all as in the full sample.
  The |z| < 3 maps show the same patterns, slightly diluted.

## 2026-12-03 — FINAL Mira 6D catalogue from the mira_lc final RV release (v2), and the kinematic figures redrawn with it

**User:** "Now update the final version using our final catalogue: dr4_mira_vlos_v2.csv in the same folder. Remember to remove
those with a bad RV flag. And add galactic cartesian and cylindrical coordinate and velocity to the file for convenience."

**The release:** `mira_lc/data/dr4_rv/release/dr4_mira_vlos_v2_final_20261203/dr4_mira_vlos_v2.csv`.
- Final production run of 20:18–20:31: 59,669 Miras, v0 for 59,428, **52,665 reliable (flag 0)**. Columns as v1.
- Complete for G_RVS < 14. At 14–14.5, 80% (1,012 stars not yet extracted).
- **Removed for a bad flag:** 7,004 stars (flag 2: 6,106; 6: 622; 3: 163; 7: 50; 4: 35; 1: 26; 5: 2).

**The final catalogue.**
- **Script:** `scripts/make_final_mira_6d_catalogue.py`.
- **Files:** `data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv` and its column description
  `..._README.md`.
- **Rows:** all 52,665 reliable stars; 77 columns (the release's 45 plus 32 added).
- **Added: distance.**
  - DR4 id and 2MASS; the DR4 dominant period (51,475; otherwise the release's).
  - W_KJK and the adopted Sanders (2023) MW relation: dm, **dm_err** (relation scatter σ(P) ⊕ 2MASS errors), d_kpc,
    **d_err_kpc** (median d_err/d 7.2%).
- **Added: kinematics.**
  - μ_l cos b, μ_b.
  - **Galactocentric Cartesian** x, y, z, v_x, v_y, v_z.
  - **Cylindrical** R, φ (rad and deg), v_R, v_φ (positive along rotation), with z and v_z.
- **Added: flags.**
  - `has_6d` (49,994).
  - `in_galactic_6d_sample` (**49,371**): has 6D, not in the LMC aperture (431), not a GC member (29), d < 30 kpc
    (171 beyond).
- **Checks.**
  - The release's DR4 proper motions equal `gaiadr4_lpv_astrometry.fits` (max difference 6 × 10⁻¹⁷ mas/yr).
  - The catalogue's d, x, y, z, v_R, v_φ, v_z equal the maps' table for all 49,371 stars (max difference 7 × 10⁻¹³).
  - Only flag 0 remains.
- **Galactic sample counts:** |z| < 3 48,792; |z| < 1 39,916; R < 6 & |z| < 3 33,652; log P ≤ 2.6 41,563 (|z| < 3: 41,013;
  R < 6 & |z| < 3: 28,643).

**Kinematic figures redrawn with v2.**
- The map script now defaults to v2 and the MW relation. A first loop over options failed silently: zsh did not split the
  unquoted `$args`, and argparse rejected the combined string. Rerun with the options written out (memory:
  zsh-word-splitting).
- **All periods:** v_R m = 2 at R 1–4, |z| < 1: 22.6 ± 1.1 at −19°; near 17.9 at −27°, far 32.1 at −12° (1.79).
  - log P < 2.45: 19.7 / 19.3; log P ≥ 2.45: 17.3 / 41.4.
  - Gaia's own RVs for the same 6,150 stars: 12.3 at −41°.
  - Rings 0–1 … 5–6 kpc: 17.8, 25.6, 22.4, 18.9, 10.5, 6.1 km/s.
- **log P ≤ 2.6:** 22.5 ± 1.2 at −18°; near 18.5, far 29.5 (1.59).
- **Figures (overwritten with v2):**
  - `figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps_sanders2023_mw_relation.png`;
  - `..._logp_le_2.6.png`, `..._logp_le_2.6_zmax3.png`;
  - the `dr4_mira_mira_lc_vlos_vR_butterfly_vs_gaia_rv_and_lalpv_sanders2023_mw_relation*.png` counterparts.
- **Table for the maps:** `data/gaia_dr4_mira_6d_mira_lc_vlos_v2_sanders2023_mw_relation.csv`.

## 2026-12-03 — Would a few-km/s RV zero-point shift remove the near/far asymmetry? No

**User:** "Say, if we shift RV of Mira up or down ~3 km/s, will this asymmetry goes away?"

**Inputs.**
- **Script:** `scripts/test_mira_rv_zero_point_shift_near_far.py`, final catalogue, Galactic 6D sample (49,371).
- **Method:** v_los = v0 + Δv for Δv = −5 … +5 km/s; velocities recomputed with the positions unchanged; v_R m = 2 at
  R 1–4 kpc, |z| < 1 kpc.
- **Figure:** `figures/gaia_dr4_lpv/mira_vR_quadrupole_near_far_vs_rv_zero_point_shift.png`.

**Near / far amplitude (km/s) and far/near:**

| Δv (km/s) | all periods | log P < 2.45 | log P ≥ 2.45 |
|---|---|---|---|
| −5 | 20.2 / 31.5 (1.56) | 21.7 / 18.6 (0.86) | 19.9 / 40.9 (2.06) |
| −3 | 19.3 / 31.8 (1.65) | 20.9 / 18.9 (0.90) | 18.8 / 41.1 (2.19) |
| 0 | 17.9 / 32.1 (1.80) | 19.7 / 19.3 (0.98) | 17.3 / 41.4 (2.40) |
| +3 | 16.5 / 32.5 (1.96) | 18.7 / 19.8 (1.06) | 15.7 / 41.8 (2.66) |
| +5 | 15.7 / 32.7 (2.09) | 18.0 / 20.1 (1.12) | 14.7 / 42.0 (2.85) |

- **Both sides together:** 23.5 → 22.6 → 21.9 km/s for Δv −5 → 0 → +5; node −21° → −18°.

**Conclusion: a global shift cannot remove the asymmetry.**
- ±3 km/s changes the near side by ∓1.4 km/s and the far side by ±0.4 km/s, so far/near moves by about ±0.15 (all) and ±0.25
  (long periods).
- A global offset adds a nearly uniform velocity along x toward the bulge. That is an m = 1 term, which leaks only weakly into
  a one-sided m = 2 fit.
- Even −5 km/s, beyond any plausible zero-point error, leaves long periods at 2.06. The release's zero point is tied to masers
  within ±0.2 km/s per period bin.
- Short periods stay symmetric for any shift in this range (0.86–1.12).

## 2026-12-03 — Decision (user): Mira distance errors from the LMC PL scatter, not the MW relation's

**User:** "Although we are using the MW PLR, we don't use the scatter in that relation as that likely is unreliable that
absorbed Ks-band amplitude scattering into the parallax error. So use the scattering of the PLR of the LMC instead."

**Decision (user).**
- **Mean relation:** still the Sanders (2023) MW O-rich W_KJK.
- **Distance-modulus error:** the Sanders (2023) **LMC** scatter, σ(P) = e^−1.47 + 0.20 (log P − 2.3) below log P 2.6, +0.89 per dex
  above. That is 0.17 / 0.23 / 0.29 / 0.38 / 0.47 mag at log P 2.0 / 2.3 / 2.6 / 2.7 / 2.8, combined in quadrature with the 2MASS errors.
- **Not used:** the MW relation's own scatter (ln σ_2.3 −1.90, i.e. 0.15 mag).
- Our DR4 LMC fit reproduces the LMC values with Sanders' amplitude cut (ΔG ≥ 0.43: −1.473, 0.21, 0.91). With ΔG ≥ 0.3 the
  long-period slope is inflated by contaminants (m+ 4.8), so the published values are used.
- Memory `project-mira-distance-relation` updated.

**Catalogue rebuilt** (`scripts/make_final_mira_6d_catalogue.py`).
- `data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv` and its README.
- Only `dm_err` and `d_err_kpc` change; distances, 6D and counts are identical.
- **Galactic sample (49,371):** d_err/d percentiles 16/50/84 are 0.109 / 0.123 / 0.135 (was a 0.072 median); dm_err
  0.238 / 0.268 / 0.292 mag.

| log P | N | median d_err/d | median dm_err (mag) |
|---|---|---|---|
| < 2.3 | 6,166 | 10.0% | 0.217 |
| 2.3–2.45 | 14,303 | 11.6% | 0.251 |
| 2.45–2.6 | 20,995 | 12.7% | 0.277 |
| 2.6–2.7 | 6,585 | 14.8% | 0.322 |
| ≥ 2.7 | 1,223 | 18.8% | 0.408 |

- **For the pipeline:** the current single Gaussian σ_DM of 0.208 / 0.271 mag compares with a median of 0.268 mag here, which
  rises with period.


## 2026-12-03 (evening) — Gaia DR4 Mira orbit libraries: input file, rotation-direction check, full run launched (RUNNING)

**User:** build orbit libraries for `data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv` with the same
pipeline and Sobol grid, save them locally, estimate the storage. "Be careful not to confuse the Galactic and bar
rotation direction; check before the full run."

**Input file** (`make_dr4_mira_data.py`, mirroring `make_osarg_data.py`) → `mock/gaia_dr4_mira_observed_R8.hdf5`.
- **Cuts:** `in_galactic_6d_sample` (49,371) → dm_err < 0.4 and finite dm, v0 (48,574) → observed R < 8 kpc:
  **40,620 stars** (R < 6: 33,353).
- **σ_DM:** the median dm_err = 0.2675 mag (12.3% in distance; 16–84% 0.237–0.291), the single library-smearing value,
  as for OSARG. Per-star DM_err, vlos_err and period are stored too.
- **Catalogue version:** md5 d94d09a5…, modified 2026-12-03 21:02:32 (both in the file's attributes). It was rewritten
  during this work by the other session (commit dca5266: errors from the Sanders (2023) LMC PL scatter; "distances and
  6D unchanged"). A first look at the earlier version gave a median dm_err of 0.155. The orbits use only the 6D, so
  only σ_DM, i.e. the re-scoring, depends on this.
- **Frame:**
  - distances from dm match d_kpc to 2e-15;
  - pm_l*, pm_b match astropy to 4e-15 mas/yr;
  - x..vz recomputed with `observe.to_galactocentric` match the catalogue's to 1e-12 km/s, and astropy's Galactocentric
    to 6e-4 km/s;
  - R0 8.122, z☉ 20.8 pc, v☉ (12.9, 245.6, 7.78): the frame of every mock.

**Rotation directions** (`check_dr4_mira_rotation_directions.py` → `results/dr4_mira_rotation_direction_check.csv`).
- **Data:**
  - the disc at 4 < R < 8, |z| < 1 has L_z < 0 for 99.7% (clockwise, the pipeline's sense); median v_φ 162 / 204 /
    218 km/s at 2–4 / 4–6 / 6–8 kpc;
  - inner-Galaxy Miras (R < 3, 4 < |l| < 10, 2 < |b| < 6) have median distance 7.80 kpc at l > 0 against 8.55 kpc at
    l < 0, so the bar's near end is at l > 0, as the pipeline assumes;
  - the data's ⟨v_R⟩ m = 2 at 1–4 kpc is 23.5 km/s at +52.7°.
- **Pilot integration** of all 40,620 stars in Sormani+22 at |Ω_b| 35, φ_b 27°, S 1, bar_frac 1, scored as the pipeline
  (sfratio, K = 10, scheme B, default grid):

| configuration | χ² (N 663) | Δχ² vs A | library ⟨v_R⟩ m = 2 |
|---|---|---|---|
| A: pipeline (stars turned +27°, frame rotating clockwise, Ω = −35) | 1177 (χ²/N 1.78) | 0 | 18.2 km/s at +58.3° |
| B: bar rotating the wrong way (Ω = +35) | 5840 | +4663 | 5.7 at +89.5° |
| C: bar at the mirrored angle (−27°) | 3226 | +2049 | 14.0 at +83.1° |
| D: no bar (bar_frac 1e-4) | 2181 | +1004 | 9.9 at +70.9° |

- **The pipeline's conventions are right:** the wrong bar rotation or angle fits worse than no bar, and the
  library's quadrupole lies within 6° of the data's.
- Cost: 13 s of integration (8 threads) and 3 s of scoring per point.

**Full run** (`run_dr4_mira_sormani22_widebar.sh`; `run_osarg_sormani22_local.sh` now takes MOCK from the environment,
default unchanged).
- **Run** `gaia_dr4_mira_sormani22_widebar`: Sormani+22 family, the wide-box design of the OSARG run (1,374 points,
  `results/osarg_zhang2024_sormani22_widebar/design.csv`).
- **Steps:** search at 50 Myr → sfratio re-score K = 10 (default grid) → emulator → geo20 |z| < 2 re-score → emulator.
- **Setup:** 2 workers × 5 threads, caffeinated. The laptop is shared with the Gaia DR4 extraction jobs.
- **Outputs:** `~/mira_dr4_runs/gaia_dr4_mira_sormani22_widebar/` (laptop disk, not Dropbox).
- **Storage estimate:**
  - `traj_NNN.npy` = 40,620 stars × 21 snapshots × 6 × 4 bytes = 20.5 MB per point;
  - `fourier_NNN.npz` ≈ 0.9 MB, scaled from OSARG's 0.58 MB at 26,630 stars;
  - sfratio files ≈ 0.13 MB per grid.
  - Total ≈ 21.6 MB per point × 1,374 ≈ **30 GB**, plus ≈ 0.9 GB for a later T1 jitter set (41 runs). The laptop has
    405 GB free.
- **Time estimate:** ≈ 4–5 h search, < 1 h re-scores and emulators.
- **Not yet done:** T1 per grid and the posteriors at T1, after the libraries.


## 2026-12-03 (night) — Decision (user): DR4 Miras on the OSARG 384-point grid first; the wide-box run stopped

**User:** run a smaller grid first for a preliminary result, then decide whether the grid needs changing; which grid
did the simulation tests use?
- **The simulation tests used the focused 257-point design** (`results/test1_nbody_qmc_focused/design.csv`): Ω 18.2–37.7
  rescaled per galaxy by Ω_true/26.02, φ_b 14.2–43.8°, S 0.60–1.64, bar_frac 0.45–2.0. Its Ω axis needs a known truth,
  so for the Milky Way it would need a chosen centre (at 35: 24.4–50.7) and new integrations.
- **The wide-box design's idx 0–383 are exactly the OSARG 384-point design** (`results/osarg_zhang2024_mw_hunter24/design.csv`;
  checked identical): Ω 15–45, φ_b 20–30°, S 0.5–1.5, bar_frac 0.5–1.5.
- **Decision (user, 2026-12-03):** stick to this 384-point grid for a preliminary result, then decide on the grid.

**Done:**
- The wide-box job was stopped after 20 + 2 points.
- The 20 completed points (orbits and Fourier files, idx < 384) were moved to the new run; the 2 unfinished locks were
  removed. No partial orbit files existed.
- The moved files were checked: all orbit arrays are (40,620, 21, 6) and finite.
- **New run** `gaia_dr4_mira_sormani22` (`run_dr4_mira_sormani22.sh`; case `dr4_mira_s22` in `scan_omega_at_fixed_bar.py`):
  - the OSARG chain (search 2 × 5 threads, default-grid sfratio re-score, emulator);
  - then the geo20 re-score and emulator, T1 per grid, posteriors at T1, corner plots
    (`figures/corner_plots_by_grid/gaia_dr4_mira_sormani22/`).
- **Expected:** search ≈ 364 points × 27 s / 2 workers ≈ 1.4 h; everything ≈ 2.5 h.
- **Storage:** ≈ 21.3 MB per point → ≈ 8.2 GB.
- The 990 wide-box-only points are not run; they can be added later by moving these 384 back into a wide-box run.

## 2026-12-03 — Mira near/far asymmetry: in which fields, how R0 changes it, and how much plain distance smearing can make (N-body)

**User:**
1. "Interestingly the vR asymmetry is only in the vR field visually. The kinematic patterns looks good in the other kinematic
   field."
2. "What if we use a different R0 (solar radius) when computing the kinematic from astrometry?"
3. "Some asymmetry can be expected because of the distance error smears the physical distance more in the far side,
   especially the end of the far side bar."

All three use the final catalogue (release v2, Sanders 2023 MW relation, Galactic sample), R 1–4 kpc, |z| < 1 kpc.

**1. Other fields** (`scripts/test_mira_near_far_symmetry_other_fields.py`;
`figures/gaia_dr4_lpv/mira_near_far_symmetry_vR_vphi_dispersions_by_period.png`).
- m = 2 amplitudes, near / far (km/s):

| field | all periods | log P < 2.45 | log P ≥ 2.45 |
|---|---|---|---|
| v_R | 17.9 / 32.1 (1.80) | 19.7 / 19.3 (0.98) | 17.3 / 41.4 (2.40) |
| v_φ − ⟨v_φ⟩_{m=0} | 17.2 / 21.5 (1.25) | 13.3 / 10.5 (0.79) | 20.2 / 29.6 (1.47) |

- **Robust σ, far/near** (R 1–2 / 2–3 / 3–4):
  - σ_R: all 0.98 / 1.12 / 1.32; short 0.92 / 1.02 / 1.10; long 1.04 / 1.20 / 1.45.
  - σ_φ: all 1.20 / 1.15 / 1.29; short 1.09 / 1.00 / 1.12; long 1.32 / 1.28 / 1.44.
- **Median v_z:** near −1.7, far −3.4 km/s (long periods −1.3 / −5.0).
- **Answer:** visually the asymmetry shows in v_R, but it is also in the other fields, more weakly. For the long periods v_φ m = 2
  is 1.47× and the dispersions are 1.2–1.45× on the far side. The short periods are near/far symmetric in every field (within
  about 10%, given the errors).

**2. R0** (`scripts/test_mira_near_far_vs_R0.py`; `figures/gaia_dr4_lpv/mira_vR_vphi_near_far_asymmetry_vs_solar_radius_R0.png`).
- **Method:** AGAMA transform with R0 = 7.8 … 8.4 kpc. Either (a) v☉ fixed, or (b) v☉,y = 245.6 × R0 / 8.122, which keeps Sgr A*'s
  proper motion fixed: the consistent choice. At 8.122 it reproduces the catalogue to 6 × 10⁻¹³.
- **v_R far/near, (b) consistent v☉** (all / short / long):

| R0 (kpc) | all | short | long |
|---|---|---|---|
| 7.8 | 2.93 | 1.79 | 3.45 |
| 8.0 | 2.20 | 1.27 | 2.82 |
| 8.122 | 1.80 | 0.98 | 2.40 |
| 8.2 | 1.67 | 0.94 | 2.15 |
| 8.275 (GRAVITY 2021) | 1.55 | 0.84 | 2.05 |
| 8.4 | 1.28 | 0.65 | 1.68 |

- **With v☉ fixed (a)** the dependence is steeper: all 3.39 (7.8) → 1.80 → 1.19 (8.275) → 0.79 (8.4); long periods balance near
  8.4 (1.13), short ones at 8.12.
- **v_φ m = 2 far/near, (b):** all 1.38 (7.8) → 1.25 (8.122) → 1.08 (8.275) → 0.93 (8.4).
- **Answer:** R0 acts like a global distance scale. Moving the Galactic centre relative to the stars changes the far/near
  balance strongly.
  - The short-period Miras are balanced at the adopted R0 = 8.12–8.2.
  - A single R0 cannot balance short and long periods together. That again points to the long-period distances: they are too
    far relative to the short ones by roughly the R0 offset that would balance them, about 0.3 kpc or 4%.

**3. Distance smearing alone, N-body**
(`scripts/test_nbody_near_far_from_mira_distance_errors.py`; `figures/gaia_dr4_lpv/nbody_vR_near_far_asymmetry_from_mira_distance_errors.png`).
- **Set-up:** the barred N-body as truth (600k particles, bar 27°). Distances smeared per particle with the catalogue's `dm_err`
  (median 0.268 mag all periods, 0.282 long), optionally × (1 + bias). Plane masks |b| > 2° and > 3°. 5 realisations each.
- **v_R m = 2 far/near:**

| model | no mask | \|b\| > 2° | \|b\| > 3° |
|---|---|---|---|
| no error | 1.12 | 1.01 | 1.06 |
| Mira errors (all periods), unbiased | 1.05 ± 0.04 | 1.10 ± 0.02 | 1.18 ± 0.05 |
| long-period errors, unbiased | 1.06 ± 0.03 | 1.09 ± 0.04 | 1.15 ± 0.07 |
| + 3% bias | 1.40 | 1.35 | 1.50 |
| + 5% bias | 1.60 | 1.66 | 1.72 |
| + 8% bias | 1.99 | 2.09 | 2.27 |

- **Nodes:** with the 8% bias, near −17° to −21° and far −6° to −7°. The data's long periods give −33° / −11°.
- **Answer:**
  - Your point holds for a small part: unbiased smearing makes the far side 5–18% stronger, depending on the plane mask.
    That matches the short-period Miras (0.98 ± 0.1).
  - The long-period 2.40 needs their distances about 8% too far on average (2.09–2.27 at 8%). The all-period 1.80 needs about 5%.
  - This agrees with the parallax-free bulge peaks: long periods 4–10% too far, 2.6–2.7 about 9%.

## 2026-12-03 — Mira PL distances against Bailer-Jones (2021) EDR3 geometric distances: the LMC relation agrees within ~5% below log P 2.6; the MW relation is 7–17% too close at short periods

**User:** "But neither LMC or MW relation support this gradient of PLR, right? How about this, get BJ's EDR3 geometric
distances to verify the PLR, that one should be zero-point free, and if that show a bias, we then re-calibrate."

**Caveat (stated to the user).** The BJ geometric distances are not zero-point free.
- They are posteriors from EDR3 parallaxes after the Lindegren+2021 zero-point correction. That correction is extrapolated
  for Miras: EDR3 ν_eff percentiles 5/50/95 are 1.086 / 1.112 / 1.200, against its calibrated range of 1.24–1.72.
- They use a Galaxy-model prior, so only parallax-dominated stars are useful.
- The photogeometric distances also use a colour–magnitude prior that is not built for LPVs. They are shown but not used.

**Inputs.**
- **Script:** `scripts/test_mira_pl_relation_vs_bailer_jones_distances.py fetch | compare`.
- **Fetch:** the 52,665 final-catalogue source_ids were uploaded to the Gaia archive (logged in; credentials never printed) and
  joined to `external.gaiaedr3_distance` and `gaiaedr3.gaia_source`. All 52,665 came back with BJ distances and EDR3 parallaxes.
- **Data:** `data/gaia_edr3_bailer_jones_distances_for_dr4_miras.csv`.
- **Figure:** `figures/gaia_dr4_lpv/mira_pl_distance_vs_bailer_jones_edr3_by_period.png`.

**Selection.**
- Stars are selected on the PREDICTED EDR3 parallax/error, (1/d_PL) / σ_ϖ (> 5 or > 10), with RUWE < 1.4.
- **First run, biased, kept in the figure for reference:** it cut on the observed poe > 5 and the BJ posterior width < 0.15.
  That keeps stars whose parallax scattered high, so the BJ distance is too small. It gave ln(d_PL / r_BJ) from +0.07 at
  log P 2.05 to +0.95 at 2.65, with the MW and LMC relations alike.

**Results** (Galactic 6D sample, median ln(d_PL / r_geo)).
- **Predicted poe > 5** (1,767 stars; median r_geo 3.7 kpc), log P 2.05 / 2.25 / 2.35 / 2.425 / 2.475 / 2.525 / 2.575:
  - LMC relation: −0.044 / −0.027 / −0.024 / −0.019 / +0.003 / +0.030 / −0.056 (± 0.015–0.05);
  - MW relation: −0.143 / −0.100 / −0.070 / −0.051 / −0.019 / +0.021 / −0.056.
- **Predicted poe > 10** (223 stars; log P ≤ 2.4 only):
  - LMC: −0.043 / −0.008 / −0.046;
  - MW: −0.148 / −0.084 / −0.102.
- **At fixed PL distance** (poe > 5; log P < 2.3 / 2.3–2.45 / 2.45–2.6):

| d_PL (kpc) | LMC relation | MW relation |
|---|---|---|
| 1–2.5 | −0.056 / −0.046 / −0.044 | −0.146 / −0.101 / −0.070 |
| 2.5–4 | −0.083 / −0.026 / +0.006 | −0.168 / −0.065 / −0.014 |
| 4–8 | +0.010 / +0.050 / — | −0.079 / +0.010 / — |

- **log P > 2.6** has too few parallax-dominated stars (13) to be tested.

**Conclusions.**
- **The LMC relation agrees with the BJ geometric distances within about 5% for log P < 2.6.** At 2.5–4 kpc there is a mild
  trend: +0.09 ± 0.03 from log P < 2.3 to 2.45–2.6, in the same sense as the parallax-free bulge test (longer periods
  relatively farther), and of similar size (4–10%).
- **The MW relation puts short-period Miras 7–17% too close relative to BJ.** This agrees with the bulge test (MW relation,
  log P < 2.3: peak 6.98–7.24 against 7.95).
- **So the BJ test supports the LMC relation over the MW relation** (within the BJ caveats). This bears on the Decision (user)
  of earlier today to adopt the MW relation; raised with the user.
- **The 5–8% bias that the near/far symmetry needs** (N-body) is for log P ≳ 2.45–2.6+, which BJ can only probe up to 2.6.
  Below 2.6 BJ allows up to about 5–9% of relative trend, so it neither confirms nor excludes the bias at the longest periods.

## 2026-12-03 — Which distance scale makes the near/far v_R symmetric? A tension of about 8% with Bailer-Jones / bulge peak at short periods

**User:** "But we see that the LMC relation cause an even stronger near/far-side asymmetry, right?"

**Yes.** v_R m = 2 far/near (R 1–4 kpc):

| relation | all | log P < 2.45 | log P ≥ 2.45 |
|---|---|---|---|
| LMC | 2.19 | 1.75 | 2.52 |
| MW (adopted) | 1.78 | 0.97 | 2.38 |

**Scale needed for symmetry** (`scripts/test_mira_distance_scale_for_near_far_symmetry.py`): LMC-relation distances × factor,
v☉,y scaled with R0; near/far (ratio):

| factor | log P < 2.45, R0 8.122 | log P < 2.45, R0 8.275 | log P ≥ 2.45, R0 8.122 | log P ≥ 2.45, R0 8.275 |
|---|---|---|---|---|
| 0.90 | 23.1 / 15.8 (0.69) | 26.9 / 11.2 (0.41) | 32.1 / 32.4 (**1.01**) | 35.4 / 28.5 (0.81) |
| 0.92 | 22.1 / 16.5 (0.75) | 22.7 / 16.2 (0.71) | 28.5 / 33.9 (1.19) | 31.6 / 33.2 (**1.05**) |
| 0.94 | 22.1 / 18.6 (0.84) | 22.4 / 16.8 (0.75) | 24.7 / 36.5 (1.48) | 28.4 / 34.0 (1.19) |
| 0.96 | 18.1 / 22.1 (1.22) | 21.0 / 19.3 (**0.92**) | 21.6 / 38.4 (1.78) | 24.8 / 35.8 (1.44) |
| 0.98 | 15.9 / 25.0 (1.57) | 18.3 / 22.1 (1.20) | 18.6 / 39.9 (2.14) | 21.9 / 37.6 (1.72) |
| 1.00 | 14.5 / 25.6 (1.76) | 16.2 / 24.6 (1.52) | 16.9 / 43.0 (2.54) | 18.3 / 40.4 (2.21) |

- **The ratio is a very sensitive scale probe:** it changes by 0.3–0.4 per 2% in distance.
- **Symmetry** (allowing the N-body's 1.05–1.18 from smearing) needs:
  - log P < 2.45: × 0.95–0.96 at R0 8.122, × 0.96–0.97 at 8.275;
  - log P ≥ 2.45: × 0.90–0.91 at R0 8.122, × 0.92–0.93 at 8.275.
- The MW relation is × 0.88 / 0.92 / 0.94 / 0.96 / 0.98 of the LMC distance at log P 2.0 / 2.2 / 2.3 / 2.4 / 2.5, hence its
  short-period symmetry.

**The tension.**
- **Short periods:** the distance-scale tests point the other way. Bailer-Jones (L21 zero point, EDR3) gives LMC-relation
  short periods 3–6% too close (× 1.03–1.06). The bulge peak (N-body expectation) gives 7.74 against 7.95 (× 1.03).
  - So kinematic symmetry and those two tests disagree by about 8% for log P < 2.45.
  - Sanders' MW calibration (EDR3 with his own fitted colour-dependent zero-point term) lands on the shorter scale, as the
    symmetry does.
  - *Hypotheses, untested:* the L21 correction, extrapolated to Miras' ν_eff of about 1.11, is off by about 10 µas (4% at
    3 kpc); or the N-body bulge geometry sets the expected peak a few % wrong; or the MW bar's v_R field is not near/far
    symmetric in our selection.
- **Long periods:** all three agree in sign. Kinematics needs × 0.90–0.93, the bulge peak + 9% at log P 2.6–2.7, the N-body
  an 8% bias. Bailer-Jones cannot test log P > 2.6.
- **Caution:** using near/far symmetry to set the distance scale assumes a bisymmetric bar, which the dynamical model also
  assumes. It cannot then serve as an independent test of that model.

## 2026-12-03 — Test 1: the Wesenheit is not extinction free for the long-period Miras. Their circumstellar excess biases them far and explains part of the near/far asymmetry

**User:** "Yes, do test 1. The extinction correction could potentially be a problem. We just being neglecting by quoting
Wesenheit index as extinction free, but essentially, they are not, right?"

**Answer to the question: right.**
- W_KJK = Ks − 0.473 (J − Ks) cancels extinction only if A_Ks/E(J−Ks) = 0.473 for all the dust toward and around each star.
  With a true ratio r, a residual (r − 0.473) E(J−Ks) remains.
- Bulge values in the literature run from about 0.43 (Alonso-García+2017) to 0.53 (Nishiyama+2009). Circumstellar dust and very
  red SEDs need not follow any interstellar value.

**Inputs.**
- **Script:** `scripts/test_mira_extinction_residual_wesenheit.py`, final catalogue, Galactic 6D sample, MW relation.
- **Figure:** `figures/gaia_dr4_lpv/mira_wesenheit_extinction_residual_colour_excess_bulge_peak_and_near_far.png`.
- **Colour excess:** E = (J−Ks) − (J−Ks)₀(P), with (J−Ks)₀ the LMC O-rich running median: 1.02 at log P 2.03, 1.16 at 2.28,
  1.25 at 2.43, 1.27 at 2.48–2.58, 1.30–1.36 at 2.63–2.83.
- **E by latitude** (median): 0.97 at |b| 0–2°, 0.66 at 2–4°, 0.44 at 4–6°, 0.29 at 6–10°, 0.14 above 10°.

**1. Extra excess for long periods at fixed sky position** (median E, |l| < 10°):

| log P | 2.05 | 2.25 | 2.35 | 2.43 | 2.48 | 2.53 | 2.58 | 2.65 | 2.9 |
|---|---|---|---|---|---|---|---|---|---|
| 3° < \|b\| < 6° | 0.45 | 0.45 | 0.41 | 0.44 | 0.50 | 0.58 | 0.70 | 0.86 | 1.00 |
| 6° < \|b\| < 10° | 0.27 | 0.24 | 0.20 | 0.25 | 0.30 | 0.43 | 0.53 | 0.70 | 0.89 |

- E is flat below log P 2.45 and climbs above it, exactly where the near/far asymmetry starts.
- It is circumstellar reddening, or MW long-period Miras intrinsically redder than the LMC's (not separable here).

**2. A single interstellar coefficient for all of E** (scan r = 0.37 … 0.77; far/near short / long):

| r | short | long | bulge-peak slope with E: short / long |
|---|---|---|---|
| 0.423 | 1.24 | 2.83 | |
| **0.473** | **0.98** | 2.40 | −0.03 / +0.08 per mag |
| 0.523 | 0.87 | 2.04 | |
| 0.673 | 0.56 | 1.22 | |

- The short periods are symmetric only at 0.473, and their bulge peak does not drift with E. **The interstellar correction is
  right.**
- No single r fixes both period groups.

**3. A separate coefficient for the circumstellar part.**
- **Split:** E_IS = the median E of log P < 2.4 Miras in the same HEALPix nside-16 cell (nside 8 for sparse cells; defined for
  46,669 stars); E_cs = E − E_IS.
- **Median E_cs by log P:** +0.03 / +0.01 / −0.01 / +0.01 below 2.45; then +0.05 (2.45–2.5), +0.13 (2.5–2.55), +0.23 (2.55–2.6),
  **+0.39 (2.6–2.7), +0.61 (> 2.7)**.
- **Parallax-free evidence:** the long-period bulge peak rises with E_cs, **8.02 → 8.08 → 8.68 → 8.88 kpc** at E_cs −0.04 / 0.13 /
  0.29 / 0.59 (slope +0.18 per mag). The Wesenheit under-corrects the circumstellar excess, and those stars are placed too far.
- **Scan of A_K/E for E_cs** (far/near long / all; long-period bulge-peak slope with E_cs):

| A_K/E_cs | long | all | slope |
|---|---|---|---|
| 0.47 | 2.40 | 1.80 | +0.18 |
| 0.67 | 2.03 | 1.61 | +0.06 |
| 0.87 | 1.59 | 1.28 | −0.03 |
| 1.07 | 1.26 | 1.03 | −0.16 |
| 1.27 | 1.00 | 0.86 | −0.27 |

- **The bulge-peak trend with E_cs flattens at A_K/E_cs ≈ 0.8.** At that value the long-period far/near falls from 2.40 to
  about 1.7, and the all-period one from 1.80 to about 1.35.
- **Full symmetry of the long periods** needs about 1.27, which over-corrects the bulge trend (−0.27). So the circumstellar
  excess explains roughly half of the long-period asymmetry. The rest is not correlated with E_cs.
- **Note on the short-period curve in panel (e):** its E_cs is noise (about ± 0.15). Applying the coefficient to it only scatters
  distances, which is why its ratio moves; the correction is physically meaningful only for the long periods.

**Why the published PL relations miss it** (*hypotheses, untested*).
- LMC Miras are metal-poor and less dusty at a given period, and the LMC long-period branch is weakly constrained (144 stars).
- Sanders' MW calibration excludes the bulge and the plane and has few log P > 2.6 stars. Neither captures dusty bulge
  long-period Miras.

**Next, proposed.**
- WISE mid-IR colours (W1 − W2, W2 − W3, via `gaiadr3.allwise_best_neighbour`) as an independent circumstellar-dust measure: do
  they track E_cs and the bias?
- The single-epoch 2MASS phase (test 2) for the remaining part.

## 2026-12-03 — A Mira PL relation in W = Ks − 0.686 (J − Ks), calibrated in the LMC, removes the long-period distance bias

**User:** "Let's try build a relation with 0.686, see if it can solve the bias for us. Because if the dust is the problem, then
this one should give a better result considering the circumstellar dust, right?"

**Inputs.**
- **Script:** `scripts/test_mira_pl_relation_wesenheit_0686.py`.
- **Figure:** `figures/gaia_dr4_lpv/mira_pl_relation_wesenheit_0686_vs_0473_near_far_bulge_bailer_jones.png`.

**LMC calibrations** (DR4 periods; Sanders 2023 model: broken line at log P 2.6, σ(P), outliers; DM 18.477; 100 bootstraps):

| index | ΔG cut | N | a | b | c | σ_2.3 | m− | m+ |
|---|---|---|---|---|---|---|---|---|
| e = 0.473 (control) | ≥ 0.43 | 902 | −7.535 ± 0.009 | −3.986 ± 0.066 | −6.859 ± 0.357 | 0.229 | 0.210 | 0.913 |
| **e = 0.686** | **≥ 0.43** | **902** | **−7.783 ± 0.009** | **−4.126 ± 0.073** | **−6.874 ± 0.383** | **0.229** | **0.194** | **0.877** |
| e = 0.686 | ≥ 0.3 | 1,324 | −7.799 | −4.157 | −5.902 | 0.218 | 0.158 | 4.750 |

- The e = 0.473 control reproduces Sanders' LMC row (−7.53, −4.05, −6.99).
- With ΔG ≥ 0.3 the long-period scatter is again inflated by contaminants, so ΔG ≥ 0.43 is used.

**Tests on the final catalogue's Galactic sample** (bulge-peak slope = d ln(peak)/dE per mag; Bailer-Jones = median
ln(d/r_BJ) at log P 2.05 → 2.525):

| relation | median d / adopted | far/near all | short | long | bulge-peak slope, short / long | Bailer-Jones |
|---|---|---|---|---|---|---|
| MW e = 0.473 (adopted) | 1.000 | 1.80 ± 0.18 | 0.98 | 2.40 ± 0.27 | −0.01 / **+0.09** | −0.14 → +0.02 (trend) |
| LMC e = 0.473 (Sanders) | 1.021 | 2.21 ± 0.21 | 1.76 | 2.54 ± 0.31 | +0.09 / +0.07 | −0.04 → +0.03 |
| **LMC e = 0.686 (ours)** | **0.969** | **1.16 ± 0.10** | **0.99 ± 0.21** | **1.29 ± 0.12** | **−0.03 / −0.02** | **−0.07 → −0.03 (flat)** |
| MW e = 0.74 (Sanders, Yuan coefficients) | 0.950 | 0.94 ± 0.08 | 0.57 | 1.16 | −0.09 / −0.00 | −0.17 → −0.03 (trend) |

- **Bulge peak by log P** (2.05 … 2.65) with LMC e = 0.686: 7.30, 7.30, 8.14, 7.84, 7.90, 7.72, 7.48, 7.28. There is no rise with period
  (MW e = 0.473: 6.98 → 8.78).
- **The long periods** come out at 1.29 ± 0.12, close to the 1.05–1.18 that unbiased smearing gives in the N-body.

**Conclusions.**
- **The LMC-calibrated e = 0.686 relation removes the long-period bias** in every test: the near/far asymmetry (all 1.16, short
  0.99, long 1.29), the bulge-peak trend with colour excess (flat for both groups), and the period trend against Bailer-Jones
  (flat).
- It stays within the user's rule of calibrating in the LMC, not on parallaxes.
- **Remaining:** a global scale about 3–4% short of Bailer-Jones (−0.03 to −0.07) and of the N-body bulge expectation (peaks
  7.3–7.9 against 7.95). The short-period tension of about 8% earlier today shrinks to this. It is within plausible zero-point
  systematics (the Lindegren correction for red stars, the N-body geometry, R0).
- **Why it works** (*interpretation, partly hypothesis*): the larger coefficient corrects the excess reddening of long-period
  Miras more strongly. The calibration absorbs the intrinsic-colour term, so short periods are not over-corrected. Sanders' MW
  e = 0.74 variant over-corrects the short periods (0.57) because the MW zero point is already fainter there.
- **Decision for the user:** adopt the LMC e = 0.686 relation as the Mira distance model (catalogue and maps to be rebuilt)?

## 2026-12-03 — The LMC PL relation in W(0.686) vs W(0.473), its scatter by period, and the kinematic maps with the 0.686 relation

**User:** "Can you show me the period-luminosity relation in LMC with 0.686? What's the scattering as a function of period? Is it
similar to the previous 0.47 relation? And finally show me the derived kinematic maps to show me whether you removed the
kinematic bias."

**1. LMC relation and scatter.**
- **Script:** `scripts/plot_lmc_mira_pl_relation_w0686_vs_w0473.py`.
- **Figure:** `figures/gaia_dr4_lpv/lmc_mira_period_luminosity_relation_wesenheit_0686_vs_0473_and_scatter_by_period.png`.
- **Sample:** 902 LMC O-rich Miras with ΔG ≥ 0.43; Sanders' model.
- **Fits:**
  - e = 0.686: −7.783 − 4.126 (log P − 2.3), slope −6.874 above 2.6; σ(P) = 0.229 + 0.194 (log P − 2.3), +0.877 per dex above.
  - e = 0.473: −7.535 − 3.986, slope −6.859; σ(P) = 0.229 + 0.210, +0.913.
- **Measured scatter per 0.1 dex**, robust sd (0.686 / 0.473):

| log P | 2.05 | 2.15 | 2.25 | 2.35 | 2.45 | 2.55 | 2.65 | 2.75 | 2.85 |
|---|---|---|---|---|---|---|---|---|---|
| 0.686 | 0.237 | 0.225 | 0.218 | 0.230 | 0.296 | 0.300 | 0.418 | 0.311 | 0.315 |
| 0.473 | 0.235 | 0.220 | 0.229 | 0.226 | 0.319 | 0.315 | 0.421 | 0.317 | 0.336 |

- **Over log P 2.0–2.6:** 0.244 / 0.240 mag robust (11.2% / 11.1% in distance); clipped 0.222 / 0.219.
- **The two indices give the same scatter in the LMC.** Per-star residuals correlate at 0.999 and differ by 0.019 mag rms. LMC
  reddening is small, so the coefficient only matters where E(J−Ks) is large (the MW).

**2. Kinematic maps with the 0.686 relation.**
- **Run:** map script with the new option `--relation lmc686`, release v2.
- **Table:** `data/gaia_dr4_mira_6d_mira_lc_vlos_v2_lmc_wesenheit0686_relation.csv` (Galactic 6D 49,373; |z| < 1 40,075).
- **Figures:** `figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps_lmc_wesenheit0686_relation.png` and
  `..._vR_butterfly_vs_gaia_rv_and_lalpv_lmc_wesenheit0686_relation.png`.
- **v_R m = 2 at R 1–4 kpc:** 26.2 ± 1.1 at −18°. **Near 24.7 at −18°, far 28.8 at −19°: far/near 1.16**, with matching nodes. The
  MW relation gave 17.9 at −27° / 32.1 at −12° (1.80).
- **Rings** 0–1 … 5–6 kpc: 19.9, 29.2, 26.9, 21.0, 13.6, 7.3 km/s. LA-LPV Tier 1: 18.9, 24.5, 25.9, 21.5, 13.0, 6.8.
- **v_φ m = 2:** 17.1 / 21.6 / 17.3 km/s at R 1.25 / 2.25 / 3.25.

**3. Period bins** (`scripts/plot_mira_vR_butterfly_by_period_bin.py`, which now takes `--table` / `--label` / `--suffix`;
`figures/gaia_dr4_lpv/mira_vR_butterfly_by_period_bin_near_far_lmc_wesenheit0686_relation.png`). Near / far (km/s at node):

| log P | near | far | far/near | MW relation |
|---|---|---|---|---|
| < 2.3 | 21.0 at −23° | 23.9 at −23° | 1.14 ± 0.40 | 0.72 |
| 2.3–2.4 | 19.2 at −22° | 17.1 at −23° | 0.89 ± 0.29 | 0.92 |
| 2.4–2.5 | 25.1 at −15° | 30.1 at −16° | 1.20 ± 0.19 | 1.61 |
| 2.5–2.6 | 26.9 at −15° | 29.6 at −20° | 1.10 ± 0.16 | 2.43 |
| ≥ 2.6 | 30.4 at −21° | 50.8 at −16° | **1.67 ± 0.26** | 2.35 |

- **Leave one bin out:** far/near 1.11–1.22.

**Conclusions.**
- **With the LMC 0.686 relation the kinematic bias is removed for log P < 2.6.** Every bin is near/far symmetric within errors
  (0.89–1.20, against 1.05–1.18 from unbiased smearing in the N-body), and the near and far nodes agree within 0–5°.
- **log P ≥ 2.6 keeps a residual asymmetry**, 1.67 ± 0.26 (from 2.35). Dropping those stars from the modelling (acceptable to the
  user) leaves a symmetric sample.
- The face-on maps look like the earlier ones, with a stronger near-side butterfly.

## 2026-12-03 (evening) — Decision (user): Mira distances from our LMC W(0.686) relation; the final 6D catalogue rebuilt with it

**User:** "Looks good, redo a catalogue including the 6D cartesian and cylindrical phase space with this distance."

**Decision (user).**
- **Mean relation:** our LMC calibration in W_JKs = Ks − 0.686 (J − Ks): M = −7.783 − 4.126 (log P − 2.3) below log P 2.6, −9.021 − 6.874
  (log P − 2.6) above. It replaces the Sanders (2023) MW W_KJK relation adopted earlier the same day.
- **Errors:** this relation's own LMC scatter, σ(P) = e^−1.475 + 0.194 (log P − 2.3), + 0.877 per dex above 2.6, combined in
  quadrature with the 2MASS errors.
- **Evidence:** the two entries above (near/far 1.16; symmetric below log P 2.6; no colour or period trend).

**Code.**
- `scripts/make_final_mira_6d_catalogue.py` now takes `--relation lmc686 | mw`, default `lmc686`. `mw` reproduces the earlier catalogue.
- `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py` now defaults to `--relation lmc686`.
- Memory `project-mira-distance-relation` updated.

**Catalogue.**
- **File:** `data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv` (+ `_README.md`); 79 columns.
- **Rows:** the 52,665 stars of release v2 with flag == 0. Dropped flags: 2: 6,106; 6: 622; 3: 163; 7: 50; 4: 35; 1: 26; 5: 2.
- **Distances:** 49,994 stars have 2MASS J, Ks A–C, so a distance. The period is the DR4 dominant one for 51,475.
- **Galactic 6D sample** (`in_galactic_6d_sample`): 49,373 stars, after excluding LMC aperture 431, globular clusters 29, no
  distance 2,671, and d ≥ 30 kpc 169.

| | all | \|z\| < 3 | \|z\| < 1 | R < 6 & \|z\| < 3 | R < 6 & \|z\| < 1 | median d_err/d |
|---|---|---|---|---|---|---|
| Galactic 6D sample | 49,373 | 48,747 | 40,075 | 33,969 | 28,743 | 0.123 |
| of which log P ≤ 2.6 | 41,554 | 40,952 | 32,903 | 28,845 | 23,972 | 0.121 |

- **New columns:**
  - `W_JKs` (Ks − 0.686 (J − Ks)), next to `W_KJK`;
  - `M_W`, which replaces `M_W_KJK`;
  - `logp_gt_2p6`, which flags 7,819 stars of the Galactic sample (still near/far asymmetric, 1.67 ± 0.26).
- **Unchanged columns:** x, y, z, vx, vy, vz, R, phi, phi_deg, vR, vphi, as before.
- **Median d_err/d by log P:** 0.100 (< 2.3), 0.115 (2.3–2.45), 0.127 (2.45–2.6), 0.147 (2.6–2.7), 0.186 (≥ 2.7).
- **Distances against the previous (MW 0.473) catalogue, median ratio by log P:** 1.049, 1.001, 0.953, 0.905, 0.879 in the same bins.
- **Checks:**
  - It is identical to the maps' 0.686 table (max |Δd| 0, max |Δv_R| 3e−13).
  - Proper motions match `gaiadr4_lpv_astrometry.fits` to 6e−17 mas/yr.
  - Median v_φ at R 6–10 kpc, |z| < 1 is 215.0 km/s.
- **Kept:** the previous catalogue, `data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv`, for comparison.


## 2026-12-03 (late night) — DR4 Mira libraries restarted on the LMC Wesenheit-0.686 catalogue; the Sanders (2023) MW-relation libraries deleted

**User:** kill the library integration and delete the finished libraries (the distance model was updated); restart
everything with `data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv`; report the differences as a
sanity check.

**Stopped and deleted:**
- the 384-point run `gaia_dr4_mira_sormani22`: all 384 points integrated (7.5 GB), 55 re-scored;
- its untracked results folders, the empty wide-box folder, the run logs, and the old input file
  `mock/gaia_dr4_mira_observed_R8.hdf5`.
- Nothing deleted was in git. The old catalogue CSV is kept in data/ for comparison.

**New vs old catalogue** (`compare_dr4_mira_catalogues.py`, matched on source_id; new file md5 5bd17f45…, written 22:55:13,
unchanged during the check).
- **Same 52,665 stars.** ra, dec, l, b, proper motions, v0, e_v0, periods and 2MASS J/Ks are identical (max |Δ| 0).
- **Columns:** M_W_KJK is replaced by M_W, W_JKs and the flag logp_gt_2p6.
- **Flags:** in_galactic_6d_sample changes for 24 stars (13 in, 11 out): 49,371 → 49,373.
- **Distance modulus, new − old:** median −0.067 mag (distance ratio 0.970), 16–84% −0.195 to +0.051. By log P:

  | log P | < 2.2 | 2.2–2.3 | 2.3–2.4 | 2.4–2.5 | 2.5–2.6 | 2.6–2.7 | > 2.7 |
  |---|---|---|---|---|---|---|---|
  | Δdm [mag] | +0.150 | +0.082 | +0.024 | −0.041 | −0.125 | −0.216 | −0.280 |
  | distance ratio | 1.072 | 1.038 | 1.011 | 0.981 | 0.944 | 0.905 | 0.879 |

  Short periods move out and long periods in. That is the direction of the README's rationale (W_KJK under-corrects
  the circumstellar reddening of long-period Miras) and of the earlier parallax-free tests (log P > 2.6 too far,
  log P < 2.3 too close).
- **dm_err:** almost unchanged (e.g. 0.281 → 0.280 at log P 2.5–2.6). σ_DM 0.2675 → 0.2664 mag (12.3% both).
- **6D:**
  - median |Δx| 0.25 kpc (95%: 0.95), |ΔR| 0.17 kpc (95%: 0.90);
  - median |Δv_y| 6.3 km/s (95%: 30), via the tangential velocities.
- **Pipeline sample** (in_galactic, dm_err < 0.4, R < 8): 40,620 → **41,107** stars (40,499 in both, 121 only old, 608
  only new). log P > 2.6 in it: 5,867 → 6,117.
- **Kinematics.**
  - Median v_φ at 2–4 / 4–6 / 6–8 kpc: 162.3 / 204.4 / 218.0 → 161.7 / 204.2 / 215.5 km/s.
  - Bar near end still at l > 0: inner-Galaxy median distance 7.80 vs 8.55 → 7.59 vs 8.41 kpc.
  - Median v_R in the near / far bar quadrants (1 < R < 4, |z| < 1.5): −2.6 / −18.8 → −9.4 / −12.8 km/s, much
    closer to near/far symmetric.
  - The data's ⟨v_R⟩ m = 2 at 1–4 kpc: 23.5 km/s at +52.7° → 26.0 km/s at +53.7°.

**New input file:** `make_dr4_mira_data.py`, which now defaults to this catalogue and takes `--catalogue`/`--out` →
`mock/gaia_dr4_mira_lmcw0686_observed_R8.hdf5`: 41,107 stars, σ_DM 0.2664. Frame checks as before (max |Δv| 1e-12 vs
the catalogue, 6e-4 km/s vs astropy).

**Rotation directions, re-checked on the new sample** (`check_dr4_mira_rotation_directions.py` →
`results/dr4_mira_rotation_direction_check_gaia_dr4_mira_lmcw0686_observed_R8.csv`; |Ω_b| 35, φ_b 27°, S 1, bar_frac 1):

| configuration | χ² (N 680) | library ⟨v_R⟩ m = 2 |
|---|---|---|
| A: pipeline convention | 1235 (χ²/N 1.82) | 20.5 km/s at +56.7° (data 26.0 at +53.7°) |
| B: bar rotating the wrong way | 6751 | 5.4 at +86.6° |
| C: bar at the mirrored angle | 3564 | 14.4 at +82.8° |
| D: no bar | 2521 | 10.2 at +71.3° |

**Restarted:** run `gaia_dr4_mira_lmcw0686_sormani22` (`run_dr4_mira_sormani22.sh`, case `dr4_mira_lmcw_s22`, which
replaces `dr4_mira_s22`).
- The OSARG 384-point design: search → sfratio re-scores (default, geo20) → emulators → T1 per grid → posteriors at
  T1 → corner plots.
- ≈ 8.3 GB on the laptop disk.
- **Overnight plan (user, 2026-12-03): results by 07:30.** If the posterior presses against the S or bar_frac edges,
  extend to the wide box (the existing 1,374-point design, reusing the 384 points). If Ω_b reaches 15 or 45, add a
  slab. If a 75%-subset refit moves Ω_b noticeably, add points inside the posterior. A φ_b pile-up at 20° is reported,
  not extended (the user's decision).

## 2026-12-03 (night) — Mira face-on maps with the m > 0 part of σ_R and σ_φ, in coolwarm

**User:** "Can you draw another copy of this plot [the face-on kinematic maps with the 0.686 relation] but show the sigma_R and
sigma_phi the same way as vphi to show the m>0 mode? And I want the colour bar to be coolwarm instead of the one we are using."

**Inputs.**
- **Script:** `scripts/plot_dr4_mira_face_on_maps_m_above_0_residuals.py`.
- **Figure:** `figures/gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_m_above_0_residuals_vphi_sigmaR_sigmaphi_coolwarm_lmc_wesenheit0686_relation.png`.
- **Data:** the adopted catalogue, in_galactic_6d_sample, |z| < 1: 40,075 stars, as in the original.

**Method.**
- **(c):** unchanged (per-star v_φ minus the ring m = 0 term).
- **(d), (e):** a dispersion is not a per-star quantity. In each 0.5 kpc ring the robust σ (1.4826 MAD) of 24 azimuthal sectors (≥ 15
  stars each, ≥ 8 sectors) is fitted with m = 0, 2, 4 (weights n/σ²). The pixel value is the robust σ minus the mean a0 of its stars'
  rings.
- **Pixel counts:** 974 pixels against 986 for v_φ; the outermost rings lack sectors.
- **Finite-sample correction:** 1.4826 MAD is biased low for small n (Gaussian Monte Carlo: c(n) = 1.203 at n = 5, 1.093 at 10,
  1.040 at 20, 1.009 at 100).
  - Uncorrected, the 263 pixels with 5–9 stars sit at −4.1 (σ_R) and −1.9 (σ_φ) km/s.
  - Corrected: +1.5 / +3.1, against +0.5 / −0.9 for the 336 pixels with ≥ 30 stars.
  - A dependence on star count of about 1–4 km/s remains (cause untested).
- **Colours:** coolwarm for (b)–(f). Empty pixels are drawn in #8a8984 (L* 57.0), because coolwarm's centre #dddcdc (L* 88.0) is too close to
  the usual grey #c9c8c3 (L* 80.6).

**Results — WITHDRAWN (2026-12-03, next entry):** computed with an n/σ²-weighted m = 0 level that was biased low by
up to 8–11 km/s. The corrected numbers are in the next entry.
- ~~**σ_R ring m = 2:**~~ 24.1, 23.9, 23.3, 22.2, 20.3, 15.8, 18.9 km/s at R 0.25–3.25, with the maximum at −28, −19, −21, −18, −12, −22, −26°
  (bar axis −27°). Then 8.0 at 3.75 and ≤ 5.8 beyond.
- **σ_R residual:** pixels within 30° of the bar axis +18.6 (R 1–3) / +9.0 (R 3–5); 60–90° from it −12.4 / −3.9.
- **σ_φ ring m = 2:** 14–19 km/s at R < 2, with the maximum at +44 to +85°, i.e. roughly across the bar (+63°). Then 8–12 km/s at R 2.75–4.25,
  with the maximum at −17 to −29° (along the bar).
- **Near/far:** median residual near (x < 0) / far (x > 0), in km/s:

| | R 1–3 | R 3–5 |
|---|---|---|
| σ_R | −3.4 / −0.9 | −0.3 / +9.0 |
| σ_φ | −1.9 / +11.3 | −2.9 / +14.8 |

- **Hypothesis, untested:** the far-side excess comes from distance errors. A 12% error is a larger absolute error at 10 kpc than at 6 kpc,
  which inflates the tangential velocities, and therefore σ, more on the far side. **Test:** the N-body with the Mira distance errors
  (as `scripts/test_nbody_near_far_from_mira_distance_errors.py`) through the same residual maps.

## 2026-12-03 (night) — The m = 0 level of the σ residual maps was biased: fixed with equal weights per azimuth

**User:** "sigma_phi panel looks strange. We see clearly a bisymmetric pattern in sigma_phi, but the residual was very unclear."

**Inputs.**
- **Script:** `scripts/test_mira_sigma_phi_m0_estimator.py`.
- **Figure:** `figures/gaia_dr4_lpv/mira_sigma_phi_and_sigma_R_against_azimuth_per_ring_m0_estimators.png` (sector σ_φ against azimuth,
  rings 0.5–4.5 kpc, with the old and the new m = 0 levels).

**The bias.** The n/σ²-weighted m = 0, 2, 4 fit pulled the level towards the dense, cooler near side.
- **Level, old weighted against equal-weight sector mean (σ_φ):** 110.1 / 111.4 at R 0.5–1, 76.1 / 81.5 at 2–2.5, 53.7 / 61.4 at 3–3.5,
  46.9 / 54.8 at 4–4.5, 37.5 / 49.0 at 5.5–6.
- With equal weights, every fully covered ring gives the same level from an m = 0, 2, 4 fit, an m = 0–4 fit or the plain mean.
- Panel (c) of the original map script (`vphi_m0`, per-star fit) has the same bias: 0.6–8.1 km/s low (−8.1 at R 2.25, −5.9 at 2.75).
  **Not yet fixed there.**
- **Fix:** `scripts/plot_dr4_mira_face_on_maps_m_above_0_residuals.py` now uses the equal-weight mean over 24 sectors for (c), (d) and (e).
  The figure was redrawn.

**What σ_φ contains** (unweighted m = 0–4 fit to the 24 sector values; bar axis −27°, far side 0°):

| R (kpc) | 0.75 | 1.25 | 1.75 | 2.25 | 2.75 | 3.25 | 3.75 | 4.25 | 4.75 |
|---|---|---|---|---|---|---|---|---|---|
| \|m=2\| km/s at angle | 19.0 at +56 | 14.6 at +42 | 13.3 at +55 | 8.0 at +16 | 13.7 at −8 | 13.4 at −15 | 7.9 at 0 | 4.7 at −12 | 1.9 |
| \|m=1\| km/s | 2.2 | 5.6 | 10.0 | 10.9 | 8.3 | 14.5 | 12.6 | 12.3 | 13.3 |

- **m = 2 turns with radius:** across the bar at R < 2 (the cross-bar direction is +63°), along it at R 2.5–3.5.
- **m = 1 is as large as m = 2 or larger** from R 1.5 out: the far side is hotter.
- **σ_R, by contrast:** |m=2| 15–25 km/s at R < 3.5 with the maximum at −13 to −24°, and |m=1| ≤ 11.
- **Corrected residual medians:** σ_R along / across the bar +16.8 / −15.7 (R 1–3); σ_φ near / far −6.7 / +7.0 (R 1–3) and −10.9 / +7.2 (R 3–5).

**Distance-error propagation** (each star's distance moved by +1 dm_err):
- **v_φ:** rms change 44–49 km/s on the far side at R 1.5–6, against 40 → 11 km/s on the near side.
- **Implied σ_φ inflation:** +10.5 to +23.2 km/s (far) against +1.4 to +8.6 (near). The same size as the observed far − near excess, 7–19 km/s.
- **Inside R 1.5:** v_φ moves by 50–75 km/s. *Hypothesis, untested:* the cross-bar m = 2 there is shaped by distance errors.

## 2026-12-03 (night) — Kinematic maps with the measurement errors deconvolved as in Zhang et al. (2024), and ⟨|v_R/v_tot|⟩

**User:** "Can you compute the kinematic field as Zhang et al. 2024 do to deconvolve the measurement error when making the plot? And also
add a vR/vtot as Zhang et al. did separately from other plots first."

**Inputs.**
- **Script:** `scripts/dr4_mira_kinematic_maps_deconvolved_zhang2024.py`.
- **Method source:** Zhang et al. (2024, MNRAS 533, 3395), Sect. 3.1, eqs 3–4 (`~/Desktop/PhD_projects/paper_mine/Bar_kinematics_and_dynamics_LALPV.pdf`).

**Method.**
- **Per-star velocity errors:** 100 Monte Carlo draws of the distance modulus (± dm_err), pmra, pmdec (independent: no correlation column)
  and v0 (± e_v0), turned into Galactocentric (v_R, v_φ, v_z). The error is the standard deviation over the draws.
- **Per pixel and sector:** eq. 3, the maximum-likelihood V and σ* with σ*² + σ_j² per star, by Nelder–Mead.
- **Cached errors:** `data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation_velocity_errors_mc.csv`.
- **Checks:** nominal velocities reproduced to 4e−13 km/s; the proper-motion rotation to 1e−14 mas/yr.

**Per-star errors** (median near | far, km/s):

| R (kpc) | 0–1 | 1–2 | 2–3 | 3–4 | 4–5 | 5–8 |
|---|---|---|---|---|---|---|
| v_R | 67 \| 69 | 35 \| 40 | 18 \| 22 | 12 \| 12 | 8 \| 7 | 4 \| 5 |
| v_φ | 61 \| 64 | 35 \| 44 | 17 \| 37 | 10 \| 39 | 8 \| 41 | 6 \| 42 |
| v_z | 8 \| 9 | 7 \| 7 | 5 \| 6 | 4 \| 5 | 3 \| 4 | 2 \| 4 |

**1. ⟨|v_R/v_tot|⟩ (eq. 4).**
- **Figure:** `figures/gaia_dr4_lpv/dr4_mira_mean_abs_vR_over_vtot_map_zhang2024_lmc_wesenheit0686_relation.png`.
- **Map:** 0.4 kpc pixels, 1,114 with ≥ 5 stars; values 0.10–0.51 (2–98%).
- **m = 2 at R 1–4 kpc** (24 sectors, equal weight, 100 bootstraps): A2/A0 0.170, maximum at **−20.7 ± 1.5°** (bar axis −27°).
- **Per ring, R 0.25–3.25:** maximum at −31, −26, −29, −20, −18, −20, −19° (± 3–6); A2/A0 0.09–0.25. Beyond R 5 there is no m = 2.
- **Near / far mean:** 0.470 / 0.450 (R 1–3), 0.262 / 0.298 (R 3–5).

**2. Deconvolved face-on maps.**
- **Figure:** `figures/gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_deconvolved_zhang2024_m_above_0_residuals_coolwarm_lmc_wesenheit0686_relation.png`.
- **Layout:** as the m > 0 copy, every quantity from eq. 3, 994 pixels.
- **The far-side σ_φ excess is removed:**

| | R 1–3 near \| far | R 3–5 near \| far |
|---|---|---|
| σ_φ, robust sd (not deconvolved) | 74.1 \| 95.1 (+21.0) | 44.1 \| 59.4 (+15.3) |
| σ*_φ (eq. 3) | 73.8 \| 71.1 (−2.7) | 46.7 \| 51.3 (+4.6) |
| σ_R, robust sd | 85.2 \| 87.1 (+2.0) | 57.7 \| 65.8 (+8.1) |
| σ*_R | 77.4 \| 72.8 (−4.6) | 57.2 \| 67.3 (+10.0) |

- **Ring m = 1 of σ*_φ:** ≤ 7.7 km/s (was 10–14.5).
- **σ_R at R 3–5:** the far side stays hotter by +10.0 km/s. The v_R errors there are small (12 | 12, 8 | 7), so this is not error inflation;
  its cause is not established.
- **σ*_R m = 2 at R 1.75–3.25:** 11.9–15.7 km/s at −12 to −20°.
- **σ*_φ m = 2:** at +46 to +55° (R 1.75–2.25), +14° (2.75), −24° (3.25).
- **Caveats:**
  - *Inside R 1.5:* the errors (35–68 km/s) are as large as the dispersions. The deconvolved m = 2 there is huge (σ*_R 37.9 at −84°, σ*_φ 47.1 at
    +88° at R 0.25) and lies along φ ≈ ±90°, across the Sun–GC line. *Hypothesis, untested:* this is an artefact of a Gaussian deconvolution
    of strongly non-linear projection errors.
  - *Far side at R ≳ 4:* v_φ errors of 38–42 km/s are close to σ* (47–51), so σ*_φ is weakly constrained there (blue/red patches in (e)).
  - *Small-N bias:* the eq. 3 ML dispersion is biased low in sparse pixels. ML/REML is 0.913 (σ_R) and 0.896 (σ_φ) at 5–9 stars, 0.96–0.97 at
    10–29, 0.990 at ≥ 30. The σ*_φ residual median is −10.8 at 5–9 stars against −2.4 at ≥ 30, which makes the outer rim of (e) blue. A REML
    version or a higher star minimum would remove it (not done).

## 2026-12-03 (night) — Deconvolved σ*_R and σ*_φ on their own colour scale; maps at |z| < 3; our RV against Gaia DR4 RV for the Mira butterfly

**User:**
- "Let's turn back to show the sigma_R and sigma_phi themselves, but use a different colour bar from the density plot. Density plot
  should have its own colourbar style."
- "Also, don't just show |z|<1, we have a lot more stars at large z."
- "And show a plot of our RV and DR4 RV comparison as in this plot [the v_R butterfly vs Gaia RV and LA-LPV figure] but for Mira vR only."

**1. Deconvolved maps with σ* itself, and |z| < 3.**
- **Script:** `scripts/dr4_mira_kinematic_maps_deconvolved_zhang2024.py`, now with `--sigma raw | residual` (default raw) and `--zmax`
  (default 3; suffix `_zmax3`).
- **Errors:** the Monte Carlo errors now cover the whole Galactic 6D sample (49,373), cached once.
- **New colour map `common.CMAP_SIGMA`** for dispersions: a single-hue orange ramp from ACCENT, L* 93.1 → 21.5 in even steps (the blue
  density ramp runs 89.1 → 22.9), 20–160 km/s. The density keeps its blue log scale; the velocities stay coolwarm.
- **Figures:**
  - `figures/gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_deconvolved_zhang2024_sigma_orange_coolwarm_lmc_wesenheit0686_relation_zmax3.png`
    (48,747 stars, 1,217 pixels).
  - The same at |z| < 1, without the suffix.
- **σ*_R pixels (|z| < 3):** 2/16/50/84/98% = 17.2 / 33.0 / 48.9 / 72.7 / 97.0 km/s.
- **σ*_φ pixels:** 0.0 / 19.8 / 39.6 / 66.3 / 92.7. 195 pixels lie below 20, i.e. σ* pushed to ≈ 0 where the errors are as large as the
  spread (the far side: v_φ errors 37–44 km/s).
- **Far − near (R 1–3 / 3–5):**
  - σ*_φ +2.4 / +7.9 (robust sd +11.1 / +19.4);
  - σ*_R −3.8 / +14.0.
- **⟨|v_R/v_tot|⟩ at |z| < 3**
  (`figures/gaia_dr4_lpv/dr4_mira_mean_abs_vR_over_vtot_map_zhang2024_lmc_wesenheit0686_relation_zmax3.png`):
  - R 1–4: A2/A0 0.139, maximum at −22.7 ± 1.7° (at |z| < 1: 0.170, −20.7 ± 1.5°);
  - rings R 0.25–3.75: maximum at −30, −25, −33, −20, −20, −21, −19, −19°.

**2. Our RV against Gaia DR4 RV, Miras only.**
- **Script:** `scripts/plot_dr4_mira_vR_butterfly_mira_lc_rv_vs_gaia_dr4_rv.py`.
- **Figure:** `figures/gaia_dr4_lpv/dr4_mira_vR_butterfly_mira_lc_rv_vs_gaia_dr4_rv_same_stars_lmc_wesenheit0686_relation_zmax3.png`.
- **Method:** the original figure's m = 2 fit with |z| < 3; coolwarm.
- **Samples:** 48,747 Miras at |z| < 3; 20,680 (42.4%) have a valid Gaia DR4 RV.
- **Gaia RV − our V0, same stars:** median +0.84, robust sd 4.34 km/s, but 14.6% differ by > 20 km/s and 13.5% by > 50 km/s.

| R 1–4 kpc, \|z\| < 3 | N (R 1–4) | m = 2 (km/s) at node | near | far |
|---|---|---|---|---|
| every Mira, our RV | 18,581 | 24.1 ± 0.9 at −17.8 ± 1.3 | 22.2 at −19 | 27.1 at −17 |
| Miras with a Gaia RV, our RV | 8,083 | 19.6 ± 1.6 at −20.7 ± 2.2 | 18.8 at −24 | 21.5 at −15 |
| same stars, Gaia RV | 8,083 | 12.2 ± 1.6 at −35.8 ± 3.8 | 13.1 at −40 | 11.0 at −25 |

- **Same stars:** the positions, distances and proper motions are identical, so the drop (19.6 → 12.2 km/s) and the node rotation (−21 → −36°)
  come from the RVs alone. This matches the maser benchmark of 2026-12-02/03: Gaia's RVs fail for 22–60% of the valid ones, ours for 0–8%
  at G_RVS < 13.
- **The Gaia-RV subset is weaker even with our RVs** (19.6 against 24.1): a sample difference whose cause is not tested.
- **At |z| < 1, for reference:** 26.2 ± 1.1 at −17.8 / 22.5 ± 1.7 at −21.7 / 14.4 ± 1.8 at −37.3.

## 2026-12-03 (night) — Two-panel version of the Mira RV comparison

**User:** "The upper right panel is not needed! Just make a simple two panel plot without all the annotation words too. We just need
simple and striking title that shows: Our Mira RV, and Gaia DR4 Mira RV."

**Inputs.**
- **Script:** `scripts/plot_dr4_mira_vR_butterfly_mira_lc_rv_vs_gaia_dr4_rv.py --simple`.
- **Figure:** `figures/gaia_dr4_lpv/dr4_mira_vR_butterfly_our_rv_vs_gaia_dr4_rv_two_panel_lmc_wesenheit0686_relation_zmax3.png`.

**The figure.**
- **Left, "Our Mira RV":** every Mira at |z| < 3 (48,747; 1,296 pixels).
- **Right, "Gaia DR4 Mira RV":** the 20,680 with a valid Gaia RV (857 pixels).
- **Layout:** mean v_R in 0.4 kpc pixels, ≥ 5 stars, coolwarm ±60 km/s, one shared colour bar; bar axis, Sun and GC markers; no other text.
- **Numbers:** as in the four-panel entry above. Our RV: m = 2 24.1 ± 0.9 km/s at −18°; Gaia RV: 12.2 ± 1.6 at −36°.

## 2026-12-03 (night) — Miras in the Gaia HR diagram, with nearby stars behind them (demonstration)

**User:** "For demonstration purpose, can you draw me the location of the Mira variable in CMD, and draw some normal stars in the
background to reference too." Also: "Are they the T-AGB stars?"

**Inputs.**
- **Script:** `scripts/plot_mira_location_in_gaia_cmd.py fetch | plot`.
- **Figure:** `figures/gaia_dr4_lpv/mira_location_in_gaia_colour_absolute_magnitude_diagram_with_nearby_stars.png`.

**Background: 44,355 Gaia DR3 stars within 200 pc.**
- **Cuts:** parallax > 5 mas, parallax/error > 10, BP and RP flux S/N > 20, RUWE < 1.4, random_index < 6e7. M_G from the parallax, no
  extinction.
- **Checked as a random sample:** 3,157–4,228 stars in each of the 12 equal-area HEALPix base pixels (max/min 1.34).
- **Two first attempts withdrawn:** random_index < 4e8 and < 1e8 both returned exactly 50,000 rows, the archive's cap. They covered the sky
  unevenly (0–13,272 per base pixel), so they were not random samples and were discarded.

**Miras: in_galactic_6d_sample at |b| > 10° (4,653).**
- **Photometry and distance:** mean DR4 G and BP − RP; the adopted PL distance (so M_G is not independent of the PL relation).
- **Extinction:** SFD × 0.86, with A_G/E(B−V) 2.740 and E(BP−RP)/E(B−V) 1.339 (mean-star coefficients). Median E(B−V) 0.149, 95% 0.580.
  The SFD maps were downloaded to `data/sfd_dust_maps/`.

**Result.**
- **Miras:** M_G 5/50/95% = −2.92 / −1.84 / −0.78; (BP − RP)_0 = 2.65 / 4.64 / 5.70.
- **Against the nearby giants (M_G < 3, BP − RP > 0.9):** their reddest 1% have BP − RP 1.95, so 100% of the Miras are redder. Their brightest 1%
  have M_G −1.69, and 60% of the Miras are brighter.
- **Trend with period:** along the Mira sequence, longer periods are redder and fainter in G (colour scale of the figure).
- **T-AGB:** Miras are TP-AGB stars (literature: large-amplitude fundamental-mode pulsators on the thermally pulsing AGB). This diagram is
  consistent with it but cannot show it: a 200 pc sample has no stars near the RGB tip. The direct test would be an infrared CMD
  (Miras above the RGB tip in Ks); not done.


## 2026-12-04 (night) — DR4 Miras, preliminary 384-point posteriors at T1, and the overnight refinement to 832 points (RUNNING)

**Run** `gaia_dr4_mira_lmcw0686_sormani22`: LMC W-0.686 catalogue, 41,107 stars, Sormani+22, the OSARG 384-point design.
- Search 23:04 → 00:59: 1.91 h, not the 1.4 h estimated. The laptop's load average was 46–58 on 15 cores from the
  other sessions' DR4 extraction jobs.
- Re-scores, emulators, T1, posteriors and corners done at 01:54.
- The preliminary outputs are kept as `results/<run>/prelim384_*`, `results/chi2_jitter_per_grid_dr4_mira_lmcw_s22_prelim384.csv`,
  `figures/corner_plots_by_grid/gaia_dr4_mira_lmcw0686_sormani22_prelim384/` and
  `figures/gaia_dr4_mira_lmcw0686_sormani22_prelim384_pattern_speed_posterior_by_grid.png`.

**Preliminary posteriors at T1** (384 points):

| grid | T1 | Ω_b | width | φ_b | S | bar_frac | best χ²/N |
|---|---|---|---|---|---|---|---|
| DR4 Miras, default | 23.5 | 34.14 (27.98–37.12) | 26.8% | 23.5 | 1.16 (0.96–1.35) | 0.93 (0.63–1.17) | 1.53 |
| DR4 Miras, geo20 \|z\| < 2 | 8.1 | 36.14 (34.76–37.29) | 7.0% | 22.3 | 1.29 (1.19–1.40) | 1.06 (0.94–1.17) | 1.65 |
| OSARG (S22), default | 32.1 | 32.09 (26.91–39.30) | 38.6% | 23.5 | 1.03 (0.79–1.24) | 1.05 (0.71–1.35) | |
| OSARG (S22), geo20 | 11.6 | 30.53 (28.10–36.07) | 26.1% | 21.9 | 1.05 (0.88–1.24) | 1.08 (0.80–1.34) | |

- **Default grid: bimodal.**
  - A fast mode at Ω_b ≈ 36 (bar_frac ≈ 1.05, S ≈ 1.3–1.5).
  - A slow mode at Ω_b ≈ 28: 41% of the chain has Ω_b < 32, with median bar_frac 0.67 and S 1.04. 13% of the chain
    lies below bar_frac 0.6, against the box's 0.5 edge.
- **geo20:** the fast mode, with a small slow bump (6.7% at Ω_b < 32, bar_frac ≈ 0.59).

**Convergence and edge check** (`evaluate_posterior_convergence.py`, 3 subsets of 75% per grid;
`results/<run>/prelim384_posterior_convergence.csv`). Decision rules fixed and tested on OSARG beforehand.
- **Default grid: converged.** Subset shifts are ≤ 0.21 half-widths and widths ×0.93–1.09, with 13 design points in
  its 68% box.
- **geo20: NOT converged.** No design point lies in its 68% box. Subset refits move Ω_b by −0.82 / −0.46 / −0.15
  half-widths (width ×3.19 / ×1.01 / ×0.99), and bar_frac's width by up to ×2.09. The 7%-wide geo20 Ω_b is therefore
  not yet trustworthy.
- **Edges:** S at its upper edge 1.5 (7% default, 11% geo20 within 5%) → extend. φ_b at 20° (7–10%) is reported
  only (the user's decision).
- **The rule missed one edge:** the default slow mode at the bar_frac 0.5 edge (3.9% within 5%; p16 at 0.205 of the
  box). The percentile part of the rule does not catch a second mode at an edge; seen in the corner plot.

**Refinement** (the run's own design, `results/<run>/design.csv`, built with `make_sobol_design.py --append`; the shared
OSARG design file untouched):
- 64 points in an S slab 1.5–1.8 at the existing density (only S was at its edge; the wide box's 990 points would
  mostly fill regions no posterior reaches, ≈ 5 h at this load);
- 128 points inside the posterior: Ω 31–41, φ 20–26, S 1.0–1.8, f 0.7–1.4 (≈ 6× the core density);
- 256 points in a bar_frac slab 0.25–0.5 over the full Ω, φ and S 0.5–1.8, so the extended box has no empty corner.
- **Total:** 832 points; box Ω 15–45, φ 20–30, S 0.5–1.8, bar_frac 0.25–1.5.
- **Chain** (`run_dr4_mira_refine.sh`): the 386 finished points are skipped; T1 is re-measured if the best point
  moved; then posteriors, corners and the convergence check again. Expected ≈ 06:00. The first refinement start
  (192 points) was stopped after 2 points to add the bar_frac slab.


## 2026-12-04 (early morning) — DR4 Miras on 832 points: converged, no box edges; BIMODAL in Ω_b (fast/strong vs slow/weak bar), the fast bar preferred

**Refinement finished 04:52** (`run_dr4_mira_refine.sh`).
- Search 02:00 → 03:55 (446 new points).
- Re-scores, emulators, then T1 re-measured because the best point moved from idx 209 to idx 553 (a new core point).
- Posteriors, corner plots and the convergence check.
- **Disk:** 17 GB for 832 points, plus 0.8 GB of T1 trajectories; the laptop has 386 GB free.

**Convergence and edge check** (`evaluate_posterior_convergence.py` → `results/gaia_dr4_mira_lmcw0686_sormani22/posterior_convergence.csv`):
**no trigger fired.**
- **default:** subset shifts ≤ 0.18 half-widths, widths ×1.01–1.07; 50 design points in the 68% box; ~~LOO rms 0.49~~ (CORRECTED 2026-12-04: this is the leave-one-out rms of the √(2N)-tempered `test1_gp_emulator.py` fit, not of the T1 emulator the posterior uses).
- **geo20:** shifts ≤ 0.27 (S) and ≤ 0.09 (Ω_b), widths ×0.87–1.06; 25 points in the 68% box; ~~LOO rms 0.47~~ (CORRECTED: √(2N)-tempered emulator, as above; the T1 value is to be measured with `emulator_loo_at_T1.py`).
- **No parameter at an edge.** bar_frac 0.01/0.02 (default) and 0.00/0.01 (geo20) at the edges; S 0.00/0.02. φ_b has
  6% within 5% of 20° but its 16th percentile is 21.2°.
- So the overnight plan stops here.

**Posteriors at T1** (832 points; figures `figures/corner_plots_by_grid/gaia_dr4_mira_lmcw0686_sormani22/{01_current_default_0.3kpc_rings_3_layers,07_geometric_20_rings_one_layer_z2}.png`):

| grid | T1 | Ω_b | width | φ_b | S | bar_frac | best χ²/N |
|---|---|---|---|---|---|---|---|
| default | 24.0 | 31.99 (26.24–36.81) | 33.0% | 23.6 (21.3–26.7) | 1.17 (0.96–1.39) | 0.86 (0.46–1.16) | 1.49 |
| geo20 \|z\| < 2 | 10.3 | 35.20 (27.50–36.78) | 26.4% | 23.2 (21.2–25.5) | 1.28 (1.12–1.45) | 1.02 (0.56–1.17) | 1.64 |

- **Two modes in both grids**, joined along the Ω_b–bar_frac ridge already seen with OSARG:
  - **fast/strong:** Ω_b ≈ 36.0, bar_frac ≈ 1.07–1.10, S ≈ 1.26–1.33. It holds the best evaluated point (idx 553: Ω_b
    36.24, φ_b 22.1, S 1.227, bar_frac 1.138; χ²/N 1.49 default, 1.64 geo20).
  - **slow/weak:** Ω_b < 32, bar_frac ≈ 0.57, S ≈ 1.1–1.16. It holds 50% (default) and 34% (geo20) of the
    posterior.
- **The data prefer the fast mode.** The best evaluated slow-mode point (Ω 24–31, bar_frac < 0.8) is worse by
  Δχ² = 81.1 = 3.38 T1 on the default grid (idx 762: Ω 26.0, bar_frac 0.42) and 47.5 = 4.60 T1 on geo20 (idx 35:
  Ω 29.7, bar_frac 0.69). The slow mode's posterior mass comes from its larger volume in (bar_frac, S, φ_b), not from
  a better fit.
- **The preliminary geo20 result (36.14, 7% wide) was an artefact of the sparse design.** No design point lay in
  its 68% box, and the slow mode was cut by bar_frac 0.5. WITHDRAWN as a result; the 384-point numbers stay only as the
  record of the preliminary step.
- **Against OSARG (S22, T1):** default 32.09 (26.91–39.30), 38.6%; geo20 30.53 (28.10–36.07), 26.1%. The DR4 Miras put
  more weight on the fast mode, with S 1.17–1.28 against OSARG's 1.03–1.05.
- **Caveats:**
  - σ_DM is a single 12.3% (the per-star errors are period-dependent, 10–19%);
  - the log P > 2.6 Miras (6,117) are included, though their near/far v_R is still asymmetric;
  - φ_b is limited to 20–30° (user's decision).
  - Each can be tested by re-scoring the saved libraries (no new integration).


## 2026-12-04 (morning) — DR4 Miras: the bimodality is in the evaluated χ²; with the published bar (S = bar_frac = 1) Ω_b ≈ 31–32

**User:** try the other grids; is the Ω_b / bar-strength bimodality an emulator issue, and which radii produce each mode;
what is Ω_b with a prior of bar strength and length = 1?

**The bimodality is in the evaluated χ², not only the emulator.** Best evaluated χ² per 2.5 km/s/kpc bin of Ω_b (15 →
45), in T1 above the overall best (from the 832-point run's posterior log):
- **default:** 44.6, 27.7, 9.5, 7.2, **3.4**, 4.4, 6.3, 4.8, **0.0**, 3.2, 7.5, 17.3;
- **geo20:** 84.6, 48.4, 16.7, 11.6, 5.8, **4.6**, 7.5, 3.9, **0.0**, 3.7, 14.7, 36.4.

The main basin is at 35–37.5, with a second local minimum 3.4–4.6 T1 higher at 25–30, separated by a ridge at 30–32.5.

**Bar priors** (`bar_prior_effect_dr4.py` → `results/bar_prior_effect_dr4_mira.csv`; importance weights on the T1 chain,
and the bar FIXED by sampling the emulator conditioned on S = bar_frac = 1):

| prior | default Ω_b | width | geo20 Ω_b | width | geo20: share with Ω_b < 32 |
|---|---|---|---|---|---|
| none | 31.99 (26.24–36.81) | 33.0% | 35.20 (27.50–36.78) | 26.4% | 0.34 |
| bar_frac N(1, 0.1) | 35.50 (31.14–37.29) | 17.3% | 35.87 (34.56–36.92) | 6.6% | 0.05 |
| S N(1, 0.1) | 29.87 (26.35–36.29) | 33.3% | 29.48 (27.32–36.27) | 30.4% | 0.71 |
| both N(1, 0.1) (ESS 0.15 / 0.08) | 32.26 (29.47–36.91) | 23.1% | 32.36 (29.77–36.80) | 21.7% | 0.45 |
| both N(1, 0.05) (ESS 0.03 / 0.01) | 32.06 (29.55–35.64) | 19.0% | 31.37 (30.02–32.86) | 9.0% | 0.66 |
| **FIXED S = bar_frac = 1** | **32.31 (30.16–36.26)** | **18.9%** | **31.22 (29.97–32.67)** | **8.6%** | 0.71 |

- **With the published Sormani+22 bar, Ω_b ≈ 31–32 km/s/kpc.** On geo20, 31.22 (29.97–32.67). The conditional sampling
  and the N(1, 0.05) weighting agree (31.22 vs 31.37).
- **The bar length selects the mode.** Fixing bar_frac alone gives the fast mode with a longer bar (S 1.24–1.35; Ω_b
  35.5–35.9). Fixing S alone gives the slow mode with a weak bar (bar_frac 0.74–0.80; Ω_b 29.5–29.9).

**Running:**
- `bimodality_spatial_origin.py --case dr4_mira_lmcw_s22 --split 32 --second low`. Its emulator maxima are separate
  interior maxima: main Ω 36.35, φ 22.3, S 1.274, f 1.120 (log L −0.96); second Ω 25.71, φ 22.9, S 1.217, f 0.436
  (−1.64). 12 replicates each are being integrated.
- `run_dr4_mira_grids.sh`, the other 8 grids. The first pass lost the five linear grids to an empty-array bug under
  set -u (fixed with `${SCHARG[@]+...}`); a second pass for those five is queued. The `_r0.3_z2` grid is skipped: here
  it is identical to the default (N 680, χ² 1015.3 in both).


## 2026-12-04 (morning) — DR4 Miras: where the two Ω_b modes come from (direct replicates): the fast mode wins via ⟨v_φ⟩ at 2–3.5 kpc

**Test:** `bimodality_spatial_origin.py --case dr4_mira_lmcw_s22 --split 32 --second low --n-rep 12` →
`results/bimodality_origin_dr4_mira_lmcw_s22.{json,npz}`; figure `figures/bimodality_spatial_origin_dr4_mira_lmcw_s22.png`
(`plot_bimodality_spatial_origin.py`).
- **The points:** the emulator maxima in each window, both interior (separate maxima):
  - fast: Ω_b 36.35, φ_b 22.3, S 1.274, bar_frac 1.120;
  - slow: Ω_b 25.71, φ_b 22.9, S 1.217, bar_frac 0.436.
- **The comparison:** 12 replicate integrations at each point (the point plus 11 tiny perturbations), scored as the
  pipeline. Δ = χ²(slow) − χ²(fast) over the blocks valid in every run; positive means the data prefer the fast
  mode.

| grid | Δχ² (slow − fast) | in T1 |
|---|---|---|
| default | +76.1 ± 10.0 | +3.18 |
| geo20 \|z\| < 2 | +70.7 ± 4.7 | +6.84 |
| geo20, \|z\| 0–1 and 1–2 | +56.6 ± 6.6 | +3.49 |

- **The fast mode is the better fit on every grid** (7–15 standard errors), consistent with the evaluated-χ² basins
  (3.4 / 4.6 T1).
- **By radius** (default |z| 0–1 / 1–2; geo20 |z| < 2):

  | R [kpc] | default \|z\| 0–1 | default \|z\| 1–2 | geo20 \|z\| < 2 |
  |---|---|---|---|
  | 0–1 | −0.3 ± 0.8 | −2.4 ± 1.4 | −5.5 ± 1.4 |
  | 1–2 | +4.1 ± 1.2 | +2.8 ± 1.6 | +3.3 ± 1.3 |
  | 2–3 | +37.8 ± 2.4 | +2.1 ± 2.2 | +28.1 ± 1.8 |
  | 3–4 | +20.0 ± 1.8 | +10.5 ± 5.1 | +23.3 ± 2.7 |
  | 4–6 | −4.3 ± 5.9 | +5.6 ± 5.4 | +21.3 ± 2.9 |

  The midplane at 2–3.5 kpc carries the fast mode. The slow mode is helped only by the inner kpc (−5.5 ± 1.4, geo20),
  a narrow midplane ring at ~3.9–4.2 kpc (default) and ~1.5–1.7 kpc (two-layer grid).
- **By field** (default / geo20 / two-layer):
  - ⟨v_φ⟩ m0,2,4: +71.9 / +61.8 / +60.7 (fast);
  - ⟨v_R⟩ m2,4: −17.3 / +13.8 / −3.9;
  - σ_R² m2,4: +18.8 / +13.1 / +9.8;
  - σ_φ² m2,4: +2.7 / −18.0 / −10.0.

  So ⟨v_φ⟩ decides for the fast bar; the slow mode's support is the ⟨v_R⟩ quadrupole (default grid) and the σ_φ²
  quadrupole (geo20).
- **Compared with OSARG in Sormani+22** (2026-11-25), the field roles are reversed. There, ⟨v_R⟩ m2,4 at 3–5 kpc favoured
  the fast/strong bar and ⟨v_φ⟩ and R 1–2 kpc the slower main peak. Hypothesis, untested: the different tracer
  (age and kinematics) or the distance systematics of the two samples.


## 2026-12-04 (morning) — DR4 Miras: why a longer bar than Sormani+22? The bar's m = 2 velocity imprint reaches R ≈ 3.5 kpc in the data

**User:** we favour a bar longer than Sormani+22, against the literature trend for shorter bars; why, and what is the
signal?

**Test:** `bar_length_signal_dr4.py --n-rep 8` → `results/bar_length_signal_dr4_mira.{csv,json}`,
`figures/dr4_mira_bar_length_signal.png`. S stretches the Sormani+22 bar in length; S = 1 is the published bar.

**1. S scan** at fixed (Ω_b, φ_b, bar_frac):
- **FAST** (36.35, 22.3, 1.12): χ² default / geo20 =
  - S 0.8: 1370 / 849;
  - S 1.0: 1143 / 677;
  - **S 1.274: 1025 / 529** (minimum);
  - S 1.6: 1101 / 592.
- **S22** (31.22, 23.1, 1.0): χ² =
  - S 0.9: 1136 / 628;
  - **S 1.0: 1132 / 628** (minimum);
  - S 1.274: 1365 / 807;
  - S 1.6: 1372 / 800.
- **The preferred S depends on Ω_b:** long (≈ 1.27) at the fast pattern speed, ≈ 0.9–1.0 at 31.
- The fast and long solution is the better of the two: by 107 in χ² on the default grid (4.5 T1) and 99 on geo20 (9.6 T1).
- So the long bar is part of the fast-bar solution (S and Ω_b rise together, like bar_frac and Ω_b), not an independent
  measurement.

**2. Replicates at FAST,** Δχ² = χ²(S 1.0) − χ²(S 1.274), 8 runs each; positive means the longer bar is preferred:
- **default: +119.5 ± 10.0.**
  - By R: 0–1 −0.5 ± 1.8, 1–2 +22.8 ± 2.2, 2–3 +66.9 ± 3.0, 3–4 +62.8 ± 2.7, 4–6 −32.4 ± 8.0.
  - By field: ⟨v_φ⟩ m0,2,4 +113.7 ± 5.6, ⟨v_R⟩ m2,4 −3.2 ± 4.3, σ_R² −9.9 ± 6.2, σ_φ² +18.9 ± 3.0.
- **geo20: +131.1 ± 8.2.**
  - By R: +4.1 ± 1.3, +17.1 ± 1.7, +45.2 ± 2.1, +64.9 ± 3.5, −0.3 ± 4.3.
  - By field: ⟨v_φ⟩ +97.1 ± 3.7, ⟨v_R⟩ +13.4 ± 2.5, σ_R² +8.0 ± 3.8, σ_φ² +12.5 ± 2.6.

**3. The signal** (geo20 Fourier profiles, figure bottom row):
- **The data's bar imprint extends to R ≈ 3–3.5 kpc.** ⟨v_φ⟩ m = 2 is 15–21 km/s out to 3.2 kpc; ⟨v_R⟩ m = 2 is
  23–27 km/s at 2.7–3.2 kpc and 17 km/s at 3.9 kpc.
- **The S = 1 bar at Ω_b 36 fades beyond ~2 kpc** (≈ 8 and ≈ 14 km/s at 3.2 kpc). S 1.274 carries the imprint to
  ~3.5 kpc.
- **⟨v_φ⟩ m = 0 (the tracers' rotation) is the same for every S**, so the preference comes from the m = 2 imprint.
- ~~**Beyond ~5 kpc** the data's ⟨v_R⟩ m = 2 falls to ~5 km/s, below the long bar's ~10. That is the default grid's
  4–6 kpc preference for a shorter bar.~~ **CORRECTED (2026-12-04, catch-up check).** The figure showed rings to
  7.75 kpc, but only R < 6 is in the χ². Within the fitted range the statement rests on ONE ring (5.51 kpc): data
  5.9 ± 1.3 km/s against 10.3 (S 1.274) and 7.0 (S 1). The attribution of the default grid's 4–6 kpc −32.4 ± 8.0 to
  this is WITHDRAWN: that band was not split by field, and on geo20 the same band is −0.3 ± 4.3. Hypothesis, untested.
- **At the S22 setting** ⟨v_R⟩ still prefers S ≈ 1.3–1.4, but ⟨v_φ⟩ prefers ≈ 0.9.

**Hypotheses, untested:**
1. A slower pattern speed (corotation further out) extends the bar's kinematic imprint for a fixed bar length, so a
   faster pattern needs a longer bar. This would explain the S–Ω_b correlation.
2. Under-modelled distance smearing (a single σ_DM of 12.3% against per-star errors up to ~19% at long periods)
   pushes the observed imprint outward. Test: re-score S 1.0 vs 1.274 with larger or per-star σ, or without
   log P > 2.6.
3. S stretches the whole Sormani+22 model bar, so "27% longer" is not a dynamical bar length comparable to the
   3.5–4 kpc literature values. Bar-attached spiral arms could extend the real imprint (Hilmi+20, Vislosky+24).


## 2026-12-04 (morning) — Catch-up check of today's two DR4 figures: units, unfitted rings and labels corrected

**User (after compaction):** re-read everything and check the figures just made for earlier mistakes and for a style
different from the previous plots.

**`figures/dr4_mira_bar_length_signal.png`** (`bar_length_signal_dr4.py`):
- **Units:** the χ²(S) row was in raw Δχ²; the earlier scan figure
  (`figures/extreme_bar_strength_test_osarg_and_mock.png`) is in Δχ² / T1. It is now Δχ² / T1, with each grid's T1
  from `results/chi2_jitter_per_grid_dr4_mira_lmcw_s22.csv`: default 23.95, geo20 |z| < 2 10.33.
- **Unfitted rings:** the profile panels drew rings to 7.75 kpc, which are not in the χ². R > 6 kpc is now shaded and
  labelled.
- **Layout:** the panel titles overlapped and are now two lines; the legends no longer cover the R < 1 kpc data.
- **Reproducibility:** the four profile libraries were not saved. They were recomputed with `--profiles-only` and are
  identical to the first run (e.g. S 1.274, ⟨v_R⟩ m = 2 at 3.22 kpc: 18.1 km/s both times). They are saved in
  `results/bar_length_signal_dr4_mira_profiles.npz`; `--plot-only` redraws from the csv and npz.
- **The numbers behind the profile panels** (geo20, fast-mode setting; amplitudes in km/s):

  | R [kpc] | data ⟨v_R⟩ m2 | S 0.8 | S 1.0 | S 1.274 | S 1.6 | data ⟨v_φ⟩ m2 | S 0.8 | S 1.0 | S 1.274 | S 1.6 |
  |---|---|---|---|---|---|---|---|---|---|---|
  | 2.25 | 24.0 ± 2.9 | 18.1 | 20.3 | 22.8 | 24.1 | 20.7 ± 2.9 | 13.5 | 14.7 | 16.2 | 17.8 |
  | 2.69 | 26.5 ± 2.5 | 14.4 | 17.7 | 20.5 | 22.6 | 19.0 ± 2.3 | 10.8 | 11.5 | 15.3 | 15.8 |
  | 3.22 | 23.5 ± 2.2 | 11.5 | 14.2 | 18.1 | 20.2 | 14.9 ± 1.9 | 6.5 | 8.2 | 11.6 | 11.9 |
  | 3.85 | 16.9 ± 1.8 | 9.3 | 11.3 | 15.5 | 18.3 | 6.8 ± 1.7 | 3.3 | 4.9 | 7.2 | 9.3 |
  | 4.61 | 11.4 ± 1.6 | 7.4 | 8.9 | 10.8 | 15.1 | 4.0 ± 1.3 | 2.3 | 5.5 | 6.1 | 7.3 |
  | 5.51 | 5.9 ± 1.3 | 6.5 | 7.0 | 10.3 | 13.9 | 4.9 ± 1.2 | 3.1 | 5.0 | 6.3 | 4.8 |

  The previous entry's claims about 2–3.9 kpc stand. Its "beyond ~5 kpc" sentence is corrected there.

**`figures/bimodality_spatial_origin_dr4_mira_lmcw_s22.png`** (`plot_bimodality_spatial_origin.py`):
- **Title:** it showed the internal case code and now reads "Gaia DR4 Miras (LMC W-0.686 distances) in Sormani+22".
- **Colour bar:** "blue: the data prefer the first point" was ambiguous. It now reads: Δχ² per block =
  χ²(first-named point) − χ²(second-named point); blue means the data prefer the first-named point (the second mode).
- Redrawn from the saved results; no number changed.


## 2026-12-04 (late morning) — Corner plots labelled √(2N): the posteriors are at T1, but a √(2N) emulator step was still in the chain (removed)

**User:** the corner plots still say √(2N); we use T1 (or T2). Did I confuse the pipeline or only the annotation?

**The posteriors are at T1.**
- `compare_grid_strategies.py:80-83` fits the emulator on y = −(χ² − χ²_min)/(2·T1).
- Every DR4 number quoted so far comes from that path, as do the corner plots in
  `figures/corner_plots_by_grid/gaia_dr4_mira_lmcw0686_sormani22/` (headed "… T1", with T1 10.3 / 24.0).

**The √(2N) figures came from `test1_gp_emulator.py`.** It was still a step of `run_dr4_mira_sormani22.sh`,
`run_dr4_mira_refine.sh` and `run_dr4_mira_grids.sh`. It fits the same design on logLs = −χ²/(2√(2N)) and saved
`figures/gaia_dr4_mira_lmcw0686_sormani22_emulator_{corner,slices,loo}_logLs_*.png`. Those labels were correct, but
these are not our posteriors, and they differ:

| grid | N | T1 | √(2N) | Ω_b at T1 (reported) | Ω_b at √(2N) (those figures) |
|---|---|---|---|---|---|
| default | 680 | 24.0 | 36.9 | 31.99 (26.24–36.81) | 30.71 (25.73–36.27) |
| geo20 \|z\| < 2 | 340 | 10.3 | 26.1 | 35.20 (27.50–36.78) | 31.06 (25.59–36.59) |

**Fixes:**
- **Removed:** the step is gone from `run_dr4_mira_grids.sh`.
- **Moved:** the 15 DR4 √(2N) figures (never committed) are out of the repo, in
  `~/mira_dr4_runs/removed_sqrt2N_emulator_figures/`.
- **Mislabel withdrawn:** the convergence entry's "LOO rms 0.49 / 0.47" came from the √(2N) emulator. They are
  struck through above, and `evaluate_posterior_convergence.py` now labels that column. `emulator_loo_at_T1.py`
  (written now) measures the T1 emulator's leave-one-out error; it was stopped for memory and is queued.
- **Left as they are:** `grid_strategies.csv` keeps the labelled `pipe_Om` (√(2N)) comparison column. The 324 older
  √(2N) emulator figures of the OSARG and mock runs, from before the T1 decision, are untouched (user to decide).

**Also:**
- **First grid pass died at its posterior step**, from a line-38 "syntax error". The cause: I edited
  `run_dr4_mira_grids.sh` while bash was executing it. Its three named-scheme grids (geo32, ilr01, geo20 two layers)
  were re-scored and merged. Rule: never edit a chain script while it runs.
- **Memory (user: "You used too much memory", "Kill some program", "Remember to have a memory guard").**
  - Two re-score chains (6 + 6 workers) plus the LOO job ran beside other sessions' jobs, and swap reached 45.4 of
    48 GB. One DR4 re-score worker holds ~1.25 GB (top MEM).
  - I killed the second grid pass and the LOO job; swap use fell by 7.7 GB. The partly re-scored `_r0.5_z2` (278 of
    832 points) resumes later; 5 stale locks were removed.
  - New `scripts/memory_guard.sh`: a watchdog that pauses (SIGSTOP) my astro312 python jobs below 20% free memory or
    at critical kernel pressure, and resumes them above 35%; plus `wait_for_memory` before workers start, now in
    `run_dr4_mira_grids.sh`.
  - Rule: one re-score chain of ≤ 6 workers at a time.


## 2026-12-04 (late morning) — DR4 Miras without the log P > 2.6 stars (data AND library): Ω_b ≈ 34.5–34.9, the slow mode weaker but still present

**User:** re-score the geometric grid with one |z| layer and a linear-grid version, with the log P > 2.6 Miras removed from
the library and from the kinematic-map target.

**Set-up** (`run_dr4_mira_logp_cut.sh`; no new integration):
- **Mask:** `results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy`, keeping 34,990 of 41,107 stars.
  The 6,117 dropped stars are 10.7% of those at R 0–2 kpc, 13.7% at 2–4, 19.1% at 4–6 and 18.6% at 6–8.
- **What is dropped:** `rescore_empirical_selection.py --keep` removes the same rows from the data (Fourier fit and
  bootstrap covariance, the sfratio target) and from every trajectory. Results are in
  `results/gaia_dr4_mira_lmcw0686_sormani22_logp_le_2p6/`.
- **σ_DM** kept at the run's 0.2664, so only the stars change. The kept stars' median DM_err is 0.2610.
- **T1:** the 41 jitter trajectories at idx 553 re-scored on the sub-sample (`chi2_jitter_per_grid.py --keep`, new
  option); output `results/chi2_jitter_per_grid_dr4_mira_lmcw_s22_logp_le_2p6.csv`. idx 553 is still the best point
  on the linear grid, and on geo20 it is 0.17 T1 from the best (idx 209: Ω 35.93, φ 20.0, S 1.238, f 1.029).
- **Posteriors:** `compare_grid_strategies.py --suffix _logp_le_2p6` (new option). Convergence check with 3 subsets of
  75% (`evaluate_posterior_convergence.py --suffix`).

**Results at T1:**

| sample, grid | T1 | best χ²/N | Ω_b | width | S | bar_frac | share Ω_b < 32 |
|---|---|---|---|---|---|---|---|
| all 41,107, geo20 \|z\| < 2 | 10.3 | 1.64 | 35.20 (27.50–36.78) | 26.4% | 1.28 (1.12–1.45) | 1.02 (0.56–1.17) | 0.34 |
| log P ≤ 2.6, geo20 \|z\| < 2 | 10.9 | 1.56 | 34.45 (27.81–36.38) | 24.9% | 1.37 (1.17–1.61) | 0.96 (0.55–1.15) | 0.29 |
| all 41,107, 0.3 kpc \|z\| < 2 (added 11:12) | 13.2 | 1.63 | 34.65 (26.77–36.78) | 28.9% | 1.24 (1.06–1.44) | 0.96 (0.51–1.17) | 0.39 |
| log P ≤ 2.6, 0.3 kpc \|z\| < 2 | 10.4 | 1.43 | 34.91 (28.46–36.60) | 23.3% | 1.35 (1.16–1.56) | 0.99 (0.62–1.15) | 0.25 |

The full-sample 0.3 kpc |z| < 2 row (run_dr4_mira_grids.sh, GRID_SPECS "0.3,2,2,none", 4 workers) completes the like-for-like
comparison: without the log P > 2.6 stars the Ω_b interval narrows from 28.9% to 23.3%, and the slow mode drops from 39%
to 25% of the posterior.

- **Figures:** `figures/corner_plots_by_grid/gaia_dr4_mira_lmcw0686_sormani22_logp_le_2p6/{06_0.3kpc_rings_one_layer_z2,07_geometric_20_rings_one_layer_z2}.png`
  and `figures/gaia_dr4_mira_lmcw0686_sormani22_logp_le_2p6_pattern_speed_posterior_by_grid.png`.
- **The fit improves** without the long periods: χ²/N 1.64 → 1.56 on geo20.
- **The fast mode still dominates.** The slow mode keeps 25–29% of the posterior, against 34% for the full sample
  on geo20.
- **The best slow/weak evaluated point** (Ω < 32, bar_frac < 0.8) is now closer:
  - geo20: +1.84 T1 (idx 528: Ω 31.59, bar_frac 0.75, S 1.56), against +4.60 T1 for the full sample;
  - linear grid: +3.75 T1.
- **Best χ² per 2.5 km/s/kpc bin of Ω_b,** in T1 above the best (geo20): 59.3 35.2 11.8 7.8 4.2 3.3 1.8 1.0 **0.0**
  3.3 11.5 24.5. The ridge at 30–32.5 that separated the modes in the full sample (7.5 T1) is gone; χ² now falls
  steadily to the minimum at 35–37.5.
- **S moves up** (1.28 → 1.37) and reaches the box's upper edge.

**Convergence:**
- geo20: subset shifts ≤ 0.14 half-widths, widths ×0.95–1.12.
- linear grid: shifts ≤ 0.10, but Ω_b's width is ×0.72 in one subset → NOT CONVERGED by the rule.
- **EDGE on S (high)** on both grids: 9.3% (geo20) and 6.4% (linear) of the chain lie within 0.05 of S = 1.8.
- By the decision rules this calls for a box extension in S (> 1.8) and more points inside the linear grid's
  posterior. Not run (user to decide).


## 2026-12-04 (late morning) — How long is the bar in the best-fit DR4 Mira library (log P ≤ 2.6)? R_half 4.9 kpc in the stacked orbits, 4.4 kpc in the potential

> **CORRECTED (2026-12-04, next entry):** R_half (A2/A0 at half its peak) is NOT the bar length. For the published
> Sormani+22 bar it gives 3.83 kpc, while the bar's own density reaches ~5 kpc: it falls below 50% of the disc at
> 4.85 kpc, and the major/minor contrast is still 1.40 at 5 kpc. A2/A0 is diluted by the disc, which rises steeply
> through R 2–4 kpc. The R_half values below compare models on one scale; they are not literature-comparable bar lengths.

**User:** show the surface density of the integrated Mira library at the best-fit potential; the bar should not be 5.5 kpc
long in that stacked view, right?

**Test:** `plot_library_density_best_fit_dr4.py` → `figures/dr4_mira_best_fit_library_surface_density_and_bar_length.png`,
`results/dr4_mira_best_fit_bar_length.json`.
- **Point:** best evaluated idx 553 (Ω_b 36.24, φ_b 22.1°, S 1.227, bar_frac 1.138). It is the best point on the
  0.3 kpc grid and 0.17 T1 from the best on geo20.
- **Library:** the 34,990 log P ≤ 2.6 stars, stacked over the pipeline's snapshots (t 0.30–1.0 Gyr, 15 per star, the
  float32 grid). Equal weights, no selection weights. |z| < 3.
- **Model:** the trial potential's baryons at the same point, Σ = ∫ρ dz over |z| < 3. Also computed at the published
  bar (S = f = 1) and at the posterior median S 1.37 (f 0.96).
- **Bar length** from the m = 2 profile beyond the A2 peak:
  - R_half: where A2/A0 falls to half its peak;
  - R_phase: where the phase leaves the bar axis by > 10°. Library only; the model's phase is 0 by construction.
- **Errors:** 100 bootstraps over stars.

**Results:**

| | A2/A0 peak (R) | R_half [kpc] | R_phase [kpc] |
|---|---|---|---|
| library, stacked orbits (idx 553) | 0.27 (2.9) | **4.91** (4.72–5.03) | 6.12 (6.12–6.38) |
| model baryons, best fit (S 1.227, f 1.138) | 0.42 (2.1) | **4.36** | — |
| model baryons, published Sormani+22 (S = f = 1) | 0.34 (2.6) | **3.83** | — |
| model baryons, posterior median S 1.37 (f 0.96) | 0.37 (2.1) | **4.77** | — |

- **Corotation** of the best-fit potential is at 6.40 kpc (azimuthally averaged midplane Ω_c = Ω_b), so the model's
  R_half / R_CR = 0.68.
- **The stacked library's bar is longer than the potential's:** 4.9 against 4.4 kpc by the same criterion. In the
  non-axisymmetric map, the bar-aligned overdensity lobes reach |x| ≈ 5–5.5 kpc.
- **Beyond ~5.5 kpc the stacked density is not a clean bar signal.** Median azimuth travelled relative to the bar
  over the library snapshots, by mean R:

  | mean R [kpc] | 0–2 | 2–3 | 3–4 | 4–5 | 5–6 | 6–7 | 7–8 |
  |---|---|---|---|---|---|---|---|
  | median travel [deg] | 613 | 1359 | 968 | 522 | 163 | **34** | 172 |
  | share < 90° | | | | | 43% | **94%** | |

  The 6–7 kpc band holds 7,180 stars.
  - Near corotation, the stars keep the observed sample's footprint: an excess on the Sun's side, y < 0, with the
    Sun at (−7.52, −3.06) in this frame.
  - That footprint turns the m = 2 phase beyond 6 kpc and makes A2 rise again beyond 6.7 kpc. R_phase (6.1 kpc) is
    therefore not a bar length.
- **Hypothesis, untested:** the tracer bar (4.9 kpc) extends beyond the mass bar (4.4 kpc) because orbits between
  the bar end and corotation are still elongated along the bar.


## 2026-12-04 (late morning) — Four-fold symmetrised library for the likelihood and the emulator (log P ≤ 2.6; results in the 15:35 entry)

**User:** apply the symmetry to the library when evaluating log L and the emulator (the four-fold symmetry of the
Schwarzschild modelling in Zhang et al. 2026). No new integration, no new saved data.

**Why:** in the best-fit library the stars near corotation drift only ~34° relative to the bar over the library
snapshots, so the stacked library keeps the observed sample's footprint (previous entry).

**Method** (`rescore_symmetrized.py`):
- **Images:** every saved sample gets three bar-frame images:
  - R_π: (−x, −y, z, −vx, −vy, vz);
  - M_y with time reversal: (x, −y, z, −vx, vy, −vz);
  - M_x with time reversal: (−x, y, z, vx, −vy, −vz).
- **Why they are valid:** the potential is symmetric in x and y (Sormani+22 is triaxial about x), and the
  rotating-frame equations of motion are invariant under these maps. Checked by hand; the map is the same for
  rotating-frame and inertial velocity components, and L_z keeps its sign.
- **One orbit per star:** a star's four images form one symmetrised orbit (60 samples), with τ = mean S over all four,
  as for symmetrised orbits in a Schwarzschild model.
- **Unchanged:** observation from the Sun with K = 10 distance draws, sfratio, data at 27° with the 300-bootstrap
  covariance rotated to the trial φ_b, scheme B. The data are not symmetrised.
- **Efficiency:** the grid-independent part is done once per point, and both grids are fitted from it.
- **Outputs:** per-point χ² only (`~/mira_dr4_runs/<run>/sym4_logp_le_2p6_<idx>.npz`, ~1 kB each); results go to their
  own directory, `results/gaia_dr4_mira_lmcw0686_sormani22_logp_le_2p6_sym4/`.

**Check at idx 553** (`--check 553`):
- **Plain mode reproduces the saved χ² exactly:** 533.0 (geo20) and 484.5 (0.3 kpc).
- **Symmetrised:** 533.0 and 503.1.
  - The equal geo20 value is a coincidence at the 0.01 level (533.037 vs 533.023). With distance-draw seed 12: plain
    528.8 / 491.0, symmetrised 532.5 / 498.0.
  - The coefficients do change (median |Δ| 2.5 and 1.7).
  - The symmetrised χ² scatters less between seeds.
- **Cost:** peak memory 5.0 GB per process (plain 2.0 GB); 18 s per point (plain 4 s).

**Chain** (`run_dr4_mira_sym4.sh`, under the memory gate and watchdog):
- T1 from the 41 jitter trajectories, scored the same way;
- re-scoring of the 832 points with 2 workers (~2 h);
- posteriors at T1, corners and the 3-subset convergence check.


## 2026-12-04 (midday) — Why the published Sormani+22 bar has A2/A0 < 0.2 by R ≈ 3.5 kpc although its long bar reaches ~5 kpc

**User:** Sormani+22 comes from Portail+17, which builds on the Wegg et al. bar with a ~5 kpc half-length; why does
A2/A0 of Sormani+22 fall below 0.2 around 3.6 kpc in my figure?

**Test:** `sormani22_bar_length_components.py` evaluates each analytic component of AGAMA's `example_mw_bar_potential.py`
(the Sormani+22 fit to Portail+17) separately, without the CylSpline. Σ = ∫ρ dz over |z| < 3. Outputs:
`figures/sormani22_bar_length_by_component.png`, `results/sormani22_bar_length_by_component.json`.

- **The analytic total reproduces the CylSpline measurement:** A2/A0 peaks at 0.336 (R 2.55), falls below 0.2 at
  3.50 kpc, R_half 3.83 kpc (CylSpline: 3.83).
- **Components, azimuthal mean Σ [M☉ pc⁻²]:**

  | R [kpc] | X-bar | long bar 1 | long bar 2 | disc |
  |---|---|---|---|---|
  | 2 | 201 | 98 | 0 | 80 |
  | 3 | 39 | 30 | 50 | 139 |
  | 3.5 | 17 | 0.3 | 46 | 152 |
  | 4 | 7 | 0 | 32 | 156 |
  | 4.5 | 3 | 0 | 18 | 153 |
  | 5 | 1 | 0 | 9 | 144 |

  - Long bar 1 is cut sharply at 3.19 kpc (cut-off strength 16.7).
  - Long bar 2 is cut inside 2.2 kpc and carries the bar outwards.
  - The disc has an inner cut-off radius of 4.69 kpc, so it rises from 80 to 156 M☉ pc⁻² between R 2 and 4 kpc, exactly
    where the inner bar parts fade.
- **Along the bar axes:**

  | x [kpc] | 3 | 3.5 | 4 | 4.5 | 5 | 5.5 | 6 |
  |---|---|---|---|---|---|---|---|
  | bar's own major-axis Σ | 629 | 252 | 177 | 107 | 58 | 29 | 14 |
  | total major/minor contrast | 4.73 | 2.50 | 2.09 | 1.69 | 1.40 | 1.21 | 1.11 |

  The bar falls below 50% of the disc at 4.85 kpc and below 10% at 6.1 kpc; the major/minor contrast falls below 1.25 at
  5.4 kpc.
- **So the model bar does extend to ~5 kpc, consistent with the 5 kpc long bar.** A2/A0 of the total Σ measures where
  the bar dominates the surface density. The thin long bar (long bar 2) carries only 6–20% of the disc's azimuthal
  surface density at 4–5 kpc, so A2/A0 drops ~1.3 kpc before the bar ends.
- **Consequence for the previous entry:** R_half (3.83 published, 4.36 best fit, 4.91 stacked library) is a diluted
  measure, not a bar length (corrected there). The ordering between models stands on that one scale.
- **Reference note (to verify):** the ~5 kpc half-length is, as I recall, the long bar of Wegg, Gerhard & Portail
  (2015); Wegg & Gerhard (2013) mapped the inner bulge/bar.


## 2026-12-04 (midday) — DR4 Mira libraries in the Hunter+24 family, in parallel (RUNNING); symmetrised T1 for Sormani+22

**User:** build the library with the Hunter+24 potential in parallel; do we get the same result?

**Run** `gaia_dr4_mira_lmcw0686_hunter24` (`run_dr4_mira_hunter24.sh`, started 11:59):
- **Same as the Sormani+22 DR4 run except the family** (galaxy `mw`, `build_mw_potential.py`): the same 832-point
  design and box (`results/gaia_dr4_mira_lmcw0686_sormani22/design.csv` + `design_box.json`), the same mock (all
  41,107 stars integrated), 50 Myr, sfratio K = 10, scheme B.
- **Family check:** `MW_baryon_axi.ini` is exactly axisymmetric (density max/min over azimuth 1.0000 at R 2, 3, 4 kpc;
  the full file 2.37 / 2.92 / 2.08). Sormani+22 is the same (1.0000; full 3.68 / 3.98 / 2.35).
  `potential_family.check_family` cannot test the MW families (it looks for `baryon_axi.ini`), so this was done
  directly.
- **Search:** 2 workers × 4 threads under the memory gate; the watchdog pattern is `hunter24|dr4_mira_lmcw_h24`.
- **Then, as for Sormani+22:** log P ≤ 2.6, plain library, geo20 and 0.3 kpc with one |z| < 2 layer. Re-score, T1 at
  the sub-sample's best geo20 point (41 jitter integrations; new `--best-idx` option in `chi2_jitter_per_grid.py`),
  posteriors, corners, convergence.
- **Then the symmetrised library** (`rescore_symmetrized.py --best-idx`), started once the Sormani+22 symmetrised run has
  finished.
- New case `dr4_mira_lmcw_h24` in `scan_omega_at_fixed_bar.py`.

**Sormani+22 symmetrised T1** (log P ≤ 2.6, the 41 jitter trajectories at idx 553 scored with the symmetrised library):

| grid | T1 plain | T1 symmetrised | χ² at idx 553, plain → symmetrised |
|---|---|---|---|
| geo20 \|z\| < 2 | 10.91 | **6.02** | 533.0 → 533.0 |
| 0.3 kpc \|z\| < 2 | 10.41 | **7.05** | 484.5 → 503.0 |

The χ² jitter under tiny parameter perturbations falls by 35–45% with the symmetrised library. Its 832-point re-score
has run since 11:25.

## 2026-12-04 — Bar signatures in the energy–angular momentum plane of the N-body

**User:** "To check the bar signature, can you make a E-Lz plot of a N-body simulation, one for density and another coloured by vR?"

**Inputs.**
- **Script:** `scripts/plot_nbody_energy_angular_momentum_bar_signature.py`.
- **Figure:** `figures/nbody_t7_energy_vs_angular_momentum_density_and_mean_vR_whole_galaxy_and_solar_neighbourhood.png`.
- **Data:** the fiducial snapshot t = 7 (6.84 Gyr), all 2,000,000 star particles. E = v²/2 + pot_sim (the simulation's own potential);
  L_z = R v_φ, positive along rotation.
- **Rows:** whole galaxy, and the 54,516 particles within 3 kpc of the Sun's position. **Columns:** density, mean v_R (bins with ≥ 20 particles).
- **Overlays:** the circular-orbit curve from the snapshot's own midplane potential and forces. Its v_c(R_CR) = 223.7 km/s matches
  Ω_b R_CR = 223.6, a consistency check. ILR / CR / OLR (3.40 / 8.60 / 14.74 kpc) are marked on it, plus the constant-Jacobi-energy line
  E_J = E − Ω_b L_z through CR (Ω_b 26.02).

**Results.**
- **Density, whole galaxy: the inner galaxy is bounded by the corotation Jacobi energy.**
  - For 0 < L_z < L_z(ILR) = 806 kpc km/s, 810,102 of 818,310 particles (99.0%) have E_J < E_J(CR).
  - Counts per 0.05 × 10⁵ km²/s² band of E_J − E_J(CR), from −0.30 to +0.30: 48,694, 52,147, 55,448, 59,382, 52,950, 22,281 | 6,277,
    1,429, 352, 99, 37, 10.
  - The upper edge of the distribution in (a) follows the slope-Ω_b line.
  - *Interpretation (standard theory, not tested here):* E_J is conserved in a steadily rotating bar, so stars below the corotation value
    stay inside corotation.
- **Mean v_R:**
  - *Whole galaxy:* about zero, as expected when the quadrants cancel. Particle-weighted rms 5.6 km/s; median per-bin standard error
    5.7 km/s; 2.87% of 3,451 bins exceed 3 SE (chance 0.27%), 14 exceed 5 SE. The coloured speckles lie along the sparse upper edge.
  - *3 kpc local volume:* rms 6.8 km/s; 1.33% of 452 bins exceed 3 SE, none exceeds 5 SE. No clear v_R ridge at this binning.
- **Open (not done):** E_J instead of E on the y-axis (bar-related features would then run horizontally); v_R in one quadrant of the bar
  rather than all azimuths.
- **Whole galaxy only (user: "Draw for the whole galaxy, not only the solar neighbourhood"):** `--whole-galaxy-only` →
  `figures/nbody_t7_energy_vs_angular_momentum_density_and_mean_vR_whole_galaxy.png`. Same numbers as the whole-galaxy row above.

## 2026-12-04 — N-body E–L_z plane weighted towards nearby stars; the bar's placement relative to the Sun

**User:** "What if you add a weight according to the heliocentric distances that favours the closer stars? For both density and vR map";
"Place the bar similar as to the MW vs Sun."

**Inputs.**
- **Script:** `scripts/plot_nbody_energy_angular_momentum_bar_signature.py --weight inverse_square --d-soft 1`.
- **Figure:** `figures/nbody_t7_energy_vs_angular_momentum_density_and_mean_vR_whole_galaxy_weighted_by_inverse_square_heliocentric_distance_dsoft1kpc.png`.

**Bar placement**, measured from the particles (m = 2 phase of the surface density, R 1–4 kpc):
- The axis is at φ = −26.8°, 26.8° from the Sun–GC line. The near end (x < 0) is at median y = +0.86 kpc, i.e. at l > 0. This is already
  the Milky Way geometry (the frame was built so).
- **Difference from the MW:** the Sun is just inside corotation (R0/R_CR = 8.12/8.60 = 0.94). Literature pattern speeds of ≈ 35–41 km/s/kpc put
  the MW's corotation at ≈ 5.5–7 kpc, with the Sun outside it.
- **Not done:** a rescaled snapshot with a MW-like R0/R_CR; it would also shorten the bar, e.g. to 3.8 kpc for CR at 6.5 kpc.

**Weight:** w = 1/(d² + 1 kpc²), normalised to mean 1. Weight share against particle share at d 0–2 / 2–5 / 5–8 / 8–12 / > 12 kpc:
20.1 / 24.4 / 27.4 / 23.6 / 4.5% against 1.2 / 6.7 / 28.0 / 42.0 / 22.1%.

**Results** (unweighted values in brackets):
- **Density:** the corotation Jacobi-energy edge is unchanged. 98.53% of the weight at 0 < L_z < L_z(ILR) lies below E_J(CR) (99.0%).
- **Weighted mean v_R:**
  - rms 7.7 km/s (5.6); bin 2–98% range −44.9 to +42.9 (−26.5 to +25.6);
  - bins > 3 SE 3.01% (2.87%), > 5 SE 24 (14) of 3,451.
- The added structure is alternating red/blue bands **above** the corotation E_J line (L_z ≈ 1,500–2,700, upper envelope). Below the line,
  in the bulk of the bar region, ⟨v_R⟩ stays ≈ 0.

## 2026-12-04 — Why ⟨v_R⟩ of the inner bar population is ~0 in the E–L_z plane, and what distance errors and strong distance weights do

**User:**
- "Why the inner low energy part are still so phase mixed. Won't we expect some radial velocity feature as the inner galaxy show the
  quadrupole vR feature and we have a distance error and selection effect that could cause some non-phase mixed vR signature at the inner
  disk?"
- Then: "Apply a stronger distance weights to further check."

**Inputs.**
- **Script:** `scripts/test_nbody_energy_angular_momentum_vR_cancellation_and_distance_errors.py [--power p]`.
- **Model:** N-body t = 7, 2M star particles. E from the AGAMA expansion `mock/nbody_potential/Nbody_full.ini` (against pot_sim: median
  −255, robust sd 612 (km/s)²), so that Φ can be evaluated at observed positions.
- **Weights:** (d² + 1 kpc²)^−p.
- **Error case:** distance modulus scattered by 0.27 mag (the Mira catalogue median dm_err), everything recomputed from (l, b, μ, v_los).
- **Figures:** `figures/nbody_t7_energy_vs_angular_momentum_weighted_mean_vR_true_vs_mira_distance_errors{,_weight_power2,_weight_power4}.png`
  (p = 1, 2, 4; true phase space top, errors bottom).

**1. The inner population is not phase mixed; it cancels.**
- **Population:** 0 < L_z < 804, E_J < E_J(CR): 810,264 particles.
- **Bar-frame quadrant means** (bar axis −26.8°): +11.32, −9.27, +8.91, −10.75 km/s (± 0.34), the quadrupole.
- **All four quadrants share the same (E, L_z):** unweighted mean +0.03 ± 0.17.
- *Theory (not tested):* a steady bar is symmetric under reflection about its major axis plus time reversal, which keeps E and L_z and
  flips v_R.

**2. Weighting towards the Sun barely breaks the cancellation.**
- The near side holds one positive and one negative quadrant.
- **Weighted mean v_R:** p = 1: +0.37 ± 0.18; p = 2: +1.02 ± 0.33; p = 4: +0.58 ± 3.12.
- **Stronger weights move to the inner orbits' outer ends**, not to the bar:

| p | weighted median R | N_eff | weighted mean v_R |
|---|---|---|---|
| 0 | 1.31 kpc | 809,992 | +0.05 |
| 1 | 1.43 kpc | 653,458 | +0.39 |
| 2 | 1.98 kpc | 171,595 | +1.07 |
| 4 | 5.18 kpc | 640 | +0.93 |

- There, in the dominant quadrant, v_R ≈ 0: unweighted +9.4, +10.8, +8.9, +4.8, +0.1, −0.9 km/s at R 0–1 … 5–6 kpc. At p = 4, 98.7% of all
  the weight is within 2 kpc of the Sun.
- **E–L_z bins below the CR E_J line, inside L_z(CR):** > 3 SE in 2.52 / 2.37 / 0.89% of bins (p = 1 / 2 / 4; chance 0.27%), median |⟨v_R⟩|
  2.6–3.0 km/s.

**3. Distance errors do make a coherent v_R signature, but above the corotation E_J line, not in the low-energy part.**
- **Inner population, error case:** weighted mean −0.40 ± 0.18 (p = 1), +0.26 ± 0.31 (p = 2), +1.01 ± 2.74 (p = 4).
- **Well above the line** (E_J > E_J(CR) + 0.15 × 10⁵), nearly empty in the true phase space (128 and 647 particles):

| region (error case, p = 1) | particles | weighted mean v_R | truly inner bar population | d_obs > d | seen beyond GC | true → observed median R |
|---|---|---|---|---|---|---|
| L_z < 300 | 16,423 | −28.2 ± 2.8 | 57% | 82% | 82% | 0.45 → 1.75 kpc |
| 300 < L_z < 1500 | 26,046 | +40.2 ± 2.2 | 76% | 84% | 88% | 0.92 → 2.60 kpc |

- **Persistence:** the L_z < 300 block survives stronger weights (−29.4 ± 4.0 at p = 2, −32.3 ± 9.6 at p = 4). The other block becomes noise
  (+11.6 ± 22.9, −45.5 ± 59.5), being mostly far-side stars.
- *Hypothesis, untested:* the overestimated distance inflates the proper-motion velocity, which is dominated by the solar reflex, so the
  stars gain a large spurious E; the sign of the spurious v_R depends on the side of the Sun–GC line.
- **Implication for the Miras (12% errors):** a coherent v_R pattern at low L_z and high E in their E–L_z plane is expected as an artefact.


## 2026-12-04 (15:35) — Symmetrised library, Sormani+22, log P ≤ 2.6: Ω_b ≈ 34.9 on both grids, converged; still bimodal

`run_dr4_mira_sym4.sh` finished at 15:35 (re-score 11:25 → 15:26, 2 workers; peak RSS 5.6 GB each).
- **Results:** `results/gaia_dr4_mira_lmcw0686_sormani22_logp_le_2p6_sym4/`.
- **Figures:** `figures/corner_plots_by_grid/gaia_dr4_mira_lmcw0686_sormani22_logp_le_2p6_sym4/{06_0.3kpc_rings_one_layer_z2,07_geometric_20_rings_one_layer_z2}.png`
  and `figures/gaia_dr4_mira_lmcw0686_sormani22_logp_le_2p6_sym4_pattern_speed_posterior_by_grid.png`.

| library, grid | T1 | best χ²/N | Ω_b | width | S | bar_frac | share Ω_b < 32 | slow/weak best point |
|---|---|---|---|---|---|---|---|---|
| plain, geo20 | 10.91 | 1.562 | 34.45 (27.81–36.38) | 24.9% | 1.37 (1.17–1.61) | 0.96 (0.55–1.15) | 0.29 | +1.84 T1 |
| **symmetrised, geo20** | **6.02** | 1.557 | **34.92 (27.96–36.25)** | 23.8% | 1.38 (1.21–1.54) | 1.00 (0.55–1.12) | 0.29 | +4.16 T1 (idx 35: Ω 29.7, f 0.69) |
| plain, 0.3 kpc | 10.41 | 1.425 | 34.91 (28.46–36.60) | 23.3% | 1.35 (1.16–1.56) | 0.99 (0.62–1.15) | 0.25 | +3.75 T1 |
| **symmetrised, 0.3 kpc** | **7.05** | 1.456 | **34.97 (27.75–36.23)** | 24.3% | 1.34 (1.15–1.51) | 0.99 (0.55–1.12) | 0.30 | +5.23 T1 (idx 581: Ω 25.7, f 0.44) |

- **Best points:** idx 548 (Ω 35.2, S 1.42, bar_frac 1.10) on geo20 and idx 459 (Ω 35.6, S 1.31, bar_frac 1.09) on the
  0.3 kpc grid.
- **Best χ² per 2.5 km/s/kpc bin of Ω_b,** in T1 above the best, Ω 15 → 45:
  - geo20: 113.0 68.4 21.1 10.0 5.3 **4.2** 6.6 1.6 **0.0** 9.6 20.2 42.6;
  - 0.3 kpc: 99.5 57.5 18.5 9.5 5.2 **5.3** 7.2 1.5 **0.0** 8.3 17.0 36.7.

  The ridge at 30–32.5 that separates the two basins is back (6.6 / 7.2 T1).
- **Convergence** (3 subsets of 75%):
  - geo20: Ω_b shifts ≤ 0.04 half-widths, widths ×0.99–1.12; 0.3 kpc: ≤ 0.06, ×0.94–1.03.
  - No S edge any more (5% / 3% of the chain within 0.05 of S = 1.8, below the rule). φ_b at 20° is reported only
    (6.5%).
- **What changed:**
  - **T1:** smaller by 35–45%.
  - **Basin gap:** the slow/weak basin is now 4.2–5.2 T1 behind (plain 1.8–3.8), in units of the new, smaller T1.
  - **S:** no longer at the box edge.
- **What did not change:**
  - Ω_b's median and width (34.9, ~24%);
  - the slow mode's share (0.29–0.30): both basins sharpen together, and the slow one keeps its larger volume in
    (bar_frac, S).
- **So the symmetrisation removes the footprint noise but not the bimodality.**


## 2026-12-04 (22:03) — Hunter+24 vs Sormani+22, DR4 Miras log P ≤ 2.6, plain library: NOT the same result

**Run:** `run_dr4_mira_hunter24.sh`.
- **Search:** 832/832 points, 11:59 → 21:20 (9.35 h; it shared the CPU with the Sormani+22 symmetrised run and was paused
  by the memory guard).
- **Restarts:** the chain stopped twice on my best-point one-liner (a missing `]`, then one `)` too many). It was fixed
  and the exact line tested through bash.
- **T1 at idx 175** (the sub-sample's best on geo20): 12.73 (geo20), 13.99 (0.3 kpc).
- **Outputs:** `results/gaia_dr4_mira_lmcw0686_hunter24_logp_le_2p6/`, figures
  `figures/corner_plots_by_grid/gaia_dr4_mira_lmcw0686_hunter24_logp_le_2p6/{06_0.3kpc_rings_one_layer_z2,07_geometric_20_rings_one_layer_z2}.png`.

| family, grid | T1 | best χ² (χ²/N) | Ω_b | width | S | bar_frac | share Ω_b < 32 | best evaluated point |
|---|---|---|---|---|---|---|---|---|
| Sormani+22, geo20 | 10.91 | 531.2 (1.562) | 34.45 (27.81–36.38) | 24.9% | 1.37 | 0.96 (0.55–1.15) | 0.29 | idx 209: Ω 35.93, φ 20.0, S 1.24, f 1.03 |
| **Hunter+24, geo20** | 12.73 | **478.0 (1.406)** | **25.49 (22.87–32.73)** | 38.7% | 1.20 | 0.58 (0.34–1.07) | **0.79** | idx 175: Ω 31.84, φ 21.8, S 1.29, f 0.93 |
| Sormani+22, 0.3 kpc | 10.41 | 484.5 (1.425) | 34.91 (28.46–36.60) | 23.3% | 1.35 | 0.99 (0.62–1.15) | 0.25 | idx 553: Ω 36.24, φ 22.1, S 1.23, f 1.14 |
| **Hunter+24, 0.3 kpc** | 13.99 | **449.8 (1.323)** | **25.06 (22.75–31.97)** | 36.8% | 1.17 | 0.56 (0.33–1.00) | **0.84** | idx 460: Ω 33.78, φ 25.4, S 1.09, f 1.08 |

- **Hunter+24 fits the same data better.** The data vector and covariance are identical (same stars, same grid), so the
  χ² compare directly: Δχ² = −53.2 (geo20) and −34.7 (0.3 kpc) in favour of Hunter+24, i.e. 4.2–4.9 and 2.5–3.3 T1.
- **The same Ω_b–bar_frac ridge, weighted differently.**
  - Hunter+24's best evaluated points sit at Ω_b 31.8–33.8 with bar_frac ≈ 1. The fast region (Ω 34–38) is 2.4–3.5 T1
    worse.
  - Its χ² is nearly flat from Ω 20 to 35. Best per 2.5 km/s/kpc bin, geo20, in T1: 38.6 12.9 2.3 1.3 1.8 2.5 **0.0** 0.7
    4.0 4.9 14.0 28.0.
  - So the posterior mass (79–84%) goes to the large-volume slow/weak mode: Ω_b ≈ 23–25, bar_frac ≈ 0.3–0.5, close to
    the box's lower edge of 0.25.
  - Sormani+22 puts its minimum at 35–37.5, with the slow basin 1.8–3.8 T1 higher.
- **Convergence (Hunter+24):** no trigger fired (0.3 kpc: subset shifts ≤ 0.13 half-widths, widths ×0.96–1.13).
- **Symmetrised Hunter+24 (running):** T1 5.76 (geo20) and 8.98 (0.3 kpc) at idx 175; re-score started 22:16, expected
  ~02:00.


## 2026-12-04 (night) — Is the slow/weak-bar mode physical? The Miras' own orbits cannot hold their bar in it

> **CORRECTED (2026-12-05):** the "stacked" column below compared UNSMEARED orbits with the observed Miras, whose 12%
> distance errors smear the bulge along the line of sight (≈20–25° from the bar axis) and add bar-aligned m = 2. Observed
> the same way (`selection.observed_library`, K = 3), the orbits keep 86–94% of the bar at the strong-bar points (not
> 76–84%) and 65–74% in the weak modes (not 55–68%). The ordering and the conclusion stand; the numbers are in the
> 2026-12-05 table entry.

**User:** the bimodality keeps appearing and Hunter+24 prefers a slow pattern with a ridiculously weak bar; is that
physical? Do the stacked Mira orbits support a weak bar?

**Why the likelihood allows it:** the sfratio weights reshape the library to the observed (l, b, d) distribution cell by
cell. So the χ² uses only the kinematics and never asks whether the potential holds the Miras' spatial bar.

**Test** (`stacked_orbit_bar_by_mode.py` → `figures/dr4_mira_stacked_orbit_bar_strength_by_mode.png`,
`results/dr4_mira_stacked_orbit_bar_strength_by_mode.json`):
- **The steady-state density check:** the library orbits start at the observed Miras (t = 0, in the trial bar frame),
  so in a steady state the stacked orbits (t 0.30–1.0 Gyr) must keep the same bar.
- **Measure:** bar-aligned A2/A0 = Σcos 2φ / N in 0.25 kpc rings, positions four-fold symmetrised, |z| < 3,
  log P ≤ 2.6.

| point (geo20 χ² above best) | Ω_b | bar_frac | observed Miras, t = 0 | stacked orbits | stacked / t = 0 | potential's baryons |
|---|---|---|---|---|---|---|
| Sormani+22 fast, idx 209 (0) | 35.9 | 1.03 | 0.281 | 0.235 | **0.84** | 0.322 |
| Sormani+22 slow, idx 762 (+4.2 T1) | 26.0 | 0.42 | 0.263 | 0.163 | **0.62** | 0.125 |
| Hunter+24 best, idx 175 (0) | 31.8 | 0.93 | 0.275 | 0.215 | **0.78** | 0.208 |
| Hunter+24 fast, idx 515 (+3.5 T1) | 34.2 | 0.97 | 0.279 | 0.212 | **0.76** | 0.214 |
| Hunter+24 slow, idx 821 (+1.4 T1) | 22.7 | 0.27 | 0.259 | 0.143 | **0.55** | 0.060 |

(The A2/A0 values are means over the 1–4 kpc rings.)

- **The slow/weak modes cannot hold the Miras' bar.** Their orbits lose 38–45% of the observed bar-aligned m = 2,
  against 16–24% for the strong-bar points. In the maps the bar lobes fade.
- **In the Hunter+24 slow mode the tracers' bar would be ~4× the potential's own** (0.26 observed vs 0.06).
- **The observed m = 2 is the bar, not a line-of-sight artefact.** Its unsymmetrised t = 0 phase, in the frame of idx
  209 (φ_b 20°), is +7° to +17° at R 0.6–3.4 kpc and +21–24° at 4–5 kpc; the Sun–GC line would be at −20°.
- **No point keeps 100%.** Even the best loses 16–22%. Hypothesis, untested: selection structure in the t = 0
  positions, and the remaining mismatch of the potential.
- **Hypothesis, untested:** the slow mode fits the kinematics only because the selection weights put back the
  density that its weak bar cannot hold. A stationarity term in the likelihood (stacked vs t = 0 bar-aligned m = 2,
  bootstrap errors) would test and penalise this. It needs no new integration. Proposed, not run (user to decide).


## 2026-12-05 (00:59) — Hunter+24, symmetrised library, log P ≤ 2.6: Ω_b ≈ 26.6, the slow/weak mode dominates; geo20 not converged

`run_dr4_mira_hunter24.sh` finished at 00:59.
- **Run:** symmetrised re-score 22:16 → ~00:45, 2 workers; the memory guard paused it twice for a few minutes at
  critical pressure.
- **Outputs:** `results/gaia_dr4_mira_lmcw0686_hunter24_logp_le_2p6_sym4/`,
  `figures/corner_plots_by_grid/gaia_dr4_mira_lmcw0686_hunter24_logp_le_2p6_sym4/`.

| Hunter+24, library, grid | T1 | best χ² (χ²/N) | Ω_b | width | S | bar_frac | share Ω_b < 32 | best evaluated point |
|---|---|---|---|---|---|---|---|---|
| plain, geo20 | 12.73 | 478.0 (1.406) | 25.49 (22.87–32.73) | 38.7% | 1.20 | 0.58 (0.34–1.07) | 0.79 | idx 175: Ω 31.8, f 0.93 |
| **symmetrised, geo20** | **5.76** | 476.7 (1.402) | **26.58 (24.24–30.65)** | 24.1% | 1.19 | 0.64 (0.45–0.92) | 0.88 | **idx 68: Ω 25.8, φ 26.2, S 1.16, f 0.57** |
| plain, 0.3 kpc | 13.99 | 449.8 (1.323) | 25.06 (22.75–31.97) | 36.8% | 1.17 | 0.56 (0.33–1.00) | 0.84 | idx 460: Ω 33.8, f 1.08 |
| **symmetrised, 0.3 kpc** | **8.98** | 436.0 (1.282) | **26.56 (23.84–32.11)** | 31.1% | 1.16 | 0.67 (0.42–1.02) | 0.83 | idx 531: Ω 33.85, φ 22.9, S 1.07, f 1.12 |

- **Best χ² per 2.5 km/s/kpc bin of Ω_b** (symmetrised geo20, T1 above the best): 81.3 30.4 3.9 0.9 **0.0** 3.3 0.6
  0.5 5.8 9.1 27.6 52.4. The minimum is at 25–27.5, but 30–35 is within 0.6 T1.
- **Convergence:**
  - geo20 is NOT CONVERGED: in one subset bar_frac shifts by 0.30 half-widths and the width is ×0.92, and only 6
    design points lie in the 68% box. More points would be needed at Ω 24–31, bar_frac 0.45–0.9.
  - 0.3 kpc: shifts ≤ 0.14, widths ×0.84–1.01.
- **Stationarity of the new best points** (as `stacked_orbit_bar_by_mode.py`; bar-aligned A2/A0, 1–4 kpc):
  - idx 68 (Ω 25.8, f 0.57): observed 0.257, stacked 0.174 (**68% kept**), potential baryons 0.123;
  - idx 531 (Ω 33.8, f 1.12): observed 0.271, stacked 0.220 (**81% kept**), potential baryons 0.231.

  The geo20 best point of the symmetrised Hunter+24 likelihood is again one whose orbits lose a third of the Miras'
  bar.


## 2026-12-05 (morning) — Can the method also measure R0 and the solar velocity? 8-parameter feasibility test on t = 7 (results in the 17:44 entry)

**User:** in parallel, try to constrain the solar radius R0 and the solar/LSR velocity as four extra free parameters on
the t = 7 mock, with a small preliminary design (~500 libraries), using AGAMA's frame conversion.

**The AGAMA functions** (`Agama-master/py/pygama.py`):
- `getGalactocentricFromGalactic(l, b, dist, pml, pmb, vlos, galcen_distance=8.122, galcen_v_sun=(12.9, 245.6, 7.78), z_sun=0.0208)`
  and the inverse `getGalacticFromGalactocentric`.
- Units: kpc, km/s; proper motions in km/s/kpc. The observer is at x = −√(R0² − z☉²), z = z☉.
- `observe.py` already wraps them with the module-level `observe.FRAME`, read at call time. Setting it per point makes
  both the data conversion and the library's observation (distance draws, sfratio selection) use the trial Sun.

**Set-up** (`solar_frame_feasibility_t7.py`, chain `run_solar_frame_feasibility_t7.sh`):
- **Parameters (8):** |Ω_b|, φ_b, S, bar_frac in the focused t = 7 box (20–32, 15–39°, 0.6–1.65, 0.45–2.0), plus R0
  7.5–8.5 kpc, U☉ 0–30, V☉ 220–260, W☉ 0–20 km/s (truth off-centre). z☉ is fixed at 20.8 pc.
- **Truth:** 26.02, 27°, 1, 1 | 8.122 kpc, (12.9, 245.6, 7.78) km/s.
- **Design:** 512 scrambled Sobol points (seed 5101), `results/solar_frame_feasibility_t7/design.csv`.
- **Mock and family:** `nbody_mock_selection_sigmaDM0.271_N50k.hdf5` (50,218 stars, 12.5%); family `nbody`
  (`check_family` 1.5e-16).
- **Per point:**
  - convert the observables with the trial frame;
  - fit the data at 27° with 300 bootstraps on the default grid and geo20 |z| < 2;
  - integrate 1 Gyr, keeping 50 Myr; trajectories saved, 25 MB each;
  - plain sfratio library with K = 10, scheme B.
- **Then:** T1 from 41 runs at the best geo20 point, all 8 parameters perturbed (Ω 0.25, φ 0.15, ln S / ln f 0.007,
  R0 0.005 kpc, U/V/W 0.1 km/s); an 8-D emulator (the pipeline's form) and emcee with 48 walkers × 4000.
- **Caveat:** the data vector itself changes with the trial frame (the same stars move between rings), so χ² across
  points compares slightly different data vectors. This is a feasibility test, not yet a likelihood in observable space.

**Checks:**
- **Frame round trip:** the true frame reproduces the stored Galactocentric coordinates to 1.8e-15 kpc and
  1.1e-13 km/s.
- **χ² at the truth:** 1809.2 (default) and 1198.7 (geo20).
- **With the true bar but R0 8.4 and V☉ 235:** 1995.6 / 1433.8 (Δχ² +186 / +235), so the likelihood responds to the
  frame.
- **Cost:** integrating the 50,218 orbits in the t = 7 family takes 138 s with 4 threads (the data fits take 5.8 s;
  building the potential 0.1 s); ~150 s per point; 2.5 GB per worker.
- **Run:** 3 workers × 5 threads, started 08:16, ~5.5 h for 512 points, under the memory gate and watchdog.

**Interim at 16:16** (478 of 512 points; T1 not yet measured; the search is slower than estimated, ~3 min per point per
worker):
- **The default grid's N_data changes with the frame:** 663 terms at 326 points, 680 at 152 (one block enters or leaves
  validity). Its χ² is therefore not comparable across points, and the default-grid result of this test will not be used.
- **geo20 |z| < 2 keeps N_data = 340 at all 478 points;** its data errors barely move (median 36.54 vs 36.35 between
  the true frame and idx 13's).
- **On geo20 the best evaluated point beats the truth:**
  - idx 13: R0 7.857, U☉ 23.8, V☉ 235.3, W☉ 9.9; Ω 26.75, φ 26.5, S 0.86, bar_frac 1.41; χ² 1119.3;
  - the truth (true frame and bar): χ² 1198.7, so Δχ² = −79 with the same 340 terms.
  - The best point is off by −0.27 kpc in R0, +11 km/s in U☉ and −10 km/s in V☉, with a stronger bar.
- **Hypothesis, untested:** the frame parameters absorb part of the model–data mismatch (trial family vs the N-body;
  distance-error inflation). The T1 posterior will show whether the truth lies inside it.
- **The per-bin χ² minima over each solar parameter are too noisy to read** with 478 points in 8-D; they are not a
  posterior.


## 2026-12-05 — Table: bar strength of the observed Miras, their stacked orbits and each potential (smearing matched)

**User:** tabulate the comparison of the stacked orbits' bar strength with the potential's.

**Method:** `results/dr4_mira_stacked_orbit_vs_potential_bar_strength.csv`, built with the functions of
`stacked_orbit_bar_by_mode.py`.
- **Measure:** bar-aligned A2/A0 = Σcos 2φ / N, positions four-fold symmetrised, |z| < 3, log P ≤ 2.6.
- **"orbits, observed":** the stacked orbits (t 0.30–1.0 Gyr) observed from the Sun with the run's σ_DM (K = 3), as the
  pipeline does, so they compare like for like with the observed Miras.
- **"potential":** Σ of the trial potential's baryons.

**Mean of the 1–4 kpc rings:**

| family, point | Ω_b | bar_frac | observed Miras | orbits, unsmeared | orbits, observed | potential | kept (observed orbits / Miras) | orbits / potential |
|---|---|---|---|---|---|---|---|---|
| Sormani+22 fast, best (209) | 35.9 | 1.03 | 0.281 | 0.235 | 0.264 | 0.322 | **0.94** | 0.82 |
| Sormani+22 slow/weak (762) | 26.0 | 0.42 | 0.263 | 0.163 | 0.187 | 0.125 | **0.71** | 1.50 |
| Hunter+24 best, plain geo20 (175) | 31.8 | 0.93 | 0.275 | 0.215 | 0.240 | 0.208 | **0.87** | 1.15 |
| Hunter+24 best, symmetrised 0.3 kpc (531) | 33.9 | 1.12 | 0.271 | 0.220 | 0.238 | 0.231 | **0.88** | 1.03 |
| Hunter+24 fast (515) | 34.2 | 0.97 | 0.279 | 0.212 | 0.241 | 0.214 | **0.86** | 1.12 |
| Hunter+24 best, symmetrised geo20 (68) | 25.8 | 0.57 | 0.257 | 0.174 | 0.191 | 0.123 | **0.74** | 1.55 |
| Hunter+24 slow/weak (821) | 22.7 | 0.27 | 0.259 | 0.143 | 0.168 | 0.060 | **0.65** | 2.80 |

**Bar kept (observed orbits / observed Miras), by radius:**

| point | 1–2 kpc | 2–3 kpc | 3–4 kpc |
|---|---|---|---|
| Sormani+22 fast (209) | 0.82 | 0.95 | 1.07 |
| Hunter+24 strong-bar (175 / 531 / 515) | 0.71 / 0.74 / 0.71 | 0.88 / 0.90 / 0.88 | 1.08 / 1.03 / 1.04 |
| Sormani+22 slow (762) | 0.69 | 0.75 | 0.69 |
| Hunter+24 weak (68 / 821) | 0.65 / 0.60 | 0.79 / 0.68 | 0.80 / 0.68 |

- **The strong-bar potentials hold the Miras' bar:** fully at 3–4 kpc (103–108%), 88–95% at 2–3 kpc.
- **The weak-bar modes cannot:** 65–80% at every radius.
- **Every model loses some bar at 1–2 kpc** (60–82%). Hypothesis, untested: residual selection structure in the inner
  observed positions, or an inner bar in the potentials that is too weak.
- **Tracer bar vs mass bar:**
  - For the strong-bar Hunter+24 points the orbits' bar is about the potential's (1.03–1.15).
  - Sormani+22 fast has a potential bar stronger than the tracers' (0.82).
  - In the weak modes the tracers' bar is 1.5–2.8× the potential's, yet still short of the observed one.


## 2026-12-05 (17:44) — Solar frame free on t = 7: R0 recovered to ±0.13 kpc; U☉ and V☉ weakly constrained; W☉ not at all

**Run:** 512/512 points at 16:54 (8.6 h); T1 from 41 runs at idx 13, all 8 parameters perturbed; 8-D emulator plus emcee
(48 × 4000).
- **Outputs:** `results/solar_frame_feasibility_t7/{evals.csv,chi2_jitter.csv,chain_*.npy,posterior_summary.json}`,
  `figures/solar_frame_feasibility_t7_corner_geo20_z2_dz2.png` (and `_default_grid.png`, not used: its N_data changes
  with the frame, 663/680).
- **T1 (geo20 |z| < 2) = 28.1:** larger than with the frame fixed, because the tiny frame perturbations also move the
  data vector.

**geo20 posterior at T1** (truth in brackets; "prior" = the 68% width of the uniform box):

| parameter | posterior | 68% width / prior's | truth inside 68%? |
|---|---|---|---|
| Ω_b | 24.98 (24.00–26.08) | 2.1 / 8.2 | yes (at the edge) [26.02] |
| φ_b | 25.6 (21.5–29.5) | 8.0 / 16.3 | yes [27] |
| S | 0.86 (0.73–1.08) | | yes [1] |
| bar_frac | 1.45 (1.00–1.85); 8% of the chain within 5% of the 2.0 edge | 0.85 / 1.05 | yes (at the edge) [1] |
| **R0** | **8.04 (7.91–8.17) kpc** | **0.27 / 0.68** | yes [8.122] |
| U☉ | 19.8 (10.8–26.6); 7% at the 30 edge | 15.8 / 20.4 | yes [12.9] |
| V☉ | 234.2 (225.2–245.7); 6% at the 220 edge | 20.5 / 27.2 | yes (at the edge) [245.6] |
| W☉ | 9.6 (3.4–16.1) | 12.7 / 13.6 | prior-dominated [7.78] |

- **R0 is measured:** 1.6%, 2.6× narrower than the prior, no edge.
- **V☉/R0** = 29.2 (28.1–30.5) km/s/kpc; truth 30.24.
- **U☉ and V☉ are only weakly constrained** (1.3× the prior) and run into the box edges.
- **W☉ is unconstrained,** as expected: the scheme-B moments contain no v_z.
- **Correlations:** corr(R0, V☉) = +0.28, corr(S, bar_frac) = −0.77; the others are |r| ≤ 0.17.
- **Ω_b with the frame free** is 8% wide, with the truth at the 84th percentile.
- **The best evaluated point (idx 13) beats the truth by 79 in χ²,** with the frame shifted to lower R0 and V☉ and
  higher U☉. Hypothesis, untested: the frame absorbs part of the model–data mismatch.
- **Not yet done:** subset convergence and emulator leave-one-out (8-D, 512 points); a likelihood that does not
  move the data vector.
- **Possible next steps (not run):**
  - a prior on V☉/R0 from the proper motion of Sgr A* would break the R0–V☉ correlation;
  - adding ⟨v_z⟩ moments would constrain W☉;
  - wider U☉, V☉ and bar_frac boxes.


## 2026-12-05 (evening) — Bar-alignment reward, tested on the Hunter+24 steady-state mock: aligning with the POTENTIAL's bar fails; STATIONARITY (τ 0.2) works

**User:** reward the symmetrised library's bar strength for being aligned with the potential's, to kill the unphysical
weak bars; test it on the mock first.

**Test** (`bar_alignment_reward_mock.py`; the steady-state OSARG-like mock in Hunter+24, truth Ω_b 32.5, φ_b 25, S 1,
bar_frac 1; 384 libraries):
- **Outputs:** `results/bar_alignment_reward_mock{,_posteriors}.csv`, `figures/bar_alignment_reward_mock_test.png`.
- **Measure:** bar-aligned A2/A0, positions four-fold symmetrised, 1–4 kpc mean.
- **Rewards,** added to the T1 log-likelihood before the emulator:
  - (A) **potential:** −½ [ln(A_lib / A_pot) / τ]²;
  - (B) **stationarity:** −½ [ln(A_lib,observed / A_tracers,observed) / τ]², the library observed with the mock's σ_DM.

**The ratios** (6 design points near the truth vs the 118 with bar_frac < 0.7):

| | near the truth | weak bars |
|---|---|---|
| (A) A_lib / A_pot | 0.72 (0.68–0.73) | 0.86 |
| (B) A_lib,obs / A_tracers,obs | 0.65 (0.51–0.75) | 0.44 |

(A) is set mostly by Ω_b, not by bar_frac (figure, top left): slow patterns > 1, fast < 1.

**Posteriors at T1:**

| grid | variant | Ω_b | truth in 68%? | bar_frac | truth in 68%? | share bar_frac < 0.7 |
|---|---|---|---|---|---|---|
| default | χ² only | 31.43 (23.53–36.14) | yes | 0.81 (0.59–1.16) | yes | 0.34 |
| default | + potential, τ 0.1 | 24.72 (22.80–27.29) | **no** | 0.69 (0.56–0.95) | **no** | 0.53 |
| default | + potential, τ 0.2 | 26.43 (23.10–33.01) | yes | 0.73 (0.57–1.00) | yes | 0.44 |
| default | + stationarity, τ 0.1 | 33.65 (31.97–35.43) | yes | 1.29 (1.11–1.43) | **no** | 0.00 |
| default | + stationarity, τ 0.2 | 33.25 (26.45–36.05) | yes | 1.10 (0.82–1.36) | yes | 0.08 |
| geo20 | χ² only | 33.37 (28.68–36.03) | yes | 0.87 (0.63–1.17) | yes | 0.26 |
| geo20 | + potential, τ 0.1 | 25.50 (23.69–30.74) | **no** | 0.66 (0.54–0.87) | **no** | 0.58 |
| geo20 | + potential, τ 0.2 | 32.02 (24.96–34.36) | yes | 0.75 (0.57–0.99) | **no** | 0.41 |
| geo20 | + stationarity, τ 0.1 | 33.72 (32.46–35.22) | yes | 1.27 (1.11–1.42) | **no** | 0.00 |
| **geo20** | **+ stationarity, τ 0.2** | **33.77 (32.16–35.73)** | **yes** | **1.10 (0.89–1.33)** | **yes** | **0.02** |

- **(A) does the opposite of what was intended:** it rewards slow patterns and weak bars, and pushes the truth out of
  the 68% interval at τ 0.1. The tracers' bar relative to the mass bar depends on Ω_b (the resonances), not on bar_frac.
- **(B) at τ 0.2 removes the weak tail** (geo20 0.26 → 0.02) and keeps the truth inside 68% in Ω_b and bar_frac.
  Ω_b's width shrinks from 22% to 11% on geo20.
- **(B) at τ 0.1 overshoots** (bar_frac 1.27–1.29). Even at the truth the observed ratio is ~0.65, not 1. Hypothesis,
  untested: the mock's selection footprint, elongated along the line of sight, inflates the observed tracers' bar.
- **One mock only.** Before DR4 the τ 0.2 stationarity reward should be checked on other mocks (t = 7, Auriga) with
  their own selection.


## 2026-12-05 (evening) — Stationarity reward with the survey selection forward-modelled (separable S_sky S_dist S_R): Hunter+24 mock; t = 7 / Au18 wait for the drive

**User:** test the stationarity reward on the t = 7 and Au18 mocks. Concern: the data's distance selection puts
features into the sample's spatial distribution that propagate into the reward. How is that accounted for?

**The concern is real:**
- a distance-limited sphere around the Sun has an m = 2 part along the Sun–GC line (20–30° from the bar), which projects
  onto the bar-aligned A2;
- phase mixing erases it in the stacked orbits, so the ratio is below 1 even at the truth.
- **Forward model:** weight each observed library sample by a separable heliocentric selection S_sky(l, b) S_dist(d) S_R(R)
  fitted to the data's margins (`selection.empirical_tables`, the pipeline's 'ipf'), normalised per orbit as in the
  likelihood. It reproduces the footprint and the distance/R completeness, but not a Galactocentric bar.

**Test:** `stationarity_reward_test.py --case h24mock` → `results/stationarity_reward_h24mock{,_posteriors}.csv`,
`figures/stationarity_reward_test_h24mock.png`.
- This mock's "selection" is a density match to OSARG in Galactocentric x, y, z, not heliocentric, so it is a hard case
  for the forward model.

**Ratios** (median near the truth vs bar_frac < 0.7):

| variant | near the truth | weak bars |
|---|---|---|
| unweighted | 0.65 | 0.44 |
| **selection-weighted** | **0.84** | 0.72 |

**Posteriors (geo20; the default grid is similar):**

| variant | Ω_b | truth in 68%? | bar_frac | truth in 68%? | share < 0.7 |
|---|---|---|---|---|---|
| χ² only | 33.37 (28.68–36.03) | yes | 0.87 (0.63–1.17) | yes | 0.26 |
| stationarity, τ 0.1 | 33.72 (32.46–35.22) | yes | 1.27 (1.11–1.42) | **no** | 0.00 |
| stationarity, τ 0.2 | 33.77 (32.16–35.73) | yes | 1.10 (0.89–1.33) | yes | 0.02 |
| **selection-weighted, τ 0.1** | **34.11 (32.44–36.26)** | **yes** | **1.10 (0.87–1.32)** | **yes** | **0.03** |
| selection-weighted, τ 0.2 | 33.65 (30.84–36.15) | yes | 0.97 (0.70–1.23) | yes | 0.16 |

Default grid, selection-weighted τ 0.1: Ω_b 34.07 (30.90–37.37), bar_frac 1.10 (0.84–1.36), weak 0.06.

- **The selection forward model moves the truth's ratio from 0.65 to 0.84,** so the τ 0.1 reward no longer overshoots
  (bar_frac 1.10 instead of 1.27).
- **It still removes the weak tail** (0.26 → 0.03) and keeps the truth inside.
- **The weighting also narrows the gap between truth and weak bars** (0.84 vs 0.72), so it needs the tighter τ.
- **Expectation for t = 7 and Au18,** whose selection is separable heliocentric like the forward model: the truth's ratio
  should come closer to 1. Not tested yet.
- **Needed for them** (the G < 16 runs; tables and T1 are local):
  - `runs/test2_{t7,au18}_sf_12p5pct_g16_axifix/traj_*.npy`;
  - `mock/{nbody,au18}_mock_selection_g16_sigmaDM0.271_N36k.hdf5`.

  As recorded, these are on the portable drive, which is not mounted.


## 2026-12-05 (night) — PROVISIONAL: selection-weighted stationarity reward applied to the DR4 Miras (log P ≤ 2.6)

**User:** the drive is not here; apply the reward to the real data and show the results and posteriors.

**Caveat:** the mock validation on t = 7 and Au18 is still pending. The only test so far is the Hunter+24 steady-state
mock, where τ 0.1 worked.

**Run:** `stationarity_reward_dr4.py`.
- **Ratios:** measured at all 832 points of both families, 0.8 s and 0.4 GB per point →
  `results/stationarity_reward_dr4_{s22,h24}.csv`.
- **Posteriors:** 24 of them, for 2 families × plain/symmetrised χ² × 2 grids × (none, τ 0.1, τ 0.2) →
  `results/stationarity_reward_dr4_posteriors.csv`.
- **Figures:** `figures/dr4_mira_stationarity_reward_omega_b.png` and
  `figures/dr4_mira_stationarity_reward_corner_{s22,h24}_{geo20_z2_dz2,r0.3_z2_dz2}.png` (symmetrised χ² + τ 0.1).

**Ratios** (selection-weighted library bar / Miras' bar, 1–4 kpc):

| | all points (median, range) | bar_frac < 0.6 | bar_frac 0.9–1.2 |
|---|---|---|---|
| Sormani+22 | 0.84 (0.55–1.15) | 0.74 | 0.96 |
| Hunter+24 | 0.83 (0.54–1.12) | 0.73 | 0.94 |

- **The strong-bar best points:** 0.95–1.02 (reward ≈ 0). Sormani+22 idx 553 1.01, 209 0.98, 548 1.02; Hunter+24 idx 175
  0.95, 531 0.97, 515 0.95.
- **The slow/weak points:** Sormani+22 idx 762 0.84 (reward −1.6); Hunter+24 idx 68 0.87 (−1.0), idx 821 0.79 (−2.6).

**Posteriors, symmetrised χ²** (the plain χ² is similar):

| family, grid | variant | Ω_b | width | bar_frac | share Ω < 32 |
|---|---|---|---|---|---|
| Sormani+22, geo20 | χ² only | 34.92 (27.96–36.25) | 23.8% | 1.00 (0.55–1.12) | 0.29 |
| Sormani+22, geo20 | **+ reward τ 0.1** | **35.29 (32.01–36.32)** | **12.2%** | **1.04 (0.78–1.13)** | **0.16** |
| Sormani+22, 0.3 kpc | χ² only | 34.97 (27.75–36.23) | 24.3% | 0.99 (0.55–1.12) | 0.30 |
| Sormani+22, 0.3 kpc | **+ reward τ 0.1** | **35.34 (32.36–36.34)** | **11.3%** | **1.04 (0.83–1.14)** | **0.15** |
| Hunter+24, geo20 | χ² only | 26.58 (24.24–30.65) | 24.1% | 0.64 (0.45–0.92) | 0.88 |
| Hunter+24, geo20 | **+ reward τ 0.1** | **27.39 (25.23–32.19)** | 25.4% | **0.73 (0.54–1.04)** | 0.83 |
| Hunter+24, 0.3 kpc | χ² only | 26.56 (23.84–32.11) | 31.1% | 0.67 (0.42–1.02) | 0.83 |
| Hunter+24, 0.3 kpc | **+ reward τ 0.1** | **28.62 (25.34–33.46)** | 28.4% | **0.85 (0.57–1.15)** | 0.69 |

Plain χ² + τ 0.1, Hunter+24: geo20 30.59 (24.06–34.07), bar_frac 0.90; 0.3 kpc 28.31 (23.90–33.88), bar_frac 0.84. τ 0.2
changes little in either family.

- **Sormani+22:** the reward halves the Ω_b interval (to 11–12%), keeps the fast, strong bar (Ω_b ≈ 35.3, bar_frac
  ≈ 1.04) and halves the slow share (0.29 → 0.15).
- **Hunter+24:** the reward moves the posterior toward stronger bars (bar_frac 0.64 → 0.73–0.90) and faster patterns
  (26.6 → 27.4–30.6), but it stays bimodal. Its slow mode at Ω_b ≈ 26–27 has bar_frac ≈ 0.6 and a ratio ≈ 0.87, a
  penalty of only ~1 in log L at τ 0.1. Its fast mode is at Ω_b ≈ 33.
- **The two families still disagree.**


## 2026-12-05 (night) — What is ρ_true in the reward's selection fit? One-pass vs self-consistent orbit weights

**User:** in ρ_obs = S ρ_true, what is ρ_true?

**Answer:** in the IPF fit, ρ_true is the observed library with one star per orbit (base weight 1/τ0, the orbit's time
fraction at R < 8 kpc). The final weights are S / τ_i with τ_i = ⟨S⟩ along the orbit.
- **The inconsistency:** the orbits start at selected stars, so the consistent intrinsic density is
  ρ_true = Σ_i ρ_i / τ_i, which depends on S. The one-pass fit uses base weights that differ from those it is
  applied with.
- **The fix:** iterate to the fixed point. Fit S against the library with orbit weights 1/τ_i, recompute τ_i, repeat.

**Check** (`stationarity_weights_selfconsistency_check.py` → `results/stationarity_weights_selfconsistency_check.csv`):
- **Convergence:** within 3–5 iterations. The orbit weights 1/τ_i span 0.3–7 (5–95%), yet the bar ratio barely moves.

| point | one-pass | self-consistent |
|---|---|---|
| H24 mock, near the truth (idx 47 / 71 / 112) | 0.913 / 0.796 / 0.781 | 0.932 / 0.845 / 0.805 |
| H24 mock, weak (idx 28 / 43 / 67) | 0.705 / 0.692 / 0.717 | 0.728 / 0.743 / 0.754 |
| DR4 S22 best 553 / fast 209 / slow 762 | 1.006 / 0.985 / 0.836 | 0.990 / 0.974 / 0.849 |
| DR4 H24 best 175 / fast 531 / slow 68 / slow 821 | 0.954 / 0.969 / 0.868 / 0.795 | 0.949 / 0.962 / 0.877 / 0.811 |

- **The changes are +0.02 to +0.05 in the mock and ≤ 0.02 in DR4,** and the gap between strong and weak points is kept.
- **So the provisional DR4 posteriors stand.** The self-consistent version should be the default from now on (≈5× the
  ratio cost, still about a second per point).


## 2026-12-05 (night) — Null test: how much of the Miras' bar can the selection weights FAKE? sfratio ~90%, separable ~60%

**User:** the separable S is like S_ratio = ρ_obs / ρ_lib; if S can be arbitrary it fits the observed density and
stationarity holds by construction. Is that still a valid constraint?

**Test** (`selection_null_test_bar.py` → `results/selection_null_test_bar.csv`):
- Destroy the library's bar by rotating every stacked sample to a random azimuth (exactly axisymmetric).
- Observe it with K = 2 distance draws.
- Weight it with each selection model fitted to the barred data, and measure the bar-aligned A2 relative to the data's.

| point | real library: none / sfratio / separable nside 32 / 16 / 8 | bar destroyed: none / sfratio / separable 32 / 16 / 8 |
|---|---|---|
| DR4 S22 idx 553 | 0.97 / 0.98 / 0.99 / 0.99 / 0.98 | 0.28 / **0.89** / **0.65** / 0.63 / 0.61 |
| DR4 H24 idx 175 | 0.87 / 0.98 / 0.95 / 0.94 / 0.93 | 0.27 / **0.90** / **0.66** / 0.64 / 0.62 |
| H24 mock idx 47 | 0.75 / 0.93 / 0.93 / 0.92 / 0.90 | 0.14 / **0.88** / **0.60** / 0.59 / 0.55 |

- **sfratio** (the χ² weights) fakes 88–90% of the bar from a bar-less library. As a density constraint it is empty,
  which is the user's point.
- **The separable fit** fakes 55–66%, almost independent of the sky resolution (nside 32 → 8: 0.65 → 0.61).
  - Distance smearing alone (unweighted, bar destroyed) gives 0.14–0.28.
  - The rest comes from the separable selection. Hypothesis, untested: mostly the distance factor, since a coarser sky
    grid barely helps.
- **So the reward is not vacuous, but only the remaining ~35–40% of the range constrains.** The plain ratio
  A_lib / A_data ignores this floor.

**Floor-subtracted statistic:** excess = (A_lib − A_fake) / (A_data − A_fake), with A_fake the bar-destroyed library under
the same separable (nside 32) weights. No new integration. Output: `results/selection_null_test_excess_points.txt`.

| point | ratio | excess |
|---|---|---|
| DR4 S22 best 553 | 0.99 | **0.98** |
| DR4 S22 slow 762 | 0.85 | **0.64** |
| DR4 H24 best 175 | 0.95 | **0.85** |
| DR4 H24 slow 68 / 821 | 0.88 / 0.81 | **0.71 / 0.55** |
| H24 mock near the truth 47 / 112 | 0.93 / 0.81 | **0.83 / 0.62** |
| H24 mock weak 43 / 67 | 0.74 / 0.75 | **0.31 / 0.36** |

The excess spreads strong and weak points further apart than the ratio. Its use as the reward (and its τ) still has to
be tested on the mocks. Proposed, not run.


## 2026-12-05 (late night) — PROVISIONAL: stationarity reward WITHOUT a selection model on the DR4 Miras; the families move together (Ω_b ≈ 32–35.5, bar_frac ≈ 1.05)

**User:** the idea is right (the kinematics accept a ridiculously slow, weak bar that cannot hold the Miras' observed bar),
but involving a fitted selection function overcomplicates it; do it without relying much on the selection function.

**Statistic** ("plain", `stationarity_reward_dr4.py --ratio plain`):
- **What is compared:** each observed Mira against its own stacked orbit; both sides are observed with the same distance
  errors. One star per orbit, no selection model.
- **Why the selection mostly drops out:** the same stars define both sides, so it acts only through where along its orbit
  a star is seen. Hypothesis, untested: the four-fold fold cancels this to first order for a smooth distance selection.
- **Reward:** −½ [ln(A_lib / A_Miras) / τ]², bar-aligned A2, 1–4 kpc.
- **Ratios:** already measured (`a_plain` in `~/mira_dr4_runs/<run>/stationarity_logp_le_2p6_*.npz`).

**Outputs:**
- `results/stationarity_reward_dr4_noselection_posteriors.csv`, chains `results/stationarity_reward_dr4_noselection_chain_*.npy`;
- `figures/dr4_mira_stationarity_reward_omega_b_noselection.png`;
- `figures/dr4_mira_stationarity_reward_noselection_corner_{s22,h24}_{geo20_z2_dz2,r0.3_z2_dz2}.png`.

**Posteriors, symmetrised χ²:**

| family, grid | variant | Ω_b | width | bar_frac | S | share Ω < 32 | share bar_frac < 0.7 |
|---|---|---|---|---|---|---|---|
| Sormani+22, geo20 | χ² only | 34.92 (27.96–36.25) | 23.8% | 1.00 (0.55–1.12) | 1.38 | 0.29 | 0.24 |
| Sormani+22, geo20 | **+ reward τ 0.1** | **35.50 (34.27–36.38)** | **6.0%** | **1.06 (0.95–1.14)** | 1.40 | 0.04 | 0.02 |
| Sormani+22, geo20 | + reward τ 0.2 | 35.26 (31.54–36.34) | 13.6% | 1.03 (0.73–1.13) | 1.40 | 0.17 | 0.14 |
| Sormani+22, 0.3 kpc | **+ reward τ 0.1** | **35.55 (34.32–36.50)** | **6.1%** | **1.06 (0.95–1.14)** | 1.36 | 0.05 | 0.02 |
| Hunter+24, geo20 | χ² only | 26.58 (24.24–30.65) | 24.1% | 0.64 (0.45–0.92) | 1.19 | 0.88 | 0.61 |
| Hunter+24, geo20 | **+ reward τ 0.1** | **32.15 (27.41–34.00)** | 20.5% | **1.04 (0.76–1.23)** | 1.14 | 0.47 | 0.11 |
| Hunter+24, geo20 | + reward τ 0.2 | 27.35 (25.04–32.39) | 26.9% | 0.72 (0.52–1.06) | 1.17 | 0.81 | 0.46 |
| Hunter+24, 0.3 kpc | **+ reward τ 0.1** | **32.86 (28.17–34.79)** | 20.1% | **1.10 (0.85–1.29)** | 1.14 | 0.36 | 0.06 |

With the plain-library χ² and τ 0.1:
- Sormani+22: 35.38 (33.62–36.75) and 35.53 (33.87–36.85);
- Hunter+24: 33.19 (30.86–35.14) and 33.16 (30.44–34.98), bar_frac 1.13.

- **The weak-bar solutions are removed in both families at τ 0.1** (share bar_frac < 0.7: 0.02–0.11).
- **Sormani+22 becomes unimodal:** Ω_b 35.5 ± 1.0.
- **Hunter+24 moves to its strong-bar mode** (Ω_b ≈ 32–33, bar_frac ≈ 1.05–1.13). A small slow bump at ~27 remains in the
  symmetrised χ².
- **The families now overlap at 33–35 km/s/kpc** (Sormani+22 34.3–36.4; Hunter+24 30.4–35.1 with the plain χ²). Before
  the reward they were 35 vs 26.6.
- **Stronger than the selection-weighted version** (Sormani+22 τ 0.1: 12% wide). That is expected: the selection weights
  absorb ~60% of the bar signal (null test).
- **Caveat:**
  - On the Hunter+24 mock the plain reward at τ 0.1 overshot bar_frac (1.27–1.29 vs truth 1), while Ω_b stayed inside 68%.
  - τ 0.2 was unbiased there. So DR4's bar_frac ≈ 1.05–1.13 at τ 0.1 may be biased high.
  - Validation on t = 7 and Au18 (heliocentric selection) is needed before adoption.


## 2026-12-05 (late night) — GAP: the DR4 libraries were built WITHOUT orbital frequencies / apocentres

**User:** were the orbital frequencies, r_apo, r_peri etc. recorded for each orbit of these libraries, as asked before?

**No.**
- **Which runs:** `gaia_dr4_mira_lmcw0686_sormani22` and `gaia_dr4_mira_lmcw0686_hunter24` (832 points each), and
  `solar_frame_feasibility_t7` (512).
- **Why:** they were integrated without `test2b_qmc_distance_error_run.py --freq-snap 1001`. The chains
  `run_osarg_sormani22_local.sh`, `run_dr4_mira_*.sh` and `solar_frame_feasibility_t7.py` never pass it.
- **Checked:** no `freq_*.npz` in `~/mira_dr4_runs/<run>/`, and no frequency or apocentre arrays in the `fourier_*.npz`.
- **The option** has existed since 2026-11-06 (used for `test2_t7_sf_12p5pct_freq`, 2026-11-07, where it changed no
  fitted number: 8e-15).
- **What it stores:** 17 columns per star — Ω_x, Ω_y, Ω_z, Ω_R (bar frame), the four "_withv" versions and Ω_φ, r_apo,
  R_apo, R_apo_mean, n_apo, x_max, y_max, z_max, R_ini. **It has no r_peri.**
- **Can it be recovered?** Not from the saved 50 Myr trajectories (21 snapshots), which are too coarse for frequencies
  or peri/apocentres. It needs a dense pass (1001 snapshots).

**Options** (not run; user decision):
- (a) A dense pass only where it matters: the best point of each mode and family, or ~50 posterior draws per family;
  about 30–60 s each.
- (b) The full 832-point searches again with `--freq-snap 1001`: comparable to the original searches, roughly 4 h per
  family when run alone. ~~5–9 h for Hunter+24~~ WITHDRAWN (see below).

**Correction (user asked why Hunter+24 would cost more):** it does not. Same 8,000 DR4 Miras, 1 Gyr, 4 threads, idle
laptop: Sormani+22 4.4 s, Hunter+24 4.2 s (≈21–23 s for all 41,107); potential build 0.02–0.03 s; 200,000 force calls
0.02 s in both. Both are the same triaxial CylSpline plus spherical halo. The Sormani+22 search logs give a median of
24 s per point over 446 points. The Hunter+24 search's 9.35 h came from running it beside the Sormani+22 symmetrised
re-score, with 4 threads per worker instead of 5, and through memory-guard pauses. Its own per-point logs were
overwritten by the two chain restarts (workers skipping finished points rewrite the log).
- Either way, add r_peri (and R_peri, eccentricity) to `COLS` first.

**Standing rule from now on:** every new library search passes `--freq-snap 1001`.


## 2026-12-06 (overnight, started 23:56) — DR4 Miras, Hunter+24, bar AND solar frame free (8 parameters), with orbital frequencies / apo / peri / z_max per orbit (results in the 05:12 entry)

**User:** redo the integration overnight with Hunter+24 only. Record the orbital frequencies, r_apo, r_peri and z_max
(for the bar's dynamical length later), and expand the grid with R0 and UVW to constrain them all simultaneously.

**Run** `gaia_dr4_mira_lmcw0686_hunter24_frame8` (`dr4_h24_bar_and_frame_search.py`, chain `run_dr4_h24_bar_and_frame.sh`):
- **Parameters:** Ω_b 15–45, φ_b 20–30, S 0.5–1.8, bar_frac 0.25–1.5 (the DR4 box), plus R0 7.6–8.6 kpc and
  (U, V, W)☉ 0–25, 225–265, 0–15 km/s. These are the Sun's total Galactocentric velocity (AGAMA galcen_v_sun, V including
  the circular speed); z☉ fixed at 20.8 pc. 1024 scrambled Sobol points (seed 6101), `results/<run>/design.csv`.
- **Per point:**
  - convert the DR4 observables in the trial frame (`observe.FRAME`);
  - fit the log P ≤ 2.6 data (34,990 stars) on geo20 and 0.3 kpc rings with one |z| < 2 layer;
  - integrate ALL 41,107 stars by the dense pass (1001 snapshots), saving the 50 Myr trajectory (21 snapshots, bitwise the
    pipeline's) and `freq_NNNN.npz`;
  - plain sfratio K = 10 library from the trial Sun; scheme B χ² on both grids.
- **`freq_NNNN.npz`:** 20 columns per orbit — bar-frame Ω_x, Ω_y, Ω_z, Ω_R; the four `_withv` versions and Ω_φ; r_apo,
  R_apo, R_apo_mean, n_apo, x_max, y_max, z_max, R_ini, and the NEW **r_peri, R_peri, R_peri_mean**
  (`integrate_orbit_frequencies.COLS`).
- **Frequency precision improved** (`integrate_orbit_frequencies._peak`). The 1 Gyr baseline alone gives 1 cycle/Gyr FFT
  bins, which quantised every frequency (check point: Ω_x 7.99, Ω_R 14.99; 6–12%, too coarse for Ω_R/Ω_x = 2 ± 0.2).
  - Now: a Hann window plus a log-parabola through the peak bin and its neighbours.
  - Test on 200 sinusoids at 2–40 cycles/Gyr: median error 0.010, 95% 0.016, max 0.06 cycles/Gyr (bin 1.0); unchanged with
    a 40% harmonic.
  - On the real point only 3.8% of Ω_x sit within 0.02 of a bin centre, as uniform frequencies would give. The χ² is
    unchanged (486.84).
  - **Units:** cycles per Gyr.
  - **Compatibility:** frequency files from before 2026-12-05 used the unrefined estimator.
- **Check point** (Ω 33, φ 23, S 1.2, f 1, frame at the default): 43 s and 2.1 GB per point with 4 threads; N_data 340 on
  both grids; medians r_apo 4.57, r_peri 1.02, z_max 1.03 kpc; 21% of orbits with Ω_R/Ω_x in 2 ± 0.2.
- **Chain:** 3 workers × 4 threads under the memory gate and watchdog, ~5 h; then T1 (41 runs at the best geo20 point,
  all 8 parameters perturbed), the 8-D emulator posteriors and corner plots
  (`figures/dr4_mira_hunter24_bar_and_solar_frame_corner_{geo20_z2_dz2,r0.3_z2_dz2}.png`).
- **Logs append (>>)**, so restarts no longer overwrite timings. Disk ~25 GB.
- **Caveat** (as on t = 7): the data vector moves with the trial frame; the merge prints N_data per grid.


## 2026-12-06 (05:12) — Hunter+24, bar + solar frame free (8 parameters): V☉/R0 = 30.2 ± 0.7 km/s/kpc; R0 weakly constrained and at the low edge; the bar posterior unchanged

**Run:** search 23:56 → 04:58 (1024/1024 points and 1024 frequency tables); T1 at idx 221: 10.40 (geo20) and 13.57
(0.3 kpc). N_data = 340 at all 1024 points on both grids, so the data vector's length does not move with the frame.
- **Outputs:** `results/gaia_dr4_mira_lmcw0686_hunter24_frame8/{evals.csv,chi2_jitter.csv,chain_*.npy,posterior_summary.json}`,
  `figures/dr4_mira_hunter24_bar_and_solar_frame_corner_{geo20_z2_dz2,r0.3_z2_dz2}.png`.
- **Per-orbit tables:** `~/mira_dr4_runs/<run>/freq_NNNN.npz`.

**Posteriors at T1** (plain library, no stationarity term; "prior" = the 68% width of the uniform box):

| parameter | geo20 | 0.3 kpc | 68% width (geo20) / prior | edge |
|---|---|---|---|---|
| Ω_b | 25.91 (23.14–32.82) | 25.78 (22.22–32.85) | | |
| φ_b | 23.8 (21.3–27.0) | 23.9 (21.3–26.9) | | |
| S | 1.20 (1.02–1.42) | 1.16 (0.96–1.44) | | |
| bar_frac | 0.60 (0.38–1.08) | 0.58 (0.34–1.12) | | |
| **R0** [kpc] | **7.92 (7.69–8.20)** | **8.01 (7.77–8.25)** | 0.51 / 0.68 | 9% (geo20) / 4% within 5% of the 7.6 edge |
| U☉ | 11.0 (5.1–17.6) | 12.8 (5.7–19.2) | 12.4 / 17.0 | — |
| **V☉** | **239.6 (233.3–246.6)** | **241.9 (235.0–249.1)** | 13.4 / 27.2 | — |
| W☉ | 8.1 (2.5–13.1) | 8.7 (2.8–13.3) | 10.7 / 10.2 (unconstrained) | — |
| **V☉ / R0** [km/s/kpc] | **30.20 (29.54–30.90)** | **30.21 (29.49–30.94)** | | corr(R0, V☉) +0.67 / +0.63 |

- **The kinematics constrain the Sun's angular speed:** V☉/R0 = 30.2 ± 0.7 km/s/kpc. As I recall, the proper motion of
  Sgr A* gives ≈ 30.3 (Reid & Brunthaler 2020; to verify).
- **R0 alone is weak** (0.51 vs 0.68 prior) and piles up at the box's 7.6 kpc edge on geo20 (the EDGE rule fires: p16 at
  0.09 of the box, 9% of the chain within 5%). The box would need extending downward.
- **V☉ follows R0** through the correlation; **U☉ is mildly constrained**; **W☉ is unconstrained** (no v_z in the moments).
- **The bar posterior is as with the frame fixed:** bimodal, 69–71% at Ω < 30, 58–59% with bar_frac < 0.7. The stationarity
  term was not applied in this run.
- **Not done:** convergence check (1024 points in 8-D); symmetrised χ²; the stationarity term (the saved trajectories allow
  it, with the frame set per point).


## 2026-12-06 (morning) — The 8-parameter Hunter+24 run WITH the stationarity term: Ω_b 32.4, bar_frac 1.04; frame unchanged (V☉/R0 30.1)

**User:** why did the low-bar-strength peak appear again; was the stationarity constraint in the final log-likelihood?
- **No, it was not.** The overnight posterior (05:12 entry) was the kinematic χ² only, so the slow, weak-bar mode came back
  as it did in the fixed-frame Hunter+24 run without the term.
- **Now added:** `stationarity_reward_frame8.py`, the selection-free term. At each of the 1024 points, with `observe.FRAME`
  set to that point's frame, A_data = the Miras' bar-aligned A2 (t = 0 positions in the trial frame) and A_lib = their
  stacked orbits observed from the trial Sun (K = 2), one star per orbit, no selection model.
- **Final log-likelihood:** ln L = −(χ² − χ²_min)/(2 T1) − ½ [ln(A_lib/A_data)/τ]².
- **Cost:** ratios in 96 s (3 processes), from the saved trajectories.
- **Outputs:** `results/gaia_dr4_mira_lmcw0686_hunter24_frame8/{stationarity_ratio.csv,posterior_with_stationarity.json,chain_stationarity_*.npy}`,
  `figures/dr4_mira_hunter24_bar_and_solar_frame_stationarity_corner_{geo20_z2_dz2,r0.3_z2_dz2}.png`.

**Ratios:**
- **At the best-χ² points (geo20):** slow/weak 0.66–0.82 (the overall best, idx 221, Ω 24.7, bar_frac 0.58: 0.81); fast/strong
  0.85–0.96. These match the fixed-frame values.
- **Over all 1024 points:** median 0.63 (bar_frac < 0.6: 0.50; 0.9–1.2: 0.79).
- **WITHDRAWN (said in chat before checking):** "the lower ratios are expected because a wrong frame breaks the steady
  state". For strong bars the ratio is 0.77–0.87 whatever |V☉/R0 − 30.2| is (0–6 km/s/kpc). The low median comes from the
  design's many weak-bar and off-ridge points.

**Posteriors:**

| grid | τ | Ω_b | bar_frac | S | R0 | U☉ | V☉ | W☉ | V☉/R0 | share Ω < 30 / bar_frac < 0.7 |
|---|---|---|---|---|---|---|---|---|---|---|
| geo20 | none (05:12) | 25.91 (23.14–32.82) | 0.60 | 1.20 | 7.92 | 11.0 | 239.6 | 8.1 | 30.20 | 0.69 / 0.58 |
| geo20 | **0.1** | **32.38 (27.86–34.64)** | **1.04 (0.79–1.27)** | 1.23 | 7.87 (7.68–8.16) | 9.9 | 237.5 (231.6–245.0) | 6.9 | 30.09 | 0.25 / 0.12 |
| geo20 | 0.2 | 28.73 (23.72–33.63) | 0.82 | 1.21 | 7.89 | 10.7 | 238.9 | 7.9 | 30.19 | 0.56 / 0.43 |
| 0.3 kpc | **0.1** | **32.07 (27.87–35.04)** | **1.08 (0.79–1.34)** | 1.19 | 7.98 (7.75–8.22) | 11.4 | 239.0 (232.6–246.8) | 7.7 | 30.00 | 0.25 / 0.12 |
| 0.3 kpc | 0.2 | 27.83 (22.65–33.64) | 0.76 | 1.17 | 7.99 | 12.0 | 240.5 | 7.9 | 30.07 | 0.60 / 0.45 |

- **At τ 0.1 the bar result is the same as in the fixed-frame Hunter+24 run with the term** (32.2–32.9, bar_frac
  1.04–1.10). A weaker slow tail remains (25% below Ω 30).
- **The solar frame barely moves with the term:** V☉/R0 30.0–30.1, R0 still at the 7.6 edge, W☉ unconstrained.
- **τ 0.2 is too weak** to remove the slow mode here.
- **Still provisional:** τ awaits the t = 7 / Au18 mock tests; τ 0.1 overshot bar_frac on the Hunter+24 mock.


## 2026-12-06 (morning) — Dynamical bar length from the 8-parameter Hunter+24 fit: L_dyn ≈ 6.1 (4.8–6.7) kpc with the stationarity term, 4.7 (4.1–6.2) without

**User:** the dynamical length of the bar in our fit, defined as 99.5% of the apocentre radius of the bar-supporting x1
orbits, x1 by the Ω_x/Ω_R ratio (Portail et al. 2015; Zhang et al. 2024).

**Definition used:** as recorded for this project (2026-11-07 entry, `bar_dynamical_length.py`).
- **x1:** Zhang et al. (2024): |Ω_R/Ω_x − 2| ≤ 0.2 and r_apo < 7 kpc, with the bar-frame frequencies of x + i v_x and
  R + i v_R.
- **Length:** L_dyn = p99.5 of R_apo over the x1 orbits (user, 2026-11-08).
- **Not checked:** Portail et al. (2015)'s exact tolerance, against the paper.

**Computation** (`bar_dynamical_length_dr4_frame8.py`):
- **Orbits:** the log P ≤ 2.6 Miras, from the per-orbit tables of `gaia_dr4_mira_lmcw0686_hunter24_frame8` (1 Myr dense
  pass, refined frequencies) → `results/<run>/dynamical_length_by_point.csv`.
- **Posterior:** L_dyn emulated over the design and evaluated on the posterior chains → `dynamical_length_posterior.json`.
- **Cut test:** `dynamical_length_cut_sensitivity.txt`.
- **Figure:** `figures/dr4_mira_hunter24_bar_dynamical_length.png`.

**Posterior of L_dyn** [kpc] (r_apo cut 7 / 8 / 9 kpc):

| posterior | r_apo < 7 | r_apo < 8 | r_apo < 9 | share within 0.5 kpc of the 7 cut |
|---|---|---|---|---|
| geo20, kinematics + stationarity (τ 0.1) | **6.07 (4.77–6.66)** | 6.18 (4.76–6.92) | 6.34 (4.75–7.29) | 0.27 |
| 0.3 kpc, kinematics + stationarity (τ 0.1) | **5.86 (4.68–6.67)** | 5.99 (4.70–6.96) | 6.16 (4.70–7.35) | 0.24 |
| geo20, kinematics only | 4.71 (4.09–6.17) | 4.69 (4.12–6.35) | 4.71 (4.15–6.64) | 0.10 |
| 0.3 kpc, kinematics only | 4.58 (3.95–5.87) | 4.59 (4.00–6.08) | 4.62 (4.02–6.45) | 0.06 |

**Other statistics:**
- With the term (geo20 / 0.3 kpc): p95 of R_apo 4.49 / 4.43; p99.5 of R_apo_mean 5.49 / 5.33; tolerance 0.1 instead
  of 0.2: 5.91 / 5.75.
- Kinematics only: p95 3.85 / 3.81.
- **Cross-check without the emulator:** the design points within Δ ln L < 2 of the best (with the term) give a median
  of 5.38 (range 3.99–6.83; 11 points, geo20) and 5.61 (4.15–6.83; 8 points, 0.3 kpc).

**What it shows:**
- **L_dyn depends mostly on S and Ω_b.** At the six best points it ranges 4.15–6.83 kpc. The 6–7 kpc x1 orbits there are
  elongated along the bar (x_max > y_max) and have Ω_x ≈ Ω_y; neither filter removes them (idx 506, S 1.65: 6.84 with
  both). ~~So they are bar-supporting in those potentials, and the width of L_dyn mostly reflects the S–Ω_b posterior.~~
  **WITHDRAWN (2026-12-06 catch-up):** the stacked densities show these 6–7 kpc orbits form a ring around the bar. Ω_x ≈ Ω_y
  and x_max > y_max also hold for disc and ring loops (Lucey et al. 2023: "Disk stars on regular orbits lie along the
  Ω_x/Ω_y = 1 resonance line"), so passing them does not make an orbit bar-supporting.
- **The upper tail is limited by the 7 kpc cut** with the term: 24–27% of the posterior is within 0.5 kpc of it, and
  the 84th percentile grows 6.66 → 6.92 → 7.29 as the cut opens. The median moves less (6.07 → 6.18 → 6.34); the lower
  bound not at all.
- **Without the cut the ratio criterion also passes orbits to 16–19 kpc** (beyond the bar; ~~near the OLR~~ **WITHDRAWN**: never checked; the OLR is at 10.8–12.8 kpc at
  those points, so these orbits lie 4–7 kpc beyond it, `x1_removed_ring_geometry_and_resonances.txt`), so some cut is
  needed.
- **The stationarity term lengthens the bar,** from ≈ 4.7 to ≈ 6 kpc: it moves the posterior from the slow/weak bar to a
  faster, stronger one with S ≈ 1.2. **CORRECTED (2026-12-06 catch-up):** most of the +1.4 kpc came from the second-peak
  ring orbits; with them removed the term changes L_dyn by +0.4 kpc (4.51 → 4.91). S is ≈ 1.2 in both posteriors (1.20 vs
  1.23), so S does not explain it.

**Caveats:**
- **Selection:** the orbits are the OBSERVED Miras. On the t = 7 mock p99.5 was biased +2.3% by the selection, and over
  the 25-galaxy suite p99.5 recovered the truth with mean +13.6% and rms 25% (2026-11-08).
- **The term:** the stationarity term is provisional (τ untested on t = 7 / Au18).
- **Emulator:** 8-D, 1024 points.


## 2026-12-06 (morning) — The x1 orbits by eye: a clean bar body with an edge at 4.2–5.2 kpc, plus a separate tail family that sets p99.5 at some points; tolerance 0.1 changes little

**User:** show the apocentre distribution of the x1 orbits; what if the Ω_R/Ω_x tolerance is 0.1; show the stacked density
of all x1 orbits for verification.

**Figure:** `plot_x1_orbits_dr4_frame8.py` → `figures/dr4_mira_hunter24_x1_orbits_apocentres_and_stacked_density.png`.
- **Points:** idx 192 (best with the term), 423 and 506 (good fits with a long p99.5), 221 (best kinematics-only).
- **Panels:** R_apo histograms for tolerance 0.2 and 0.1; stacked face-on density (t 0.30–1.0 Gyr, bar frame) of all x1
  orbits for both tolerances; the R_apo > 6 kpc orbits alone.

| point | Ω_b, S, bar_frac | n_x1 tol 0.2 / 0.1 | p95 (0.2) | p99.5 tol 0.2 / 0.1 | edge of the main body | x1 orbits at R_apo > 6 kpc |
|---|---|---|---|---|---|---|
| 192 | 31.5, 0.90, 1.25 | 5192 / 4975 | 3.79 | 4.15 / 4.15 | ~4.2 kpc (sharp) | 1 |
| 423 | 34.6, 1.16, 1.18 | 4964 / 4660 | 4.43 | 6.12 / 5.88 | ~5.0 kpc, then a group at 5.4–6.5 | 35 ~~(clumped at x ≈ ±6, y ≈ 0: the bar ends near corotation, 6.6 kpc)~~ **WITHDRAWN**: a display artefact (pixels with one sample drawn white); with the colour floor fixed they form a closed elliptical ring |
| 506 | 29.7, 1.65, 0.83 | 5953 / 5212 | 4.81 | 6.83 / 6.84 | ~5.2 kpc, gap (4 orbits at 5.3–6), then a group at 6.3–7 | 79 (an elliptical ring, 6.8 × 4.7 kpc) |
| 221 | 24.7, 1.15, 0.58 | 7348 / 5724 | 3.78 | 4.71 / 4.86 | ~4.3 kpc, scattered tail | 5 (a round ring at ~6 kpc) |

- **The stacked x1 density is a clean bar elongated along x at every point.** Its extent matches the main-body edge.
- **p99.5 falls on the main body only where the tail is tiny** (idx 192: 4.15 kpc). Where a separate tail family exists,
  p99.5 lands on it (423: 6.12; 506: 6.83).
- **The tail orbits are rounder** than the outer bar body: y_max/x_max median 0.72–0.96 against 0.64–0.67 for the outer
  bar orbits. But the full ranges overlap (main body 10–90%: 0.35–0.93), so an elongation cut does not separate them
  cleanly.
- **Tolerance 0.1 instead of 0.2** keeps 78–96% of the x1 orbits and moves p99.5 by −0.24 to +0.15 kpc. It does not
  remove the tail families (506: 6.84).
- **So the posterior L_dyn ≈ 6.1 kpc (with the term) is partly a tail-family number.** The main-body edges at the
  good-fit points are 4.2–5.2 kpc.
- **Choices for the user** (not decided): keep p99.5 as defined; take the main-body edge (e.g. p99.5 below the first
  significant R_apo gap); use p95/p99; or add a per-orbit shape or libration criterion.


## 2026-12-06 (late morning) — Decision (user): drop the second apocentre peak of the x1 orbits. L_dyn ≈ 4.9 (4.4–5.8) kpc with the stationarity term, 4.5 (4.0–5.2) without

**User:** many points show a bimodal x1 R_apo distribution; "a bar should not form with two bimodal radii", so neglect the
second peak and "remove all the stars in the second peak if there is a discontinuity".

**Decision (user):** L_dyn = p99.5 of R_apo over the x1 orbits inside the first discontinuity of their R_apo distribution.

**Rule** (`x1_main_body.main_body_cut`, fixed before it was applied to the design):
- Histogram R_apo of the x1 orbits in 0.1 kpc bins.
- Going outward from the fullest bin, a discontinuity is the first run of ≥ 2 consecutive bins with ≤ 2 orbits each, with
  ≥ 10 orbits beyond it (a second group, not a thinning tail).
- Every x1 orbit at or beyond the start of the gap is removed. With no discontinuity, nothing is removed.
- **Sensitivity variants:** looser (2 bins ≤ 3, ≥ 5 beyond); stricter (3 bins ≤ 1, ≥ 20 beyond); tolerance 0.1.

**Scripts:**
- `bar_dynamical_length_main_body_dr4_frame8.py` → `results/gaia_dr4_mira_lmcw0686_hunter24_frame8/{dynamical_length_main_body_by_point.csv, dynamical_length_main_body_posterior.json, dynamical_length_main_body_log.txt}`.
- `plot_x1_orbits_main_body_dr4_frame8.py 112 293 423 506 287 504 744`.

**Figures:**
- `figures/dr4_mira_hunter24_bar_dynamical_length_second_apocentre_peak_removed.png`: per point before vs after, the
  posterior, and sensitivity.
- `figures/dr4_mira_hunter24_x1_apocentre_histograms_best_points_with_discontinuity_cut.png`: the 11 points within
  Δ ln L < 2, geo20, with the term.
- `figures/dr4_mira_hunter24_x1_orbits_kept_and_removed_second_apocentre_peak.png`: stacked densities of the kept and
  removed orbits.

**Across the design:** 246 of 1024 points have a discontinuity. They remove a median of 33 orbits (10–206); the median gap
starts at 3.90 kpc.

**Posterior of L_dyn** [kpc] (GP emulator of the per-point value on the posterior chains):

| posterior | all x1 (before) | second peak removed (default) | looser rule | stricter rule | default, tol 0.1 |
|---|---|---|---|---|---|
| geo20, kinematics + stationarity (τ 0.1) | 6.07 (4.79–6.67) | **4.91 (4.40–5.79)** | 4.90 (4.39–5.72) | 5.17 (4.53–6.18) | 4.94 (4.42–5.79) |
| 0.3 kpc, kinematics + stationarity (τ 0.1) | 5.87 (4.70–6.67) | **4.86 (4.36–5.76)** | 4.85 (4.36–5.69) | 5.12 (4.49–6.09) | 4.89 (4.38–5.76) |
| geo20, kinematics only | 4.71 (4.09–6.17) | 4.51 (4.04–5.17) | 4.48 (4.01–5.16) | 4.57 (4.08–5.37) | 4.61 (4.09–5.27) |
| 0.3 kpc, kinematics only | 4.59 (3.97–5.86) | 4.42 (3.94–5.17) | 4.40 (3.92–5.16) | 4.50 (3.97–5.33) | 4.50 (3.95–5.29) |

**Without the emulator:** the design points within Δ ln L < 2 of the best (with the term) give:
- geo20, 11 points: median 4.71 (3.99–6.13), against 5.38 (3.99–6.83) before;
- 0.3 kpc, 8 points: 4.71 (4.15–5.12), against 5.61 before.

Six of the 11 geo20 points have a discontinuity:

| idx | Δ ln L (geo20) | Ω_b, S, bar_frac | gap at | removed | p99.5 before → after |
|---|---|---|---|---|---|
| 192 | 0.00 | 31.5, 0.90, 1.25 | none | 0 | 4.15 → 4.15 |
| 221 | 0.22 | 24.7, 1.15, 0.58 | none | 0 | 4.71 → 4.71 |
| 293 | 0.57 | 28.7, 1.16, 0.91 | 4.9 | 15 | 4.78 → 4.71 |
| 423 | 0.64 | 34.6, 1.16, 1.18 | 4.9 | 130 | 6.12 → 4.64 |
| 112 | 1.08 | 33.0, 0.96, 1.47 | 4.6 | 45 | 5.38 → 4.42 |
| 506 | 1.24 | 29.7, 1.65, 0.83 | 5.3 | 83 | 6.83 → 5.12 |
| 287 | 1.47 | 30.6, 1.57, 0.78 | 5.1 | 105 | 6.75 → 4.87 |
| 400 | 1.68 | 32.7, 0.88, 1.15 | none | 0 | 3.99 → 3.99 |
| 744 | 1.82 | 36.0, 1.25, 1.26 | none | 0 | 6.13 → 6.13 |
| 994 | 1.84 | 25.1, 1.13, 0.66 | none | 0 | 4.58 → 4.58 |
| 504 | 1.86 | 35.2, 1.07, 1.39 | 4.9 | 104 | 5.84 → 4.71 |

**What it shows:**
- **The removed orbits are a ring, not the bar,** at all six points with a cut: a closed ellipse of about
  ~~12–14 × 9–10 kpc (semi-axes ≈ 6–7 × 4.5–5 kpc)~~ **CORRECTED** (measured, not by eye: per-point medians x_max
  5.39–6.75, y_max 4.19–5.45 kpc; `x1_removed_ring_geometry_and_resonances.txt`), elongated along the bar, sometimes with
  clumps at the bar ends.
  The kept x1 orbits are a clean bar inside the p99.5 circle.
- **The rule does not depend much on its parameters.** The looser rule changes the posterior median by ≤ 0.02 kpc, the
  stricter one by +0.26, and tolerance 0.1 by +0.03.
- **Missed by the rule: idx 744.** Its R_apo distribution has a dip at ~4.9–5.1 kpc (≈ 5 orbits per bin) and a second
  bump at 5.3–6.0 kpc (≈ 20–30 per bin), but the gap never empties to ≤ 2 per bin. So it is not cut, and p99.5 stays at
  6.13. A dip-based rule (a minimum below some fraction of the second peak) would catch it; not done, the user's decision.
- **The 84th percentile is still 5.8 kpc** with the term. Partly from points like 744, and partly from the GP smoothing a
  per-point value that jumps where the rule switches on (emulator caveat). The design-point check is narrower on 0.3 kpc
  (4.15–5.12).
- **Without the term L_dyn barely changes** (4.71 → 4.51): the slow/weak-bar points rarely have a second peak.

**Correction (figure display):**
- **Defect:** the stacked-density panels of `plot_x1_orbits_dr4_frame8.py` used a log colour scale starting at 1 sample
  per pixel, which the colour map draws white. Pixels with a single sample were invisible, so the R_apo > 6 kpc tail
  panels under-showed the tail orbits (e.g. idx 293 showed ~10 dots for 15 orbits × 15 snapshots).
- **Fix:** the scale now starts at 0.5. `figures/dr4_mira_hunter24_x1_orbits_apocentres_and_stacked_density.png` was
  redrawn.
- **Unchanged:** none of the numbers in the 2026-12-06 "x1 orbits by eye" entry. The tail orbits look more clearly like
  rings in the redrawn figure.


## 2026-12-06 (afternoon) — Catch-up check: four claims withdrawn; our "x1" is Zhang et al.'s "bar stars"; the frequency estimator agrees with NAFF, but the 1 Gyr baseline and the missing shape / regularity tests let round and irregular orbits in

**User:**
- Re-read the transcripts and PROGRESS; check the scripts and figures just made for past mistakes and for style.
- Then compare our orbit classification and frequency computation with the literature, including Valluri et al.'s
  tools: "many of your outskirt x1 orbits seem to be fat and round", so the frequency computation is suspect.

**Re-read:** all 271 user messages; PROGRESS (conventions, the pipeline entry, the x1 / dynamical-length entries of
2026-11-07 / 08, the figure-correction entries of 2026-12-04, everything since); CLAUDE.md and the memory feedback files.

**Withdrawn or corrected,** each marked in place above:
1. **423's tail** "clumped at x ≈ ±6, y ≈ 0 near corotation" was a display artefact; it is an elliptical ring.
2. **"So they are bar-supporting in those potentials"** (the 6–7 kpc x1 orbits) is withdrawn: they are a ring around the bar.
3. **"near the OLR"** is withdrawn: the OLR is at 10.8–12.8 kpc, and the 16–19 kpc orbits lie beyond it.
4. **The stationarity term's +1.4 kpc** was mostly the ring orbits; it is +0.4 kpc with them removed.
5. **The ring's size** is now measured: x_max 5.39–6.75, y_max 4.19–5.45 kpc.

`x1_removed_ring_geometry_and_resonances.py` → `results/gaia_dr4_mira_lmcw0686_hunter24_frame8/x1_removed_ring_geometry_and_resonances.txt`:

| design point | R_CR | R_OLR | removed ring: median x_max, y_max | x1 without the 7 kpc cut: p99.5 R_apo |
|---|---|---|---|---|
| 192 | 7.26 | 11.78 | — | 16.67 |
| 293 | 7.96 | 12.78 | 6.06, 5.45 | 18.32 |
| 423 | 6.60 | 10.84 | 5.76, 4.27 | 16.26 |
| 112 | 6.92 | 11.30 | 5.39, 4.59 | 16.44 |
| 506 | 7.70 | 12.40 | 6.75, 4.85 | 18.89 |
| 287 | 7.48 | 12.08 | 6.59, 4.85 | 18.52 |
| 504 | 6.48 | 10.70 | 5.60, 4.19 | 16.26 |

**Figure style fixed** (same mistakes as on 2026-12-04):
- the shorthand "geo20" in legends is now "geometric 20 rings", "tau" is now τ, and "idx" is now "design point";
- legends were moved off the data ("…second_apocentre_peak_removed": both legends below the panels; the x1 histogram
  panels: upper right);
- "1 orbits" is now "1 orbit";
- the colour-bar label is clearer.

The redrawn figures carry the same numbers. `bar_dynamical_length_dr4_frame8.py` now keeps the columns added by later
checks when it rewrites `dynamical_length_by_point.csv`.

**Literature** (a reading agent; the key quotes were checked against the LaTeX sources):

| paper | frequencies | ratio cut | what the cut defines | x1 test on top | bar length |
|---|---|---|---|---|---|
| Zhang et al. 2024 | "FFT of the time series in R and X coordinates", primary peak; 2 Gyr (sims), 1 Gyr (MW) | Ω_R/Ω_x ∈ 2 ± 0.2, r_apo < 7 kpc (sims); **< 6 kpc for the MW** | **"bar stars"** ("to remove the disc contamination … by coincidence") | Petersen et al. (2021) k-means on 20 apocentres + visual check: 625 of 1997 MW bar stars are x1; ~90% have Ω_X/Ω_Y ≈ 1 ("x1 orbit candidates") | "radius spanned by x1 orbits", R_x1 ~ 3.8 kpc |
| Lucey et al. 2023 | SuperFreq (NAFF), Cartesian, rotating frame, 1 Gyr at 1 Myr | Ω_y/Ω_z > Ω_x/Ω_z + 0.1 (off the Ω_x = Ω_y line) | "bar stars" | none; their length "excludes x1 orbits which have Ω_y/Ω_x = 1" | **99.5th percentile** of the bar stars' apocentres |
| Portail, Wegg & Gerhard 2015 | FFT highest peak of real x, z, r; 50 dynamical times | f_r/f_x ∈ 2 ± 0.1 | "bar particles … elongated along the bar major or intermediate axis" | — | — |
| Valluri et al. 2016 (+ VM98, Valluri+10) | NAFF on x + i v_x etc., rotating frame, ≥ 20 periods ("exclude all orbits … integrated for less than 20 orbital periods") | x1 parents: |Ω_φ/Ω_R − 1/2| < 10⁻³, and thick orbits still pass | — | Ω_x/Ω_y ~ 1 and Ω_y/Ω_z < 0.7, a shape / J_z test; chaos when the drift log Δf > −1.2 | — |
| Gajda et al. 2016 | DFT + refinement | 85% of particles at the cylindrical 2:1 | — | ω_y/ω_x = 1 ± 0.035 **and** A_y/A_x < 0.15; only 8% are x1 | — |
| Beraldo e Silva et al. 2023 | NAFF, ≥ 20 periods | ILR to ± 0.0025 / 0.01 | — | notes that chaotic "hot" orbits sit on the ratio | — |
| Petersen et al. 2021 / 2024 | no frequencies | — | — | k-means apocentre clustering | longest x1; fixed potentials "will overestimate" |

**What follows for us:**
- **Wrong label.** Our "x1" (ratio + apocentre cut) is Zhang et al.'s "bar stars". Their x1 is a second step.
- **Hybrid statistic.** Our p99.5 is Lucey et al.'s statistic, but taken on Zhang et al.'s selection, so it matches
  neither paper's definition.
- **DISCREPANCY to settle (user).** The paper says real R and X; our pipeline uses the complex `_withv` signals. The
  2026-11-07 entry and `integrate_orbit_frequencies.py` say "`_withv` is the one Zhang et al. use", based on the OSARG
  cluster code. It matters (`x1_real_vs_complex_frequencies.py`, 11 best points):
  - real coordinates select 38% more bar stars (median 7504 vs 5447);
  - p99.5 is 6.38 vs 5.38 kpc;
  - with real coordinates the gap rule removes nothing (6.38 vs 4.71 after removal);
  - with Zhang et al.'s Milky Way cut (r_apo < 6 kpc) the real-coordinate p99.5 is 5.82.

**Is our frequency estimator wrong? No.** `naff_port.py` is a NumPy port of SuperFreq (Laskar's NAFF as in Valluri &
Merritt 1998). Self-test: lines 1.0, −1.13, 3.0 recovered to 1e-6 in 10 periods.
- **Set-up** (`x1_frequency_check_against_naff.py`):
  - design points 192 and 423, 4 classes, up to 120 orbits each;
  - re-integrated from the same initial conditions for 10 Gyr at 1 Myr;
  - the first 1 Gyr reproduces the stored tables to 3.8e-6.
- **Outputs:** `results/gaia_dr4_mira_lmcw0686_hunter24_frame8/x1_frequency_check_naff{.csv,_log.txt}`;
  `figures/dr4_mira_hunter24_x1_frequency_check_ours_vs_naff.png`; `figures/dr4_mira_hunter24_x1_orbit_gallery_by_shape.png`.

| point, class (share of x1) | n | same x1 call, ours vs NAFF, same 1 Gyr | median \|ΔΩ_x\|/Ω_x | still x1 at 10 Gyr (NAFF) | regular (drift < −2) | apocentre alignment ⟨cos 2φ⟩, 10 Gyr | NAFF f_y/f_x within 0.1 of 1 |
|---|---|---|---|---|---|---|---|
| 192 fat/round, R_apo > 3, y/x > 0.75 (3.0%) | 120 | 1.00 | 0.21% | 0.94 | 0.79 | 0.63 | 0.99 |
| 192 elongated, R_apo > 3, y/x < 0.5 (7.0%) | 120 | 1.00 | 0.09% | 0.89 | 0.36 | 0.97 | 0.98 |
| 192 inner, R_apo < 2.5 (57.7%) | 120 | 0.94 | 0.09% | **0.41** | 0.24 | 0.23 | 0.55 |
| 192 not x1 | 120 | 0.97 | 0.32% | 0.08 | 0.24 | 0.11 | 0.85 |
| 423 fat/round (1.1%) | 55 | 0.87 | 0.74% | **0.55** | 0.38 | 0.22 | 0.95 |
| 423 elongated (7.9%) | 120 | 1.00 | 0.14% | 0.97 | 0.61 | 0.98 | 1.00 |
| 423 inner (51.5%) | 120 | 0.92 | 0.11% | **0.48** | 0.20 | 0.24 | 0.62 |
| 423 not x1 | 120 | 0.87 | 0.26% | 0.12 | 0.13 | 0.16 | 0.79 |

**What it shows:**
- **The estimator is not the problem.** On the same 1 Gyr series, ours and NAFF agree on Ω_x to 0.09–0.74% (median) and
  make the same x1 call for 87–100% of orbits.
- **The fat/round outer orbits at the best point (192) are real, regular 2:1 orbits:**
  - 94% stay at 2:1 over 10 Gyr, with drift ~10⁻³ and f_x = f_y;
  - they are round loops, and Ω_R/Ω_x = 2 is true for every loop in the rotating frame, round or elongated;
  - the criterion does not test elongation, so this is a classification problem, not a frequency one.
- **The weak points are the 1 Gyr baseline and the missing regularity / shape tests:**
  - about half the inner "x1" (51–58% of all x1) and 45% of 423's round ones leave 2:1 when integrated 10 Gyr;
  - they are mostly irregular (drift R > −2 for 76–80%);
  - their apocentres point nowhere in particular (⟨cos 2φ⟩ 0.22–0.24 against 0.97–0.98 for elongated x1);
  - the literature asks for ≥ 20 periods and a chaos filter.
- **NAFF over 10 Gyr also misleads for irregular orbits:** its strongest non-zero line is sometimes a slow drift of the
  guiding radius (ratio ≈ 0.01).
- **L_dyn:** the irregular inner orbits do not set p99.5; the round outer loops and the ring can.

**Proposed, not run (user to decide):**
- **(a) Regularity + shape filter at the 11 near-best points.** Re-integrate the log P ≤ 2.6 stars for 10 Gyr in chunks
  and measure frequencies with our estimator on both halves (drift; cheap, and it agrees with NAFF). Record 20 apocentres
  per orbit for the Petersen et al. k-means x1 test (Zhang et al.'s second step), then recompute R_x1 and p99.5.
  Estimate: ~7 min integration plus ~5 min analysis per point with 4 threads, so ~2.2 h for 11 points; memory ~1 GB per
  chunk.
- **(b) Settle real vs complex signals.**
- **(c) Tolerance ±0.1** (Portail, Parul).
- **(d) Report the length as Zhang et al. do** (the extent of the k-means x1 orbits), or as Lucey et al. (p99.5 of their
  Cartesian bar stars), rather than the hybrid.


## 2026-12-06 (late afternoon) — Decisions (user): complex signals, tolerance ±0.1, regularity + shape filter. x1 length at the posterior-carrying points: 4.26 (3.97–4.34) kpc

**Decision (user):**
- "stay in the imaginary space": frequencies from R + i v_R and x + i v_x, not the real coordinates of the Zhang et al.
  (2024) text.
- Tolerance |Ω_R/Ω_x − 2| ≤ 0.1 ("what I preferred all the time").
- Apply the regularity and shape filters at the libraries that matter most for the posterior.
- Keep removing the second R_apo peak at a discontinuity (decision of 2026-12-06 late morning).

**Points:** the 11 design points within Δ ln L < 2 of the best on geometric 20 rings with the stationarity term (τ 0.1).
They include all 8 such points of the 0.3 kpc grid.

**Scripts and outputs:**
- `bar_x1_regular_and_shape_filter_dr4_frame8.py`, chain `run_x1_filter_dr4_frame8.sh`: 2 workers × 4 threads under the
  memory guard, 26 min.
- Per orbit: `~/mira_dr4_runs/<run>/x1_filter_NNNN.npz`. Summary:
  `results/gaia_dr4_mira_lmcw0686_hunter24_frame8/x1_filter_summary.csv`.
- `x1_filter_second_peak_and_shape_stats.py` → `x1_filter_second_peak_and_shape_stats.{csv,txt}`.
- `plot_x1_filter_dr4_frame8.py` → `figures/dr4_mira_hunter24_x1_regularity_and_shape_filter_stacked_density.png` and
  `…_lengths_by_point.png`.

**Selection, per orbit.** Every log P ≤ 2.6 star with 1 Gyr r_apo < 7 kpc (25.9–28.3k per point) is re-integrated from
the run's initial condition in the point's potential and frame for 10 Gyr at 1 Myr.
1. **Bar candidate** (Zhang et al. 2024's "bar stars"): our estimator on the full 10 Gyr (it agrees with NAFF to
   0.1–0.7%); |Ω_R/Ω_x − 2| ≤ 0.1 and r_apo(10 Gyr) < 7 kpc.
2. **Regular** (Valluri et al. 2010, 2016, App. A): Ω_x and Ω_R measured on the two 5 Gyr halves;
   log₁₀|ΔΩ/Ω| ≤ −1.2 for both.
3. **x1 shape** (Petersen et al. 2021, App. A / Table 2; Zhang et al. 2024's x1 step):
   - apocentres of R(t), in consecutive windows of 20;
   - per window, k = 2 k-means on the apocentres' (x, y);
   - pass if ⟨φ_bar⟩ (max over the clusters of the mean angular distance of the apocentres from the bar major axis)
     ≤ π/6, ⟨σ_R⟩ ≤ 0.1 a with a = 2.6 kpc (ASSUMED Milky Way disc scale length) → 0.26 kpc, and ⟨σ_φ⟩ ≤ π/16;
   - x1 if ≥ 90% of the orbit's windows pass (10 per orbit, median).
   - Unit test: synthetic x1 apocentres give ⟨φ_bar⟩ 0.008, σ_φ 0.01 (pass); precessing ones 0.9–1.1 (fail); minor-axis
     ones 1.56 (fail).
4. **Second R_apo peak removed** (`x1_main_body`, default rule). Then L = p99.5 of the x1 R_apo.

**Per point** (counts: candidates → regular → x1):

| point | Δ ln L | Ω_b, S, bar_frac | candidates → regular → x1 | x1 / regular | x1 p99.5 (after second-peak rule) | x1 max | before: 1 Gyr, tol 0.2, no filter, p99.5 |
|---|---|---|---|---|---|---|---|
| 192 | 0.00 | 31.5, 0.90, 1.25 | 3879 → 1971 → 544 | 0.28 | 3.97 | 5.95 (one orbit) | 4.15 |
| 221 | 0.22 | 24.7, 1.15, 0.58 | 4748 → 2763 → 640 | 0.23 | 4.27 | 4.71 | 4.71 |
| 293 | 0.57 | 28.7, 1.16, 0.91 | 4127 → 2379 → 734 | 0.31 | 4.34 | 4.51 | 4.78 |
| 423 | 0.64 | 34.6, 1.16, 1.18 | 3529 → 1980 → 620 | 0.31 | 4.26 | 4.35 | 6.12 |
| 112 | 1.08 | 33.0, 0.96, 1.47 | 3614 → 1897 → 576 | 0.30 | 4.25 | 4.29 | 5.38 |
| 506 | 1.24 | 29.7, 1.65, 0.83 | 4275 → 2928 → 771 | 0.26 | 4.58 | 6.95 (two orbits) | 6.83 |
| 287 | 1.47 | 30.6, 1.57, 0.78 | 3958 → 2726 → 693 | 0.25 | 4.28 | 6.84 (one orbit) | 6.75 |
| 400 | 1.68 | 32.7, 0.88, 1.15 | 3394 → 1710 → 429 | 0.25 | 3.80 | 3.83 | 3.99 |
| 744 | 1.82 | 36.0, 1.25, 1.26 | 3619 → 1979 → 598 | 0.30 | 6.13 → **3.76** (gap at 3.8–4.2 kpc; 57 removed) | 6.21 | 6.13 |
| 994 | 1.84 | 25.1, 1.13, 0.66 | 4554 → 2536 → 626 | 0.25 | 4.18 | 4.44 | 4.58 |
| 504 | 1.86 | 35.2, 1.07, 1.39 | 4080 → 2296 → 793 | 0.35 | 4.32 | 4.38 | 5.84 |

**Weighted over the 11 points** (weights exp(−Δ ln L); a crude stand-in for the posterior, since only these points have
the filtered length):
- **x1 p99.5 after the second-peak rule: 4.26 kpc (16–84%: 3.97–4.34), range 3.76–4.58.**
- Without the rule: the same median and 16–84%, range to 6.13.
- x1 max: 4.71 (4.35–5.95). The maximum is set by single orbits and is not robust.
- Before any filter (1 Gyr, tol 0.2): 4.78 (4.15–6.12).
- For comparison, Zhang et al. (2024): R_x1 ~ 3.8 kpc (Sormani+22, Ω_b 34.1) and kinematic R_b ≈ 4.0.

**Robustness of the selection** (median over the points):

| variant | n_x1 | x1 p99.5 | median \|Δ p99.5\| vs default |
|---|---|---|---|
| default | 626 | 4.27 | — |
| drift ≤ −2 | 526 | 4.28 | 0.01 |
| ⟨φ_bar⟩ ≤ π/8 (Petersen et al. 2024) | 626 | 4.27 | 0.00 |
| ⟨σ_R⟩ ≤ 0.2 / 0.5 kpc | 554 / 726 | 4.28 / 4.26 | 0.01 / 0.00 |
| all windows pass | 596 | 4.28 | 0.00 |
| first 20 apocentres only (as Zhang et al. 2024) | 903 | 4.34 | 0.05 |
| x1 + "other bar" (⟨σ_φ⟩ ≤ π/8) | 994 | 4.61 | 0.29 |

Independent shape statistics, not used in the selection (medians per point):

| | y_max/x_max | apocentre alignment ⟨cos 2φ⟩ |
|---|---|---|
| x1 | 0.39–0.49 | 0.97–0.99 |
| regular candidates rejected by the shape test | 0.64–0.78 | 0.47–0.78 |
| chaotic candidates | 0.71–0.83 | 0.38–0.59 |

- **A_y/A_x from our FFT amplitudes does not separate the classes** (x1 0.55–0.73, rejected 0.57–0.86). Gajda et al.'s
  A_y/A_x < 0.15 (their "very elongated" x1) would remove nearly all our x1, so it is not used.
- **The x1 share of regular candidates is 23–35%.** Zhang et al. (2024) found 625 of 1997 Milky Way bar stars to be x1
  (31%), without a drift filter.

**What the figures show:**
- **The x1 stacked density is a clean, elongated bar with an empty centre** (loops), ending at ~4–4.6 kpc.
- **The rejected regular candidates** are fat, round loops plus the outer ring at 423 and 506.
- **The chaotic candidates** (35–50% of candidates) are a centrally concentrated, bar-shaped blob.

**Limits:**
1. **The shape test keeps x1-family loops outside the bar body** if their apocentres sit on the bar axis. At 744: a group
   of 40 orbits at 4.2–4.7 kpc and a ring of 16 at 5.5–6.2 kpc, beyond an empty gap at 3.8–4.2 kpc. The second-peak rule
   removes both.
2. **Frozen potential** (Petersen et al. 2024, §6): "fixed-potential integration finds possible x1 orbits out to 2R_d,
   while the maximal x1 found in the self-consistent simulation at the same time is 1.3R_d". We use the orbits of observed
   stars, not a launch grid, which avoids the theoretical-maximum problem. But marginally trapped orbits stay trapped in a
   frozen potential.
3. **Chaotic orbits are excluded,** although sticky chaotic orbits can support the bar (Abbott et al. 2017 also drop them).
4. **The selection function acts on which orbits exist.** On t = 7 it biased the unfiltered p99.5 by +2.3%. The filtered
   length is not yet validated on a mock with a known bar; t = 7 / Au18 are on the drive.
5. **a = 2.6 kpc is an assumption,** but σ_R 0.2–0.5 kpc moves p99.5 by ≤ 0.01.

Literature robustness: Petersen et al. (2021) quote false-positive and false-negative rates of ~1% from varying the window
and visual inspection, with thresholds "largely model-independent". Petersen et al. (2024) quote ~1% contamination with
⟨θ_bar⟩ ≤ π/8, σ_θ ≤ π/16.


## 2026-12-06 (evening) — Decision (user): the dynamical bar length is measured with this x1 pipeline; the percentile hardly matters once there is one R_apo peak

**Decision (user):** "these limitations can be tolerated … the selection of x1 orbits looks robust enough. I would agree to
measure the dynamical length with this pipeline." Switching between 99.5%, 99% and 98% "should not matter much if there is
only one peak in R_apo; they mainly exclude the higher peaks."

**THE PIPELINE for the dynamical bar length:**
1. Re-integrate the stars (1 Gyr r_apo < 7 kpc) for 10 Gyr at 1 Myr in the trial potential and frame.
2. Bar candidates: |Ω_R/Ω_x − 2| ≤ 0.1 from the complex signals R + i v_R and x + i v_x over 10 Gyr, and r_apo < 7 kpc.
3. Regular: Valluri drift ≤ −1.2 for Ω_x and Ω_R between the 5 Gyr halves.
4. x1: Petersen et al. (2021) apocentre k-means, with ⟨φ_bar⟩ ≤ π/6, ⟨σ_R⟩ ≤ 0.26 kpc and ⟨σ_φ⟩ ≤ π/16, in ≥ 90% of the
   20-apocentre windows.
5. Remove the second R_apo peak at a discontinuity (`x1_main_body`).
6. L_dyn = p99.5 of the x1 R_apo.

Scripts: `bar_x1_regular_and_shape_filter_dr4_frame8.py`, `x1_filter_second_peak_and_shape_stats.py`.

**Percentile check** (`x1_filter_percentile_check.py` → `results/gaia_dr4_mira_lmcw0686_hunter24_frame8/x1_filter_percentile_check.{csv,txt}`):

| statistic (weights exp(−Δ ln L), 11 points) | value [kpc] |
|---|---|
| p99.5 | 4.26 (16–84%: 3.97–4.34) |
| p99 | 4.13 (3.95–4.29) |
| p98 | 4.07 (3.92–4.25) |
| p95 | 4.00 (3.88–4.17) |

- **Per point, p99.5 − p98** has a median of 0.07 kpc. The largest is 0.30 at point 221 (the slow/weak bar, Ω_b 24.7,
  bar_frac 0.58), whose x1 R_apo distribution thins out gradually.
- **Adopted value: L_dyn ≈ 4.3 kpc (16–84%: 4.0–4.3).** It is from the 11 posterior-carrying points of the 8-parameter
  Hunter+24 fit with the stationarity term (τ 0.1).
- **Open:** validation on t = 7 / Au18 (the drive); a posterior-weighted version beyond the 11 points if needed.


## 2026-12-06 (evening) — Decision (user): the dynamical bar length is p99 (not p99.5) of the filtered x1 apocentres: L_dyn = 4.13 (3.95–4.29) kpc

**User:** "Maybe change the criteria to be 99% would be better."

**Decision (user):** L_dyn = the 99th percentile of R_apo of the x1 orbits. Everything else in the pipeline stays as in the
previous entry. This replaces p99.5 (user, 2026-11-08) for the dynamical length.

**Values** (`results/gaia_dr4_mira_lmcw0686_hunter24_frame8/x1_filter_percentile_check.{csv,txt}`, unchanged numbers):
- **L_dyn = 4.13 kpc (16–84%: 3.95–4.29)**, weighted by exp(−Δ ln L) over the 11 posterior-carrying points.
- Per point it ranges 3.75–4.53 kpc:

| point | 192 | 221 | 293 | 423 | 112 | 506 | 287 | 400 | 744 | 994 | 504 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| p99 [kpc] | 3.95 | 4.13 | 4.29 | 4.23 | 4.22 | 4.53 | 4.24 | 3.79 | 3.75 | 4.11 | 4.31 |

- p99.5 gave 4.26 (3.97–4.34).


## 2026-12-06 (evening) — Why the stationarity term pins Ω_b in Sormani+22 but not in Hunter+24: the term only fixes bar strength; at a strong bar Sormani+22's kinematic χ² rises on the slow side and Hunter+24's is flat

**User:** why is the bar-strength / pattern-speed degeneracy removed so well in Sormani+22 but not in Hunter+24, and which
difference between the potentials causes it?

**Scripts and outputs:**
- `family_degeneracy_comparison_dr4.py` → `results/family_degeneracy_comparison_dr4.{json,txt}` and
  `figures/dr4_mira_sormani22_vs_hunter24_degeneracy_diagnostics.png`.
- v_c split by component: `results/family_vc_components_dr4.txt`.
- Inputs: both DR4 libraries use the **same 832-point design**, compared point by point at identical (Ω_b, φ_b, S,
  bar_frac); symmetrised χ², geometric 20 rings, |z| < 2, each family's T1 (6.02 / 5.76); the plain stationarity ratio.

**1. The trial families differ ONLY in the axisymmetric background.**
- **Same perturbation:** both rescale bar_frac·[Φ_baryon(x/S) − Φ_baryon,axi(x/S)]. Discs and central masses are
  axisymmetric and cancel, so the perturbation is the Sormani+22 / Portail+17 bar in both (2026-11-21).
- **Both halos are spherical** (project rule).
- **Background components:** Sormani+22 = halo + CMC + one disc with a 4.7 kpc hole. Hunter+24 = halo + SgrA* + NSC +
  NSD + thin/thick discs with a 2.7 kpc hole + HI/H₂.

| R [kpc] | 0.5 | 1 | 1.5 | 2 | 2.5 | 3 | 3.5 | 4 | 5 | 6 | 8 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| v_c Sormani+22 | 171 | 192 | 196 | 195 | 193 | 198 | 204 | 209 | 220 | 229 | 239 |
| v_c Hunter+24 | 150 | 180 | 192 | 196 | 199 | 207 | 213 | 218 | 225 | 228 | 229 |
| Δv_c² (H24 − S22) from the fixed part | +8417 | +5823 | +4557 | +3295 | +1972 | +643 | −640 | −1834 | −3869 | −5378 | −6917 |
| Δv_c² from the axisymmetrised baryons | −15059 | −10358 | −6167 | −2628 | +424 | +2873 | +4578 | +5574 | +5853 | +4790 | +2242 |

- **Shape:**
  - Hunter+24 is lower inside 1.5 kpc and higher at 2.5–5 kpc (+6 to +9 km/s at 2.5–4 kpc). Sormani+22 has a plateau and
    dip at 1.5–2.5 kpc, then a steep rise.
  - The Hunter+24 baryons are heavier at 2.5–6 kpc and lighter inside 2 kpc. *Inference from the component lists:* the
    smaller disc hole and the gas discs at 2.5–6 kpc; a lighter inner bulge component offset by SgrA*/NSC/NSD in the
    fixed part.
- **Resonances at Ω_b 32 / 34** (Sormani+22 vs Hunter+24): ILR 1.89 / 1.74 vs 1.55 / 1.39; 4:1 3.98 / 3.70 vs
  4.28 / 3.95; CR 7.41 / 6.91 vs 7.16 / 6.73 kpc.
- **Bar force Q_T** at bar_frac 1, S 1, R = 1–3 kpc: 0.24 / 0.28 / 0.31 vs 0.21 / 0.27 / 0.28 (more axisymmetric force
  in Hunter+24 at 2.5–5 kpc).

**2. The stationarity term behaves the same in both families: it measures bar strength, hardly Ω_b.**

| bar_frac | Sormani+22: ratio Ω < 30 / > 32 | d ln ratio per +10 km/s/kpc | Hunter+24: ratio Ω < 30 / > 32 | d ln ratio per +10 |
|---|---|---|---|---|
| 0.25–0.6 | 0.66 / 0.46 | −0.18 | 0.63 / 0.42 | −0.23 |
| 0.9–1.2 | 0.88 / 0.90 | −0.04 | 0.89 / 0.83 | −0.08 |

So the term removes weak bars in both and then leaves Ω_b to the kinematics.

**3. The difference is the kinematic χ² at a strong bar.**

Max ln L_kin per 2.5 km/s/kpc bin, bar_frac 0.9–1.2:

| Ω_b bin centre | 23.8 | 26.2 | 28.8 | 31.2 | 33.8 | 36.2 | 38.8 |
|---|---|---|---|---|---|---|---|
| Sormani+22 | −23.7 | −18.0 | **−7.8** | **−6.3** | −0.8 | 0.0 | −4.8 |
| Hunter+24 | −10.1 | −6.7 | **−2.0** | **−0.3** | −0.2 | −2.9 | −9.2 |

- **In Sormani+22 a strong slow bar is excluded by the kinematics themselves.** With the term (which only removes weak
  bars), Ω_b is pinned at 35.5 ± 1.0 (2026-12-05).
- **In Hunter+24 strong bars at 29–34 fit equally well**, so Ω_b stays 27–34.
- **Without the term, Hunter+24 has a continuous ridge:** the points within 2 of its best span Ω_b 24.4–33.8 with
  bar_frac 0.41–1.14, corr(Ω_b, ln bar_frac) = 0.95.
- **Sormani+22's best points sit only at 34.7–36.6** (bar_frac 1.02–1.13), with the slow/weak mode separate at −2.1.

**4. At the same parameters,** χ²(Hunter+24) − χ²(Sormani+22) has a median of −250 for Ω_b < 30 and +11 for Ω_b > 33:
- Hunter+24 fits slow bars far better than Sormani+22, while both fit fast bars about equally.
- In Sormani+22 the slow-vs-fast preference comes from ⟨v_φ⟩ (m = 0, 2, 4) at 2–3.5 kpc in the midplane (+62 of
  +71 Δχ² on geo20; 2026-12-04 morning, slow/weak vs fast/strong).
- On OSARG stars, the predicted kinematics of the two families respond about equally to a change of Ω_b at a fixed bar
  (2026-11-25: D at −30 / −20 / +20 / +40% = 8.1 / 5.1 / 5.1 / 7.3 vs 8.2 / 5.8 / 5.7 / 6.9). So the difference is
  where the slow models sit relative to the data, not how sensitive the models are.

**Hypothesis, untested:** Hunter+24's higher circular speed at 2.5–5 kpc supplies the ⟨v_φ⟩ at 2–3.5 kpc that
Sormani+22 reaches only with a fast bar, so Hunter+24 no longer penalises slow bars.

**Tests that would establish it** (proposed, not run):
- **(a) Exact χ² split** by block and field (`bimodality_spatial_origin.py`-style, 12 replicates) for the SAME parameter
  pair, a fast strong bar (Ω_b ≈ 35, bar_frac ≈ 1.05) against a slow strong bar (Ω_b ≈ 29, bar_frac ≈ 1.0) at the same
  S and φ_b, in both families. Expect ⟨v_φ⟩ m = 0 at 2–3.5 kpc to carry Sormani+22's penalty and to be ~0 in Hunter+24.
  ~1 h.
- **(b) Component swap:** Sormani+22 with Hunter+24's axisymmetric discs + gas (and the reverse); an Ω_b scan at a
  fixed strong bar (13 values). ~1.5 h.


## 2026-12-06 (night) — Verifying Ω_b with local resonance features: which planes the literature uses (disc and halo), and a test plan (proposed, not run)

**User:** verify our pattern speed by predicting resonance features at the Sun (disc) and in the local halo (Dillamore et
al. 2025). Which plane is standard for the disc in Gaia DR3 work, v_R–v_φ or L_z–J_R? For the halo, the r–v_r chevrons?

**Sources:** a reading agent downloaded the arXiv sources of 35 papers (scratchpad, not in the repo). Key quotes were
re-checked by me in the LaTeX: Dillamore+25's Ω_b = 31.9 (+1.8/−1.9) and its (v_R, L_z/R0) plane; Chiba+21's Hercules
sentence; Trick+19's "best identified in action space"; Drimmel+23's Ω_bar = 38.1 (+2.6/−2), R_CR = 5.4 ± 0.5;
Dillamore+24's chevrons and resonances.

**Disc: not one plane; each has its own job.**
- **Local v_R–v_φ (200–300 pc)**, for quantitative fits of moving groups.
  - Dehnen 2000: Hipparcos, backward integration, Hercules = OLR → 51–54 km/s/kpc.
  - Chiba, Friske & Schönrich 2021: decelerating bar; "reproduces with its corotation resonance the offset and strength of
    the Hercules stream in the local v_R-v_φ plane and the double-peaked structure of mean v_R in the L_z-φ plane"; 35 km/s/kpc.
  - Chiba & Schönrich 2021: 35.5 ± 0.8.
  - Khalil+2024: 37.
  - Lucchini+2023 and Bernet+2024: DR3 wavelet moving groups. Bernet: matching the local velocity distribution "is not
    sufficient … it must also capture its larger-scale variations".
- **(L_z, J_R) or (L_z, √J_R), coloured by ⟨v_R⟩ / inward fraction**, to identify which resonance a feature is, over kpc
  volumes.
  - Trick+2019 and +2021: Hat as OLR → 33–36.
  - Kawata+2021: ~34 or 42, "only a rough fit by eye".
  - Wheeler+2022: 33.5.
- **R–v_φ (plain, or coloured by ⟨v_R⟩)**, to trace ridges across radius: Antoja+18, Kawata+18, Fragkoudi+19, Hunt+19,
  Asano+20.
- **What breaks the slow/fast-bar degeneracy:** variation with azimuth and radius (⟨v_R⟩ in L_z–φ: Chiba+21, Monari+19b,
  Bernet+24, Lucchini+23).
- **Hercules = corotation** gives 33–39 km/s/kpc; Hercules = OLR gives 51–54.
- **Gaia DR3 (Drimmel+23):** Ω_bar = 38.1 (+2.6/−2) from the ⟨V_φ⟩/R curve (they also call it a lower limit).

**Halo: the chevrons are in (r, v_r), but the Ω_b constraints use the v_r ASYMMETRY.**
- **Belokurov+2023:** found the chevrons in (v_r, r); GS/E phase mixing; no bar.
- **Dillamore+2023:** E–L_z ridges; 35–40.
- **Dillamore+2024:** (r, v_r) and (J_φ, J_r) coloured by ⟨v_r⟩; at 35 km/s/kpc the main prograde chevrons match the
  corotation and OLR.
- **Dillamore, Sanders, Belokurov & Zhang 2025**, the quantitative one:
  - **Data and plane:** local velocity space (v_R, L_z/R0), antisymmetric part, |R − R0| < 1 kpc, |φ − φ☉| < π/12,
    |z| < 2 kpc; plus (R, v_R) at 0 < L_z < 500.
  - **Model:** Hunter+24, a bar decelerating at η = 0.003 to 32.5.
  - **Result:** CR and OLR resonant orbits fitted to the asymmetry tracks give **Ω_b = 31.9 (+1.8/−1.9)**; ≈ 37 ± 3
    with a uniform v_c prior.
- **Dillamore & Sanders 2025:** dispersal in (L_z, E) along dE/dL_z = Ω_b; no measurement.

**Our values for comparison:** Hunter+24 with the stationarity term 32.4 (27.9–34.6) (frame free) / 32.2–33.2 (frame
fixed); Sormani+22 35.5 (34.3–36.4).

**A literature-standard prediction needs:**
- **Disc:** a Dehnen or quasi-isothermal DF (σ_R ≈ 35–40 km/s); the bar grown smoothly; backward integration (~4 bar
  rotations, 2 of them growth) or forward test particles (25–50 bar periods); local cuts (ϖ/σ > 5, |z| < 0.5 kpc,
  d < 0.2–0.3 kpc).
- **Halo:** a halo DF in the barred potential, either a constant Ω_b for ~8 Gyr or slowing from 80 at η ≈ 0.003 with
  bar length ∝ 1/Ω_b; data cuts ϖ/σ > 10, D < 15 kpc, |L_z| < 500 (and the [Fe/H] split at −0.7).
- **Tools:** AGAMA supports a time-dependent bar (`scale` / `rotation` arrays, `example_time_dependent_potential.py`).
- **Local data:** none suitable on this machine (only a 200 pc random sample); a Gaia DR3 RVS query is needed.

**Caveats:**
- Our potential is fitted at R < 6 kpc; local features also depend on v_c at R0 and the solar motion (our 8-parameter fit:
  R0 7.87, V☉ 237.5, V☉/R0 30.1).
- No spiral arms in the model.
- Constant vs decelerating Ω_b changes the strength and asymmetry of the features (Chiba+21; Dillamore+24), less their
  location (inference).

**Proposed tests (not run; user to decide):**
1. **Disc, local v_R–v_φ:** backward integration (Dehnen 2000) on a 0.5 km/s grid at the Sun, in our two fitted potentials
   at our Ω_b and at comparison values (e.g. 28, 39, 52). Compare Hercules / Hat / Sirius positions with a Gaia DR3 RVS
   sample (ϖ/σ > 5, d < 200–300 pc). Minutes per model, plus the query.
2. **Disc, extended:** forward test particles; (L_z, J_R) and R–v_φ coloured by ⟨v_R⟩. ~1 h per model.
3. **Halo:** mimic Dillamore+25 (same Hunter+24 family): local (v_R, L_z/R0) antisymmetric map and (R, v_R) tracks.
   Constant vs slowing bar; several hours per model; DR3 RVS halo query.


## 2026-12-06 (night) — Gaia DR4 6D sample for the resonance check: ~70 M stars with an RV and (ϖ − bias)/σ > 5 from the Cambridge WSDB; the zero point from DR4's tentative_parallax_bias (DONE: 70,368,884 stars, 9.52 GB)

**User:**
- Download Gaia DR4 to test whether our pattern speed is consistent with the local disc and halo resonance features.
- Disc in (L_z, J_R).
- Halo contrast maps as Dillamore et al. (2025) Fig. 4 (v_R–v_φ) / Fig. 6 (R–v_R); these are fast, and so is locating the
  resonances (resonant orbits). My earlier "several hours" applied only to a full forward test-particle run.
- Query WSDB in chunks; parallax/error > 5 with a DR4 RV.
- Zero point: correct it or use Bailer-Jones; read the Gaia DR4 / BJ papers on this.
- Authorised to run the full query without asking if the size is acceptable.

**Zero point (read):**
- **DR4 Content & Properties (DPACP-297):** "A parallax bias correction recipe for Gaia DR4 is presented in Lindegren et al.
  (2026) and the values for each source are listed in … gaia_source as tentative_parallax_bias. This value should be
  subtracted from the parallax value to get the corrected parallax. The median parallax bias for Gaia DR4 is −46 µas".
- **DR4 Catalogue validation (DPACP-215, §4.1.1–4.2):**
  - the bias is "of the order −60 µas" and "tentatively modelled as a function of sky position, colour, and magnitude …
    Users are therefore encouraged to consider other ways to estimate the bias";
  - after subtracting it, the open-cluster zero point "stays close to zero" for G > 10.5, with discontinuities of ~0.015 mas
    for very red (BP − RP 2–2.5), bright (G < 10.5) stars;
  - wide binaries improve except for red stars;
  - proper-motion uncertainties are underestimated by ~1.3 (HST comparison).
- **Bailer-Jones et al. (2021, §likelihood):** used the release's own zero-point model ("a more sophisticated parallax
  zeropoint … (Lindegren et al.) … We use this zeropoint correction"; −0.017 mas where G is missing) and did not inflate
  the uncertainties ("there is no clear model, and no recommendation").
- **Adopted:** ϖ_corr = parallax − tentative_parallax_bias. It is the DR4 analogue of what BJ21 did, and needs no DR3 bridge;
  the DR3↔DR4 neighbourhood table is not on WSDB, so Bailer-Jones distances would need the ESA archive.
- **Kept for other recipes:** nu_eff_used_in_astrometry, pseudocolour, astrometric_params, ecl_lat.

**Query** (`gaia_dr4_rv_sample_query.py`):
- **Self-test:** the WSDB examples all pass.
- **Columns:** `gaia_dr4.gaia_source` has 124; we take 28 (`mh` is the [M/H] column, not `mh_gspphot`).
- **Size estimate** from a 0.1% random sample (2,000,033 rows, 676 s; `results/gaia_dr4_rv_plx5_estimate.json`):

  | | rows |
  |---|---|
  | with an RV | 84.0 M |
  | selected | 70.0 M |
  | selected, RUWE < 1.4 | 63.8 M |
  | selected, ϖ/σ > 10 | 60.1 M |
  | distance < 0.5 / 0.5–1 / 1–2 / 2–4 / > 4 kpc | 6.0 / 13.9 / 22.4 / 16.4 / 11.3 M |

  Median tentative bias −0.059 mas; median RV error 4.1 km/s.
- **Size:** ~12 GB in memory, ~11 GB of parquet. Acceptable on disk (335 GB free) but not as one in-memory table, so it is
  stored as a chunked parquet dataset (no merge).
- **Speed:**
  - The table is 1.2 TB, 159.5 M blocks, not clustered (correlation: source_id 0.49, random_index −0.006), with no RV index.
  - random_index chunks would be random page reads (days), so the download uses physical block ranges (PostgreSQL 18 TID
    range scan): 160 chunks of 1 M blocks.
  - Test: 100k blocks, 1.30 M rows, 19,062 selected, 1.3 s.
- **Running since 18:49:**
  - ~26 s and ~70 MB per chunk (chunk 0: 565,441 rows; chunk 1: 501,576), so ~70 min in total.
  - Output: `~/mira_dr4_runs/gaia_dr4_rv_plx5/chunk_NNNN.parquet` + `manifest.json` (row count, unique source_id).
  - Log: `~/mira_dr4_runs/gaia_dr4_rv_plx5/download.log`.
- **DONE 20:12:** 70,368,884 rows in 160 chunks, 9.52 GB, source_id unique (manifest:
  `results/gaia_dr4_rv_plx5_manifest.json`). The 0.1% sample predicted 70.0 M.
- **Incident — the Cambridge VPN dropped at ~19:23:**
  - The download hung after chunk 82 on the dead connection, and WSDB then refused new connections from the home IPv6 and
    IPv4 addresses.
  - Fixed in `gaia_dr4_rv_sample_query.py`: IPv4 only (hostaddr), TCP keepalives, a 10 min statement timeout, and
    reconnect / retry with backoff up to 8 h, also at start.
  - Restarted 19:31; it waited for the VPN and resumed at chunk 83 at ~19:35. No chunk was lost (each is written to .tmp
    and renamed only when complete).
- **Chunk 0 check:**
  - min (ϖ − bias)/σ 5.00; no null RV; [M/H] for 99.6%;
  - distance 5/50/95% 0.48 / 1.71 / 6.09 kpc;
  - 4.9% non-single-star astrometry (`astrometry_origin` ≠ all_source_astrometry), to cut later.


## 2026-12-06 (night) — First look at the local bar-resonance features in Gaia DR4: the low-L_z inward OLR stream ("Beret") lies on our Hunter+24 track at Ω_b = 32.4 (within 0.5 km/s); corotation ("Iphicles") points to 34.7–36.5 before the known offset correction

> **SUPERSEDED (user, same night: "remake these figures with the standard choice … don't trust our results for the solar radius and
> velocity yet").**
> - This entry used each model's own frame: Hunter+24 from our 8-parameter fit (R0 7.87, V☉ 237.5); Sormani+22 at the project
>   default (R0 8.122).
> - The headline "the Beret lies on our Hunter+24 OLR track at 32.4 (within 0.5 km/s)" depended on that untrusted frame. In the
>   standard frame the OLR stream points to 30.3 (Hunter+24) / 31.9 (Sormani+22). See the next entry.
> - The figures with these names were remade in the standard frame; the numbers below are for the old frames.

**User:** test our pattern speeds against the resonance features near the Sun: the disc in (L_z, J_R); the halo as Dillamore
et al. (2025) Fig. 4 / Fig. 6.

**Scripts:**
- `resonance_check_gaia_dr4.py --extract / --plot` → `~/mira_dr4_runs/gaia_dr4_rv_plx5/local_{hunter24,sormani22}.npz`,
  `results/resonance_check_gaia_dr4.json`, `figures/gaia_dr4_bar_resonances_{local_velocity_space,radial_phase_space,disc_action_space}_{hunter24,sormani22}.png`.
- `resonance_check_stream_peaks_gaia_dr4.py` → `results/resonance_check_stream_peaks_gaia_dr4.{json,txt}`,
  `figures/gaia_dr4_low_Lz_stream_peaks_vs_resonance_tracks.png`.

**Data:**
- 70.37 M downloaded; 60.15 M after astrometry_origin = all_source_astrometry and RUWE < 1.4.
- Distance = 1 / (ϖ − tentative_parallax_bias).
- Each model in its own fitted frame and azimuthally averaged potential:
  - Hunter+24: Ω_b 32.38, R0 7.87, v☉ (9.85, 237.46, 6.86);
  - Sormani+22: Ω_b 35.5, R0 8.122, v☉ (12.9, 245.6, 7.78).
- Unit checks: AGAMA ICRS → Galactic agrees with astropy to 1e-6. Circular orbit at R0 (H24): Ω_φ 29.1, κ 40.9, so the Sun is
  just outside CR (r = 0.08).

**Samples:**

| sample | cuts | Hunter+24 frame | Sormani+22 frame |
|---|---|---|---|
| local velocity space (Dillamore Fig. 4) | \|R − R0\| < 1 kpc, \|φ − φ☉\| < π/12, \|z\| < 2 kpc, ϖ/σ > 10 | 30,525,279 | 30,759,992 |
| low-L_z radial phase space (Fig. 6) | 0 < L_z < 500, same volume and cut | 348,008 | 297,561 |
| disc action space | d < 1.5 kpc, \|z\| < 1, ϖ/σ > 5 | 28.6 M (3 M used) | same |

No globular-cluster mask (Dillamore masks GCs within 5 kpc); caveat.

**Resonances:** exact resonant orbits of the azimuthally averaged potential (AGAMA frequencies), as Dillamore's dashed lines:
r = −(Ω_φ − Ω_b)/Ω_R = 0 (CR), 1/4 (4:1 OLR), 1/2 (OLR), 1 (1:1), −1/2 (ILR). No separatrices (trapping widths).

**What the maps show:**
- **Local (v_R, L_z/R0):**
  - The antisymmetric excess reproduces the known features: Hercules (outward, v_R 0–170, L_z/R0 100–200); the Hat / Horn /
    Sirius arcs; and the low-L_z inward stream at (v_R, L_z/R0) ≈ (−150, 50) ("Iphicles"), significant at −log₁₀ p > 10.
  - The CR curve passes through Iphicles in both models.
  - Hercules lies just inside (H24) / just above (S22) the exact CR curve.
- **(R, v_R), 0 < L_z < 500:** the inward chevron (red) follows the CR track over R ≈ 7–10 kpc in both.
- **(L_z, √J_R):** clear alternating inward/outward stripes.
  - H24: the CR line (L_z ≈ 1600 at J_R = 0) separates an outward stripe (L_z 1400–1550, Hercules) from an inward one.
  - S22: its CR line (≈ 1510) sits at the low-L_z edge of the outward stripe.
  - No quantitative test here yet.

**Quantitative: low-L_z stream peaks** (Dillamore §6.1 recipe: KDE σ 10 km/s of the antisymmetric v_R in 0.5 kpc R bins; their
region boundaries; 200 bootstraps):

| R [kpc] (H24 frame) | 6.25 | 6.75 | 7.25 | 7.75 | 8.25 | 8.75 | 9.25 | 9.75 |
|---|---|---|---|---|---|---|---|---|
| Iphicles v_R | −185 ± 32 | −184 ± 6 | −168 ± 3 | −150 ± 4 | −117 ± 5 | −111 ± 6 | −86 ± 11 | −57 ± 11 |
| Beret v_R | −321 ± 9 | −308 ± 8 | −300 ± 4 | −290 ± 2 | −280 ± 3 | −264 ± 2 | −247 ± 8 | −232 ± 23 |

Mean (peak − track) [km/s]; Iphicles vs CR at R ≤ 8.5 (as Dillamore), Beret vs OLR at all R:

| Ω_b | 26 | 29 | 32.38 | 35.5 | 38 | naive zero crossing |
|---|---|---|---|---|---|---|
| H24: Iphicles − CR | +70.9 | +47.8 | **+20.4** | −7.4 | −33.7 | 34.7 |
| H24: Beret − OLR | +30.5 | +16.1 | **+0.5** | −13.7 | −24.8 | **32.5** |
| S22: Iphicles − CR | +85.0 | +63.4 | +37.1 | **+10.2** | −14.5 | 36.5 |
| S22: Beret − OLR | +24.0 | +13.4 | +1.3 | **−10.1** | −19.3 | 32.7 |

- **The OLR stream (Beret) lies on our Hunter+24 OLR track at Ω_b = 32.38** (mean offset +0.5 km/s, from 6.25 to 9.75 kpc).
  In the Sormani+22 potential the OLR match also needs ~32.7, not its fitted 35.5.
- **The CR stream (Iphicles) needs a higher Ω_b in the naive comparison** (34.7 / 36.5). But Dillamore et al. (§6.2) find the
  exact axisymmetric resonant orbits at slightly LARGER |v_R| than the asymmetry peaks and fit a linear offset per resonance.
  An offset of that sign makes a naive match OVERestimate Ω_b, so the CR numbers are upper-side estimates.
- **The Iphicles slope** over 6.75–8.25 kpc is flatter than the H24 CR tracks.
- **Comparison:** Dillamore et al. (2025), DR3, H24 potential, full fit with free v_c / M20 and offsets: 31.9 (+1.8/−1.9).
  Our H24 Mira value: 32.4 (27.9–34.6).

**Caveats:**
- Indicative, not a fit: no offsets, no separatrices, no decelerating bar.
- Tracks at 6–10 kpc depend on the potential outside our Mira-fitted region (v_c(R0) 229 for H24 vs 239 for S22; Dillamore's v_c
  prior moved Ω_b from 31.9 to ~37).
- Frames differ between the models. No GC mask.

**Next (proposed):**
- Dillamore-style fit of Ω_b with offsets in our potentials.
- Separatrices from the barred potential (4 Gyr grid).
- The disc ridges quantified in (L_z, J_R).
- A decelerating-bar variant.


## 2026-12-06 (night) — Decision (user): the standard solar frame for comparisons. Resonance check redone: the low-L_z streams bracket our Hunter+24 Ω_b (OLR 30.3, CR 33.4 naive; fit 32.15)

**Decision (user):** remake the figures with the standard solar frame; our R0 / solar-velocity constraints are not trusted yet
(memory `feedback-standard-solar-frame`).
- **Adopted:** R0 = 8.178 kpc (GRAVITY 2019); solar motion relative to the LSR (U, W) = (11.1, 7.25) km/s (Schönrich, Binney &
  Dehnen 2010); total v_φ☉ = 247.4 km/s from the Sgr A* proper motion (Reid & Brunthaler 2004); z☉ 20.8 pc. This is the frame of
  Dillamore et al. (2025) and Hunter et al. (2024).
- **Both models use it.** The bars come from the frame-FIXED fits (symmetrised, stationarity τ 0.1, geo20): Hunter+24 Ω_b 32.15
  (27.41–34.00), Sormani+22 35.50 (34.27–36.38).

**Rerun:** `resonance_check_gaia_dr4.py --extract --plot`, `resonance_check_stream_peaks_gaia_dr4.py`.
- Same figure names, now in the standard frame.
- Results: `results/resonance_check_gaia_dr4.json`, `results/resonance_check_stream_peaks_gaia_dr4.{json,txt}`.
- Samples: 30,809,203 (local volume), 287,978 (0 < L_z < 500), 28,628,000 (disc).

**Stream peaks** (same recipe; the data are the same for both models now):

| R [kpc] | 6.25 | 6.75 | 7.25 | 7.75 | 8.25 | 8.75 | 9.25 | 9.75 |
|---|---|---|---|---|---|---|---|---|
| Iphicles v_R | −193 ± 23 | −190 ± 6 | −174 ± 8 | −160 ± 3 | −144 ± 9 | −117 ± 7 | −87 ± 19 | −81 ± 9 |
| Beret v_R | −340 ± 21 | −319 ± 6 | −309 ± 11 | −296 ± 3 | −285 ± 2 | −273 ± 4 | −261 ± 8 | −241 ± 20 |

Mean (peak − track) [km/s] (Iphicles vs CR at R ≤ 8.5; Beret vs OLR):

| Ω_b | 26 | 29 | 32.15 | 35.5 | 38 | zero crossing |
|---|---|---|---|---|---|---|
| Hunter+24: Iphicles − CR | +59.6 | +36.4 | **+11.0** | −18.7 | −45.0 | 33.4 |
| Hunter+24: Beret − OLR | +20.2 | +5.8 | **−8.8** | −24.0 | −35.2 | 30.3 |
| Sormani+22: Iphicles − CR | +79.2 | +57.5 | +33.1 | **+4.3** | −20.3 | 35.9 |
| Sormani+22: Beret − OLR | +21.1 | +10.5 | −0.8 | **−13.0** | −22.2 | 31.9 |

- **Hunter+24:** the two streams bracket our Ω_b. The OLR stream wants ~30.3, the CR stream ~33.4 (an upper-side estimate:
  Dillamore et al. find the axisymmetric tracks at larger |v_R| than the peaks), and the fit is 32.15. The CR track at 32.15 runs
  through the Iphicles peaks from R 7.25 to 9.25.
- **Sormani+22:** CR wants 35.9 (its fit 35.5) but OLR wants 31.9. The two resonances disagree by 4 km/s/kpc, against 3.1 in
  Hunter+24.
- **The frame matters at the ~2 km/s/kpc level:** the OLR crossing moved 32.5 → 30.3 (Hunter+24) when R0 went 7.87 → 8.178 and
  v_φ☉ 237.5 → 247.4.
- **For comparison:** Dillamore et al. (2025) fitted the same two streams (DR3, Hunter+24 baryons, NFW halo with free v_c and
  M20, offsets) and found 31.9 (+1.8/−1.9).
- **Caveats** as before: no offset correction, separatrices, deceleration or GC mask; the tracks depend on the potential beyond
  the Mira-fitted region.


## 2026-12-06 (night) — Reading the disc maps; a density-contrast (L_z, √J_R) panel; the R–v_φ plane; and the resonance trapping regions ("pockets", Dillamore et al. 2025) for our fitted bars

**User:**
- How should the (L_z, J_R) space be read? Make a contrast version of the density.
- Should the resonance line sit on the blue–red transition?
- Would the R–v_φ plane be better?
- Would the little pockets of Dillamore et al. (2025) take long?

**How to read (L_z, √J_R)** (checked in the sources):
- **Trick et al. (2021):** "the ARL of the OLR (and also the 1:1 ARL) separates an outward-moving (red) stripe from an
  inward-moving (blue) stripe". In density there is "a high-J_R overdensity ridge to the right (and an underdensity region to
  the left) of the OLR and 1:1 ARL". So yes: an OLR / 1:1 line should sit on the colour transition.
- **For the CR with a constant pattern speed,** Trick et al. (2021) find "the absence of obvious substructure around the CR
  ARL". Monari et al. (2019) see the CR as "two stripes" in action space (Hercules).
- **Trick et al. (2019):** features are "best identified in action space"; the ARLs have negative slopes.
- **Colour convention:** our inward-fraction map had the opposite convention to Trick's. It now uses blue = inward, red =
  outward.

**Changes** (`resonance_check_gaia_dr4.py`):
- Disc figure: three panels — density; unsharp-mask contrast log10 n − log10(n ∗ Gaussian σ 3 px); inward fraction.
- New `figures/gaia_dr4_bar_resonances_R_vphi_ridges_{hunter24,sormani22}.png`:
  - sample |φ − φ☉| < π/12, |z| < 0.5, ϖ/σ > 5, 4 < R < 13 kpc: 37,327,830 stars;
  - panels: density contrast (Antoja et al. 2018 ridges) and ⟨v_R⟩ (Fragkoudi et al. 2019);
  - resonances of circular orbits drawn as v_φ = L_res/R: H24 CR L_z 1631, 4:1 OLR 2156, OLR 2586, 1:1 3344; S22 CR 1527,
    4:1 OLR 2183, OLR 2573, 1:1 3070 kpc km/s.

**What the disc maps show (by eye, not quantified):**
- **Hunter+24 (Ω_b 32.15):** the CR line (L_z ≈ 1630 at J_R = 0) sits at the right edge of the outward (Hercules) stripe at
  L_z ≈ 1350–1600. The 4:1 OLR line (≈ 2150) sits at the right edge of the inward stripe at ≈ 1850–2100.
- **Sormani+22 (Ω_b 35.5):** its CR line (≈ 1530) lies inside the outward stripe.
- **R–v_φ:** the same stripes as diagonal ridges over 4–13 kpc. ⟨v_R⟩ is positive just below the CR curve (Hercules) and
  negative in a band between the CR and 4:1 curves.

**Trapping regions** (`resonance_separatrices_gaia_dr4.py`, Dillamore et al. 2025 §2.2):
- **Method:** a 5 km/s grid at the Sun (17,871 orbits, v_z 0.5 km/s); 4 Gyr in the fitted BARRED potential at constant Ω_b;
  slow angle θ_s = l θ_R + m(θ_φ − φ_b) from AGAMA angles in the azimuthally averaged potential; trapped if θ_s returns to its
  start twice without circulating.
- **Bar and frame:** the frame-fixed fits — H24 Ω_b 32.15, φ_b 23.07, S 1.142, bar_frac 1.043; S22 35.5, 22.78, 1.403, 1.061;
  standard solar frame.
- **Cost:** 2.5 / 1.8 min per model (10.6 ms per orbit).
- **Outputs:** `results/resonance_separatrices_gaia_dr4_{hunter24,sormani22}.npz`, `results/resonance_separatrices_gaia_dr4.txt`,
  `figures/gaia_dr4_local_velocity_space_with_resonance_trapping_regions.png`.
- **Two bugs found and fixed while building it:**
  1. AGAMA's ActionFinder returns all-zero angles for exactly planar points (z = v_z = 0) in this flattened potential
     (checked: v_z = 0.5 km/s gives θ_φ = π for the circular orbit at x = −R0). Dillamore also uses "v_z ≈ 0".
  2. Unbound orbits give NaN angles, which my first criterion counted as trapped; they are now excluded (S22: 15% of the
     grid, H24: 0.5%).
- **Checks:** the returned velocities are inertial in rotating axes (a circular orbit keeps |v| = v_c = 228.8). Test orbits:
  Hercules-like (50, 180) and (100, 150) → CR; (−150, 50) → CR; (0, 300) → OLR; (−290, 20) → none.
- **Trapped fractions of the grid:** H24: CR 5.6%, 4:1 OLR 1.8%, OLR 3.1%, 1:1 2.2%. S22: 5.9%, 1.6%, 2.5%, 1.0%.

**What the trapping regions show:**
- **Hunter+24:**
  - the CR region contains the outward Hercules excess (v_R 0–170, L_z/R0 100–230) and, as a separate low-L_z inward pocket
    (v_R −190 to −40, L_z/R0 0–130), the Iphicles excess;
  - the OLR and 4:1 arcs run through the Hat (L_z/R0 ≈ 280–300) and the Horn / Sirius region (≈ 220–260, v_R < 0);
  - the inward low-L_z OLR pocket (v_R ≈ −290 to −250) sits at the edge of the Beret, as Dillamore et al. describe.
- **Sormani+22:** the same features are enclosed. The two models look alike locally: at R0, Ω_b / Ω_c = 32.15/28.0 = 1.15
  and 35.5/29.2 = 1.21 (v_c(R0) 229 vs 239 km/s).
- **Not yet done:** a decelerating bar; a quantitative comparison (e.g. the asymmetry mass inside each pocket against Ω_b).


## 2026-12-06 (night) — Pockets vs asymmetry vs density: what each panel is, and the local velocity space as a density contrast

**User:**
- How is the (v_R, v_φ) plot made? Are the pockets test particles, selected how?
- Is the background the ±v_R asymmetry? So the two patterns are not the same thing.
- Would a plain density-contrast map of the local velocity space show them more clearly and aligned?

**What each pattern is:**
- **Pockets:** NOT particles from a DF. A regular grid of present-day velocities at the Sun (5 km/s; v_z 0.5 km/s), each orbit
  integrated 4 Gyr in the fitted barred potential at constant Ω_b. A grid point is trapped by resonance (l, m) if its slow angle
  θ_s = l θ_R + m(θ_φ − φ_b) librates (returns to its start twice without circulating through 2π). The contour encloses the
  trapped points: where a trapped orbit can be today, not how many stars are there (Dillamore et al. 2025 §2.2 separatrices).
- **Grey background:** n(v_R, L_z/R0) − n(−v_R, L_z/R0), positive part.
- **They are different quantities.** Dillamore et al.: "an asymmetric trapped region will not necessarily result in an
  asymmetric distribution"; a decelerating bar traps an excess and increases the asymmetry.

**Density contrast** (`plot_local_velocity_contrast_with_pockets.py`):
- `figures/gaia_dr4_local_velocity_space_density_contrast_with_trapping_regions.png`: 5 km/s bins, Gaussian 15 km/s; Dillamore
  volume (30.8 M) and d < 300 pc (1,783,658).
- `figures/gaia_dr4_disc_moving_groups_300pc_with_trapping_regions.png`: d < 300 pc, 2 km/s bins; panels log density, contrast
  with a 6 km/s Gaussian, and the asymmetry as a Poisson z = [n(v_R) − n(−v_R)] / √(n(v_R) + n(−v_R)).

**What it shows:**
- **The 15 km/s contrast is not clearer.** It is dominated by the steep edges of the disc velocity ellipsoid (a strong negative
  ring at L_z/R0 ≈ 260–320).
- **The 2 km/s / 6 km/s contrast within 300 pc shows the classic arches.** Overdense arcs at L_z/R0 ≈ 200 (Hercules), ≈ 220–230,
  ≈ 245–255 (Sirius side).
- **Hercules arch** (L_z/R0 ≈ 195–210, mostly at v_R > 0, Poisson z > 8): inside the CR trapping region in both models.
- **The v_R < 0 excess at L_z/R0 ≈ 240–260 (Sirius / Horn):** overlaps the 4:1 OLR band in both.
- **The Hat (≈ 280–300)** is near the top edge, with few stars within 300 pc.
- **Pockets are regions and arches are thin lines,** so a one-to-one "alignment" cannot be read by eye.
- **Proposed quantitative version (not run):** the contrast or asymmetry excess inside each pocket as a function of Ω_b. Pockets
  take ~2 min per Ω_b and model; e.g. 6 values × 2 models ≈ 25 min.


## 2026-12-06 (night) — Model vs data v_R asymmetry by backward integration (Dehnen 2000): in the model a pocket shows in density only as its EDGE; Hunter+24 reproduces Hercules and the inward low-L_z excess, not the Sirius/Horn inward excess; Sormani+22 is chaotic

**User:**
- Why is the CR pocket big in the test particles but not seen in the contrast map?
- Make a v_R-asymmetry plot for the model too, to match the background.
- The contrast map is too chaotic to read.

**Method** (`resonance_backward_integration_gaia_dr4.py`):
- **Grid:** a regular velocity grid at the Sun (5 km/s; standard frame), integrated BACKWARD 7 Gyr in the rotating frame
  (constant Ω_b).
- **Potential:** the fitted family split into Φ_axi + A(t) · bar_frac [Φ_full(x/S) − Φ_axi(x/S)]. A = 1 for the last 5 Gyr,
  grown 0 → 1 over 2 Gyr before that (Dehnen 2000 eq. 4, via AGAMA's time-dependent `scale`). Check: at t = 0 it equals the
  fitted trial potential (max |ΔF| / |F| = 0.0).
- **DF at the end point** (J_φ flipped to prograde-positive): a cold QuasiIsothermal disc (R_d 2.6, H 0.3 kpc, σ_R 35 km/s at R0)
  plus the Dillamore et al. halo (DoublePowerLaw J0 500, slopes 1 / 4, coefJr 0.2, coefJz 2.5), with equal masses.
- **Chaos:** backward 7 Gyr then forward 7 Gyr, 32% (Hunter+24) and 69% (Sormani+22) of 300 orbits miss their start by > 1 km/s
  (medians 0.025 and 76 km/s). So f is coarse-grained: averaged over 4 × 4 sub-pixel velocities per pixel. 4.5 min per model.
- **Compared on the same footing:** the fractional asymmetry [n(v_R) − n(−v_R)] / [n(v_R) + n(−v_R)], for the data (Dillamore
  volume; d < 300 pc) and the model.
- **Outputs:** `figures/gaia_dr4_local_velocity_asymmetry_data_vs_backward_integration_model.png`,
  `results/resonance_backward_integration_gaia_dr4.txt` (npz kept locally).

**Results (Hunter+24, Ω_b 32.15, constant; by eye):**
- **Data:** the fractional asymmetry is much clearer than the positive-only map. Hercules (outward, v_R 50–200, L_z/R0
  130–200); the inward low-L_z excess at v_R ≈ −200 to −100, L_z/R0 0–80 ("Iphicles"); the inward excess at L_z/R0 200–270
  (Sirius / Horn).
- **Model:**
  - outward excess in the Hercules region (inside the CR pocket), as in the data;
  - an inward (v_R < 0) excess band at low L_z along the lower-left edge of the CR pocket, the same sign as Iphicles;
  - BUT outward excess also at L_z/R0 200–280, where the data are inward (Sirius / Horn). Dillamore et al.'s simulation also
    misses these and points to spiral arms.
  - A horizontal artefact at L_z ≈ 0 (orbits through the centre).
- **The model's own density contrast shows each pocket only as a thin ring at its BOUNDARY** (the CR pocket edge and the OLR
  arcs); the interior is smooth. This supports the hypothesis that a trapped region is not an overdensity: its density is the
  libration-averaged DF, and a contrast filter picks out only its edges. In the data those edges overlap with the arches and
  other fine structure, which is why the data contrast map is hard to read.
- **Sormani+22:** still too noisy to judge after coarse-graining, because most orbits are chaotic in its longer bar (S 1.40).
  It needs a forward test-particle run or much finer coarse-graining.

**Caveats:**
- Constant Ω_b. A decelerating bar changes the strength and sign pattern of the asymmetries (Chiba et al. 2021; Dillamore et al.
  2025).
- The model is a point at the Sun; the data are a volume (L_z/R0 limits the blurring).
- The DF and its disc / halo mix set the amplitude, not the locations.

**Next (proposed):** the decelerating-bar version (rotation table and length ∝ 1/Ω_b as Dillamore; ~5 min per model); a forward
run for Sormani+22.


## 2026-12-06 (night) — Summary of the local-resonance comparison (user's reading checked with numbers)

**User's summary, as stated:**
- The local resonance features match our pattern speed well.
- In the R–v_φ map the 4:1 sits where ⟨v_R⟩ changes sign, but CR and OLR are at the wrong place.
- The Dillamore-style v_R–v_φ plot matches the features except Sirius / Horn.
- The halo chevrons agree.

**Check of the R–v_φ map** (`results/gaia_dr4_R_vphi_vR_sign_changes_vs_resonances.txt`):
- Method: ⟨v_R⟩ along v_φ in 0.2 kpc R bins (|φ − φ☉| < π/12, |z| < 0.5, ϖ/σ > 5, standard frame, smoothed); its sign changes
  against v_φ = L_res / R of the circular-orbit resonances.

| R [kpc] | ⟨v_R⟩ sign changes [km/s] | 4:1 OLR line H24 / S22 | CR line H24 / S22 | OLR line H24 / S22 |
|---|---|---|---|---|
| 7.0 | 249 (+→−), 298 (−→+) | 308 / 312 | 233 / 218 | 369 / 368 |
| 8.0 | 215 (+→−), 272 (−→+) | **270 / 273** | 204 / 191 | 323 / 322 |
| 8.18 | 208 (+→−), 267 (−→+) | **264 / 267** | 199 / 187 | 316 / 315 |
| 9.0 | 184 (+→−), 245 (−→+) | **240 / 243** | 181 / 170 | 287 / 286 |
| 10.0 | 190 (+→−), 218 (−→+), 275 (+→−) | **216 / 218** | 163 / 153 | 259 / 257 |

- **4:1 OLR: confirmed.** At R 8–10 the line lies on the inward → outward (−→+) sign change within 0–5 km/s, in both models.
- **CR:** the line lies inside the outward (Hercules) band, below its upper edge (+→−):
  - Hunter+24 by 3–16 km/s at R 7–9 (3 at R = 9);
  - Sormani+22 by 14–31 km/s.

  But a sign change is not the expected CR signature. Trick et al. (2021) find no obvious CR stripe for a constant bar; in the
  CR-Hercules picture (Chiba et al. 2021) Hercules is the CR-trapped outward stream, i.e. a band, not an edge. Also, the curves
  are for circular orbits: for eccentric (Hercules) stars the CR condition lies at LOWER L_z (negative ARL slope), further into
  the band. So "Sormani+22's CR lies further from the edge than Hunter+24's" is measured; "CR is wrong" is not established.
- **OLR: inconclusive rather than wrong.** At R ≤ 9 its line is at v_φ ≥ 285 km/s, where the sample thins out. At R = 10 the
  nearest sign change is 16 km/s above the line, and at R = 11 about 16 km/s below. In local velocity space the OLR arc does run
  through the Hat (entry above).

**v_R–v_φ (Dillamore style):**
- **The pockets:** the CR pocket encloses Hercules and the inward low-L_z stream (Iphicles); the OLR arc runs through the Hat;
  the Beret sits at the edge of the inward OLR pocket.
- **The backward-integration model (Hunter+24, constant Ω_b):** reproduces Hercules and the Iphicles sign. It gives the OPPOSITE
  sign at L_z/R0 200–280 (Sirius / Horn), which lie in the 4:1 OLR band. Dillamore et al.'s simulation misses them too (they
  suggest spiral arms).

**Halo chevrons (standard frame):**
- **Hunter+24:** the CR track at 32.15 runs through the Iphicles peaks from R 7.25 to 9.25 kpc (mean +11 km/s at R ≤ 8.5). The
  zero crossings are CR 33.4 and OLR 30.3, bracketing the fit.
- **Sormani+22:** CR 35.9 (fit 35.5) but OLR 31.9, a 4 km/s/kpc disagreement.
- **For comparison:** Dillamore et al. (2025) 31.9 (+1.8/−1.9).

**Overall:** the local features are consistent with Hunter+24 at Ω_b ≈ 32 to about ±2 km/s/kpc. Caveats: constant bar;
axisymmetric-track offsets; the frame; no GC mask; the disc stripes measured only along R at fixed azimuth.


## 2026-12-06 (late night) — The chevrons inside corotation: NOT the ILR. In Hunter+24 they sit at r = −0.32 and −0.16 (near the m = 6 resonances −1/3, −1/6), in Sormani+22 at −0.28 and −0.12 — identity not established

**User:** "the chevron [plot] seems to have four chevron features. CR, OLR, and another two more inner ones. One maybe is ILR, but
what's the other one?"

**Script:** `scripts/halo_chevrons_inner_resonances_gaia_dr4.py` (numbers in `results/halo_chevrons_inner_resonances_gaia_dr4.txt`
and `.json`). Bar harmonics: `results/fitted_bar_potential_fourier_harmonics.txt`.

**Data:** Dillamore et al.'s (R, v_R) sample (0 < L_z < 500, |φ − φ☉| < π/12, |z| < 2 kpc, ϖ/σ > 10, standard frame).
- **Star clusters now masked:** 2,455 of 287,978 stars, from two kinds of cut:
  - 2 compact sky overdensities: NGC 6544 and M55;
  - 12 known globular clusters in the volume, 1° each.
- **The brightest KDE peak was M4:** 761 stars within 0.5° of it, d 1.82 kpc, R 6.46, v_R −58.7. That was the single bright
  pixel at (R 6.38, v_R −59) in the earlier (R, v_R) figures. Those earlier figures were made without this mask.

**The four chevrons** (data ridges from the KDE peaks; prominence relative to the maximum):

| chevron | ridge (R kpc, v_R km/s) |
|---|---|
| inner 1, tip ~5.3 kpc | (4.1, −102), (4.6, −66), (5.1, −37); prominence 0.27–0.40 |
| inner 2, tip ~7.3 kpc, weak | (5.4, −164), (6.1, −133), (6.9, −88), (7.1, −61); 0.05–0.13 |
| on the CR track | (5.6, −234) … (8.1, −148) … (10.1, −63) |
| on the OLR track | (7.4, −312) … (9.1, −258) … (10.9, −227) |

**Test 1, the inward fraction at fixed frequency ratio** (`figures/gaia_dr4_halo_chevrons_vR_asymmetry_vs_bar_frequency_ratio.png`):
- Each star gets r = −(Ω_φ − Ω_b)/Ω_R in the azimuthally averaged potential. Dillamore et al. (2023) use r_Ω = −r.
- A(r) = (N[v_R < 0] − N[v_R > 0]) / N; it is 0 at every r for a steady axisymmetric halo.
- **CR:** A jumps at r = 0 from ~0.05 to 0.35 ± 0.017 (Hunter+24) and 0.36 ± 0.016 (Sormani+22), a vertical stripe at r 0 to
  0.13 over R 4.5–10.5.
- **OLR (Hunter+24):** A changes sign exactly at r = 0.50 (about −0.16 below, +0.1 to +0.3 above).
- **Inside CR:** weak excess, A 0.03–0.12, over r −0.33 to 0. No stripe comparable to CR.

**Test 2, each chevron separately** (`figures/gaia_dr4_halo_each_chevron_frequency_ratio_with_bar.png`):
- ΔN(r) = N(band ±15 km/s around the ridge) − N(mirror band at +v_R). r of the excess, 16 / 50 / 84%:

| chevron | inward excess | Hunter+24 (Ω_b 32.15) | Sormani+22 (35.5) |
|---|---|---|---|
| inner 1 (tip ~5.3) | +875 (10.7σ) | −0.34 / **−0.32** / −0.29 (−1/3 = −0.333) | −0.31 / **−0.28** / −0.25 (−1/4 = −0.25) |
| inner 2 (tip ~7.3) | +537 (7.5σ) | −0.19 / **−0.16** / −0.12 (−1/6 = −0.167) | −0.16 / **−0.12** / −0.09 |
| CR track | +3,809 (36.9σ) | −0.03 / **+0.01** / +0.05 | −0.01 / **+0.03** / +0.07 |
| OLR track | +429 (8.2σ) | +0.59 / **+0.66** / +0.86; ΔN < 0 just below 0.5 | +0.75 / **+1.01** / +1.20 (on its 1:1, not its OLR) |

**Not the ILR (measured):**
- No resonant orbit at L_z = 250 with apocentre > 3 kpc has r = −1/2 in either potential: the ILR scan from R = 3 kpc finds none.
- Only 201 of 171,310 (Hunter+24) and 229 of 167,487 (Sormani+22) stars at R 4–11 have r < −0.45. The 1st percentile of r is
  −0.34 / −0.32.
- Hence the inner chevrons, each with hundreds of excess stars at r −0.34 to −0.09, cannot be the ILR.

**What they could be (not established):**
- **The bar has strong higher harmonics** (in the plane, `results/fitted_bar_potential_fourier_harmonics.txt`):
  - |Φ_4| / |Φ_2| = 0.29–0.31 at R 3–6 (Hunter+24) and 0.24–0.31 (Sormani+22);
  - |Φ_6| / |Φ_2| = 0.10–0.12 in both.
  - So resonances l/m = −1/4 (m = 4) and −1/6, −1/3 (m = 6) are allowed inside CR.
- **In Hunter+24 the two inner chevrons sit within 0.01–0.02 of −1/3 and −1/6,** both m = 6 terms.
  - But there is no chevron at −1/4, although m = 4 is 2.5× stronger than m = 6.
  - In Sormani+22 the same stars give −0.28 and −0.12, which matches neither pair.
  - The candidates are 0.083 apart, so a random r lands within ±0.015 of one of −1/3, −1/4, −1/6 about 36% of the time, and
    both chevrons by chance ~13% (rough estimate, my arithmetic).
- **The test cannot tell a resonance from any other feature at fixed energy.** A phase-mixing chevron (GS/E; Belokurov et al.
  2023) is also a fixed-E curve, hence a fixed r.
- **Frequencies come from the azimuthally averaged potential** for orbits that pass through the bar. This is least reliable
  for inner chevron 1 (apocentre ~5 kpc, low L_z).

**Proposed decisive tests (not run; user to decide):**
1. A halo model in our fitted bars, full bar vs m = 2 only: backward integration on an (R, v_R) grid at the Sun's azimuth,
   L_z 50–450, coarse-grained. If the inner chevrons appear only with the m ≥ 4 terms, they are higher-order bar resonances.
   ~10 min per model per variant (~40 min).
2. The [Fe/H] split of Belokurov et al. (2023) and Dillamore et al. (2024) (column `mh`; seconds). Chevrons in the metal-rich
   in-situ halo argue against a merger origin.


## 2026-12-06 (overnight, started 22:55) — DR4 Miras, Sormani+22, bar AND solar frame free (8 parameters), φ_b box widened to 15–30°, with orbital frequencies / apo / peri / z_max per orbit

**User:** redo the Sormani+22 library overnight in the same 8-D space as Hunter+24 (with the solar parameters), φ_bar prior
15–30 instead of 20–30, recording the orbital parameters and frequencies (for the dynamical bar length later); 1024 points;
posteriors by 8:00.

**Run** `gaia_dr4_mira_lmcw0686_sormani22_frame8_phib15to30`:
- **Code:** `dr4_h24_bar_and_frame_search.py` with the new family switch `DR4_FRAME8_FAMILY=sormani22`. The default stays
  Hunter+24; verified that the Hunter+24 design is reproduced bitwise from the code. Chain: `run_dr4_s22_bar_and_frame.sh`.
- **Parameters:** Ω_b 15–45, **φ_b 15–30**, S 0.5–1.8, bar_frac 0.25–1.5, R0 7.6–8.6, (U, V, W)☉ 0–25, 225–265, 0–15 (total
  Galactocentric velocity), z☉ 20.8 pc. Same Sobol seed (6101), so the unit-cube design is identical to Hunter+24's; only the
  φ_b mapping differs. Design range checked: φ_b 15.001–29.997.
- **The R0 box is unchanged as asked.** Note: in the Hunter+24 run R0 piled up at the 7.6 edge.
- **Per point** as Hunter+24:
  - the frame conversion, then the data fit on geo20 and 0.3 kpc rings;
  - all 41,107 stars by the dense pass, saving the 50 Myr trajectories and `freq_NNNN.npz` (20 columns, incl. r_peri,
    R_peri, R_peri_mean);
  - the plain sfratio K = 10 library and scheme B χ².
- **Check point** (Ω 33, φ 23, S 1.2, f 1, default frame): **46 s, 2.03 GB** with 4 threads (Hunter+24: 43 s, 2.1 GB).
  N_data 340 on both grids; χ² 631.9 (geo20) / 608.2 (0.3 kpc); medians r_apo 4.72, r_peri 0.99, z_max 1.06 kpc.
- **Chain**, 3 workers × 4 threads under the memory gate and watchdog, `nohup caffeinate -i -s`:
  1. search: ~5.4 h, scaled from Hunter+24's 5.0 h by 46/43;
  2. merge;
  3. T1: 41 jitter runs, ~13 min;
  4. plain 8-D posteriors;
  5. stationarity ratios (selection-free, as for Hunter+24);
  6. posteriors with the term at τ 0.1 / 0.2 (PROVISIONAL).

  Expected end ~04:45–05:15. Each step counts its outputs and stops with "FAILED ..." otherwise.
- **Outputs:**
  - `results/gaia_dr4_mira_lmcw0686_sormani22_frame8_phib15to30/{design.csv,evals.csv,chi2_jitter.csv,posterior_summary.json,stationarity_ratio.csv,posterior_with_stationarity.json}`;
  - `figures/dr4_mira_sormani22_bar_and_solar_frame_corner_{geo20_z2_dz2,r0.3_z2_dz2}.png` and
    `figures/dr4_mira_sormani22_bar_and_solar_frame_stationarity_corner_{geo20_z2_dz2,r0.3_z2_dz2}.png`;
  - bulky files (~23 GB, as Hunter+24) in `~/mira_dr4_runs/<run>/`. The USB drive is not mounted.
- **Log:** `~/mira_dr4_runs/gaia_dr4_mira_lmcw0686_sormani22_frame8_phib15to30.log`; per-worker logs in `<run>/logs/`.


## 2026-12-07 (04:44) — Sormani+22, bar + solar frame free (8 parameters, φ_b 15–30): plain posterior bimodal; with the stationarity term Ω_b 34.0 (31.2–35.7), bar_frac 0.96; a third of φ_b below 20°; R0 again at the 7.6 edge

**Run** (entry "overnight, started 22:55"):
- **Timing:** search 22:55 → 04:22, 1024/1024 points and frequency tables, 326 min. Then T1, posteriors and stationarity;
  ALL DONE 04:44:31.
- **N_data** = 340 at all 1024 points on both grids.
- **T1 at idx 79:** 12.67 (geo20), 13.11 (0.3 kpc).
- **Best χ²:** geo20 556.1 (Hunter+24 8-parameter: 491.0); 0.3 kpc 542.5 (Hunter+24: 482.1). Hunter+24 fits better by 60–65.
- **Outputs:**
  - `results/gaia_dr4_mira_lmcw0686_sormani22_frame8_phib15to30/{evals.csv,chi2_jitter.csv,posterior_summary.json,posterior_with_stationarity.json,stationarity_ratio.csv,posterior_edge_and_mode_check.txt}`;
  - `figures/dr4_mira_sormani22_bar_and_solar_frame_corner_{geo20_z2_dz2,r0.3_z2_dz2}.png`;
  - `figures/dr4_mira_sormani22_bar_and_solar_frame_stationarity_corner_{geo20_z2_dz2,r0.3_z2_dz2}.png`.

**Posteriors** (16 / 50 / 84%):

| grid | likelihood | Ω_b | φ_b | S | bar_frac | R0 | U☉ | V☉ | W☉ | V☉/R0 | share Ω < 30 / f < 0.7 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| geo20 | plain | 32.11 (26.45–35.29) | 21.6 (18.2–25.2) | 1.35 | 0.81 (0.43–1.04) | 7.75 (7.63–8.07) | 13.7 | 234.6 (229.2–241.9) | 6.8 | 30.09 (29.45–30.73) | 0.40 / 0.39 |
| 0.3 kpc | plain | 30.06 (26.24–34.61) | 21.5 (18.0–24.9) | 1.27 | 0.77 (0.43–1.03) | 7.76 (7.64–8.06) | 13.6 | 234.5 | 5.2 | 30.05 | 0.50 / 0.43 |
| geo20 | **+ stationarity τ 0.1** | **34.03 (31.15–35.74)** | 21.5 (18.1–25.2) | 1.32 (1.12–1.56) | **0.96 (0.80–1.11)** | 7.80 (7.65–8.09) | 12.5 | 235.1 (229.7–242.1) | 6.3 | 29.99 (29.37–30.68) | 0.11 / 0.08 |
| 0.3 kpc | **+ stationarity τ 0.1** | **33.69 (30.30–35.70)** | — | 1.28 | **0.95 (0.79–1.12)** | 7.78 | 12.8 | 234.1 | 5.4 | 30.00 | 0.15 / 0.08 |
| geo20 | + stationarity τ 0.2 | 33.25 (27.83–35.45) | — | 1.30 | 0.90 | 7.75 | 13.2 | 234.4 | 5.9 | 30.10 | 0.26 / 0.23 |

- **Plain posterior: bimodal**, as in every DR4 run without the term: Ω_b ≈ 26 with bar_frac ≈ 0.4, and Ω_b ≈ 34 with
  bar_frac ≈ 0.9 (corner plot).
- **Stationarity ratios over the 1024 points:** median 0.66; bar_frac < 0.6: 0.56; 0.9–1.2: 0.83 (Hunter+24: 0.63 / 0.50 /
  0.79).
- **With τ 0.1** the slow, weak mode drops to 11–15% of the chain.
- **Comparison with the other runs (τ 0.1):**
  - Sormani+22, frame fixed: Ω_b 35.5 (34.3–36.4);
  - Hunter+24, frame free: 32.4 (27.9–34.6).

  The two families now overlap at Ω_b ≈ 32–35.
- **φ_b, the widened box mattered:** 33% of every chain lies below 20°, the old lower edge. The posterior is broad (68% at
  18–25°), peaking near 21–22°.
  - Hypothesis, untested: the Hunter+24 8-parameter φ_b posterior, 23.8 (21.3–27.0) in the 20–30 box, may also have been
    truncated at 20°.
- **R0 piles up at the 7.6 kpc edge again:** 16–23% of the chains lie within 5% of it, so the box should be extended
  downward.
- **V☉/R0 = 30.0–30.1 ± 0.7**, the same as Hunter+24 (30.2). U☉ is mildly constrained; W☉ is unconstrained (no v_z
  moments).
- **Still provisional:** τ awaits the t = 7 / Au18 mock tests. 1024 points in 8-D is not checked for convergence. Plain
  (non-symmetrised) library.


## 2026-12-07 (morning) — Why R0 sits at the 7.6 kpc edge: the likelihood slopes only GENTLY toward small R0 (Δln L 0.6–2.4 between 7.6 and 8.178), and the box cuts it off; data noise is not the cause; the distance scale is inconclusive

**User:** "we need to consider why R0 is very biased compared to other measurements. Anything inside 8–8.4 is acceptable. 7.6 is very
unacceptable."

**Scripts:** `scripts/r0_bias_diagnostics_dr4.py` (`--likelihood`, `--distances`), `scripts/r0_bias_data_vector_vs_frame.py`.
**Outputs:**
- `results/r0_bias_diagnostics_dr4_likelihood.txt`, `results/r0_bias_diagnostics_dr4_distances.txt`;
- `results/r0_bias_bulge_distance_peaks.csv`;
- `results/r0_bias_data_vector_vs_frame.{csv,txt}`;
- `figures/gaia_dr4_miras_bulge_distance_peak_vs_latitude_and_reddening.png`.

**1. How strongly does the likelihood reject R0 = 8–8.4?** Weakly. ln L is relative to the maximum; geo20; T1 10.40 (Hunter+24),
12.67 (Sormani+22).

| run | best design point per R0 bin, kinematic (7.6–7.8 / 7.8–8.0 / 8.0–8.2 / 8.2–8.4 / 8.4–8.6) | emulated profile ln L at R0 = 7.6 / 8.0 / 8.178 / 8.4 / 8.6 |
|---|---|---|
| Hunter+24, kinematic | −1.39 / 0.00 / −2.17 / −1.70 / −1.66 | 0 / −0.68 / −1.22 / −1.89 / −2.89 |
| Hunter+24, + stationarity τ 0.1 | 0.00 / −0.22 / −0.64 / −1.24 / −1.08 | 0 / −0.62 / −0.64 / −1.17 / −2.96 |
| Sormani+22, kinematic | −0.21 / 0.00 / −0.86 / −0.78 / −1.52 | 0 / −1.70 / −2.35 / −2.57 / −3.70 |
| Sormani+22, + stationarity τ 0.1 | −0.45 / 0.00 / −0.67 / −0.30 / −2.84 | 0 / −1.44 / −1.98 / −2.44 / −3.94 |

- **The best design points do not single out 7.6:** differences ≤ 2.2 between bins, i.e. the scatter of single points.
- **The emulated profile falls gently and monotonically with R0.** R0 = 8.178 costs 0.6–1.2 (Hunter+24) and 2.0–2.4 (Sormani+22)
  in ln L against 7.6. With the profile maximum at or below the box edge, the marginal piles up there.
- **The angular speed stays pinned along the profile:** V☉/R0 29.6–31.2 at every R0. Ω_b and bar_frac at the profile maximum
  hardly change between 7.6 and 8.178 with the stationarity term (Sormani+22: 34.3 / 0.94 → 33.3 / 0.94).
- **Consequence:** an R0 prior inside 8.0–8.4 (or R0 fixed at 8.178) costs at most Δln L ≈ 2.4 and leaves the bar parameters
  nearly unchanged. The standard-frame conditional posterior (dynamical-length entry, Sormani+22) is Ω_b 35.1 (33.5–36.6),
  bar_frac 1.00.

**2. Mechanism test: the data vector's noise against the frame** (the data are recomputed in each trial frame).
- Along V☉/R0 = 30.2: the data's χ² against a zero model is S = 141.9k / 143.3k / 150.7k / 145.9k / 143.8k / 138.6k at R0 = 7.6 /
  7.8 / 8.0 / 8.178 / 8.4 / 8.6 (geo20; 0.3 kpc similar).
- N_data 340 and 24 blocks everywhere; stars at R < 6: 29,728 (7.6) to 28,086 (8.6).
- **No trend toward small R0 (±4%, peak at 8.0): this mechanism is not supported.**

**3. Where does our distance scale put the bulge?** Adopted LMC W_JKs (0.686) relation; |l| < 4°, 3° < |b| < 12°, dm_err < 0.4;
5,856 Miras.
- **Reddening:** E(J−Ks) from (J−Ks)_0 = 0.110 + 0.459 log P (665 Miras at |b| > 30°); median 0.50 (0.25–0.83).
- **Median distance:** 7.95–8.25 kpc in every bin. By E(J−Ks): 8.25 (median E 0.10), 8.14 (0.24), 8.05 (0.40), 8.08 (0.63),
  7.95 (0.98) kpc. A weak decline, −0.3 kpc over 0.9 mag.
- **KDE mode:** 7.6–7.8 at |b| < 6° (4,123 stars), close to the fitted R0, but noisy (6.8–8.1 across bins).
- **Inconclusive:** neither statistic is a clean centre estimator (volume factor, magnitude-limited selection, log-normal distance
  errors) without a forward model.
- **Size of an extinction-law error:** if A_Ks/E(J−Ks) ≈ 0.5 along these sightlines (instead of 0.686), W is too bright by
  0.09 mag at the median reddening, i.e. distances × 0.958 (8.178 → 7.84). Hypothesis, untested.

**Known:** with the TRUE potential family and known distances (t = 7 mock, 2026-12-05) the 8-parameter fit recovered R0 to
±0.13 kpc. So the DR4 slope must come from something the mock does not have: the distance scale (PL zero point / extinction law /
metallicity), a mismatch of the trial potential, the RV zero point, or the selection. Not established.

**Proposed tests (not run):**
1. Calibrate the bulge distance statistics on the mocks with known R0 and the same distance errors (t = 7, Hunter+24 steady-state);
   minutes.
2. Rescale all Mira distances by 1.05 and refit R0 on a small design near the ridge. If R0 follows (×1.05), the geometry / distance
   scale drives it. ~1.5–2 h.
3. Refit with a bulge extinction law, A_Ks/E(J−Ks) ≈ 0.53, along high-extinction sightlines.
4. Adopt an R0 prior (GRAVITY, 8.178 ± 0.03) as the default in the 8-parameter fits. Cost ≤ 2.4 in ln L.


## 2026-12-07 (morning) — Dynamical bar length of Sormani+22 in the STANDARD solar frame: p99 = 4.41 (4.18–5.26) kpc over 12 draws; two draws are set by small detached groups that the second-peak rule leaves in

**User:** run the dynamical-length measurement on the Sormani+22 8-parameter run, "but again don't use the solar parameters
obtained here".

**Method** (`bar_dynamical_length_standard_frame_frame8.py`, chain `run_dynamical_length_standard_frame.sh`):
- **Frame:** the standard frame (R0 8.178, (U, V, W)☉ = (11.1, 247.4, 7.25), z☉ 20.8 pc) for the star conversion.
- **Bar parameters:** the run's posterior CONDITIONED on that frame. The emulator of ln L (geo20, kinematic χ² at T1 12.67 +
  stationarity τ 0.1) with R0 / UVW fixed; emcee over (Ω_b, φ_b, S, bar_frac).
  - **Conditional posterior:** Ω_b 35.09 (33.46–36.65), φ_b 23.0 (19.6–26.4), S 1.49 (1.26–1.71), bar_frac 1.00 (0.87–1.16).
    1% below Ω 30.
  - The emulated ln L on that slice reaches +1.05, against the design maximum of −0.48 (emulator, not a design point).
- **12 random draws** of it through the adopted x1 pipeline:
  - stars with a 1 Gyr r_apo < 7 (22,193–25,086 of 34,990);
  - 10 Gyr at 1 Myr, complex signals, tol 0.1, Valluri drift ≤ −1.2, Petersen windows;
  - the second-peak rule, then p99.
- **Cost:** draws 0–2 took ~3,800 s each while the laptop was swapping (23 GB used, 11 GB compressed); later draws ~10 min.
- **Outputs:**
  - `results/gaia_dr4_mira_lmcw0686_sormani22_frame8_phib15to30/dynamical_length_standard_frame_{conditional.txt,draws.csv,summary.csv,summary.txt,second_peak_sensitivity.txt,chain.log}`;
  - `figures/dr4_mira_sormani22_x1_apocentres_standard_frame_draws.png`.

**Result (adopted rule):**
- **L_dyn = p99 = 4.41 (16–84% 4.18–5.26) kpc**, range 3.77–5.46.
- p99.5 4.87 (4.25–5.51); p98 4.19 (4.07–4.86); p95 4.04 (3.81–4.73).
- Per draw: x1 388–1,061 orbits; the second-peak rule removed 12–71 orbits in 5 of 12 draws.

**Caveat (figure):**
- In draws 0, 2, 5, 9 small groups of 4–7 x1 orbits sit beyond an empty gap of ≥ 0.5 kpc (at 5.2–6.4 kpc).
- The rule needs ≥ 10 orbits beyond the gap, so they stay.
- In draws 0 (7 of 742) and 2 (5 of 388) they are ~1% of the sample and SET p99: 5.46 and 5.22, while p98 is 4.41 and 4.20.
- **Sensitivity only (the adopted rule is unchanged):** a minimum group of 5 gives 4.27 (4.15–4.89); of 3 gives 4.23
  (4.15–4.89).
- The main body is itself double-humped (peaks near 1.8 and 3.4 kpc) without a gap, so the rule does not act on it.

**Comparison:** Hunter+24, the 11 posterior-carrying points in their own FITTED frames: 4.13 (3.95–4.29). Not yet redone in the
standard frame (same script, `DR4_FRAME8_FAMILY=hunter24`; ~1 h at normal speed).


## 2026-12-07 (morning) — Mock validation of the stationarity term on t = 7 and Au18 (G < 16, separable heliocentric selection): τ 0.1 overshoots (t = 7 bar_frac out of 68%; Au18 Ω_b out of 68% on geo20); τ 0.2 keeps the truth inside

**User:** the drive with the t = 7 and Au18 libraries is mounted; check the stationarity log L.

**Run** (`stationarity_reward_test.py --case {t7_g16,au18_g16} --measure` then `--posterior`):
- **Inputs:** libraries `runs/test2_{t7,au18}_sf_12p5pct_g16_axifix` on the drive (257 trajectories each); mocks
  `{nbody,au18}_mock_selection_g16_sigmaDM0.271_N36k.hdf5`, copied from the drive into `mock/`.
- **Both statistics:**
  - "plain": each tracer against its own stacked orbit, observed with K = 2 distance draws, no selection model (the version
    applied to DR4);
  - "selection-weighted": separable S_sky S_dist S_R.
- **Truths:** t = 7 Ω_b 25.20 (the simulation's finite-difference value), φ_b 27, S 1, bar_frac 1. Au18 Ω_p 36.27 ± 0.36 (our
  Dehnen measurement, `results/au18_ground_truth.json`). ~~Au18 has no family truth for S / bar_frac.~~ **WITHDRAWN (2026-12-07,
  next entry):** the Au18 G < 16 runs are in Au18's OWN family (galaxy au18, axi fixed), so bar_frac 1, S 1, φ_b 27 are the
  truth, as in `run_test2_g16_grid_strategies.sh`. With it, Au18 geo20 τ 0.1 bar_frac 1.25 (1.06–1.39) is also OUTSIDE 68%.
- **Outputs:**
  - `results/stationarity_reward_{t7_g16,au18_g16}{.csv,_posteriors.csv,_posteriors.txt}`;
  - `figures/stationarity_reward_test_{t7_g16,au18_g16}.png`.

**Ratios** A_lib / A_tracers (t = 7):
- near the truth (3 points): plain 0.78, selection-weighted 0.80;
- bar_frac < 0.7 (71 points): 0.61 and 0.70.
- **The ratio reaches 1 only at bar_frac ≈ 1.6–2.0 (figure).** Hunter+24 mock: 0.65 plain at the truth.

**Posteriors (68%):**

| mock, grid | variant | Ω_b | truth in? | bar_frac | truth in? | weak share |
|---|---|---|---|---|---|---|
| t = 7, default | χ² only | 24.96 (23.93–26.18) | yes | 1.21 (0.77–1.64) | yes | 0.12 |
| t = 7, default | plain τ 0.1 | 25.36 (24.30–26.69) | yes | **1.56 (1.23–1.86)** | **no** | 0.00 |
| t = 7, default | plain τ 0.2 | 25.01 (23.98–26.23) | yes | 1.37 (0.97–1.75) | yes | 0.04 |
| t = 7, geo20 | χ² only | 24.94 (24.15–25.84) | yes | 1.16 (0.81–1.52) | yes | 0.09 |
| t = 7, geo20 | plain τ 0.1 | 25.31 (24.50–26.18) | yes | **1.45 (1.14–1.78)** | **no** | 0.00 |
| t = 7, geo20 | plain τ 0.2 | 25.09 (24.28–25.97) | yes | 1.24 (0.93–1.59) | yes | 0.04 |
| Au18, default | χ² only | 37.72 (33.49–40.53) | yes | 1.06 | — | 0.12 |
| Au18, default | plain τ 0.1 | 38.78 (36.03–40.99) | yes (edge) | 1.19 | — | 0.01 |
| Au18, default | plain τ 0.2 | 38.10 (34.36–40.73) | yes | 1.10 | — | 0.06 |
| Au18, geo20 | χ² only | 39.22 (35.01–41.02) | yes | 1.21 | — | 0.07 |
| Au18, geo20 | plain τ 0.1 | **39.88 (37.31–41.29)** | **no** | 1.25 | — | 0.00 |
| Au18, geo20 | plain τ 0.2 | 39.56 (36.07–41.18) | yes (edge) | 1.23 | — | 0.03 |

Selection-weighted results are within 0.1 of plain in every row (csv).

**Conclusion:**
- **On all three mocks** (Hunter+24 steady state, t = 7, Au18) the term at τ 0.1 is biased:
  - bar_frac is pushed high (t = 7 1.45–1.56; Hunter+24 mock 1.27–1.29; truth 1);
  - on Au18 Ω_b is pushed up so the truth leaves the geo20 68%.
- **τ 0.2 keeps the truth inside 68% everywhere** and still cuts the weak tail (t = 7 0.09–0.12 → 0.04; Au18 0.07–0.12 →
  0.03–0.06).
- **Cause (measured):** at the truth the ratio is 0.65–0.80, not 1, so the term's reference point is wrong. The term only
  removes the weak-bar mode reliably when it is loose.
- **Consequence for DR4 (numbers from the earlier entries):** the τ 0.1 headline values are biased by this. At τ 0.2:
  - Sormani+22 fixed frame 35.26 (31.54–36.34), bar_frac 1.03;
  - Hunter+24 fixed frame 27.35 (25.04–32.39), bar_frac 0.72, slow share 0.81;
  - Hunter+24 frame-free 28.73 (23.72–33.63);
  - Sormani+22 frame-free 33.25 (27.83–35.45).

  So "the two families agree at 33–35" relied on τ 0.1.
- **Options (user to decide):** adopt τ 0.2; or correct the reference point. Correcting it would mean calibrating ln r0 on the
  mocks, against the rule of not calibrating on the mock suite, so it is not proposed as default.


## 2026-12-07 (late morning) — Decision (user): use the regular linear grid (0.3 kpc rings, ONE |z| < 2 layer) instead of geo20 for now; stationarity mock test redone on it: τ 0.1 fails on 2 of 3 mocks, τ 0.2 keeps the truth inside on all 3

**Decision (user), 2026-12-07:** "let's don't use geometric grid for now, but use regular linear grid with 1 |z| layer".
- The headline grid is `_r0.3_z2_dz2` (`--ring-width 0.3 --z-max 2 --layer-width 2`); geo20 is kept for reference.
- Memory: `project-fourier-grid-choice`.

**Au18 G < 16 scores on that grid:** the 257 per-point score files (`runs/test2_au18_sf_12p5pct_g16_axifix/sfratio_r0.3_z2_dz2_NNN.npz`,
from 2026-12-01) were on the drive, but the merge into `evals.csv` had been lost (the queue log says it was folded; the local
file lacked it). Re-merged with `rescore_empirical_selection.py --run test2_au18_sf_12p5pct_g16_axifix --estimator ratio
--n-draw 10 --ring-width 0.3 --z-max 2 --layer-width 2 --merge`: 16 columns. No re-scoring.

**Stationarity term on `_r0.3_z2_dz2`** (`stationarity_reward_test.py --case {h24mock,t7_g16,au18_g16} --posterior`; T1 of that grid
from `chi2_jitter_per_grid_<case>.csv`; Au18 truth now (36.27, 27, 1, 1), see the withdrawal above):

| mock (truth Ω_b) | ratio at the truth (plain / sel.) | variant | Ω_b | in? | bar_frac | in? | weak share |
|---|---|---|---|---|---|---|---|
| Hunter+24 steady state (32.5) | 0.65 / 0.84 | χ² only | 32.92 (26.08–36.01) | yes | 0.83 (0.61–1.12) | yes | 0.31 |
| | | plain τ 0.1 | **34.21 (32.78–35.87)** | **no** | **1.25 (1.08–1.41)** | **no** | 0.00 |
| | | plain τ 0.2 | 34.16 (32.03–36.45) | yes | 1.06 (0.86–1.31) | yes | 0.04 |
| t = 7 (25.20) | 0.78 / 0.80 | χ² only | 24.93 (23.99–25.97) | yes | 1.16 (0.77–1.55) | yes | 0.11 |
| | | plain τ 0.1 | 25.40 (24.44–26.46) | yes | **1.48 (1.17–1.80)** | **no** | 0.00 |
| | | plain τ 0.2 | 25.10 (24.16–26.16) | yes | 1.29 (0.95–1.65) | yes | 0.04 |
| Au18 (36.27) | 0.84 / 0.86 | χ² only | 37.50 (33.94–40.35) | yes | 1.09 (0.77–1.33) | yes | 0.11 |
| | | plain τ 0.1 | 38.85 (36.11–40.71) | yes (edge) | 1.19 (0.98–1.36) | yes | 0.01 |
| | | plain τ 0.2 | 38.19 (34.78–40.49) | yes | 1.13 (0.86–1.34) | yes | 0.06 |

- **τ 0.1 puts the truth outside 68% on 2 of 3 mocks:** Hunter+24 mock in both Ω_b and bar_frac; t = 7 in bar_frac.
- **τ 0.2 keeps the truth inside 68% in Ω_b and bar_frac on all three** and cuts the weak share from 0.11–0.31 to 0.04–0.06.
- **Selection-weighted** is close to plain except on the Hunter+24 mock (its selection is not heliocentric), where it fixes
  τ 0.1.
- **The ratio at the truth is 0.65–0.84, not 1,** on every mock; the term's reference point is biased.
- Outputs: `results/stationarity_reward_{h24mock,t7_g16,au18_g16}{.csv,_posteriors.csv,_posteriors.txt}`,
  `figures/stationarity_reward_test_{h24mock,t7_g16,au18_g16}.png` (dotted: the 0.3 kpc one-layer grid).

**DR4 on the 0.3 kpc one-layer grid** (already computed; from the earlier entries):
- **Sormani+22, frame free:** plain 30.06 (26.24–34.61), bar_frac 0.77; τ 0.1 33.69 (30.30–35.70), 0.95; **τ 0.2 32.89
  (27.72–35.46), 0.89, share Ω < 30 0.29.**
- **Hunter+24, frame free:** τ 0.1 32.07 (27.87–35.04), 1.08; **τ 0.2 27.83 (22.65–33.64), 0.76, share Ω < 30 0.60.**
- **Fixed frame, symmetrised, τ 0.1:** Sormani+22 35.55 (34.32–36.50); Hunter+24 32.86 (28.17–34.79). τ 0.2 on this grid is not in
  the tables.

**Grid-dependent results still on geo20:** the Sormani+22 standard-frame L_dyn conditional (4.41 kpc). Redo on `_r0.3_z2_dz2`:
the conditional + 12 draws, ~1–2 h at normal speed. Proposed, not run.


## 2026-12-07 (midday) — Why the stationarity term is biased: the DISTANCE ERRORS IN THE ORBITS' INITIAL CONDITIONS weaken the library's bar (t = 7: ratio 0.97 → 0.78); neither the selection nor the blur of the observed positions does, and weighting with the exact selection function does not help

**User:**
- Show the posterior of the regular-grid version; the earlier figure had too many lines in one panel.
- Why would requiring stationarity in density bias the result? Is it a distance-error problem or a selection-function problem?

**1. Clean corner plots, regular grid only** (`plot_stationarity_mock_corners_regular_grid.py`):
- **Layout:** one figure per mock, three full corner plots side by side, one posterior each (χ² only | + term τ 0.1 | τ 0.2,
  plain statistic), truth in orange. Grid: 0.3 kpc rings, one |z| < 2 layer, its own T1.
- **Figures:** `figures/stationarity_term_mock_corner_regular_grid_{h24mock,t7_g16,au18_g16}.png`.
- **Numbers:** `results/stationarity_term_mock_corner_regular_grid.txt`; chains in
  `results/stationarity_reward_<case>_chain_r0.3_z2_dz2_<variant>.npy`.

| mock | χ² only: Ω_b / bar_frac (truth in?) | τ 0.1 | τ 0.2 |
|---|---|---|---|
| Hunter+24 steady state (32.5, f 1) | 32.92 / 0.83 (in / in), weak 0.31 | **34.25 (32.76–35.95) / 1.25 (1.08–1.41) (OUT / OUT)** | 34.15 / 1.09 (in / in), weak 0.03 |
| t = 7 (25.20, f 1) | 24.93 / 1.16 (in / in), weak 0.11 | 25.36 / **1.50 (1.19–1.81) (in / OUT)** | 25.14 / 1.29 (in / in), weak 0.04 |
| Au18 (36.27, f 1) | 37.50 / 1.09 (in / in), weak 0.11 | 38.99 / 1.19 (in / in) | 38.21 / 1.14 (in / in), weak 0.05 |

(Au18 φ_b is 23.3–23.7, outside 68% of 27 in all three variants, including χ² only, so it is not caused by the term. Au18 S is
OUT at τ 0.1 only: 1.18 (1.02–1.36).)

**2. Decomposition of the ratio at the TRUTH** (`stationarity_ratio_decomposition_mocks.py`):
- **Set-up:** own family, bar_frac 1, S 1, φ_b 27, true Ω_b; 1 Gyr, 50 Myr; same A2 statistic.
- **Mock contents:** the true 6D (`*_true`) and the exact selection tables (S_sky, S_dist, S_R) the mocks were built with.
- **Outputs:** `results/stationarity_ratio_decomposition_mocks.{csv,txt}`.

| test | t = 7: A_lib / A_data = ratio | Au18 |
|---|---|---|
| 0 no selection, no errors (36k parent particles, mass-weighted) | 0.2798 / 0.2964 = **0.944** | 0.3053 / 0.2932 = **1.041** |
| A selection only (tracers' true 6D, unobserved library) | 0.2631 / 0.2725 = **0.965** | 0.2811 / 0.3036 = **0.926** |
| A + exact selection weights | 0.890 | 0.938 |
| B + distance errors in the OBSERVATION (orbits from the true 6D, observed K = 2) | 0.2782 / 0.2861 = **0.972** | 0.2811 / 0.3002 = **0.936** |
| B + exact selection weights | 0.940 | 0.958 |
| **C pipeline: orbits from the OBSERVED 6D, observed K = 2** | 0.2231 / 0.2861 = **0.780** | 0.2563 / 0.3002 = **0.854** |
| C + exact selection weights | 0.728 | 0.876 |

- **The drop happens between B and C** (t = 7: 0.97 → 0.78; Au18: 0.94 → 0.85), i.e. when the orbits start from the
  error-scattered positions and velocities. The library's A2 falls 20% (t = 7: 0.278 → 0.223) and 9% (Au18: 0.281 → 0.256)
  while the data side is unchanged.
- **Blurring the observed positions alone (A → B)** leaves the ratio unchanged (0.965 → 0.972; 0.926 → 0.936).
- **Selection alone (0 → A):**
  - t = 7 none (0.944 → 0.965);
  - Au18 −0.12 (1.041 → 0.926).
  - The no-selection baseline itself sits 0.94–1.04, so this test is good to about ±0.05.
- **Weighting with the EXACT selection function does not restore 1** (C: 0.780 → 0.728; 0.854 → 0.876). So the separable
  forward model cannot fix it, and that explains why "selection-weighted" ≈ "plain" on t = 7 and Au18.

**Answer: mainly a distance-error problem, through the orbits' initial conditions, not a selection problem.** A tracer with a
12.5% distance error has a displaced position along the line of sight and a tangential velocity wrong by the same fraction, so it
is integrated on a different orbit. Hypothesis, untested: such orbits support the bar less, so the stacked library's bar is weaker
than the observed one even at the truth. A stronger trial bar compensates, hence bar_frac too high at τ 0.1. DR4 Miras have 10–19%
distance errors, so the same deficit (~0.8) is expected.

**Options (user to decide):**
1. τ 0.2: tolerates the ~0.8 deficit; truth inside 68% on all three mocks.
2. A forward-modelled reference: at a few points, simulate the IC-error effect from the model itself and use ln(r / r0). This
   draws a "true" set from the library, scatters it with the data's distance errors and re-integrates. Not a calibration on the
   mock suite; ~1 h. Proposed, not run.


## 2026-12-07 (afternoon) — The stationarity ratio against bar_frac in Hunter+24: it rises with bar_frac and with SLOWER Ω_b, and never reaches 1 in the median; in DR4 the kinematically preferred slow, weak solutions sit at 0.66–0.80, inside the 0.65–0.85 the mocks show at their truth

**User:** show again, in the Hunter+24 potential, the ratio (stacked-orbit bar after integration / observed bar, the value in the
final ln L) as a function of bar_frac.

**Script:** `plot_stationarity_ratio_vs_bar_frac_hunter24.py`. **Figure:**
`figures/stationarity_ratio_vs_bar_frac_hunter24_dr4_and_mock.png`. **Numbers:** `results/stationarity_ratio_vs_bar_frac_hunter24.txt`.
- **Statistic:** the plain ratio of the final ln L.
- **Panels:** DR4 Hunter+24 frame fixed (832), DR4 Hunter+24 frame free (1024), Hunter+24 steady-state mock (384).
- **Overlays:** colour = Ω_b; median per bar_frac bin; the 20 best kinematic χ² on the 0.3 kpc one-layer grid circled; grey band =
  the ratio at the truth on the three mocks.

**Median ratio per bar_frac bin:**

| bar_frac | 0.31 | 0.44 | 0.56 | 0.69 | 0.81 | 0.94 | 1.06 | 1.19 | 1.31 | 1.44 |
|---|---|---|---|---|---|---|---|---|---|---|
| DR4, frame fixed | 0.44 | 0.53 | 0.59 | 0.68 | 0.73 | 0.81 | 0.87 | 0.91 | 0.95 | 0.96 |
| DR4, frame free | 0.45 | 0.51 | 0.58 | 0.64 | 0.69 | 0.75 | 0.81 | 0.84 | 0.91 | 0.90 |
| Hunter+24 mock (truth bar_frac 1) | — | — | 0.43 | 0.49 | 0.52 | 0.59 | 0.63 | 0.63 | 0.70 | 0.73 |

- **The ratio rises with bar_frac in all three, and at fixed bar_frac it is HIGHER for slower Ω_b.** Purple (Ω ≈ 15–25) sits on
  top, yellow (40–45) at the bottom. So the term partly rewards slow patterns, not only strong bars.
- **The median never reaches 1** (≤ 0.96). In the mock it is 0.62 at the truth's bar_frac (0.9–1.2).
- **The 20 best kinematic χ²:**
  - DR4 frame fixed: bar_frac 0.91 (0.27–1.30), ratio 0.86 (0.65–1.00), Ω 31.7;
  - DR4 frame free: bar_frac 0.54 (0.28–1.47), ratio 0.77 (0.66–0.91), Ω 25.4;
  - mock: bar_frac 0.81, ratio 0.57.
- **DR4 frame free, the two branches:**
  - slow & weak (Ω < 28, bar_frac < 0.7, 254 points): ratio 0.66 (0.52–0.80);
  - fast & strong (Ω 31–36, bar_frac 0.9–1.2, 27 points): 0.85 (0.52–0.96).
- **Consequence:** with the truth expected at ~0.65–0.85 (mocks), the slow, weak branch of Hunter+24 is NOT excluded by
  stationarity; only a term that rewards ratio ≈ 1 (τ 0.1) pushes it out. That is consistent with the mock bias above.
- **Caveat:** the mock band comes from three mocks with 12.5% distance errors. The DR4 errors are 10–19% and the expected ratio at
  the truth for DR4 is not measured.


## 2026-12-07 (afternoon) — The stationarity ratio AT THE GROUND TRUTH across all 25 G < 16 mocks: 0.79 (0.74–0.84), never 1; ln-scatter 0.065 between galaxies; distance errors in the initial conditions cost 15%

**User:** check this ratio across the 25 galaxies of the library and give general statistics at the ground-truth potential.

**Run** (`stationarity_ratio_at_truth_suite.py`; per galaxy `--galaxy <g>`, then `--summary`):
- **Set-up:** 12 N-body snapshots (t2 … t7) and 13 Auriga galaxies, each in its own family at bar_frac 1, S 1, φ_b 27°.
- **Truth Ω_b:** N-body from the simulation's finite-difference pattern speed (table on the drive); Auriga from run_meta
  omega_truth, as `run_test2_g16_grid_strategies.sh`.
- **Integration:** the mock tracers, 1 Gyr, accuracy 1e-5, 50 Myr.
- **Ratios** (same statistic and code as the decomposition):
  - C (the ratio in ln L);
  - C_S (exact selection weights);
  - B (orbits from the true 6D);
  - A (selection only).
- **Cost:** ~3 min per galaxy (3 workers × 4 threads). Au28's first attempt left no output and was rerun alone.
- **Outputs:** `results/stationarity_ratio_at_truth_suite/<galaxy>.json`, `results/stationarity_ratio_at_truth_suite.{csv,txt}`,
  `figures/stationarity_ratio_at_truth_across_25_mocks.png`.

**Statistics (25 galaxies):**

| ratio | all: median, mean ± std, 16–84%, range | N-body (12) median (range) | Auriga (13) median (range) |
|---|---|---|---|
| **C: in ln L** | **0.787, 0.792 ± 0.052, 0.738–0.840, 0.705–0.929** | 0.787 (0.712–0.824) | 0.787 (0.705–0.929) |
| C_S: + exact selection weights | 0.773, 0.798 ± 0.068 | 0.750 (0.687–0.773) | 0.854 (0.746–0.931) |
| B: orbits from the true 6D, observed | 0.940, 0.936 ± 0.053 | 0.983 (0.895–1.001) | 0.913 (0.830–1.000) |
| A: selection only | 0.926, 0.922 ± 0.064 | 0.971 (0.890–1.024) | 0.887 (0.805–0.977) |

- **The ratio at the truth is ~0.79 in every kind of galaxy; it never reaches 1.**
  - In ln: mean −0.235, std 0.065 between galaxies.
  - Highest: Au28 0.929. Lowest: Au5 0.705 and t2.625 0.712.
- **Distance errors in the initial conditions** (C / B): median 0.849 (0.785–0.929); N-body 0.807, Auriga 0.882. This is the
  main loss everywhere.
- **Selection alone** (A): ~0.97 for N-body, ~0.89 for Auriga. A smaller, second effect, larger in Auriga.
- **Exact selection weights** help Auriga (0.787 → 0.854) but not N-body (0.787 → 0.750).
- **Penalty the term puts on the TRUTH,** 0.5 (ln C / τ)²: τ 0.1 median 2.86 (0.27–6.12) in ln L; τ 0.2 median 0.71.
- **Trend with Ω_b:** corr(C, Ω_true) = −0.19 over all, −0.73 within the N-body sequence. The early, fast snapshots t2–t2.625 sit
  at 0.71–0.73; the later ones at 0.78–0.82. Hypothesis, untested: the younger bar is less stationary.

**Implication:** a term that rewards ratio = 1 is biased by ln 0.79 ≈ −0.24 at the truth. A reference r0 ≈ 0.79 with a width of at
least the between-galaxy scatter (0.065 in ln) would be consistent with all 25. But setting r0 from the mock suite is a
calibration on the mocks (cf. the rule for T). The alternative is the forward-modelled reference for the data itself (entry
above). User to decide.


## 2026-12-07 (afternoon) — The stationarity ratio as a PRIOR (0.65 ≤ ratio ≤ 1) instead of a likelihood term: unbiased on t = 7 and Au18, but it no longer removes Hunter+24's slow, weak mode (78% below Ω 30)

**User:** given its range and variation, use the ratio not as a metric but as a prior. Require 0.65 ≤ ratio ≤ 1: what do t = 7, Au18
and the DR4 Miras in Sormani+22 and Hunter+24 give?

**Method** (`stationarity_ratio_prior_posteriors.py`):
- **Likelihood:** ln L = −(χ² − χ²_min) / (2 T1) on the regular grid (0.3 kpc rings, one |z| < 2 layer), its own T1.
- **Prior:** uniform in the box and 0.65 ≤ ratio ≤ 1, with ratio = the plain statistic (as in ln L before).
- **How the prior is applied:** ln(ratio) is emulated with the pipeline emulator; 5-fold CV rms 0.033 (t = 7), 0.015 (Au18),
  0.026 (DR4 S22), 0.025 (DR4 H24). The prior is applied to the emulated value in emcee (pipeline settings).
- **Data sets:**
  - the mocks with their plain-library χ²;
  - DR4: the fixed-frame 832-point libraries (log P ≤ 2.6) with the adopted symmetrised χ² and the fixed-frame ratios
    (`stationarity_reward_dr4_{s22,h24}.csv`).
- **Outputs:**
  - `results/stationarity_ratio_prior_posteriors.{csv,txt}`, `results/stationarity_ratio_prior_chain_<case>_<variant>.npy`;
  - `figures/stationarity_ratio_prior_0p65_to_1_corner_regular_grid_{t7_g16,au18_g16,dr4_s22,dr4_h24}.png`: two full corners each,
    χ² only | χ² + prior.

| case | design points inside [0.65, 1] | χ² only: Ω_b, bar_frac, weak / slow share | + prior 0.65–1 | χ²-only posterior outside [0.65, 1] |
|---|---|---|---|---|
| t = 7 (25.20, f 1) | 69% | 24.97 (24.02–26.01) in, 1.16 (0.78–1.56) in; 0.11 | 24.96 (24.02–26.01) in, 1.16 (0.79–1.56) in; 0.10 | 1% |
| Au18 (36.27, f 1) | 58% | 37.45 (33.89–40.40) in, 1.08 (0.77–1.31) in; 0.11 | **36.44 (33.19–39.31) in, 0.99 (0.71–1.21) in**; 0.15 | 21% (ratio > 1) |
| DR4 Sormani+22 | 51% | 35.05 (28.29–36.30), 0.99 (0.59–1.12); weak 0.21, Ω < 30 0.22 | 34.81 (27.77–36.24), 0.96 (0.55–1.08); 0.24, 0.24 | 16% |
| DR4 Hunter+24 | 49% | 26.49 (23.85–31.52), 0.67 (0.42–0.99); weak 0.54, Ω < 30 0.79 | 26.63 (23.89–31.89), 0.67 (0.43–0.99); 0.54, 0.78 | 1% |

(Au18 φ_b is 23.7–24.0, outside the 68% of 27 with and without the prior, as before.)

- **The prior does not bias the mocks:**
  - t = 7 is unchanged (its posterior already sits at ratio ≈ 0.81);
  - on Au18 it removes the 21% of the χ²-only posterior with ratio > 1 and moves Ω_b and bar_frac TOWARDS the truth
    (37.45 → 36.44; 1.08 → 0.99).
- **But it hardly constrains DR4:**
  - Sormani+22 loses only its ratio > 1 tail (16%), and the weak share stays at 0.24;
  - Hunter+24 is unchanged: 78% below Ω 30, bar_frac 0.67, because its slow, weak solutions have ratios 0.66–0.80, inside
    [0.65, 1] (ratio entry above).
- **Conclusion (measured):** as a prior compatible with all 25 mocks (truth 0.71–0.93), the stationarity ratio cannot exclude
  Hunter+24's slow, weak mode. The exclusion seen at τ 0.1 came from the reference ratio = 1, which the mocks show is biased.
  Breaking the Hunter+24 degeneracy needs other information.


## 2026-12-07 (afternoon) — Ratio prior 0.7–1; and the potential's bar against the Miras': the slow, weak Hunter+24 potentials have HALF the Miras' bar (0.50), but at the truth of the 25 mocks the potential's bar is 0.64 (0.47–0.75) of the tracers', so 0.50 is inside the mock range, while the fast modes (0.84 H24, 1.2 S22) lie ABOVE it

**User:**
- Change the prior to 0.7 ≤ ratio ≤ 1.
- Is the slow, weak-bar potential's bar strength far weaker than the bar measured from the Miras' density and from the stacked
  orbits?

**1. Prior 0.7–1** (`stationarity_ratio_prior_posteriors.py --lo 0.7 --hi 1`; regular grid):
- **Outputs:** `results/stationarity_ratio_prior_posteriors_0p7_to_1.{csv,txt}`, chains `*_0p7_to_1.npy`,
  `figures/stationarity_ratio_prior_0p7_to_1_corner_regular_grid_{t7_g16,au18_g16,dr4_s22,dr4_h24}.png`.

| case | design points inside | χ²-only posterior outside | + prior 0.7–1: Ω_b; bar_frac; weak / slow share |
|---|---|---|---|
| t = 7 (25.20, 1) | 56% | 10% | 25.06 (24.15–26.09) in; 1.23 (0.89–1.60) in; weak 0.04 (χ² only 0.11) |
| Au18 (36.27, 1) | 50% | 22% | 36.32 (33.22–39.29) in; 0.99 (0.72–1.21) in; weak 0.14 |
| DR4 Sormani+22 | 43% | 19% | 34.81 (27.95–36.20); 0.96 (0.57–1.09); weak 0.24, Ω < 30 0.24 |
| DR4 Hunter+24 | 42% | 13% | 26.90 (24.32–32.14); 0.70 (0.49–1.03); weak 0.50, Ω < 30 0.75 (χ² only 0.79) |

- **Still unbiased on the mocks:** truth inside 68%; Au18 Ω_b moves to 36.32.
- **DR4:** Sormani+22 unchanged; Hunter+24 slow share 0.79 → 0.75. The slow mode survives.
- **Not a guaranteed bound:** the 0.7 lower bound excludes no truth of the 25 mocks (lowest 0.705, Au5), but Au5 is only just
  inside.

**2. Bar strength over the posterior** (`bar_strength_potential_vs_miras_posterior.py --prior 0p7_to_1`):
- **The three measures:** bar-aligned A2/A0 in the 1–4 kpc rings (the measure of the 2026-12-05 table):
  - the trial potential's baryon Σ (a function of bar_frac and S, from a 14 × 12 grid);
  - the observed Miras;
  - the stacked orbits observed (ratio emulator × Miras).
- **Data:** samples of the DR4 fixed-frame posteriors.
- **Outputs:** `results/bar_strength_potential_vs_miras_posterior.{csv,txt}`, `figures/dr4_bar_strength_potential_vs_miras_and_orbits_posterior.png`.

| family, mode (+ prior 0.7–1) | share | Ω_b, bar_frac | A2 potential | A2 stacked orbits | A2 Miras | potential / Miras | orbits / potential |
|---|---|---|---|---|---|---|---|
| Hunter+24, slow (Ω < 30) | 0.76 | 26.1, 0.62 | 0.133 (0.100–0.163) | 0.203 | 0.268 | **0.50** | 1.52 |
| Hunter+24, fast (Ω ≥ 30) | 0.24 | 32.7, 1.09 | 0.225 (0.191–0.256) | 0.234 | 0.269 | **0.84** | 1.05 |
| Sormani+22, slow | 0.22 | 27.0, 0.51 | 0.157 (0.123–0.209) | 0.203 | 0.269 | **0.59** | 1.29 |
| Sormani+22, fast | 0.78 | 35.4, 1.01 | 0.319 (0.261–0.347) | 0.252 | 0.271 | **1.18** | 0.80 |

(χ² only: the same within 0.02.)

**WITHDRAWN (2026-12-07, next entry): the mock reference below and the "Answer" that rests on it are WRONG.** The mock galaxies'
potential files hold the bar at −27°, and `stacked_orbit_bar_by_mode.baryons` / `model_a2` measured them along x, so every mock
potential A2 here is × cos 54° = 0.59 too small. Corrected: potential / tracers at the truth = 1.10 (1.01–1.18), range 0.79–1.27.
The DR4 rows above are unaffected (mw and sormani22 have their bar along x: m = 2 phase 0.0°).

~~**Reference: the same measures at the TRUTH of the 25 G < 16 mocks** (own family, bar_frac 1, S 1;
`results/potential_vs_tracer_bar_strength_at_truth_suite.{csv,txt}`):~~
- ~~potential / tracers (observed): median 0.64, 16–84% 0.58–0.70, range 0.47–0.75.~~ (WITHDRAWN)
  - N-body 0.64 (0.55–0.70); Auriga 0.64 (0.47–0.75).
  - Lowest Au12 0.47 and Au5 0.49; highest Au10 0.75.
- **Stacked orbits vs potential at the truth:** above it in every mock (0.153–0.285 vs 0.105–0.257).

**Answer:**
- **Yes:** in the slow, weak Hunter+24 mode the potential's bar is half the Miras' bar (A2 0.13 vs 0.27), and the stacked orbits
  sit in between (0.20).
- ~~But "far weaker" is not unphysical by this measure ... the slow mode's 0.50 is inside that range.~~ (WITHDRAWN)
- ~~The fast modes lie ABOVE every mock: Hunter+24 0.84; Sormani+22 1.18.~~ (WITHDRAWN)
- **Caveat:** the mocks' tracers are all star particles selected like the Miras. The Miras are an old population; the
  tracer-to-mass bar ratio depends on the tracers' age / kinematics and on the disc normalisation of each family. So this ratio is
  suggestive across families, not a calibrated test. Not established.


## 2026-12-07 (late afternoon) — CORRECTION: at the truth the potential's bar equals the tracers' bar (1.10, range 0.79–1.27), not 0.64; the selection changes the tracers' bar by only −8% / +4%; both slow, weak DR4 modes (0.50 Hunter+24, 0.59 Sormani+22) lie below all 25 mocks

**User:**
- The difference between the potential's bar and the mock Miras' bar is understandable, because the mocks were built to match the
  Miras' spatial distribution.
- In the Milky Way the bar strength should not change that much between the mass and the tracers.

**Error found while checking the user's point:**
- The mock galaxies' raw potential files hold the bar at −27° (m = 2 phase measured: −26.9° t = 7, −27.3° t4, −26.2° Au18,
  −26.3° Au5). `bar_aligned_potential` rotates them onto x; `stacked_orbit_bar_by_mode.baryons` does not.
- So `model_a2` measured them along x: × 0.579–0.608 = cos 54°.
- Hunter+24 (mw) and Sormani+22 are exported with the bar along x (phase 0.0°), so every DR4 number (here and in the
  2026-12-05 table) is correct.
- **Fixed:** `model_a2(pot, bar_deg)` and `files_bar_angle_deg(galaxy)`, with the default unchanged. Other users of the helper
  (`bar_alignment_reward_mock.py`, the 12-05 table) use mw / sormani22 only, so they are unaffected.

**Corrected reference** (`potential_vs_tracer_bar_strength_at_truth_suite.py` → `results/potential_vs_tracer_bar_strength_at_truth_suite.{csv,txt}`;
own family, bar_frac 1, S 1, potential measured about its own bar):
- **potential / tracers (observed): median 1.10, 16–84% 1.01–1.18, range 0.79–1.27.**
  - N-body 1.10 (0.99–1.18); Auriga 1.08 (0.79–1.27).
  - Lowest Au12 0.79 and Au5 0.80; highest Au10 1.27.
- **Against the true positions of the selected tracers:** 1.09 (1.00–1.15), range 0.86–1.19.
- **Does the Mira-matching selection change the tracers' bar?** Little, so the user's suggestion is not supported:
  - t = 7: all star particles 0.296 → selected (true positions) 0.273 (−8%) → observed 0.286; potential 0.298 (potential / all
    stars 1.00);
  - Au18: 0.293 → 0.304 (+4%) → 0.300; potential 0.302 (1.03).

**DR4 against the corrected reference** (prior 0.7–1 posterior; previous entry):

| mode | potential / Miras | vs the mocks' 0.79–1.27 at the truth |
|---|---|---|
| Hunter+24 slow (Ω 26.1, bar_frac 0.62) | **0.50** | below all 25 |
| Sormani+22 slow (Ω 27.0, bar_frac 0.51) | **0.59** | below all 25 |
| Hunter+24 fast (Ω 32.7, bar_frac 1.09) | 0.84 | inside (low end; Au5 0.80, Au12 0.79) |
| Sormani+22 fast (Ω 35.4, bar_frac 1.01) | 1.18 | inside (≈ 84th percentile) |

- **The user's intuition holds:** when the model is right, the potential's bar matches the tracers' bar to ~10%.
- **The slow, weak modes** need a mass bar at half the Miras' bar, which none of the 25 mocks shows. This measure, done correctly,
  DOES separate the modes.
- **Caveats:**
  - The Miras are an old population; the mocks' tracers are all star particles.
  - The MW families' axisymmetric normalisation differs from each mock's own.
  - Hypothesis, untested: an old population traces the mass bar at least as strongly as all stars.

**Proposed (not run):** use this as a prior, as for the stationarity ratio: 0.79 ≤ A2_potential / A2_Miras ≤ 1.27 (the 25 mocks'
range). It depends only on (bar_frac, S) through the potential (no emulator) and on φ_b through the Miras. ~10 min for both
families.


## 2026-12-07 (evening) — Prior: the potential's bar within ±30% of the observed Miras' bar. Unbiased on t = 7 / Au18; DR4: Sormani+22 Ω_b 35.04 (31.85–36.16), bar_frac 0.99; Hunter+24 Ω_b 32.94 (30.91–34.69), bar_frac 1.10 — the slow, weak mode is gone

**User:** put a prior that the potential's bar strength must be within ±30% of the observed Miras'. What do Sormani+22 and Hunter+24
give?

**Method** (`potential_bar_prior_posteriors.py`; sampler and corners shared with `stationarity_ratio_prior_posteriors.py`):
- **Prior:** 0.7 ≤ A2_potential(bar_frac, S) / A2_Miras(φ_b) ≤ 1.3.
  - A2_potential: the baryon Σ about the potential's own bar axis, 14 × 12 table, interpolated.
  - A2_Miras: the observed tracers in the trial bar frame, interpolated in φ_b.
  - Same statistic as before (bar-aligned A2/A0, 1–4 kpc, |z| < 3). Deterministic, no emulator.
- **Likelihood:** regular grid (0.3 kpc rings, one |z| < 2 layer) at its own T1. DR4 uses the fixed frame and the symmetrised χ².
- **Bias check:** at the truth the ratio is 1.04 (t = 7) and 1.01 (Au18); all 25 mocks lie in 0.79–1.27, so ±30% keeps every
  truth.
- **Outputs:**
  - `results/potential_bar_prior_posteriors_0p7_to_1p3.{csv,txt}`, chains `results/potential_bar_prior_chain_<case>_<variant>_0p7_to_1p3.npy`;
  - `figures/potential_bar_prior_0p7_to_1p3_corner_regular_grid_{t7_g16,au18_g16,dr4_s22,dr4_h24}.png` (χ² only | + prior).

| case | design inside | χ²-only posterior outside | χ² only: Ω_b; bar_frac; S | + potential-bar prior: Ω_b; bar_frac; S; weak / slow share | + also ratio prior 0.7–1 |
|---|---|---|---|---|---|
| t = 7 (25.20, 1, 1) | 42% | 28% | 24.97 in; 1.16 in; 0.94 | **24.83 (23.98–25.77) in; 1.11 (0.81–1.42) in; 0.94**; 0.06 / — | 24.87; 1.12 |
| Au18 (36.27, 1, 1) | 42% | 42% | 37.45 in; 1.08 in; 1.14 | **36.12 (33.86–38.28) in; 0.95 (0.77–1.15) in; 1.09**; 0.08 / 0.00 | 36.17; 0.97 |
| DR4 Sormani+22 | 34% | 32% | 35.05 (28.29–36.30); 0.99 (0.59–1.12); 1.34 | **35.04 (31.85–36.16); 0.99 (0.80–1.07); 1.36**; 0.06 / 0.07 | 34.99 (31.19–36.19); 0.97 |
| DR4 Hunter+24 | 28% | 80% | 26.49 (23.85–31.52); 0.67 (0.42–0.99); 1.16 | **32.94 (30.91–34.69); 1.10 (0.95–1.26); 1.11**; 0.00 / 0.10 | 32.75 (30.65–34.45); 1.08 |

(φ_b: t = 7 25.5 in; Au18 23.8, outside the 68% of 27 with every variant, as before; DR4 Sormani+22 22.8, Hunter+24 23.6.)

- **Mocks:** the truth stays inside 68% in Ω_b, S and bar_frac. Au18 moves onto its truth (Ω_b 37.45 → 36.12, truth 36.27;
  bar_frac 1.08 → 0.95).
- **DR4 Hunter+24:** the prior removes 80% of the χ²-only posterior, i.e. the whole slow, weak mode. The rest is a single mode at
  Ω_b 32.9 ± 1.9, bar_frac 1.10, with the potential/Miras bar ratio at 0.84. The design reaches at most ~1.06 (95%), so this family
  only satisfies the prior near its strongest bars.
- **DR4 Sormani+22:** the slow tail drops from 22% to 7%; Ω_b 35.0 (31.9–36.2), bar_frac 0.99, potential/Miras 1.16.
- **The two families now agree within 1σ:** 32.9 (30.9–34.7) and 35.0 (31.9–36.2). Adding the stationarity-ratio prior on top
  changes nothing (≤ 0.2 in Ω_b).
- **Caveats:**
  - The prior assumes the Miras trace the mass bar to within ±30%, as all stars do in the 25 mocks (1.10, 0.79–1.27). The Miras
    are an old population; not tested on an old sub-population.
  - The fixed solar frame is our default (R0 8.122), not the standard 8.178.

## 2026-12-07 — Smoother Mira kinematic maps with an adaptive kernel

**User:** "the figure is still quite noisy. Is there any way you can improve the smoothness of this figure? For example sample more stars
around a small region that doesn't affect the pattern of the plot?"

**Inputs.**
- **Script:** `scripts/dr4_mira_kinematic_maps_deconvolved_adaptive_kernel.py`.
- **Figure:** `figures/gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_deconvolved_zhang2024_adaptive_kernel_sigma_orange_coolwarm_lmc_wesenheit0686_relation_zmax3.png`.

**Method.**
- Same data, errors and Zhang+24 eq. 3 deconvolution as the 0.5 kpc pixel figure (|z| < 3, 48,747 Miras).
- Nodes every 0.25 kpc. Each uses the stars within r = clip(distance of its 50th nearest star, 0.25, 0.75 kpc), at least 20 stars.
- Neighbouring nodes overlap, so adjacent values are correlated.

**Kernel radius by R:**

| R (kpc) | 0–2 | 2–4 | 4–6 | 6–8 | 8–10 | 10–12 |
|---|---|---|---|---|---|---|
| median r (kpc) | 0.25 | 0.27 | 0.40 | 0.54 | 0.63 | 0.75 |
| at the 0.25 floor | 98% | 41% | 21% | — | — | — |
| at the 0.75 cap | 0% | 0% | 0% | 27% | 38% | 81% |
| median stars per node | 187 | 50 | 50 | 50 | 49 | 35 |

**Pattern kept.**
- **V_R m = 2 at R 1–4 kpc** (map-based, equal weight per area): old pixels 20.0 km/s at −19.2°; kernel 20.1 at −19.7°. The per-star fit gives
  24.1 ± 0.9 at −17.8°.
- **Per 1 kpc ring (old / new):** 6.6 / 6.2, 15.6 / 16.0, 22.0 / 22.9, 20.5 / 20.0, 16.4 / 15.5, 9.1 / 8.3 km/s; nodes within 6°.

**Noise reduced** (robust sd of the residual from a per-ring m = 0, 2, 4 model at R 6–10 kpc, old → new):

| V_R | V_φ m > 0 | V_z | σ*_R | σ*_φ |
|---|---|---|---|---|
| 13.1 → 8.6 | 13.3 → 8.8 | 7.5 → 5.1 | 12.3 → 11.1 | 14.7 → 12.4 km/s |

- **σ* < 20 km/s:** σ*_R 2.8% → 0.1%; σ*_φ 16.0% → 1.6%.

**Caveats.**
- At R > 8 kpc single blobs of about 1.5 kpc are kernel-sized and correlated; do not read them as structure.
- The low σ* spot at the Galactic centre is the known inner-1.5 kpc deconvolution problem (errors 60–68 km/s).

## 2026-12-07 — Resonance lines in the E–L_z plane, for any pattern speed

**User:** "Can you label the E-Lz space into lines of different resonances? Can you give me the formula of how to get that line at a given
pattern speed?"

**Inputs.**
- **Script:** `scripts/plot_nbody_energy_angular_momentum_resonance_lines.py [--omega Ω_b]`.
- **Figure:** `figures/nbody_t7_energy_vs_angular_momentum_resonance_lines_omega26.02.png`.
- **Data:** whole-galaxy density and mean v_R of the t = 7 N-body. E is in the axisymmetrised AGAMA potential (`Nbody_axi.ini`), not pot_sim.

**Formula** (planar orbits in the axisymmetrised potential Φ₀):
- Φ_eff = Φ₀(R) + L_z²/2R²; the turning points R_p, R_a satisfy Φ_eff = E.
- T_R = 2∫ dR/√(2(E − Φ_eff)), so Ω_R = 2π/T_R.
- Δφ = 2∫ (L_z/R²) dR/√(2(E − Φ_eff)), so Ω_φ = Δφ/T_R.
- Resonance (l, m): m(Ω_φ − Ω_b) + l Ω_R = 0. CR (0, 2); ILR (−1, 2); OLR (+1, 2); inner / outer 4:1 (∓1, 4).
- Each line is the zero contour over an (L_z, E) grid. The integrals use R = R̄ − Δ cos ψ with 64-point Gauss–Legendre.
- In the circular limit (Ω_R → κ, Ω_φ → Ω) each line starts on the circular-orbit curve where Ω + (l/m) κ = Ω_b, i.e. Ω ∓ κ/2 (ILR / OLR) or Ω ∓ κ/4 (4:1) = Ω_b.

**Checks.**
- **Epicyclic radii at Ω_b 26.02:** ILR 3.42, CR 8.62, OLR 14.75 kpc (ground truth 3.40, 8.60, 14.74). Inner / outer 4:1: 5.52 / 11.95 kpc.
- **Near-circular limit at L_z ≈ 1,931:** Ω_R 38.77 vs κ 39.70; Ω_φ 25.60 vs Ω 26.02 km/s/kpc (lowest-E grid point, slightly eccentric).

**Caveat:** unperturbed frequencies in the axisymmetrised potential. Inside corotation of a strong bar (A2 0.40) the orbits near the ILR and 4:1
are strongly perturbed (x1 family), so those lines are approximate.

## 2026-12-07 — How Dillamore et al. draw resonance lines (literature check), and an example for McMillan17 at Ω_b = 33 km/s/kpc

**User:**
- "Is this how Dillamore et al. 2024 draw these lines? I thought they should trace the constant E_J line which has a slope of Omega_b."
- "Show me the resonance ridge in the E-Lz space for the McMillan17 potential with a bar pattern speed of 33 km/s/kpc. Give me an example
  script of how you get the figure."

**Literature check** (LaTeX sources from arXiv):
- **Dillamore, Belokurov & Evans (2024), arXiv:2402.14907:**
  - Eq. 3, m(Ω_φ − Ω_b) + l Ω_r = 0, with unperturbed isochrone frequencies, gives E_(l,m)(J_φ) in closed form (their eq. 13).
  - "in E vs J_φ space the ridges have roughly constant energy for J_φ > 0 but tend to lower energies as J_φ decreases towards and below zero."
  - E_J appears only in a remark on orbit stability.
- **Dillamore et al. (2023), arXiv:2303.00008:**
  - "in the E versus L_z plane, stars are constrained to move along straight lines of gradient Ω_b".
  - The ridges themselves are "at constant energy".
- **So:** the resonance lines come from the frequencies (as in our scripts); the slope-Ω_b E_J lines are the tracks along which stars move,
  and trapped stars librate across a resonance line along them.

**Example.**
- **Script:** `scripts/example_bar_resonance_lines_energy_angular_momentum_mcmillan17.py [--omega 33]`, standalone apart from house styling.
- **Figure:** `figures/mcmillan17_bar_resonance_lines_energy_vs_angular_momentum_omega33.png`.
- **Method:** planar orbits in agama's `McMillan17.ini`; Ω_R, Ω_φ by quadrature with R = R̄ − Δ cos ψ (128-point Gauss–Legendre). The zero contour of
  Ω_φ + (l/m) Ω_R − Ω_b is drawn separately for prograde and retrograde orbits: Ω_φ jumps from +Ω_R/2 to −Ω_R/2 across L_z = 0, and a joint
  contour drew spurious vertical lines there in the first version.
- **Checks:**
  - v_c(8.2 kpc) = 233.1 km/s.
  - Epicyclic radii at Ω_b = 33: ILR 0.97, inner 4:1 4.16, CR 7.04, outer 4:1 9.49, OLR 11.74, l/m = 1 16.18 kpc.
- **Line energies at L_z = 1,000 kpc km/s:** CR −167,084; outer 4:1 −150,747; OLR −138,942; l/m = 1 −121,979 (km/s)².
  - The prograde lines are nearly flat in E (CR spans −179,507 to −164,565) and fall towards L_z → 0, as Dillamore et al. describe.
  - The retrograde l/m = 1 branch ends at L_z → 0⁻ at E −180,825, next to the prograde CR end at −179,507. At L_z → 0, Ω_φ = ±Ω_R/2, so
    prograde l/m and retrograde l/m + 1 share Ω_R and therefore E.

## Figure index (Test 1b, N-body, perfect mock)

Figures are now filed by purpose - see `figures/README.md`. Nothing was renamed, so every name
below is still found by `find figures -name <name>`; most of the Test 1b set is in
`figures/archive/test1/`, the emulator slices and leave-one-out checks in
`figures/archive/emulator_diagnostics/`, and the corner plots in `figures/archive/posteriors/`.

| file | what it shows |
|---|---|
| `test1_nbody_square_maps_bar_length_vs_data.png` | face-on 0.5 kpc square maps of ⟨v_R⟩, ⟨v_φ⟩, σ_R, σ_φ: data, ground truth, S 1.25, S 0.8, data errors, residuals |
| `test1_nbody_square_maps_bar_strength_vs_data.png` | the same for bar_frac 1.4 and 0.7 |
| `test1_nbody_bar_length_strength_radial_profiles.png` | m = 2 amplitudes and azimuthal means vs R for the S/f models (before the 1/N fix) |
| `test1_nbody_bar_length_strength_polar_maps_*.png`, `..._polar_pull_maps.png`, `..._m2_profiles.png` | polar-cell maps and m = 2 profiles of the S/f models |
| `test1_nbody_square_maps_wrong_bar_angle_20deg_vs_27deg.png` | square maps: data and library for trial bar angles 20° (wrong) and 27° (true), and their residuals |
| `test1_nbody_ring_avg_dispersion_residuals_vs_R.png` | ring-averaged σ_R, σ_φ, σ_z: models − data vs R, with the data error band (the "hot library") |
| `test1_nbody_fourier_compression_vs_mmax.png` | Δχ² and tempered ΔlogL of the S/f models vs the highest Fourier mode kept |
| `test1_nbody_emulator_corner_logLs_meansdisp.png` | posterior: current sector likelihood, means + dispersions (tempered) |
| `test1_nbody_emulator_corner_logLs_means.png` | posterior: current sector likelihood, means only (tempered; made before the 1/N fix, which does not affect means) |
| `test1_nbody_emulator_corner_logLs_fourier_vR_m24_vphi_sigR_sigphi_m024.png` | posterior: proposed Fourier scheme |
| `test1_nbody_emulator_corner_logLs_fourier_vR_sigR_sigphi_m24_vphi_m024.png` | posterior: proposed scheme with the σ ring averages dropped |
| `test1_nbody_emulator_corner_logLs_fourier_means_m024_sigmas_m24.png` | posterior: means m ≤ 4 + all σ m = 2–4 (incl. v_z) |
| `test1_nbody_emulator_corner_logLs_fourier_{mmax4,m2to4}_meansdisp.png` | posterior: all six moments, m ≤ 4 or m = 2–4 |
| `test1_nbody_emulator_corner_logLs_fourier_symm_vR_sin24_vphi_sigR_sigphi_cos024.png` | posterior: proposed scheme with symmetry-allowed terms only (no sin for ⟨v_φ⟩/σ, no cos for ⟨v_R⟩) |
| `test1_nbody_logl_corner_logLs_*.png` | log L of the 65 evaluated points (no emulator) |
| `test1_nbody_qmc_focused_emulator_corner_logLs_fourier_stars_R0to6_vR_m24_vphi_sigR_sigphi_m024.png` | focused run (172 points), posterior: proposed scheme, Fourier terms fitted to the stars, joint covariance |
| `test1_nbody_qmc_focused_emulator_corner_logLs_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024.png` | focused run, posterior: the same without the σ ring averages |
| `test1_nbody_qmc_focused_emulator_corner_logLs_fourier_R0to6_vR_m24_vphi_sigR_sigphi_m024.png` | focused run, posterior: proposed scheme from the sector fit (control for the fitting method) |
| `test1_nbody_qmc_focused_emulator_corner_logLs_sectors_meansdisp.png` | focused run, posterior: current polar-cell likelihood, means + dispersions |
| `test1_nbody_qmc_focused_logl_corner_<column>.png` | focused run: evaluated log L (upper) and GP profile (lower) for the columns above and `logLs_fourier_stars_R0to8_…` |
| `test1_nbody_qmc_focused_emulator_{slices,loo}_<column>.png` | focused run: 1D emulator slices through truth and maximum; leave-one-out check |
| `test1_nbody_fourier_star_fit_vs_true_maps_absz_{0to1,1to2}.png` | per-star Fourier fit (m ≤ 4) from the 50k mock vs the true N-body maps (1.49 M particles): truth, reconstruction, difference, pulls, truncation |
| `test1_nbody_qmc_focused_bar_length_strength_degeneracy_<column>.png` | why S and bar_frac are weakly constrained: (S, bar_frac) posterior with curves of fixed bar potential; fractional width of the bar m = 2 potential vs R against S, bar_frac, Ω_b; Q_T(R) posterior vs truth |
| `test1_nbody_qmc_focused_fourier_coefficients_data_vs_models_absz_{0to1,1to2}.png` | Fourier coefficients (m = 0, cos/sin 2φ, cos/sin 4φ) of ⟨v_R⟩, ⟨v_φ⟩, σ_R, σ_φ vs R: data with errors against the truth model, two ridge models, a rejected Ω_b model and the all-particle N-body |
| `test1_nbody_distance_error_fourier_coefficients_perfect_vs_smeared_absz_{0to1,1to2}.png` | Test 2b: Fourier coefficients of the perfect and the distance-smeared (σ_DM = 0.265) mock against the truth model and the truth model observed with the same errors |
| `test2b_smeared_initial_conditions_fourier_coefficients_absz_{0to1,1to2}.png` | Test 2b: smeared data against libraries in the true potential from smeared initial conditions (as is; observed again) and from true initial conditions (observed) |
| `test2b_posterior_distance_draws_fourier_coefficients_absz_0to1.png` | Test 2b: smeared data against libraries from posterior distance draws (density prior; full phase-space prior), smeared stars and true positions, all observed with the errors |
| `test2b_qmc_distance_error_7p5_coadded_error_emulator_corner_logLs_{observed,asis}.png` | Test 2b, 7.5% distance error, full focused grid: posterior with the co-added error (library observed again / as is); `..._logl_corner_...` evaluated points; without `_coadded_error` and with the long column name: bootstrap-only error |
| `test2_nbody_mock_selection_vs_dr3_miras_sigmaDM0.163.png` | Test 2 mock: sky map, distance and R distributions and face-on map of the selection-function mock against the DR3 Miras |
| `osarg_zhang2024_mw_hunter24_emulator_{corner,slices,loo}_logLs_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024_sfratio.png` | real data (OSARGs, Hunter+24 family), 384 points, |Ω_b| 15–45: emulator posterior, 1D slices through the best point and the emulator maximum, leave-one-out check; `_r0.5_z2` = 0.5 kpc rings, |z| < 2. Ω_b 29.8 (23.9–36.7), preliminary (2026-11-11) |
| `presentation/pattern_speed_recovered_vs_true_nbody_and_auriga_12p5pct_black.{png,pdf}` | talk version (black background) of the 12.5% recovery: 12 N-body snapshots (blue circles, mean \|bias\| 2.8%) and 13 Auriga (orange diamonds, 3.4%), recovered vs true and fractional bias. Same runs, columns and truths as `test2_pattern_speed_recovery_12p5pct_12pt_plus_auriga.png` (t = 7: plain sfratio, 24.83; an earlier version wrongly used its sfratioK10 column, 24.85; corrected 2026-11-21). `scripts/plot_presentation_figures.py` (2026-11-12) |
| `presentation/bar_strength_profile_A2_over_A0_truth_vs_recovered_nbody_t7_black.{png,pdf}` | talk version: A2/A0(R) of t = 7, truth vs the trial potential at 300 flat-prior posterior draws (plain sfratio column), median and 16–84%. Peak: truth 0.548 at 2.5 kpc, recovered 0.429 (0.264–0.614) at 2.7 kpc (corrected 2026-11-21 from the sfratioK10 version, 0.461). Regenerated here, as the cluster's `bar_strength_profile_recovery.npz` is not in git; table `results/test2_t7_sf_12p5pct/bar_strength_profile_t7_*.npz` |
| `test2_t7_mock_thinned_to_gaia_rv_scenarios_face_on.png` | t = 7 mock (12.5%) thinned to Gaia-RV sub-samples: G < 14/15/16, G_RVS < 14, OSARG coverage and random at OSARG N (2026-11-21) |
| `test2_omega_scan_at_fixed_bar_osarg_vs_mock.png` | Ω_b scanned at a fixed bar (no emulator): predicted ⟨v_R⟩ quadrupole per Ω against the data, and the data's χ² change vs the predictions' change, for OSARG/H24, t = 7/H24 and t = 7/own (2026-11-21) |
| `test2_t7_family_mismatch_omega_profile_vs_osarg.png` | Ω_b profiles (best evaluated logLs per bin): t = 7 in its own family, t = 7 in Hunter+24 on the OSARG design, and the OSARG data (2026-11-21) |
| `test2_t7_pattern_speed_constraint_vs_gaia_rv_subsample.png` | recovered Ω_b and posterior width of those sub-samples against stars at R < 6, with the real OSARG run for reference (2026-11-21) |
| `osarg_zhang2024_mw_hunter24_posterior_vs_chi2_scale.png` | OSARG marginal posteriors with the χ² scale √(2N) = 37.3 and the measured jitter σ₁ = 29.3, σ₂ = 41.3 (2026-11-22) |
| `test2_pattern_speed_recovery_12p5pct_T1_vs_tempered.png` | 25 galaxies, recovered against true \|Ω_b\| and bias, T = 1 against the √(2N) tempering; coverage 0.36 against 0.96 (2026-11-21) |
| `test2_bar_strength_profile_recovery_T1_vs_tempered.png` | A2/A0(R) truth against the T = 1 and tempered 16–84% bands for the 12 N-body snapshots and Au18 (2026-11-21) |
| `osarg_zhang2024_mw_hunter24_corner_T1.png` | OSARG posterior at T = 1 on its own scale, with the prior box edges marked (φ_b on 20°, bar_frac against 1.5) (2026-11-22) |
| `osarg_zhang2024_mw_hunter24_corner_T1_vs_tempered.png` | the same over the √(2N) tempered posterior on the full prior box (2026-11-22) |
| `osarg_zhang2024_mw_hunter24_corner_T1_phiprior25pm2.png` | OSARG at T = 1 re-sampled with a φ_b prior 25 ± 2°: still on the 20° edge (2026-11-22) |
| `osarg_zhang2024_mw_hunter24_corner_T1_vs_tempered_phiprior25pm2.png` | the same over the tempered posterior with that prior, which moves to φ_b 24.6° (2026-11-22) |
| `data_reaction_osarg_vs_mocks.png` | how far the predictions move from the best point (Δ²) and how much worse the data find them (Δχ²) against the fractional Ω_b offset: real OSARG, the steady-state OSARG-like mock in Hunter+24, and the t = 7 runs (2026-11-24) |
| `cross_response_stars_vs_potential.png` | change of the prediction D (all terms; ⟨v_φ⟩ alone) against the fractional Ω_b change, three star sets × four families incl. the rotation-curve/bar hybrids (2026-11-24) |
| `bar_strength_and_resonances_mw_vs_mocks.png` | v_c, Q_T and midplane A2/A0 of the Milky Way family against the 12 N-body snapshots and Au18 (2026-11-24) |
| `resonances_vs_pattern_speed_mw_vs_nbody.png` | Ω, Ω ± κ/2 of the t = 7 and Milky Way families with the ±20% Ω_b band (2026-11-24) |
| `mw_hunter24_mock_from_osarg_ics_emulator_corner_…_sfratio.png` | posterior of the steady-state OSARG-like mock in Hunter+24 (2026-11-24) |
| `test2_pattern_speed_and_bar_recovery_without_vphi_m0.png` | 18 mocks: Ω_b bias, S and bar_frac with scheme B and without ⟨v_φ⟩ m = 0 (2026-11-24) |
| `osarg_zhang2024_sormani22_emulator_corner_…_sfratio.png` | OSARG posterior in the Sormani+22 family (2026-11-24) |
| `osarg_zhang2024_sormani22_posterior_vs_chi2_scale.png` | OSARG in Sormani+22: marginals at √(2N) = 37.3, σ₁ = 31.7 and σ₂ = 44.8 (the adopted T) (2026-11-24) |
| `osarg_zhang2024_sormani22_pattern_speed_posterior_by_grid.png` | OSARG in Sormani+22: |Ω_b| posterior for nine Fourier grids (incl. the radial schemes geo20, geo32, ilr01), each at its own T1 (2026-11-25; was six grids at σ₂ on 2026-11-24) |
| `mw_hunter24_mock_from_osarg_ics_pattern_speed_posterior_by_grid.png` | the same for the steady-state mock, truth 32.5 marked (2026-11-25, T1) |
| `osarg_zhang2024_sormani22_all_posteriors_by_grid_design.png` | OSARG in Sormani+22: one row per Fourier grid — the grid drawn to scale in (R, \|z\|) with N_data, T1, χ²/N, then the marginal posteriors of \|Ω_b\|, φ_b, S, bar_frac with median and 16–84% (2026-11-25, T1) |
| `mw_hunter24_mock_from_osarg_ics_all_posteriors_by_grid_design.png` | the same for the steady-state mock, truths marked (2026-11-25, T1) |
| `corner_plots_by_grid/<run>/NN_<grid>.png` | one corner plot per Fourier grid (nine) for OSARG in Sormani+22 and for the steady-state mock, each grid at its own T1, on the full prior box, with the grid's design described and drawn to scale (2026-11-25) |
| `milky_way_rotation_curves_and_resonances.png` | five Milky Way potentials (McMillan17, Sormani+22, Hunter+24, Cautun+20, gala MWP2022): v_c, the fitted-region zoom, Ω − κ/2 against the OSARG Ω_b band (2026-11-25) |
| `rotation_curves_nbody_mocks_vs_milky_way.png` | the 12 N-body snapshots' azimuthally averaged rotation curves against the Milky Way models: v_c, shape normalised at 5 kpc, (Ω − κ/2)/Ω_b with each ILR (2026-11-25) |
| `resonances_vs_pattern_speed_constraint_simulations_and_milky_way.png` | ILR/CR and ILR radius against the Ω_b posterior width for the 12 N-body, 13 Auriga and the Milky Way runs (2026-11-25) |
| `distance_error_response_t4_vs_osarg.png` | t = 4 mock at 12.5% / 20% / 20%-modelled-as-10% distance error vs OSARG and the steady-state mock: data Δχ² and prediction change D against the Ω_b step, and χ²/N at the truth (2026-11-26) |
| `corner_plots_by_grid/gaia_dr4_mira_lmcw0686_sormani22/` | Gaia DR4 Miras (LMC W 0.686 distances), Sormani+22, 832-point design: full corner plots at T1, default and geo20 grids (2026-12-04) |
| `bimodality_spatial_origin_dr4_mira_lmcw_s22.png` | DR4 Miras: Δχ² (slow − fast mode) per (R, \|z\|) block and per field, 12 replicates per point, three grids (2026-12-04) |
| `gaia_dr4_bar_resonances_local_velocity_space_{hunter24,sormani22}.png` | Gaia DR4 local (v_R, L_z/R0): density, antisymmetric part and significance (Dillamore+25 Fig. 4 recipe), with exact CR / 4:1 / OLR / 1:1 / ILR curves of each fitted potential (2026-12-06) |
| `gaia_dr4_bar_resonances_radial_phase_space_{hunter24,sormani22}.png` | Gaia DR4 (R, v_R) at 0 < L_z < 500: column-normalised density and antisymmetric part (Fig. 6 recipe) with CR / OLR / 1:1 tracks (2026-12-06) |
| `gaia_dr4_bar_resonances_disc_action_space_{hunter24,sormani22}.png` | Gaia DR4 disc within 1.5 kpc in (L_z, √J_R): density and inward fraction (Trick+19 style) with exact resonance lines (2026-12-06) |
| `dr4_mira_sormani22_x1_apocentres_standard_frame_draws.png` | Sormani+22, standard frame: filtered x1 R_apo histograms of the 12 conditional-posterior draws, second-peak removal shaded, p98 / p99 / p99.5 (2026-12-07) |
| `stationarity_reward_test_{t7_g16,au18_g16}.png` | stationarity term on the t = 7 and Au18 G < 16 mocks: ratios vs bar_frac and posteriors at τ 0.1 / 0.2, plain and selection-weighted (2026-12-07) |
| `stationarity_ratio_prior_0p7_to_1_corner_regular_grid_{t7_g16,au18_g16,dr4_s22,dr4_h24}.png` | as below with the prior 0.7 ≤ ratio ≤ 1 (2026-12-07) |
| `potential_bar_prior_0p7_to_1p3_corner_regular_grid_{t7_g16,au18_g16,dr4_s22,dr4_h24}.png` | χ² only vs χ² + prior 0.7 ≤ A2_potential / A2_Miras ≤ 1.3, regular grid, full corners (2026-12-07) |
| `dr4_bar_strength_potential_vs_miras_and_orbits_posterior.png` | DR4 Hunter+24 / Sormani+22 posterior samples: the potential's baryon bar and the stacked orbits' bar vs bar_frac, against the observed Miras (2026-12-07) |
| `stationarity_ratio_prior_0p65_to_1_corner_regular_grid_{t7_g16,au18_g16,dr4_s22,dr4_h24}.png` | χ² only vs χ² + prior 0.65 ≤ ratio ≤ 1, regular grid, full corners (t = 7, Au18, DR4 Sormani+22, DR4 Hunter+24) (2026-12-07) |
| `stationarity_ratio_at_truth_across_25_mocks.png` | stationarity ratio at the ground-truth potential for all 25 G < 16 mocks: A (selection only), B (true-6D orbits), C (the ratio in ln L) per galaxy, and the distribution of C (2026-12-07) |
| `stationarity_ratio_vs_bar_frac_hunter24_dr4_and_mock.png` | stationarity ratio vs bar_frac in Hunter+24 (DR4 fixed frame, DR4 frame free, Hunter+24 mock), coloured by Ω_b, binned median, best-χ² points, the mocks' truth band (2026-12-07) |
| `stationarity_term_mock_corner_regular_grid_{h24mock,t7_g16,au18_g16}.png` | stationarity term on the three mocks, regular grid (0.3 kpc, one |z| < 2 layer): three full corner plots per mock (χ² only, τ 0.1, τ 0.2) (2026-12-07) |
| `gaia_dr4_miras_bulge_distance_peak_vs_latitude_and_reddening.png` | distance KDEs of DR4 Miras toward the bulge (LMC W_JKs relation), split by |b| and by E(J − Ks), against R0 8.178 and our fitted 7.75 (2026-12-07) |
| `dr4_mira_sormani22_bar_and_solar_frame_corner_{geo20_z2_dz2,r0.3_z2_dz2}.png` | Sormani+22, bar + solar frame free (8 parameters, φ_b 15–30), plain library, T1 (2026-12-07) |
| `dr4_mira_sormani22_bar_and_solar_frame_stationarity_corner_{geo20_z2_dz2,r0.3_z2_dz2}.png` | the same with the stationarity term τ 0.1 (PROVISIONAL) (2026-12-07) |
| `gaia_dr4_halo_chevrons_inner_resonances.png` | Gaia DR4 low-L_z (R, v_R) antisymmetric map (star clusters masked), KDE peaks, tracks of the m = 2 resonances and of the bar's higher harmonics (−1/6, −1/4, −1/3) (2026-12-06) |
| `gaia_dr4_halo_chevrons_vR_asymmetry_vs_bar_frequency_ratio.png` | Gaia DR4 low-L_z inward fraction against each star's frequency ratio r = −(Ω_φ − Ω_b)/Ω_R, map (r, R) and 1-D (2026-12-06) |
| `gaia_dr4_halo_each_chevron_frequency_ratio_with_bar.png` | the frequency ratios carrying each of the four chevrons' inward excess, both fitted models (2026-12-06) |
| `gaia_dr4_local_velocity_asymmetry_data_vs_backward_integration_model.png` | Gaia DR4 fractional v_R asymmetry (Dillamore volume; 300 pc) vs a backward-integration model of our fitted bars (asymmetry and density contrast), with trapping regions (2026-12-06) |
| `gaia_dr4_local_velocity_space_density_contrast_with_trapping_regions.png` | Gaia DR4 local velocity space as density contrast (Dillamore volume and d < 300 pc) and v_R asymmetry, with the trapping regions (2026-12-06) |
| `gaia_dr4_disc_moving_groups_300pc_with_trapping_regions.png` | Gaia DR4 disc moving groups within 300 pc (2 km/s bins): log density, small-scale contrast and Poisson-z asymmetry, with the trapping regions (2026-12-06) |
| `gaia_dr4_local_velocity_space_with_resonance_trapping_regions.png` | Gaia DR4 antisymmetric local velocity space with the CR / 4:1 / OLR / 1:1 trapping regions of our fitted bars (Dillamore+25 method; constant Ω_b; standard frame) (2026-12-06) |
| `gaia_dr4_bar_resonances_R_vphi_ridges_{hunter24,sormani22}.png` | Gaia DR4 R–v_φ density contrast and ⟨v_R⟩ (Antoja+18 / Fragkoudi+19) with circular-orbit resonances (2026-12-06) |
| `gaia_dr4_low_Lz_stream_peaks_vs_resonance_tracks.png` | DR4 peaks of the low-L_z inward streams (Iphicles, Beret) per R bin against CR / OLR tracks for Ω_b 26–38 in both fitted potentials (2026-12-06) |
| `dr4_mira_sormani22_vs_hunter24_degeneracy_diagnostics.png` | DR4 Miras, same design in both families: kinematic and total ln L profiles over Ω_b (all / strong bars), the ridge, the stationarity ratio vs Ω_b at fixed bar_frac, the two axisymmetric v_c, and CR / ILR / 4:1 radii vs Ω_b (2026-12-06) |
| `dr4_mira_hunter24_x1_regularity_and_shape_filter_stacked_density.png` | design points 192, 423, 506, 744: R_apo of bar candidates / regular / x1 (10 Gyr, tol 0.1, Valluri drift, Petersen apocentre test) and stacked densities of x1, shape-rejected and chaotic orbits (2026-12-06) |
| `dr4_mira_hunter24_x1_regularity_and_shape_filter_lengths_by_point.png` | x1 p99.5 and max R_apo at the 11 posterior-carrying design points for each filter variant, vs the unfiltered value (2026-12-06) |
| `dr4_mira_hunter24_x1_frequency_check_ours_vs_naff.png` | our FFT-peak frequencies vs NAFF (SuperFreq port) on the same orbits re-integrated for 10 Gyr, at design points 192 and 423: frequency ratios, shape vs apocentre alignment, frequency drift (2026-12-06) |
| `dr4_mira_hunter24_x1_orbit_gallery_by_shape.png` | design point 423: example orbits per class (fat/round, elongated, inner x1, not x1) with both ratios, alignment and drift (2026-12-06) |
| `dr4_mira_hunter24_bar_dynamical_length_second_apocentre_peak_removed.png` | DR4 Miras, Hunter+24 fit: dynamical bar length with the x1 orbits beyond the first R_apo discontinuity removed — per design point before vs after, posterior with/without the stationarity term, sensitivity to the rule (2026-12-06) |
| `dr4_mira_hunter24_x1_apocentre_histograms_best_points_with_discontinuity_cut.png` | the 11 design points within Δ ln L < 2 (geo20, with the term): x1 R_apo histograms with the removed second peak in orange (2026-12-06) |
| `dr4_mira_hunter24_x1_orbits_kept_and_removed_second_apocentre_peak.png` | stacked face-on density of kept vs removed x1 orbits at 7 good-fit points: the removed ones form a ring around the bar (2026-12-06) |
| `dr4_mira_hunter24_x1_orbits_apocentres_and_stacked_density.png` | DR4 Miras, Hunter+24 fit: x1-orbit R_apo distributions (tolerance 0.2 / 0.1) and stacked face-on densities at four design points, incl. the R_apo > 6 kpc tail (2026-12-06) |
| `dr4_mira_hunter24_bar_dynamical_length.png` | DR4 Miras, Hunter+24, bar + frame free: dynamical bar length (p99.5 of x1 R_apo) at the design points vs Ω_b and S, vs fit quality, and its posterior with/without the stationarity term (2026-12-06) |
| `dr4_mira_hunter24_bar_and_solar_frame_corner_geo20_z2_dz2.png` | DR4 Miras, Hunter+24, bar + R0 + (U, V, W)☉ free (8 parameters, 1024 libraries), geo20 at T1 10.4 (2026-12-06) |
| `dr4_mira_stationarity_reward_omega_b_noselection.png` | PROVISIONAL: DR4 Miras Ω_b posteriors with the stationarity reward WITHOUT a selection model (τ 0.1, 0.2), both families and grids (2026-12-05) |
| `dr4_mira_stationarity_reward_omega_b.png` | PROVISIONAL: DR4 Miras (log P ≤ 2.6) Ω_b posteriors without and with the selection-weighted stationarity reward (τ 0.1, 0.2), plain and symmetrised χ², Sormani+22 and Hunter+24, two grids (2026-12-05) |
| `stationarity_reward_test_h24mock.png` | Hunter+24 steady-state mock: stationarity ratio unweighted vs weighted by the separable heliocentric selection, and the Ω_b / bar_frac posteriors with both rewards (τ 0.1, 0.2) (2026-12-05) |
| `bar_alignment_reward_mock_test.png` | Hunter+24 steady-state mock: bar-strength ratios (library/potential; observed library/observed tracers) at every design point, and Ω_b, bar_frac, S posteriors with the potential and stationarity rewards (τ 0.1, 0.2) (2026-12-05) |
| `solar_frame_feasibility_t7_corner_geo20_z2_dz2.png` | t = 7 mock, 8 free parameters (bar + R0, U☉, V☉, W☉), 512 libraries, geo20 |z| < 2 at T1 28.1; truths in orange (2026-12-05) |
| `dr4_mira_stacked_orbit_bar_strength_by_mode.png` | DR4 Miras (log P ≤ 2.6): bar-aligned A2/A0 of the observed Miras (t = 0) vs their stacked orbits, and of each potential's baryons, for the fast and slow modes of Sormani+22 and Hunter+24; symmetrised residual maps (2026-12-04) |
| `sormani22_bar_length_by_component.png` | Published Sormani+22 analytic components: azimuthal Σ(R), major/minor-axis Σ, A2/A0 of bar only vs total (the disc dilutes A2; the bar reaches ~5 kpc) (2026-12-04) |
| `dr4_mira_best_fit_library_surface_density_and_bar_length.png` | DR4 Miras (log P ≤ 2.6), best-fit idx 553: stacked library surface density and its non-axisymmetric part, the trial potential's baryons, A2/A0 and m = 2 phase profiles with R_half, R_phase and corotation (2026-12-04) |
| `dr4_mira_bar_length_signal.png` | DR4 Miras: χ²(S) at fixed Ω_b, φ_b, bar_frac (fast and S22 settings) by field, and the geo20 Fourier profiles (⟨v_R⟩ m=2, ⟨v_φ⟩ m=0, m=2) of the data against models with S 0.8–1.6 (2026-12-04) |
| `extreme_bar_strength_test_osarg_and_mock.png` | χ²/T1 and the library ⟨v_R⟩ quadrupole against bar_frac 0–4 with everything else fixed, OSARG (Sormani+22) and the steady-state mock (2026-11-26) |
| `bimodality_spatial_origin_osarg_s22.png` | OSARG in Sormani+22: Δχ² per (R, \|z\|) block and per field, second peak (Ω_b 37.6) and strong-bar ridge (34.5) against the posterior main peak (30.0), three grids (2026-11-25) |
| `bimodality_spatial_origin_h24mock.png` | steady-state mock in Hunter+24: Δχ² per (R, \|z\|) block and per field between the false low-Ω_b mode, the main mode and the truth, three grids (2026-11-25) |
| `posterior_degeneracies_mocks_vs_osarg.png` | posterior correlations (φ_b–bar_frac, φ_b–S, Ω_b–S, Ω_b–bar_frac) and what a ±2° φ_b prior buys, for the 25 mocks, the t7 variants and the Milky Way-family runs (2026-11-24) |
| `osarg_zhang2024_sormani22_bar_strength_profile_phib25pm2.png` | the Milky Way bar's A2/A0(R) from the OSARGs (Sormani+22, T = σ₂, φ_b 25 ± 2°) against the published Sormani+22 and Hunter+24 bars (2026-11-24) |
| `presentation/osarg_zhang2024_face_on_number_density_and_mean_vR_black.{png,pdf}` | talk version: face-on number density (log, own scale 2.6–822 stars/kpc²) and ⟨v_R⟩ (±40 km/s; ≥ 15 stars in the kernel) of the 32,977 OSARGs at \|z\| < 3 kpc (paper's final sample), σ = 0.3 kpc smoothing on 0.2 kpc pixels over ±15 kpc; Sun, Galactic centre, and a 27° bar guide line (not fitted). `scripts/plot_presentation_osarg_mira_maps.py` (2026-11-12) |
| `presentation/dr3_mira_face_on_number_density_black.{png,pdf}` | the same density map for the 53,693 DR3 Miras with DM_err < 0.4 at \|z\| < 3 kpc (own scale 6.5–2051 stars/kpc²) |
| `presentation/dr3_mira_face_on_number_density_by_G_magnitude_black.{png,pdf}` | DR3 Miras (DM_err < 0.4, \|z\| < 3 kpc) split by Gaia G (`phot_g_mean_mag`): G < 14 (16,155 stars; 2,297 at x > 0), G < 16 (41,915; 14,720), all (53,693; 22,294), on one colour scale. The LPV `mean_mag_g_fov` is 0.28 mag brighter at the median and would give 21,078 at G < 14 (2026-11-18) |
| `presentation/dr3_mira_grvs_distribution_measured_and_estimated_black.{png,pdf}` | G_RVS of the 55,074 DR3 O-rich Miras (O-rich by the file's XP classification; Gaia's `is_cstar` would flag 8,764). Measured `grvs_mag` for 2,958 (5.4%; median 11.03, max 14.03); elsewhere G_RP − 0.64 (offset and 0.26 mag MAD-sigma from those 2,958; no colour term helps). Estimated median 12.43; 85% (46,719) brighter than G_RVS = 14, 98% than 15. Calibration stars are bluer than the sample (G − RP 1.18–1.84 vs 1.43–2.00), so the reddest are extrapolated. `scripts/plot_presentation_mira_grvs_distribution.py` (2026-11-20) |
| `test1_nbody_density_stationarity.png` | density change of the libraries; counts statistic retracted (needs the selection function) |
| `corner_plots_by_grid/test2_<t\|auN>_sf_12p5pct_g16_axifix/{01_current_default_0.3kpc_rings_3_layers,07_geometric_20_rings_one_layer_z2}.png` | G < 16 re-run (2026-11-26/27): full 4-parameter corner plots at T1, one per grid, on the run's own prior box; truth in orange. `scripts/plot_corner_by_grid.py` |
| `test2_<t\|auN>_sf_12p5pct_g16_axifix_pattern_speed_posterior_by_grid.png` | G < 16 re-run: Ω_b posteriors at T1, default and geo20, with the truth. `scripts/compare_grid_strategies.py` |
| `key_results_12p5pct/test2_g16_rerun_{pattern_speed_recovered_vs_true_nbody_and_auriga,bar_strength_profile_A2_over_A0_truth_vs_recovered}[_geometric20_grid].png` | G < 16 re-run, the user's figures (2026-11-30): pattern speed recovered vs true (N-body blue circles, Auriga orange diamonds) and A2/A0(R) truth vs 300 T1-posterior draws; `_geometric20_grid` = geo20 posterior (the one to use), plain = default grid. `scripts/plot_test2_g16_recovery_figures.py` |
| `key_results_12p5pct/test2_g16_rerun_pattern_speed_recovery_by_galaxy.png` | G < 16 re-run, suite summary (2026-11-30): Ω_b recovered − truth per galaxy, default and geo20 at T1, old defective-family runs at √(2N). `scripts/summarise_test2_g16_rerun.py` |
| `mock_validation/test2_<galaxy>_mock_selection_vs_dr3_miras_G_below_16_sigmaDM0.271.png` | G < 16 mocks (36k expected; 12 N-body so far), one per galaxy: l–b maps, distance and R histograms, face-on maps of mock vs the 35,824 DR3 Miras with G < 16, DM_err < 0.4, R < 8 kpc. `scripts/make_mock_selection.py --g-max 16 --n 36000` (2026-11-26) |
| `gaia_dr4_lpv/lmc_lpv_period_vs_apparent_G_magnitude.png` | Gaia DR4 LPVs in the LMC (r < 8° of 80.89, −69.76; positions from the source_id HEALPix): (a) sky selection, (b) dominant period (largest G amplitude) vs `model_g_mean_mag` for the 38,285 modelled stars, (c) every fundamental period (58,897). `scripts/plot_dr4_lpv_lmc_period_magnitude.py` (2026-12-02) |
| `gaia_dr4_lpv/lmc_lpv_period_vs_2mass_J_H_Ks.png` | Gaia DR4 LPVs in the LMC (r < 8°) with 2MASS (via the DR3 best neighbour): dominant period vs single-epoch J, H, Ks, quality A–C in each band (37,643 / 37,591 / 37,618 stars). `scripts/check_dr4_lpv_2mass_crossmatch_lmc.py` (2026-12-02) |
| `gaia_dr4_lpv/lmc_lpv_period_luminosity_Ks_G_semi_amplitude_below_and_above_0.3.png` | Gaia DR4 LMC LPVs (r < 8°): dominant period vs single-epoch 2MASS Ks (A–C), split by ΔG = dominant G semi-amplitude < 0.3 (34,614) and ≥ 0.3 (3,004). `scripts/plot_dr4_lpv_lmc_period_ks_by_g_amplitude.py` (2026-12-02) |
| `gaia_dr4_lpv/lmc_lpv_dr3_mira_catalogue_cut_vs_G_semi_amplitude_0.3_period_luminosity.png` | DR4 LMC LPVs: (a) ΔG vs log P with ΔG = 0.3 and the DR3 catalogue's amplitude floor max(0.35, 1.2 log P − 2.22); (b) BP − RP vs log P with the DR3 colour cut; (c) period – Ks of ΔG ≥ 0.3 (grey) and the 245 passing all DR3-catalogue cuts (blue, rms 0.23 mag). `scripts/compare_dr3_mira_cut_on_dr4_lmc.py` (2026-12-02) |
| `gaia_dr4_lpv/lmc_large_amplitude_lpv_period_Ks_outliers_by_amplitude_colour_chemistry_ogle.png` | DR4 LMC LPVs with ΔG ≥ 0.3 (3,004) on the period–Ks plane with the Mira line ±3σ: coloured by ΔG, J − Ks, BP − RP; DR4 chemical_type; OGLE-III type + LSP flags; outliers whose other DR4 period lies on the line. `scripts/diagnose_lmc_large_amplitude_pl_outliers.py` (2026-12-02) |
| `gaia_dr4_lpv/lmc_orich_mira_period_luminosity_gaia_2mass_diagram_classification.png` | LMC DR4 LPVs with ΔG ≥ 0.3: (a) Gaia–2MASS diagram (W_RP − W_K vs Ks) with the Lebzelter+2018 O/C boundary; (b) period–Ks of the 1,343 O-rich, fit σ 0.21 ± 3σ; (c) period–W_KJK with the ZS23 O-rich relation. `scripts/plot_lmc_orich_mira_plr_gaia_2mass_classification.py` (2026-12-02) |
| `gaia_dr4_lpv/galactic_field_orich_mira_candidates_gaia_2mass_classification_sky_and_face_on.png` | Galactic field DR4 LPVs, ΔG ≥ 0.3 (full sky since 18:55; first made with 11 of 23 2MASS chunks): ΔW vs log P at \|b\| ≥ 3° and < 3° with the cut ΔW < 0.8; ΔW vs J − Ks of DR4-O stars; O-rich on the sky with the fetched footprint; face-on and edge-on with ZS23 W_KJK distances. `scripts/select_galactic_field_orich_miras_gaia_2mass.py field` (2026-12-02) |
| `gaia_dr4_lpv/lmc_orich_mira_period_luminosity_gaia_2mass_diagram_classification_delta_g_0.2.png` | As the ΔG ≥ 0.3 version but ΔG ≥ 0.2: 2,519 O-rich; the 0.2–0.3 slice adds sequence D (LSP) and overtone sequences, not Miras. `scripts/plot_lmc_orich_mira_plr_gaia_2mass_classification.py --min-amp 0.2` (2026-12-02) |
| `gaia_dr4_lpv/lmc_orich_mira_wesenheit_jks_scatter_at_fixed_period_delta_g_0.3.png` | LMC O-rich Miras (ΔG ≥ 0.3): W_JKs and W_KJK vs log P with broken-line fits, residuals with per-bin robust σ (0.20–0.22 at log P 2.0–2.4, rising to 0.5–0.9 above 2.6). `scripts/lmc_orich_mira_wesenheit_scatter_at_fixed_period.py` (2026-12-02) |
| `gaia_dr4_lpv/galactic_field_orich_mira_dr4_rv_sample_spatial_distribution_and_velocity_maps.png` | The 30,093 field O-rich candidates with a valid DR4 combined RV: sky, face-on, edge-on density; median v_R and v_φ maps (\|z\| < 1 kpc, 0.5 kpc pixels); median v_φ, v_R, v_z vs R. `scripts/dr4_orich_mira_rv_6d_phase_space.py 6d` (2026-12-02) |
| `gaia_dr4_lpv/dr4_mira_vR_quadrupole_test_vs_osarg_and_rv_error_by_grvs.png` | ⟨v_R⟩ maps (OSARG; DR4 Miras G_RVS < 11 and 11–12), m = 2 amplitude and node per ring for OSARG and DR4 subsets, bulge σ(v·n) and σ(v·l) against G_RVS. `scripts/test_dr4_mira_vR_quadrupole_vs_osarg.py` (2026-12-02) |
| `gaia_dr4_lpv/dr3_vs_dr4_mira_vR_quadrupole_ingredient_swap.png` | 2,291 stars with DR3 and DR4 RVs: ⟨v_R⟩ maps and m = 2 amplitude and node for all 8 DR3/DR4 combinations of RV, proper motion and distance. `scripts/test_dr4_mira_vR_quadrupole_ingredient_swap.py` (2026-12-02) |
| `gaia_dr4_lpv/dr4_published_rv_vs_mira_lc_maser_benchmark_by_grvs.png` | Gaia DR4 published RVs (valid, any flag, rv_median_robust) on the mira_lc maser benchmark (337 maser Miras): failure % per G_RVS bin for dev and hold-out, next to mira_lc's stack and default; residuals of the valid Gaia RVs vs G_RVS. `scripts/benchmark_dr4_published_rv_on_mira_lc_masers.py` (2026-12-02) |
| `gaia_dr4_lpv/lalpv_zhang2024_selection_dr3_vs_dr4_distances_lmc_and_parallax_validation.png` (and `_first_period`) | Zhang+24 LA-LPV selection, DR3 vs DR4: σ_M distributions, DR3 vs DR4 periods, LMC W_JKs–log P and scatter at fixed period, PL vs DR4 parallax distance per distance bin, DR4 parallax M_JKs–log P. `scripts/zhang2024_lalpv_selection_dr3_vs_dr4.py` (2026-12-02) |
| `gaia_dr4_lpv/lalpv_zhang2024_dr4_pl_minus_parallax_distance_modulus_and_lmc_residual_by_amplitude.png` | μ_PL − μ_parallax (DR4 poe > 20): paper's stars with DR3 vs DR4 periods, DR4-only stars by G semi-amplitude; LMC OSARG-window W_JKs residuals by amplitude. Same script (2026-12-02) |
| `gaia_dr4_lpv/lalpv_dr4_vs_dr3_sky_face_on_density_and_mean_vR_vphi_maps.png` | LA-LPVs, DR3 (Zhang+24 final) vs DR4 (same recipe, valid DR4 RV) vs DR4 new only: sky, face-on density, mean v_R and v_φ maps. `scripts/dr4_lalpv_new_stars_and_maps_vs_dr3.py` (2026-12-02) |
| `gaia_dr4_lpv/lalpv_dr4_mean_vR_maps_by_g_amplitude.png` | DR4 LA-LPV mean v_R maps by G semi-amplitude (in the Zhang+24 file, ≥ 0.05, 0.02–0.05, < 0.02): the low-amplitude far-side artefact. Same script (2026-12-02) |
| `gaia_dr4_lpv/lalpv_distance_error_from_dr4_parallaxes_and_nbody_vR_artefact_test.png` | LA-LPV distance errors from DR4 parallaxes (two-Gaussian mixture in ln(d_PL/d_true)) per sample, and the barred N-body's v_R quadrupole (near/far, node) and maps with each error model. `scripts/measure_lalpv_distance_error_vs_dr4_parallax.py` (2026-12-02) |
| `gaia_dr4_lpv/lalpv_dr4_improved_selection_distance_error_vs_dr3_and_vR_map_zhang24_relation.png` (and `_dr4recal_relation`) | Improved DR4 LA-LPV selection (Tier 1 OSARG with 5–95% G range ≥ 0.15; Tier 2 LSP): held-out PL vs DR4 parallax distances against the paper's DR3 stars, error vs PL distance, LMC P–W, mean v_R map and face-on density. `scripts/dr4_lalpv_improved_selection_and_pl_recalibration.py final` (2026-12-02) |
| `gaia_dr4_lpv/lalpv_dr4_final_distances_error_model_for_pipeline_bulge_test_and_6d_sample.png` | Final DR4 LA-LPV distances (DR4 slope, LMC zero point): bulge-peak test vs log P, held-out parallaxes, error vs distance with injections, the pipeline error model in distance modulus, Tier 1 v_R map, R distribution of the 6D stars vs DR3. `scripts/dr4_lalpv_distance_error_model_for_pipeline.py final` (2026-12-02) |
| `gaia_dr4_lpv/lmc_mira_period_jks_colour_orich_crich.png` | LMC Miras (ΔG ≥ 0.3): log P vs J−Ks, O/C by Gaia–2MASS; O-rich by OGLE-III type with running median and the period–colour fit. `scripts/plot_lmc_mira_period_jks_colour.py` (2026-12-02) |
| `gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps.png` | Miras with mira_lc re-measured DR4 RVs (V0), full 6D, \|z\| < 1: face-on density, median v_R, v_φ, σ_R, σ_φ, v_z. `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py` (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_mira_lc_vlos_vR_butterfly_vs_gaia_rv_and_lalpv.png` | Mean v_R butterfly: Miras with V0, the same Miras with Gaia's DR4 RVs, DR4 LA-LPV Tier 1; m = 2 amplitude and node per ring. Same script (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_zs23_distance_bias_by_period_parallax_bulge_and_near_far_vR_quadrupole.png` | Mira ZS23 distances: vs the DR3 catalogue's luminosity_distance; DR4 parallax and bulge-peak bias by period; near/far v_R m = 2 after rescaling per period. `scripts/test_dr4_mira_distance_bias_and_near_far_asymmetry.py` (2026-12-03) |
| `gaia_dr4_lpv/mira_pl_relation_sanders2023_lmc_vs_mw_parallax_bulge_and_near_far_test.png` | Sanders (2023) LMC vs MW O-rich Mira W_KJK relations: the relations, their difference, scatter σ(P); DR4 parallax and bulge-peak tests by period; near/far v_R m = 2. `scripts/compare_mira_pl_relations_sanders2023_lmc_vs_mw.py` (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps_sanders2023_mw_relation.png` (and `..._vR_butterfly_vs_gaia_rv_and_lalpv_sanders2023_mw_relation.png`) | The Mira kinematic maps and v_R butterfly with distances from the Sanders (2023) Milky Way PL relation. `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py --relation mw` (2026-12-03) |
| `gaia_dr4_lpv/mira_pl_relation_lmc_calibration_dr4_vs_sanders2023.png` | Our O-rich Mira W_KJK relation calibrated in the LMC (DR4 periods, no parallaxes) against Sanders (2023) LMC: data and fits, differences per variant, Milky Way near/far v_R test. `scripts/calibrate_mira_pl_relation_lmc_dr4.py` (2026-12-03) |
| `gaia_dr4_lpv/mira_vR_quadrupole_near_far_asymmetry_vs_height_sanders2023_mw_relation.png` | Mira v_R butterfly near vs far side against height: \|z\| distributions, m = 2 amplitude per \|z\| bin and side, \|z\|-matched comparisons (MW relation). `scripts/test_mira_near_far_asymmetry_vs_height.py` (2026-12-03) |
| `gaia_dr4_lpv/mira_vR_butterfly_by_period_bin_near_far_sanders2023_mw_relation.png` | Mira mean v_R maps in five log P bins and the near/far m = 2 amplitudes per bin (MW relation). `scripts/plot_mira_vR_butterfly_by_period_bin.py` (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps_sanders2023_mw_relation_logp_le_2.6.png` (and `_zmax3`; butterfly versions likewise) | Mira kinematic maps with log P ≤ 2.6 only (MW relation), \|z\| < 1 and < 3. `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py --logp-max 2.6 [--zmax 3]` (2026-12-03) |
| `gaia_dr4_lpv/mira_vR_quadrupole_near_far_vs_rv_zero_point_shift.png` | Mira v_R m = 2 near / far against a global RV shift of −5 … +5 km/s, all and by period. `scripts/test_mira_rv_zero_point_shift_near_far.py` (2026-12-03) |
| `gaia_dr4_lpv/mira_near_far_symmetry_vR_vphi_dispersions_by_period.png` | Mira near/far: m = 2 of v_R and of v_φ − ⟨v_φ⟩_{m=0}, far/near σ_R and σ_φ per ring, by period. `scripts/test_mira_near_far_symmetry_other_fields.py` (2026-12-03) |
| `gaia_dr4_lpv/mira_vR_vphi_near_far_asymmetry_vs_solar_radius_R0.png` | Mira v_R m = 2 near/far against the R0 used in the transformation (v☉ fixed, or scaled with R0), by period. `scripts/test_mira_near_far_vs_R0.py` (2026-12-03) |
| `gaia_dr4_lpv/nbody_vR_near_far_asymmetry_from_mira_distance_errors.png` | N-body truth smeared with the Mira distance errors (unbiased, and + 3 / 5 / 8% bias), with plane masks: v_R m = 2 near/far. `scripts/test_nbody_near_far_from_mira_distance_errors.py` (2026-12-03) |
| `gaia_dr4_lpv/mira_pl_distance_vs_bailer_jones_edr3_by_period.png` | Mira PL distances (MW and LMC relations) / Bailer-Jones (2021) EDR3 geometric and photogeometric distances by period: predicted-poe > 5 and > 10 selections, and the biased observed-poe selection. `scripts/test_mira_pl_relation_vs_bailer_jones_distances.py compare` (2026-12-03) |
| `gaia_dr4_lpv/mira_wesenheit_extinction_residual_colour_excess_bulge_peak_and_near_far.png` | Mira Wesenheit extinction residual: J−Ks excess against period at fixed sky position, bulge peak against excess, scans of the interstellar ratio and of a separate circumstellar coefficient against near/far symmetry. `scripts/test_mira_extinction_residual_wesenheit.py` (2026-12-03) |
| `gaia_dr4_lpv/mira_pl_relation_wesenheit_0686_vs_0473_near_far_bulge_bailer_jones.png` | Mira PL relations with Wesenheit coefficient 0.473 vs 0.686 (our LMC DR4 fit) vs 0.74 (Sanders MW, Yuan): near/far, bulge peak by period, bulge-peak trend with colour excess, Bailer-Jones by period. `scripts/test_mira_pl_relation_wesenheit_0686.py` (2026-12-03) |
| `gaia_dr4_lpv/lmc_mira_period_luminosity_relation_wesenheit_0686_vs_0473_and_scatter_by_period.png` | LMC O-rich Mira PL relation in W(0.686) and W(0.473): fits, residuals, scatter per 0.1 dex vs fitted σ(P). `scripts/plot_lmc_mira_pl_relation_w0686_vs_w0473.py` (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps_lmc_wesenheit0686_relation.png` (and the butterfly / period-bin versions with the same suffix) | Mira kinematic maps with the LMC W(0.686) relation, release v2. `scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py --relation lmc686`; `scripts/plot_mira_vR_butterfly_by_period_bin.py --table ... --suffix lmc_wesenheit0686_relation` (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_m_above_0_residuals_vphi_sigmaR_sigmaphi_coolwarm_lmc_wesenheit0686_relation.png` | Mira face-on maps (0.686 relation) with the m > 0 part of v_φ, σ_R and σ_φ (ring m = 0 term removed), coolwarm. `scripts/plot_dr4_mira_face_on_maps_m_above_0_residuals.py` (2026-12-03) |
| `gaia_dr4_lpv/mira_sigma_phi_and_sigma_R_against_azimuth_per_ring_m0_estimators.png` | Mira sector σ_φ against azimuth per ring, weighted vs equal-weight m = 0 level. `scripts/test_mira_sigma_phi_m0_estimator.py` (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_mean_abs_vR_over_vtot_map_zhang2024_lmc_wesenheit0686_relation.png` | Mira ⟨\|v_R/v_tot\|⟩ map (Zhang+24 eq. 4), its m = 2 strength and orientation per ring. `scripts/dr4_mira_kinematic_maps_deconvolved_zhang2024.py` (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_deconvolved_zhang2024_m_above_0_residuals_coolwarm_lmc_wesenheit0686_relation.png` | Mira face-on maps with measurement errors deconvolved (Zhang+24 eq. 3), m > 0 parts of V_φ, σ*_R, σ*_φ, coolwarm. Same script (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_deconvolved_zhang2024_sigma_orange_coolwarm_lmc_wesenheit0686_relation_zmax3.png` (and the \|z\| < 1 version without the suffix) | Mira face-on maps, Zhang+24 deconvolution: density (blue), V_R, V_φ m > 0, V_z (coolwarm), σ*_R, σ*_φ (orange). `scripts/dr4_mira_kinematic_maps_deconvolved_zhang2024.py` (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_mean_abs_vR_over_vtot_map_zhang2024_lmc_wesenheit0686_relation_zmax3.png` | ⟨\|v_R/v_tot\|⟩ at \|z\| < 3. Same script (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_vR_butterfly_mira_lc_rv_vs_gaia_dr4_rv_same_stars_lmc_wesenheit0686_relation_zmax3.png` | Mira v_R butterfly: our RV (all; Gaia-RV subset) vs Gaia DR4 RV (same stars), m = 2 per ring. `scripts/plot_dr4_mira_vR_butterfly_mira_lc_rv_vs_gaia_dr4_rv.py` (2026-12-03) |
| `gaia_dr4_lpv/dr4_mira_vR_butterfly_our_rv_vs_gaia_dr4_rv_two_panel_lmc_wesenheit0686_relation_zmax3.png` | Two panels, titles only: "Our Mira RV" vs "Gaia DR4 Mira RV", mean v_R, \|z\| < 3. `scripts/plot_dr4_mira_vR_butterfly_mira_lc_rv_vs_gaia_dr4_rv.py --simple` (2026-12-03) |
| `gaia_dr4_lpv/mira_location_in_gaia_colour_absolute_magnitude_diagram_with_nearby_stars.png` | Demonstration: Miras (\|b\| > 10°, dereddened, coloured by log P) in the Gaia M_G vs BP−RP diagram over 44,355 random stars within 200 pc. `scripts/plot_mira_location_in_gaia_cmd.py` (2026-12-03) |
| `nbody_t7_energy_vs_angular_momentum_density_and_mean_vR_whole_galaxy_and_solar_neighbourhood.png` | N-body t = 7 E–L_z plane: density and mean v_R, whole galaxy and 3 kpc around the Sun, with circular orbits, ILR/CR/OLR and the corotation E_J line. `scripts/plot_nbody_energy_angular_momentum_bar_signature.py` (2026-12-04) |
| `nbody_t7_energy_vs_angular_momentum_density_and_mean_vR_whole_galaxy.png` | The same, whole galaxy only (two panels). `--whole-galaxy-only` (2026-12-04) |
| `nbody_t7_energy_vs_angular_momentum_density_and_mean_vR_whole_galaxy_weighted_by_inverse_square_heliocentric_distance_dsoft1kpc.png` | N-body E–L_z, whole galaxy, weighted by 1/(d² + 1 kpc²) to favour nearby stars: density and weighted mean v_R. `scripts/plot_nbody_energy_angular_momentum_bar_signature.py --weight inverse_square` (2026-12-04) |
| `nbody_t7_energy_vs_angular_momentum_weighted_mean_vR_true_vs_mira_distance_errors{,_weight_power2,_weight_power4}.png` | N-body E–L_z, weights (d² + 1)^−p (p = 1, 2, 4): weighted density and ⟨v_R⟩, true phase space vs Mira-like distance errors (σ_DM 0.27). `scripts/test_nbody_energy_angular_momentum_vR_cancellation_and_distance_errors.py` (2026-12-04) |
| `gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_deconvolved_zhang2024_adaptive_kernel_sigma_orange_coolwarm_lmc_wesenheit0686_relation_zmax3.png` | Mira face-on maps, Zhang+24 deconvolution on an adaptive kernel (0.25 kpc nodes, 50 nearest stars, r 0.25–0.75 kpc), \|z\| < 3. `scripts/dr4_mira_kinematic_maps_deconvolved_adaptive_kernel.py` (2026-12-07) |
| `nbody_t7_energy_vs_angular_momentum_resonance_lines_omega26.02.png` | N-body E–L_z density and mean v_R with CR, ILR, OLR and 4:1 resonance lines (planar frequencies, axisymmetrised potential). `scripts/plot_nbody_energy_angular_momentum_resonance_lines.py --omega` (2026-12-07) |
| `mcmillan17_bar_resonance_lines_energy_vs_angular_momentum_omega33.png` | Example: bar resonance lines (ILR, 4:1, CR, OLR, l/m = 1) in E–L_z for McMillan17 at Ω_b = 33 km/s/kpc, with a constant-E_J line through CR. `scripts/example_bar_resonance_lines_energy_angular_momentum_mcmillan17.py --omega` (2026-12-07) |

## Next steps

### Current status and next steps (2026-12-05, night) — DR4 Mira bar modelling

The dated entries of 2026-12-03 to 2026-12-05 above hold the details. Branch: `test2-10pct-selection-and-bar-angle`.
`main` was fast-forwarded to this branch on 2026-12-05 (user decision; 191 commits); every commit is now pushed to both.

**Data and set-up:**
- **Data:** Gaia DR4 Miras, LMC W-0.686 distances (decision, user, 2026-12-03 evening); 41,107 stars at R < 8.
- **Adopted sample for modelling:** log P ≤ 2.6, 34,990 stars, mask `results/dr4_mira_masks/..._logp_le_2p6.npy` (user,
  2026-12-04).
- **Pipeline:** scheme B, sfratio K = 10, 50 Myr, T1 per grid (never √(2N); the √(2N) emulator step was removed from the
  chains on 2026-12-04).
- **Grids in use:** geo20 and 0.3 kpc rings, each with one |z| < 2 layer.
- **Libraries:** 832-point design (box Ω 15–45, φ 20–30, S 0.5–1.8, bar_frac 0.25–1.5) in both families:
  - Sormani+22: `~/mira_dr4_runs/gaia_dr4_mira_lmcw0686_sormani22`;
  - Hunter+24: `.../gaia_dr4_mira_lmcw0686_hunter24`.
- **Four-fold symmetrised library** (`rescore_symmetrized.py`, user, 2026-12-04): lowers T1 by 35–45%.

**Current results** (log P ≤ 2.6, symmetrised library, T1):

| family, grid | Ω_b | bar_frac | S | slow share (Ω < 32) |
|---|---|---|---|---|
| Sormani+22, geo20 | 34.92 (27.96–36.25) | 1.00 | 1.38 | 0.29 |
| Sormani+22, 0.3 kpc | 34.97 (27.75–36.23) | 0.99 | 1.34 | 0.30 |
| Hunter+24, geo20 | 26.58 (24.24–30.65) | 0.64 | 1.19 | 0.88 |
| Hunter+24, 0.3 kpc | 26.56 (23.84–32.11) | 0.67 | 1.16 | 0.83 |

**What we know:**
- **Bimodal in both families** along an Ω_b–bar_frac ridge.
  - Sormani+22 prefers the fast, strong bar.
  - Hunter+24 fits better (χ² lower by 35–55) but puts most of its posterior in a slow, weak-bar mode.
- **The weak-bar modes are unphysical by the stationarity test:** the Miras' orbits in those potentials keep only
  65–74% of the observed bar, against 86–94% for the strong-bar points (smearing matched; 2026-12-05 table).
- **Bar length:** the R_half of A2/A0 is not a bar length; the Sormani+22 bar reaches ~5 kpc in density (2026-12-04,
  midday).

**Open — the density/stationarity term** (user, 2026-12-05: right idea, but do not lean on a fitted selection function):
- A fitted selection fakes the bar: sfratio ~90%, separable ~60% (null test, 2026-12-05 night).
- **Selection-free version, run on DR4 (provisional; entry "late night"):** at τ 0.1 the weak-bar solutions vanish in both
  families. Sormani+22 Ω_b 35.5 (34.3–36.4); Hunter+24 32.2–33.2 (27–35), bar_frac ≈ 1.05–1.13. The families now overlap
  at 33–35. Mock check of τ 0.1 (bar_frac overshoot on the Hunter+24 mock) pending on t = 7 / Au18.
- **Selection-free version, as defined:** each observed star against its own stacked orbit, both observed with the same
  distance errors, no selection model ("plain" ratio). The same stars enter both sides, so the selection only acts
  through where along its orbit a star is seen. Hypothesis, untested: the four-fold fold cancels that to first order for
  a smooth distance selection.
- DR4 posteriors with it are running (`stationarity_reward_dr4.py --ratio plain`).
- On the Hunter+24 mock it worked at τ 0.2 (truth inside, weak share 0.26 → 0.02) and overshot at τ 0.1.
- **Mock validation on t = 7 and Au18 is pending:** their libraries and G < 16 mocks are on the portable drive.

- **Hunter+24, bar + solar frame (8 parameters, 1024 points, 2026-12-06):** V☉/R0 = 30.2 ± 0.7 km/s/kpc; R0 7.92
  (7.69–8.20), at the 7.6 edge; W☉ unconstrained; bar posterior unchanged (still slow/weak). Per-orbit frequencies / apo /
  peri / z_max saved for all 1024 points. With the stationarity term (τ 0.1): Ω_b 32.4 (27.9–34.6), bar_frac 1.04; frame
  unchanged (entry 2026-12-06 morning). Dynamical bar length (p99.5 of x1 R_apo, second apocentre peak removed, user
  decision 2026-12-06): 4.9 (4.4–5.8) kpc with the term, 4.5 (4.0–5.2) without; before the removal 6.1 / 4.7. The removed
  orbits are a ring around the bar; a bimodal case without an empty gap (idx 744) is not cut.
  2026-12-06 afternoon: our "x1" is Zhang et al.'s "bar stars" (their x1 is a second, k-means step); the frequency
  estimator agrees with NAFF, but half the inner ones are irregular over 10 Gyr; Zhang et al. used real R, X (we use
  R + i v_R, x + i v_x: p99.5 5.38 vs 6.38 kpc at the 11 best points) -- user to decide (a)-(d) of that entry.
  DECIDED (user, late afternoon): complex signals, tol ±0.1, regularity (Valluri drift ≤ −1.2) + shape (Petersen
  apocentre k-means) filter, second peak removed: x1 length 4.26 (3.97–4.34) kpc over the 11 posterior-carrying points
  (weights exp(−ΔlnL)); thresholds move it by ≤ 0.05 kpc. Next: validate the filtered length on t = 7 / Au18 (drive).
  ADOPTED (user, evening): this is the dynamical-length pipeline, with L_dyn = p99 of the x1 R_apo (user, evening):
  L_dyn = 4.13 (3.95–4.29) kpc [p99.5 4.26, p98 4.07].
- **Local resonance check with Gaia DR4 (2026-12-06 night; standard solar frame):**
  - **Halo, Hunter+24 at Ω_b 32.15:** the strongest chevron carries its inward excess at r = +0.01 (CR); the OLR is where the
    asymmetry changes sign. The streams bracket the fit (OLR 30.3, CR 33.4).
  - **Sormani+22:** its outer chevron sits on its 1:1, not its OLR.
  - **Inner chevrons:** two (tips ~5.3 and ~7.3 kpc). Not the ILR; identity open (m = 6 / m = 4 harmonics or phase mixing; test
    proposed).
  - **Disc:**
    - the 4:1 OLR line lies on the ⟨v_R⟩ sign change at R 8–10 (both models);
    - Hercules lies inside the CR pocket;
    - the backward-integration model (Hunter+24) reproduces Hercules and the inward low-L_z stream, not Sirius / Horn;
    - Sormani+22 is too chaotic for backward integration.
- **Sormani+22, bar + solar frame free (8 parameters, φ_b 15–30; 2026-12-07 04:44):**
  - plain: bimodal;
  - with the stationarity term (τ 0.1): Ω_b 34.0 (31.2–35.7), bar_frac 0.96 (0.80–1.11), S 1.32;
  - V☉/R0 30.0;
  - 33% of φ_b below 20°; R0 at the 7.6 edge;
  - best χ² 65 worse than Hunter+24;
  - per-orbit frequencies saved for L_dyn.
  - Standard-frame L_dyn = p99 4.41 (4.18–5.26) kpc; 4.27 if detached groups of ≥ 5 orbits are removed.
- **Decision (user), 2026-12-07:** headline grid = 0.3 kpc rings, one |z| < 2 layer (`_r0.3_z2_dz2`), not geo20, for now.
- **Stationarity term, mock validation (2026-12-07, 0.3 kpc one-layer grid):** τ 0.1 puts the truth outside 68% on 2 of 3 mocks;
  Across all 25 G < 16 mocks the ratio AT THE TRUTH is 0.79 (0.74–0.84), ln-scatter 0.065 (2026-12-07).
  As a PRIOR 0.65–1 (2026-12-07): unbiased on t = 7 / Au18, but DR4 Hunter+24 keeps its slow mode (Ω 26.6, 78% below 30);
  Sormani+22 34.8 (27.8–36.2).
  Prior 0.7–1: same picture (Hunter+24 75% below 30). Potential bar / Miras' bar: slow Hunter+24 0.50, slow Sormani+22 0.59, fast
  Hunter+24 0.84, fast Sormani+22 1.18. At the truth of the 25 mocks (CORRECTED): 1.10 (1.01–1.18), range 0.79–1.27. Both slow modes
  lie BELOW every mock (2026-12-07).
- **Potential-bar prior ±30% (2026-12-07 evening; regular grid, fixed frame):** Sormani+22 Ω_b 35.04 (31.85–36.16), bar_frac 0.99;
  Hunter+24 32.94 (30.91–34.69), bar_frac 1.10, slow mode removed. Unbiased on t = 7 / Au18.
  τ 0.2 keeps it inside on all 3. DR4 frame free at τ 0.2: Sormani+22 32.89 (27.72–35.46); Hunter+24 27.83 (22.65–33.64), 60% below
  30. τ choice: user. Cause (decomposition, 2026-12-07): the distance errors in the orbits' initial conditions (t = 7 ratio
  0.97 → 0.78), not the selection; exact selection weights do not help.
- **R0 at the 7.6 edge (2026-12-07):** the likelihood slope is gentle (Δln L ≤ 2.4 to 8.178); the cause is open (distance scale /
  extinction law / potential); tests proposed.
**Other open items:**
- **Orbital frequencies / r_apo / r_peri are missing from the DR4 libraries** (built without `--freq-snap`); dense pass at
  selected points or a full re-run — user decision (entry "GAP", 2026-12-05).
- **Solar frame free (t = 7, 8 parameters):** R0 recovered to ±0.13 kpc; U☉ and V☉ weak; W☉ needs v_z moments. Next:
  a V☉/R0 prior (Sgr A*), v_z moments, a likelihood in the observed frame.
- **Not converged:** Hunter+24 symmetrised geo20 (bar_frac subset shift 0.30).
- **The 1–2 kpc rings** lose 20–40% of the bar in every model (selection structure, or a too-weak inner bar? untested).

### Current status and next steps (2026-11-26; superseded by the entry above for the DR4 modelling — its DR4 data notes still stand)

**Adopted set-up.**
- **Family:** Sormani+22 (`sormani22`, spherical halo; user decision 2026-11-24, briefly reverted to Hunter+24
  and restored on the afternoon of 2026-11-25). Wide bar box DONE (run `osarg_zhang2024_sormani22_widebar`, 1,374 points):
  bar_frac 0.1–2.0, S 0.4–1.7.
- **Temperature:** T1 = σ₁ of each grid (user decision 2026-11-25).
- **Likelihood:** scheme B, rings < 6 kpc, sfratio selection, K = 10 distance draws.
- **Grid:** recommended geo20 with ONE |z| < 2 layer (narrowest that keeps the fit: OSARG 26%, mock 22% at T1); two 1 kpc
  layers are worse (32%). Not yet adopted (user).

**Gaia DR4 (released 2026-12-02).** The LPV catalogue is on the laptop (Data products). First look: the LMC P–G
plane (2026-12-02 entry): 38,285 of 148,083 LPVs within 8° have a period. Astrometry, photometry and RVs for the LPVs
are still to be fetched. 2MASS J/H/Ks: cross-match via DR3 COMPLETE for the whole sky (97.4% matched; `gaiadr4_lpv_2mass_psc.fits`). LMC O-rich Miras: the Gaia–2MASS
(Lebzelter+2018) split keeps 1,343 of 2,966 ΔG ≥ 0.3 stars (98.0% OGLE-O pure); Ks PLR σ 0.212 (all: 0.270); on
the ZS23 W_KJK relation within 0.03 mag at log P < 2.4. ZS23 cuts not yet applied (user). Galactic field, same selection (distance-free ΔW < 0.8, LMC-tested 97.3% pure), FULL SKY:
69,080 O-rich candidates (46,769 of the 55,074 DR3 Miras among them), but in the plane (|b| < 3°) the split labels
33.3% of DR4-O stars C (extinction / BP hypothesis, untested); how to classify in the plane is a user decision.
LMC O-rich W_JKs / W_KJK scatter at fixed period: 0.20–0.22 mag at log P 2.0–2.4 (9–10% per star). DR4 RVs of the 69,080: valid combined
RV 30,093 (43.6%; 17,916 at R < 5 kpc), LPV RV Fourier model 3,590 (5.2%), epoch RVs published for 99.9%. Maser test (hold-out excluded): valid combined RVs are either systemic + 7.7 km/s
(scatter 3–5 km/s) or catastrophically wrong (24% at G_RVS < 11, ~60% fainter); 6D table built for all 30,093. v_R quadrupole: 11.3 ± 1.5 km/s at −43° (OSARG 20.1 at −11°);
node −23° to −28° (bar-like) for log P < 2.45, rotated by long periods and by the distance scale (×0.9 → −25°).
~~RVs pass a dispersion test below G_RVS 14~~ (WITHDRAWN): about 25% of the DR4 Mira RVs behave as random values (bulge
line-of-sight rotation 0.74 ± 0.03 of OSARG, while proper-motion rotation is 1.01 ± 0.05); on the mira_lc maser
benchmark, Gaia's published RVs fail for 61–100% of stars (22–60% of the valid ones); mira_lc's own stack RVs fail for
0–8% at G_RVS < 13. Next: DR4 parallax vs PL distance by period; mira_lc RVs for the field sample. RVs handed to another agent (user).
Zhang+24 LA-LPV selection on DR4: periods 37× sharper (σ_logP 0.0036), but per-star distances of the paper's stars
unchanged (0.24 vs 0.25 mag robust σ against DR4 parallaxes); DR4 parallaxes confirm the paper's scale to ≤ 3%; the
recipe gives 601k DR4 stars (paper 45.8k), mostly low-amplitude stars off the relation (amp < 0.02: +0.79 mag). A DR4
version needs the classifier (YSO), an amplitude floor and spurious-period removal. Of the 601k, 524,472 (87%) are not in the
paper's file. DR4 LA-LPV RVs agree with DR3 to 0.97 km/s. Bar v_R quadrupole: DR3 20.1 ± 1.5 at −11°; DR4 amplitude ≥ 0.05
(171,625 stars) 25.2 ± 0.7 at −10°, near and far sides consistent; amplitude < 0.02 gives a far-side distance artefact. Distance errors vs DR4 parallaxes: the paper's stars have a core of 8–10% but a 68% half-width of 14–16%,
with 26–29% more than 20% off. DR4 amplitude ≥ 0.05: 24% half-width; < 0.02: +34% bias. In the N-body, 10% Gaussian
errors already rotate the node −26° → −13°, and the paper's measured error gives −8°; the far-side excess needs the
biased (< 0.02) errors. Proposed: re-run the OSARG mock with the measured mixture error (pipeline uses Gaussian 9.6%). DR4 LA-LPVs at DR3 quality: Tier 1 = recipe + 5–95% G range
≥ 0.15 mag; held-out f20 0.292 vs DR3's 0.295; 68% half-width 14–16% at 3.5–10 kpc, as DR3. 92,068 with a valid RV
(2.7× DR3). v_R m = 2: 25.2 ± 1.0 km/s at −12°, near = far. ~~DR4-parallax PL recalibration (slope −2.1) is not adopted~~
(REVISED). **Adopted DR4 LA-LPV distances:** DR4 slope with the LMC zero point.
- Tier 1: M = −7.252 − 1.92 (log P − 1.75). Tier 2: M = −7.251 − 1.76 (log P − 2.7).
- Parallax-free evidence: the bulge distance distribution narrows from 22.3% to 20.1% (Tier 1) and from 23.6% to 21.4%
  (Tier 2). Held-out Tier 1 f20 0.265 (Zhang+24 relation: 0.292).
- **Pipeline error model** (5–11 kpc, injection-checked): Tier 1 core 13.6% (σ_DM 0.295 mag) plus outlier fraction
  0.056–0.111 (×0.94, width 1.34 mag); 68% half-width 14.2–15.3%. Tier 2 core 14.5–15.6%, 68% half-width 15.7–16.2%.
  Single-Gaussian fallback σ_DM 0.33 / 0.35 mag. The pipeline now uses 0.208 / 0.271 mag.
- **Full 6D:** Tier 1 92,068 (R < 6, |z| < 2: 58,159); Tier 1 + 2 196,114 (118,164); DR3 33,704 (19,365).
- **Next (proposed, not run):** a mock re-score with the mixture at both brackets; and a colour term for the J−Ks / ν_eff
  bulge trend.
LMC Miras: O-rich period–colour J−Ks = 1.161 + 0.632 (log P − 2.3), scatter 0.084 mag.
**Mira 6D with the mira_lc re-measured RVs (2026-12-03):** 45,997 Miras with full 6D (|z| < 1: 37,524). The v_R
butterfly is back: m = 2 is 22.5 ± 1.1 km/s at −20°, against 11.9 at −43° with Gaia's RVs for the same stars. But the
far side is 2.2× the near side (2.6× at log P ≥ 2.45). *Hypothesis, untested:* long-period ZS23 distances are biased
high. Next: test by period.
**Mira RV release v1 (2026-12-03):** 48,859 Miras with full 6D (|z| < 1: 39,050). v_R m = 2 is 22.3 ± 1.0 km/s at −20°;
the far side is still 2.2× the near side.
The distances are exactly ZS23's. DR4 parallaxes and the bulge peak put ZS23 long-period distances too far (factor 0.96 at
log P 2.3–2.6, 0.93 at 2.6–2.7, 0.85 above). Rescaling per period cuts far/near from 2.21 to 1.5, balances the short periods
(0.93) and leaves long periods at 1.7–1.9. Map (c) now shows v_φ − ⟨v_φ⟩_{m=0} (user).
Our relation is exactly Sanders (2023)'s LMC O-rich W_KJK relation. His MW relation is better at log P 2.3–2.5 but 5–10%
too close below 2.3. Both are too far above 2.6 (7–17%). Proposed: a W_KJK relation fitted to DR4 parallaxes for this sample,
giving per-star distances and σ_DM(P) for the pipeline (about 30–60 min).
With the MW relation the v_R butterfly far/near ratio is 1.78 (LMC: 2.21), short periods 0.97, long periods still 2.38.
**Decision (user, 2026-12-03):** no parallax calibration; calibrate in the LMC. Our DR4 LMC calibration agrees with the
relation in use (Sanders 2023 LMC) to ≤ 0.03 mag below log P 2.6, and to ≤ 0.025 mag everywhere with ΔG ≥ 0.43. Long
periods are weakly constrained (144 stars). MW distances change by ≤ 1.2% below 2.6; the near/far asymmetry is unchanged
(2.18). Open: the LA-LPV relation (slope fitted to parallaxes) needs revisiting under this decision.
**Decision (user, 2026-12-03): Mira distances use the Sanders (2023) Milky Way relation** (script default `--relation mw`;
adopted table `data/gaia_dr4_mira_6d_mira_lc_vlos_v1_sanders2023_mw_relation.csv`). The remaining asymmetry (far/near 1.78) is
not a height effect: the far side is 1.7–2.4× the near side in every |z| bin, and |z|-matching gives 1.72–1.83.
By period: near/far is symmetric below log P 2.4 (0.72 ± 0.37, 0.92 ± 0.32) and asymmetric above (1.61, 2.43, 2.35). Only the far side
grows with period (15 → 50 km/s); the near side stays at 16–21 km/s.
Without log P > 2.6: 40,948 Miras with 6D (|z| < 3: 40,515; R < 6 & |z| < 3: 28,499). far/near is 1.61; 2.45–2.6 is still 2.28.
**FINAL Mira catalogue (release v2):** `data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv`. 52,665 reliable stars;
Galactic 6D sample 49,371 (|z| < 3: 48,792; log P ≤ 2.6: 41,563). Cartesian and cylindrical columns; distance errors from σ(P).
v_R m = 2 is 22.6 ± 1.1 km/s at −19°, far/near 1.79 (log P ≤ 2.6: 1.59). A global RV shift of ±3 km/s changes far/near by only
about ±0.15 (long periods ±0.25), so it cannot remove the asymmetry.
**Decision (user):** distance errors use the Sanders (2023) LMC PL scatter, not the MW relation's (median d_err/d 12.3%; 10% at log P < 2.3,
19% at ≥ 2.7).
Near/far (2026-12-03): the asymmetry is also in v_φ m = 2 (long periods 1.47×) and in the dispersions. It depends strongly on R0
(Sgr A*-consistent: 2.93 at 7.8 → 1.80 at 8.122 → 1.55 at 8.275 kpc). In the N-body, unbiased Mira errors give only 1.05–1.18, and the
long periods' 2.40 needs about an 8% distance overestimate.
Bailer-Jones EDR3 geometric distances (predicted-poe selection): the LMC relation agrees within about 5% for log P < 2.6, with a mild
+0.09 ± 0.03 trend at 2.5–4 kpc. The MW relation is 7–17% too close at short periods. log P > 2.6 cannot be tested (13 stars).
Near/far symmetry needs LMC-relation distances × 0.95–0.96 (log P < 2.45) and × 0.90–0.91 (≥ 2.45) at R0 8.122. At short periods
that is in about 8% tension with Bailer-Jones and the bulge peak; at long periods all agree.
Test 1 (extinction): the interstellar ratio 0.473 is right (short periods symmetric). Long-period Miras carry a circumstellar
J−Ks excess (0.39 mag at log P 2.6–2.7, 0.61 above), and their bulge peak rises with it (8.02 → 8.88 kpc). A separate A_K/E ≈ 0.8 for
that excess flattens the trend and cuts long-period far/near from 2.40 to about 1.7.
**PL relation in W = Ks − 0.686 (J − Ks), calibrated in the LMC** (a −7.783, b −4.126, c −6.874): it removes the long-period bias.
far/near 1.16 (short 0.99, long 1.29), no colour-excess trend, flat against Bailer-Jones; a global scale about 3–4% short remains.
Adoption pending (user).
LMC scatter is the same for 0.686 and 0.473 (0.22–0.24 mag at log P 2.0–2.4). Maps with 0.686: near 24.7 at −18° / far 28.8 at −19°;
every period bin below log P 2.6 is symmetric (0.89–1.20); ≥ 2.6 is still 1.67 ± 0.26.
**Decision (user, 2026-12-03 evening): Mira distances use our LMC W(0.686) relation**, with its LMC scatter as errors (median
d_err/d 12.3%). ADOPTED catalogue: `data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv`. 52,665 stars; Galactic
6D sample 49,373 (|z| < 3: 48,747); log P ≤ 2.6: 41,554 (|z| < 3: 40,952; R < 6 & |z| < 3: 28,845); `logp_gt_2p6` flag for dropping
the rest. The map script defaults to `--relation lmc686`.
~~m > 0 part of the dispersions: far side higher in σ_φ (+11.3 / +14.8 km/s against −1.9 / −2.9)~~ (WITHDRAWN: biased m = 0 level).
m > 0 part with an equal-weight m = 0 level: σ_R m = 2 is 15–25 km/s at R < 3.5, with the maximum along the bar (−13 to −24°). σ_φ m = 2 turns from
across the bar (R < 2) to along it (R 2.5–3.5); its m = 1 (hotter far side, 10–15 km/s) is of the size expected from distance errors.
**Zhang+24 deconvolution (eq. 3)** removes that far-side σ_φ excess: far − near +21.0 / +15.3 (robust sd) → −2.7 / +4.6 km/s (σ*) at R 1–3 / 3–5.
⟨|v_R/v_tot|⟩ m = 2 at R 1–4 kpc: A2/A0 0.170, maximum at −20.7 ± 1.5° (bar axis −27°).
Maps now at |z| < 3 (48,747 Miras); σ* on its own orange scale. Our RV against Gaia's, same 20,680 stars: v_R m = 2 19.6 ± 1.6 at −21° against
12.2 ± 1.6 at −36° (13.5% of Gaia RVs off by > 50 km/s).
**DR4 Mira-candidate catalogue (ΔG ≥ 0.3, 2026-12-03):** 112,625 stars (field 108,944). It contains 95.9% of our 6D Miras
and 97.1% of the DR3 Mira catalogue. 55,709 field candidates are not in the DR3 catalogue (69% at |b| < 3°; 31,637 DR4 O).

**Where OSARG stands (T1).** Old box: `results/bar_strength_prior_effect.csv`. Wide box: 2026-11-25 (night) entry.

| grid, box | T1 | Ω_b [km/s/kpc] | S | bar_frac |
|---|---|---|---|---|
| current (0.3 kpc, 3 layers), old box | 32.1 | 32.09 (26.91–39.30), 38.6% | 1.03 (0.79–1.24) | 1.05 (0.71–1.35) |
| 0.3 kpc, \|z\| < 2, old box | 15.4 | 32.14 (28.15–37.81), 30.1% | 1.05 (0.86–1.26) | 1.10 (0.78–1.36) |
| current, WIDE box | 32.1 | 32.63 (26.04–39.85), 42.3% | 1.02 (0.78–1.30) | 1.13 (0.54–1.61) |
| geo20 \|z\| < 2, WIDE box | 11.6 | 32.03 (28.46–37.81), 29.2% | 1.02 (0.86–1.21) | 1.22 (0.84–1.65); 25% above 1.5 |

- **bar_frac is bounded from below and open above:** only 2% of the geo20 chain lies below 0.5. Above that it runs
  along the Ω_b ridge, (26, 0.6) → (40, 2.0).
- **No bug** (extreme test, 2026-11-26). At fixed (Ω_b, φ_b, S):
  - no bar is rejected by 18 T1 (default) and 43 T1 (geo20);
  - OSARG's bar_frac is pinned to ~1.0–1.8;
  - the steady-state mock's χ² minimum is exactly at its true bar_frac = 1.
  - The library ⟨v_R⟩ quadrupole saturates at bar_frac ≈ 1.5 and then falls; OSARG's data quadrupole (21.05 km/s)
    exceeds every library at its best (Ω_b, φ_b, S).
- **Distance error is not the cause** (2026-11-25/26). The t = 4 mock at OSARG's N, in its corrected family, still
  rejects a 30% slower bar 3–20× more strongly than OSARG does:
  - 12.5% error: 17.4; 20%: 13.6; 20% modelled as 10%: 9.0; OSARG: 3.0.
  - Mis-modelling the error shows as χ²/N 2.22 → 3.29; OSARG fits at 1.76.

The steady-state mock (truth 32.5, 25°, 1, 1) is just as loose:
- current grid: Ω_b 40.1% wide, −3.3%; S 0.87 (0.62–1.14); bar_frac 0.81 (0.59–1.16);
- 0.3 kpc |z| < 2: Ω_b 30.2%, +1.3%; S 0.97 (0.70–1.20); bar_frac 0.83 (0.61–1.12).

**What we know: why the OSARG Ω_b constraint is weak** (status at the end of 2026-11-25; the evidence is in the dated
entries).
- **Not the data.**
  - Sample size and coverage: the t = 7 mock thinned to OSARG's N and footprint gives 8.8%.
  - Distance errors: re-scored at 12.5%, unchanged.
  - Non-equilibrium: a steady-state mock of OSARG's stars in Hunter+24, with the truth known, is as loose (46% at
    √(2N); 40% at T1).
- **Not the method's settings:** integration time (4 Gyr, the same signal), ⟨v_φ⟩ m = 0, library noise alone, R < 8.
- **Not the bar defect** of the cluster-built mock families. The OSARG families are correct, and the t = 7 mock with the
  defect fixed still gives 8.3%.
- **Not the ILR position or the linear frequency gap.** N-body t = 2 (ILR 1.95 kpc) and Au28 / Au18 (2.15–2.16) sit
  where Sormani+22 (2.01) does, yet give 10% / 10.5% / 14.3% against 38%. "The ILR lies outside the fitted disc" is
  WITHDRAWN.
- **IS the axisymmetric potential, specifically the mass inside ~2 kpc.**
  - The N-body rotation curves, rescaled to the Milky Way's mean v_c over 2–6 kpc and put under the identical
    Sormani+22 bar, make OSARG's predictions respond 2.6–2.9× more to a slower bar and ~1.5× more to a faster one.
  - t = 2's curve responds as strongly as t = 7's.
  - An extended central mass that reproduces the N-body midplane curve (v_c peaked at ~1 kpc and falling) recovers
    44–77% of that.
  - The Milky Way models have little mass there (v_c 150–190 km/s at 1 kpc, rising); every N-body snapshot peaks at
    255–274.
- **The Ω_b width is spread further by the bar.** In the Milky Way family Ω_b trades against bar_frac and S. The
  second peak is real: the ⟨v_R⟩ quadrupole and 3–5 kpc prefer a fast, strong bar (Ω_b ~37.6, bar_frac 1.43); ⟨v_φ⟩
  and R 1–2 kpc prefer Ω_b ~30 with the published bar. A ±10% bar prior halves the mock's width and gives OSARG
  30 → 24% (T1).
- **Open:**
  - the physical mechanism: why the inner mass matters, if not through the ILR;
  - the remaining 23–56% of the response (vertical structure? hypothesis);
  - whether the real Galaxy's inner mass differs from Sormani+22's (fitted to the bulge kinematics; nothing here says
    so);
  - the 13 Auriga rotation curves (potentials now on the portable drive, 2026-11-26).

**Radial-grid test (done, 2026-11-25 entry).**
- Finer rings at the ILR (`ilr01`, `geo32`) do not narrow Ω_b.
- `geo20` is the narrowest of the grids that keep the fit: OSARG 30.53 (28.10–36.07), 26.1%; mock 22.0%, +2.7%.
- The width uncertainty is unmeasured, so geo20 vs 0.3 kpc |z| < 2 (30%) may not be a real difference.

**Next steps, in order.**
- **Offered, awaiting the user:** full posteriors of the t = 4 mock at 12.5% and 20% (~1.5–2 h each at OSARG N),
  to turn the response test into widths.
0. **RUNNING ON THE LINUX WORKSTATION instead (user, 2026-11-26), with G < 16 mocks (36k):** entry
   "2026-11-26 (Linux workstation) — Test 2 suite re-run locally". Driver `scripts/run_test2_g16_local.sh`, runs
   `test2_<t|auN>_sf_12p5pct_g16_axifix`, outputs on the drive. Families rebuilt and verified there (step 2 done).
   DONE 2026-11-30 22:15: all 25 (entry "G < 16 re-run COMPLETE"). Corner plots, summary and both recovery figures made.
   OPEN: the Auriga trial potentials lack Arepo's softening (entries 2026-11-30); re-running the 13 Auriga with
   softened families is proposed (~2.5 days), awaiting the user. Auriga star files arrived 2026-11-27; the intermediates' cluster components
   were not copied (laptop-built ones used, verified). Note: step 4's `--cadence-step 2` is wrong for runs
   saved at 50 Myr (it gives 100 Myr). The text below is the original cluster plan, kept for reference.
   **CLUSTER TASK — RE-RUN THE 25-GALAXY TEST 2 SUITE AT 12.5% WITH CORRECT TRIAL FAMILIES** (decision (user)
   2026-11-26: only this suite; all 25 galaxies). Why, and which old runs: entry "Every test affected by the defective
   trial families" (2026-11-26).
   - **Where:** calx207 (`ssh hz420@calx207.ast.cam.ac.uk`), shared tree
     `/data/hz420/mira_dynamics_dr4/Mira_dynamical_modelling_dr4`, python `PY=/data/hz420-2/astro312/bin/python`.
   - **Step 1. Code:** `git pull` branch `test2-10pct-selection-and-bar-angle`. Needed:
     - `potential_family.check_family` and `mmax=0` in `build_files`;
     - the `check_family` guards in `run_auriga_posteriors.sh` / `run_test2_posteriors.sh`;
     - the 25 `<galaxy>_axifix` cases in `scan_omega_at_fixed_bar.py`;
     - the Ω binning fix in `compare_grid_strategies.py`.
   - **Step 2. Rebuild ONLY the axisymmetrised files, then verify** (seconds per galaxy; no orbits).
     - First copy each `mock/*_potential/` to `mock/*_potential_defective_2026-11/`.
     - Then: `cd scripts; for g in au5 au9 au10 au12 au14 au17 au18 au20 au22 au24 au26 au27 au28 nbody nbody_t2
       nbody_t2.375 nbody_t2.625 nbody_t3 nbody_t3.375 nbody_t3.625 nbody_t4 nbody_t4.5 nbody_t5 nbody_t5.5
       nbody_t6.25; do $PY potential_family.py --galaxy $g && $PY -c "import potential_family as pf;
       print('$g', pf.check_family('$g'))"; done`. Each line must print ≲ 1e-12.
     - `potential_family.py` re-expands the axi files from the EXISTING component files and leaves halo / bulge /
       disc / dm / bh / stars / gas untouched.
     - Do NOT run `build_nbody_potential.py` or `build_auriga_potential.py`: the cluster and laptop t = 7 halos
       already differ, and changing the halo too would mix two effects. Step 2 must pass first, or the guard in
       `run_test2_posteriors.sh` would rebuild the components itself.
     - If `check_family` raises even with `mmax=0`, stop and report.
   - **Step 3. Searches, new tag `12p5pct_axifix`** (old runs untouched). Configuration as the 2026-11-05 pipeline:
     257-point focused design, Ω axis × Ω_true/26.02, σ_DM 0.271, 50 Myr cadence.
     - N-body (wrapper defaults are the 10% set, so set both): `SIGMA=0.271 TAG=12p5pct_axifix ONLY="test2_t7_sf_12p5pct_axifix test2_t2_sf_12p5pct_axifix test2_t2.375_sf_12p5pct_axifix test2_t2.625_sf_12p5pct_axifix test2_t3_sf_12p5pct_axifix test2_t3.375_sf_12p5pct_axifix test2_t3.625_sf_12p5pct_axifix test2_t4_sf_12p5pct_axifix test2_t4.5_sf_12p5pct_axifix test2_t5_sf_12p5pct_axifix test2_t5.5_sf_12p5pct_axifix test2_t6.25_sf_12p5pct_axifix"
       sh run_test2_posteriors_cluster.sh`;
     - Auriga: `TAG=12p5pct_axifix HALOS="9 10 17 18 24 26 27" sh run_auriga_posteriors_cluster.sh --check`, then
       without `--check`; then the same with `HALOS="5 12 14 20 22 28"`.
     - Disk: ~44 GB per 7 galaxies on /data/hz420. Archive to the portable drive with `archive_auriga_runs.sh` on the
       workstation.
   - **Step 4. Re-score** each run's saved orbits (no integration), then merge:
     - default grid: `$PY rescore_empirical_selection.py --run <run> --estimator ratio --n-draw 10 --cadence-step 2`;
     - geo20: add `--ring-scheme geo20 --z-max 2 --layer-width 2`;
     - then the same commands with `--merge`.
   - **Step 5. T1 per run and grid:** `$PY chi2_jitter_per_grid.py --case <galaxy>_axifix --n 40` (41 integrations at
     the best point; trajectories in `$MIRA_DR4_RUNS/jitter_traj_<case>`).
   - **Step 6. Posteriors at T1:** `$PY compare_grid_strategies.py --run <run> --case <galaxy>_axifix --truth <Ω_true>
     27 1 1`, with Ω_true = `omega_truth` in `results/<run>/run_meta.json`.
   - **PILOT FIRST.** Steps 5–6 have only ever run on OSARG and the steady-state mock, never on a mock-suite run
     (code reviewed 2026-11-26; prior box and truth come from each run's metadata). Do steps 3–6 for `nbody` (t = 7)
     alone, check the outputs against the laptop's corrected t = 7 run `test2_t7_sf_12p5pct_clusteraxifix`, then the
     other 24.
   - **Step 7. Compare with the old runs, per galaxy:** Ω_b median, bias and 16–84% width (at T1, and at √(2N) for a
     like-for-like comparison with the old numbers); φ_b bias; S and bar_frac; the φ_b–bar_frac correlation.
     - Then redo list B of the 2026-11-26 entry where it concerns this suite: recovery figures, φ_b calibration, A2/A0
       recovery, the mock widths in the Milky Way comparisons.
     - Expectation, from the only corrected run so far (t = 7, √(2N)): Ω_b 6.9 → 8.3%, φ_b–bar_frac correlation
       +0.70 → +0.09.
   - **Separate, also wanted (user 2026-11-25; code not written): the Auriga rotation-curve swap** with OSARG's stars.
     Use the galaxy's axisymmetric part (dm + bh + stars + gas re-expanded with mmax = 0), rescaled by k² to
     Sormani+22's mean v_c over 2–6 kpc, plus the Sormani+22 bar. Needs an Auriga branch in `snapshot_hybrid()`.
1. **Choose the grid** (user): geo20 or 0.3 kpc |z| < 2, both one |z| < 2 layer. Optionally measure the width scatter
   first, e.g. refit the emulator and sampler with different seeds or a subsample of the design.
2. **Measure the bar's strength and length from the data — a project goal in its own right (user, 2026-11-25).**
   Priors are acceptable as a fallback, not as the answer.
   - **a. Find where the bar-strength information is (cheap, no new integrations).** Whiten per-term gradients
     ∂prediction/∂S and ∂/∂bar_frac at the OSARG best fit in Sormani+22, using the 4 Gyr libraries, as in
     `fisher_gradients_by_family.py`. Cover every field (incl. ⟨v_z⟩, σ_z²), every Fourier m (incl. m = 0 of the
     dispersions) and every ring (incl. R < 2 and 6–8 kpc, where the bar end and corotation sit). Rank by information
     on S and bar_frac, and by how little they share with Ω_b.
   - **b. Score the promising terms** as new schemes on the saved trajectories (re-scoring only), each at its own T1.
     Check recovery of S = bar_frac = 1 on the steady-state mock before applying them to OSARG.
   - **c. Use the tracers' density.** The empirical sfratio selection absorbs the bar's m = 2 density signature. A
     selection model that does not know the bar (footprint, magnitude limit, extinction) would let the library's
     predicted density constrain the bar. This is a larger change: test it on the mocks first.
   - **d. Fallback:** literature priors on the bar's length and mass. The Sormani+22 / Portail+17 bar is a fit to star
     counts; with ±10% on both, OSARG gives Ω_b 30.6 (28.3–35.6) on the 0.3 kpc |z| < 2 grid.
3. **Bring PIPELINE.md up to date** (it describes 2026-10-29: √(2N) tempering, no selection weighting); then
   **redo at T1 what was made at σ₂:**
   - the OSARG A2/A0(R) profile with the φ_b prior (`plot_bar_strength_profile_osarg.py` still reads σ₂);
   - the OSARG corner plots and the degeneracy tables.
   - The 25-mock suite has no per-mock T1 yet; each needs its own jitter run.
4. **Open user decisions:**
   - adopt the 0.3 kpc |z| < 2 grid or geo20;
   - 4 Gyr libraries for fit quality (χ²/N improves by 0.15–0.21, but there is no Ω_b gain);
   - fast-forward `main`;
   - the two `* copy.mp4` files;
   - the uncommitted `figures/setup_checks/*_bar_fourier.png` and `figures/test2_bar_strength_profile_recovery.png`.

### Original plan (2026-10-27)

Agreed approach (2026-10-27): start from the simplest data and add realism one step at a time.

**Likelihood.** Fit 3D mean and dispersion maps of v_R, v_φ, v_z (later also cross terms).
- Cells are (R, φ mod π, |z|) or 0.5 kpc boxes, with bootstrap errors on the data.
- A per-star local Gaussian with cell-constant μ, C is algebraically the same thing. The map form
  makes the error model explicit (bootstrap errors capture non-Gaussianity) and lets us choose
  which moments and cells enter.

1. **Test 1b (perfect N-body mock):** the global search launched 2026-10-27 14:06 saves the library
   box sums and polar cell moments for every point.
   - Fit the 3D moment maps (means; means + dispersions; with and without R < 1 kpc), plus the
     local Gaussian and the KDE for comparison.
   - Fit a GP emulator and draw the corner plot for each, and check recovery of
     (Ω_b, φ_b, S, bar_frac).
   - Expected bias: bar_frac about +3%, from the spherical halo.
2. **Test 2a (selection function):** a Mira-like N-body mock with a Gaia-like footprint, extinction
   and magnitude limit.
   - Library orbits weighted by 1/τ_i with τ_i = ⟨S(x(t))⟩ along the orbit.
   - Model cell moments computed with library samples weighted by S(x_j).
   - Unfolded cells for the data (S is not symmetric); the library can stay folded.
3. **Test 2b (distance and RV errors):** PL distance errors of about 10–15% plus v_los jitter.
   - Compare (i) no correction, (ii) forward-modelling the errors into the library and comparing
     moments of (μ_l, μ_b, v_los) in (l, b, distance-modulus) cells, as in Portail+17 and
     Clarke & Gerhard 2022, and (iii) seeding several orbits per star from its distance posterior
     (to avoid counting the errors twice when the library starts from noisy initial conditions).
4. **Later:**
   - age-dependent selection (hotter vs colder Mira populations) with Auriga;
   - model mismatch (an N-body bar outside the AGAMA family);
   - DR4 sample size and footprint.
