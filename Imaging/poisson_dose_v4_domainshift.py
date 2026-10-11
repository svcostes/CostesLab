"""
Physics-Informed Dose Prediction Model v4
==========================================
600 MeV/n Fe Ions | X-ray-trained predictor on high-LET data

=======================================================================
COMPLETE MATHEMATICAL FORMALISM
=======================================================================

1. DOSE DEPOSITION
------------------
Each Fe-ion traversal deposits dose via two mechanisms:

  Track core   : localised δ-ray column → discrete 53BP1 foci clusters
                 Contributes d_true/2 per traversal, but only in traversed cells.

  Penumbra     : diffuse δ-ray shower → uniform across ALL cells
                 Contributes d_true/2 as a constant floor to every cell.

Cell traversal count k ~ Poisson(λ),  λ = Φ × A_cell
  where Φ = fluence [tracks/100 µm²], A_cell = cross-section [×100 µm²]


2. FOCI SURVIVAL
----------------
At imaging t = 4h with repair half-life t½ = 2h:

  p_repair = 2^{-t/t½} = 0.25    [FIXED from kinetics]

Each surviving focus is independently detected with efficiency ε.
Combined thinning: η = p_repair × ε applies equally to all foci types.


3. THE PREDICTOR (key new understanding)
-----------------------------------------
The neural-net predictor was trained on X-RAY data at two doses:
  - "Low"  anchor: ~0.1 Gy  →  output ≈ 0.1 Gy
  - "High" anchor: ~1.0 Gy  →  output ≈ 1.0 Gy

For X-rays, foci are sparse and isolated (low-LET: ~2–5 keV/µm).
For Fe ions, foci are dense and CLUSTERED (high-LET: ~150 keV/µm).

DOMAIN SHIFT: The predictor sees Fe-ion clustered foci as different
from X-ray sparse foci. Its output is a SIGMOID-like interpolation
between the two training anchors, compressed by the domain shift:

  dose_pred(n_foci) = f(n_foci ; α, β)
    ≈ sigmoid-shaped mapping  [0, 1] → [0, 1]
    with saturation at 1 Gy and minimum near 0 Gy.

The predictor output for k traversals is modeled as:

  dose_pred | k  ~  N(μ(k), σ²)

where μ(k) is the predictor's EXPECTED response to k Fe-ion tracks:

  μ(0) = μ_bg         [no tracks → background foci only → ~0.0–0.1 Gy]
  μ(k) = μ_bg + (1 − exp(−k × γ)) × (μ_sat − μ_bg)    for k ≥ 1

  γ    : "response rate" — how fast the predictor saturates with tracks
  μ_sat: asymptotic output at many tracks (≤ 1.0 Gy, fitted)
  μ_bg : mean output for k=0 cells (= floor_obs + mean_bg_dose, from data)

This exponential saturation function:
  - μ(1) = μ_bg + (1 − e^{−γ})(μ_sat − μ_bg)  [first-track response]
  - μ(k) → μ_sat as k → ∞                       [saturates, domain-shifted]
  - Reduces to binary (0 vs μ_sat) when γ >> 1  [fast saturation limit]
  - Gives continuous spread for moderate γ       [matches broad high component]


4. PENUMBRA FLOOR
-----------------
All cells receive the penumbra component, which creates foci that are:
  (a) Subject to same repair+detection thinning η_pen
  (b) Sparse and indistinguishable from spontaneous breaks
  (c) Therefore NOT clustering into a separate predictable dose step

The penumbra effect on dose_pred is:
  floor_obs = D_TRUE/2 × η_pen   (shifts the entire k=0 Gaussian upward)

From the data, floor_obs is very small (~0.005–0.010 Gy), indicating
η_pen ≈ 0.01–0.05 — penumbra DSBs are almost entirely lost.
This is physically expected: diffuse low-density DSBs repair faster
(no clustering effect) and are below the foci detection threshold.


5. FULL MIXTURE PDF
--------------------
For an irradiated group with dose_true d:

  p(x) = Σ_{k=0}^{∞} P(k | λ) × N(x ; μ(k), σ(k)²)

where:
  λ = Φ × A_cell                              [traversal Poisson mean]
  μ(0) = floor_obs + μ_bg_dose               [k=0 component center]
  μ(k) = μ(0) + (1 − e^{−kγ})(μ_sat − μ(0)) [k≥1 predictor response]
  σ(k) = σ_lo   for k = 0                    [narrow, only bg noise]
  σ(k) = σ_hi   for k ≥ 1                    [broader, Fe foci variability]

Note: for large γ (fast saturation), this collapses to the bimodal
model. For small γ, it generates a continuous multi-peak distribution.
The data favors intermediate γ.


6. FREE PARAMETERS
------------------
From 0 Gy group (independent, 3 params):
  λ_bg_obs : observed spontaneous foci rate (η-thinned)
  c        : Gy / detected focus (predictor calibration at training anchors)
  σ_bg     : noise width for sham cells

Jointly from both irradiated groups (5 shared params):
  A_cell   : nuclear cross-section [×100 µm²]           ← main target
  γ        : predictor saturation rate per track         ← domain shift
  μ_sat    : predictor asymptotic response (≤ 1.0 Gy)   ← domain shift
  η_pen    : penumbra thinning (≤ p_repair = 0.25)       ← repair/detection
  σ_lo     : noise, k=0 component                        ← shared
  σ_hi     : noise, k≥1 component                        ← shared

FIXED:
  p_repair = 0.25   (4h imaging, 2h half-life)
  Penumbra fraction = 0.5 × d_true

=======================================================================
"""

# STEP 0: Import libraries
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from scipy.stats import poisson, norm, chi2
from scipy.optimize import minimize
from scipy.special import xlogy
import warnings
warnings.filterwarnings("ignore")

# already run

#PREDICTIONS_FILE = "iron_predictions_one_channel"

# to be run

# curated benchmark x-ray 4hrs
#PREDICTIONS_FILE = "convpatch_vit_with4Gy_nomixup_preds_std"

# curated benchmark iron 4hrs
PREDICTIONS_FILE = "fe_4hrcurated_predictions"

# osd-366 argon at 4hrs
#PREDICTIONS_FILE = "ar_350_mev-n_4hr_predictions"

# osd-366 iron at 4hrs
#PREDICTIONS_FILE = "fe_600_mev-n_4hr_predictions"

# osd-366 x-ray at 24hrs
#PREDICTIONS_FILE = "x-ray_24hr_predictions(in)"

# ─── Physical constants ───────────────────────────────────────────────────────
P_REPAIR = 0.25
PHI      = {0.30: 1.10, 0.82: 3.00}    # fluence [tracks/100 µm²]
D_FLOOR  = {0.30: 0.15, 0.82: 0.41}    # penumbra dose = d_true/2
SAT      = 4.0

# ─── Load data ────────────────────────────────────────────────────────────────
# df   = pd.read_csv("/mnt/user-data/uploads/iron_predictions_one_channel.csv")
df   = pd.read_csv(f"./Predictions/{PREDICTIONS_FILE}.csv")
vals = {d: df.loc[df["dose_true"] == d, "dose_pred"].values
        for d in [0.0, 0.30, 0.82]}

# ─────────────────────────────────────────────────────────────────────────────
# STEP 1: Background fit (0 Gy)
# ─────────────────────────────────────────────────────────────────────────────
print("=" * 70)
print("STEP 1 — Background fit (0 Gy group)")
print("=" * 70)

v0 = vals[0.0]

def neg_ll_bg(params):
    lam_bg, c, sigma = params
    if lam_bg <= 0 or c <= 0 or sigma <= 0: return 1e9
    pdf = np.zeros(len(v0))
    for k in range(10):
        wk = poisson.pmf(k, lam_bg)
        if wk < 1e-10: continue
        pdf += wk * norm.pdf(v0, k * c, sigma)
    return -np.sum(np.log(np.clip(pdf, 1e-12, None)))

best = 1e10; best_x0 = None
for lb in [0.1, 0.2, 0.35, 0.5]:
    for c in [0.15, 0.22, 0.30]:
        for s in [0.03, 0.05, 0.08]:
            v = neg_ll_bg([lb, c, s])
            if v < best: best = v; best_x0 = [lb, c, s]

res_bg = minimize(neg_ll_bg, best_x0,
                  bounds=[(0.01, 2.0), (0.05, 0.80), (0.005, 0.20)],
                  method="L-BFGS-B", options={"maxiter": 2000})
lam_bg_obs, c_calib, sigma_bg = res_bg.x
mean_bg_dose = lam_bg_obs * c_calib

print(f"  λ_bg_obs  = {lam_bg_obs:.4f}  spontaneous foci/cell (after η-thinning)")
print(f"  c         = {c_calib:.4f}  Gy / detected focus")
print(f"  σ_bg      = {sigma_bg:.4f}  Gy")
print(f"  μ_bg_dose = {mean_bg_dose:.4f}  Gy  (mean bg contribution)")
print(f"  NLL       = {res_bg.fun:.2f}")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 2: Joint irradiated fit
# ─────────────────────────────────────────────────────────────────────────────
print("\n" + "=" * 70)
print("STEP 2 — Joint fit (0.30 and 0.82 Gy groups)")
print("=" * 70)

def mu_k(k, mu0, gamma, mu_sat):
    """Predictor expected output for k traversals."""
    if k == 0:
        return mu0
    return mu0 + (1.0 - np.exp(-k * gamma)) * (mu_sat - mu0)

def irrad_pdf(v, lam_track, gamma, mu_sat, floor_obs, sigma_lo, sigma_hi):
    """
    Full mixture PDF with k-dependent predictor response.
    """
    mu0   = floor_obs + mean_bg_dose
    pdf   = np.zeros(len(v))
    k_max = min(int(lam_track + 5 * np.sqrt(max(lam_track, 1))), 25)

    for k in range(k_max + 1):
        wk = poisson.pmf(k, lam_track)
        if wk < 1e-10: continue
        mu_kk = mu_k(k, mu0, gamma, mu_sat)
        sigma  = sigma_lo if k == 0 else sigma_hi
        pdf   += wk * norm.pdf(v, mu_kk, sigma)

    return np.clip(pdf, 1e-12, None)

def neg_ll_irrad(params):
    A_cell, gamma, mu_sat, eta_pen, sigma_lo, sigma_hi = params
    if A_cell <= 0 or gamma <= 0 or mu_sat <= 0 or mu_sat > SAT: return 1e9
    if eta_pen <= 0 or eta_pen > P_REPAIR: return 1e9
    if sigma_lo <= 0 or sigma_hi <= 0: return 1e9
    tot = 0.0
    for d, v in [(0.30, vals[0.30]), (0.82, vals[0.82])]:
        lt    = PHI[d] * A_cell
        floor = D_FLOOR[d] * eta_pen
        pdf   = irrad_pdf(v, lt, gamma, mu_sat, floor, sigma_lo, sigma_hi)
        tot  += -np.sum(np.log(pdf))
    return tot

# Grid search
best_nll = 1e10; best_x0 = None
for A in [0.3, 0.5, 0.8, 1.2]:
    for g in [0.5, 1.0, 2.0, 4.0, 8.0]:
        for ms in [0.7, 0.85, 0.95, 1.0, 1.5, 2.0, 3.0, 4.0]:
            for ep in [0.005, 0.01, 0.05]:
                v = neg_ll_irrad([A, g, ms, ep, 0.06, 0.22])
                if v < best_nll:
                    best_nll = v
                    best_x0  = [A, g, ms, ep, 0.06, 0.22]

print(f"\n  Grid search best NLL: {best_nll:.1f}")

res = minimize(neg_ll_irrad, best_x0,
               bounds=[(0.05, 8.0), (0.1, 20.0), (0.3, SAT),
                       (0.001, P_REPAIR), (0.005, 0.25), (0.01, 0.45)],
               method="L-BFGS-B", options={"maxiter": 5000, "ftol": 1e-12})
A_cell, gamma, mu_sat, eta_pen, sigma_lo, sigma_hi = res.x
A_um2    = A_cell * 100
eps_pen  = eta_pen / P_REPAIR

print(f"\n  Best-fit parameters:")
print(f"  A_cell   = {A_cell:.4f} × 100 µm²  =  {A_um2:.1f} µm²")
print(f"  γ        = {gamma:.4f}  (predictor saturation rate per track)")
print(f"  μ_sat    = {mu_sat:.4f}  Gy  (asymptotic predictor response, domain-shifted)")
print(f"  η_pen    = {eta_pen:.5f}  (penumbra thinning)")
print(f"  ε_pen    = {eps_pen:.4f}  (implied penumbra detection efficiency)")
print(f"  σ_lo     = {sigma_lo:.4f}  Gy  (k=0 noise)")
print(f"  σ_hi     = {sigma_hi:.4f}  Gy  (k≥1 noise)")
print(f"  NLL      = {res.fun:.2f}")

print(f"\n  Predictor response curve μ(k):")
print(f"  {'k':>4}  {'P(k|0.30Gy)':>14}  {'μ(k) Gy':>10}  {'P(k|0.82Gy)':>14}")
mu0_30 = D_FLOOR[0.30]*eta_pen + mean_bg_dose
mu0_82 = D_FLOOR[0.82]*eta_pen + mean_bg_dose
for k in range(8):
    muk  = mu_k(k, mu0_30, gamma, mu_sat)
    p30  = poisson.pmf(k, PHI[0.30]*A_cell)
    p82  = poisson.pmf(k, PHI[0.82]*A_cell)
    print(f"  {k:>4}  {p30:>14.4f}  {muk:>10.4f}  {p82:>14.4f}")

print(f"\n  Per-group fit summary:")
for d in [0.30, 0.82]:
    lt    = PHI[d] * A_cell
    floor = D_FLOOR[d] * eta_pen
    mu0   = floor + mean_bg_dose
    k_max = min(int(lt + 5*np.sqrt(max(lt,1))), 25)
    # Expected mean
    exp_mean = sum(poisson.pmf(k, lt) * mu_k(k, mu0, gamma, mu_sat)
                   for k in range(k_max+1))
    # Fraction near low region (< 0.2 Gy)
    # For k=0: integrate N(mu0, sigma_lo) over (-inf, 0.2)
    # For k>=1: integrate N(mu_k, sigma_hi) over (-inf, 0.2)
    frac_lo = sum(poisson.pmf(k, lt) *
                  norm.cdf(0.2, mu_k(k, mu0, gamma, mu_sat),
                           sigma_lo if k==0 else sigma_hi)
                  for k in range(k_max+1))
    print(f"\n  dose_true = {d:.2f} Gy:")
    print(f"    λ_track    = {lt:.4f}  traversals/cell")
    print(f"    floor_obs  = {floor:.5f}  Gy  (penumbra)")
    print(f"    μ(0) k=0   = {mu0:.4f}  Gy")
    print(f"    μ(1) k=1   = {mu_k(1, mu0, gamma, mu_sat):.4f}  Gy")
    print(f"    μ(3) k=3   = {mu_k(3, mu0, gamma, mu_sat):.4f}  Gy")
    print(f"    Model mean = {exp_mean:.4f}  Gy  |  observed = {vals[d].mean():.4f} Gy")
    print(f"    Model frac <0.2 = {frac_lo:.4f}  |  observed = {(vals[d]<0.2).mean():.4f}")


# ─── Goodness of fit ─────────────────────────────────────────────────────────
# STEP 3: Goodness of fit
def chi2_gof(v, lam_track, floor_obs):
    bins = np.linspace(-0.05, 4.56, 100)
    bw   = np.diff(bins)[0]
    bc   = 0.5*(bins[:-1]+bins[1:])
    obs, _ = np.histogram(v, bins=bins)
    n      = len(v)
    mu0    = floor_obs + mean_bg_dose
    k_max  = min(int(lam_track + 5*np.sqrt(max(lam_track,1))), 25)

    theory = np.zeros(len(bc))
    for k in range(k_max+1):
        wk = poisson.pmf(k, lam_track)
        if wk < 1e-10: continue
        muk   = mu_k(k, mu0, gamma, mu_sat)
        sigma = sigma_lo if k==0 else sigma_hi
        theory += wk * norm.pdf(bc, muk, sigma)

    exp = theory * bw * n
    obs2, exp2 = list(obs), list(exp)
    while len(exp2) > 3 and exp2[-1] < 5:
        exp2[-2] += exp2.pop(); obs2[-2] += obs2.pop()
    while len(exp2) > 3 and exp2[0] < 5:
        exp2[1]  += exp2.pop(0); obs2[1]  += obs2.pop(0)
    obs2, exp2 = np.array(obs2), np.array(exp2)
    stat = np.sum((obs2 - exp2)**2 / np.clip(exp2, 1, None))
    df_  = len(obs2) - 1
    p    = 1 - chi2.cdf(stat, df_)
    mask = (obs2>0)&(exp2>0)
    op = obs2/obs2.sum(); ep = exp2/exp2.sum()
    kl = np.sum(xlogy(op[mask], op[mask]/ep[mask]))
    return stat, df_, p, kl

print("\n" + "=" * 70)
print("GOODNESS OF FIT")
print("=" * 70)
print(f"{'Group':>10}  {'χ²':>9}  {'df':>4}  {'p-value':>9}  {'KL div':>8}")
print("-" * 70)
for d in [0.30, 0.82]:
    s, df_, p, kl = chi2_gof(vals[d], PHI[d]*A_cell, D_FLOOR[d]*eta_pen)
    print(f"{d:>10.2f}  {s:>9.1f}  {df_:>4}  {p:>9.4f}  {kl:>8.5f}")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 4: FIGURE
# ─────────────────────────────────────────────────────────────────────────────
COLORS = {0.0: "#7f8c8d", 0.30: "#2980b9", 0.82: "#c0392b"}
x_grid = np.linspace(-0.06, 4.56, 1500)
bins   = np.linspace(-0.05, 4.56, 100)
bw     = np.diff(bins)[0]
bc     = 0.5*(bins[:-1]+bins[1:])

fig = plt.figure(figsize=(18, 15))
gs  = gridspec.GridSpec(3, 3, figure=fig, hspace=0.50, wspace=0.36)

ax_bg    = fig.add_subplot(gs[0, 0])
ax_30    = fig.add_subplot(gs[0, 1])
ax_82    = fig.add_subplot(gs[0, 2])
ax_resp  = fig.add_subplot(gs[1, 0])
ax_comp  = fig.add_subplot(gs[1, 1:])
ax_qq    = fig.add_subplot(gs[2, :2])
ax_pois  = fig.add_subplot(gs[2, 2])

# ── 0 Gy background ──────────────────────────────────────────────────────────
# STEP 4a: 0 Gy background panel
obs0, _ = np.histogram(v0, bins=bins)
n0      = len(v0)
th0     = np.zeros(len(x_grid))
for k in range(8):
    wk = poisson.pmf(k, lam_bg_obs)
    if wk < 1e-10: continue
    th0 += wk * norm.pdf(x_grid, k * c_calib, sigma_bg)

ax_bg.bar(bc, obs0/n0/bw, width=bw, alpha=0.45, color=COLORS[0.0], label="Observed")
ax_bg.plot(x_grid, th0, "k-", lw=2, label="Poisson-bg fit")
for k in range(5):
    if poisson.pmf(k, lam_bg_obs) > 0.03:
        ax_bg.axvline(k*c_calib, color="#555", lw=1.2, ls="--", alpha=0.6)
        ax_bg.text(k*c_calib, ax_bg.get_ylim()[1]*0.6 if ax_bg.get_ylim()[1]>0 else 0.5,
                   f"k={k}", ha="center", fontsize=8, color="#333")
ax_bg.set_title(f"0 Gy  (sham)\nλ_bg={lam_bg_obs:.3f}, c={c_calib:.3f} Gy/foc, σ={sigma_bg:.3f}",
                fontsize=9)
ax_bg.set_xlabel("dose_pred (Gy)"); ax_bg.set_ylabel("Density")
ax_bg.legend(fontsize=8); ax_bg.set_xlim(-0.06, 4.56)

# ── Irradiated group panels ───────────────────────────────────────────────────
# STEP 4b: Irradiated group panels
for ax, d in [(ax_30, 0.30), (ax_82, 0.82)]:
    color = COLORS[d]
    lt    = PHI[d] * A_cell
    floor = D_FLOOR[d] * eta_pen
    mu0   = floor + mean_bg_dose
    k_max = min(int(lt + 5*np.sqrt(max(lt,1))), 25)

    obs_h, _ = np.histogram(vals[d], bins=bins)
    n_c       = len(vals[d])
    theory    = np.zeros(len(x_grid))
    cmap      = plt.cm.plasma

    for k in range(k_max + 1):
        wk    = poisson.pmf(k, lt)
        if wk < 1e-10: continue
        muk   = mu_k(k, mu0, gamma, mu_sat)
        sigma = sigma_lo if k==0 else sigma_hi
        comp  = wk * norm.pdf(x_grid, muk, sigma)
        theory += comp
        if wk > 0.02:
            ax.fill_between(x_grid, comp, alpha=0.30,
                            color=cmap(min(k/6, 1.0)),
                            label=f"k={k} (P={wk:.3f}, μ={muk:.3f})")

    ax.step(bc, obs_h/n_c/bw, color="black", lw=1.8, where="mid",
            label="Observed", alpha=0.9)
    ax.plot(x_grid, theory, "k--", lw=1.5, label="Model total", alpha=0.8)
    ax.axvline(mu0,    color="orange", lw=1.8, ls="-",
               label=f"k=0: μ={mu0:.3f} Gy")
    ax.axvline(mu_sat, color="green",  lw=1.5, ls=":",
               label=f"μ_sat={mu_sat:.3f} Gy")
    ax.axvline(4.0, color="gray", lw=1.5, ls="--", alpha=0.7,
               label="X-ray training anchor: 4 Gy")

    exp_mean = sum(poisson.pmf(k,lt)*mu_k(k,mu0,gamma,mu_sat) for k in range(k_max+1))
    ax.set_title(
        f"dose_true={d:.2f} Gy  (λ_track={lt:.2f})\n"
        f"γ={gamma:.2f}, μ_sat={mu_sat:.3f} Gy, η_pen={eta_pen:.4f}\n"
        f"Model mean={exp_mean:.3f} Gy  |  obs mean={vals[d].mean():.3f} Gy",
        fontsize=8.5)
    ax.set_xlabel("dose_pred (Gy)"); ax.set_ylabel("Density")
    ax.legend(fontsize=6.5, ncol=2); ax.set_xlim(-0.06, 4.56)

# STEP 4c: Predictor response curve μ(k)
k_range = np.linspace(0, 8, 300)
for d, ls in [(0.30, "-"), (0.82, "--")]:
    floor = D_FLOOR[d] * eta_pen
    mu0   = floor + mean_bg_dose
    muk_arr = [mu_k(k, mu0, gamma, mu_sat) if k >= 1
               else mu0 for k in k_range]
    ax_resp.plot(k_range, muk_arr, color=COLORS[d], lw=2.5, ls=ls,
                 label=f"d_true={d:.2f} Gy")

ax_resp.axhline(mu_sat, color="green", lw=1.5, ls=":", label=f"μ_sat={mu_sat:.3f}")
ax_resp.axhline(SAT,    color="red",   lw=1.2, ls=":", alpha=0.6, label=f"{SAT} Gy ceiling")
# Mark training anchors
ax_resp.axhline(0.1, color="gray", lw=1.0, ls="--", alpha=0.5, label="X-ray training: 0.1, 1, 4 Gy")
ax_resp.axhline(1.0, color="gray", lw=1.0, ls="--", alpha=0.5)
ax_resp.axhline(4.0, color="gray", lw=1.0, ls="--", alpha=0.5)
for d in [0.30, 0.82]:
    lt  = PHI[d] * A_cell
    fl  = D_FLOOR[d] * eta_pen
    mu0 = fl + mean_bg_dose
    for k in range(6):
        muk_pt = mu_k(k, mu0, gamma, mu_sat) if k>=1 else mu0
        wk     = poisson.pmf(k, lt)
        if wk > 0.02:
            ax_resp.scatter([k], [muk_pt], s=wk*600, color=COLORS[d],
                            zorder=5, alpha=0.8, edgecolors="black", lw=0.8)

ax_resp.set_xlabel("k  (track traversals)")
ax_resp.set_ylabel("μ(k)  =  E[dose_pred | k]  (Gy)")
ax_resp.set_title(f"Predictor response curve\nμ(k) = μ(0)+(1−e^{{−kγ}})(μ_sat−μ(0)),  γ={gamma:.2f}",
                  fontsize=9)
ax_resp.legend(fontsize=7.5); ax_resp.set_xlim(-0.2, 7); ax_resp.set_ylim(-0.02, 4.2)
ax_resp.text(4, 0.15, "Domain shift:\nFe-ion foci\nunderestimated\nby X-ray predictor",
             fontsize=8, color="#8e44ad",
             bbox=dict(boxstyle="round,pad=0.3", fc="lavender", alpha=0.8))

# STEP 4d: Component breakdown for both groups overlaid
for d in [0.30, 0.82]:
    lt    = PHI[d] * A_cell
    floor = D_FLOOR[d] * eta_pen
    mu0   = floor + mean_bg_dose
    k_max = min(int(lt + 5*np.sqrt(max(lt,1))), 25)
    theory = np.zeros(len(x_grid))
    for k in range(k_max+1):
        wk    = poisson.pmf(k, lt)
        if wk < 1e-10: continue
        muk   = mu_k(k, mu0, gamma, mu_sat)
        sigma = sigma_lo if k==0 else sigma_hi
        theory += wk * norm.pdf(x_grid, muk, sigma)

    obs_h, _ = np.histogram(vals[d], bins=bins)
    n_c       = len(vals[d])
    ax_comp.step(bc, obs_h/n_c/bw, color=COLORS[d], lw=1.5,
                 where="mid", alpha=0.75, label=f"Observed {d:.2f} Gy")
    ax_comp.plot(x_grid, theory, color=COLORS[d], lw=2.5, ls="--",
                 label=f"Model {d:.2f} Gy")

obs0h, _ = np.histogram(v0, bins=bins)
ax_comp.step(bc, obs0h/len(v0)/bw, color=COLORS[0.0], lw=1.2,
             where="mid", alpha=0.6, label="Observed 0 Gy")
ax_comp.axvline(0.1, color="gray", lw=1.5, ls="--", alpha=0.7,
                label="X-ray training anchors")
ax_comp.axvline(1.0, color="gray", lw=1.5, ls="--", alpha=0.7)
ax_comp.axvline(4.0, color="gray", lw=1.5, ls="--", alpha=0.7)
ax_comp.set_title("All groups overlaid — model vs observed\n"
                  "Dashed gray = X-ray training anchors (0.1, 1 and 4 Gy)", fontsize=9.5)
ax_comp.set_xlabel("dose_pred (Gy)"); ax_comp.set_ylabel("Density")
ax_comp.legend(fontsize=7.5, ncol=3); ax_comp.set_xlim(-0.06, 4.56)

# STEP 4e: Q–Q plot
# ── Q–Q plot ─────────────────────────────────────────────────────────────────
for d in [0.30, 0.82]:
    lt    = PHI[d] * A_cell
    floor = D_FLOOR[d] * eta_pen
    mu0   = floor + mean_bg_dose
    k_max = min(int(lt + 5*np.sqrt(max(lt,1))), 25)
    theory_pdf = np.zeros(len(x_grid))
    for k in range(k_max+1):
        wk    = poisson.pmf(k, lt)
        if wk < 1e-10: continue
        muk   = mu_k(k, mu0, gamma, mu_sat)
        sigma = sigma_lo if k==0 else sigma_hi
        theory_pdf += wk * norm.pdf(x_grid, muk, sigma)

    cdf_t   = np.cumsum(theory_pdf) / np.sum(theory_pdf)
    obs_s   = np.sort(vals[d])
    probs   = np.linspace(0, 1, len(obs_s))
    theo_q  = np.interp(probs, cdf_t, x_grid)
    ax_qq.scatter(theo_q, obs_s, s=0.6, alpha=0.20, color=COLORS[d],
                  label=f"{d:.2f} Gy")

ax_qq.plot([0,1],[0,1],"k--",lw=1.5,label="y=x (perfect fit)")
ax_qq.set_xlabel("Theoretical quantiles"); ax_qq.set_ylabel("Observed dose_pred")
ax_qq.set_title("Q–Q: dose_pred vs full model", fontsize=10)
ax_qq.legend(fontsize=9); ax_qq.set_xlim(-0.05,4.56); ax_qq.set_ylim(-0.05,4.56)
ax_qq.set_aspect("equal")

# STEP 4f: Poisson weights: theory vs empirical
# ── Poisson weights: theory vs empirical ─────────────────────────────────────
k_vals = np.arange(0, 7)
bar_w  = 0.3
for i, d in enumerate([0.30, 0.82]):
    lt    = PHI[d] * A_cell
    floor = D_FLOOR[d] * eta_pen
    mu0   = floor + mean_bg_dose
    color = COLORS[d]

    theo_wts = [poisson.pmf(k, lt) for k in k_vals]
    # Assign each cell to nearest μ(k)
    mu_peaks = [mu_k(k, mu0, gamma, mu_sat) for k in k_vals]
    v        = vals[d]
    dists    = np.abs(v[:, None] - np.array(mu_peaks)[None, :])
    assigns  = np.argmin(dists, axis=1)
    emp_wts  = [np.mean(assigns == k) for k in range(len(k_vals))]

    offset = (i - 0.5) * bar_w
    ax_pois.bar(k_vals + offset, theo_wts, width=bar_w*0.9,
                alpha=0.7, color=color, label=f"Theory {d:.2f} Gy")
    ax_pois.bar(k_vals + offset, emp_wts, width=bar_w*0.9,
                alpha=0.0, edgecolor=color, linewidth=2.5,
                label=f"Empirical {d:.2f} Gy")

ax_pois.set_xlabel("k (traversals)"); ax_pois.set_ylabel("Fraction of cells")
ax_pois.set_title("Poisson weights\nFilled=theory, Outline=empirical", fontsize=9)
ax_pois.legend(fontsize=7.5); ax_pois.set_xticks(k_vals)

# STEP 4g: Save figure
# ── Super-title ───────────────────────────────────────────────────────────────
fig.suptitle(
    f"Physics + Domain-Shift Model  |  600 MeV/n Fe Ions  |  "
    f"X-ray predictor on high-LET data\n"
    f"A_cell={A_um2:.0f} µm²  |  "
    f"γ={gamma:.2f} (sat. rate)  |  "
    f"μ_sat={mu_sat:.3f} Gy  |  "
    f"η_pen={eta_pen:.4f} (ε_pen={eps_pen:.3f})  |  "
    f"σ=[{sigma_lo:.3f}, {sigma_hi:.3f}]",
    fontsize=10.5, fontweight="bold", y=1.01
)

plt.savefig(f"./Results/poisson_dose_v4_domainshift_{PREDICTIONS_FILE}2.png",
            dpi=160, bbox_inches="tight")
plt.close()
print("\nFigure saved.")

# %%
