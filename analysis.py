"""
Project Advanced Math - Are there Earth-like planets out there, and why have we found so few?

Data: Open Exoplanet Catalogue (open_exoplanet_catalogue.csv)
Run:   python analysis.py

Analyses
  1. Kepler's third law: linear regression of log(period) on log(semi-major axis).
     Theory says the slope must be 1.5 -> a check that the data and our method are sound.
  2. Habitable-zone search: estimate how much starlight each planet receives and
     select planets that are Earth-sized AND receive an Earth-like amount of light.
  3. Detection bias: chi-square test on the share of small planets found before vs since
     the Kepler telescope (2010), and where Earth-sized planets sit (too hot / habitable / too cold).

Outputs: fig*.pdf, PNG copies for the website, earthlike_candidates.csv and printed results.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from scipy import stats

# All files live in the repository root (same folder as this script)
ROOT = Path(__file__).resolve().parent
DATA = ROOT / "open_exoplanet_catalogue.csv"
FIG = ROOT   # PDF figures
WEB = ROOT   # PNG copies used by the website (index.html)

# Unit conversions (the catalogue uses Jupiter units for planets, Sun units for stars)
EARTH_RADII_PER_JUPITER = 11.209
SUN_TEMP_K = 5772  # surface temperature of the Sun

# Earth-like criteria (explained in README / website)
RADIUS_MIN, RADIUS_MAX = 0.5, 1.6   # Earth radii: rocky planets, not gas planets
FLUX_MIN, FLUX_MAX = 0.36, 1.11     # starlight relative to Earth: conservative habitable zone

# ---------------------------------------------------------------- load + clean
df = pd.read_csv(DATA)
df = df[df["list"] == "Confirmed planets"].copy()
print(f"Confirmed planets in catalogue: {len(df)}")

df["radius_earth"] = df["radius"] * EARTH_RADII_PER_JUPITER
df["period_years"] = df["period"] / 365.25

# If the orbit size is missing, compute it with Kepler's third law: a^3 = M * P^2
# (a in AU, P in years, M = star mass in Sun masses)
a_from_kepler = (df["hoststar_mass"] * df["period_years"] ** 2) ** (1 / 3)
df["a_au"] = df["semimajoraxis"].fillna(a_from_kepler)

# Starlight received, relative to what Earth gets from the Sun:
#   flux = (R_star)^2 * (T_star / T_sun)^4 / a^2
df["flux_earth"] = (
    df["hoststar_radius"] ** 2
    * (df["hoststar_temperature"] / SUN_TEMP_K) ** 4
    / df["a_au"] ** 2
)

# ------------------------------------------------- Analysis 1: Kepler's 3rd law
k = df.dropna(subset=["semimajoraxis", "period", "hoststar_mass"])
k = k[(k["semimajoraxis"] > 0) & (k["period"] > 0)]
x = np.log10(k["semimajoraxis"])
y = np.log10(k["period_years"] / np.sqrt(1 / k["hoststar_mass"]))  # remove star-mass effect
kep = stats.linregress(x, y)
print("\n[1] Kepler's third law  (log P = slope * log a + c)")
print(f"    n = {len(k)} planets, slope = {kep.slope:.3f} +/- {kep.stderr:.3f}"
      f"  (theory: 1.5), R^2 = {kep.rvalue**2:.4f}")

# ----------------------------------------------- Analysis 2: habitable planets
hz = df.dropna(subset=["radius_earth", "flux_earth"])
earthlike = hz[hz["radius_earth"].between(RADIUS_MIN, RADIUS_MAX)
               & hz["flux_earth"].between(FLUX_MIN, FLUX_MAX)]
earthlike = earthlike.sort_values("flux_earth", key=lambda s: (s - 1).abs())
print("\n[2] Habitable-zone search")
print(f"    planets with known size and starlight: {len(hz)}")
print(f"    Earth-sized ({RADIUS_MIN}-{RADIUS_MAX} R_earth): "
      f"{hz['radius_earth'].between(RADIUS_MIN, RADIUS_MAX).sum()}")
print(f"    Earth-like (size AND starlight in habitable zone): {len(earthlike)} "
      f"= {100 * len(earthlike) / len(hz):.2f}% of measured planets")
cols = ["name", "radius_earth", "flux_earth", "system_distance", "discoveryyear"]
print(earthlike[cols].round(2).to_string(index=False))
earthlike[cols].round(2).to_csv(ROOT / "earthlike_candidates.csv", index=False)

# ------------------------------------------- Analysis 3: detection bias
# (a) Did the Kepler space telescope (launched 2009) change what we find?
#     Chi-square test: share of small planets (< 2 Earth radii) before vs since 2010.
d = df.dropna(subset=["radius_earth", "discoveryyear"])
d = d[(d["radius_earth"] > 0) & (d["discoveryyear"] >= 1995)].copy()
d["small"] = d["radius_earth"] < 2
d["era"] = np.where(d["discoveryyear"] < 2010, "before 2010", "since 2010")
table = pd.crosstab(d["era"], d["small"])
chi2, p_era, _, _ = stats.chi2_contingency(table)
share_era = d.groupby("era")["small"].mean()
print("\n[3a] Small planets (<2 R_earth) before vs since 2010 (chi-square test)")
print(table.rename(columns={False: "big", True: "small"}).to_string())
print(f"    share small: before 2010 {100*share_era['before 2010']:.1f}%, "
      f"since 2010 {100*share_era['since 2010']:.1f}%   chi2 = {chi2:.1f}, p = {p_era:.1e}")

# (b) Among Earth-sized planets, where are they? Too hot, habitable, or too cold?
es = hz[hz["radius_earth"].between(RADIUS_MIN, RADIUS_MAX)]
too_hot = (es["flux_earth"] > FLUX_MAX).mean()
in_hz = es["flux_earth"].between(FLUX_MIN, FLUX_MAX).mean()
too_cold = (es["flux_earth"] < FLUX_MIN).mean()
print("\n[3b] Where are the Earth-sized planets we found?")
print(f"    too hot {100*too_hot:.1f}%, habitable zone {100*in_hz:.1f}%, too cold {100*too_cold:.1f}%")
print(f"    median orbital period of Earth-sized planets: {es['period'].median():.1f} days (Earth: 365)")

per_year = d.groupby("discoveryyear").agg(n=("small", "size"), share_small=("small", "mean"))

# ---------------------------------------------------------------------- figures
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(WEB / f"{name}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


# Figure 1: size vs starlight with the habitable box
fig, ax = plt.subplots(figsize=(8, 5.5))
ax.scatter(hz["flux_earth"], hz["radius_earth"], s=6, alpha=0.35, color="#7a8899",
           label="Known exoplanets")
ax.add_patch(plt.Rectangle((FLUX_MIN, RADIUS_MIN), FLUX_MAX - FLUX_MIN, RADIUS_MAX - RADIUS_MIN,
                           facecolor="#2e9e5b", alpha=0.18, edgecolor="#2e9e5b"))
ax.scatter(earthlike["flux_earth"], earthlike["radius_earth"], s=30, color="#2e9e5b",
           edgecolor="black", linewidth=0.5, zorder=3, label=f"Earth-like ({len(earthlike)})")
ax.scatter([1], [1], marker="*", s=220, color="#1f5fbf", edgecolor="black", zorder=4, label="Earth")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(2e4, 1e-3)  # a few very cold imaged planets lie far off to the right
ax.set_xlabel("Starlight received (Earth = 1)  ← hotter   colder →")
ax.set_ylabel("Planet radius (Earth = 1)")
ax.set_title("Only a handful of known planets are Earth-sized and in the habitable zone")
ax.legend(loc="upper left", frameon=False)
save(fig, "fig1_habitable_zone")

# Figure 2: (left) share of small planets per year, (right) where Earth-sized planets sit
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.8), gridspec_kw={"width_ratios": [1.6, 1]})
py = per_year[per_year["n"] >= 5]
ax1.bar(py.index, 100 * py["share_small"], color="#7a8899")
ax1.axvline(2009, color="#c2410c", ls="--", lw=1.5)
ax1.text(2009.3, 70, "Kepler telescope\nlaunched (2009)", color="#c2410c", fontsize=9)
ax1.set_ylim(0, 100)
ax1.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
ax1.set_xlabel("Discovery year")
ax1.set_ylabel("% of new planets smaller than 2 Earth radii")
ax1.set_title(f"Small planets: {100*share_era['before 2010']:.0f}% before 2010 → "
              f"{100*share_era['since 2010']:.0f}% since (p < 0.001)", fontsize=11)
vals = [100 * too_hot, 100 * in_hz, 100 * too_cold]
bars = ax2.bar(["Too hot", "Habitable\nzone", "Too cold"], vals,
               color=["#c2410c", "#2e9e5b", "#1f5fbf"])
for b, v in zip(bars, vals):
    ax2.text(b.get_x() + b.get_width() / 2, v + 1.5, f"{v:.1f}%", ha="center")
ax2.set_ylim(0, 105)
ax2.set_ylabel(f"% of the {len(es)} Earth-sized planets")
ax2.set_title("Earth-sized planets we found are\nalmost all too close to their star", fontsize=11)
fig.tight_layout()
save(fig, "fig2_detection_bias")

# Figure 3: Kepler's third law
fig, ax = plt.subplots(figsize=(8, 5.5))
ax.scatter(x, y, s=5, alpha=0.3, color="#7a8899", label="Planets")
xx = np.linspace(x.min(), x.max(), 50)
ax.plot(xx, kep.intercept + kep.slope * xx, color="#c2410c", lw=2,
        label=f"Fit: slope = {kep.slope:.3f} (theory 1.5), R² = {kep.rvalue**2:.3f}")
ax.set_xlabel("log10 orbit size (AU)")
ax.set_ylabel("log10 orbital period (years, star-mass corrected)")
ax.set_title("Kepler's third law holds for exoplanets")
ax.legend(frameon=False)
save(fig, "fig3_kepler_law")

print("\nFigures written as PDF (for the report) and PNG (for the website).")
