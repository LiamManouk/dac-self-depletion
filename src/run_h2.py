"""H2 driver: critical plant size where natural near-ground CO2 excess is
exactly offset by self-depletion. Test definition and deviations from the
plan: docs/self_depletion_hypothesis.md.

Run as: python3 src/run_h2.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_co2 import fetch_co2  # noqa: E402
from run_self_depletion import (  # noqa: E402
    FIGURES_DIR, H1_R, H1_WIDTH, RECIRCULATIONS, RESULTS_DIR, SITES, WIDTHS_M,
    fetch_weather_resilient, local_hour, retry_on_rate_limit,
)
from self_depletion import C_REF_PPM, run_hourly  # noqa: E402

START_DATE, END_DATE = "2025-01-01", "2025-12-31"

# Upwind open-ocean point at each site's latitude; see the H2 deviations section.
REFERENCE_POINTS = {
    "Stratos TX": (31.9, -130.0),
    "Project Cypress LA": (30.2, -130.0),
    "Mammoth Iceland": (64.0, -32.0),
    "Phlair Alberta": (52.0, -145.0),
    "German site (Berlin-Marzahn)": (52.5, -25.0),
}

SIZES = np.logspace(3, 7, 161)  # 1 kt .. 10 Mt
H1_SIZE = 500_000


def excess_marine(site_co2, ref_co2):
    return site_co2 - ref_co2


def excess_local_baseline(site_co2):
    baseline = site_co2.rolling("30D", center=True, min_periods=24 * 7).quantile(0.05)
    return site_co2 - baseline


def net_capture_ratio(weather, excess, size, width, r):
    hourly = run_hourly(weather, size, width, r, c_bg_ppm=C_REF_PPM, excess_ppm=excess)
    return hourly["F_actual"].sum() / hourly["F0"].sum()


def critical_size(weather, excess, width, r):
    """S* where net capture ratio R(S) = 1, by log-linear interpolation on SIZES."""
    if excess.mean() <= 0:
        return np.nan, "no positive mean excess"
    ratios = np.array([net_capture_ratio(weather, excess, s, width, r) for s in SIZES])
    if ratios[0] < 1:
        return np.nan, "below range (<1 kt)"
    if ratios[-1] >= 1:
        return np.nan, "above range (>10 Mt)"
    i = int(np.argmax(ratios < 1))
    log_s = np.interp(1.0, [ratios[i], ratios[i - 1]], np.log10([SIZES[i], SIZES[i - 1]]))
    return float(10 ** log_s), "found"


def ratio_curve(weather, excess, width, r):
    return np.array([net_capture_ratio(weather, excess, s, width, r) for s in SIZES])


def load_inputs():
    print("Fetching 2025 weather...")
    weather = fetch_weather_resilient(SITES, START_DATE, END_DATE)
    print("Fetching 2025 CO2 (sites + ocean references)...")
    excess = {}
    for site, (lat, lon) in SITES.items():
        site_co2 = retry_on_rate_limit(f"CO2 {site}", fetch_co2, site, lat, lon, START_DATE, END_DATE)
        rlat, rlon = REFERENCE_POINTS[site]
        ref_co2 = retry_on_rate_limit(f"CO2 ref {site}", fetch_co2, f"ref_{site}", rlat, rlon, START_DATE, END_DATE)
        both = pd.concat({"site": site_co2, "ref": ref_co2}, axis=1).dropna()
        print(f"  {site}: {len(both)} hours with CO2 at both site and reference")
        excess[site] = {
            "marine": excess_marine(both["site"], both["ref"]),
            "local_p5": excess_local_baseline(both["site"]).dropna(),
        }
    return weather, excess


def aligned(weather, excess):
    idx = weather.index.intersection(excess.index)
    return weather.loc[idx], excess.loc[idx]


def main():
    weather_by_site, excess_by_site = load_inputs()

    crit_rows, summary_rows, curves = [], [], {}
    for site in SITES:
        _, lon = SITES[site]
        for baseline, e_full in excess_by_site[site].items():
            w, e = aligned(weather_by_site[site], e_full)
            combos = [(W, r) for W in WIDTHS_M for r in RECIRCULATIONS] if baseline == "marine" else [(H1_WIDTH, H1_R)]
            for W, r in combos:
                s_star, status = critical_size(w, e, W, r)
                crit_rows.append({
                    "site": site, "baseline": baseline, "width_m": W, "r": r,
                    "mean_excess_ppm": e.mean(), "S_star_t_per_year": s_star, "status": status,
                })
            curves[(site, baseline)] = ratio_curve(w, e, H1_WIDTH, H1_R)

        w, e = aligned(weather_by_site[site], excess_by_site[site]["marine"])
        hourly = run_hourly(w, H1_SIZE, H1_WIDTH, H1_R, c_bg_ppm=C_REF_PPM, excess_ppm=e)
        depletion_ppm = (C_REF_PPM + e) - hourly["C_in"]
        lhour = local_hour(w.index, lon)
        is_day = (lhour >= 6) & (lhour < 18)
        summary_rows.append({
            "site": site,
            "hours": len(e),
            "mean_excess_ppm": e.mean(),
            "excess_day_ppm": e[is_day].mean(),
            "excess_night_ppm": e[~is_day].mean(),
            "excess_p95_ppm": e.quantile(0.95),
            "corr_excess_vs_depletion": e.corr(depletion_ppm),
            "net_capture_ratio_0p5Mt": hourly["F_actual"].sum() / hourly["F0"].sum(),
        })

    crit = pd.DataFrame(crit_rows)
    summary = pd.DataFrame(summary_rows)
    crit.to_csv(RESULTS_DIR / "h2_critical_size.csv", index=False)
    summary.to_csv(RESULTS_DIR / "h2_site_summary.csv", index=False)
    make_figure(curves, crit, FIGURES_DIR / "h2_net_capture_vs_size.png")

    pd.set_option("display.width", 200)
    print("\n--- Site summary (marine baseline, 0.5 Mt / 1 km / r=0.5) ---")
    print(summary.round(3).to_string(index=False))
    h1 = crit[(crit.width_m == H1_WIDTH) & (crit.r == H1_R)]
    print("\n--- Critical size S* at W=1 km, r=0.5 ---")
    print(h1[["site", "baseline", "mean_excess_ppm", "S_star_t_per_year", "status"]].round(1).to_string(index=False))
    marine = crit[crit.baseline == "marine"]
    print("\n--- S* range across all W x r (marine baseline), t/yr ---")
    print(marine.groupby("site")["S_star_t_per_year"].agg(["min", "median", "max"]).round(0).to_string())


def make_figure(curves, crit, out_path):
    import matplotlib.pyplot as plt

    sites = list(SITES.keys())
    fig, axes = plt.subplots(1, len(sites), figsize=(4 * len(sites), 3.6), sharey=True)
    for ax, site in zip(axes, sites):
        ax.plot(SIZES, curves[(site, "marine")] * 100, color="#084594", linewidth=2,
                label="vs. ocean reference")
        ax.plot(SIZES, curves[(site, "local_p5")] * 100, color="#737373", linewidth=1.5,
                linestyle="--", label="vs. local clean baseline")
        ax.axhline(100, color="#999999", linewidth=1, linestyle=":")
        row = crit[(crit.site == site) & (crit.baseline == "marine")
                   & (crit.width_m == H1_WIDTH) & (crit.r == H1_R)].iloc[0]
        if row.status == "found":
            ax.axvline(row.S_star_t_per_year, color="#084594", linewidth=1, alpha=0.4)
            ax.annotate(f"S* ≈ {row.S_star_t_per_year / 1000:,.0f} kt",
                        (row.S_star_t_per_year, 100), xytext=(4, 6), textcoords="offset points", fontsize=8)
        ax.set_xscale("log")
        ax.set_xticks([1e3, 1e4, 1e5, 1e6, 1e7])
        ax.set_xticklabels(["1kt", "10kt", "100kt", "1Mt", "10Mt"])
        ax.set_title(site, fontsize=10)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color="#e5e5e5", linewidth=0.8)
        ax.set_xlabel("Plant size (t CO2/yr)")
    axes[0].set_ylabel("Net capture vs. nameplate (%)")
    axes[-1].legend(loc="lower left", frameon=False, fontsize=8)
    fig.suptitle("H2: natural excess vs. self-depletion (W = 1 km, r = 0.5, 2025)", y=1.03)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
