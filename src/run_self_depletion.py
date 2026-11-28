"""Step 1 driver: hub-site self-depletion grid, CSV + figure, sanity check.

Run as: python3 src/run_self_depletion.py
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_weather import fetch_weather  # noqa: E402
from self_depletion import C_REF_PPM, inlet_concentration, molar_air_density, nominal_uptake_rate, run_hourly, annual_summary  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = ROOT / "results"
FIGURES_DIR = RESULTS_DIR / "figures"

# Approximate site coordinates — see results/sources.md for each source and caveats.
SITES = {
    "Stratos TX": (31.90, -102.80),
    "Project Cypress LA": (30.18, -93.56),
    "Mammoth Iceland": (64.03, -21.40),
    "Phlair Alberta": (52.03, -113.94),
    "German site (Berlin-Marzahn)": (52.54, 13.57),
}

SIZES_T_PER_YEAR = [1_000, 10_000, 100_000, 500_000, 1_000_000]
WIDTHS_M = [300, 1_000, 3_000]
RECIRCULATIONS = [0.25, 0.5, 1.0]

START_DATE, END_DATE = "2023-01-01", "2023-12-31"

H1_SIZE, H1_WIDTH, H1_R = 500_000, 1_000, 0.5


def retry_on_rate_limit(label, fn, *args, retry_wait_s=20, max_wait_s=900):
    """Call fn, retrying on Open-Meteo's shared-IP rate limit. The quota has
    been observed to reset and be re-exhausted within minutes by other
    traffic on the proxy, so one retry is not enough; max_wait_s caps it so a
    dead quota still surfaces as an error."""
    waited = 0
    while True:
        try:
            result = fn(*args)
            print(f"  fetched {label}")
            return result
        except (RuntimeError, requests.ConnectionError) as exc:
            transient = isinstance(exc, requests.ConnectionError) or "rate limit" in str(exc)
            if not transient or waited >= max_wait_s:
                raise
            print(f"  {label}: {type(exc).__name__}, retrying in {retry_wait_s}s (waited {waited}s so far)")
            time.sleep(retry_wait_s)
            waited += retry_wait_s


def fetch_weather_resilient(sites, start_date, end_date):
    return {
        name: retry_on_rate_limit(name, fetch_weather, name, lat, lon, start_date, end_date)
        for name, (lat, lon) in sites.items()
    }


def sanity_check():
    """Reproduce the task's reference check: 0.5 Mt, W=1 km, r=1 should give
    ~2 ppm depletion at h=1000 m, u=5 m/s, and ~40 ppm at h=100 m, u=2 m/s."""
    rho = molar_air_density(temperature_c=15.0, surface_pressure_hpa=1013.25)
    f0 = nominal_uptake_rate(500_000)
    results = []
    for h, u, expected in [(1000, 5, 2.0), (100, 2, 40.0)]:
        q = u * h * 1_000 * rho
        c_in = inlet_concentration(C_REF_PPM, 0.0, f0, 1.0, q)
        depletion = C_REF_PPM - c_in
        ok = abs(depletion - expected) / expected < 0.5
        results.append((h, u, depletion, expected, ok))
        print(f"  sanity: h={h} u={u} -> depletion={depletion:.2f} ppm (expected ~{expected}) {'OK' if ok else 'MISMATCH'}")
    if not all(r[-1] for r in results):
        print("  SANITY CHECK FAILED — do not trust the grid results below.")
    return all(r[-1] for r in results)


def local_hour(utc_index, longitude):
    """Coarse local solar hour (not timezone-aware) for a day/night split."""
    offset_hours = longitude / 15.0
    return (utc_index.hour + offset_hours) % 24


def run_grid(weather_by_site):
    rows = []
    for site, weather in weather_by_site.items():
        _, lon = SITES[site]
        lhour = local_hour(weather.index, lon)
        is_day = (lhour >= 6) & (lhour < 18)
        for size in SIZES_T_PER_YEAR:
            for width in WIDTHS_M:
                for r in RECIRCULATIONS:
                    hourly = run_hourly(weather, size, width, r)
                    summary = annual_summary(hourly)
                    rows.append({
                        "site": site,
                        "size_t_per_year": size,
                        "width_m": width,
                        "r": r,
                        "annual_loss": summary["annual_loss"],
                        "frac_hours_loss_gt_5pct": summary["frac_hours_loss_gt_5pct"],
                        "mean_hourly_loss_day": float(hourly.loc[is_day, "hourly_loss"].mean()),
                        "mean_hourly_loss_night": float(hourly.loc[~is_day, "hourly_loss"].mean()),
                    })
    return pd.DataFrame(rows)


def make_figure(grid_df, out_path):
    import matplotlib.pyplot as plt

    sequential_blues = {0.25: "#9ecae1", 0.5: "#4292c6", 1.0: "#084594"}
    sites = list(SITES.keys())
    df_w = grid_df[grid_df["width_m"] == 1_000]

    fig, axes = plt.subplots(1, len(sites), figsize=(4 * len(sites), 3.6), sharey=True)
    for ax, site in zip(axes, sites):
        site_df = df_w[df_w["site"] == site]
        for r in RECIRCULATIONS:
            line_df = site_df[site_df["r"] == r].sort_values("size_t_per_year")
            ax.plot(
                line_df["size_t_per_year"], line_df["annual_loss"] * 100,
                color=sequential_blues[r], linewidth=2, marker="o", markersize=4,
                label=f"r={r}",
            )
        ax.axhline(5, color="#999999", linewidth=1, linestyle="--")
        ax.set_xscale("log")
        ax.set_xticks(SIZES_T_PER_YEAR)
        ax.set_xticklabels(["1kt", "10kt", "100kt", "0.5Mt", "1Mt"], rotation=45, ha="right")
        ax.set_title(site, fontsize=10)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color="#e5e5e5", linewidth=0.8)
        ax.set_xlabel("Plant size (t CO2/yr)")
    axes[0].set_ylabel("Annual capture loss (%)")
    axes[-1].legend(loc="upper left", frameon=False, fontsize=9)
    fig.suptitle("Self-depletion loss vs. plant size (W = 1 km crosswind front)", y=1.03)
    fig.tight_layout()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    print("Sanity check:")
    sanity_check()

    print("\nFetching weather...")
    weather_by_site = fetch_weather_resilient(SITES, START_DATE, END_DATE)

    print("Running grid...")
    grid_df = run_grid(weather_by_site)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    grid_df.to_csv(RESULTS_DIR / "self_depletion_annual.csv", index=False)
    print(f"Wrote {RESULTS_DIR / 'self_depletion_annual.csv'} ({len(grid_df)} rows)")

    make_figure(grid_df, FIGURES_DIR / "self_depletion_loss_vs_size.png")
    print(f"Wrote {FIGURES_DIR / 'self_depletion_loss_vs_size.png'}")

    h1_df = grid_df[
        (grid_df["size_t_per_year"] == H1_SIZE)
        & (grid_df["width_m"] == H1_WIDTH)
        & (grid_df["r"] == H1_R)
    ]
    print("\n--- H1 case (0.5 Mt / 1 km / r=0.5) ---")
    print(h1_df[["site", "annual_loss", "frac_hours_loss_gt_5pct", "mean_hourly_loss_day", "mean_hourly_loss_night"]]
          .to_string(index=False))


if __name__ == "__main__":
    main()
