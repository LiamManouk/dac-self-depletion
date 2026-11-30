"""Small vs large plant in inversion hours (mixing layer < 200 m), for both
CO2 datasets: CarbonTracker 2023 (~300 km grid) and CAMS 2025 (~40 km grid).
A finer grid keeps more of the CO2 that pools under the lid.

Gain for a tiny plant ~ excess / 420 ppm (uptake scales with inlet CO2).
Net capture change vs rating for 1 kt and 500 kt plants, W = 1 km, r = 0.5.

Run as: python3 src/small_plant_gain.py
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_h2 import aligned, load_cams_2025, load_ct_2023  # noqa: E402
from run_self_depletion import RESULTS_DIR  # noqa: E402
from self_depletion import C_REF_PPM, run_hourly  # noqa: E402

DATASETS = {"CarbonTracker 2023 (~300 km)": load_ct_2023, "CAMS 2025 (~40 km)": load_cams_2025}


def change_vs_rating(weather, excess, size):
    hourly = run_hourly(weather, size, 1_000, 0.5, c_bg_ppm=C_REF_PPM, excess_ppm=excess)
    return (hourly["F_actual"].sum() / hourly["F0"].sum() - 1) * 100


def main():
    rows = []
    for label, loader in DATASETS.items():
        weather, excess = loader()
        for site in weather:
            w, e = aligned(weather[site], excess[site]["marine"])
            inv = w["boundary_layer_height"] < 200
            gain = e[inv] / C_REF_PPM * 100
            rows.append({
                "dataset": label, "site": site, "inversion_hours": int(inv.sum()),
                "small_plant_gain_mean_pct": gain.mean(),
                "small_plant_gain_top10pct_hours_pct": gain.quantile(0.9),
                "small_plant_gain_best_night_pct": gain.resample("D").mean().max(),
                "change_1kt_pct": change_vs_rating(w[inv], e[inv], 1_000),
                "change_500kt_pct": change_vs_rating(w[inv], e[inv], 500_000),
            })
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS_DIR / "small_plant_gain.csv", index=False)
    pd.set_option("display.width", 220)
    print(table.round(1).to_string(index=False))


if __name__ == "__main__":
    main()
