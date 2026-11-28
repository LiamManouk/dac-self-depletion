# Hypothesis: Can a DAC plant run out of air?

Self-depletion of large direct air capture (DAC) plants in stable boundary
layers — can a plant draw down CO2 in its own intake air faster than
advection/mixing resupplies it?

Fixed before data was collected.

## H1

A 0.5 Mt/yr plant with a 1 km crosswind front and recirculation fraction
r = 0.5 causes an annual capture loss >= 5% at >= 1 hub site.

Refuted if annual capture loss < 1% at all sites even with r = 1.

## H2

A critical plant size exists where self-depletion equals the natural
near-ground excess (from `table_2023.parquet`).

## H2 test definition (fixed before looking at excess data)

- **Natural excess** `e(t)`: hourly near-ground CO2 minus the 420 ppm
  reference, per site, 2023. Can be negative (daytime photosynthesis).
- **Net capture ratio** for a plant of size S: `R(S) = sum F_actual / sum F0`,
  with `F_actual` from the box model using `C_bg = 420` plus the hourly `e(t)`.
  `R > 1`: natural excess outweighs self-depletion. `R < 1`: self-depletion wins.
- **Critical size S\***: the S where `R(S) = 1`, searched over 1 kt–10 Mt,
  at the H1 configuration (W = 1 km, r = 0.5). Also reported for all
  W x r grid combinations as sensitivity.
- **H2 holds at a site** if S\* exists in that range. **H2 fails at a site**
  if the annual-mean excess is <= 0 (nothing to cancel) or S\* lies outside
  the range.
- **Caveat stated in advance:** if mean excess > 0, R falls steadily as S grows,
  so S\* exists almost automatically. The informative result is *where* S\*
  falls relative to real plant sizes (1 kt pilots to 0.5–1 Mt hubs).
- **Also reported:** correlation between hourly excess and hourly
  depletion. Both should peak in calm night hours, which would mean the
  plant loses most where nature gives most.

### Deviations from the plan (decided before computing S\*)

1. **Data source.** `table_2023.parquet` was not reachable (it is on the
   user's computer). Substitute: hourly modelled surface CO2 from the CAMS
   global forecast, via Open-Meteo's air-quality API. This is model output
   on a ~40 km grid at 1 ppm resolution, not measurements.
2. **Year 2025 instead of 2023.** CAMS CO2 on that API starts in Oct 2024,
   so 2025 is the only full year. Weather is refetched for 2025 so the
   hourly excess and hourly ventilation match up.
3. **Excess baseline.** CAMS surface CO2 at the sites runs ~15–25 ppm above
   the 2025 global mean (only checked at Stratos, absolute values only), so
   a fixed 420 ppm reference would mostly measure model offset and the
   global rise since 420 ppm. Instead:
   `e(t) = CAMS(site, t) - CAMS(remote ocean point at the same latitude, t)`.
   This cancels the model-wide bias and the north-south CO2 gradient but keeps
   regional enhancement. Reference points (upwind open ocean): Stratos
   31.9N 130W; Cypress 30.2N 130W; Mammoth 64.0N 32W; Phlair 52.0N 145W;
   Berlin 52.5N 25W.
   **Sensitivity:** `e(t) = site minus its own rolling 30-day 5th percentile`
   (local clean-air baseline). Reported alongside, not used for the verdict.

## Step 1 scope

Step 1 only builds and sanity-checks the hourly box model and runs the
{size x W x r} grid with excess = 0 at the hub sites (no near-ground excess
yet — that is H2's job). See `src/self_depletion.py`,
`results/self_depletion_annual.csv`, `results/figures/self_depletion_loss_vs_size.png`.

## Step 1 results

Sanity check (0.5 Mt, W=1 km, r=1): 1.70 ppm at h=1000m/u=5m/s (expected ~2),
38.68 ppm at h=100m/u=2m/s (expected ~40). Both OK.

Annual capture loss at the H1 test point (0.5 Mt/yr, W=1 km, r=0.5), 2023:

| Site | Annual loss | Hours >5% loss | Day loss | Night loss |
|---|---|---|---|---|
| Stratos TX | 4.5% | 21% | 2.9% | 6.0% |
| Project Cypress LA | 5.7% | 27% | 2.9% | 8.4% |
| Mammoth Iceland | 7.0% | 29% | 4.7% | 9.2% |
| Phlair Alberta | 8.5% | 46% | 5.9% | 11.2% |
| German site (Berlin-Marzahn) | 5.0% | 23% | 2.7% | 7.3% |

Night-time loss runs ~1.5-2x day-time loss at every site, consistent with
stable nocturnal boundary layers trapping depleted air near the plant. Even
at r=1 (the formula's mildest recirculation case), all 5 sites still show
2.5-4.9% annual loss at this size/width — well above the <1% refutation bar.

**H1: alive, not refuted.** 4 of 5 sites already exceed the 5% annual-loss
threshold at the literal test point (0.5 Mt / 1 km / r=0.5); the refutation
condition (<1% at all sites even at r=1) does not hold anywhere in the grid.

### H2 rerun on 2023 data (decided before computing)

The original file stayed unreachable, so 2023 near-ground CO2 is rebuilt
from NOAA CarbonTracker CT2026 (an atmospheric model kept in line with CO2
measurements, public, no account):
- Grid 3° lon x 2° lat (~300 x 220 km), 3-hourly, interpolated linearly
  to hourly. Much coarser than CAMS: local excess is smeared over the cell.
- Year 2023, matching the plan and Step 1's weather.
- **Primary:** lowest model level, excess vs. the same ocean reference points
  (nearest grid cell). Same S\* definition and verdict rule as above.
- **Sensitivity (reported, not used for the verdict):** boundary-layer-mean
  CO2 vs. the same reference (closer to what the box model assumes for
  incoming air); and the local 30-day 5th-percentile baseline.
- The 2025 CAMS run below stays as a second, independent estimate.

## H2 results (2023, CarbonTracker — primary rerun)

Critical size S\* at W = 1 km, r = 0.5, with the 2025 CAMS run for comparison:

| Site | Mean excess | Day / night | Corr. excess vs. depletion | S\* 2023 CT | S\* 2025 CAMS | Net capture at 0.5 Mt |
|---|---|---|---|---|---|---|
| Stratos TX | 2.2 ppm | 2.1 / 2.4 | 0.05 | ~46 kt | ~117 kt | 96.0% |
| Project Cypress LA | 6.9 ppm | 4.3 / 9.5 | 0.46 | ~111 kt | ~154 kt | 95.8% |
| Mammoth Iceland | 0.4 ppm | 0.1 / 0.7 | 0.33 | ~4 kt | ~3 kt | 93.1% |
| Phlair Alberta | 6.7 ppm | 5.3 / 8.2 | 0.42 | ~69 kt | ~16 kt | 92.8% |
| German site (Berlin-Marzahn) | 7.4 ppm | 5.8 / 8.9 | 0.40 | ~137 kt | ~198 kt | 96.6% |

Both sensitivity baselines give the same order of magnitude (boundary-layer
mean: 1–116 kt; local baseline: 27–156 kt). Across all W x r, S\* spans
~1 kt to ~0.8 Mt (Berlin, W = 3 km, r = 1).

**H2: holds at all 5 sites, and the conclusion matches the 2025 CAMS run.**
S\* sits well below hub scale everywhere at the H1 geometry; a 0.5 Mt plant
gets 93–97% of nameplate with natural excess included. Only the widest,
lowest-recirculation layouts bring S\* near hub size (Berlin ~0.8 Mt,
Cypress ~0.7 Mt). Excess and depletion again peak together (positive
correlation everywhere). Excess is smaller than in CAMS, as expected from the
~300 km grid; Phlair moves the most (16 -> 69 kt), Mammoth stays unreliable
(excess below 1 ppm).

## H2 results (2025, CAMS modelled CO2, see deviations above)

Natural excess vs. ocean reference, and critical size S\* at W = 1 km, r = 0.5:

| Site | Mean excess | Day / night | Corr. excess vs. depletion | S\* (ocean ref.) | S\* (local baseline) | Net capture at 0.5 Mt |
|---|---|---|---|---|---|---|
| Stratos TX | 5.9 ppm | 5.6 / 6.1 | 0.11 | ~117 kt | ~63 kt | 96.7% |
| Project Cypress LA | 16.8 ppm | 8.1 / 25.4 | 0.67 | ~154 kt | ~157 kt | 94.4% |
| Mammoth Iceland | 0.5 ppm | -0.4 / 1.5 | 0.41 | ~3 kt | ~27 kt | 91.6% |
| Phlair Alberta | 2.3 ppm | 1.9 / 2.6 | 0.21 | ~16 kt | ~50 kt | 90.7% |
| German site (Berlin-Marzahn) | 14.8 ppm | 11.6 / 18.0 | 0.67 | ~198 kt | ~180 kt | 96.4% |

Across all W x r combinations, S\* spans ~1 kt (Mammoth, W = 300 m, r = 0.25)
to ~1.2 Mt (Berlin, W = 3 km, r = 1).

**H2: holds at all 5 sites.** Mean excess is positive everywhere and S\* falls
inside 1 kt–10 Mt. As stated in advance, this was close to automatic. The
informative part:

- **S\* is below hub scale everywhere** at the H1 geometry (3–200 kt vs.
  0.5–1 Mt hubs). A 0.5 Mt plant gets 91–97% of nameplate even with the
  natural excess included: the excess offsets only part of the self-depletion.
- **Geometry can move S\* to hub scale.** A wide, low-recirculation plant (3 km,
  r = 1) pushes S\* to 0.7–1.2 Mt at Stratos, Cypress and Berlin.
- **Excess and depletion peak together** (positive correlation at all sites,
  0.67 at Cypress and Berlin): calm nights bring both the most natural
  CO2 and the worst self-depletion, so nature partly buffers the plant
  exactly when it needs it.
- **Mammoth is unreliable:** its 0.5 ppm mean excess is below the source's
  1 ppm resolution, and S\* moves from ~3 kt to ~27 kt between baselines.

Limits: modelled CO2 (~40 km grid, 1 ppm steps), not measurements; 2025,
not 2023; same box-model assumptions as Step 1 (r assumed, linear uptake).

## Is it worth continuing? Literature check + physical estimate of r

**Literature (Nov 2026 web search; paywalled full texts not read):**
- Unit scale is studied: two 2025 large-eddy-simulation papers (Eftekharian
  et al., UNSW) find depleted exhaust re-enters a single DAC unit's leeward
  inlet at moderate/high wind and lowers its capture rate; they point to
  unit spacing as the design lever.
- Spacing rules of thumb exist: APS 2011 used 250 m between contactors and
  ~1.5 km2 per Mt/yr "like a wind farm"; a 10 kt moisture-swing array was
  laid out with wind-field simulation; IEA/WRI give 0.4–1.7 km2 per Mt.
- National Academies (2019) and a UK government evidence review list local
  CO2 depletion around DAC plants as a recognised but under-studied issue.
- **Not found:** a whole-plant estimate over a full year of real weather
  that includes stable night-time boundary layers, or a comparison with
  natural near-ground excess. That is the gap this project fills.

**Physical estimate of r** (`src/estimate_r.py`, `results/r_estimate.csv`):
depleted air from upstream rows only mixes up to the height a plume reaches
while crossing the plant (Briggs/Pasquill dispersion, stability class from
wind and day/night, 15 m release height). 0.5 Mt/yr, W = 1 km, 2023 weather:

| Layout | Plant depth | Median r (day / night) | Annual loss (5 sites) |
|---|---|---|---|
| Compact, 0.5 km2/Mt (WRI) | 250 m | 0.09–0.19 / 0.14–0.41 | 6.3–9.4% |
| Spread, 1.5 km2/Mt (APS) | 750 m | 0.19–0.43 / 0.22–0.70 | 3.7–6.2% |

(Night range covers clear vs. overcast skies; no cloud data used.)

Step 1's assumed r = 0.5 (4.5–8.5% loss) sits inside this range, and slightly
on the optimistic side for compact plants. Left out: plume rise, turbulence
from the plant's own structures, side inflow (all reduce loss); unit-level
re-entrainment from the LES papers (adds loss).

**Verdict: worth continuing.** The physically based loss is 4–9%, well above
the 1–2% level where the topic would not matter, and no published study
covers it at plant scale with real annual weather.

## How to fix it, and are big plants built for it?

**Layout fixes** (`src/estimate_r.py`, `results/design_levers.csv`): same
plume-based model, 0.5 Mt/yr, 2023 weather, mean over 5 sites and
clear/overcast nights.

| Layout | Annual loss |
|---|---|
| Baseline: 1 km front, compact (0.5 km2/Mt), exhaust at 15 m | 7.7% |
| Wide: 3 km front, same land | 4.0% |
| Spread: 1 km front, 3x the land | 4.8% |
| Tall release: exhaust at 50 m | 4.2% |
| Combined: 3 km front, 3x land, exhaust at 50 m | 1.5% |

The combined layout recovers ~31 kt/yr of a 0.5 Mt plant. At several
hundred $/t that is on the order of $10–20M per year.

**Two scales of recirculation pull in different directions:**
- *Unit scale* (exhaust looping back into the same unit): cooling-tower
  practice, which Carbon Engineering's contactors come from, aligns a tower's
  long axis *with* the wind, keeps generous gaps, and uses wind walls.
- *Plant scale* (this project): wants a front that is *wide across* the wind
  and shallow along it.
- Both work together if the plant is many short units, each set to avoid
  its own plume, laid out in one wide, shallow band across the prevailing
  wind with gaps between them, with exhaust released upward.

**What the public record shows about real plants:**
- *Stratos (Carbon Engineering design):* slab contactors 20 m tall x 200 m
  long with forced-draft fans; ~45,000 m2 of intake face per Mt (~1.1 km for
  0.5 Mt), stripping ~75% of the CO2 from the air it processes (Keith et al.
  2018). Third-party descriptions show rows of contactors "aligned in blocks";
  no orientation or spacing data published. Holmes & Keith (2012) name
  "recirculation of outflow gas" as hard to manage in multi-tower systems.
- *Mammoth (Climeworks):* 72 collector containers stacked three high, paired
  into V shapes around the process plant, partly to cut piping cost.
  Climeworks' next generation puts collectors around a central shaft with
  fans on top, which releases exhaust upward.
- *10 kt moisture-swing array (China):* laid out with wind-field simulation,
  the one case found where airflow drove the plant layout.
- **No plant publishes a year-round, plant-scale self-depletion assessment.**
  Unit-level recirculation is a known engineering issue; plant-scale
  depletion in calm, stable nights is not visibly addressed. Cost pressure
  (piping, land) pushes toward compact layouts, the direction that makes it
  worse. Internal design studies may exist but are not public.

## Verification with an airflow model of the real Stratos layout (fixed before running)

**Method.**
1. Measure Stratos's contactor layout (rows, length, spacing, orientation)
   from recent public Sentinel-2 satellite imagery.
2. Airflow model (`src/airflow_model.py`): wind and turbulent mixing in the
   lowest atmosphere are computed hour by hour from 2023 weather using standard
   surface-layer theory. Air is carried from row to row along the wind.
   Each contactor follows Carbon Engineering's published design: 20 m tall,
   fans pushing air through at 1.25 m/s, and 74.5% of the CO2 removed from
   the air that passes through (~22 t CO2 per m2 of intake face per year;
   Keith et al. 2018). Each hour, the wind direction sets how many rows the
   air crosses and how far apart they are along its path.
3. Not modelled: air swirling back into the same unit, extra turbulence from
   the plant's own structures, and air drawn in from the sides of the plant.
   This is a 2D model (along the wind and vertical), not full 3D CFD.

**Predictions (written before the airflow model is run):**
- **P1, magnitude:** the airflow model's annual loss for the measured layout
  is within a factor of 2 of the plume-based estimate (`src/estimate_r.py`)
  for a plant of the same width and depth. Lower means the earlier numbers
  overstated the effect; higher means they understated it.
- **P2, materiality:** if the airflow model gives < 1% annual loss for the
  real layout, plant-scale self-depletion is not material for Stratos as
  built.
- **P3, timing:** at least 60% of the annual lost capture happens at night.

### Results of the airflow verification

**Real layout found.** The Texas RRC permit (Class VI 55294, Brown Pelican)
puts the CO2 wells at ~31.765N 102.73W; the plant pad sits just north at
**31.794N 102.699W** (~14 km from the town-centre coordinates used for
"Stratos TX" in Step 1 and H2). Sentinel-2 (2 Aug 2026) shows a probable
contactor bank: **5 parallel rows, 43 m apart, ~130 m long, long axis 74°**
(`data/stratos_layout.json`, `results/figures/stratos_layout_sentinel2.png`).
At Carbon Engineering's 22 t/m2/yr that is ~0.29 Mt/yr, close to the permit's
first-phase 0.385 Mt/yr. Not confirmed: 10 m pixels cannot prove these
stripes are contactors. Published descriptions say CE contactors blow air
sideways through the packing (fans ~8.5 m across), so the exhaust leaves the
back face of each row.

**Annual capture loss, this bank, 2023 weather** (`results/airflow_stratos_summary.csv`):

| Model | Annual loss |
|---|---|
| Airflow 3D, exhaust out the back face (supported by public descriptions) | 43% |
| Airflow 3D, intake facing the other way | 44% |
| Airflow 3D, exhaust blown upward (design alternative) | 24% |
| Plume estimate, same width (130 m) and depth (179 m) | 25% |
| Box model, r = 0.25 / 0.5 / 1 | 20% / 13% / 8% |

**Pre-registered checks:**
- P1 (within 2x of the plume estimate): met formally (43% vs 25%, ratio 1.7).
- P2 (>= 1%, material): met.
- P3 (>= 60% of lost capture at night): **not met**, 55% (exhaust-up: 64%).

**Why the airflow number is not credible as a magnitude.** It shows > 5% loss
in every hour of the year, ~39% even on windy days, and the worst wind
direction is *along* the rows. That pattern comes from the model's main
simplification: wind is assumed to pass straight through the 20 m contactor
walls, and the fans keep reprocessing the same near-ground air. Real walls
push excess wind over the top and create turbulent wakes, and real fans pull
air in from above. Both bring in fresh air between rows 43 m apart, and
neither is in the model. The airflow model therefore overstates the
row-to-row loss. It can neither confirm nor correct the earlier numbers;
it only moves the uncertainty to the near field, which needs CFD with
porous, fan-driven walls.

**What is robust:**
1. The real bank is compact (~130 m across, not the 1 km front assumed in
   H1). Every model, including the most optimistic one (box model, r = 1),
   puts this geometry at >= 8% loss.
2. The open question is now mixing between rows behind 20 m walls, not
   weather or boundary-layer depth.

**Decisive, cheap test: measure it.** The model predicts the back row's
intake sees a median **100 ppm (day) / 142 ppm (night)** less CO2 than the
front row, with > 10 ppm difference in 86% of hours. Even if that is
overstated 5–10x, 10–30 ppm is easy to measure (low-cost NDIR sensors are
accurate to ~±3 ppm). Plan:
- CO2 sensors at the intake face of the front and back rows, 5 m and 15 m up,
  plus a 10 m upwind reference mast and a wind vane.
- 2–4 weeks, covering southerly wind (across the rows), wind along the rows,
  and calm nights.
- Simplest of all: ask the operator for their contactor inlet CO2 data.
  Tracking capture per contactor almost certainly requires inlet CO2
  analysers already.
