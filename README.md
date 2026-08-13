# Marine Heatwave (MHW) Detector - Peru Coast

Script for the Google Earth Engine Code Editor that detects marine heatwaves (MHW) at four points along the Peruvian coast, using the standard Hobday et al. (2016) methodology. It also includes a proxy for the ONI index (El Nino/La Nina) computed entirely within GEE.

## Usage

1. Open code.earthengine.google.com with a Google account enabled for Earth Engine.
2. Create a new script and paste the full contents of gee_mhw_peru.js.
3. Click Run.
4. Check the console: for each hotspot it prints the event count, the table of detected events, and two charts (SST vs. climatology/threshold time series, and MHW days per year). At the end it prints the chart and phase table for the ONI proxy.

If the script is too slow or times out/runs out of memory, shorten START_DATE in the configuration or comment out a hotspot from the array.

## Dataset

NOAA/CDR/OISST/V2_1 - daily interpolated SST, 0.25 degree resolution, available from 1981-09-01. The sst/anom bands are stored as integers scaled by 0.01 (the script already applies the conversion).

## Methodology (Hobday et al. 2016)

- Climatology: daily mean by day-of-year, pooling data across all years within a +/-5-day window.
- Threshold: 90th percentile of that same window, per day-of-year.
- Smoothing: +/-15-day circular moving average applied to climatology and threshold, for continuity across December-January.
- MHW event: a stretch with SST above threshold for at least 5 consecutive days (MIN_DURATION). Gaps of up to 2 days (MAX_GAP) are merged into a single event.
- Intensity: maximum and mean anomaly (C above climatology) during the event.

## Hotspots

| Point | Coordinates |
|---|---|
| Paita (Piura) | -81.40, -5.10 |
| Chimbote (Ancash) | -78.61, -9.09 |
| Callao | -77.15, -12.05 |
| Pisco / Paracas | -76.40, -13.70 |

Coordinates are shifted offshore relative to each city to avoid falling on masked coast/land pixels (dataset resolution ~27 km).

## ONI Proxy (El Nino / La Nina)

An additional section that approximates the ONI index without relying on external data, computing everything within GEE:

1. Spatial average of SST over the Nino 3.4 box (170W-120W, 5S-5N).
2. Its own climatology for that series (same method as the hotspots).
3. Daily anomaly smoothed with a +/-45-day (~3-month) moving average.
4. Phase classification with a +/-0.5C threshold, requiring a minimum duration of 90 days to discard noise fluctuations that are not a real climate event.

Important: this proxy is NOT the official ONI published by NOAA CPC (which uses monthly ERSSTv5 SST, rotating base periods, and requires persistence across 5 overlapping quarterly seasons). It is useful for visually comparing against the MHW-days peaks detected above. For a rigorous comparison, the official table is at NOAA CPC ONI: https://origin.cpc.ncep.noaa.gov/products/analysis_monitoring/ensostuff/ONI_v5.php

Validated against real ENSO history 2012-2024: the 90-day filter reduced noise from 13 to 8 phases, correctly identifying El Nino 2015-16, La Nina 2016-18, El Nino 2018-19, La Nina 2020-21, the 2021-23 "triple-dip" La Nina (merged into a single stretch), and El Nino 2023-24.

## Configurable parameters

var START_DATE = '2012-01-01';
var END_DATE = '2024-12-31';
var PERCENTILE = 90;
var DOY_WINDOW = 5;
var SMOOTHING = 15;
var MIN_DURATION = 5;
var MAX_GAP = 2;
var MIN_ONI_DURATION = 90;

## Possible next steps

- Cross-reference detected MHW events with anchovy landings (IMARPE/PRODUCE) to explore fishery impacts.
- Compare the ONI proxy against the official NOAA CPC table.

## License

MIT - see LICENSE.
