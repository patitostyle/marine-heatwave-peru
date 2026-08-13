// ============================================================
// Marine Heatwave (MHW) Detector - Peru Coast
// Paste this entire script into code.earthengine.google.com and click "Run"
// Dataset: NOAA/CDR/OISST/V2_1 (daily SST, 0.25 degrees, since 1981)
// Method: Hobday et al. (2016) - climatology + 90th percentile + minimum duration
// ============================================================

// ---------- 1. CONFIGURATION ----------
var START_DATE = '2012-01-01';   // if the script is slow/fails, shorten the range
var END_DATE = '2024-12-31';

var PERCENTILE = 90;     // percentile used to define a "warm day"
var DOY_WINDOW = 5;      // +/- days for the day-of-year climatology window
var SMOOTHING = 15;      // +/- days to smooth climatology/threshold
var MIN_DURATION = 5;    // minimum consecutive days to count as an event
var MAX_GAP = 2;         // maximum gap (days) to merge nearby events

var hotspots = [
  {name: 'Paita (Piura)', lon: -81.40, lat: -5.10}, // moved offshore: the original point fell on a coastal/land pixel (0.25 deg ~27km) and returned null SST
  {name: 'Chimbote (Ancash)', lon: -78.61, lat: -9.09},
  {name: 'Callao', lon: -77.15, lat: -12.05},
  {name: 'Pisco / Paracas', lon: -76.40, lat: -13.70}
];

var peruCoast = ee.Geometry.Rectangle([-81.5, -14.0, -75.5, -3.0]);

// ---------- 2. MAP: SST anomaly for the most recent day ----------
var latestImage = ee.ImageCollection('NOAA/CDR/OISST/V2_1')
  .sort('system:time_start', false)
  .first();

var anomaly = latestImage.select('anom').multiply(0.01).clip(peruCoast);
print('Date of the most recent available image:',
      ee.Date(latestImage.get('system:time_start')).format('YYYY-MM-dd'));

var anomalyVis = {
  min: -3, max: 3,
  palette: ['08306b', '2171b5', '6baed6', 'c6dbef', 'ffffff',
            'fdd0a2', 'fd8d3c', 'e31a1c', '800026']
};

Map.centerObject(peruCoast, 6);
Map.addLayer(anomaly, anomalyVis, 'SST anomaly (latest available day)');

var hotspotPoints = ee.FeatureCollection(hotspots.map(function(h) {
  return ee.Feature(ee.Geometry.Point([h.lon, h.lat]), {name: h.name});
}));
Map.addLayer(hotspotPoints, {color: 'black'}, 'Hotspots');
Map.addLayer(peruCoast, {color: 'grey'}, 'Study area', false);

// ---------- 3. MHW DETECTION FUNCTIONS (Hobday et al. 2016) ----------

function dayOfYear(date) {
  var yearStart = new Date(date.getFullYear(), 0, 1);
  return Math.floor((date - yearStart) / 86400000) + 1;
}

function computeClimatology(series) {
  var byDoy = {};
  series.forEach(function(p) {
    var doy = dayOfYear(p.date);
    byDoy[doy] = byDoy[doy] || [];
    byDoy[doy].push(p.sst);
  });

  var meanByDoy = {};
  var thresholdByDoy = {};
  for (var d = 1; d <= 366; d++) {
    var sample = [];
    for (var o = -DOY_WINDOW; o <= DOY_WINDOW; o++) {
      var dd = ((d - 1 + o + 366) % 366) + 1;
      if (byDoy[dd]) sample = sample.concat(byDoy[dd]);
    }
    sample.sort(function(a, b) { return a - b; });
    if (sample.length > 0) {
      var sum = sample.reduce(function(a, b) { return a + b; }, 0);
      meanByDoy[d] = sum / sample.length;
      var idx = Math.floor((PERCENTILE / 100) * (sample.length - 1));
      thresholdByDoy[d] = sample[idx];
    }
  }

  // Circular smoothing (moving average) for continuity across Dec-Jan
  var smoothedMean = {};
  var smoothedThreshold = {};
  for (var d2 = 1; d2 <= 366; d2++) {
    var sm = [], su = [];
    for (var o2 = -SMOOTHING; o2 <= SMOOTHING; o2++) {
      var dd2 = ((d2 - 1 + o2 + 366) % 366) + 1;
      if (meanByDoy[dd2] !== undefined) sm.push(meanByDoy[dd2]);
      if (thresholdByDoy[dd2] !== undefined) su.push(thresholdByDoy[dd2]);
    }
    smoothedMean[d2] = sm.reduce(function(a, b) { return a + b; }, 0) / sm.length;
    smoothedThreshold[d2] = su.reduce(function(a, b) { return a + b; }, 0) / su.length;
  }

  return {mean: smoothedMean, threshold: smoothedThreshold};
}

function detectEvents(series, clim) {
  var enriched = series.map(function(p) {
    var doy = dayOfYear(p.date);
    var climatology = clim.mean[doy];
    var threshold = clim.threshold[doy];
    return {
      date: p.date, sst: p.sst, doy: doy,
      climatology: climatology, threshold: threshold,
      anomaly: p.sst - climatology,
      isWarm: p.sst > threshold
    };
  });

  var warmIdx = [];
  enriched.forEach(function(e, idx) { if (e.isWarm) warmIdx.push(idx); });

  var ranges = [];
  if (warmIdx.length > 0) {
    var start = warmIdx[0];
    var prev = warmIdx[0];
    for (var t = 1; t < warmIdx.length; t++) {
      var idx = warmIdx[t];
      if (idx - prev - 1 > MAX_GAP) {
        ranges.push([start, prev]);
        start = idx;
      }
      prev = idx;
    }
    ranges.push([start, prev]);
  }

  var events = [];
  ranges.forEach(function(r) {
    var i0 = r[0], i1 = r[1];
    var duration = i1 - i0 + 1;
    if (duration < MIN_DURATION) return;
    var segment = enriched.slice(i0, i1 + 1);
    var anomalies = segment.map(function(t) { return t.anomaly; });
    var maxAnom = Math.max.apply(null, anomalies);
    var meanAnom = anomalies.reduce(function(a, b) { return a + b; }, 0) / anomalies.length;
    events.push({
      start: segment[0].date.toISOString().slice(0, 10),
      end: segment[segment.length - 1].date.toISOString().slice(0, 10),
      duration_days: duration,
      max_intensity_C: Math.round(maxAnom * 100) / 100,
      mean_intensity_C: Math.round(meanAnom * 100) / 100
    });
  });

  return {enriched: enriched, events: events};
}

// ---------- 4. PROCESS EACH HOTSPOT ----------

var oisst = ee.ImageCollection('NOAA/CDR/OISST/V2_1')
  .filterDate(START_DATE, END_DATE)
  .select('sst');

function processHotspot(name, lon, lat) {
  var point = ee.Geometry.Point([lon, lat]);
  var region = oisst.getRegion(point, 25000);

  region.evaluate(function(rows) {
    var header = rows[0];
    var timeIdx = header.indexOf('time');
    var sstIdx = header.indexOf('sst');

    var totalRows = rows.length - 1;
    var series = rows.slice(1)
      .filter(function(f) { return f[sstIdx] !== null; })
      .map(function(f) {
        return {date: new Date(f[timeIdx]), sst: f[sstIdx] * 0.01};
      });
    series.sort(function(a, b) { return a.date - b.date; });

    // Warn if the point mostly falls on a masked land/coast pixel
    var discarded = totalRows - series.length;
    if (discarded > totalRows * 0.2) {
      print('WARNING:', name, '- discarded', discarded, 'of', totalRows,
            'days due to null SST. The point likely falls on a land/coast pixel;',
            'try moving it further offshore (more negative lon).');
    }
    if (series.length === 0) {
      print('ERROR:', name, '- 0 days with valid data, skipping this hotspot.');
      return;
    }

    var clim = computeClimatology(series);
    var result = detectEvents(series, clim);

    print('======', name, '======');
    print('Days with data:', series.length,
          '| MHW events detected:', result.events.length);

    if (result.events.length > 0) {
      print(ee.FeatureCollection(result.events.map(function(e) {
        return ee.Feature(null, e);
      })));
    }

    // Chart: time series (observed SST vs climatology vs threshold)
    var chartRows = [['Date', 'Observed SST', 'Climatology', 'Threshold (p' + PERCENTILE + ')']];
    result.enriched.forEach(function(p) {
      chartRows.push([p.date, p.sst, p.climatology, p.threshold]);
    });

    print(ui.Chart(chartRows, 'LineChart', {
      title: 'Marine Heatwaves - ' + name,
      hAxis: {title: 'Date'},
      vAxis: {title: 'SST (C)'},
      series: {
        0: {color: '#333333', lineWidth: 1},
        1: {color: '#457b9d', lineWidth: 1},
        2: {color: '#e63946', lineWidth: 1, lineDashStyle: [4, 2]}
      },
      legend: {position: 'top'}
    }));

    // Chart: MHW days per year
    if (result.events.length > 0) {
      var byYear = {};
      result.events.forEach(function(e) {
        var year = e.start.slice(0, 4);
        byYear[year] = (byYear[year] || 0) + e.duration_days;
      });
      var yearRows = [['Year', 'Days in MHW']];
      Object.keys(byYear).sort().forEach(function(a) {
        yearRows.push([a, byYear[a]]);
      });
      print(ui.Chart(yearRows, 'ColumnChart', {
        title: 'Days in Marine Heatwave per year - ' + name,
        hAxis: {title: 'Year'}, vAxis: {title: 'Days'},
        legend: {position: 'none'}, colors: ['#e63946']
      }));
    }
  });
}

hotspots.forEach(function(h) {
  processHotspot(h.name, h.lon, h.lat);
});

// ---------- 5. ONI PROXY (Nino 3.4 region) ----------
// Unofficial approximation: averages SST over the Nino 3.4 box, computes its
// own climatology, and smooths the anomaly with a ~3-month moving average.
// Useful to visually compare against the MHW-days peaks above, but this is
// NOT the official ONI published by NOAA CPC (which uses monthly ERSSTv5 with
// its own methodology). See the note at the end of the script.

var nino34 = ee.Geometry.Rectangle([-170, -5, -120, 5]);

var nino34Series = oisst.map(function(img) {
  var mean = img.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: nino34,
    scale: 25000,
    bestEffort: true,
    maxPixels: 1e9,
    tileScale: 4
  }).get('sst');
  return ee.Feature(null, {
    date: img.date().format('YYYY-MM-dd'),
    sst: mean
  });
});

print('Computing ONI proxy (Nino 3.4 region)... this may take a bit longer than the hotspots.');

ee.FeatureCollection(nino34Series).evaluate(function(fc) {
  var nino34Data = fc.features
    .map(function(f) {
      return {date: new Date(f.properties.date), sst: f.properties.sst * 0.01};
    })
    .filter(function(p) { return p.sst !== null && !isNaN(p.sst); });
  nino34Data.sort(function(a, b) { return a.date - b.date; });

  var ninoClim = computeClimatology(nino34Data);
  var dailyAnomalies = nino34Data.map(function(p) {
    var doy = dayOfYear(p.date);
    return {date: p.date, anomaly: p.sst - ninoClim.mean[doy]};
  });

  // +/- 45-day (~3 month) moving average over the daily anomaly
  var ONI_WINDOW = 45;
  var oniProxy = dailyAnomalies.map(function(p, idx) {
    var start = Math.max(0, idx - ONI_WINDOW);
    var end = Math.min(dailyAnomalies.length - 1, idx + ONI_WINDOW);
    var segment = dailyAnomalies.slice(start, end + 1);
    var mean = segment.reduce(function(a, b) { return a + b.anomaly; }, 0) / segment.length;
    return {date: p.date, oni_proxy: mean};
  });

  var oniRows = [['Date', 'ONI proxy (Nino 3.4 SST anomaly, ~3-month smoothed)']];
  oniProxy.forEach(function(p) { oniRows.push([p.date, p.oni_proxy]); });

  print(ui.Chart(oniRows, 'LineChart', {
    title: 'ONI proxy - Nino 3.4 SST anomaly (NOT official)',
    hAxis: {title: 'Date'},
    vAxis: {title: 'SST anomaly (C)'},
    series: {0: {color: '#d62828', lineWidth: 2}},
    legend: {position: 'none'}
  }));

  // Phase classification (+/-0.5 threshold), requiring a minimum duration
  // to discard noise blips that are not a real climate event.
  // NOAA requires 5 overlapping quarterly seasons (~7 months); here we use
  // a simpler floor of 90 days as a reasonable approximation.
  var MIN_ONI_DURATION = 90;

  var oniEvents = [];
  var phase = null, phaseStart = null, phaseStartDate = null;

  function closePhase(endDateObj) {
    if (!phase || phase === 'Neutral' || !phaseStartDate) return;
    var duration = Math.round((endDateObj - phaseStartDate) / 86400000) + 1;
    if (duration >= MIN_ONI_DURATION) {
      oniEvents.push({
        phase: phase,
        start: phaseStart,
        end: endDateObj.toISOString().slice(0, 10),
        duration_days: duration
      });
    }
  }

  oniProxy.forEach(function(p, idx) {
    var currentPhase = p.oni_proxy >= 0.5 ? 'El Nino' : (p.oni_proxy <= -0.5 ? 'La Nina' : 'Neutral');
    if (currentPhase !== phase) {
      closePhase(oniProxy[idx - 1] ? oniProxy[idx - 1].date : p.date);
      phase = currentPhase;
      phaseStart = p.date.toISOString().slice(0, 10);
      phaseStartDate = p.date;
    }
  });
  closePhase(oniProxy[oniProxy.length - 1].date);

  print('El Nino / La Nina phases (proxy, +/-0.5 threshold, minimum duration ' +
        MIN_ONI_DURATION + ' days):');
  print(ee.FeatureCollection(oniEvents.map(function(e) { return ee.Feature(null, e); })));
});

// ------------------------------------------------------------
// Notes:
// - getRegion() pulls the entire daily series to the browser client.
//   With ~13 years x 4 hotspots this should run fine. If it throws a
//   memory/timeout error, shorten START_DATE or comment out some hotspots.
// - The "ONI proxy" in section 5 is a homemade approximation (same idea
//   as the real ONI: SST anomaly in Nino 3.4 + temporal smoothing) but is
//   NOT the official NOAA CPC index (which uses monthly ERSSTv5, rotating
//   base periods, and requires 5 overlapping seasons of persistence to
//   declare El Nino/La Nina). For a rigorous comparison against the MHW
//   events, the correct approach is to download the official NOAA CPC
//   table: https://origin.cpc.ncep.noaa.gov/products/analysis_monitoring/ensostuff/ONI_v5.php
// ------------------------------------------------------------
