# MUGIL Ensemble Weather Forecasting Pipeline — v21.1
# ========================================================
# Generates interpolated meteorological maps for South India from
# native Open-Meteo ensemble members + ECMWF Open Data.
#
# v21.1 Upgrades — Quota-Safe Fetch & WeatherNext 3:
#   1. GEFS QUOTA FIX: Open-Meteo charges ensemble calls as
#      locations × variables × members / 10. v21.0 spent ~6,900 weighted calls
#      on a fresh run, over the free tier's 5,000/hour, so the last model
#      (GEFS) was always starved. v21.1 fetches full members only for the two
#      headline probability variables (rain, Tmax) plus GEFS gusts, cutting a
#      fresh run to ~4,450 calls, and fetches GEFS early as insurance.
#   2. WEATHERNEXT 3: Open-Meteo now exposes WeatherNext 3 through the
#      Ensemble Mean API only (mean + percentiles, no individual members).
#      v21.1 adds google_weathernext3_ensemble_mean as a mean-only model for
#      the consensus blend, while WeatherNext 2 remains the Google member
#      model for exceedance probabilities (no fabricated members).
#   3. HEADER-AWARE PACING: X-RateLimit-Remaining/Reset are now honoured, so
#      the run waits for the server's minutely bucket instead of tripping
#      429s and retrying blindly.
#   4. CACHE KEY: schema bumped to 21.1 because the model set changed.
#   5. SUNSET-PROOFING: Google retired GraphCast without notice, so WeatherNext 2
#      is now an OPTIONAL bonus member source, fetched last. Its disappearance
#      is a warning, not a degraded run: the pipeline keeps working on
#      IFS/AIFS/ICON/GEFS members + WeatherNext 3 means and still writes a
#      complete cache.
#   6. PROVIDER POLICY: WeatherNext 2 and 3 are consumed through Open-Meteo only.
#      Direct Google WN3 (GCS Zarr / BigQuery / Earth Engine) is deliberately
#      not wired in until access is opened up. No Google Cloud dependency is
#      imported or required; switching providers later is a single config change.
#
# v21.0 Upgrades — Surgical Reliability & Product Fixes:
#   1. IDENTITY/NAMESPACE: v21 outputs/cache/manifests are isolated
#      (forecasts_v21_* / api_cache_v21_* / run_manifest_v21_*) so v20 artifacts
#      are never overwritten.
#   2. PROBABILITY INTEGRITY: exceedance probabilities exclude models with no
#      real member arrays (no fabricated [mean] pseudo-members). If no model has
#      members for a city/variable/threshold, probability is NaN with a warning.
#   3. RESOURCE SAFETY: cfgrib GRIB datasets are explicitly closed after use.
#   4. PRODUCT READABILITY: anchor ensemble plumes use independent y-axes per
#      anchor so low-rain locations are not flattened by high-rain locations.
#   5. RUN MANIFEST: each run writes a machine-readable JSON manifest with model
#      coverage, warnings, cache status, and artifact paths.
#   6. LABEL/CLEANUP: stale version labels removed; minor duplicate shim imports
#      cleaned up.
#
# v20.0 Upgrades — Native Multi-Model Ensembles & Fair-Use Guard:
#   1. ALL models now fetched from the Open-Meteo /v1/ensemble endpoint with
#      canonical model keys. IFS / ICON / GEFS are no longer deterministic
#      supplements; they contribute their real control + perturbed members.
#   2. CONTROL MEMBER INCLUDED: the un-suffixed API series is the control run,
#      not the ensemble mean. It is now counted as one member per model.
#   3. EQUAL WEIGHT PER MODEL: exceedance probabilities are computed per model
#      and then averaged, so WN2's 64 members cannot outvote IFS's 51.
#   4. NEW PRODUCTS: rain-threshold probability maps (1/5/10/35/100 mm) and
#      anchor-point ensemble plume/spaghetti panels.
#   5. RATE LIMITS: one batched multi-location call per model per day-range,
#      10-12 s pacing, conservative rolling 60 s quota guard, 65 s 429 backoff.
#      Full-member caching is limited to fields needed for the new products.
#   6. Separate output/cache namespace (forecasts_v20_* / api_cache_v20_*) so
#      v19.6 products are never overwritten.
#
# v19.6 Upgrades — Beyond-Standard Outlier-Penalized Ensemble & Modern Vector Cartography:
#   1. OUTLIER-PENALIZED ROBUST ESTIMATION (M-Estimator):
#      Replaces arbitrary model weights with equal weighting (1/K) and implements
#      Median Absolute Deviation (MAD) with Tukey's Biweight loss. Rogue single-model
#      convective spikes (e.g. false 30mm rain on dry days) are penalized to 0 weight,
#      while true multi-model consensus clusters are preserved.
#   2. COMK-STYLE MODERN VECTOR CARTOGRAPHY:
#      Replaced dark satellite terrain tiles with a clean, high-contrast meteorological
#      vector basemap (crisp white land, soft oceanic blue, subtle 2° lat/lon gridlines).
#      Stepped discrete contour bins [0.5, 3.0, 10.0, 25.0, 40.0, 60.0, 100.0, 300.0] mm
#      with values <0.5 mm masked and dynamic peak rainfall marker (MAX: XX.X mm).
#   3. SPATIAL MODEL CONVERGENCE & ANCHOR WATCH MAP:
#      Maps multi-model agreement % (0-100%) across the domain with unobstructed contours
#      and a dedicated, publication-quality scorecard table below the map tracking
#      Gudiyatham, Madurai, Vaithiyampettai, and Attibele-Hosur.
#   4. REGIONAL SCENARIO & PROBABILITY REPORT:
#      Auto-generates daily scenario matrices for 4 Core Regions (North TN, Delta, South TN,
#      Western Ghats/Kongu) across Rain, Heating, Night Cooling, and Low Pressure.
#   5. TWO-PASS LABEL COLLISION AVOIDANCE & UNCLUTTERED MARGINS:
#      Prioritizes anchor points first, automatically suppressing nearby redundant stations.
#      Expanded left margin to 0.60 in so latitude degree labels are never truncated.
#   6. OPEN-METEO FAIR-USE RATE LIMIT GUARD:
#      Enforces 10-12s batch pacing, rolling 60s quota tracking (<=300 calls/min), and
#      clean 65s minutely backoff to prevent 429 quota exhaustion.
#
# v19.4.2 Upgrades:
#   1. NOAA OISST NEAR-REAL-TIME (NRT) ROUTING: Switched ERDDAP dataset targets
#      to ncdcOisst21NrtAgg_LonPM180 and ncdcOisst21NrtAgg with delayed-mode fallback,
#      eliminating the ~16-day latency on oceanic SST maps.
#
# v19.4 Upgrades:
#   0. TODO (v20): Upgrade google_weathernext2_ensemble to google_weathernext3_ensemble
#      when WeatherNext 3 becomes available on Open-Meteo ensemble endpoint.
#   1. GOOGLE WEATHERNEXT 2 INTEGRATION: Replaced deprecated GraphCast (google_graphcast_seamless)
#      with Google DeepMind WeatherNext 2 (google_weathernext2_ensemble) via Open-Meteo ensemble endpoint.
#   2. ECMWF AIFS ENDPOINT ROUTING: Routed ecmwf_aifs025 to Open-Meteo ensemble endpoint
#      (ensemble-api.open-meteo.com) resolving empty/null forecasts from deprecated forecast endpoint path.
#   3. OCEANIC SST DIAGNOSTICS: Integrated high-resolution NOAA OISST v2.1 maps for the
#      Indian Ocean Dipole (IOD: Arabian Sea & Bay of Bengal) and Pacific Basin (ENSO Niño 1+2, 3, 3.4, 4).
#
# v19.3 Upgrades:
#   1. SEA-LEVEL TEMPERATURE REDUCTION: Station temperatures reduced to sea level
#      before RBF interpolation, then projected back to terrain (using 3.0°C/km night lapse).
#   2. PHYSICAL SCALE CONVERGENCE: Convergence calculations scaled using actual 
#      physical distance (meters) based on grid latitude, and scaled to 10^-5 s^-1.
#   3. GFS WEIGHT BOOST REMOVED: Reverted dynamic weighting to maintain ensemble stability.
#   4. HEAT INDEX REVISION: Standard NWS Rothfusz regression with high/low RH adjustments.
#   5. SYNOPTIC LPA DETECTION: Increased minimum filter to 150 pixels (~180km) to capture true LPAs.
#   6. ECMWF GRIB LEAD TIME CONSISTENCY: Snapshot valid hours aligned to exactly 12:00 UTC.

import logging
import warnings
import re
from collections import Counter
import numpy as np
import pandas as pd
import requests
import time
import os
import sys
import json
import math
import glob
from datetime import datetime, timedelta, timezone
from urllib3.util.retry import Retry
from requests.adapters import HTTPAdapter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
from matplotlib.path import Path as MplPath
from matplotlib.ticker import ScalarFormatter

# Modern open font stack. Lato is preferred for its clean meteorological-
# dashboard look; Noto Sans / Liberation Sans are portable fallbacks.
def _detect_open_font():
    import matplotlib.font_manager as fm
    available = {f.name for f in fm.fontManager.ttflist}
    for candidate in ["Lato", "Noto Sans", "Open Sans", "Fira Sans",
                      "Liberation Sans", "DejaVu Sans"]:
        if candidate in available:
            return candidate
    return "sans-serif"

OPEN_FONT = _detect_open_font()
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = [
    OPEN_FONT, 'Lato', 'Noto Sans', 'Open Sans', 'Fira Sans',
    'Liberation Sans', 'DejaVu Sans', 'sans-serif'
]
plt.rcParams.update({
    'font.size': 9.0,
    'axes.titlesize': 10.0,
    'axes.titleweight': 'semibold',
    'axes.labelsize': 9.0,
    'xtick.labelsize': 8.0,
    'ytick.labelsize': 8.0,
    'legend.fontsize': 8.0,
    'figure.facecolor': 'white',
    'savefig.facecolor': 'white',
})

import xarray as xr
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import cartopy.io.shapereader as shpreader
import cartopy.io.img_tiles as cimgt
from shapely.ops import unary_union
import scipy.ndimage as ndimage
from scipy.interpolate import RBFInterpolator

# [Antigravity Windows Patch] Monkeypatch findlibs to support Windows Conda layout for ecCodes
try:
    import findlibs
    orig_find = findlibs.find
    def patched_find(lib_name, pkg_name=None):
        if lib_name == "eccodes" and sys.platform == "win32":
            # Search under sys.prefix/Library/bin/eccodes.dll
            p = os.path.join(sys.prefix, "Library", "bin", "eccodes.dll")
            if os.path.exists(p):
                return p
            cp = os.environ.get("CONDA_PREFIX")
            if cp:
                p = os.path.join(cp, "Library", "bin", "eccodes.dll")
                if os.path.exists(p):
                    return p
        return orig_find(lib_name, pkg_name)
    findlibs.find = patched_find
except Exception as exc:  # optional shim — never fatal, but never silent
    sys.stderr.write(f"  findlibs/ecCodes shim skipped: {exc}\n")

try:
    import cfgrib  # noqa: F401
    _CFGRIB_OK = True
except Exception:
    _CFGRIB_OK = False

# ── 1. INITIALIZATION ─────────────────────────────────────────────────────────
logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s",
                    handlers=[logging.StreamHandler()])
log = logging.getLogger(__name__)

# Equal weight per MODEL, independent of each model's member count.
# Model keys are canonical Open-Meteo identifiers (verified 2026-12).
# WeatherNext 3 is mean-only on Open-Meteo, so it carries half of Google's
# weight; WeatherNext 2 remains the Google member model at the other half.
MODEL_WEIGHTS = {
    "ecmwf_ifs025_ensemble":             0.20,
    "ecmwf_aifs025_ensemble":            0.20,
    "google_weathernext2_ensemble":      0.10,
    "google_weathernext3_ensemble_mean": 0.10,
    "dwd_icon_seamless_eps":             0.20,
    "ncep_gefs_seamless":                0.20,
}

VAR_WEIGHTS = {
    v: dict(MODEL_WEIGHTS)
    for v in (
        "precipitation_sum", "temperature_2m_max", "temperature_2m_min",
        "windgusts_10m_max", "windspeed_10m_max", "cape_mean",
        "dewpoint_2m_mean", "vapour_pressure_deficit_max",
        "et0_fao_evapotranspiration",
    )
}

import functools
print = functools.partial(print, flush=True)
warnings.filterwarnings("ignore")

RUN_DATE_STR = datetime.now().strftime("%Y-%m-%d")
RUN_TIMESTAMP = datetime.now().strftime("%d %b %Y  %H:%M IST")
# Separate namespace: v20/v19.x products are never overwritten by v21.
OUT_DIR = f"forecasts_v21_{RUN_DATE_STR}"
CACHE_FILE = f"api_cache_v21_{RUN_DATE_STR}.json"
STAGING_CACHE_FILE = f"api_cache_v21_staging_{RUN_DATE_STR}.json"
RUN_MANIFEST_FILE = f"run_manifest_v21_{RUN_DATE_STR}.json"
CACHE_SCHEMA_VERSION = "21.1"
os.makedirs(OUT_DIR, exist_ok=True)

# Day 0 is a partial local day. Keep it for continuity but label it in the report.
forecast_days = [datetime.now() + timedelta(days=d) for d in range(0, 8)]

ENSEMBLE_MODELS = {
    "ecmwf_ifs025_ensemble":             "ECMWF IFS ENS",
    "ecmwf_aifs025_ensemble":            "ECMWF AIFS ENS",
    "google_weathernext2_ensemble":      "WeatherNext 2",
    "google_weathernext3_ensemble_mean": "WeatherNext 3",
    "dwd_icon_seamless_eps":             "ICON EPS",
    "ncep_gefs_seamless":                "GEFS",
}
# WeatherNext 3 has no individual members on Open-Meteo (mean + percentiles
# only), so it contributes to the daily consensus but never to member-based
# exceedance probabilities.
MEAN_ONLY_MODELS = {"google_weathernext3_ensemble_mean"}
# Provider policy: keep both WeatherNext models on Open-Meteo for now. Direct
# Google WN3 (GCS Zarr / BigQuery / Earth Engine) is not enabled; when a
# provider opens up, only the fetch adapter and this switch need to change.
WN3_SOURCE = "open-meteo"      # "open-meteo" | "google-gcs" (future)
WN2_SOURCE = "open-meteo"      # "open-meteo" | "google-gcs" (future)
# Google has silently retired models before (GraphCast -> WeatherNext 2). WN2
# is therefore a BONUS member source, not a required one: if Open-Meteo drops
# it, the pipeline continues on IFS/AIFS/ICON/GEFS + WN3 and still caches a
# complete run. Optional models are fetched LAST so they are the first to be
# sacrificed if the hourly quota is tight.
OPTIONAL_MODELS = {"google_weathernext2_ensemble"}
# Fetch order: required models first (GEFS early, it is the historically fragile
# one), optional WeatherNext 2 last.
FETCH_ORDER = (
    "google_weathernext3_ensemble_mean",
    "ncep_gefs_seamless",
    "dwd_icon_seamless_eps",
    "ecmwf_aifs025_ensemble",
    "ecmwf_ifs025_ensemble",
    "google_weathernext2_ensemble",
)
# Expected member counts, used only to estimate the next call's quota cost.
MEMBER_GUESS = {
    "ecmwf_ifs025_ensemble":         51,
    "ecmwf_aifs025_ensemble":        51,
    "google_weathernext2_ensemble":  64,
    "dwd_icon_seamless_eps":         40,
    "ncep_gefs_seamless":            31,
}
# Rewritten at runtime from what was actually blended (see set_model_label).
MODEL_LABEL_STR = " · ".join(ENSEMBLE_MODELS.values())
RUN_NOTES = []   # degraded-run disclosures appended to every footer


def note_once(msg):
    if msg not in RUN_NOTES:
        RUN_NOTES.append(msg)
        log.warning(f"  ⚠ {msg}")

DAILY_VARS = [
    "temperature_2m_max", "temperature_2m_min", "windspeed_10m_max",
    "windgusts_10m_max", "precipitation_sum", "cape_mean",
    "dewpoint_2m_mean", "vapour_pressure_deficit_max",
    "winddirection_10m_dominant", "et0_fao_evapotranspiration"
]

# ── Quota-aware two-tier fetch ───────────────────────────────────────────────
# Open-Meteo charges ensemble member calls as:
#     locations × variables × members / 10
# A fresh v21.0 run (4 member variables × 5 models) cost ~6,900 weighted calls,
# well over the free tier's 5,000/hour. That is the real reason GEFS, always
# fetched last, was consistently dropped. v21.1 fetches full members only for
# the two headline probability variables (rain, Tmax) plus GEFS gusts, cutting
# a fresh run to ~4,450 calls. Everything else comes from the flat-rate
# Ensemble Mean API (charged per location × model × variable / 10).
CORE_MEMBER_VARS = ("precipitation_sum", "temperature_2m_max")
# Members are stored only for variables that actually drive a probability map.
FULL_MEMBER_VARS = CORE_MEMBER_VARS + ("windgusts_10m_max",)
DETAIL_VARS = tuple(v for v in DAILY_VARS if v not in CORE_MEMBER_VARS)

MODEL_ENSEMBLE_VARS = {
    "ecmwf_ifs025_ensemble":             list(CORE_MEMBER_VARS),
    "ecmwf_aifs025_ensemble":            list(CORE_MEMBER_VARS),
    "google_weathernext2_ensemble":      list(CORE_MEMBER_VARS),
    "dwd_icon_seamless_eps":             list(CORE_MEMBER_VARS),
    # GEFS is the only model whose gust members we can afford within the hourly
    # budget; this keeps the gust-probability product real (not fabricated).
    "ncep_gefs_seamless":                list(CORE_MEMBER_VARS) + ["windgusts_10m_max"],
    "google_weathernext3_ensemble_mean": [],   # mean-only: no member arrays
}

# Daily means for non-distribution variables (no member multiplier).
ENSEMBLE_MEAN_MODELS = {
    "ecmwf_ifs025_ensemble":             "ecmwf_ifs025_ensemble_mean",
    "ecmwf_aifs025_ensemble":            "ecmwf_aifs025_ensemble_mean",
    "google_weathernext2_ensemble":      "google_weathernext2_ensemble_mean",
    "google_weathernext3_ensemble_mean": "google_weathernext3_ensemble_mean",
    "dwd_icon_seamless_eps":             "dwd_icon_eps_ensemble_mean_seamless",
    "ncep_gefs_seamless":                "ncep_gefs_ensemble_mean_seamless",
}
# Detail lists are per-model because upstream models do not expose the same
# variables (e.g. AIFS/ICON/WN2 have no gust or CAPE).
_DETAIL_NO_GUST = [v for v in DETAIL_VARS if v != "windgusts_10m_max"]
_DETAIL_NO_CAPE_GUST = [v for v in DETAIL_VARS
                        if v not in ("cape_mean", "windgusts_10m_max")]
# WeatherNext 3 is mean-only, so it needs every daily variable it supports.
_ALL_NO_CAPE_GUST = [v for v in DAILY_VARS
                     if v not in ("cape_mean", "windgusts_10m_max")]

MODEL_DETAIL_VARS = {
    "ecmwf_ifs025_ensemble":             list(DETAIL_VARS),
    "ecmwf_aifs025_ensemble":            _DETAIL_NO_CAPE_GUST,
    "google_weathernext2_ensemble":      ["temperature_2m_min", "windspeed_10m_max",
                                          "winddirection_10m_dominant"],
    "google_weathernext3_ensemble_mean": _ALL_NO_CAPE_GUST,
    "dwd_icon_seamless_eps":             _DETAIL_NO_CAPE_GUST,
    "ncep_gefs_seamless":                _DETAIL_NO_GUST,
}

# Rain probability thresholds (mm/day) used by the new probability maps.
PRECIP_PROB_THRESHOLDS_MM = (1.0, 5.0, 10.0, 35.0, 100.0)
PRECIP_PROB_THRESHOLD_MM = 1.0          # legacy column kept for compatibility
HEAT_PROB_THRESHOLD_C = 38.0
GUST_PROB_THRESHOLD_KMH = 60.0

ENSEMBLE_URL = "https://ensemble-api.open-meteo.com/v1/ensemble"
FORECAST_URL = "https://api.open-meteo.com/v1/forecast"
# Every model comes from the ensemble API. Mean-only models (WeatherNext 3) are
# not required to return members; optional member models (WeatherNext 2) are
# allowed to disappear entirely without degrading the run.
MEMBER_REQUIRED_MODELS = set(ENSEMBLE_MODELS) - MEAN_ONLY_MODELS - OPTIONAL_MODELS

# Cheap hourly wind still comes from the deterministic endpoint, using legacy aliases.
WIND_MODELS = ("ecmwf_ifs025_ensemble", "dwd_icon_seamless_eps", "ncep_gefs_seamless")
WIND_FORECAST_ALIAS = {
    "ecmwf_ifs025_ensemble": "ecmwf_ifs025",
    "dwd_icon_seamless_eps": "icon_global",
    "ncep_gefs_seamless": "gfs_seamless",
}

# Matches both single-model responses (var_memberNN) and multi-model responses
# (var_memberNN_modelkey).
_MEMBER_RE = re.compile(r"^(?P<var>.+?)_member(?P<idx>\d+)(?:_(?P<model>[a-z0-9_]+))?$")


def set_model_label(models_used, member_counts, det_only=(), mean_only=()):
    """Reflect the models actually blended in this run, with real member counts."""
    global MODEL_LABEL_STR
    parts = []
    for mk in ENSEMBLE_MODELS:
        if mk not in models_used:
            continue
        n = member_counts.get(mk, 0)
        if mk in mean_only:
            tag = "mean"
        elif n and mk not in det_only:
            tag = f"{n} mem"
        else:
            tag = "det"
        parts.append(f"{ENSEMBLE_MODELS[mk]} ({tag})")
    MODEL_LABEL_STR = " · ".join(parts) if parts else "no model data"

# ── 2. HTTP SESSION ───────────────────────────────────────────────────────────
def make_session():
    s = requests.Session()
    s.headers.update({"User-Agent": "MUGIL-Ensemble-Pipeline/21.1 (research; non-commercial)"})
    retry_codes = list((500, 502, 503, 504))   # 429 is handled explicitly (needs ~60 s waits)
    retry = Retry(total=3, backoff_factor=0.5, status_forcelist=retry_codes)
    s.mount("https://", HTTPAdapter(max_retries=retry))
    return s

SESSION = make_session()

# ── 3. LOCATIONS & ANCHORS ────────────────────────────────────────────────────
locations = {
    "Kodaikanal":       (10.2381, 77.4892), "Ooty":          (11.4100, 76.6950),
    "Valparai":         (10.3276, 76.9554), "Yercaud":       (11.7750, 78.2017),
    "Meghamalai":       ( 9.5852, 77.4124), "Kolli Hills":   (11.2485, 78.3385),
    "Javadhu Hills":    (12.5933, 78.8953), "Sirumalai":     (10.2115, 77.9945),
    "Chennai":          (13.0827, 80.2707), "Pondicherry":   (11.9416, 79.8083),
    "Cuddalore":        (11.7480, 79.7714), "Nagapattinam":  (10.7672, 79.8444),
    "Thoothukudi":      ( 8.7139, 78.1348), "Kanyakumari":   ( 8.0883, 77.5385),
    "Vaithiyampettai":  (11.2076, 79.6229), "Velankanni":    (10.6823, 79.8488),
    "Ramanathapuram":   ( 9.3678, 78.8305), "Madurai":       ( 9.9252, 78.1198),
    "Coimbatore":       (11.0168, 76.9558), "Salem":         (11.6643, 78.1460),
    "Tiruchirappalli":  (10.7905, 78.7047), "Tirunelveli":   ( 8.7139, 77.7567),
    "Pollachi":         (10.6580, 77.0102), "Karur":         (10.9601, 78.0766),
    "Erode":            (11.3410, 77.7172), "Vellore":       (12.9165, 79.1325),
    "Gudiyatham":       (12.9474, 78.8712), "Dharmapuri":    (12.1273, 78.1582),
    "Thanjavur":        (10.7870, 79.1378), "Dindigul":      (10.3673, 77.9803),
    "Theni":            (10.0104, 77.4768), "Hosur":         (12.7409, 77.8253),
    "Attibele-Hosur":   (12.7820, 77.7810),
    "Villupuram":       (11.9459, 79.4974), "Kanchipuram":   (12.8461, 79.7119),
    "Virudhachalam":    (11.5067, 79.0253), "Kamudhi":       ( 9.4042, 78.3635),
    "Thiruvannamalai":  (12.2404, 79.0772), "Mimisal":       ( 9.9239, 79.1468),
    "Kovilpatti":       ( 9.1626, 77.8273), "Kallakurichi":  (11.7438, 78.9413),
    "Thiruvananthapuram":(8.4855, 76.9492), "Kochi":         ( 9.9312, 76.2673),
    "Munnar":           (10.0889, 77.0595), "Idukki":        ( 9.8500, 76.9700),
    "Wayanad":          (11.6854, 76.1320), "Kozhikode":     (11.2588, 75.7804),
    "Bengaluru":        (12.9716, 77.5946), "Mysuru":        (12.2958, 76.6394),
    "Mangaluru":        (12.9141, 74.8560), "Agumbe":        (13.5076, 75.0955),
    "Madikeri":         (12.4244, 75.7382), "Chikmagalur":   (13.3161, 75.7720),
    "Tirupati":         (13.6288, 79.4192), "Nellore":       (14.4426, 79.9865),
    "Kadapa":           (14.4673, 78.8242), "Anantapur":     (14.6819, 77.6006),
    "Horsley Hills":    (13.6500, 78.4000), "Thrissur":      (10.5276, 76.2144),
    "Palakkad":         (10.7867, 76.6548), "Alappuzha":     ( 9.4981, 76.3388),
    "Kollam":           ( 8.8932, 76.6141), "Kasaragod":     (12.4996, 74.9869),
    "Kannur":           (11.8745, 75.3704), "Malappuram":    (11.0510, 76.0711),
    "Tenkasi":          ( 8.9597, 77.3152), "Sivakasi":      ( 9.4530, 77.7974),
    "Kumbakonam":       (10.9602, 79.3845), "Chidambaram":   (11.3990, 79.6935),
    "Pudukkottai":      (10.3797, 78.8201), "Namakkal":      (11.2189, 78.1674),
    "Tiruvallur":       (13.1431, 79.9079), "Ranipet":       (12.9226, 79.3326),
    "Perambalur":       (11.2342, 78.8808), "Ariyalur":      (11.1434, 79.0761),
    "Shivamogga":       (13.9299, 75.5681), "Hassan":        (13.0068, 76.1004),
    "Udupi":            (13.3409, 74.7421), "Tumkur":        (13.3392, 77.1010),
}

# Special focus points requested for high-detail anomaly and confidence monitoring
ANCHOR_POINTS = ["Gudiyatham", "Madurai", "Vaithiyampettai", "Attibele-Hosur"]

# 4 Core South India meteorological operational regions
CORE_REGIONS = {
    "North TN & Chennai": [
        "Chennai", "Kanchipuram", "Tiruvallur", "Ranipet", "Vellore", "Gudiyatham",
        "Cuddalore", "Villupuram", "Thiruvannamalai"
    ],
    "Delta & Central TN": [
        "Tiruchirappalli", "Thanjavur", "Vaithiyampettai", "Kumbakonam", "Nagapattinam",
        "Velankanni", "Chidambaram", "Pudukkottai", "Perambalur", "Ariyalur", "Karur"
    ],
    "South TN": [
        "Madurai", "Dindigul", "Sivakasi", "Kovilpatti", "Tirunelveli", "Tenkasi",
        "Thoothukudi", "Ramanathapuram", "Kamudhi", "Mimisal", "Kanyakumari", "Sirumalai", "Meghamalai"
    ],
    "Western Ghats & Kongu": [
        "Coimbatore", "Pollachi", "Tiruppur", "Erode", "Salem", "Namakkal", "Dharmapuri",
        "Ooty", "Kodaikanal", "Valparai", "Yercaud", "Kolli Hills", "Attibele-Hosur", "Hosur"
    ]
}

topo_anchors = [
    (10.1667, 77.0667, 2695), (11.4000, 76.7333, 2637),
    (13.3833, 75.7167, 1930), ( 8.6167, 77.2500, 1868),
    (13.6833, 79.3500,  970), (12.5700, 78.6300, 1110),
    ( 8.2, 77.0, 0), ( 8.5, 76.9, 0), ( 9.0, 76.5, 0), ( 9.5, 76.3, 0),
    (10.0, 76.2, 0), (10.5, 75.9, 0), (11.0, 75.8, 0), (11.5, 75.4, 0),
    (12.0, 75.2, 0), (12.5, 74.9, 0), (13.0, 74.7, 0), (13.5, 74.6, 0),
    (14.0, 74.4, 0), (13.0, 80.3, 0), (12.0, 79.9, 0), (11.0, 79.8, 0),
    (10.0, 79.3, 0), ( 9.0, 78.5, 0),
]

def get_elevations(coords_list, batch_size=10):
    result = [0.0] * len(coords_list)
    for start in range(0, len(coords_list), batch_size):
        chunk = coords_list[start:start + batch_size]
        try:
            lats = ",".join(str(lat_val) for lat_val, lon_val in chunk)
            lons = ",".join(str(lon_val) for lat_val, lon_val in chunk)
            resp = SESSION.get(
                f"https://api.open-meteo.com/v1/elevation?latitude={lats}&longitude={lons}",
                timeout=15
            ).json()
            for k, v in enumerate(resp.get("elevation", [])):
                result[start + k] = float(v) if v is not None else 0.0
        except Exception as e:
            log.warning(f"  Elevation fetch failed for chunk starting at {start}: {e}")
        time.sleep(0.05)
    return result

# ── 4. BATCHED FORECAST FETCHING & CACHING ────────────────────────────────────
# Open-Meteo accepts many coordinate pairs per request. v21.1 uses one batched
# member call per model, one cheap mean call per model, and ONE combined hourly
# wind call. Costs follow the server's own X-RateLimit headers, so the run waits
# for the minutely bucket instead of guessing with fixed sleeps.

_LAST_CALL = [0.0]
_RATE = {"remaining": None, "reset": None, "limit": None}


def _note_rate_headers(r):
    """Remember the server's minutely bucket so the next call can wait for it."""
    try:
        if r.headers.get("X-RateLimit-Remaining") is not None:
            _RATE["remaining"] = float(r.headers["X-RateLimit-Remaining"])
        if r.headers.get("X-RateLimit-Reset") is not None:
            _RATE["reset"] = float(r.headers["X-RateLimit-Reset"])
        if r.headers.get("X-RateLimit-Limit") is not None:
            _RATE["limit"] = float(r.headers["X-RateLimit-Limit"])
    except (TypeError, ValueError):
        pass


def _wait_for_minutely(est_cost, label=""):
    """Sleep until the minutely bucket resets when the next call will not fit."""
    rem, reset = _RATE["remaining"], _RATE["reset"]
    if rem is None or reset is None:
        return
    now = time.time()
    if now < reset and rem < max(float(est_cost), 0.0):
        wait = max(1.0, reset - now + 1.0)
        log.info(f"    ⏳ {label or 'quota'}: minutely bucket spent "
                 f"(remaining {rem:.1f}, next ~{est_cost:.1f}); waiting {wait:.0f}s")
        time.sleep(wait)


def _pace(min_gap=8.0):
    """Light inter-call gap; the server bucket is honoured in _wait_for_minutely."""
    now = time.time()
    gap = now - _LAST_CALL[0]
    if gap < min_gap:
        time.sleep(min_gap - gap)
    _LAST_CALL[0] = time.time()


def _post_json(url, payload, label, tries=4, first_wait=30, est_cost=0.0):
    """POST with header-aware pacing and a 429 backoff that knows the reason."""
    wait = first_wait
    for _attempt in range(tries):
        _wait_for_minutely(est_cost, label)
        _pace()
        try:
            r = SESSION.post(url, data=payload, timeout=180)
        except Exception as exc:
            log.warning(f"    {label}: network error ({exc}); retrying in {wait}s")
            time.sleep(wait)
            wait = min(wait * 2, 240)
            continue
        _note_rate_headers(r)
        if r.status_code == 429:
            reason = ""
            try:
                reason = r.json().get("reason", "")
            except Exception:
                reason = r.text[:120]
            if "Hourly" in reason or "Daily" in reason:
                log.error(f"    {label}: HTTP 429 ({reason}) — hourly quota exhausted; "
                          f"rerun after the hour to resume from the staging cache")
                note_once("hourly Open-Meteo quota exhausted — rerun after the hour "
                          "(completed models are already in the staging cache)")
                return None
            sleep_sec = 65 if "Minutely" in reason else wait
            log.warning(f"    {label}: HTTP 429 ({reason or 'rate limit'}); retrying in {sleep_sec}s")
            time.sleep(sleep_sec)
            wait = min(wait * 2, 240)
            continue
        if r.status_code in (500, 502, 503, 504):
            # urllib3 does not retry POST by default, so do it here explicitly.
            log.warning(f"    {label}: HTTP {r.status_code} (transient); retrying in {wait}s")
            time.sleep(wait)
            wait = min(wait * 2, 240)
            continue
        if r.status_code != 200:
            log.warning(f"    {label}: HTTP {r.status_code} — {r.text[:160]}")
            return None
        try:
            return r.json()
        except Exception as exc:
            log.warning(f"    {label}: unreadable JSON ({exc})")
            return None
    log.error(f"    {label}: gave up after {tries} attempts (rate limited)")
    return None


def _multi_payload(coords, days=8, elevations=None, **extra):
    """Request body for a multi-location call. Order is preserved by index."""
    payload = {
        "latitude": ",".join(f"{lat_val:.4f}" for lat_val, _ in coords),
        "longitude": ",".join(f"{lon_val:.4f}" for _, lon_val in coords),
        "timezone": "auto",
        "forecast_days": days,
    }
    # v20: pass the station elevation explicitly. Otherwise Open-Meteo uses its
    # 90 m DEM grid-cell selection, which is wrong for hill stations.
    if elevations is not None and len(elevations) == len(coords):
        payload["elevation"] = ",".join(f"{float(e):.1f}" for e in elevations)
    payload.update(extra)
    return payload


def _as_locations(js, expected, label):
    """Normalise a 1-or-N location response. Never silently misalign."""
    if js is None:
        return None
    if isinstance(js, dict) and js.get("error"):
        log.warning(f"    {label}: API error — {js.get('reason', js)}")
        return None
    arr = js if isinstance(js, list) else [js]
    if len(arr) != expected:
        log.error(f"    {label}: expected {expected} locations, got {len(arr)} — skipping")
        return None
    return arr


def _stat_from_values(vals):
    """Mean / p10 / p90 / member-count from one model's members for one day."""
    if not vals:
        return None
    arr = np.asarray(vals, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return None
    return {
        "mean": float(arr.mean()),
        "p10": float(np.percentile(arr, 10)),
        "p90": float(np.percentile(arr, 90)),
        "n": int(arr.size),
    }


def _daily_stats(daily, store_members=True):
    """{date: {var: stat}} from one location's daily block.

    v20 fix: the un-suffixed series is the CONTROL member, not the ensemble
    mean. It is now included as member 0 alongside member01..NN.
    Mean-only responses (the Ensemble Mean API, WeatherNext 3) pass
    store_members=False so a single mean can never masquerade as a member.
    """
    times = daily.get("time") or []
    member_keys = {}
    for key in daily:
        m = _MEMBER_RE.match(key)
        if m:
            member_keys.setdefault(m.group("var"), []).append((int(m.group("idx")), key))
    for keys in member_keys.values():
        keys.sort()

    def values_for(var, i):
        vals = []
        # Control run (un-suffixed column).
        col = daily.get(var)
        if col is not None and i < len(col) and col[i] is not None:
            try:
                vals.append(float(col[i]))
            except (TypeError, ValueError):
                pass
        # Perturbed members.
        for _idx, key in member_keys.get(var, ()):
            mcol = daily.get(key)
            if mcol is None or i >= len(mcol) or mcol[i] is None:
                continue
            try:
                vals.append(float(mcol[i]))
            except (TypeError, ValueError):
                pass
        return vals

    out = {}
    for i, dt in enumerate(times):
        row = {}
        for var in DAILY_VARS:
            vals = values_for(var, i)
            stat = _stat_from_values(vals)
            if stat is None:
                # Variable entirely unavailable for this model/day.
                continue
            if store_members and var in FULL_MEMBER_VARS and vals:
                stat["members"] = [round(x, 2) for x in vals]
            row[var] = stat
        if row:
            out[dt] = row
    return out


def _hourly_daily_wind(hourly):
    """{date: {u,v,speed,n_hours}} — vector-averaged daily mean, km/h.

    Averaging u and v (not speed and direction) is what keeps opposing
    directions from cancelling into a bogus 10 km/h "mean" vector, and it makes
    the daily wind a real mean rather than v19.4's windspeed_max x 0.50.
    """
    times = hourly.get("time") or []
    spd = hourly.get("wind_speed_10m") or []
    wdir = hourly.get("wind_direction_10m") or []
    acc = {}
    for i, ts in enumerate(times):
        if i >= len(spd) or i >= len(wdir):
            break
        s, d = spd[i], wdir[i]
        if s is None or d is None:
            continue
        u = -float(s) * math.sin(math.radians(float(d)))
        v = -float(s) * math.cos(math.radians(float(d)))
        a = acc.setdefault(ts.split("T")[0], [0.0, 0.0, 0.0, 0])
        a[0] += u
        a[1] += v
        a[2] += float(s)
        a[3] += 1
    return {
        dt: {"u": a[0] / a[3], "v": a[1] / a[3], "speed": a[2] / a[3], "n_hours": a[3]}
        for dt, a in acc.items() if a[3]
    }


def _needs_supplement(bundle, cities, model_key):
    """Variables this model has no value for anywhere (e.g. ICON CAPE/gusts)."""
    seen = set()
    for city in cities:
        for day in bundle[city].values():
            entry = day.get(model_key)
            if entry:
                seen.update(entry["vars"])
    return [v for v in DAILY_VARS if v not in seen]


def fetch_all_models(locs, elevations=None):
    """Fetch every model once for the whole domain. Returns (data, meta).

    v21.1 quota-safe fetch: full member arrays only for the two headline
    probability variables (plus GEFS gusts), daily means for everything else,
    and ONE combined hourly-wind call. The server's X-RateLimit headers are
    honoured so the minutely bucket is never tripped blindly.
    """
    cities = list(locs)
    coords = list(locs.values())
    target_dates = [d.strftime("%Y-%m-%d") for d in forecast_days]
    bundle = {c: {} for c in cities}
    member_counts, det_only, wind_models = {}, set(), set()
    pending_wind = {}          # models that still need the combined wind call

    staging = {}
    if os.path.exists(STAGING_CACHE_FILE):
        try:
            with open(STAGING_CACHE_FILE, "r", encoding="utf-8") as sf:
                staging = json.load(sf)
        except Exception as e:
            log.debug(f"Staging cache unreadable: {e}")

    def stage_model(mk, n_mem, wind_ok, mean_only=False):
        mk_bundle = {
            c: {dt: bundle[c][dt][mk] for dt in bundle[c] if mk in bundle[c][dt]}
            for c in cities
        }
        staging[mk] = {
            "data": mk_bundle,
            "member_count": n_mem,
            "wind": bool(wind_ok),
            "mean_only": bool(mean_only),
        }
        try:
            with open(STAGING_CACHE_FILE, "w", encoding="utf-8") as sf:
                json.dump(_json_safe(staging), sf)
        except Exception as se:
            log.debug(f"Failed writing staging cache: {se}")

    def load_staged(mk, entry):
        s_data = entry.get("data", {})
        for c, days in s_data.items():
            if c in bundle:
                for dt, m_entry in days.items():
                    bundle[c].setdefault(dt, {})[mk] = m_entry

    for mk in FETCH_ORDER:
        name = ENSEMBLE_MODELS[mk]
        is_mean_only = mk in MEAN_ONLY_MODELS

        # ── resume from today's staging cache ───────────────────────────────
        st = staging.get(mk)
        if st and st.get("data") and (is_mean_only or st.get("member_count", 0) > 0):
            load_staged(mk, st)
            member_counts[mk] = st.get("member_count", 0)
            if is_mean_only:
                log.info(f"  📦 {name}: loaded from today's staging cache (mean-only)")
                continue
            if st.get("wind"):
                wind_models.add(mk)
            elif mk in WIND_MODELS:
                pending_wind[mk] = True
            log.info(f"  📦 {name}: loaded from today's staging cache "
                     f"({member_counts[mk]} members)")
            continue

        # ── mean-only models (WeatherNext 3) ─────────────────────────────────
        if is_mean_only:
            dvars = MODEL_DETAIL_VARS.get(mk, list(DAILY_VARS))
            dlabel = f"{name} daily means"
            log.info(f"  ◇ {name}: mean-only daily, {len(cities)} locations, 1 request")
            dresp = _as_locations(
                _post_json(ENSEMBLE_URL, _multi_payload(
                    coords, days=len(target_dates), elevations=elevations,
                    daily=",".join(dvars), models=ENSEMBLE_MEAN_MODELS[mk]), dlabel,
                    est_cost=len(cities) * len(dvars) / 10.0),
                len(cities), dlabel)
            got = False
            if dresp is not None:
                for city, loc in zip(cities, dresp):
                    if not isinstance(loc, dict) or "daily" not in loc:
                        continue
                    for dt, row in _daily_stats(loc["daily"], store_members=False).items():
                        if dt in target_dates:
                            bundle[city].setdefault(dt, {})[mk] = {"vars": row}
                            got = True
            member_counts[mk] = 0
            if not got:
                log.error(f"    ✘ {name}: no daily means returned — model dropped")
                note_once(f"{name} (mean-only) unavailable")
                continue
            log.info(f"    ✓ {name}: daily means for {len(dvars)} variables (mean-only)")
            stage_model(mk, 0, False, mean_only=True)
            continue

        # ── member call ──────────────────────────────────────────────────────
        log.info(f"  ◇ {name}: native ensemble daily, {len(cities)} locations, 1 request")
        evars = MODEL_ENSEMBLE_VARS.get(mk, list(CORE_MEMBER_VARS))
        est = len(cities) * len(evars) * MEMBER_GUESS.get(mk, 50) / 10.0
        resp = _as_locations(
            _post_json(ENSEMBLE_URL, _multi_payload(
                coords, days=len(target_dates), elevations=elevations,
                daily=",".join(evars), models=mk), f"{name} daily", est_cost=est),
            len(cities), f"{name} daily")

        n_mem = 0
        if resp is not None:
            for city, loc in zip(cities, resp):
                if not isinstance(loc, dict) or "daily" not in loc:
                    continue
                for dt, row in _daily_stats(loc["daily"]).items():
                    if dt in target_dates:
                        bundle[city].setdefault(dt, {})[mk] = {"vars": row}
                        n_mem = max(n_mem, max((s.get("n", 0) for s in row.values()), default=0))

        member_counts[mk] = n_mem
        if n_mem == 0:
            det_only.add(mk)
            if mk in OPTIONAL_MODELS:
                log.warning(f"    ⚠ {name}: no members returned — optional model skipped")
                note_once(f"{name} unavailable (optional; continuing without it)")
            else:
                log.error(f"    ✘ {name}: no ensemble members returned — model dropped")
                note_once(f"{name} dropped (no ensemble members)")
            continue
        log.info(f"    ✓ {name}: {n_mem} members (control + perturbed)")

        # ── non-distribution daily means (cheap: no member multiplier) ───────
        dvars = MODEL_DETAIL_VARS.get(mk, [])
        if dvars:
            dlabel = f"{name} daily means"
            dresp = None
            dmean_model = ENSEMBLE_MEAN_MODELS.get(mk)
            if dmean_model:
                dresp = _as_locations(
                    _post_json(ENSEMBLE_URL, _multi_payload(
                        coords, days=len(target_dates), elevations=elevations,
                        daily=",".join(dvars), models=dmean_model), dlabel,
                        est_cost=len(cities) * len(dvars) / 10.0),
                    len(cities), dlabel)
            alias = WIND_FORECAST_ALIAS.get(mk)
            if dresp is None and alias:
                # Deterministic fallback for detail diagnostics only.
                dresp = _as_locations(
                    _post_json(FORECAST_URL, _multi_payload(
                        coords, days=len(target_dates), elevations=elevations,
                        daily=",".join(dvars), models=alias),
                        f"{dlabel} fallback", est_cost=len(cities)),
                    len(cities), f"{dlabel} fallback")
            if dresp is not None:
                for city, loc in zip(cities, dresp):
                    if not isinstance(loc, dict) or "daily" not in loc:
                        continue
                    for dt, row in _daily_stats(loc["daily"], store_members=False).items():
                        if dt not in target_dates:
                            continue
                        entry = bundle[city].setdefault(dt, {}).setdefault(mk, {"vars": {}})
                        for var, st_row in row.items():
                            entry["vars"].setdefault(var, st_row)   # core members win
                log.info(f"    ✓ {name}: daily means for {len(dvars)} detail variables")
            else:
                note_once(f"{name}: detail variables unavailable (products using them may be blank)")

        # ── wind is fetched once, for every pending model, after this loop ───
        if mk in WIND_MODELS:
            pending_wind[mk] = True
        stage_model(mk, n_mem, False)

    # ── one combined hourly-wind call → daily-mean vectors ───────────────────
    wind_jobs = [(mk, WIND_FORECAST_ALIAS[mk]) for mk in FETCH_ORDER
                 if mk in pending_wind and mk in WIND_FORECAST_ALIAS]
    if wind_jobs:
        wlabel = "combined hourly wind"
        wresp = _as_locations(
            _post_json(FORECAST_URL, _multi_payload(
                coords, days=len(target_dates), elevations=elevations,
                hourly="wind_speed_10m,wind_direction_10m",
                models=",".join(alias for _, alias in wind_jobs)), wlabel,
                est_cost=len(cities)),
            len(cities), wlabel)
        got_by = {mk: False for mk, _ in wind_jobs}
        if wresp is not None:
            for city, loc in zip(cities, wresp):
                hourly = loc.get("hourly") if isinstance(loc, dict) else None
                if not hourly:
                    continue
                for mk, alias in wind_jobs:
                    sub = {"time": hourly.get("time") or []}
                    for var in ("wind_speed_10m", "wind_direction_10m"):
                        key = f"{var}_{alias}"
                        if key in hourly:
                            sub[var] = hourly[key]
                        elif len(wind_jobs) == 1 and var in hourly:
                            # Single-model responses use un-suffixed keys.
                            sub[var] = hourly[var]
                    for dt, w in _hourly_daily_wind(sub).items():
                        if dt not in target_dates:
                            continue
                        entry = bundle[city].setdefault(dt, {}).setdefault(mk, {"vars": {}})
                        entry["wind"] = w
                        got_by[mk] = True
        for mk, _alias in wind_jobs:
            name = ENSEMBLE_MODELS[mk]
            if got_by[mk]:
                wind_models.add(mk)
            else:
                log.warning(f"    ⚠ {name}: no hourly wind — excluded from the vector wind field")
            # persist the wind result, including for models loaded from staging
            if mk in staging and staging[mk].get("data"):
                staging[mk]["wind"] = bool(got_by[mk])
                try:
                    with open(STAGING_CACHE_FILE, "w", encoding="utf-8") as sf:
                        json.dump(_json_safe(staging), sf)
                except Exception as se:
                    log.debug(f"Failed writing staging cache: {se}")

    # Drop model/day combinations that produced nothing at all.
    for city in cities:
        for dt in list(bundle[city]):
            if not bundle[city][dt]:
                del bundle[city][dt]

    meta = {
        "version": CACHE_SCHEMA_VERSION,
        "created": RUN_TIMESTAMP,
        "member_counts": member_counts,
        "det_only": sorted(det_only),
        "wind_models": sorted(wind_models),
        "models": list(ENSEMBLE_MODELS),
        "coverage": _model_coverage(bundle, cities),
    }
    return bundle, meta


def _model_coverage(bundle, cities):
    """{model: [dates present at >=90% of cities]} — the model's real horizon.

    Needed because ICON's ensemble endpoint stops at +7 d while the others run
    to +10 d; a naive "all models on all days" cache check would therefore
    never pass and would refetch on every run.
    """
    counts = {}
    for city in cities:
        for dt, models in bundle[city].items():
            for mk in models:
                counts.setdefault(mk, Counter())[dt] += 1
    need = 0.9 * len(cities)
    return {mk: sorted(dt for dt, n in c.items() if n >= need) for mk, c in counts.items()}


def _json_safe(obj):
    """NaN/Inf -> None so the cache is valid JSON for any consumer (not just Python)."""
    if isinstance(obj, dict):
        return {k: _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, (np.floating, np.integer)):
        return _json_safe(obj.item())
    return obj


def _cache_is_usable(cached, locs, meta):
    if not isinstance(cached, dict) or meta.get("version") != CACHE_SCHEMA_VERSION:
        return False
    data = cached.get("data") or {}
    if set(data) != set(locs):
        return False
    coverage = meta.get("coverage") or {}
    if not coverage:
        return False
    configured = set(meta.get("models") or ENSEMBLE_MODELS)
    required = configured - OPTIONAL_MODELS
    missing_required = required - set(coverage)
    if missing_required:
        log.info(f"  Cache incomplete: missing model(s) "
                 f"{sorted(ENSEMBLE_MODELS.get(m, m) for m in missing_required)}")
        return False
    # A member model that produced no members is a degraded run:
    # the ensemble statistics would be partial.
    if any(m in meta.get("det_only", []) for m in MEMBER_REQUIRED_MODELS):
        return False
    # Every city must carry every REQUIRED model on every day that model covers,
    # and the whole domain must carry it on at least one day. Optional models
    # (WeatherNext 2) are never allowed to invalidate an otherwise good cache.
    for mk, dates in coverage.items():
        if mk in OPTIONAL_MODELS:
            continue
        for city, days in data.items():
            missing = [d for d in dates if mk not in (days.get(d) or {})]
            if missing:
                log.info(f"  Cache incomplete: {city}/{mk} missing {missing[:3]}")
                return False
    for city, days in data.items():
        if not days:
            return False
        for mk in coverage:
            if mk in OPTIONAL_MODELS:
                continue
            if not any(mk in (days.get(d) or {}) for d in days):
                log.info(f"  Cache incomplete: {city} has no {mk} at all")
                return False
    return True


def load_or_fetch(locs, elevations=None):
    """Return (data, meta). Only complete, schema-valid caches are reused."""
    if os.path.exists(CACHE_FILE):
        try:
            with open(CACHE_FILE, "r", encoding="utf-8") as f:
                cached = json.load(f)
            meta = cached.get("_meta", {})
            if _cache_is_usable(cached, locs, meta):
                log.info("  📦 Loading complete API data from local cache")
                return cached["data"], meta
            log.info("  ♻ Cache rejected (incomplete or old schema) — refetching")
        except Exception as exc:
            log.warning(f"  Cache unreadable ({exc}) — refetching")

    log.info("  🌐 Fetching all models in batched multi-location requests...")
    data, meta = fetch_all_models(locs, elevations=elevations)

    missing = [ENSEMBLE_MODELS[m] for m in MEMBER_REQUIRED_MODELS
               if m in meta["det_only"]]
    if missing:
        note_once("degraded: " + ", ".join(missing) + " returned no ensemble members")
    absent = [ENSEMBLE_MODELS[m] for m in ENSEMBLE_MODELS
              if m not in (meta.get("coverage") or {})
              and m not in meta.get("det_only", [])
              and m not in OPTIONAL_MODELS]
    if absent:
        note_once("degraded: " + ", ".join(absent) + " had no usable data")
    # Cache only a run in which every model covers every declared day at every city.
    complete = _cache_is_usable({"_meta": meta, "data": data}, locs, meta)
    if complete:
        with open(CACHE_FILE, "w", encoding="utf-8") as f:
            json.dump(_json_safe({"_meta": meta, "data": data}), f)
        log.info(f"  💾 Cache written → {CACHE_FILE}")
        if os.path.exists(STAGING_CACHE_FILE):
            try:
                os.remove(STAGING_CACHE_FILE)
            except Exception:
                pass
    else:
        # A degraded run must never be replayed as complete tomorrow.
        note_once("incomplete run — not cached; ensemble statistics may be partial")
    return data, meta

# ── 5. STATS & SCORING ────────────────────────────────────────────────────────
def _stat_ok(stat):
    return isinstance(stat, dict) and stat.get("mean") is not None


def _member_array(day_data, city, model, var):
    """Finite real member array for one model/city/day/variable (control included).

    v21: do NOT fabricate a pseudo-member from the mean when member arrays are
    unavailable. Probability products must be based on real ensemble members only.
    """
    st = (((day_data.get(city) or {}).get(model) or {}).get("vars") or {}).get(var) or {}
    # WeatherNext 3 is mean-only on Open-Meteo: never treat its single mean as
    # a member array, even if an older cache happens to carry a members key.
    if model in MEAN_ONLY_MODELS:
        return np.asarray([], dtype=float)
    mem = st.get("members")
    if not mem:
        if _stat_ok(st):
            note_once(f"{var}: missing member array for some model/city/day; excluded from probability products")
        return np.asarray([], dtype=float)
    arr = np.asarray(mem, dtype=float)
    return arr[np.isfinite(arr)]


def _equal_model_exceedance(day_data, city, var, models, threshold):
    """P(x > threshold) averaged across models, not across raw members.

    v21: models without real member arrays are excluded. If no model has real
    members for this city/variable/threshold, return NaN (no fabricated certainty).
    """
    probs = []
    missing = 0
    for m in models:
        arr = _member_array(day_data, city, m, var)
        if arr.size:
            probs.append(float(np.mean(arr > threshold)))
        else:
            missing += 1
    if not probs:
        note_once(f"{var}: no real member arrays available for probability > {threshold}")
        return np.nan
    if missing:
        note_once(f"{var}: excluded {missing} model(s) without real members from probability > {threshold}")
    return 100.0 * float(np.mean(probs))


def compute_outlier_penalized_stats(values_dict, var="precipitation_sum"):
    """
    Robust M-estimator using Median Absolute Deviation (MAD) & Tukey's Biweight.
    Automatically detects and exponentially penalizes rogue model spikes while maintaining consensus.
    values_dict: {model_key: mean_value}
    Returns:
      consensus (float), spread (float), convergence_pct (float), outliers (list of str)
    """
    if not values_dict:
        return np.nan, np.nan, np.nan, []

    models = list(values_dict.keys())
    vals = np.array([values_dict[m] for m in models], dtype=float)
    valid_mask = np.isfinite(vals)
    if not np.any(valid_mask):
        return np.nan, np.nan, np.nan, []

    models = [m for m, v in zip(models, valid_mask) if v]
    vals = vals[valid_mask]
    n = len(vals)

    med = float(np.median(vals))
    mad = float(np.median(np.abs(vals - med)))

    if var == "precipitation_sum":
        if np.all(vals <= 0.5):
            return 0.0, 0.0, 100.0, []
        scale = max(1.4826 * mad, 1.0)
    elif "temperature" in var or "apparent_temp" in var:
        scale = max(1.4826 * mad, 0.5)
    else:
        scale = max(1.4826 * mad, 1.0)

    u = (vals - med) / scale
    c = 3.5
    w = np.where(np.abs(u) <= c, (1.0 - (u / c)**2)**2, 0.0)

    w_sum = np.sum(w)
    if w_sum <= 1e-6:
        consensus = med
    else:
        consensus = float(np.sum(w * vals) / w_sum)

    if var == "precipitation_sum" and consensus < 0.5:
        consensus = 0.0

    outliers = []
    for m, val, wt in zip(models, vals, w):
        if wt < 0.25 and abs(val - med) > (2.0 if var == "precipitation_sum" else 1.5):
            m_name = ENSEMBLE_MODELS.get(m, m)
            outliers.append(f"{m_name}: {val:.1f} (med {med:.1f})")

    if var == "precipitation_sum":
        bins = np.digitize(vals, [1.0, 10.0, 35.0])
        counts = Counter(bins)
        dominant_count = max(counts.values()) if counts else n
        convergence_pct = float(100.0 * dominant_count / n)
    else:
        std_val = float(np.std(vals))
        ref_spread = 2.5 if "temperature" in var else 5.0
        convergence_pct = float(np.clip(100.0 * (1.0 - std_val / ref_spread), 0.0, 100.0))

    spread = float(np.percentile(vals, 75) - np.percentile(vals, 25)) if n >= 2 else 0.0
    return consensus, spread, convergence_pct, outliers


def _resolve_weights(var, models):
    """Renormalise the configured weights over the models actually available."""
    wmap = VAR_WEIGHTS.get(var, MODEL_WEIGHTS)
    ws = {m: float(wmap.get(m, MODEL_WEIGHTS.get(m, 0.20))) for m in models}
    total = sum(ws.values())
    if total <= 0:
        return {m: 1.0 / len(models) for m in models}
    return {m: w / total for m, w in ws.items()}


def _weighted_percentile(values, weights, q):
    """Pooled weighted quantile (the standard multi-model ensemble definition)."""
    vals = np.asarray(values, dtype=float)
    wts = np.asarray(weights, dtype=float)
    ok = np.isfinite(vals) & np.isfinite(wts) & (wts > 0)
    vals, wts = vals[ok], wts[ok]
    if vals.size == 0:
        return np.nan
    order = np.argsort(vals)
    vals, wts = vals[order], wts[order]
    cw = np.cumsum(wts)
    cw /= cw[-1]
    return float(np.interp(q / 100.0, cw, vals))


def _homogeneous_blend(getter, cities, min_frac=0.95):
    """Fix ONE model set for a variable across the whole domain for this day.

    v19.4 renormalised weights per station, so stations fed by 3 models and
    stations fed by 5 models entered the same RBF with different estimators —
    a genuine discontinuity in the interpolant's input, not a cosmetic issue.
    """
    present = {c: {m for m in ENSEMBLE_MODELS if getter(c, m) is not None} for c in cities}
    counts = Counter()
    for c in cities:
        counts.update(present[c])
    eligible = {m for m, k in counts.items() if k >= min_frac * len(cities)}
    if not eligible:
        return set(), []
    # Never thin a variable silently: say which model failed homogeneity.
    for m in ENSEMBLE_MODELS:
        if 0 < counts.get(m, 0) < min_frac * len(cities):
            log.debug(f"    {ENSEMBLE_MODELS[m]} excluded from a variable: "
                      f"only {counts[m]}/{len(cities)} stations")
    cities_ok = [c for c in cities if eligible <= present[c]]
    # RBFInterpolator needs >=4 points; on a tiny test domain that is the whole set.
    return eligible, (cities_ok if len(cities_ok) >= min(4, len(cities)) else [])


def compute_day_stats(day_data):
    """Blended statistics for every city, from a homogeneous model set per variable.

    ``day_data``: {city: {model: {"vars": {var: {mean,p10,p90,n,members}}, "wind": {...}}}
    """
    cities = [c for c in day_data if day_data[c]]
    stats = {c: {} for c in cities}
    used_models = set()
    ctx = {}   # var -> (model set, cities admitted) — reused for derived variables

    def value_getter(var):
        def get(city, model):
            entry = day_data[city].get(model) or {}
            if var in ("u_wind", "v_wind"):
                w = entry.get("wind")
                return None if not w else (w["u"] if var == "u_wind" else w["v"])
            st = entry.get("vars", {}).get(var)
            return st["mean"] if _stat_ok(st) else None
        return get

    for var in DAILY_VARS + ["u_wind", "v_wind"]:
        if var == "winddirection_10m_dominant":
            continue   # derived from the blended vector, never averaged as an angle

        getter = value_getter(var)
        models, cities_ok = _homogeneous_blend(getter, cities)
        if not models or not cities_ok:
            for c in cities:
                stats[c][var] = np.nan
                stats[c][var + "_spread"] = np.nan
                stats[c][var + "_nmodels"] = 0
            continue

        used_models |= models
        ctx[var] = (models, set(cities_ok))
        w = _resolve_weights(var, models)
        for c in cities:
            # Cities outside the homogeneous subset are excluded from this
            # variable entirely rather than entering the RBF with fewer models.
            if c not in cities_ok:
                stats[c][var] = np.nan
                stats[c][var + "_spread"] = np.nan
                stats[c][var + "_nmodels"] = 0
                continue
            available = {m: getter(c, m) for m in models if getter(c, m) is not None}
            stats[c][var + "_nmodels"] = len(available)
            if not available:
                stats[c][var] = np.nan
                stats[c][var + "_spread"] = np.nan
                continue
            ww = {m: w[m] for m in available}
            tot = sum(ww.values())
            if var == "temperature_2m_max":
                t_cons, t_spr, t_conv, t_out = compute_outlier_penalized_stats(available, "temperature_2m_max")
                stats[c]["temp_convergence"] = t_conv
                stats[c]["temp_outliers"] = t_out
                stats[c][var] = t_cons
            else:
                stats[c][var] = float(sum(available[m] * ww[m] for m in available) / tot)

            # Ensemble spread = member P90-P10, weighted across models.
            # (v19.4 stored max-min across models, i.e. model disagreement,
            #  and never used it. This is a real ensemble spread.)
            spreads, sw = [], []
            for m in available:
                st = day_data[c][m]["vars"].get(var) or {}
                if st.get("n", 0) > 0 and st.get("p90") is not None:
                    spreads.append(st["p90"] - st["p10"])
                    sw.append(ww[m])
            stats[c][var + "_spread"] = (
                float(np.average(spreads, weights=sw)) if spreads else np.nan)

    # ── wind vector + direction from the blended components ──────────────────
    if not any(np.isfinite(stats[c].get("u_wind") or np.nan) for c in cities):
        note_once("daily convergence unavailable (no hourly wind vectors)")
    for c in cities:
        u, v = stats[c].get("u_wind"), stats[c].get("v_wind")
        if u is not None and v is not None and np.isfinite(u) and np.isfinite(v):
            stats[c]["winddirection_10m_dominant"] = (
                math.degrees(math.atan2(-u, -v)) + 360) % 360
        else:
            stats[c]["u_wind"] = stats[c]["v_wind"] = np.nan
            stats[c]["winddirection_10m_dominant"] = np.nan

    # ── precipitation: outlier-penalized consensus & convergence ────────
    p_models, p_cities = _homogeneous_blend(value_getter("precipitation_sum"), cities)
    precip_stats = {}
    for c in p_cities:
        m_vals = {}
        all_members = []
        member_models = []
        for m in p_models:
            st = day_data[c][m]["vars"].get("precipitation_sum") or {}
            if _stat_ok(st):
                m_vals[m] = st["mean"]
                arr = _member_array(day_data, c, m, "precipitation_sum")
                if arr.size:
                    member_models.append(m)
                    all_members.extend(arr.tolist())

        if not m_vals:
            precip_stats[c] = (np.nan,) * 6 + ([], {})
            continue

        p_cons, p_spr, p_conv, p_out = compute_outlier_penalized_stats(m_vals, "precipitation_sum")

        arr = np.asarray(all_members, dtype=float)
        # v20: equal weight per MODEL, not per raw member.
        prob = _equal_model_exceedance(
            day_data, c, "precipitation_sum", member_models, PRECIP_PROB_THRESHOLD_MM)
        if p_cons == 0.0 and np.isfinite(prob) and prob < 20.0:
            prob = 0.0

        p90 = float(np.percentile(arr, 90)) if arr.size else p_cons
        pmax = float(np.max(arr)) if arr.size else p_cons
        probs = {
            f"precip_prob_{int(t)}mm": _equal_model_exceedance(
                day_data, c, "precipitation_sum", member_models, t)
            for t in PRECIP_PROB_THRESHOLDS_MM
        }
        precip_stats[c] = (p_cons, p90, pmax, prob, p_spr, p_conv, p_out, probs)

    for c in cities:
        p_cons, p90, pmax, prob, pspr, pconv, pout, probs = precip_stats.get(
            c, (np.nan,) * 7 + ({},))
        stats[c]["precipitation_sum"] = p_cons
        stats[c]["precip_p90"] = p90
        stats[c]["precip_max"] = pmax
        stats[c]["precip_prob"] = prob
        stats[c]["precip_spread"] = pspr
        stats[c]["precip_convergence"] = pconv
        stats[c]["precip_outliers"] = pout
        for key, val in probs.items():
            stats[c][key] = val

        p_score = pconv if np.isfinite(pconv) else 80.0
        t_score = stats[c].get("temp_convergence", 80.0)
        stats[c]["overall_convergence"] = float(0.6 * p_score + 0.4 * t_score)

    # ── v20: heat / gust exceedance probabilities (equal model weight) ───
    t_ctx = ctx.get("temperature_2m_max")
    if t_ctx:
        for c in t_ctx[1]:
            stats[c]["heat_prob_38c"] = _equal_model_exceedance(
                day_data, c, "temperature_2m_max", t_ctx[0], HEAT_PROB_THRESHOLD_C)
    g_ctx = ctx.get("windgusts_10m_max")
    if g_ctx:
        for c in g_ctx[1]:
            stats[c]["gust_prob_60kmh"] = _equal_model_exceedance(
                day_data, c, "windgusts_10m_max", g_ctx[0], GUST_PROB_THRESHOLD_KMH)

    # ── derived quantities, computed per model then blended ──────────────────
    # v19.4 applied Rothfusz to a 5-model mean Tmax and a 4-model mean dewpoint
    # from a different model population; compose-then-average is the correct one.
    # Both inputs are restricted to the intersection of the two homogeneous
    # model sets so the interpolated heat-index field is estimator-consistent too.
    tmax_ctx = ctx.get("temperature_2m_max")
    dp_ctx = ctx.get("dewpoint_2m_mean")
    for c in cities:
        stats[c]["apparent_temp"] = np.nan
        if not (tmax_ctx and dp_ctx):
            continue
        models = tmax_ctx[0] & dp_ctx[0]
        if c not in tmax_ctx[1] or c not in dp_ctx[1] or not models:
            continue
        hi_vals, hi_w = [], []
        for m in models:
            entry = day_data[c].get(m) or {}
            tmax_st = entry.get("vars", {}).get("temperature_2m_max")
            dp_st = entry.get("vars", {}).get("dewpoint_2m_mean")
            if not (_stat_ok(tmax_st) and _stat_ok(dp_st)):
                continue
            hi = compute_heat_index(tmax_st["mean"], dp_st["mean"])
            if np.isfinite(hi):
                hi_vals.append(hi)
                hi_w.append(MODEL_WEIGHTS.get(m, 0.2))
        if hi_vals:
            stats[c]["apparent_temp"] = float(np.average(hi_vals, weights=hi_w))

    # DTR likewise: per-model Tmax-Tmin (same model, same day), then blended.
    tmin_ctx = ctx.get("temperature_2m_min")
    for c in cities:
        stats[c]["dtr"] = np.nan
        if not (tmax_ctx and tmin_ctx):
            continue
        models = tmax_ctx[0] & tmin_ctx[0]
        if c not in tmax_ctx[1] or c not in tmin_ctx[1] or not models:
            continue
        vals, ws = [], []
        for m in models:
            entry = day_data[c].get(m) or {}
            hi_st = entry.get("vars", {}).get("temperature_2m_max")
            lo_st = entry.get("vars", {}).get("temperature_2m_min")
            if _stat_ok(hi_st) and _stat_ok(lo_st):
                vals.append(hi_st["mean"] - lo_st["mean"])
                ws.append(MODEL_WEIGHTS.get(m, 0.2))
        if vals:
            stats[c]["dtr"] = float(np.average(vals, weights=ws))

    return stats, used_models


def compute_mcs_score(stats):
    p     = stats.get("precip_p90",  0)
    g     = stats.get("windgusts_10m_max",  0)
    cape  = stats.get("cape_mean",          0)

    # Guard against NaN propagation — treat missing data as zero risk
    p    = p    if pd.notna(p)    else 0
    g    = g    if pd.notna(g)    else 0
    cape = cape if pd.notna(cape) else 0

    comp_a = min(4.0, (p / 12.5)) if p > 1 else 0
    comp_b = min(3.0, max(0, (g - 30) / 13.3))
    comp_c = min(3.0, max(0, (cape - 200) / 766.0))

    return float(np.clip(comp_a + comp_b + comp_c, 0, 10))

def compute_heat_score(stats):
    tmax = stats.get("temperature_2m_max", 0)
    vpd  = stats.get("vapour_pressure_deficit_max", 0)
    dp   = stats.get("dewpoint_2m_mean", 0)

    # Guard against NaN propagation — treat missing data as zero risk
    tmax = tmax if pd.notna(tmax) else 0
    vpd  = vpd  if pd.notna(vpd)  else 0
    dp   = dp   if pd.notna(dp)   else 0

    comp_t = min(4.0, max(0, (tmax - 35) / 1.5))
    comp_v = min(3.0, max(0, (vpd - 1.5) / 0.83))
    comp_d = min(3.0, max(0, (dp - 24) / 2.0))

    return float(np.clip(comp_t + comp_v + comp_d, 0, 10))

def compute_heat_index(tmax, dp):
    if np.isnan(tmax) or np.isnan(dp):
        return np.nan
    rh = 100 * math.exp((17.625 * dp) / (243.04 + dp)) / math.exp((17.625 * tmax) / (243.04 + tmax))
    rh = np.clip(rh, 0, 100)
    tf = (tmax * 9/5) + 32
    
    # NWS simple formula
    hi = 0.5 * (tf + 61.0 + ((tf - 68.0) * 1.2) + (rh * 0.094))
    
    # If simple index is 80°F or higher, use full regression
    if hi >= 80:
        hi = (-42.379 + 2.04901523*tf + 10.14333127*rh - 0.22475541*tf*rh
              - 0.00683783*tf*tf - 0.05481717*rh*rh + 0.00122874*tf*tf*rh
              + 0.00085282*tf*rh*rh - 0.00000199*tf*tf*rh*rh)
        
        # Adjustments
        if rh < 13 and 80 <= tf <= 112:
            adjustment = ((13 - rh)/4) * math.sqrt((17 - abs(tf - 95.0))/17)
            hi -= adjustment
        elif rh > 85 and 80 <= tf <= 87:
            adjustment = ((rh - 85)/10) * ((87 - tf)/5)
            hi += adjustment
            
    hi_c = (hi - 32) * 5/9
    return max(tmax, hi_c)

# ── 6. CARTOPY MAP SETUP & RBF INTERPOLATION ──────────────────────────────────
class GoogleTerrain(cimgt.GoogleTiles):
    def _image_url(self, tile):
        x, y, z = tile
        return f'https://mt1.google.com/vt/lyrs=s&x={x}&y={y}&z={z}'

shpfilename = shpreader.natural_earth(resolution='10m', category='cultural',
                                      name='admin_1_states_provinces')
reader = shpreader.Reader(shpfilename)
target_states = ["Tamil Nadu", "Kerala", "Karnataka", "Andhra Pradesh", "Puducherry"]

region_geoms = [
    rec.geometry for rec in reader.records()
    if rec.attributes['admin'] == 'India'
    and any(ts in rec.attributes.get('name', '') for ts in target_states)
]
land_geom = unary_union(region_geoms)

coords   = list(locations.values())
lats_arr = np.array([lat_val for lat_val, lon_val in coords])
lons_arr = np.array([lon_val for lat_val, lon_val in coords])

_bx = land_geom.bounds
bound_minx, bound_miny, bound_maxx, bound_maxy = _bx

minx = bound_minx - 0.3
miny = bound_miny - 0.3
maxx = bound_maxx + 0.3
maxy = min(bound_maxy + 0.3, 14.90)

dlon_deg = (maxx - minx) / 599.0
dlat_deg = (maxy - miny) / 599.0

extent_w = maxx - minx
extent_h = maxy - miny
extent_aspect = extent_w / extent_h

_LEFT_PAD  = 0.60
_PANEL_W   = 9.6
_MAP_PAD   = 0.15
_map_w_in  = _PANEL_W - _LEFT_PAD - _MAP_PAD
_map_h_in  = _map_w_in / extent_aspect
_PANEL_H   = _map_h_in + _MAP_PAD * 2

# Extra height for a three-row header (brand / product title / model roster).
_HEADER_IN = 1.55
_FOOTER_IN = 0.95
_CBAR_IN   = 1.10

MAP_FIGSIZE = (_PANEL_W + _CBAR_IN, _PANEL_H + _HEADER_IN + _FOOTER_IN)

gx, gy    = np.linspace(minx, maxx, 600), np.linspace(miny, maxy, 600)
glon, glat = np.meshgrid(gx, gy)

grid_points = np.column_stack((glon.ravel(), glat.ravel()))
mask = np.zeros(len(grid_points), dtype=bool)

for geom in ([land_geom] if not hasattr(land_geom, "geoms") else land_geom.geoms):
    mask |= MplPath(np.array(geom.exterior.coords)).contains_points(grid_points)
    for interior in geom.interiors:
        mask &= ~MplPath(np.array(interior.coords)).contains_points(grid_points)
mask = mask.reshape(glat.shape)

def smooth_interpolation(lons, lats, values, kernel='linear'):
    valid = ~np.isnan(values)
    if valid.sum() < 4:
        return np.full(glat.shape, np.nan)

    lv, lav, vv = lons[valid], lats[valid], values[valid]

    try:
        obs_points = np.column_stack((lv, lav))
        target_points = np.column_stack((glon.ravel(), glat.ravel()))

        rbf = RBFInterpolator(obs_points, vv, kernel=kernel)
        interpolated = rbf(target_points)

        return interpolated.reshape(glat.shape)
    except Exception as e:
        log.warning(f"  RBF interpolation failed: {e}. Returning blank grid.")
        return np.full(glat.shape, np.nan)

def _station_distance_km():
    """Distance (km) from every grid cell to the nearest observing station."""
    station_cells = np.zeros(glat.shape, dtype=bool)
    for lat_val, lon_val in coords:
        iy = int(np.clip(np.searchsorted(gy, lat_val), 0, len(gy) - 1))
        ix = int(np.clip(np.searchsorted(gx, lon_val), 0, len(gx) - 1))
        station_cells[iy, ix] = True
    return ndimage.distance_transform_edt(~station_cells) * _grid_km_per_px()


# Confidence radius for a station-derived field. Beyond this the thin-plate
# spline extrapolates unbounded (v19.4 reached +33 km/h from a +-7 km/h
# station range), manufacturing coastal convergence bands out of nothing.
CONV_FULL_KM = 150.0
CONV_ZERO_KM = 220.0
_STATION_DIST_KM = None


def _convergence_taper():
    global _STATION_DIST_KM
    if _STATION_DIST_KM is None:
        _STATION_DIST_KM = _station_distance_km()
    return np.clip((CONV_ZERO_KM - _STATION_DIST_KM) / (CONV_ZERO_KM - CONV_FULL_KM), 0.0, 1.0)


def _convergence_vmax(field, mask_bool):
    """Colour half-range that actually uses the field's dynamic range.

    v19.4 fixed +-5 x10^-5 s^-1 against a measured p99 of ~2.7, so the daily
    product rendered as a near-uniform pale wash.
    """
    vals = np.abs(field[mask_bool & np.isfinite(field)])
    if vals.size == 0:
        return 1.0
    return float(np.clip(np.ceil(np.percentile(vals, 95) * 10) / 10, 0.3, 5.0))


# ── 7. STYLING & COLLISION LOGIC ──────────────────────────────────────────────
MCS_TIERS = [
    (0,  1,  (1.0, 1.0, 1.0, 0.0), "0 — Nil"),
    (1,  3,  "#ffffb2", "1–2 — Iso. Conv."),
    (3,  5,  "#fecc5c", "3–4 — Org. Storms"),
    (5,  7,  "#fd8d3c", "5–6 — Squall Line"),
    (7,  9,  "#e31a1c", "7–8 — Severe MCS"),
    (9,  11, "#800026", "9–10 — Extreme"),
]
MCS_COLORS = [c_color for c_low, c_high, c_color, c_label in MCS_TIERS]
MCS_BOUNDARIES = [c_low for c_low, c_high, c_color, c_label in MCS_TIERS]
*_, mcs_last_tier = MCS_TIERS
_, mcs_max, _, _ = mcs_last_tier
MCS_BOUNDARIES.append(mcs_max)
MCS_CMAP  = mcolors.ListedColormap(MCS_COLORS,  name="mcs")
MCS_NORM  = mcolors.BoundaryNorm(MCS_BOUNDARIES, MCS_CMAP.N)

HEAT_TIERS = [
    (0,  2,  (1.0, 1.0, 1.0, 0.0), "0–1 — Normal"),
    (2,  4,  "#ffeda0", "2–3 — Watch"),
    (4,  6,  "#feb24c", "4–5 — Heatwave"),
    (6,  8,  "#f03b20", "6–7 — Severe Heatwave"),
    (8,  11, "#bd0026", "8–10 — Extreme / Baked"),
]
HEAT_COLORS = [h_color for h_low, h_high, h_color, h_label in HEAT_TIERS]
HEAT_BOUNDARIES = [h_low for h_low, h_high, h_color, h_label in HEAT_TIERS]
*_, heat_last_tier = HEAT_TIERS
_, heat_max, _, _ = heat_last_tier
HEAT_BOUNDARIES.append(heat_max)
HEAT_CMAP  = mcolors.ListedColormap(HEAT_COLORS,  name="heat")
HEAT_NORM  = mcolors.BoundaryNorm(HEAT_BOUNDARIES, HEAT_CMAP.N)

# COMK-style discrete precipitation levels and color scheme
COMK_PRECIP_LEVELS = [0.5, 3.0, 10.0, 25.0, 40.0, 60.0, 100.0, 300.0]
COMK_PRECIP_COLORS = [
    '#cce6ff',  # 0.5 - 3.0: light pastel sky blue
    '#3399ff',  # 3.0 - 10.0: vibrant royal blue
    '#009933',  # 10.0 - 25.0: vibrant forest green
    '#e6e600',  # 25.0 - 40.0: bright yellow
    '#ff9900',  # 40.0 - 60.0: intense orange
    '#ff3300',  # 60.0 - 100.0: deep crimson red
    '#cc0066',  # 100.0 - 300.0: magenta / violent pink
    '#737373',  # >300: solid grey
]
COMK_PRECIP_CMAP = mcolors.ListedColormap(COMK_PRECIP_COLORS, name="comk_precip")
COMK_PRECIP_NORM = mcolors.BoundaryNorm(COMK_PRECIP_LEVELS, COMK_PRECIP_CMAP.N, extend='max')

# Model Agreement & Convergence Colormap (0% Divergent to 100% Convergent)
CONF_LEVELS = [0, 40, 55, 70, 80, 90, 100]
CONF_COLORS = [
    '#d73027',  # 0 - 40%: Red (Severe Divergence)
    '#fc8d59',  # 40 - 55%: Orange (High Uncertainty)
    '#fee08b',  # 55 - 70%: Soft Yellow (Moderate Consensus)
    '#d9ef8b',  # 70 - 80%: Light Green (Good Agreement)
    '#91bfdb',  # 80 - 90%: Light Blue (Strong Convergence)
    '#4575b4',  # 90 - 100%: Deep Cobalt (Locked Multi-Model Consensus)
]
CONF_CMAP = mcolors.ListedColormap(CONF_COLORS, name="model_confidence")
CONF_NORM = mcolors.BoundaryNorm(CONF_LEVELS, CONF_CMAP.N)

ALWAYS_SHOW = {"Gudiyatham", "Vaithiyampettai", "Madurai", "Attibele-Hosur"}

def get_visible_labels(df, min_deg_sep=0.62):
    shown, keep = [], np.zeros(len(df), dtype=bool)
    # 1. Place prioritized ALWAYS_SHOW cities first
    for pos, (_, row) in enumerate(df.iterrows()):
        if row["City"] in ALWAYS_SHOW:
            shown.append((row["Lat"], row["Lon"]))
            keep[pos] = True
    # 2. Add other cities only if far enough from all already-shown cities
    for pos, (_, row) in enumerate(df.iterrows()):
        if keep[pos]:
            continue
        too_close = any(
            np.sqrt((row["Lat"] - s_lat)**2 + (row["Lon"] - s_lon)**2) < min_deg_sep
            for s_lat, s_lon in shown
        )
        if not too_close:
            shown.append((row["Lat"], row["Lon"]))
            keep[pos] = True
    return keep

# ── 8. RENDERERS ──────────────────────────────────────────────────────────────
def get_distance_km(lat1, lon1, lat2, lon2):
    R = 6371.0
    lat1, lon1, lat2, lon2 = map(np.radians, [lat1, lon1, lat2, lon2])
    dlat, dlon = lat2 - lat1, lon2 - lon1
    a = np.sin(dlat/2)**2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon/2)**2
    return R * (2 * np.arctan2(np.sqrt(a), np.sqrt(1 - a)))

def _add_cartopy_features(ax):
    # Modern vector cartography (clean COMK-style land & soft oceanic background)
    ax.set_facecolor('#edf3f9')
    ax.add_feature(cfeature.LAND, facecolor='#ffffff', edgecolor='none', zorder=0)
    ax.add_feature(cfeature.OCEAN, facecolor='#edf3f9', edgecolor='none', zorder=0)

    ax.add_feature(cfeature.COASTLINE, linewidth=0.8, edgecolor="#2b2b2b", alpha=0.9, zorder=3)
    ax.add_feature(cfeature.BORDERS, linewidth=0.8, edgecolor="#2b2b2b", alpha=0.9, zorder=3)

    states = cfeature.NaturalEarthFeature(
        category='cultural', name='admin_1_states_provinces_lines',
        scale='10m', facecolor='none')

    ax.add_feature(states, edgecolor='#4a4a4a', linewidth=0.6, alpha=0.8, linestyle='-', zorder=3)

    # 2° Lat/Lon Gridlines
    gl = ax.gridlines(draw_labels=True, linewidth=0.45, color='#9e9e9e', alpha=0.5, linestyle='--', zorder=3)
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {'size': 8, 'color': '#333333', 'weight': 'normal'}
    gl.ylabel_style = {'size': 8, 'color': '#333333', 'weight': 'normal'}

    ax.set_extent([minx, maxx, miny, maxy], crs=ccrs.PlateCarree())

def _fit_footer_lines(parts, fontsize, max_width_in, joiner=" \u00b7 "):
    """Pack ``parts`` onto as many centered lines as needed so each line fits
    within ``max_width_in`` inches. Breaks only at part boundaries (never mid-word),
    and returns the parts unchanged (single line) when they already fit."""
    # Open font averages ~0.60-0.62 em per glyph; 0.65 adds a safety margin.
    avg_char_in = fontsize * 0.65 / 72.0
    chars_per_line = max(10, int(max_width_in / avg_char_in))
    lines, cur = [], ""
    for part in parts:
        candidate = part if not cur else cur + joiner + part
        if len(candidate) <= chars_per_line:
            cur = candidate
        else:
            if cur:
                lines.append(cur)
            cur = part
    if cur:
        lines.append(cur)
    return "\n".join(lines)

def _fit_header_title(product_title, date_str, max_width_in, fontsize=15):
    """Fold the red header title + date onto lines that fit within ``max_width_in``
    inches, breaking at the '  •  ' separator. Shrinks the font as a last resort
    if a single part is still too wide for one line."""
    parts = [product_title, date_str]
    fs = fontsize
    while True:
        text = _fit_footer_lines(parts, fs, max_width_in, joiner="  \u2022  ")
        avg_char_in = fs * 0.65 / 72.0
        longest = max(len(ln) for ln in text.split("\n"))
        if longest * avg_char_in <= max_width_in or fs <= 11:
            return text, fs
        fs -= 0.5

def _add_header_footer(fig, product_title, date_str, top_places_str="", has_cbar=True, custom_footer_in=None):
    """Three-row header + two-row footer with collision-free typography.

    Rows: brand / product title / model roster. The model roster is wrapped at
    model boundaries, so it can never run underneath the product title.
    """
    fig_w = fig.get_figwidth()
    fig_h = fig.get_figheight()
    ff_in = custom_footer_in if custom_footer_in is not None else _FOOTER_IN
    _hf = _HEADER_IN / fig_h
    _ff = ff_in / fig_h

    header_bot = 1.0 - _hf
    footer_top = _ff

    # Framing lines: subtle gray with a short blue accent at the left.
    fig.add_artist(plt.matplotlib.lines.Line2D(
        [0.03, 0.97], [header_bot, header_bot], transform=fig.transFigure,
        color="#cbd5e1", linewidth=1.0, zorder=10))
    fig.add_artist(plt.matplotlib.lines.Line2D(
        [0.03, 0.21], [header_bot, header_bot], transform=fig.transFigure,
        color="#2563eb", linewidth=2.4, zorder=11))
    fig.add_artist(plt.matplotlib.lines.Line2D(
        [0.03, 0.97], [footer_top, footer_top], transform=fig.transFigure,
        color="#cbd5e1", linewidth=1.0, zorder=10))

    # Row 1 — brand (left) and compact badge (right).
    fig.text(0.045, 1.0 - (_hf * 0.18), "MUGIL ENSEMBLE FORECAST",
             ha="left", va="center", fontsize=14, color="#0f172a",
             fontweight="bold", fontfamily=OPEN_FONT, zorder=10)
    fig.text(0.965, 1.0 - (_hf * 0.18), "MODEL ROSTER  ·  EQUAL 1/K WEIGHT",
             ha="right", va="center", fontsize=7.5, color="#64748b",
             fontweight="semibold", fontfamily=OPEN_FONT, zorder=10)

    # Row 2 — product title + valid date, spanning nearly the full page width.
    header_title, header_fs = _fit_header_title(
        product_title, date_str, fig_w * 0.90, fontsize=13.5)
    title_color = "#1e3a8a" if ("Precipitation" in product_title or "Rain" in product_title) else "#b91c1c"
    fig.text(0.045, 1.0 - (_hf * 0.53), header_title,
             ha="left", va="center", fontsize=header_fs, color=title_color,
             fontweight="bold", fontfamily=OPEN_FONT, zorder=10)

    # Row 3 — wrapped model roster (never shares a row with the title).
    model_parts = [p.strip() for p in MODEL_LABEL_STR.split(" · ") if p.strip()]
    model_text = _fit_footer_lines(model_parts, 8.0, fig_w * 0.90, joiner="  ·  ")
    fig.text(0.045, 1.0 - (_hf * 0.83), model_text,
             ha="left", va="center", fontsize=8.0, color="#334155",
             fontweight="medium", fontfamily=OPEN_FONT, zorder=10)

    if top_places_str:
        top_parts = [p.strip() for p in top_places_str.split("  \u00b7  ")]
        y_top_pos = footer_top * 0.62 if ff_in <= 1.0 else 0.05
        fig.text(0.50, y_top_pos,
                 _fit_footer_lines(top_parts, 8.5, _map_w_in),
                 ha="center", va="center", fontsize=8.5, color="#1e3a8a",
                 fontweight="bold", fontfamily=OPEN_FONT, zorder=10)

    footer_parts = [
        "⚠ Experimental — not for operational aviation, marine or emergency use",
        "Data: Open-Meteo · ECMWF Open Data",
        f"Generated: {RUN_TIMESTAMP}",
    ] + (["⚠ " + " · ".join(RUN_NOTES)] if RUN_NOTES else [])

    y_foot = footer_top * 0.22 if ff_in <= 1.0 else 0.02
    fig.text(0.50, y_foot,
             _fit_footer_lines(footer_parts, 7.0, _map_w_in),
             ha="center", va="center", fontsize=7.0, color="#64748b",
             fontstyle="italic", fontfamily=OPEN_FONT, zorder=10)

def save_map(grid, cmap, title, fname, df, col, unit, date_str,
             is_precip=False, norm=None, fixed_vmin=None, fixed_vmax=None,
             tiers=None, is_centered=False):

    fig_w, fig_h = MAP_FIGSIZE
    fig = plt.figure(figsize=MAP_FIGSIZE, facecolor="#ffffff")

    map_left   = _LEFT_PAD / fig_w
    map_bottom = (_FOOTER_IN + _MAP_PAD) / fig_h
    map_w      = _map_w_in / fig_w
    map_top    = (fig_h - _HEADER_IN - _MAP_PAD) / fig_h
    map_h      = map_top - map_bottom

    ax = fig.add_axes([map_left, map_bottom, map_w, map_h], projection=ccrs.PlateCarree())

    plot_data = grid.copy().astype(float)
    if is_precip:
        plot_data[plot_data < 0.5] = np.nan
    all_nan = np.all(np.isnan(plot_data))

    if is_precip:
        norm_use = COMK_PRECIP_NORM
        cmap_use = COMK_PRECIP_CMAP
        if not all_nan:
            im = ax.contourf(
                glon, glat, plot_data,
                levels=COMK_PRECIP_LEVELS,
                cmap=cmap_use,
                norm=norm_use,
                extend='max',
                transform=ccrs.PlateCarree(),
                zorder=1
            )
            ax.contour(
                glon, glat, plot_data,
                levels=COMK_PRECIP_LEVELS,
                colors='#333333',
                linewidths=0.35,
                alpha=0.6,
                transform=ccrs.PlateCarree(),
                zorder=2
            )
            # Dynamic red star for peak rainfall
            max_val = float(np.nanmax(plot_data))
            if max_val >= 1.0:
                max_idx = np.unravel_index(np.nanargmax(plot_data), plot_data.shape)
                max_lat = glat[max_idx]
                max_lon = glon[max_idx]
                ax.plot(max_lon, max_lat, marker='*', color='#e60000', markersize=14,
                        markeredgecolor='black', markeredgewidth=1.0, transform=ccrs.PlateCarree(), zorder=10)
                ax.annotate(
                    f"MAX: {max_val:.1f}mm",
                    xy=(max_lon, max_lat),
                    xytext=(min(max_lon + 0.35, maxx - 1.5), min(max_lat + 0.15, maxy - 0.5)),
                    bbox=dict(boxstyle="round,pad=0.25", fc="#ffebee", ec="#cc0000", lw=1.2),
                    fontsize=8.5, fontweight="bold", color="#990000",
                    transform=ccrs.PlateCarree(), zorder=11
                )
        else:
            im = ax.imshow(np.zeros((2, 2)), extent=[minx, maxx, miny, maxy],
                           origin="lower", cmap=cmap_use, norm=norm_use, alpha=0,
                           transform=ccrs.PlateCarree(), zorder=1)
    else:
        if norm is None:
            if is_centered:
                vmax = fixed_vmax if fixed_vmax is not None else float(np.nanmax(np.abs(plot_data)))
                vmin = fixed_vmin if fixed_vmin is not None else -vmax
            else:
                vmin = fixed_vmin if fixed_vmin is not None else (0.0 if all_nan else float(np.nanmin(plot_data)))
                vmax = fixed_vmax if fixed_vmax is not None else (1.0 if all_nan else float(np.nanmax(plot_data)))

            if vmin == vmax:
                vmax = vmin + 1.0

            norm_use = mcolors.Normalize(vmin=vmin, vmax=vmax)
        else:
            norm_use = norm

        im = ax.imshow(
            plot_data,
            extent=[minx, maxx, miny, maxy],
            origin="lower", cmap=cmap,
            alpha=0.88,
            norm=norm_use, transform=ccrs.PlateCarree(),
            zorder=1
        )
    _add_cartopy_features(ax)

    top_places_str = ""
    if col != "dummy" and not df.empty and col in df.columns:
        valid_df = df.dropna(subset=[col])
        top5 = valid_df.sort_values(by=col, ascending=False).head(5)
        top_strs = []
        for _, r in top5.iterrows():
            val = r[col]
            if col in ["Precip", "Precip_P90", "MCS", "HeatScore", "Convergence"] and val <= 0:
                continue
            v_str = f"{val:.1f}{unit}" if col in ["MaxTemp", "MinTemp", "DTR", "ApparentTemp", "ET0", "Convergence"] else f"{int(round(val))}{unit}"
            top_strs.append(f"{r['City']} ({v_str})")

        if top_strs:
            metric_clean_part, *_ = title.split('(')
            metric_clean = metric_clean_part.strip()
            top_places_str = f"Top 5 {metric_clean}:  " + "  ·  ".join(top_strs)

    if not df.empty and col != "dummy":
        keep = get_visible_labels(df, min_deg_sep=0.55)
        for pos, (_, r) in enumerate(df.iterrows()):
            val = r.get(col, np.nan)

            # 1. Skip if the label collision logic says it's too crowded
            if not keep[pos]:
                continue

            # 2. Handle Convergence Map (Print City Name ONLY, clipped to map bounds)
            if col == "Convergence":
                # Skip labels too close to map edges to prevent overflow
                edge_margin = 0.25  # degrees
                if r.Lon < (minx + edge_margin) or r.Lon > (maxx - edge_margin) or \
                   r.Lat < (miny + edge_margin) or r.Lat > (maxy - edge_margin):
                    continue
                txt = ax.text(r.Lon, r.Lat, f"{r.City}",
                               fontsize=7.5, ha="center", weight="bold",
                               zorder=5, transform=ccrs.PlateCarree(),
                               clip_on=True)
                txt.set_path_effects([pe.withStroke(linewidth=2.8, foreground="white")])
                continue

            # 3. Handle All Other Maps (Must have valid data)
            if np.isnan(val):
                continue
            if norm is not None and round(val) == 0:
                continue

            val_str = f"{val:.1f}{unit}" if col in ["MaxTemp", "MinTemp", "DTR", "ApparentTemp", "ET0"] else f"{int(round(val))}{unit}"
            txt = ax.text(
                r.Lon, r.Lat,
                f"{r.City}\n{val_str}",
                fontsize=8.5, ha="center", weight="bold",
                zorder=5, transform=ccrs.PlateCarree()
            )
            txt.set_path_effects([pe.withStroke(linewidth=2.8, foreground="white")])

    if norm is not None:
        _tiers = tiers if tiers is not None else MCS_TIERS
        legend_handles = [mpatches.Patch(color=t_color, label=t_label) for t_low, t_high, t_color, t_label in _tiers]
        ax.legend(handles=legend_handles, loc="lower right", fontsize=8.5,
                  title=title, title_fontsize=9, framealpha=0.85)
    else:
        _cbar_l_in  = _LEFT_PAD + _map_w_in + 0.12
        _cbar_bar_w = 0.22

        cbar_ax = fig.add_axes([
            _cbar_l_in  / fig_w,
            map_bottom,
            _cbar_bar_w / fig_w,
            map_h,
        ])

        if is_precip:
            cb = fig.colorbar(im, cax=cbar_ax, extend="max", ticks=COMK_PRECIP_LEVELS)
            cb.ax.set_yticklabels([str(x) for x in COMK_PRECIP_LEVELS])
        else:
            cb = fig.colorbar(im, cax=cbar_ax, extend="both" if is_centered else "neither")
            sf = ScalarFormatter()
            sf.set_scientific(False)
            cb.ax.yaxis.set_major_formatter(sf)
            cb.ax.yaxis.set_minor_formatter(sf)

        cb.set_label(title, fontsize=8.5, labelpad=5, fontfamily=OPEN_FONT)
        cb.ax.tick_params(labelsize=8)

    _add_header_footer(fig, title, date_str, top_places_str)

    plt.savefig(os.path.join(OUT_DIR, fname), dpi=200, bbox_inches=None, facecolor="#ffffff")
    plt.close(fig)

def _grid_km_per_px():
    """Mean cell size in km for this domain (equirectangular, mid-latitude).

    Grid is anisotropic here (~2.07 km E-W vs ~1.34 km N-S), so distance-based
    helpers use the mean; that is the honest resolution limit of station data
    anyway.
    """
    lat_mid = 0.5 * (miny + maxy)
    return 0.5 * (dlat_deg * 111.139 + dlon_deg * 111.139 * math.cos(math.radians(lat_mid)))


def _lpa_local_minima(field, radius_km=150.0):
    """Local minima on a NaN-masked MSLP field, NaN-safe.

    NaN terrain mask is replaced by a large value *before* filtering: otherwise
    minimum_filter propagates NaN through the whole window and no LPA within
    ~radius of the Western Ghats can ever be detected (v19.4 behaviour).
    """
    px = max(3, int(round(2 * radius_km / _grid_km_per_px())))
    filled = np.where(np.isnan(field), 1e6, field)
    return ndimage.minimum_filter(filled, size=px) == filled


def save_synoptic_map(grid, title, fname, date_str):
    fig_w, fig_h = MAP_FIGSIZE
    fig = plt.figure(figsize=MAP_FIGSIZE, facecolor="#ffffff")

    map_left, map_bottom = _MAP_PAD / fig_w, (_FOOTER_IN + _MAP_PAD) / fig_h
    map_w, map_h = (_PANEL_W - _MAP_PAD*2) / fig_w, (fig_h - _HEADER_IN - _FOOTER_IN - _MAP_PAD*2) / fig_h

    ax = fig.add_axes([map_left, map_bottom, map_w, map_h], projection=ccrs.PlateCarree())

    masked_mslp = np.where(gelev > 1000, np.nan, grid)

    levels = np.arange(980, 1025, 2)
    contours = ax.contour(glon, glat, masked_mslp, levels=levels, colors="black",
                          linewidths=1.2, alpha=0.8, transform=ccrs.PlateCarree(), zorder=1)

    ax.clabel(contours, inline=True, fontsize=8, fmt="%1.0f")

    # Synoptic window defined in kilometres and converted with the real grid
    # geometry (this domain spans ~11.4 deg x ~7.2 deg on 600 px, i.e. ~2.07 km
    # per px E-W and ~1.34 km N-S, mean ~1.69 km). v19.4 hard-coded size=150 and
    # claimed "~180 km"; minimum_filter's `size` is the full window, so 150 was
    # a 75 px radius, i.e. ~100-155 km. The window is now derived, not guessed.
    local_min = _lpa_local_minima(masked_mslp)
    is_lpa = local_min & (masked_mslp < 1010)

    min_indices = np.argwhere(is_lpa)
    accepted = []

    for y, x in min_indices:
        lat, lon = glat[y, x], glon[y, x]

        too_close = False
        for a_lat, a_lon, a_val in accepted:
            dist_km = get_distance_km(lat, lon, a_lat, a_lon)
            if dist_km <= 160:
                too_close = True
                break

        if not too_close:
            accepted.append((lat, lon, masked_mslp[y, x]))

    for lat, lon, val in accepted:
        ax.text(lon, lat, 'L', color='#b22222', fontsize=22, weight='bold',
                ha='center', va='center', zorder=10, transform=ccrs.PlateCarree(),
                path_effects=[pe.withStroke(linewidth=3, foreground="white")])
        ax.text(lon, lat-0.2, f"{int(val)} hPa", color='#b22222', fontsize=9, weight='bold',
                ha='center', va='center', zorder=10, transform=ccrs.PlateCarree(),
                path_effects=[pe.withStroke(linewidth=2, foreground="white")])

    _add_cartopy_features(ax)
    _add_header_footer(fig, title, date_str, "Synoptic Mean Sea Level Pressure (MSLP) & Low Pressure Areas", has_cbar=False)

    plt.savefig(os.path.join(OUT_DIR, fname), dpi=200, bbox_inches=None, facecolor="#ffffff")
    plt.close(fig)

# [MUGIL v19.3 PATCH] New Contoured Convergence Map Renderer
def save_convergence_contour_map(grid, title, fname, df, date_str):
    fig_w, fig_h = MAP_FIGSIZE
    fig = plt.figure(figsize=MAP_FIGSIZE, facecolor="#ffffff")

    map_left, map_bottom = _MAP_PAD / fig_w, (_FOOTER_IN + _MAP_PAD) / fig_h
    map_w, map_h = (_PANEL_W - _MAP_PAD*2) / fig_w, (fig_h - _HEADER_IN - _FOOTER_IN - _MAP_PAD*2) / fig_h

    ax = fig.add_axes([map_left, map_bottom, map_w, map_h], projection=ccrs.PlateCarree())

    # Mask offshore data so contours cleanly terminate at the coast
    plot_data = np.where(mask, grid, np.nan)

    # Plot Contours for Convergence (Positive values indicating lift, in 10^-5 s^-1)
    # Levels calibrated to the *reachable* distribution of a 0.25 deg
    # instantaneous IFS field over this domain: >1.5 : ~52% of cells,
    # >3.0 : ~17%, >5.0 : ~5%, >8.0 : 0%.  v19.4's 8.0 and 12.0 levels -- and
    # therefore both "strong convergence" legend entries -- were unreachable.
    levels = [1.5, 3.0, 5.0]
    linewidths = [1.5, 2.2, 3.0]
    colors = ["#74c476", "#31a354", "#54278f"]  # greens → deep purple

    contours = ax.contour(glon, glat, plot_data, levels=levels, colors=colors,
                          linewidths=linewidths, alpha=0.9, transform=ccrs.PlateCarree(), zorder=3)

    # Add inline labels to the contour lines
    clabels = ax.clabel(contours, inline=True, fontsize=9, fmt="%1.1f")
    for txt in clabels:
        txt.set_path_effects([pe.withStroke(linewidth=2.5, foreground="white")])

    _add_cartopy_features(ax)

    # Add Places Labels
    if not df.empty:
        keep = get_visible_labels(df, min_deg_sep=0.55)
        edge_margin = 0.25  # degrees — skip labels near map edges to prevent overflow
        for pos, (_, r) in enumerate(df.iterrows()):
            if not keep[pos]:
                continue
            # Skip labels too close to map edges
            if r.Lon < (minx + edge_margin) or r.Lon > (maxx - edge_margin) or \
               r.Lat < (miny + edge_margin) or r.Lat > (maxy - edge_margin):
                continue
            # Draw city dot
            ax.plot(r.Lon, r.Lat, marker='o', color='#333333', markersize=4.0, transform=ccrs.PlateCarree(), zorder=5)
            # Draw city name directly below the dot
            txt = ax.text(
                r.Lon, r.Lat - 0.08,
                f"{r.City}",
                fontsize=7.5, ha="center", va="top", weight="bold", color="#111111",
                zorder=6, transform=ccrs.PlateCarree(), clip_on=True
            )
            txt.set_path_effects([pe.withStroke(linewidth=3.0, foreground="white")])

    # Custom Legend for the contour lines (thresholds must match `levels`)
    legend_elements = [
        plt.matplotlib.lines.Line2D((0,), (0,), color="#31a354", lw=2.2, label='Mod. Conv (>3.0 × 10⁻⁵ s⁻¹)'),
        plt.matplotlib.lines.Line2D((0,), (0,), color="#54278f", lw=3.0, label='Str. Conv (>5.0 × 10⁻⁵ s⁻¹)')
    ]
    ax.legend(handles=legend_elements, loc="lower right", fontsize=8.5, framealpha=0.9)

    _add_header_footer(fig, title, date_str, "Synoptic Wind Convergence (Solid Lines = Lift / Storm Initiation)", has_cbar=False)

    plt.savefig(os.path.join(OUT_DIR, fname), dpi=200, bbox_inches=None, facecolor="#ffffff")
    plt.close(fig)

def save_model_confidence_map(df, date_str, tag, fname):
    """
    Renders the Model Agreement & Spatial Convergence Map with:
    - 100% clean map (no overlapping floating cards)
    - Distinct anchor pins & clean labels
    - A dedicated, styled scorecard table below the map
    """
    _CONF_TABLE_IN = 2.4
    fig_w, _ = MAP_FIGSIZE
    fig_h = _PANEL_H + _HEADER_IN + _CONF_TABLE_IN
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor="#ffffff")

    map_left   = _LEFT_PAD / fig_w
    map_bottom = (_CONF_TABLE_IN + _MAP_PAD) / fig_h
    map_w      = _map_w_in / fig_w
    map_top    = (fig_h - _HEADER_IN - _MAP_PAD) / fig_h
    map_h      = map_top - map_bottom

    ax = fig.add_axes([map_left, map_bottom, map_w, map_h], projection=ccrs.PlateCarree())

    lons_d = df.Lon.values
    lats_d = df.Lat.values
    conv_vals = df.Convergence.values if "Convergence" in df.columns else df.Precip_Convergence.values
    conv_vals = np.where(np.isfinite(conv_vals), conv_vals, 75.0)

    z_conv = smooth_interpolation(lons_d, lats_d, conv_vals, kernel='linear')
    grid_conv = np.where(mask, z_conv, np.nan)

    im = ax.contourf(
        glon, glat, grid_conv,
        levels=CONF_LEVELS,
        cmap=CONF_CMAP,
        norm=CONF_NORM,
        extend='neither',
        transform=ccrs.PlateCarree(),
        zorder=1
    )
    ax.contour(
        glon, glat, grid_conv,
        levels=CONF_LEVELS,
        colors='#444444',
        linewidths=0.4,
        alpha=0.5,
        transform=ccrs.PlateCarree(),
        zorder=2
    )

    _add_cartopy_features(ax)

    # 1. Plot visible standard cities
    keep = get_visible_labels(df, min_deg_sep=0.62)
    edge_margin = 0.25
    for pos, (_, r) in enumerate(df.iterrows()):
        if r.City in ANCHOR_POINTS:
            continue
        if not keep[pos]:
            continue
        if r.Lon < (minx + edge_margin) or r.Lon > (maxx - edge_margin) or \
           r.Lat < (miny + edge_margin) or r.Lat > (maxy - edge_margin):
            continue
        ax.plot(r.Lon, r.Lat, marker='o', color='#333333', markersize=3.5, transform=ccrs.PlateCarree(), zorder=5)
        txt = ax.text(r.Lon, r.Lat + 0.08, r.City, fontsize=7.5, ha='center', weight='normal',
                      color='#222222', transform=ccrs.PlateCarree(), zorder=6)
        txt.set_path_effects([pe.withStroke(linewidth=2.0, foreground="white")])

    # 2. Mark the 4 Anchor Points cleanly ON THE MAP (No overlapping boxes!)
    for ap in ANCHOR_POINTS:
        sub = df[df.City == ap]
        if sub.empty and ap == "Attibele-Hosur":
            sub = df[df.City == "Hosur"]
        if sub.empty:
            continue
        r = sub.iloc[0]
        lon, lat = r.Lon, r.Lat

        ax.plot(lon, lat, marker='D', color='#ffd700', markersize=8.0,
                markeredgecolor='#0f172a', markeredgewidth=1.3, transform=ccrs.PlateCarree(), zorder=12)

        txt = ax.text(lon, lat + 0.12, f"★ {ap}", fontsize=8.5, weight='bold',
                      color='#0f172a', ha='center', transform=ccrs.PlateCarree(), zorder=13)
        txt.set_path_effects([pe.withStroke(linewidth=2.5, foreground="white")])

    # Colorbar
    _cbar_l_in  = _LEFT_PAD + _map_w_in + 0.12
    _cbar_bar_w = 0.22

    cbar_ax = fig.add_axes([
        _cbar_l_in  / fig_w,
        map_bottom,
        _cbar_bar_w / fig_w,
        map_h,
    ])

    cb = fig.colorbar(im, cax=cbar_ax, ticks=CONF_LEVELS)
    cb.ax.set_yticklabels([f"{x}%" for x in CONF_LEVELS])
    cb.set_label("Multi-Model Agreement & Convergence (%)", fontsize=8.5, labelpad=5, fontfamily=OPEN_FONT)
    cb.ax.tick_params(labelsize=8)

    # 3. Add the Clean Structured Scorecard Table BELOW THE MAP
    # Height of table is 1.4 inches in a 2.4 inch footer space
    tbl_ax = fig.add_axes([map_left, 0.065, map_w, 0.155])
    tbl_ax.axis('off')

    table_data = []
    status_colors = []
    for ap in ANCHOR_POINTS:
        sub = df[df.City == ap]
        if sub.empty and ap == "Attibele-Hosur":
            sub = df[df.City == "Hosur"]
        if sub.empty:
            continue
        r = sub.iloc[0]
        p_val = r.get("Precip", 0.0)
        t_val = r.get("MaxTemp", np.nan)
        c_val = r.get("Convergence", 80.0)

        p_str = f"{p_val:.1f} mm" if p_val > 0 else "0.0 mm (Dry)"
        t_str = f"{t_val:.1f}°C" if pd.notna(t_val) else "--"
        c_str = f"{int(round(c_val))}%"

        if c_val >= 80:
            status = "HIGH CONFIDENCE"
            sc_color = "#dcfce7"  # soft green
        elif c_val >= 55:
            status = "MODERATE CONSENSUS"
            sc_color = "#fef9c3"  # soft yellow
        else:
            status = "DIVERGENT (SPREAD)"
            sc_color = "#fee2e2"  # soft coral/red

        table_data.append([f"★ {ap}", p_str, t_str, c_str, status])
        status_colors.append(sc_color)

    col_labels = ["Anchor Focus Point", "24h Rain Consensus", "Peak Temp (Tmax)", "Model Agreement", "Confidence Verdict"]
    table = tbl_ax.table(cellText=table_data, colLabels=col_labels, loc='center', cellLoc='center')
    table.auto_set_font_size(False)
    table.set_fontsize(8.5)
    table.scale(1.0, 1.45)

    for (row_idx, col_idx), cell in table.get_celld().items():
        cell.set_edgecolor('#cbd5e1')
        if row_idx == 0:
            cell.set_facecolor('#1e293b')
            cell.set_text_props(color='white', weight='bold')
        else:
            r_idx = row_idx - 1
            if col_idx == 0:
                cell.set_text_props(weight='bold', color='#0f172a')
            if col_idx == 4 and r_idx < len(status_colors):
                cell.set_facecolor(status_colors[r_idx])
                cell.set_text_props(weight='bold', color='#0f172a')
            elif r_idx % 2 == 1:
                cell.set_facecolor('#f8fafc')

    _add_header_footer(fig, "Multi-Model Forecast Convergence & Anchor Watch", date_str,
                       has_cbar=True, custom_footer_in=_CONF_TABLE_IN)

    plt.savefig(os.path.join(OUT_DIR, fname), dpi=200, bbox_inches=None, facecolor="#ffffff")
    plt.close(fig)


def save_clean_vector_basemap(fname, date_str):
    fig_w, fig_h = MAP_FIGSIZE
    fig = plt.figure(figsize=MAP_FIGSIZE, facecolor="#ffffff")

    map_left   = _LEFT_PAD / fig_w
    map_bottom = (_FOOTER_IN + _MAP_PAD) / fig_h
    map_w      = _map_w_in / fig_w
    map_top    = (fig_h - _HEADER_IN - _MAP_PAD) / fig_h
    map_h      = map_top - map_bottom

    ax = fig.add_axes([map_left, map_bottom, map_w, map_h], projection=ccrs.PlateCarree())
    _add_cartopy_features(ax)
    _add_header_footer(fig, "Domain Reference & Basemap (Modern Vector)", date_str, has_cbar=False)

    plt.savefig(os.path.join(OUT_DIR, fname), dpi=200, bbox_inches=None, facecolor="#ffffff")
    plt.close(fig)


# v20 new product: anchor-point ensemble plumes built from native members.
MODEL_COLORS = {
    "ecmwf_ifs025_ensemble":        "#1f77b4",
    "ecmwf_aifs025_ensemble":       "#d62728",
    "google_weathernext2_ensemble": "#2ca02c",
    "dwd_icon_seamless_eps":        "#9467bd",
    "ncep_gefs_seamless":           "#ff7f0e",
}


def save_anchor_ensemble_plumes(all_city_data, fdays, date_str, tag):
    """One 2x2 PNG: per-model member traces + equal-model median/uncertainty.

    Only the four ANCHOR_POINTS are plotted. Members are read from the cached
    native ensemble arrays (control + perturbed), so no extra API call is made.
    """
    fig_w = MAP_FIGSIZE[0]
    # Taller canvas so the shared header, legend and axes never collide.
    fig_h = 7.2
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor="#ffffff")
    axes = fig.subplots(2, 2, sharex=True, sharey=False)
    x = np.arange(1, len(fdays) + 1)

    for ax, ap in zip(axes.ravel(), ANCHOR_POINTS):
        city = ap
        if city not in all_city_data and ap == "Attibele-Hosur":
            city = "Hosur"
        if city not in all_city_data:
            ax.set_visible(False)
            continue

        per_day = []
        for dt in fdays:
            dt_str = dt.strftime("%Y-%m-%d")
            model_arrays = {}
            for mk in ENSEMBLE_MODELS:
                st = ((((all_city_data.get(city, {}).get(dt_str) or {}).get(mk) or {})
                       .get("vars") or {}).get("precipitation_sum") or {})
                mem = st.get("members") or []
                arr = np.asarray(mem, dtype=float)
                arr = arr[np.isfinite(arr)]
                if arr.size:
                    model_arrays[mk] = arr
            per_day.append(model_arrays)

        # Thin member traces (capped) and thick per-model median.
        for mk, color in MODEL_COLORS.items():
            days_with_model = [ma[mk] for ma in per_day if mk in ma]
            if not days_with_model:
                continue
            n_trace = min(min(len(a) for a in days_with_model), 20)
            for j in range(n_trace):
                vals = []
                for ma in per_day:
                    arr = ma.get(mk)
                    vals.append(arr[j] if arr is not None and j < len(arr) else np.nan)
                ax.plot(x, vals, color=color, lw=0.7, alpha=0.10, zorder=1)

            med = []
            for ma in per_day:
                arr = ma.get(mk)
                med.append(float(np.median(arr)) if arr is not None and arr.size else np.nan)
            ax.plot(x, med, color=color, lw=2.1, label=ENSEMBLE_MODELS[mk], zorder=3)

        # Equal-model-quantile envelope (mean of each model's own quantiles).
        p10s, p50s, p90s = [], [], []
        for ma in per_day:
            q10, q50, q90 = [], [], []
            for arr in ma.values():
                q10.append(np.percentile(arr, 10))
                q50.append(np.percentile(arr, 50))
                q90.append(np.percentile(arr, 90))
            p10s.append(float(np.mean(q10)) if q10 else np.nan)
            p50s.append(float(np.mean(q50)) if q50 else np.nan)
            p90s.append(float(np.mean(q90)) if q90 else np.nan)
        ax.fill_between(x, p10s, p90s, color="#64748b", alpha=0.20,
                        label="Equal-model P10–P90", zorder=2)
        ax.plot(x, p50s, color="#0f172a", lw=2.8, ls="--",
                label="Equal-model median", zorder=4)

        ax.set_title(ap, fontsize=10.5, fontweight="bold", color="#0f172a")
        ax.set_ylim(bottom=0)
        ax.grid(alpha=0.25, ls="--")
        ax.set_xticks(x)
        ax.set_xticklabels([d.strftime("%d %b") for d in fdays], fontsize=7.5, rotation=35)
        ax.tick_params(axis="y", labelsize=8)

    for ax in axes[:, 0]:
        ax.set_ylabel("24 h rainfall (mm)", fontsize=9)
    axes[1, 1].set_xlabel("Forecast lead day", fontsize=9)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    # Legend sits in the gap between the header divider and the axes.
    fig.legend(handles, labels, loc="lower center", ncol=7, fontsize=7.6,
               frameon=False, bbox_to_anchor=(0.5, 0.755))

    _add_header_footer(
        fig, "Native Ensemble Plumes — Anchor Points (24 h Rainfall)", date_str,
        top_places_str="", custom_footer_in=0.9)
    plt.subplots_adjust(left=0.06, right=0.985, top=0.72, bottom=0.14,
                        wspace=0.10, hspace=0.30)
    plt.savefig(os.path.join(OUT_DIR, f"10_anchor_plumes_{tag}.png"), dpi=200,
                bbox_inches=None, facecolor="#ffffff")
    plt.close(fig)
    log.info(f"  ✓ Anchor ensemble plume panel → 10_anchor_plumes_{tag}.png")


def generate_regional_scenario_summary(daily_rows, fdays):
    """
    Generates an outlier-penalized scenario probability table for:
    - 4 Core Regions (North TN, Delta, South TN, Western Ghats/Kongu)
    - 4 Anchor Points (Gudiyatham, Madurai, Vaithiyampettai, Attibele-Hosur)
    Across: Rain, Heating, Cooling, Low Pressure.
    Exports to 00_regional_scenario_summary.md and prints to console.
    """
    lines = []
    lines.append("# MUGIL Beyond-Standard Ensemble: Regional Scenarios & Convergence Report")
    lines.append(f"**Generated:** {RUN_TIMESTAMP} | **Pipeline Version:** v21.1 (Native Multi-Model Ensembles)")
    lines.append("")
    lines.append("> **Note on Methodology:** v21.1 uses native Open-Meteo ensemble members. Exceedance probabilities are computed per model and then averaged with equal model weight, so a 64-member WeatherNext 2 cannot outvote a 51-member IFS. Models without real member arrays are excluded from probability products. WeatherNext 3 is mean-only on Open-Meteo (mean + percentiles, no individual members), so it contributes to the daily consensus but not to member-based probabilities. WeatherNext 2 is used as an optional bonus member source while Open-Meteo still publishes it; the pipeline is designed to continue on IFS/AIFS/ICON/GEFS members plus WeatherNext 3 means if Google retires it, as it did with GraphCast. Both WeatherNext models are currently sourced through Open-Meteo; direct Google WN3 access is not enabled. Member arrays are fetched only for rain, Tmax and GEFS gusts to stay inside the free-tier hourly quota. The legacy robust M-estimator is retained only for the consensus/agreement diagnostic.")
    lines.append("")

    for d_idx, dt_obj in enumerate(fdays):
        dt_str = dt_obj.strftime("%Y-%m-%d")
        d_label = dt_obj.strftime("%d %b %Y (%a)")
        rows = daily_rows.get(dt_str, [])
        if not rows:
            continue

        row_map = {r["City"]: r for r in rows}

        lines.append(f"## Day {d_idx+1}: {d_label}")
        lines.append("")
        lines.append("### 1. Core Meteorological Regions — Scenario Matrix")
        lines.append("")
        lines.append("| Region | Rain Consensus | Agreement % | Heat Stress ($T_{\\text{max}}$) | Min Temp / Night | Low Pressure / Trough | Confidence Verdict |")
        lines.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: |")

        for reg_name, cities in CORE_REGIONS.items():
            reg_rows = [row_map[c] for c in cities if c in row_map]
            if not reg_rows:
                continue

            p_vals = [r.get("Precip", 0.0) for r in reg_rows if pd.notna(r.get("Precip"))]
            c_vals = [r.get("Convergence", 80.0) for r in reg_rows if pd.notna(r.get("Convergence"))]
            tmax_vals = [r.get("MaxTemp", np.nan) for r in reg_rows if pd.notna(r.get("MaxTemp"))]
            tmin_vals = [r.get("MinTemp", np.nan) for r in reg_rows if pd.notna(r.get("MinTemp"))]

            mean_p = float(np.mean(p_vals)) if p_vals else 0.0
            mean_c = float(np.mean(c_vals)) if c_vals else 80.0
            max_t = float(np.max(tmax_vals)) if tmax_vals else 32.0
            min_t = float(np.min(tmin_vals)) if tmin_vals else 22.0

            if mean_p < 0.5:
                rain_desc = "Dry (0 mm)"
            elif mean_p < 5.0:
                rain_desc = f"Isolated ({mean_p:.1f} mm)"
            elif mean_p < 25.0:
                rain_desc = f"Scattered ({mean_p:.1f} mm)"
            else:
                rain_desc = f"Widespread ({mean_p:.1f} mm)"

            if max_t >= 38.0:
                heat_desc = f"**ALERT ({max_t:.1f}°C)**"
            elif max_t >= 35.0:
                heat_desc = f"Warm ({max_t:.1f}°C)"
            else:
                heat_desc = f"Pleasant ({max_t:.1f}°C)"

            night_desc = f"{min_t:.1f}°C"
            if min_t < 18.0:
                night_desc = f"Cool ({min_t:.1f}°C)"

            lp_desc = "Nil / Normal"

            if mean_c >= 80:
                verdict = "**CONVERGENT [HIGH]**"
            elif mean_c >= 55:
                verdict = "MODERATE"
            else:
                verdict = "*DIVERGENT [UNCERTAIN]*"

            lines.append(f"| **{reg_name}** | {rain_desc} | **{int(round(mean_c))}%** | {heat_desc} | {night_desc} | {lp_desc} | {verdict} |")

        lines.append("")
        lines.append("### 2. Anchor Points Special Watch")
        lines.append("")
        lines.append("| Focus Location | Rain Consensus | Temp Anomaly ($T_{\\text{max}}$) | Model Agreement % | Risk Flags & Notes |")
        lines.append("| :--- | :---: | :---: | :---: | :--- |")

        for ap in ANCHOR_POINTS:
            r = row_map.get(ap)
            if not r and ap == "Attibele-Hosur":
                r = row_map.get("Hosur")
            if not r:
                continue
            ap_p = r.get("Precip", 0.0)
            ap_t = r.get("MaxTemp", np.nan)
            ap_c = r.get("Convergence", 80.0)

            p_txt = f"{ap_p:.1f} mm" if ap_p > 0 else "0.0 mm (Dry)"
            t_txt = f"{ap_t:.1f}°C" if pd.notna(ap_t) else "--"

            notes = []
            if ap_p > 15.0:
                notes.append("Heavy rain watch")
            if ap_t >= 38.0:
                notes.append("Heatwave stress")
            if ap_c < 55:
                notes.append("High model divergence (scenario split)")
            if not notes:
                notes.append("Stable conditions (high consensus)")

            lines.append(f"| **{ap}** | {p_txt} | {t_txt} | **{int(round(ap_c))}%** | {', '.join(notes)} |")

        lines.append("")
        lines.append("---")
        lines.append("")

    report_content = "\n".join(lines)
    summary_path = os.path.join(OUT_DIR, "00_regional_scenario_summary.md")
    with open(summary_path, "w", encoding="utf-8") as f:
        f.write(report_content)
    log.info(f"  📋 Regional Scenario Summary Report written → {summary_path}")
    print("\n" + "="*80)
    print("MUGIL v21.1 REGIONAL SCENARIO SUMMARY (DAY 1 PREVIEW)")
    print("="*80)
    try:
        d1_target = "## Day 1: " + fdays[0].strftime("%d %b %Y (%a)")
        d1_idx = lines.index(d1_target)
        d1_end = lines.index("---", d1_idx)
        print("\n".join(lines[d1_idx:d1_end]))
    except Exception:
        pass
    print("="*80 + "\n")

# ── 9. GRIB AUTOMATION (ECMWF Open Data) ──────────────────────────────────────
def get_ecmwf_grib_url():
    now = datetime.now(timezone.utc)
    if now.hour < 10:
        run_time = now - timedelta(days=1)
        cycle = "12"
        step = 24  # 12z + 24h = 12z today
    elif now.hour < 21:
        run_time = now
        cycle = "00"
        step = 12  # 00z + 12h = 12z today
    else:
        run_time = now
        cycle = "12"
        step = 24  # 12z + 24h = 12z tomorrow

    date_str = run_time.strftime("%Y%m%d")
    url = f"https://data.ecmwf.int/forecasts/{date_str}/{cycle}z/ifs/0p25/oper/{date_str}{cycle}0000-{step}h-oper-fc.grib2"
    return url, cycle, step

def _try_install_cfgrib():
    """Install cfgrib only when explicitly opted in.

    v19.4 shelled out to `pip install --break-system-packages` as a side effect
    of a forecast run, which on the Conda/Windows layout this file already
    patches findlibs for is exactly the wrong thing to do.
    """
    if os.environ.get("MUGIL_ALLOW_PIP_INSTALL") != "1":
        log.error("  cfgrib/eccodes unavailable — set MUGIL_ALLOW_PIP_INSTALL=1 to auto-install")
        return False
    import subprocess, sys
    log.info("  cfgrib not found — attempting auto-install (MUGIL_ALLOW_PIP_INSTALL=1)...")
    try:
        result = subprocess.run(
            [sys.executable, "-m", "pip", "install", "cfgrib", "-q"],
            capture_output=True, timeout=120
        )
        if result.returncode == 0:
            import cfgrib  # noqa: F401
            log.info("  ✓ cfgrib installed successfully.")
            return True
        log.warning(f"  pip install cfgrib failed:\n{result.stderr.decode().strip()}")
    except Exception as exc:
        log.warning(f"  Auto-install failed: {exc}")
    return False

def process_grib_file(grib_path, var_name="2t", apply_mask=False):
    """Read one field from the GRIB and interpolate it to the render grid.

    ``apply_mask`` defaults to False: callers must mask *after* differentiating.
    v19.4 masked to land before np.gradient, which turned the entire coastal
    band (the meteorologically interesting part) into NaN and then bled it
    ~2 px inland through the gaussian smoother.
    """
    global _CFGRIB_OK
    if not _CFGRIB_OK:
        _CFGRIB_OK = _try_install_cfgrib()
    if not _CFGRIB_OK:
        log.error("  ✘ cfgrib engine unavailable.")
        return None

    log.info(f"  Reading ECMWF GRIB: {grib_path}")
    datasets = []
    try:
        import cfgrib
        datasets = cfgrib.open_datasets(grib_path)

        if var_name in ["msl", "prmsl", "PRMSL", "mslet"]:
            candidates = ["msl", "prmsl", "PRMSL", "mslet"]
        elif var_name in ["2t", "t2m", "TMP", "t"]:
            candidates = ["2t", "t2m", "TMP", "t"]
        elif var_name in ["10u", "u10", "10si", "u"]:
            candidates = ["10u", "u10", "10si", "u"]
        elif var_name in ["10v", "v10", "10si", "v"]:
            candidates = ["10v", "v10", "10si", "v"]
        else:
            candidates = [var_name]

        target_ds = None
        matched = None

        for ds in datasets:
            matched = next((v for v in candidates if v in ds.data_vars), None)
            if matched:
                target_ds = ds
                break

        if target_ds is None:
            log.warning(f"  Target variable '{var_name}' not found in any GRIB hypercube.")
            return None

        data = target_ds[matched]

        if float(data.longitude.max()) > 180:
            data = data.assign_coords(longitude=(((data.longitude + 180) % 360) - 180))
            data = data.sortby("longitude")

        interpolated = data.interp(longitude=gx, latitude=gy, method="linear")
        grid_vals = interpolated.values

        if matched in ["msl", "prmsl", "PRMSL", "mslet"]:
            grid_vals = grid_vals / 100.0

        if apply_mask:
            return np.where(mask, grid_vals, np.nan)

        return grid_vals

    except Exception as exc:
        log.error(f"  Failed to read GRIB file: {exc}")
        return None
    finally:
        for ds in datasets:
            try:
                ds.close()
            except Exception:
                pass

# ── 10. MAIN EXECUTION LOOP ───────────────────────────────────────────────────
if __name__ == "__main__":
    log.info("📡 Step 1: Fetching all models in batched multi-location requests.")

    elevs      = get_elevations(coords)
    city_elev_km = {name: elevs[i] / 1000.0 for i, name in enumerate(locations)}
    daily_rows = {dt.strftime("%Y-%m-%d"): [] for dt in forecast_days}

    # ── fetch (5 ensemble + up to 3 deterministic-wind requests) ────────────
    all_city_data, cache_meta = load_or_fetch(locations, elevations=elevs)

    # ── group into per-day {city: {model: {...}}} so one model set can be
    #    fixed per (day, variable) across the whole domain ───────────────────
    for day_idx, dt in enumerate(forecast_days):
        dt_str = dt.strftime("%Y-%m-%d")
        day_data = {}
        for name in locations:
            entry = (all_city_data.get(name) or {}).get(dt_str)
            if entry:
                day_data[name] = entry
        if not day_data:
            log.warning(f"  No model data for {dt_str}")
            continue

        try:
            stats_by_city, used = compute_day_stats(day_data)
        except Exception as exc:
            log.error(f"  Stats error for {dt_str}: {exc}")
            continue

        for name, (lat, lon) in locations.items():
            stats = stats_by_city.get(name)
            if not stats:
                continue
            try:
                tmax_val = stats.get("temperature_2m_max", np.nan)
                tmin_val = stats.get("temperature_2m_min", np.nan)
                dp_val   = stats.get("dewpoint_2m_mean", np.nan)

                daily_rows[dt_str].append({
                    "City":     name,
                    "Lat":      lat,
                    "Lon":      lon,
                    "StationElev": city_elev_km[name],
                    "MaxTemp":  tmax_val,
                    "MinTemp":  tmin_val,
                    "DTR":      stats.get("dtr", np.nan),
                    "Precip":   stats.get("precipitation_sum", np.nan),
                    "Precip_P90": stats.get("precip_p90", np.nan),
                    "Precip_Max": stats.get("precip_max", np.nan),
                    "Precip_Spread": stats.get("precip_spread", np.nan),
                    "Gusts":    stats.get("windgusts_10m_max", np.nan),
                    "Gusts_Spread": stats.get("windgusts_10m_max_spread", np.nan),
                    "WindDir":  stats.get("winddirection_10m_dominant", np.nan),
                    "U_wind":   stats.get("u_wind", np.nan),
                    "V_wind":   stats.get("v_wind", np.nan),
                    "CAPE":     stats.get("cape_mean", np.nan),
                    "Dewpoint": dp_val,
                    "VPD":      stats.get("vapour_pressure_deficit_max", np.nan),
                    "ET0":      stats.get("et0_fao_evapotranspiration", np.nan),
                    "PrecipProb": stats.get("precip_prob", np.nan),
                    "PrecipProb_5mm": stats.get("precip_prob_5mm", np.nan),
                    "PrecipProb_10mm": stats.get("precip_prob_10mm", np.nan),
                    "PrecipProb_35mm": stats.get("precip_prob_35mm", np.nan),
                    "PrecipProb_100mm": stats.get("precip_prob_100mm", np.nan),
                    "HeatProb_38C": stats.get("heat_prob_38c", np.nan),
                    "GustProb_60kmh": stats.get("gust_prob_60kmh", np.nan),
                    "Convergence": stats.get("overall_convergence", 80.0),
                    "Precip_Convergence": stats.get("precip_convergence", 80.0),
                    "Temp_Convergence": stats.get("temp_convergence", 80.0),
                    "MCS":      compute_mcs_score(stats),
                    "HeatScore": compute_heat_score(stats),
                    "ApparentTemp": stats.get("apparent_temp", np.nan),
                })
            except Exception as exc:
                log.error(f"  Row error for {name} on {dt_str}: {exc}")

        # header must describe the models actually blended, not a fixed table
        set_model_label(used, cache_meta.get("member_counts", {}),
                        set(cache_meta.get("det_only", ())), MEAN_ONLY_MODELS)

    topo_lats  = np.array([t_lat for t_lat, t_lon, t_elev in topo_anchors])
    topo_lons  = np.array([t_lon for t_lat, t_lon, t_elev in topo_anchors])
    topo_elevs = np.array([t_elev for t_lat, t_lon, t_elev in topo_anchors], dtype=float)

    all_lons  = np.concatenate([lons_arr, topo_lons])
    all_lats  = np.concatenate([lats_arr, topo_lats])
    all_elevs = np.concatenate([np.array(elevs, dtype=float), topo_elevs])

    gelev = np.clip(smooth_interpolation(all_lons, all_lats, all_elevs, kernel='linear'), 0, None)

    log.info("🗺️ Rendering clean Reference Basemap (Modern Vector)...")
    first_date_str = next(iter(forecast_days)).strftime("%d %b %Y")
    save_clean_vector_basemap("00_reference_basemap.png", first_date_str)

    log.info("🎨 Step 2: Rendering Daily Maps...")
    for day_idx, target_dt in enumerate(forecast_days):
        dt_str     = target_dt.strftime("%Y-%m-%d")
        date_label = target_dt.strftime("%d %b %Y")
        df = pd.DataFrame(daily_rows.get(dt_str, []))
        if df.empty:
            continue

        tag      = f"T{day_idx+1}_{dt_str}"
        lons_d   = df.Lon.values
        lats_d   = df.Lat.values

        # Dynamic lapse rate for daytime temperatures
        dynamic_lapse = np.clip(5.0 + (df.DTR.values - 5) * (4.8 / 5.0), 5.0, 9.8)
        z_lapse = smooth_interpolation(lons_d, lats_d, dynamic_lapse, kernel='linear')

        # Sea-level reduction downscaling for MaxTemp
        tmax_sl = df.MaxTemp.values + df.StationElev.values * dynamic_lapse
        z_tmax_sl = smooth_interpolation(lons_d, lats_d, tmax_sl, kernel='linear')
        grid_tmax = np.where(mask, z_tmax_sl - (gelev / 1000.0) * z_lapse, np.nan)
        
        save_map(grid_tmax, "magma_r", "Peak Temperature (°C)", f"01_maxtemp_{tag}.png",
                 df, "MaxTemp", "°C", date_label, fixed_vmin=24, fixed_vmax=44)

        z_precip    = smooth_interpolation(lons_d, lats_d, df.Precip.values, kernel='linear')
        grid_precip = np.where(mask, z_precip, np.nan)
        save_map(grid_precip, COMK_PRECIP_CMAP, "24-Hour Rainfall Estimate — Equal Blend (mm)", f"02_precip_{tag}.png",
                 df, "Precip", "mm", date_label, is_precip=True)

        # True member-based probability of rain, now equal weight per model.
        # Clip interpolation overshoot to a valid probability range.
        z_prob = smooth_interpolation(lons_d, lats_d, df.PrecipProb.values, kernel='linear')
        grid_prob = np.clip(np.where(mask, z_prob, np.nan), 0.0, 100.0)
        save_map(grid_prob, "Blues", "Probability of Rain > 1 mm (equal-model, %)", f"02b_precip_prob_{tag}.png",
                 df, "PrecipProb", "%", date_label, fixed_vmin=0, fixed_vmax=100)

        # v20: additional rain-threshold probability maps.
        for thr in PRECIP_PROB_THRESHOLDS_MM:
            if thr <= 1.0:      # 1 mm already mapped above
                continue
            col = f"PrecipProb_{int(thr)}mm"
            if col not in df.columns:
                continue
            z_t = smooth_interpolation(lons_d, lats_d, df[col].values, kernel='linear')
            grid_t = np.clip(np.where(mask, z_t, np.nan), 0.0, 100.0)
            save_map(grid_t, "Blues",
                     f"Probability of Rain > {int(thr)} mm (equal-model, %)",
                     f"02e_rain_prob_{int(thr)}mm_{tag}.png",
                     df, col, "%", date_label, fixed_vmin=0, fixed_vmax=100)

        # v20: heat and gust exceedance probabilities (equal model weight).
        for col, label, cmap, fname in (
            ("HeatProb_38C", "Probability of Tmax ≥ 38°C (%)", "OrRd", "10a_heat_prob"),
            ("GustProb_60kmh", "Probability of Gust ≥ 60 km/h (%)", "PuOr", "10b_gust_prob"),
        ):
            if col not in df.columns:
                continue
            z_e = smooth_interpolation(lons_d, lats_d, df[col].values, kernel='linear')
            grid_e = np.clip(np.where(mask, z_e, np.nan), 0.0, 100.0)
            save_map(grid_e, cmap, label, f"{fname}_{tag}.png",
                     df, col, "%", date_label, fixed_vmin=0, fixed_vmax=100)

        # Ensemble spread (P90-P10 of the pooled members), not model disagreement.
        z_pspr = smooth_interpolation(lons_d, lats_d, df.Precip_Spread.values, kernel='linear')
        grid_pspr = np.where(mask, z_pspr, np.nan)
        save_map(grid_pspr, "YlGnBu", "Precipitation Ensemble Spread P90−P10 (mm/day)",
                 f"02c_precip_spread_{tag}.png", df, "Precip_Spread", "mm/day", date_label)

        # Spatial Model Agreement & Convergence Map (Outlier-Penalized + Anchor Badges)
        save_model_confidence_map(df, date_label, tag, f"02d_model_convergence_{tag}.png")

        z_mcs    = smooth_interpolation(lons_d, lats_d, df.MCS.values.astype(float), kernel='linear')
        grid_mcs = np.where(mask, z_mcs, np.nan)
        save_map(grid_mcs, MCS_CMAP, "MCS / Thundersquall Index", f"03_mcs_{tag}.png",
                 df, "MCS", "", date_label, norm=MCS_NORM, tiers=MCS_TIERS)

        z_gusts    = smooth_interpolation(lons_d, lats_d, df.Gusts.values, kernel='linear')
        grid_gusts = np.where(mask, z_gusts, np.nan)
        save_map(grid_gusts, "plasma_r", "Wind Gusts (km/h)", f"04_gusts_{tag}.png",
                 df, "Gusts", "km/h", date_label, fixed_vmin=0, fixed_vmax=80)

        z_apptemp = smooth_interpolation(lons_d, lats_d, df.ApparentTemp.values, kernel='linear')
        grid_apptemp = np.where(mask, z_apptemp, np.nan)
        save_map(grid_apptemp, "OrRd", "Apparent Temp / Heat Index (°C)", f"05a_heat_index_{tag}.png",
                 df, "ApparentTemp", "°C", date_label, fixed_vmin=30, fixed_vmax=50)

        z_heat = smooth_interpolation(lons_d, lats_d, df.HeatScore.values.astype(float), kernel='linear')
        grid_heat = np.where(mask, z_heat, np.nan)
        save_map(grid_heat, HEAT_CMAP, "Heatwave Alert Index", f"05b_heatwave_{tag}.png",
                 df, "HeatScore", "", date_label, norm=HEAT_NORM, tiers=HEAT_TIERS)

        z_dtr = smooth_interpolation(lons_d, lats_d, df.DTR.values, kernel='linear')
        grid_dtr = np.where(mask, z_dtr, np.nan)
        save_map(grid_dtr, "turbo", "Diurnal Temp Range (°C)", f"06_dtr_{tag}.png",
                 df, "DTR", "°C", date_label, fixed_vmin=2, fixed_vmax=18)

        # Sea-level reduction downscaling for MinTemp using a separate constant nighttime lapse rate (3.0°C/km)
        tmin_sl = df.MinTemp.values + df.StationElev.values * 3.0
        z_tmin_sl = smooth_interpolation(lons_d, lats_d, tmin_sl, kernel='linear')
        grid_tmin = np.where(mask, z_tmin_sl - (gelev / 1000.0) * 3.0, np.nan)
        
        save_map(grid_tmin, "inferno", "Nighttime Heat Stress / Min Temp (°C)", f"07_mintemp_{tag}.png",
                 df, "MinTemp", "°C", date_label, fixed_vmin=18, fixed_vmax=32)

        z_et0 = smooth_interpolation(lons_d, lats_d, df.ET0.values, kernel='linear')
        grid_et0 = np.where(mask, z_et0, np.nan)
        save_map(grid_et0, "YlOrBr", "Evapotranspiration ET0 (mm/day)", f"08_et0_{tag}.png",
                 df, "ET0", "mm", date_label, fixed_vmin=2, fixed_vmax=8)

        # Daily convergence: converted to m/s, physically scaled to meters, and presented in 10^-5 s^-1
        try:
            z_u = smooth_interpolation(lons_d, lats_d, df.U_wind.values, kernel='thin_plate_spline')
            z_v = smooth_interpolation(lons_d, lats_d, df.V_wind.values, kernel='thin_plate_spline')

            # Convert wind from km/h to m/s
            z_u_ms = z_u / 3.6
            z_v_ms = z_v / 3.6

            # Compute physical coordinate spacing in meters
            lat_rad = np.radians(glat)
            dx = dlon_deg * 111139.0 * np.cos(lat_rad)
            dy = dlat_deg * 111139.0

            du_dy_idx, du_dx_idx = np.gradient(z_u_ms)
            dv_dy_idx, dv_dx_idx = np.gradient(z_v_ms)

            du_dx = du_dx_idx / dx
            dv_dy = dv_dy_idx / dy

            raw_convergence = -(du_dx + dv_dy)
            # Scale to standard meteorological units (10^-5 s^-1)
            raw_convergence_scaled = raw_convergence * 100000.0
            
            smoothed_conv = ndimage.gaussian_filter(raw_convergence_scaled, sigma=8)

            # Taper out the TPS tail: beyond the station confidence radius the
            # spline extrapolates unbounded and invents offshore convergence.
            grid_conv = np.where(mask, smoothed_conv * _convergence_taper(), np.nan)

            df["Convergence"] = np.nan
            conv_vmax = _convergence_vmax(grid_conv, mask)
            save_map(grid_conv, "PiYG",
                     f"Wind Convergence (×10⁻⁵ s⁻¹)  [+ve = Lift]  ·  scale ±{conv_vmax:g}",
                     f"09_convergence_{tag}.png",
                     df, "Convergence", "", date_label,
                     fixed_vmin=-conv_vmax, fixed_vmax=conv_vmax, is_centered=True)
        except Exception as e:
            log.warning(f"  Failed to render daily convergence for day {day_idx+1}: {e}")

        log.info(f"  ✓ Day {day_idx+1} ({dt_str}) — maps saved.")

    log.info("\n🌱 Step 2a: Rendering native-ensemble anchor plumes (no extra API calls)...")
    try:
        save_anchor_ensemble_plumes(all_city_data, forecast_days, first_date_str, RUN_DATE_STR)
    except Exception as exc:
        log.warning(f"  Anchor plume rendering failed: {exc}")

    log.info("\n📊 Step 2b: Generating Regional Scenario & Outlier-Penalized Probability Matrix...")
    generate_regional_scenario_summary(daily_rows, forecast_days)

    log.info("\n🌪️  Step 3: Triggering GRIB Automation (ECMWF Open Data)...")
    first_day_str = next(iter(forecast_days)).strftime("%Y-%m-%d")
    df_today = pd.DataFrame(daily_rows.get(first_day_str, []))

    ecmwf_url, cycle, step = get_ecmwf_grib_url()
    temp_grib_path = f"temp_ecmwf_{int(time.time())}.grib2"

    try:
        log.info(f"  📥 Downloading ECMWF Open Data GRIB ({cycle}z cycle, +{step}h) once for all maps...")
        with SESSION.get(ecmwf_url, stream=True, timeout=120) as r:
            r.raise_for_status()
            content_type = r.headers.get("Content-Type", "")
            if "html" in content_type.lower():
                raise ValueError("ECMWF returned HTML. Cycle not published yet or URL is invalid.")
            with open(temp_grib_path, "wb") as f:
                for chunk in r.iter_content(chunk_size=65536):
                    f.write(chunk)

        grid_t2m = process_grib_file(temp_grib_path, "2t")
        if grid_t2m is not None:
            if np.nanmax(grid_t2m) > 200: grid_t2m -= 273.15
            grib_date_label = datetime.now().strftime("%d %b %Y") + f"  (ECMWF {cycle}z +{step}h Snapshot)"
            save_map(grid_t2m, "magma_r", "ECMWF Raw Temperature Snapshot (°C)", "00_ecmwf_raw_t2m.png",
                     df_today, "MaxTemp", "°C", grib_date_label)

        grid_mslp = process_grib_file(temp_grib_path, "msl", apply_mask=False)
        if grid_mslp is not None:
            grib_date_label = datetime.now().strftime("%d %b %Y") + f"  (ECMWF {cycle}z +{step}h Snapshot)"
            save_synoptic_map(grid_mslp, "Mean Sea Level Pressure (hPa)", "00_ecmwf_mslp_lpa.png", grib_date_label)

        # [MUGIL v19.3 PATCH] True ECMWF High-Res Convergence Layer (Contoured & Physically Scaled)
        grid_u10 = process_grib_file(temp_grib_path, "u10", apply_mask=False)
        grid_v10 = process_grib_file(temp_grib_path, "v10", apply_mask=False)

        if grid_u10 is not None and grid_v10 is not None:
            log.info("  ✓ Calculating high-resolution ECMWF convergence...")
            
            # Compute physical coordinate spacing in meters
            lat_rad = np.radians(glat)
            dx = dlon_deg * 111139.0 * np.cos(lat_rad)
            dy = dlat_deg * 111139.0

            du_dy_idx, du_dx_idx = np.gradient(grid_u10)
            dv_dy_idx, dv_dx_idx = np.gradient(grid_v10)

            du_dx = du_dx_idx / dx
            dv_dy = dv_dy_idx / dy

            ecmwf_conv = -(du_dx + dv_dy)
            # Scale to standard meteorological units (10^-5 s^-1)
            ecmwf_conv_scaled = ecmwf_conv * 100000.0

            # Increased smoothing to 2.0 to make contour lines flow smoothly across the 0.25 deg grid
            ecmwf_conv_smooth = ndimage.gaussian_filter(ecmwf_conv_scaled, sigma=2.0)

            grib_date_label = datetime.now().strftime("%d %b %Y") + f"  (ECMWF {cycle}z +{step}h Snapshot)"

            # Execute new contour renderer
            save_convergence_contour_map(ecmwf_conv_smooth, "ECMWF True Grid Wind Convergence (10⁻⁵ s⁻¹)",
                                         "00_ecmwf_convergence_snapshot.png", df_today, grib_date_label)

    except Exception as e:
        log.warning(f"  ✘ ECMWF GRIB automation failed or bypassed: {e}")
    finally:
        if os.path.exists(temp_grib_path):
            os.remove(temp_grib_path)
        # cfgrib writes hash-based .idx sidecars; clean up all related index files
        for sidecar in glob.glob(f"{temp_grib_path}*.idx"):
            try:
                os.remove(sidecar)
            except Exception:
                pass

    log.info("\n🌊 Step 4: Generating Oceanic Diagnostics (IOD & Pacific SST for El Niño/La Niña)...")
    try:
        from mugil_sst_maps import generate_ocean_sst_maps
        generate_ocean_sst_maps(OUT_DIR, RUN_TIMESTAMP)
    except Exception as e:
        log.warning(f"  ✘ Ocean SST map generation failed or bypassed: {e}")

    manifest = {
        "version": CACHE_SCHEMA_VERSION,
        "generated": RUN_TIMESTAMP,
        "run_date": RUN_DATE_STR,
        "out_dir": OUT_DIR,
        "cache_file": CACHE_FILE if os.path.exists(CACHE_FILE) else None,
        "staging_cache_file": STAGING_CACHE_FILE if os.path.exists(STAGING_CACHE_FILE) else None,
        "models_configured": list(ENSEMBLE_MODELS.keys()),
        "models_used": sorted((cache_meta.get("coverage") or {}).keys()),
        "mean_only_models": sorted(MEAN_ONLY_MODELS),
        "wn3_source": WN3_SOURCE,
        "wn2_source": WN2_SOURCE,
        "member_counts": cache_meta.get("member_counts", {}),
        "det_only": cache_meta.get("det_only", []),
        "wind_models": cache_meta.get("wind_models", []),
        "coverage": cache_meta.get("coverage", {}),
        "warnings": list(RUN_NOTES),
        "forecast_days": [d.strftime("%Y-%m-%d") for d in forecast_days],
        "artifacts": sorted(
            os.path.basename(p)
            for p in glob.glob(os.path.join(OUT_DIR, "*"))
            if os.path.isfile(p)
        ),
    }
    manifest_path = os.path.join(OUT_DIR, RUN_MANIFEST_FILE)
    try:
        with open(manifest_path, "w", encoding="utf-8") as mf:
            json.dump(_json_safe(manifest), mf, indent=2, ensure_ascii=False)
        log.info(f"  🧾 Run manifest written → {manifest_path}")
    except Exception as exc:
        log.warning(f"  Failed to write run manifest: {exc}")

    log.info(f"\n✅ Pipeline complete → '{OUT_DIR}/'")
