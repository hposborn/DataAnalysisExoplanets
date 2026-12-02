# %%
#######################
# TRANSMISSION RETRIEVALS WITH EXO_SKRYER (DEFAULT: WASP-94 A b, NIRSpec G395H + NIRISS SOSS)
#######################
"""
Retrievals of a JWST transmission spectrum with Exo_Skryer (E. Lee; JAX, correlated-k
opacities, nautilus nested sampling), and Bayesian model comparison of physical ingredients.

Baseline model: isothermal atmosphere; free chemistry (constant abundances of the chosen
molecules in an H2/He background, or for small planets possibly dominating it); a grey cloud
deck; stellar radius and planet gravity fixed at the NASA Exoplanet Archive values; an offset
between datasets when several spectra are fitted together.

Steps
    Find the planet's spectra in the NASA Exoplanet Archive; download the chosen ones
    (by default the most recent spectrum for each requested instrument)
    Baseline retrieval: posterior, best fit and the contribution of each molecule
    Model comparison with Bayes factors (B = Z_1 / Z_2, from the nested-sampling evidences):
        detection of one molecule      baseline vs baseline without that molecule
        haze                           grey cloud deck vs deck + power-law haze
        stellar contamination          baseline vs baseline + unocculted spots/faculae
        chemistry                      free chemistry vs chemical equilibrium
    Summary table of all comparisons

Usage
    From a terminal:   python retrieval_exoskryer.py --planet "WASP-94 A b" --instrument G395H,SOSS
                       python retrieval_exoskryer.py --help        (all options)
    In a notebook / editor with # %% cells: edit NOTEBOOK_SETTINGS below and run the cells.

Setup
    Exo_Skryer (one-off):
        git clone https://github.com/ELeeAstro/Exo_Skryer.git && cd Exo_Skryer
        git checkout d847bb0e02bf9bb86aa596d9c41e6f74801a8b07 && pixi install
    Opacity files (Google Drive link in the Exo_Skryer README) in Exo_Skryer/opac_data/:
        ck/<molecule>_ck_R250.zarr.zip for each molecule, cia/H2-H2_2011.zarr.zip, cia/H2-He_2011.zarr.zip
    Run this script inside the Exo_Skryer environment ('pixi shell'), with EXO_SKRYER_DIR set
    to the Exo_Skryer folder. Each retrieval takes a few minutes on a laptop.
"""

# %%
#######################
# IMPORTS
#######################
import argparse
import json
import os
import re
import subprocess
import sys
import time
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath
from urllib.parse import quote, urlencode

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.special import ndtri_exp

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})

# %%
#######################
# SETTINGS
#######################
# In a notebook, edit these. From a terminal, use the command-line options instead.
NOTEBOOK_SETTINGS = dict(
    planet="WASP-94 A b",
    type="Transmission",
    facility="JWST",                  # part of the facility name; 'all' for any
    instrument="G395H,SOSS",          # part of the instrument name or note; several separated by commas
    reference="",                     # part of the authors or bibcode, e.g. "Carter" or "2024NatAs"
    choice="",                        # row numbers of the spectra to fit, e.g. "0,2"; empty: the most
                                      # recent spectrum for each instrument listed above
    output="spectra",                 # folder for the downloaded spectra
    species="H2O,CO2,CO,CH4,SO2",
    test_molecule="CO2",              # molecule whose detection significance is computed
    atmosphere="auto",                # auto | h2 (H2/He-dominated) | heavy (any composition, e.g. sub-Neptunes)
    tests="haze,stellar,chemistry",   # model comparisons to run (any of these; '' for none)
    nlive=0,                          # nautilus live points (0 = default, 500)
    overwrite=False,                  # True = always start fresh runs (discard earlier results)
    max_resolution=250,               # spectra are binned to at most this R (Exo_Skryer's opacities: R = 250)
)


def get_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--planet", help='Planet name as in the archive, e.g. "WASP-94 A b" or "WASP-39 b"')
    parser.add_argument("--type", help="Spectrum type: Transmission (default), Eclipse, ...")
    parser.add_argument("--facility", help="Part of the facility name; 'all' for any (default: JWST)")
    parser.add_argument("--instrument", help='Part of the instrument name or note; several separated by commas, '
                                             'e.g. "G395H,SOSS"')
    parser.add_argument("--reference", help="Part of the authors or bibcode")
    parser.add_argument("--choice", help='Row numbers of the spectra to fit, e.g. "0,2" (default: most recent per instrument)')
    parser.add_argument("--output", help="Folder for the downloaded spectra")
    parser.add_argument("--species", help="Comma-separated absorbers")
    parser.add_argument("--test-molecule", dest="test_molecule", help="Molecule whose detection significance to compute")
    parser.add_argument("--atmosphere", choices=["auto", "h2", "heavy"],
                        help="auto (default): decide from the planet and spectrum; h2: H2/He-dominated; "
                             "heavy: molecules may dominate (high mean molecular weight)")
    parser.add_argument("--tests", help='Model comparisons to run, e.g. "haze,stellar,chemistry" ("" for none)')
    parser.add_argument("--nlive", type=int, help="nautilus live points (0 = default)")
    parser.add_argument("--overwrite", action="store_true", default=None,
                        help="Start fresh runs even if finished results exist")
    parser.add_argument("--max-resolution", dest="max_resolution", type=float,
                        help="Bin spectra with a higher resolution R to this R (at most 250)")
    in_notebook = "ipykernel" in sys.modules or not sys.argv[0].endswith(".py")
    given = vars(parser.parse_args([] if in_notebook else None))
    args = {k: (given.get(k) if given.get(k) is not None else v) for k, v in NOTEBOOK_SETTINGS.items()}
    args["species"] = [s.strip() for s in str(args["species"]).split(",") if s.strip()]
    args["tests"] = [t.strip() for t in str(args["tests"]).split(",") if t.strip()]
    args["output"] = Path(args["output"])
    args["choice"] = [int(c) for c in str(args["choice"]).split(",") if c.strip() != ""]
    args["max_resolution"] = min(float(args["max_resolution"] or 250), 250.0)
    return argparse.Namespace(**args)


args = get_args()
PLANET_SLUG = re.sub(r"[^A-Za-z0-9]+", "_", args.planet).strip("_")        # e.g. "WASP_94_A_b"
OUTDIR = Path("retrieval_outputs")
OUTDIR.mkdir(exist_ok=True)
print(vars(args))

# Shared priors. The temperature and reference-radius priors are set from the archive values
# once the planet parameters are loaded (see below):
#   T   : log-uniform between T_eq / T_PRIOR_FACTOR and T_eq * T_PRIOR_FACTOR,
#         clipped to MODEL_T_RANGE, the range of the opacity tables
#   R_p : uniform, around the radius seen in transit (set in the atmosphere-check cell)
# R_p is the planet's radius at the reference pressure P_REF_BAR.
P_REF_BAR = 1.0
PRIORS = dict(T=None, R_p=None, log_vmr=(-12.0, -1.0), log_P_cloud=(-6.0, 2.0))
T_PRIOR_FACTOR = 2.0
MODEL_T_RANGE = (100.0, 3000.0)
K_B, AMU = 1.380649e-16, 1.66053907e-24
R_SUN, R_JUP = 6.957e10, 7.1492e9

# %%
#######################
# THE NASA EXOPLANET ARCHIVE: LIST AND DOWNLOAD SPECTRA
#######################
# The archive's 'spectra' table (queried with TAP) describes every published spectrum. The
# spectrum files themselves are served from a temporary workspace that the archive's
# Atmospheric Spectroscopy page creates: we open that page to get a fresh workspace, then
# download the files from it.
BASE = "https://exoplanetarchive.ipac.caltech.edu"


def read_url(url, timeout=120):
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (exoplanet-class)"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read()


def find_spectra(args):
    """Rows of the archive's 'spectra' table matching the planet, type, facility, instrument, reference."""
    planet = args.planet.replace("'", "''")
    query = ("select pl_name, spec_type, facility, instrument, authors, bibcode, "
             f"num_datapoints, note, spec_path from spectra where pl_name='{planet}'")
    rows = json.loads(read_url(BASE + "/TAP/sync?" + urlencode({"query": query, "format": "json"})))

    def has(text, part):
        return part.casefold() in (text or "").casefold()

    matches = [r for r in rows
               if (r.get("spec_type") or "").casefold() == args.type.casefold()
               and (args.facility.casefold() == "all" or has(r.get("facility"), args.facility))
               and any(has(r.get("instrument"), part) or has(r.get("note"), part)
                       for part in [p.strip() for p in args.instrument.split(",")])
               and (has(r.get("authors"), args.reference) or has(r.get("bibcode"), args.reference))]
    matches.sort(key=lambda r: r.get("spec_path") or "")
    print(f"{len(rows)} spectra of {args.planet} in the archive, {len(matches)} matching:")
    for i, r in enumerate(matches):
        print(f"  [{i}] {r['num_datapoints']} points | {r['authors']} | {r['bibcode']} | "
              f"{r['instrument']} | {r['note']}")
    return matches


def publication_year(row):
    """Year of a spectrum's publication, from its bibcode (e.g. 2024NatAs...) or the authors field."""
    for text in (row.get("bibcode") or "", row.get("authors") or ""):
        found = re.search(r"(19|20)\d\d", text)
        if found:
            return int(found.group(0))
    return 0


def select_spectra(matches, args):
    """
    Row numbers of the spectra to fit: those given with --choice, or otherwise the most recent
    spectrum (by publication year, then bibcode) for each comma-separated instrument requested.
    """
    if args.choice:
        return list(args.choice)
    chosen = []
    parts = [p.strip() for p in args.instrument.split(",") if p.strip()] or [""]
    for part in parts:
        candidates = [i for i, r in enumerate(matches)
                      if part.casefold() in ((r.get("instrument") or "") + " " + (r.get("note") or "")).casefold()]
        if not candidates:
            print(f"No spectrum matches '{part}'")
            continue
        best = max(candidates, key=lambda i: (publication_year(matches[i]), matches[i].get("bibcode") or "",
                                              matches[i].get("spec_path") or ""))
        if best not in chosen:
            chosen.append(best)
            print(f"'{part or 'any'}': using [{best}] {matches[best]['authors']} ({matches[best]['bibcode']}), "
                  f"the most recent of {len(candidates)}")
    return chosen


def download_spectra(matches, output):
    """Download the spectrum files (skipping those already present); returns their local paths."""
    output.mkdir(parents=True, exist_ok=True)
    paths, workspace = [], None
    for row in matches:
        path = PurePosixPath(row["spec_path"])
        if path.is_absolute() or ".." in path.parts or path.suffix.lower() != ".tbl":
            raise ValueError(f"Unexpected spectrum path: {path}")
        destination = output / path.name
        paths.append(destination)
        if destination.exists():
            continue
        if workspace is None:
            page = read_url(BASE + "/cgi-bin/atmospheres/nph-firefly?atmospheres").decode("utf-8")
            found = re.search(r"FF_InitPage\s*\(\s*'[^']+'\s*,\s*'(/workspace/[^']+)'", page)
            if not found:
                raise RuntimeError("Could not find the archive's download workspace: the page layout may "
                                   f"have changed. Download {path.name} by hand into {output.resolve()}.")
            workspace = found.group(1)
        content = read_url(BASE + workspace + "/atmospheres/tab1/data/" + quote(str(path), safe="/"))
        if content[:2000].lstrip().lower().startswith(b"<"):
            raise RuntimeError(f"Got a web page instead of {path.name}: download it by hand into {output.resolve()}.")
        destination.write_bytes(content)
        print("Downloaded", destination)
    return paths


def read_spectrum(path):
    """
    Read an archive spectrum file (IPAC table): wavelength, half bin width [um], depth, error.
    The depth unit is read from the file's units line (archive files give the depth in %).
    """
    from astropy.io import ascii as astropy_ascii
    table = astropy_ascii.read(path, format="ipac")
    spec = table.to_pandas()
    cols = {c.lower(): c for c in spec.columns}

    def col(*keys):
        return next((cols[c] for c in cols if all(k in c for k in keys)), None)

    def unit_scale(name):
        """Factor converting a column to a plain fraction, from its unit (None if no unit given)."""
        unit = str(table[name].unit or "").strip().lower()
        if unit in ("%", "percent", "pct"):
            return 1e-2
        if unit == "ppm":
            return 1e-6
        if unit in ("", "none"):
            return None
        return 1.0

    wl = spec[col("wave")].to_numpy(float)
    order = np.argsort(wl)                                             # half widths from neighbouring points
    ws = wl[order]
    edges = np.concatenate([[ws[0] - (ws[1] - ws[0]) / 2], (ws[1:] + ws[:-1]) / 2, [ws[-1] + (ws[-1] - ws[-2]) / 2]])
    half_from_spacing = np.empty_like(wl)
    half_from_spacing[order] = np.diff(edges) / 2
    bw = col("bandwidth")
    if bw and not np.all(np.isnan(spec[bw].to_numpy(float))):
        half = spec[bw].to_numpy(float) / 2                            # BANDWIDTH = full bin width
        half = np.where(np.isfinite(half) & (half > 0), half, half_from_spacing)   # fill missing values
    else:
        if bw:
            print(f"Note: {bw} is empty in {Path(path).name} (native-resolution spectrum); "
                  "bin widths taken from the spacing of the points.")
        half = half_from_spacing
    dep_cols = [c for c in spec.columns if "trandep" in c.lower() and not c.lower().endswith(("err1", "err2", "lim"))]
    if dep_cols:
        name = dep_cols[0]
        depth = spec[name].to_numpy(float)
        err = (np.abs(spec[name + "ERR1"].to_numpy(float)) + np.abs(spec[name + "ERR2"].to_numpy(float))) / 2
        scale = unit_scale(name)
        if scale is None:                                             # no unit in the file
            scale = 1e-2
            print(f"Note: no unit for {name} in {Path(path).name}; assuming % (checked against the "
                  "planet parameters below).")
        print(f"Depth column {name} read with unit '{table[name].unit}' (x {scale:g})")
        depth, err = depth * scale, err * scale
    else:
        name = col("ratror")
        k = spec[name].to_numpy(float)
        k_err = (np.abs(spec[name + "ERR1"].to_numpy(float)) + np.abs(spec[name + "ERR2"].to_numpy(float))) / 2
        depth, err = k**2, 2 * k * k_err
    data = pd.DataFrame({"wl": wl, "half_width": half, "depth": depth, "err": err})
    return data.dropna().sort_values("wl").reset_index(drop=True)


def spectral_resolution(d):
    """Median resolving power R = lambda / (bin width) of a spectrum."""
    return float(np.median(d["wl"] / (2 * d["half_width"])))


def bin_spectrum(d, R):
    """
    Bin a spectrum to resolving power R (bins of constant width in ln lambda, dln = 1/R).
    Depths are averaged with inverse-variance weights; each new bin spans the original bins in it.
    Assumes independent errors between points (correlated noise is not accounted for).
    """
    lo_all, hi_all = (d["wl"] - d["half_width"]).min(), (d["wl"] + d["half_width"]).max()
    edges = np.exp(np.arange(np.log(lo_all), np.log(hi_all) + 1 / R, 1 / R))
    idx = np.digitize(d["wl"], edges) - 1
    rows = []
    for b in np.unique(idx):
        g = d[idx == b]
        w = 1 / g["err"] ** 2
        lo, hi = (g["wl"] - g["half_width"]).min(), (g["wl"] + g["half_width"]).max()
        rows.append(dict(wl=(lo + hi) / 2, half_width=(hi - lo) / 2,
                         depth=float(np.sum(w * g["depth"]) / np.sum(w)), err=float(1 / np.sqrt(np.sum(w)))))
    return pd.DataFrame(rows)


matches = find_spectra(args)
if not matches:
    raise SystemExit("No matching spectra: relax --instrument / --reference / --facility.")
CHOSEN = select_spectra(matches, args)
if not CHOSEN:
    raise SystemExit("No spectra selected.")
files = dict(zip(CHOSEN, download_spectra([matches[i] for i in CHOSEN], args.output)))

# One or several spectra. Several are fitted together: each extra dataset gets a free offset
# (a constant added to the model depths, in ppm, relative to the first dataset), because
# different instruments and visits rarely agree exactly in absolute depth (systematics, limb
# darkening, stellar activity). The data stay grouped by dataset (dataset 0 first).
parts, DATASETS = [], []
for k, i in enumerate(CHOSEN):
    d = read_spectrum(files[i])
    R_native = spectral_resolution(d)
    R_max = args.max_resolution            # Exo_Skryer's correlated-k opacities are tabulated at R = 250
    if R_native > R_max:
        n_before = len(d)
        d = bin_spectrum(d, R_max)
        print(f"Binned {files[i].name} from R ~ {R_native:.0f} ({n_before} points) to R = {R_max:.0f} ({len(d)} points)")
    d["dataset"] = k
    parts.append(d)
    short = (matches[i].get("note") or matches[i].get("instrument") or "").split(",")[0].strip()
    DATASETS.append(dict(index=k, row=i, file=files[i].name, label=f"{short} ({matches[i]['authors']})"))
    print(f"\nDataset {k}: [{i}] {files[i].name}: {len(d)} points, {d['wl'].min():.2f}-{d['wl'].max():.2f} um")
data = pd.concat(parts, ignore_index=True)
OFFSET_NAMES = [f"offset_{k}" for k in range(1, len(DATASETS))]       # dataset 0 is the reference
LABEL = f"{args.planet}: " + " + ".join(d["label"] for d in DATASETS)

# %%
#######################
# PLANET AND STAR PARAMETERS FROM THE ARCHIVE
#######################
# The stellar radius and the planet's mass and radius come from the archive's 'pscomppars'
# table (one row per planet, combining the most complete set of published values). They fix
# the stellar radius and the surface gravity, g = G M_p / R_p^2, in every backend, and centre
# the prior on the planet's reference radius.
G_CGS, M_JUP_G, R_JUP_CM = 6.674e-8, 1.898e30, 7.1492e9
K_B_CGS = 1.380649e-16
MOLAR_MASS = {"H2O": 18.015, "CO2": 44.01, "CO": 28.01, "CH4": 16.04, "SO2": 64.07, "NH3": 17.03, "N2": 28.01,
              "C2H4": 28.05, "C2H2": 26.04, "HCN": 27.03, "H2S": 34.08, "OCS": 60.07, "PH3": 34.00}
GAS_MASS = {"H2": 2.016, "He": 4.0026}


def planet_parameters(planet):
    planet_sql = planet.replace("'", "''")
    query = ("select pl_name, pl_radj, pl_radjerr1, pl_radjerr2, pl_bmassj, pl_bmassjerr1, pl_bmassjerr2, "
             f"pl_eqt, st_rad, st_raderr1, st_raderr2, st_mass, st_teff from pscomppars where pl_name='{planet_sql}'")
    rows = json.loads(read_url(BASE + "/TAP/sync?" + urlencode({"query": query, "format": "json"})))
    if not rows:
        raise ValueError(f"{planet} not found in the archive's pscomppars table (check the name).")
    row = rows[0]
    missing = [k for k in ["pl_radj", "pl_bmassj", "st_rad", "pl_eqt"] if row.get(k) is None]
    if missing:
        raise ValueError(f"The archive has no value for {missing} for {planet}.")
    return row


planet_row = planet_parameters(args.planet)
R_STAR_RSUN = float(planet_row["st_rad"])
R_P_GUESS_RJUP = float(planet_row["pl_radj"])
M_P_MJUP = float(planet_row["pl_bmassj"])
LOG_G_CGS = float(np.log10(G_CGS * M_P_MJUP * M_JUP_G / (R_P_GUESS_RJUP * R_JUP_CM) ** 2))
T_EQ = float(planet_row["pl_eqt"])
T_STAR = float(planet_row["st_teff"]) if planet_row.get("st_teff") is not None else None
T_lo, T_hi = T_EQ / T_PRIOR_FACTOR, T_EQ * T_PRIOR_FACTOR
PRIORS["T"] = (round(max(T_lo, MODEL_T_RANGE[0])), round(min(T_hi, MODEL_T_RANGE[1])))
if PRIORS["T"] != (round(T_lo), round(T_hi)):
    print(f"  (temperature prior {T_lo:.0f}-{T_hi:.0f} K clipped to the opacity tables' range {MODEL_T_RANGE})")

print(f"{args.planet} (NASA Exoplanet Archive, pscomppars):")
print(f"  R_star = {R_STAR_RSUN:.3f} R_sun   (+{planet_row.get('st_raderr1')}/{planet_row.get('st_raderr2')})")
print(f"  R_p    = {R_P_GUESS_RJUP:.3f} R_jup   (+{planet_row.get('pl_radjerr1')}/{planet_row.get('pl_radjerr2')})")
print(f"  M_p    = {M_P_MJUP:.3f} M_jup   (+{planet_row.get('pl_bmassjerr1')}/{planet_row.get('pl_bmassjerr2')})")
print(f"  log g  = {LOG_G_CGS:.2f} (cgs),  T_eq = {planet_row.get('pl_eqt')} K")
print(f"  prior on the temperature (log-uniform): {PRIORS['T'][0]}-{PRIORS['T'][1]} K")
# Sanity check of the depth units: the observed depths should be within a factor of a few of
# (R_p/R_star)^2. A ratio near 100 or 10^4 means a unit was misread (%, ppm, fraction).
expected_depth = (R_P_GUESS_RJUP * R_JUP_CM / (R_STAR_RSUN * 6.957e10)) ** 2
for k in range(len(DATASETS)):
    rows = data["dataset"] == k
    ratio = data.loc[rows, "depth"].median() / expected_depth
    for factor in (1e-2, 1e2, 1e-4, 1e4, 1e-6, 1e6):
        if 0.3 < ratio * factor < 3:
            print(f"  WARNING: dataset {k} depths are {ratio:.3g} x (R_p/R_star)^2: a unit error. "
                  f"Rescaling them by {factor:g}.")
            data.loc[rows, ["depth", "err"]] *= factor
            break
    else:
        if not 0.3 < ratio < 3:
            print(f"  WARNING: dataset {k} depths are {ratio:.3g} x (R_p/R_star)^2: check the spectrum.")
print(f"  expected depth (R_p/R_star)^2 = {1e2 * expected_depth:.4g} %"
      f"   (observed: {1e2 * data['depth'].min():.4g}-{1e2 * data['depth'].max():.4g} %)")

# %%
#######################
# WHAT KIND OF ATMOSPHERE? (MEAN MOLECULAR WEIGHT CHECK)
#######################
# The default model is an H2/He atmosphere (mean molecular weight mu ~ 2.3) with molecules as
# traces. Smaller planets can instead have heavy atmospheres (water, CO2, ...; mu up to ~44).
# Mass, radius and T_eq alone cannot tell which (the same degeneracy as for interiors), but
# two checks help:
#   1. Planet size: below ~4 Earth radii (sub-Neptunes and smaller) heavy atmospheres occur;
#      gas giants, whose bulk is H2/He, have H2/He-dominated atmospheres.
#   2. Feature size: a clear H2/He atmosphere gives features spanning several scale heights
#      H = k T / (mu m_H g). Much smaller features point to a larger mu OR to clouds (both
#      shrink features), so 2.3 x (expected span / observed span) is only an upper limit on mu.
# Automatic choice: heavy below 4 R_earth; between 4 and 8 R_earth only if the features are
# strongly muted (apparent mu > 4); H2/He for giants (muted features there mean clouds).
# Heavy mode includes H2/He-dominated atmospheres as a special case, so choosing it when
# unsure costs little: the retrieved mu then tells which the data prefer.
# In 'heavy' mode each molecule may make up to 100% of the atmosphere, H2/He becomes an
# optional filler, and mu follows from the retrieved composition. Every backend reports it.
R_EARTH_CM, M_H_G = 6.371e8, 1.6735e-24
SCALE_HEIGHTS_CLEAR = 4.0         # typical feature span of a clear H2/He atmosphere [scale heights]
SUBNEPTUNE_RADIUS = 4.0           # R_earth: below this, heavy mode
GIANT_RADIUS = 8.0                # R_earth: above this, H2/He mode
MUTED_MU = 4.0                    # apparent mu above which Neptune-sized planets get heavy mode

g_cgs = 10**LOG_G_CGS
R_p_obs = np.sqrt(data["depth"].median()) * R_STAR_RSUN * 6.957e10           # planet radius seen in transit
one_H_depth = 2 * R_p_obs * (K_B_CGS * T_EQ / (2.3 * M_H_G * g_cgs)) / (R_STAR_RSUN * 6.957e10) ** 2
span = np.percentile(data["depth"], 95) - np.percentile(data["depth"], 5)
noise = 3.3 * data["err"].median()                                           # 5-95% span of pure noise
observed_span = np.sqrt(max(span**2 - noise**2, 0.0))
mu_apparent = 2.3 * SCALE_HEIGHTS_CLEAR * one_H_depth / max(observed_span, 1e-12)
R_p_earth = R_P_GUESS_RJUP * R_JUP_CM / R_EARTH_CM

print(f"Planet radius {R_p_earth:.2f} R_earth; one H2/He scale height = {1e6 * one_H_depth:.0f} ppm in depth")
print(f"Observed feature span {1e6 * observed_span:.0f} ppm (noise removed) = "
      f"{observed_span / one_H_depth:.1f} H2/He scale heights -> apparent mu <~ {mu_apparent:.1f}")
if args.atmosphere == "auto":
    if R_p_earth < SUBNEPTUNE_RADIUS:
        HEAVY_ATMOSPHERE, why = True, f"R_p < {SUBNEPTUNE_RADIUS:.0f} R_earth: sub-Neptune or smaller"
    elif R_p_earth < GIANT_RADIUS and mu_apparent > MUTED_MU:
        HEAVY_ATMOSPHERE, why = True, "Neptune-sized with strongly muted features"
    else:
        HEAVY_ATMOSPHERE, why = False, ("gas giant" if R_p_earth >= GIANT_RADIUS else "Neptune-sized") \
            + (", features muted: probably clouds" if mu_apparent > 3 else "")
    print(f"Atmosphere mode: {'heavy' if HEAVY_ATMOSPHERE else 'h2 (H2/He-dominated)'} ({why})")
else:
    HEAVY_ATMOSPHERE = args.atmosphere == "heavy"
    print("Atmosphere mode (set by hand):", args.atmosphere)

# Prior on the reference radius R_p (at P_REF_BAR). The transit radius forms around ~1 mbar,
# so the reference level lies up to ~ln(P_REF / 1e-5 bar) scale heights below it. The prior
# spans from 12 H2/He scale heights below the transit radius to 3 above (never below half of
# it), which is wide enough for clear H2/He atmospheres and for heavy or cloudy ones.
H_h2 = K_B_CGS * T_EQ / (2.3 * M_H_G * g_cgs)
R_lo = max(0.5 * R_p_obs, R_p_obs - 12 * H_h2)
R_hi = R_p_obs + 3 * H_h2
PRIORS["R_p"] = (round(R_lo / R_JUP_CM, 4), round(R_hi / R_JUP_CM, 4))
print(f"Transit radius {R_p_obs / R_JUP_CM:.3f} R_jup; prior on R_p (radius at {P_REF_BAR:g} bar): "
      f"{PRIORS['R_p'][0]}-{PRIORS['R_p'][1]} R_jup")

# Offsets between datasets: uniform, +- 10 x the dataset's median error (at least 200 ppm)
PRIORS["offsets"] = {}
for k, name in enumerate(OFFSET_NAMES, start=1):
    width = max(200.0, 10 * 1e6 * data.loc[data["dataset"] == k, "err"].median())
    PRIORS["offsets"][name] = (-round(width), round(width))
if OFFSET_NAMES:
    print("Offset priors [ppm, added to the model for that dataset]:", PRIORS["offsets"])

# Abundance priors
PRIORS["log_vmr"] = (-12.0, 0.0) if HEAVY_ATMOSPHERE else (-12.0, -1.0)


def add_mean_molecular_weight(result, fixed=None, filler_mu=2.33):
    """Add mu (mean molecular weight) to a result's samples and best fit, from the composition
    (free-chemistry results only: equilibrium models have no abundance parameters)."""
    fixed = fixed or {}
    if not all(f"log_{sp}" in result.samples for sp in result.species):
        return result
    def mu_of(row):
        x = {sp: 10.0 ** row[f"log_{sp}"] for sp in result.species}
        filler = 1.0 - sum(x.values()) - sum(fixed.values())
        return (sum(x[sp] * MOLAR_MASS[sp] for sp in x) + sum(f * GAS_MASS[g] for g, f in fixed.items())
                + max(filler, 0.0) * filler_mu)
    result.samples["mu"] = result.samples.apply(mu_of, axis=1)
    result.best["mu"] = mu_of(result.best)
    return result


# %%
#######################
# PLOT THE SPECTRUM
#######################
FEATURES = [("H2O", 1.4), ("H2O", 1.9), ("H2O", 2.7), ("CH4", 3.3), ("SO2", 4.05), ("CO2", 4.3), ("CO", 4.7)]


DATA_COLORS = ["k", "tab:brown", "tab:olive", "tab:cyan"]
DISPLAY_RESOLUTION = 100          # high-resolution data and models are shown binned to this R (display only)


def displayed_datasets(data, offsets=None):
    """
    For each dataset: the fitted points (offset removed) and the points to display on top,
    binned to DISPLAY_RESOLUTION if the data have a higher resolution.
    """
    out = []
    for k, info in enumerate(DATASETS):
        d = data[data["dataset"] == k].copy()
        shift = 1e-6 * (offsets or {}).get(f"offset_{k}", 0.0)
        d["depth"] = d["depth"] - shift
        high_res = spectral_resolution(d) > 1.5 * DISPLAY_RESOLUTION
        out.append(dict(k=k, info=info, shift=shift, raw=d,
                        shown=bin_spectrum(d, DISPLAY_RESOLUTION) if high_res else d, binned=high_res))
    return out


def plot_data(ax, data, offsets=None):
    """
    Plot each dataset in its own colour, with offsets (ppm, model convention) removed. High-resolution
    data are drawn faintly in the background, with the same data binned to DISPLAY_RESOLUTION on top
    (binning for display only: the fits use the full data). Returns the displayed depths.
    """
    shown_depths = []
    for ds in displayed_datasets(data, offsets):
        color = DATA_COLORS[ds["k"] % len(DATA_COLORS)]
        label = ds["info"]["label"] + (f" (shifted {-1e6 * ds['shift']:+.0f} ppm)" if ds["shift"] else "")
        if ds["binned"]:
            r = ds["raw"]
            ax.errorbar(r["wl"], 1e2 * r["depth"], yerr=1e2 * r["err"], fmt="o", ms=1.5, color=color,
                        alpha=0.15, elinewidth=0.5, zorder=2)
            label += f", binned to R = {DISPLAY_RESOLUTION}"
        d = ds["shown"]
        ax.errorbar(d["wl"], 1e2 * d["depth"], xerr=d["half_width"], yerr=1e2 * d["err"], fmt="o", ms=3.5,
                    color=color, mec="white", mew=0.5, zorder=5, label=label)
        shown_depths.append(d["depth"].to_numpy())
    for name, wl in FEATURES:
        if data["wl"].min() < wl < data["wl"].max():
            ax.axvline(wl, color="gray", lw=0.6, ls=":")
            ax.text(wl, 0.99, name, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=8)
    ax.set_xlabel("Wavelength [um]")
    ax.set_ylabel("Transit depth [%]")
    return np.concatenate(shown_depths)


def to_display(wl, y, R=DISPLAY_RESOLUTION):
    """Average a model curve into bins of resolution R (only if it is sampled more finely than that)."""
    wl, y = np.asarray(wl, float), np.asarray(y, float)
    edges = np.exp(np.arange(np.log(wl.min()), np.log(wl.max()) + 1 / R, 1 / R))
    idx = np.digitize(wl, edges) - 1
    if np.bincount(idx).max() <= 1:
        return wl, y
    bins = np.unique(idx)
    return (np.array([wl[idx == b].mean() for b in bins]), np.array([y[idx == b].mean() for b in bins]))


fig, ax = plt.subplots(figsize=(10, 4))
plot_data(ax, data)
ax.set_title(LABEL, fontsize=10)
if len(DATASETS) > 1:
    ax.legend(fontsize=8)
plt.show()

# %%
#######################
# SHARED TOOLS: RESULTS, SIGNIFICANCE, CORNER PLOT, CONTRIBUTIONS
#######################
COMMON_UNITS = {"T": "T [K]", "R_p": "R_p [R_J]", "log_P_cloud": "log P_cloud [bar]", "mu": "mu [amu]"}


@dataclass
class Result:
    """A retrieval result in common units, whatever the backend."""
    backend: str
    species: list
    samples: pd.DataFrame          # columns: T, R_p, log_<species>, log_P_cloud
    logz: float
    logz_err: float
    best: dict = field(default_factory=dict)        # best-fit parameters in common units
    native: object = None                           # the run folder
    variant: dict = field(default_factory=dict)     # model ingredients (cloud, chemistry, contamination)
    name: str = ""


def detection_sigma(ln_B):
    """ln(Bayes factor) -> 'sigma' (Benneke & Seager 2013): B = -1/(e p ln p), sigma = sqrt(2) erfcinv(p)."""
    if ln_B <= 0:
        return 0.0
    x = brentq(lambda x: -1 - x - np.log(-x) - ln_B, -1e6, -1 - 1e-12)      # x = ln p
    return float(-ndtri_exp(x - np.log(2)))


def summarise(result):
    q = result.samples.quantile([0.16, 0.5, 0.84]).T
    q.columns = ["16%", "50%", "84%"]
    print(f"\n{result.name or result.backend}: ln Z = {result.logz:.2f} +- {result.logz_err:.2f}")
    print(q.round(3).to_string())


def corner_plot(result):
    try:
        import corner
    except ImportError:
        print("Install 'corner' for corner plots")
        return
    labels = [COMMON_UNITS.get(c, c.replace("log_", "log X_") if c.startswith("log_") else
                               c.replace("offset_", "offset ") + " [ppm]" if c.startswith("offset_") else c)
              for c in result.samples.columns]
    corner.corner(result.samples.to_numpy(), labels=labels, show_titles=True, title_fmt=".2f",
                  quantiles=[0.16, 0.5, 0.84])
    plt.suptitle(f"{result.backend}: posterior", y=1.02)
    plt.show()


def contribution_plot(backend, result, data):
    """
    Best-fit spectrum on top of the data, with the spectrum each molecule would produce on its
    own (the others' opacity switched off) as shaded regions, and the continuum (H2/He scattering
    and absorption plus the cloud deck) in grey. Models and high-resolution data are shown at
    DISPLAY_RESOLUTION (display only).
    """
    wl, full = backend.spectrum(result, opacity_species=result.species)
    _, cont = backend.spectrum(result, opacity_species=[])
    wl_s, full_s = to_display(wl, full)
    _, cont_s = to_display(wl, cont)
    colors = dict(zip(["H2O", "CO2", "CO", "CH4", "SO2"], ["tab:blue", "tab:red", "tab:green", "tab:purple", "tab:orange"]))
    fig, ax = plt.subplots(figsize=(11, 5))
    shown = plot_data(ax, data, offsets=result.best)
    floor = 1e2 * min(np.nanmin(cont_s), np.nanmin(shown)) - 0.02 * 1e2 * np.ptp(shown)
    top = 1e2 * max(np.nanmax(full_s), np.nanmax(shown)) + 0.15 * 1e2 * np.ptp(shown)
    ax.fill_between(wl_s, floor, 1e2 * cont_s, color="0.6", alpha=0.35, label="continuum + cloud", zorder=1)
    for sp in result.species:
        _, d = backend.spectrum(result, opacity_species=[sp])
        _, d_s = to_display(wl, d)
        ax.fill_between(wl_s, 1e2 * cont_s, 1e2 * np.maximum(d_s, cont_s), color=colors.get(sp), alpha=0.3,
                        label=sp, zorder=1)
    ax.plot(wl_s, 1e2 * full_s, color="k", lw=1.5, label="best fit (all)", zorder=4)
    ax.set_ylim(floor, top)
    ax.set_title(f"{LABEL}: best fit ({result.name}) and molecular contributions", fontsize=10)
    ax.legend(ncol=4, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13))
    fig.tight_layout()
    plt.show()


# %%
#######################
# EXO_SKRYER: MODEL VARIANTS, RUNS AND RESULTS
#######################
# Every model is an Exo_Skryer configuration. Ingredients that can be switched:
#   species        the absorbing molecules
#   cloud          "deck": grey opaque cloud deck (log_10_p_deck)
#                  "deck_haze": deck + haze with opacity a sigma_0 (lambda / 0.35 um)^gamma per
#                  molecule (POSEIDON's parameterisation; a = 10^log_10_a_haze relative to H2
#                  Rayleigh scattering, gamma = gamma_haze, -4 is Rayleigh-like)
#   chemistry      "free": constant abundances (log_10_f_<molecule>)
#                  "equilibrium": chemical equilibrium from metallicity M_to_H [dex] and C_to_O
#                  (Exo_Skryer's rate_ce; network of C, H, O, N: no sulphur species such as SO2)
#   contamination  unocculted spots or faculae on the star (see contaminated_forward_model)
# Exo_Skryer runs from the command line; models with stellar contamination run here, through
# Exo_Skryer's own forward model, nautilus driver and likelihood, so all evidences are comparable.
EXO_SKRYER_DIR = Path(os.environ.get("EXO_SKRYER_DIR", "Exo_Skryer")).resolve()
HAZE_PRIORS = dict(log_10_a_haze=(-4.0, 8.0), gamma_haze=(-20.0, 2.0))
EQUILIBRIUM_PRIORS = dict(M_to_H=(-1.5, 3.0), C_to_O=(0.1, 2.0))
EQUILIBRIUM_SPECIES = {"H2O", "CO2", "CO", "CH4", "NH3", "HCN", "C2H2", "C2H4"}   # made by rate_ce (C, H, O, N)
HET_FRACTION_PRIOR = (0.0, 0.5)                  # covering fraction of unocculted spots/faculae
HET_TEMPERATURE_PRIOR = (0.5, 1.2)               # their temperature, as a fraction of T_star (<1 spots, >1 faculae)


def contaminated_forward_model(fm, obs, T_star):
    """
    Exo_Skryer's forward model multiplied by the transit-light-source factor (Rackham et al. 2018):
        depth_observed = depth_planet / (1 - f_het (1 - S_het / S_phot))
    with a fraction f_het of the stellar disc (outside the transit chord) at temperature T_het, and
    blackbody spectra for S_het and S_phot. Spots (T_het < T_star) deepen the transit most at short
    wavelengths, mimicking or hiding a Rayleigh-like slope and molecular features.
    """
    import jax.numpy as jnp
    wl_cm = jnp.asarray(obs["wl"], dtype=float) * 1e-4
    c2 = 1.4387769                                # h c / k [cm K]

    def fm_contaminated(params):
        ratio = jnp.expm1(c2 / (wl_cm * T_star)) / jnp.expm1(c2 / (wl_cm * params["T_het"]))   # B(T_het)/B(T_star)
        return fm(params) / (1.0 - params["f_het"] * (1.0 - ratio))
    return fm_contaminated


def contamination_factor(wl_um, f_het, T_het, T_star):
    """Same factor with numpy, for plots."""
    c2 = 1.4387769
    ratio = np.expm1(c2 / (wl_um * 1e-4 * T_star)) / np.expm1(c2 / (wl_um * 1e-4 * T_het))
    return 1.0 / (1.0 - f_het * (1.0 - ratio))


def read_posterior_netcdf(path):
    """
    Posterior samples from an ArviZ NetCDF file as a DataFrame (one row per sample), whatever
    the ArviZ version. Only parameters with one value per sample are kept.
    """
    import xarray as xr
    try:
        ds = xr.open_dataset(path, group="posterior")
    except Exception:
        import arviz as az
        node = az.from_netcdf(path).posterior
        ds = node.to_dataset() if hasattr(node, "to_dataset") else node
    sample_dims = {"chain", "draw", "sample"}
    scalar_vars = [v for v in ds.data_vars if set(ds[v].dims) <= sample_dims]
    return ds[scalar_vars].to_dataframe().reset_index(drop=True)


class ExoSkryer:
    NLAY = 40
    COMPLETE_MARKER = "run_complete.txt"

    def __init__(self, data, nlive=0):
        self.data, self.nlive = data, nlive or 500
        self.opac = EXO_SKRYER_DIR / "opac_data"
        self.dir = (OUTDIR / "exoskryer" / PLANET_SLUG).resolve()      # one folder per planet
        self.dir.mkdir(parents=True, exist_ok=True)
        need = [self.opac / "ck" / "wl_ck_R250.txt"] + [self.opac / "ck" / f"{sp}_ck_R250.zarr.zip" for sp in args.species] \
            + [self.opac / "cia" / "H2-H2_2011.zarr.zip", self.opac / "cia" / "H2-He_2011.zarr.zip"]
        missing = [str(f) for f in need if not f.exists()]
        if missing:
            raise FileNotFoundError("Exo_Skryer opacity files missing:\n  " + "\n  ".join(missing))
        lines = ["# wavelength_um half_bin_width_um transit_depth uncertainty response_mode offset_group"]
        lines += [f"{r['wl']:.5f} {r['half_width']:.6f} {r['depth']:.10f} {r['err']:.10f} boxcar set{int(r['dataset'])}"
                  for _, r in data.iterrows()]
        self.obs_text = "\n".join(lines) + "\n"
        self._models = {}

    # ---------------------------------------------------------------- configuration
    def config(self, species, obs_path, cloud="deck", chemistry="free", contamination=False):
        """The YAML configuration text of one model."""
        def prior(name, lo, hi, init, dist="uniform", transform="logit"):
            return f"  - {{ name: {name}, dist: {dist}, low: {lo}, high: {hi}, transform: {transform}, init: {init} }}"

        line = "\n".join(f"    - {{species: {sp}, path: {self.opac / 'ck' / f'{sp}_ck_R250.zarr.zip'}}}" for sp in species)
        if chemistry == "free":
            chem = "constant_vmr"
            chem_params = [prior(f"log_10_f_{sp}", *PRIORS["log_vmr"], -5) for sp in species]
        else:
            chem = "rate_ce"
            chem_params = [prior("M_to_H", *EQUILIBRIUM_PRIORS["M_to_H"], 0.0),
                           prior("C_to_O", *EQUILIBRIUM_PRIORS["C_to_O"], 0.55)]
        cloud_params = [prior("log_10_p_deck", *PRIORS["log_P_cloud"], -2.0)]
        if cloud == "deck_haze":
            cloud_params += [prior("log_10_a_haze", *HAZE_PRIORS["log_10_a_haze"], 0.0),
                             prior("gamma_haze", *HAZE_PRIORS["gamma_haze"], -4.0)]
        extra = []
        if contamination:
            extra = [prior("f_het", *HET_FRACTION_PRIOR, 0.05),
                     prior("T_het", round(HET_TEMPERATURE_PRIOR[0] * T_STAR), round(HET_TEMPERATURE_PRIOR[1] * T_STAR),
                           round(0.9 * T_STAR))]
        # Exo_Skryer needs an offset parameter for every dataset (offset group); the reference
        # dataset (set0) gets one fixed at zero. Exo_Skryer adds offsets [ppm] to the DATA.
        offsets = []
        if OFFSET_NAMES:
            offsets = ["  - { name: offset_set0, dist: delta, value: 0.0, transform: identity, init: 0.0 }"]
            offsets += [prior(f"offset_set{n.split('_')[1]}", -PRIORS["offsets"][n][1], -PRIORS["offsets"][n][0], 0.0)
                        for n in OFFSET_NAMES]
        nasa9 = f"\n  nasa9: {EXO_SKRYER_DIR / 'NASA9'}/" if chemistry != "free" else ""
        params = "\n".join([
            f"  - {{ name: R_s, dist: delta, value: {R_STAR_RSUN}, transform: identity, init: {R_STAR_RSUN} }}",
            "  - { name: p_bot, dist: delta, value: 100.0, transform: identity, init: 100.0 }",
            "  - { name: p_top, dist: delta, value: 1e-08, transform: identity, init: 1e-08 }",
            f"  - {{ name: log_10_p_ref, dist: delta, value: {np.log10(P_REF_BAR):.4f}, transform: identity, "
            f"init: {np.log10(P_REF_BAR):.4f} }}",
            f"  - {{ name: log_10_g, dist: delta, value: {LOG_G_CGS}, transform: identity, init: {LOG_G_CGS} }}",
            prior("R_p", *PRIORS["R_p"], round(0.5 * (PRIORS["R_p"][0] + PRIORS["R_p"][1]), 4)),
            prior("T_iso", *PRIORS["T"], round(float(np.sqrt(PRIORS["T"][0] * PRIORS["T"][1])), 1),
                  dist="log_uniform", transform="log"),
            *chem_params, *cloud_params, *extra, *offsets])
        return f"""# {args.planet}: species {species}, cloud {cloud}, chemistry {chemistry}, stellar contamination {contamination}
# (stellar contamination is applied by the retrieval script, T_star = {T_STAR} K)
data:
  obs: {obs_path}
  obs_east: None
  obs_west: None
  stellar: None{nasa9}
physics:
  nlay: {self.NLAY}
  vert_Tp: isothermal
  vert_alt: p_ref
  vert_chem: {chem}
  vert_mu: dynamic
  vert_cloud: none
  opac_line: ck
  opac_ray: ck
  opac_cia: ck
  opac_cloud: {cloud}
  opac_special: None
  rt_scheme: transit_1d
  contri_func: False
  refraction: None
opac:
  wl_master: {self.opac / 'ck' / 'wl_ck_R250.txt'}
  full_grid: False
  ck: True
  ck_mix: TRANS
  line:
{line}
  ray:
    - {{species: H2}}
    - {{species: He}}
  cia:
    - {{species: H2-H2, path: {self.opac / 'cia' / 'H2-H2_2011.zarr.zip'}}}
    - {{species: H2-He, path: {self.opac / 'cia' / 'H2-He_2011.zarr.zip'}}}
  special: None
  cloud: None
params:
{params}
sampling:
  engine: nautilus
  nautilus:
    n_live: {self.nlive}
    f_live: 0.1
    n_eff: 2000
    discard_exploration: false
    equal_weight: true
    verbose: true
    seed: 42
runtime:
  platform: cpu
  cuda_visible_devices: 0
  threads: {os.cpu_count() or 4}
"""

    # ---------------------------------------------------------------- running
    @classmethod
    def _is_complete(cls, run_dir):
        if not ((run_dir / "evidence.json").exists() and (run_dir / "posterior.nc").exists()):
            return False
        if (run_dir / cls.COMPLETE_MARKER).exists():
            return True
        try:
            json.loads((run_dir / "evidence.json").read_text())
            return len(read_posterior_netcdf(run_dir / "posterior.nc")) > 0
        except Exception:
            return False

    @staticmethod
    def _run_cli(cfg_path, log_path):
        """Run exo-skryer from the command line, showing its output here and saving it to a log file."""
        cmd = ["exo-skryer", "--config", str(cfg_path)]
        print("Running:", " ".join(cmd), "\n(log:", log_path, ")")
        t0, lines = time.time(), []
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1) as proc, \
                open(log_path, "w") as log:
            for line in proc.stdout:
                log.write(line)
                lines.append(line.rstrip())
                print(line, end="")
            proc.wait()
        if proc.returncode != 0:
            raise RuntimeError(f"exo-skryer failed (exit status {proc.returncode}). Last lines of {log_path}:\n"
                               + "\n".join(lines[-25:]))
        print(f"exo-skryer finished in {time.time() - t0:.0f} s")

    @staticmethod
    def _run_in_notebook(cfg_path, wrap):
        """
        Run Exo_Skryer here, with its forward model wrapped (e.g. stellar contamination), using
        Exo_Skryer's own nautilus driver, shared likelihood and output files, exactly as its
        command-line run does.
        """
        from exo_skryer.read_yaml import read_yaml
        from exo_skryer.help_runtime import apply_runtime_env
        cfg = read_yaml(cfg_path)
        apply_runtime_env(cfg)
        import jax
        jax.config.update("jax_enable_x64", True)
        from exo_skryer.run_retrieval import build_retrieval_inputs
        from exo_skryer.sampler_nautilus_NS import run_nested_nautilus
        from exo_skryer.retrieval_target import posterior_log_likelihood
        from exo_skryer.help_io import to_inferencedata, save_inferencedata
        run_dir = cfg_path.parent
        t0 = time.time()
        obs, fm = build_retrieval_inputs(cfg, run_dir)
        fm_run = wrap(fm, obs)
        samples, evidence = run_nested_nautilus(cfg, obs, fm_run, run_dir)
        samples_np = {k: np.asarray(v) for k, v in samples.items()}
        stats = {"log_likelihood": posterior_log_likelihood(cfg, obs, fm_run, samples_np, batch_size=1)}
        idata = to_inferencedata(samples_np, cfg, include_fixed=False, sample_stats=stats)
        save_inferencedata(idata, run_dir, evidence=evidence)
        print(f"Exo_Skryer (in the notebook) finished in {time.time() - t0:.0f} s: "
              f"ln Z = {float(evidence.get('logZ', np.nan)):.2f}")

    def run(self, name, species=None, cloud="deck", chemistry="free", contamination=False, overwrite=None):
        """
        Run (or reuse) one model. Its folder is named after the model and a fingerprint (hash) of
        the data and full configuration, so finished results are reused only for an identical run
        (unless overwrite=True); an incomplete folder is cleared and the run started fresh.
        """
        import hashlib, shutil
        species = list(species or args.species)
        overwrite = bool(args.overwrite) if overwrite is None else overwrite
        if contamination and T_STAR is None:
            raise ValueError("No stellar temperature (st_teff) in the archive: stellar contamination needs it.")
        text = self.config(species, "<obs>", cloud, chemistry, contamination)
        fingerprint = hashlib.md5((self.obs_text + text).encode()).hexdigest()[:10]
        run_dir = self.dir / f"{name}_{fingerprint}"
        if run_dir.exists():
            if self._is_complete(run_dir) and not overwrite:
                print(f"{name}: reusing the finished run in {run_dir}")
            else:
                print(f"{name}: removing the earlier run in {run_dir} "
                      f"({'overwrite requested' if self._is_complete(run_dir) else 'incomplete'}) and starting fresh")
                shutil.rmtree(run_dir)
        cfg_path = run_dir / "retrieval_config.yaml"
        if not run_dir.exists():
            run_dir.mkdir(parents=True)
            obs_path = run_dir / "observed_spectrum.txt"
            obs_path.write_text(self.obs_text)
            cfg_path.write_text(self.config(species, obs_path, cloud, chemistry, contamination))
            if contamination:
                self._run_in_notebook(cfg_path, lambda fm, obs: contaminated_forward_model(fm, obs, T_STAR))
            else:
                self._run_cli(cfg_path, run_dir / "exo_skryer.log")
            if not self._is_complete(run_dir):
                raise RuntimeError(f"{name}: the run finished but {run_dir} lacks evidence.json or a readable posterior.nc")
            (run_dir / self.COMPLETE_MARKER).write_text(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")

        ev = json.loads((run_dir / "evidence.json").read_text())
        post = read_posterior_netcdf(run_dir / "posterior.nc")
        rename = {"T_iso": "T", "log_10_p_deck": "log_P_cloud", **{f"log_10_f_{sp}": f"log_{sp}" for sp in species}}
        df = post.rename(columns=rename)
        for n in OFFSET_NAMES:                         # Exo_Skryer offsets shift the data: model offset = -data offset
            df[n] = -df.pop(f"offset_set{n.split('_')[1]}")
        df = df[[c for c in df.columns if not c.startswith("offset_set")]]
        result = Result("exoskryer", species, df, float(ev["logZ"]), float(ev.get("logZ_err") or np.nan),
                        df.median().to_dict(), run_dir,
                        dict(cloud=cloud, chemistry=chemistry, contamination=contamination, cfg_path=cfg_path), name)
        return self.best_fit_sample(result)

    def best_fit_sample(self, result):
        """Best fit = the posterior sample with the highest log-likelihood (stored by Exo_Skryer).
        Per-parameter medians are a poor substitute: transmission parameters are strongly correlated."""
        import xarray as xr
        try:
            ll = xr.open_dataset(result.native / "posterior.nc", group="sample_stats")["log_likelihood"].values.ravel()
            if len(ll) == len(result.samples):
                result.best = result.samples.iloc[int(np.nanargmax(ll))].to_dict()
                return result
        except Exception:
            pass
        print(f"{result.name}: no per-sample log-likelihood found; using per-parameter medians as the best fit")
        return result

    # ---------------------------------------------------------------- spectra for plots
    def spectrum(self, result, opacity_species=None, best=None):
        """
        Exo_Skryer's own forward model for a result's best fit (or `best`), with only the molecules in
        opacity_species absorbing (free chemistry only). Molecules are switched off by setting their
        abundance to ~0; since that also changes the mean molecular weight mu, gravity is scaled by
        mu_full / mu_reduced so the scale height (which depends only on mu*g) and so the atmosphere's
        structure stay the same. Stellar contamination, if part of the model, is applied too.
        """
        best = dict(result.best if best is None else best)
        cfg_path = result.variant["cfg_path"]
        if cfg_path not in self._models:
            from exo_skryer.read_yaml import read_yaml
            from exo_skryer.run_retrieval import build_retrieval_inputs
            import jax
            jax.config.update("jax_enable_x64", True)
            cfg = read_yaml(cfg_path)
            obs, fm = build_retrieval_inputs(cfg, cfg_path.parent)
            self._models[cfg_path] = (cfg, fm, obs)
        cfg, fm, obs = self._models[cfg_path]
        import jax.numpy as jnp
        params = {p.name: jnp.asarray(float(p.value)) for p in cfg.params if p.dist == "delta"}
        native = {"T_iso": best["T"], "R_p": best["R_p"], "log_10_p_deck": best["log_P_cloud"]}
        for key in ("log_10_a_haze", "gamma_haze", "f_het", "T_het", "M_to_H", "C_to_O"):
            if key in best:
                native[key] = best[key]
        if result.variant["chemistry"] == "free":
            opacity_species = result.species if opacity_species is None else opacity_species
            full_comp = {sp: best[f"log_{sp}"] for sp in result.species}
            reduced = {sp: (full_comp[sp] if sp in opacity_species else -30.0) for sp in result.species}
            native.update({f"log_10_f_{sp}": v for sp, v in reduced.items()})

            def mu_of(comp):
                x = {sp: 10.0 ** v for sp, v in comp.items()}
                return sum(x[sp] * MOLAR_MASS[sp] for sp in x) + max(1.0 - sum(x.values()), 0.0) * 2.33
            params["log_10_g"] = params["log_10_g"] + np.log10(mu_of(full_comp) / mu_of(reduced))
        params.update({k: jnp.asarray(float(v)) for k, v in native.items()})
        depth = np.asarray(fm(params))
        if result.variant["contamination"]:
            depth = depth * contamination_factor(obs["wl"], best["f_het"], best["T_het"], T_STAR)
        return np.asarray(obs["wl"]), depth


# %%
#######################
# MODEL COMPARISON TOOLS
#######################
# Bayes factor B = Z_1 / Z_2 between two models fitted to the same data. Common scale for
# ln B (Trotta 2008): < 1 inconclusive, 1-2.5 weak, 2.5-5 moderate, > 5 strong evidence for model 1.
# For nested models (model 2 is model 1 with an ingredient removed), ln B also converts into a
# 'sigma' significance of that ingredient (Benneke & Seager 2013).
RESULTS, COMPARISONS = {}, []


def run_model(name, **variant):
    result = add_mean_molecular_weight(EXO.run(name, **variant))
    RESULTS[name] = result
    print(f"{name}: ln Z = {result.logz:.2f} +- {result.logz_err:.2f}")
    return result


def compare(test, name_1, name_2, nested=True):
    """Bayes factor of model name_1 over model name_2, printed and added to the summary table."""
    r1, r2 = RESULTS[name_1], RESULTS[name_2]
    ln_B = r1.logz - r2.logz
    err = np.hypot(r1.logz_err, r2.logz_err)
    strength = ("inconclusive" if abs(ln_B) < 1 else "weak" if abs(ln_B) < 2.5 else
                "moderate" if abs(ln_B) < 5 else "strong")
    favoured = name_1 if ln_B > 0 else name_2
    sigma = detection_sigma(ln_B) if nested and ln_B > 0 else np.nan
    print(f"\n{test}: ln B({name_1} / {name_2}) = {ln_B:.2f} +- {err:.2f} -> {strength} evidence"
          + (f" for '{favoured}'" if strength != "inconclusive" else "")
          + (f"  ({sigma:.1f} sigma)" if np.isfinite(sigma) else ""))
    COMPARISONS.append(dict(planet=args.planet, test=test, model_1=name_1, model_2=name_2,
                            lnZ_1=r1.logz, lnZ_2=r2.logz, lnB=ln_B, lnB_err=err, sigma=sigma,
                            evidence=strength, favoured=favoured if strength != "inconclusive" else "-"))


def show_parameters(name, columns):
    q = RESULTS[name].samples[[c for c in columns if c in RESULTS[name].samples]].quantile([0.16, 0.5, 0.84]).T
    q.columns = ["16%", "50%", "84%"]
    print(q.round(3).to_string())


# %%
#######################
# BASELINE MODEL: RETRIEVAL
#######################
EXO = ExoSkryer(data, args.nlive)
baseline = run_model("baseline", species=args.species)
summarise(baseline)

# %%
#######################
# BASELINE MODEL: POSTERIORS
#######################
corner_plot(baseline)

# %%
#######################
# BASELINE MODEL: BEST FIT AND MOLECULAR CONTRIBUTIONS
#######################
contribution_plot(EXO, baseline, data)

# %%
#######################
# TEST 1: DETECTION OF ONE MOLECULE
#######################
# Remove the test molecule. A positive ln B means the data need it.
if args.test_molecule in args.species:
    run_model(f"no_{args.test_molecule}", species=[sp for sp in args.species if sp != args.test_molecule])
    compare(f"detection of {args.test_molecule}", "baseline", f"no_{args.test_molecule}")

# %%
#######################
# TEST 2: HAZE
#######################
# Add a power-law haze above the grey deck (2 extra parameters). Hazes of small particles give a
# slope rising towards short wavelengths (gamma ~ -4 for Rayleigh scattering, steeper for some
# photochemical hazes) and mute features in the optical and near-infrared.
if "haze" in args.tests:
    run_model("haze", species=args.species, cloud="deck_haze")
    compare("haze", "haze", "baseline")
    show_parameters("haze", ["log_10_a_haze", "gamma_haze", "log_P_cloud"])

# %%
#######################
# TEST 3: STELLAR CONTAMINATION (UNOCCULTED SPOTS OR FACULAE)
#######################
# Add a fraction f_het of the stellar disc at temperature T_het outside the transit chord
# (2 extra parameters). The contamination factor plotted below multiplies the planet's spectrum:
# above 1 (spots) it deepens the transit, most at short wavelengths.
if "stellar" in args.tests:
    if T_STAR is None:
        print("Skipped: the archive has no stellar effective temperature for this host.")
    else:
        run_model("stellar", species=args.species, contamination=True)
        compare("stellar contamination", "stellar", "baseline")
        show_parameters("stellar", ["f_het", "T_het"])
        s = RESULTS["stellar"].samples.sample(min(300, len(RESULTS["stellar"].samples)), random_state=1)
        wl_grid = np.linspace(data["wl"].min(), data["wl"].max(), 200)
        eps = np.array([contamination_factor(wl_grid, f, T, T_STAR) for f, T in zip(s["f_het"], s["T_het"])])
        fig, ax = plt.subplots(figsize=(9, 3.5))
        ax.fill_between(wl_grid, *np.percentile(eps, [16, 84], axis=0), color="tab:orange", alpha=0.3, label="68%")
        ax.plot(wl_grid, np.median(eps, axis=0), color="tab:orange", label="median")
        ax.axhline(1, color="k", lw=0.8)
        ax.set_xlabel("Wavelength [um]")
        ax.set_ylabel("Contamination factor")
        ax.set_title(f"{args.planet}: stellar contamination factor (T_star = {T_STAR:.0f} K)", fontsize=10)
        ax.legend(fontsize=8)
        plt.show()

# %%
#######################
# TEST 4: FREE VS EQUILIBRIUM CHEMISTRY
#######################
# Equilibrium chemistry sets all abundances from two parameters (metallicity and C/O); free
# chemistry fits each abundance. Both use the same molecules, so the Bayes factor tests the
# chemistry assumption. The models are not nested, so only ln B (no 'sigma') is reported.
# rate_ce has no sulphur chemistry: SO2, a product of photochemistry, is left out of both.
if "chemistry" in args.tests:
    eq_species = [sp for sp in args.species if sp in EQUILIBRIUM_SPECIES]
    left_out = [sp for sp in args.species if sp not in EQUILIBRIUM_SPECIES]
    if left_out:
        print(f"Not in the equilibrium network, left out of both models: {left_out}")
    free_name = "baseline" if eq_species == args.species else "free_eq_species"
    if free_name != "baseline":
        run_model(free_name, species=eq_species)
    run_model("equilibrium", species=eq_species, chemistry="equilibrium")
    compare("chemistry", "equilibrium", free_name, nested=False)
    show_parameters("equilibrium", ["M_to_H", "C_to_O", "T", "log_P_cloud"])

# %%
#######################
# SUMMARY OF THE MODEL COMPARISONS
#######################
if COMPARISONS:
    table = pd.DataFrame(COMPARISONS)
    table.to_csv(OUTDIR / f"model_comparison_{PLANET_SLUG}.csv", index=False)
    print(table.drop(columns="planet").round(2).to_string(index=False))
