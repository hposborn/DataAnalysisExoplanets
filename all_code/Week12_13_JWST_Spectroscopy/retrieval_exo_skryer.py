# %%
#######################
# WASP-39 b: A JAX-ACCELERATED RETRIEVAL WITH EXO_SKRYER
#######################
"""
The same retrieval as the hand-made and PLATON scripts, run with Exo_Skryer
(https://github.com/ELeeAstro/Exo_Skryer, Elspeth Lee), a JAX-accelerated retrieval code.

Exo_Skryer is driven by a YAML configuration file. This script writes the data file and
two configurations (with and without TEST_MOLECULE), runs both, and turns the evidence
difference into a detection significance.

Model: isothermal (vert_Tp: isothermal); H2O, CO2, CO, CH4, SO2 at constant volume mixing
ratios (vert_chem: constant_vmr) in an H2/He background; H2/He Rayleigh scattering and
collision-induced absorption; a grey, opaque cloud deck (opac_cloud: deck); correlated-k
opacities at R = 250; dynesty nested sampling.

Setup (one-off)
  1. Get the code at the version these settings were written for, and install it:
        git clone https://github.com/ELeeAstro/Exo_Skryer.git
        cd Exo_Skryer
        git checkout d847bb0e02bf9bb86aa596d9c41e6f74801a8b07
        pixi install                      (recommended by the author; see docs/exo_skryer/install.rst)
     A uv environment may also work for CPU use ('uv pip install -e .'), but it is untested here.
     The README notes the code is under active development: keep this pinned version for the course.
  2. Download the opacity files from the Exo_Skryer opacity collection (Google Drive link in
     the README) into Exo_Skryer/opac_data/:
        ck/H2O_ck_R250.zarr.zip  ck/CO2_ck_R250.zarr.zip  ck/CO_ck_R250.zarr.zip
        ck/CH4_ck_R250.zarr.zip  ck/SO2_ck_R250.zarr.zip
        cia/H2-H2_2011.zarr.zip  cia/H2-He_2011.zarr.zip
     The file names follow the repository's example configurations; check them against the
     Drive folder. If there is no SO2 table at R = 250, opac_data/DACE_tools can build one
     from the DACE opacity database (see its README).
  3. Set EXO_SKRYER_DIR below and run this script in the Exo_Skryer environment
     ('pixi shell' in the Exo_Skryer folder), or set RUN_WITH_PIXI = True.

Runtime: a first test with heavier settings (400 live points, 99 layers) took over 3 hours on a
recent MacBook Pro, too long for a student session. The settings below are lighter; even so,
consider running this script once yourself and giving students the outputs (posterior.nc,
evidence.json) to analyse, while they run the hand-made and PLATON retrievals themselves.
"""

# %%
#######################
# IMPORTS AND SETTINGS
#######################
import json
import os
import subprocess
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.special import ndtri_exp

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})

EXO_SKRYER_DIR = Path(os.environ.get("EXO_SKRYER_DIR", "Exo_Skryer")).resolve()
RUN_WITH_PIXI = False          # True: run 'pixi run exo-skryer' inside EXO_SKRYER_DIR
OUTDIR = Path("retrieval_outputs").resolve() / "exo_skryer"
OUTDIR.mkdir(parents=True, exist_ok=True)

SPECIES = ["H2O", "CO2", "CO", "CH4", "SO2"]
TEST_MOLECULE = "CO2"
# Speed settings. The run time grows roughly in proportion to NLIVE and to NLAY; a smaller
# DLOGZ (stopping tolerance) also runs longer. A first test with 400 live points, 99 layers and
# dlogz = 0.1 took over 3 hours on a recent MacBook Pro. These lighter settings should be several
# times faster, at the cost of noisier evidences (check logZ_err).
NLIVE = 150
NLAY = 50
DLOGZ = 0.5
THREADS = os.cpu_count() or 4

# WASP-39 b (same values as the other two scripts and the Exo_Skryer example)
R_STAR_RSUN = 0.931
LOG_G_CGS = 2.63

OPAC = EXO_SKRYER_DIR / "opac_data"
for f in [OPAC / "ck" / "wl_ck_R250.txt"] + [OPAC / "ck" / f"{sp}_ck_R250.zarr.zip" for sp in SPECIES] \
         + [OPAC / "cia" / "H2-H2_2011.zarr.zip", OPAC / "cia" / "H2-He_2011.zarr.zip"]:
    print(("found   " if f.exists() else "MISSING ") + str(f))

# %%
#######################
# LOAD THE WASP-39 b PRISM SPECTRUM FROM THE NASA EXOPLANET ARCHIVE
#######################
# The archive's atmospheric-spectroscopy table ('spectra') has one row per published
# spectrum. We query it to list WASP-39 b's spectra and pick a JWST NIRSpec PRISM
# transmission spectrum, then read that spectrum's file from SPECTRA_DIR.
# Several PRISM reductions are published: the list is printed so you can choose one
# with SPECTRUM_CHOICE (row number in the printed list, or part of the reference name).
from astroquery.ipac.nexsci.nasa_exoplanet_archive import NasaExoplanetArchive
from astropy.table import Table, Column, MaskedColumn
from astropy.io import ascii as astropy_ascii
import hashlib
import urllib.parse
import urllib.request

ARCHIVE_HOST = "https://exoplanetarchive.ipac.caltech.edu"
ARCHIVE_CACHE = Path("archive_cache")
PLANET = "WASP-39 b"
SPECTRUM_CHOICE = 0
# The archive's TAP service only provides the DESCRIPTION of each spectrum (instrument,
# reference, file name), not the spectrum itself. Download the spectrum file once from the
# archive's Atmospheric Spectroscopy web page and put it in SPECTRA_DIR (the script tells
# you which file). For a class, distribute the file with the course material.
SPECTRA_DIR = Path("spectra")


def query_archive(where, columns=None, order=None, table="pscomppars"):
    """
    'select * from <table> where <one condition>' with astroquery, cached on disk.
    (The archive's firewall blocks some more complex query patterns.)
    """
    ARCHIVE_CACHE.mkdir(exist_ok=True)
    cache_file = ARCHIVE_CACHE / (hashlib.md5(f"{table}|{where}".encode()).hexdigest()[:12] + ".csv")
    if cache_file.exists():
        df = pd.read_csv(cache_file, low_memory=False)
    else:
        try:
            result = Table(NasaExoplanetArchive.query_criteria(table=table, select="*", where=where))
        except Exception as err:
            url = f"{ARCHIVE_HOST}/TAP/sync?" + urllib.parse.urlencode(
                {"query": f"select * from {table} where {where}", "format": "csv"})
            raise RuntimeError(f"Archive query failed: {err}\nWorkaround: open this link in a browser "
                               f"and save the CSV as {cache_file}:\n{url}") from err
        result.remove_columns([c for c in result.colnames if not isinstance(result[c], (Column, MaskedColumn))])
        df = result.to_pandas()
        df.to_csv(cache_file, index=False)
    if order:
        df = df.sort_values(order)
    return (df[columns] if columns else df).reset_index(drop=True)


def find_column(df, *keys, required=True):
    """First column whose name contains all the given (lower-case) fragments."""
    for c in df.columns:
        if all(k in c.lower() for k in keys):
            return c
    if required:
        raise KeyError(f"No column containing {keys}: {list(df.columns)}")
    return None


def load_wasp39b_prism(choice=SPECTRUM_CHOICE):
    """WASP-39 b NIRSpec PRISM transmission spectrum: wavelength, half bin width [um], depth, error."""
    spectra = query_archive(f"pl_name='{PLANET}'", table="spectra")
    text = spectra.astype(str).apply(lambda col: col.str.lower())
    is_prism = text.apply(lambda col: col.str.contains("prism")).any(axis=1)
    is_trans = text.apply(lambda col: col.str.contains("transmission")).any(axis=1)
    options = spectra[is_prism & is_trans].reset_index(drop=True)
    show = [c for c in options.columns if any(k in c.lower() for k in ["instrument", "facility", "ref", "bibcode", "type", "note"])]
    print(f"{len(spectra)} spectra of {PLANET} in the archive; NIRSpec PRISM transmission spectra:")
    print(options[show].to_string())
    if options.empty:
        raise ValueError("No PRISM transmission spectrum found: inspect 'spectra' and adapt the selection.")
    if isinstance(choice, str):
        options = options[options.astype(str).apply(lambda col: col.str.contains(choice, case=False)).any(axis=1)]
        choice = 0
    row = options.iloc[choice]
    print("\nUsing:", " | ".join(str(row[c]) for c in show))

    path_col = find_column(options, "path", required=False) or find_column(options, "url")
    filename = Path(str(row[path_col])).name
    local = SPECTRA_DIR / filename
    if not local.exists():
        SPECTRA_DIR.mkdir(exist_ok=True)
        ref_col = find_column(options, "bibcode", required=False) or find_column(options, "ref", required=False)
        raise FileNotFoundError(
            f"Spectrum file not found: {local.resolve()}\n"
            "The archive does not serve spectrum files through its API. To get it:\n"
            "  1. open https://exoplanetarchive.ipac.caltech.edu and go to the Atmospheric Spectroscopy table\n"
            f"  2. search for {PLANET} and find the spectrum"
            + (f" with reference {row[ref_col]}" if ref_col else "") + "\n"
            f"  3. download its file ({filename}) and save it in {SPECTRA_DIR.resolve()}\n"
            "then re-run this cell.")
    spec = astropy_ascii.read(local, format="ipac").to_pandas()
    print("Spectrum file columns:", list(spec.columns))

    wl = spec[find_column(spec, "wave")].to_numpy(float)
    bw_col = find_column(spec, "bandwidth", required=False) or find_column(spec, "width", required=False)
    if bw_col is not None:
        half = spec[bw_col].to_numpy(float) / 2              # BANDWIDTH is the full bin width
    else:
        edges = np.concatenate([[wl[0] - (wl[1] - wl[0]) / 2], (wl[1:] + wl[:-1]) / 2,
                                [wl[-1] + (wl[-1] - wl[-2]) / 2]])
        half = np.diff(edges) / 2
    dep_col = find_column(spec, "trandep", required=False)
    if dep_col is not None:                                   # transit depth, usually in %
        depth = spec[dep_col].to_numpy(float)
        err = (np.abs(spec[dep_col + "ERR1"].to_numpy(float)) + np.abs(spec[dep_col + "ERR2"].to_numpy(float))) / 2
        scale = 1e-2 if np.nanmedian(depth) > 0.1 else 1.0    # % -> fraction
        if np.nanmedian(depth) > 100:
            scale = 1e-6                                      # ppm -> fraction
        depth, err = depth * scale, err * scale
    else:                                                     # planet/star radius ratio
        rr_col = find_column(spec, "ratror")
        k = spec[rr_col].to_numpy(float)
        k_err = (np.abs(spec[rr_col + "ERR1"].to_numpy(float)) + np.abs(spec[rr_col + "ERR2"].to_numpy(float))) / 2
        depth, err = k**2, 2 * k * k_err
    data = pd.DataFrame({"wl": wl, "half_width": half, "depth": depth, "err": err})
    data = data.dropna().sort_values("wl").reset_index(drop=True)
    print(f"Median bin width / bin spacing = {np.median(2 * data['half_width'].to_numpy()[1:] / np.diff(data['wl'])):.2f}"
          " (should be about 1 for contiguous bins)")
    return data


# %%
#######################
# WRITE THE SPECTRUM FOR EXO_SKRYER
#######################
data = load_wasp39b_prism()
obs_file = OUTDIR / "WASP-39b_PRISM_archive.txt"
with open(obs_file, "w") as f:
    f.write("# WASP-39b JWST NIRSpec PRISM transmission spectrum, from the NASA Exoplanet Archive\n")
    f.write("# Format: wavelength_um half_bin_width_um transit_depth uncertainty response_mode\n")
    for _, r in data.iterrows():
        f.write(f"{r['wl']:.4f} {r['half_width']:.6f} {r['depth']:.10f} {r['err']:.10f} boxcar\n")
print(f"Wrote {len(data)} points to {obs_file}")

# %%
#######################
# DETECTION SIGNIFICANCE FROM A BAYES FACTOR
#######################


def detection_sigma(ln_B):
    """ln(Bayes factor) -> 'sigma' (Benneke & Seager 2013), computed in logarithms."""
    if ln_B <= 0:
        return 0.0
    from scipy.optimize import brentq
    x = brentq(lambda x: -1 - x - np.log(-x) - ln_B, -1e6, -1 - 1e-12)     # x = ln p
    return float(-ndtri_exp(x - np.log(2)))


# %%
#######################
# WRITE THE YAML CONFIGURATIONS
#######################
# One folder per run: Exo_Skryer writes posterior.nc and evidence.json next to the config.
# Fixed: stellar radius, gravity, pressure range and the 10-bar reference pressure.
# Free: R_p [R_jup], T_iso [K], log10 VMRs, log10 cloud-deck pressure [bar].


def write_config(species, run_name):
    run_dir = OUTDIR / run_name
    run_dir.mkdir(exist_ok=True)
    line = "\n".join(f"    - {{species: {sp}, path: {OPAC / 'ck' / f'{sp}_ck_R250.zarr.zip'}}}" for sp in species)
    gases = "\n".join(f"  - {{ name: log_10_f_{sp}, dist: uniform, low: -12, high: -1, transform: logit, init: -5 }}"
                      for sp in species)
    config = f"""# WASP-39b JWST NIRSpec PRISM, isothermal, free chemistry, grey deck: {run_name}
data:
  obs: {obs_file}
  obs_east: None
  obs_west: None
  stellar: None

physics:
  nlay: {NLAY}
  vert_Tp: isothermal
  vert_alt: p_ref
  vert_chem: constant_vmr
  vert_mu: dynamic
  vert_cloud: none
  opac_line: ck
  opac_ray: ck
  opac_cia: ck
  opac_cloud: deck
  opac_special: None
  rt_scheme: transit_1d
  contri_func: False
  refraction: None

opac:
  wl_master: {OPAC / 'ck' / 'wl_ck_R250.txt'}
  full_grid: True
  ck: True
  ck_mix: TRANS
  line:
{line}
  ray:
    - {{species: H2}}
    - {{species: He}}
  cia:
    - {{species: H2-H2, path: {OPAC / 'cia' / 'H2-H2_2011.zarr.zip'}}}
    - {{species: H2-He, path: {OPAC / 'cia' / 'H2-He_2011.zarr.zip'}}}
  special: None
  cloud: None

params:
  - {{ name: R_s, dist: delta, value: {R_STAR_RSUN}, transform: identity, init: {R_STAR_RSUN} }}
  - {{ name: p_bot, dist: delta, value: 100.0, transform: identity, init: 100.0 }}
  - {{ name: p_top, dist: delta, value: 1e-08, transform: identity, init: 1e-08 }}
  - {{ name: log_10_p_ref, dist: delta, value: 1.0, transform: identity, init: 1.0 }}
  - {{ name: log_10_g, dist: delta, value: {LOG_G_CGS}, transform: identity, init: {LOG_G_CGS} }}
  - {{ name: R_p, dist: uniform, low: 1.0, high: 1.5, transform: logit, init: 1.27 }}
  - {{ name: T_iso, dist: uniform, low: 300.0, high: 2200.0, transform: logit, init: 1100.0 }}
{gases}
  - {{ name: log_10_p_deck, dist: uniform, low: -6.0, high: 2.0, transform: logit, init: -2.0 }}

sampling:
  engine: dynesty
  dynesty:
    nlive: {NLIVE}
    bound: multi
    sample: auto
    dlogz: {DLOGZ}
    maxiter: null
    maxcall: null
    bootstrap: 0
    enlarge: null
    update_interval: null
    dynamic: false
    print_progress: true
    seed: 42

runtime:
  platform: cpu
  cuda_visible_devices: 0
  threads: {THREADS}
"""
    path = run_dir / "retrieval_config.yaml"
    path.write_text(config)
    return path


config_full = write_config(SPECIES, "all_species")
config_without = write_config([sp for sp in SPECIES if sp != TEST_MOLECULE], f"without_{TEST_MOLECULE}")
print(config_full.read_text()[:1500])

# %%
#######################
# RUN THE TWO RETRIEVALS
#######################
# Each run can also be started by hand from a terminal:
#     exo-skryer --config <path to retrieval_config.yaml>
# Re-running this cell skips runs that already produced evidence.json.


def run_exo_skryer(config):
    if (config.parent / "evidence.json").exists():
        print(f"Already done: {config.parent.name}")
        return
    cmd = (["pixi", "run", "--manifest-path", str(EXO_SKRYER_DIR / "pyproject.toml"), "exo-skryer"]
           if RUN_WITH_PIXI else ["exo-skryer"]) + ["--config", str(config)]
    print("Running:", " ".join(cmd))
    subprocess.run(cmd, check=True)


run_exo_skryer(config_full)
run_exo_skryer(config_without)

# %%
#######################
# EVIDENCE AND DETECTION SIGNIFICANCE
#######################
ev_full = json.loads((config_full.parent / "evidence.json").read_text())
ev_without = json.loads((config_without.parent / "evidence.json").read_text())
ln_B = ev_full["logZ"] - ev_without["logZ"]
ln_B_err = np.hypot(ev_full.get("logZ_err", np.nan), ev_without.get("logZ_err", np.nan))
print(f"ln Z (all species)        = {ev_full['logZ']:.2f}")
print(f"ln Z (without {TEST_MOLECULE:4s})      = {ev_without['logZ']:.2f}")
print(f"{TEST_MOLECULE}: ln B = {ln_B:.1f} +- {ln_B_err:.1f}  ->  {detection_sigma(ln_B):.1f} sigma detection")

# %%
#######################
# POSTERIORS
#######################
# Exo_Skryer saves the posterior as an ArviZ/NetCDF file; Exo_Skryer's own plotting scripts
# (in its experiments folders) can also be adapted.
import arviz as az

idata = az.from_netcdf(config_full.parent / "posterior.nc")
post = idata.posterior.to_dataframe().reset_index(drop=True)
cols = [c for c in post.columns if c in ["R_p", "T_iso", "log_10_p_deck"] or c.startswith("log_10_f_")]
print(post[cols].quantile([0.16, 0.5, 0.84]).T.round(2))
try:
    import corner
    corner.corner(post[cols], show_titles=True, title_fmt=".2f", quantiles=[0.16, 0.5, 0.84])
    plt.show()
except ImportError:
    pass
print("Compare with the hand-made and PLATON results: do the three codes agree?")
