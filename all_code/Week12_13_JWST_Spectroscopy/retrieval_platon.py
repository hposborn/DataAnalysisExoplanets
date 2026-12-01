# %%
#######################
# WASP-39 b: A FREE-CHEMISTRY RETRIEVAL WITH PLATON
#######################
"""
The same retrieval as the hand-made one, run with PLATON (Zhang et al. 2019, 2020), a
fast, widely used retrieval code with full radiative transfer and real opacities.

Model: isothermal terminator; H2O, CO2, CO, CH4 and SO2 at constant volume mixing ratios
('free retrieval'); He fixed at the solar He/H2 ratio and H2 filling the rest; a grey
(opaque) cloud deck. Collision-induced absorption and H2 Rayleigh scattering are included
by PLATON. Sampling and evidence: dynesty.

Steps
    Load the WASP-39 b NIRSpec PRISM spectrum from the NASA Exoplanet Archive
    Set up the free-chemistry fit and run nested sampling
    Plot posteriors and the best-fit spectrum
    Retrieve again without one molecule and compute its detection significance

Setup
    PLATON 7 lists 'jax[cuda12]' (NVIDIA GPUs, Linux only) as a dependency, so a plain
    'uv add platon' fails on macOS or machines without CUDA. Install it without its
    dependencies, then add those with CPU JAX, in a separate environment:
        uv venv platon-env && source platon-env/bin/activate
        uv pip install --no-deps "platon==7.0"
        uv pip install numpy scipy jax emcee dynesty corner matplotlib pandas astropy nautilus-sampler pytest astroquery
    (on Linux with an NVIDIA GPU, 'uv add platon' works and is faster).
    On first use PLATON downloads its opacity data (a large one-off download) into its
    installation folder; if that download fails with a certificate error, the 'install
    PLATON's opacity data' cell below explains how to download it in a browser instead.
    (The 'IProgress not found' warning from tqdm is harmless; 'uv pip install ipywidgets'
    removes it.)

Runtime: a few minutes to tens of minutes on a laptop CPU, depending on the number of live
points; the second retrieval for the detection significance takes about as long again.
"""

# %%
#######################
# IMPORTS AND SETTINGS
#######################
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.special import ndtri_exp

from platon.combined_retriever import CombinedRetriever
from platon.constants import R_sun, R_jup, M_jup
from platon.plotter import Plotter
from platon._params import _Param     # private class, used to fix the He abundance (see below)

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})
OUTDIR = Path("retrieval_outputs") / "platon"
OUTDIR.mkdir(parents=True, exist_ok=True)

SPECIES = ["H2O", "CO2", "CO", "CH4", "SO2"]
TEST_MOLECULE = "CO2"
NLIVE = 250

# WASP-39 b (SI units, as PLATON expects)
R_STAR = 0.931 * R_sun
M_PLANET = 0.28 * M_jup        # gives log g = 2.63 (cgs) for R_p = 1.27 R_jup
R_PLANET_GUESS = 1.27 * R_jup
X_HE = 0.145                   # He volume mixing ratio for a solar H2/He background

# %%
#######################
# INSTALL PLATON'S OPACITY DATA (ONE-OFF)
#######################
# PLATON needs a large data file the first time it runs. It downloads it itself, but on some
# machines Python refuses the data server's security certificate
# ('CERTIFICATE_VERIFY_FAILED ... unable to get local issuer certificate'), while a web browser
# accepts it. In that case: open the URL printed below in a browser, save the zip file (in
# Downloads, or set PLATON_ZIP), and re-run this cell. The file is checked against PLATON's
# MD5 checksum and unpacked exactly as PLATON's own download would.
import hashlib
import os
import urllib.error
import zipfile
import platon
from platon import __data_url__, __md5sum__
from platon._get_data import get_data

PLATON_DIR = Path(platon.__file__).resolve().parent
PLATON_ZIP = Path(os.environ.get("PLATON_ZIP", Path.home() / "Downloads" / Path(__data_url__).name))


def install_platon_data_from_zip(zip_path):
    md5 = hashlib.md5()
    with open(zip_path, "rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            md5.update(block)
    if md5.hexdigest() != __md5sum__:
        raise RuntimeError(f"{zip_path} does not match PLATON's checksum: incomplete or wrong file.")
    with zipfile.ZipFile(zip_path) as archive:
        names = archive.namelist()
        if not all(n.startswith("data/") and ".." not in n for n in names):
            raise ValueError("Unexpected content in the PLATON data archive.")
        print(f"Unpacking {len(names)} files into {PLATON_DIR / 'data'} ...")
        archive.extractall(PLATON_DIR)
    (PLATON_DIR / "md5sum").write_text(__md5sum__)
    print("PLATON data installed.")


if (PLATON_DIR / "data").is_dir():
    print("PLATON data already installed in", PLATON_DIR / "data")
elif PLATON_ZIP.exists():
    install_platon_data_from_zip(PLATON_ZIP)
else:
    try:
        get_data(PLATON_DIR)                                   # PLATON's own download
    except urllib.error.URLError as err:
        print(f"Automatic download failed ({err.reason}).\n"
              f"Open this link in a browser and save the file as {PLATON_ZIP}:\n  {__data_url__}\n"
              "then re-run this cell.")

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


data = load_wasp39b_prism()
bins = np.column_stack([data["wl"] - data["half_width"], data["wl"] + data["half_width"]]) * 1e-6   # m
depths, errors = data["depth"].to_numpy(), data["err"].to_numpy()
print(f"{len(data)} points, {data['wl'].min():.2f}-{data['wl'].max():.2f} um")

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
# THE FIT SETUP (FREE CHEMISTRY, ISOTHERMAL, GREY CLOUD)
#######################
# PLATON's free retrieval fits log10 VMRs for a list of gases; the LAST gas in the list fills
# the remainder (1 - sum of the others). We want H2 to fill and He to stay at the solar ratio,
# so He is put second-to-last and given a fixed value instead of a fitted one.
# Note PLATON's units: radii in m, temperature in K, cloud-top pressure in log10(Pa)
# (1 bar = 1e5 Pa, so log10 P = 5 is 1 bar).


def build_fit_info(species):
    fit_info = CombinedRetriever.get_default_fit_info(
        Rs=R_STAR, Mp=M_PLANET, Rp=R_PLANET_GUESS, T=1100,
        logZ=None, CO_ratio=None, fit_vmr=True,
        log_cloudtop_P=4.0, profile_type="isothermal", transit_profile_type="isothermal")
    fit_info.add_uniform_fit_param("Rp", 1.0 * R_jup, 1.5 * R_jup)
    fit_info.add_uniform_fit_param("T", 300, 2200)
    fit_info.add_uniform_fit_param("log_cloudtop_P", -1, 7)        # 1e-6 to 100 bar
    fit_info.gases = list(species) + ["He", "H2"]
    for gas in species:
        fit_info.all_params[f"log_{gas}"] = _Param(-12.0)
        fit_info.add_uniform_fit_param(f"log_{gas}", -12, -1)
    fit_info.all_params["log_He"] = _Param(np.log10(X_HE))          # fixed, not fitted
    return fit_info


def run_platon(species, nlive=NLIVE):
    fit_info = build_fit_info(species)
    t0 = time.time()
    result = CombinedRetriever().run_dynesty(bins, depths, errors, None, None, None, fit_info,
                                             nlive=nlive, rstate=np.random.default_rng(1))
    print(f"{species}: ln Z = {result.final_logz:.2f} +- {result.logzerr[-1]:.2f} "
          f"({time.time() - t0:.0f} s)")
    return result


# %%
#######################
# RETRIEVAL WITH ALL FIVE MOLECULES
#######################
full = run_platon(SPECIES)
names = full.fit_info.fit_param_names
post = pd.DataFrame(full.equal_samples, columns=names)
post["Rp"] /= R_jup                                     # report in Jupiter radii
post["log_cloudtop_P"] -= 5                             # report in log10(bar)
print(post.quantile([0.16, 0.5, 0.84]).T.round(2))

# %%
#######################
# POSTERIORS AND BEST-FIT SPECTRUM
#######################
Plotter.plot_retrieval_corner(full, filename=str(OUTDIR / "corner.png"))
plt.show()

fig, ax = plt.subplots(figsize=(10, 4))
ax.errorbar(data["wl"], 1e2 * depths, yerr=1e2 * errors, fmt="o", ms=3, color="k", label="data")
ax.plot(data["wl"], 1e2 * full.best_fit_transit_depths, "s-", ms=3, color="tab:orange", label="PLATON best fit (binned)")
ax.set_xlabel("Wavelength [um]")
ax.set_ylabel("Transit depth [%]")
ax.set_title(f"WASP-39 b: PLATON free retrieval (chi2 = {full.transit_chi_sqr:.0f} for {len(data)} points)")
ax.legend()
plt.show()

# %%
#######################
# DETECTION SIGNIFICANCE OF ONE MOLECULE
#######################
# Remove TEST_MOLECULE from the model (and its parameter from the fit), retrieve again, and
# compare the evidences. (PLATON's 'zero_opacities' option would instead keep the parameter
# but switch off the opacity, which leaves an unconstrained parameter in the model.)
without = run_platon([sp for sp in SPECIES if sp != TEST_MOLECULE])
ln_B = full.final_logz - without.final_logz
ln_B_err = np.hypot(full.logzerr[-1], without.logzerr[-1])
print(f"\n{TEST_MOLECULE}: ln B = {ln_B:.1f} +- {ln_B_err:.1f}  ->  {detection_sigma(ln_B):.1f} sigma detection")
print("Compare with the hand-made and Exo_Skryer results: do the codes agree?")
