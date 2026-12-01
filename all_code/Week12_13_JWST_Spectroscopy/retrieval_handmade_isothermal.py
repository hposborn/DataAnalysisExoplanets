# %%
#######################
# WASP-39 b: A HAND-MADE ISOTHERMAL TRANSMISSION RETRIEVAL
#######################
"""
A transmission retrieval written from scratch, so every step of the physics is visible.

Data: a JWST NIRSpec PRISM transmission spectrum of WASP-39 b (JWST Early Release Science),
downloaded from the NASA Exoplanet Archive's atmospheric-spectroscopy table.

Model: isothermal H2/He atmosphere with H2O, CO2, CO, CH4 and SO2 at constant abundances,
H2 Rayleigh scattering, and a grey (opaque) cloud deck. The transit radius uses the
analytic formula of Heng & Kitzmann (2017) for an isothermal atmosphere:

    R(lambda) = R0 + H [ gamma + ln( P0 kappa(lambda) / g * sqrt(2 pi R0 / H) ) ]

with H = k T / (mu m_u g) the pressure scale height, kappa the mass opacity, P0 the
pressure at radius R0, and gamma = 0.5772 (Euler's constant).

Steps
    Load and plot the spectrum; estimate the size of the features by hand
    Download cross-sections from the DACE opacity database
    Build the forward model and compare it with the data by eye
    Retrieve the parameters and the Bayesian evidence with dynesty
    Remove one molecule, retrieve again, and turn the evidence difference into a detection
    significance (Benneke & Seager 2013)

Setup (uv)
    uv add numpy scipy pandas matplotlib dynesty corner dace-query astroquery

Simplifications (good discussion points)
    One temperature and constant abundances with altitude; no H2-H2/H2-He collision-induced
    absorption; cross-sections averaged onto a coarse wavelength grid; one pressure for the
    cross-sections. Each costs some accuracy and buys a lot of speed (seconds per
    retrieval instead of hours).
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

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})
OUTDIR = Path("retrieval_outputs") / "handmade"
OUTDIR.mkdir(parents=True, exist_ok=True)

SPECIES = ["H2O", "CO2", "CO", "CH4", "SO2"]
TEST_MOLECULE = "CO2"          # the molecule whose detection significance we compute

# WASP-39 b (same values as the Exo_Skryer example setup)
R_STAR_RSUN = 0.931
LOG_G_CGS = 2.63               # surface gravity, log10(cm/s^2)
R_P_GUESS_RJUP = 1.27
P0_BAR = 10.0                  # reference pressure at radius R0

# Physical constants (cgs)
K_B, AMU = 1.380649e-16, 1.66053907e-24
R_SUN, R_JUP = 6.957e10, 7.1492e9
EULER_GAMMA = 0.5772156649
MOLAR_MASS = {"H2O": 18.015, "CO2": 44.01, "CO": 28.01, "CH4": 16.04, "SO2": 64.07}
MU_BACKGROUND = 2.33           # solar H2 + He mixture
X_H2_BACKGROUND = 0.85         # H2 fraction of the background (for Rayleigh scattering)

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
print(f"{len(data)} points, {data['wl'].min():.2f}-{data['wl'].max():.2f} um, "
      f"median error {1e6 * data['err'].median():.0f} ppm")

fig, ax = plt.subplots(figsize=(10, 4))
ax.errorbar(data["wl"], 1e2 * data["depth"], xerr=data["half_width"], yerr=1e2 * data["err"], fmt="o", ms=3)
for name, wl in [("H2O", 1.4), ("H2O", 1.9), ("H2O", 2.7), ("SO2", 4.05), ("CO2", 4.3), ("CO", 4.7)]:
    ax.axvline(wl, color="gray", lw=0.8, ls=":")
    ax.text(wl, 0.99, name, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=8)
ax.set_xlabel("Wavelength [um]")
ax.set_ylabel("Transit depth [%]")
ax.set_title("WASP-39 b, JWST NIRSpec PRISM")
plt.show()

# %%
#######################
# HOW BIG SHOULD THE FEATURES BE?
#######################
# An absorption band raises the apparent radius by a few scale heights. The depth changes by
# about 2 R_p H / R_star^2 per scale height.
g = 10**LOG_G_CGS
for T in [800, 1100, 1400]:
    H = K_B * T / (MU_BACKGROUND * AMU * g)
    dD = 2 * R_P_GUESS_RJUP * R_JUP * H / (R_STAR_RSUN * R_SUN) ** 2
    print(f"T = {T} K: H = {H / 1e5:.0f} km, one scale height changes the depth by {1e6 * dD:.0f} ppm")

# %%
#######################
# DETECTION SIGNIFICANCE FROM A BAYES FACTOR
#######################


def detection_sigma(ln_B):
    """
    Convert ln(Bayes factor) into a 'sigma' significance (Benneke & Seager 2013):
    solve B = -1 / (e p ln p) for the p-value p, then sigma = sqrt(2) erfcinv(p).
    Works in logarithms, so very large Bayes factors do not overflow.
    """
    if ln_B <= 0:
        return 0.0
    from scipy.optimize import brentq
    # with x = ln p (x < -1): ln B = -1 - x - ln(-x)
    x = brentq(lambda x: -1 - x - np.log(-x) - ln_B, -1e6, -1 - 1e-12)
    return float(-ndtri_exp(x - np.log(2)))            # sqrt(2) erfcinv(p) = Phi^-1(1 - p/2)


for lnB in [1, 2.5, 5, 11, 50]:
    print(f"ln B = {lnB:5.1f} -> {detection_sigma(lnB):.1f} sigma")

# %%
#######################
# CROSS-SECTIONS FROM THE DACE OPACITY DATABASE
#######################
# One cross-section per molecule per temperature, at a single pressure. They are averaged
# onto a model wavelength grid (R ~ 500) and saved, so the download happens only once.
from dace_query.opacity import Molecule

ISOTOPOLOGUES = {"H2O": "1H2-16O", "CO2": "12C-16O2", "CO": "12C-16O", "CH4": "12C-1H4", "SO2": "32S-16O2"}
PREFERRED_LINE_LIST = {"H2O": "POKAZATEL"}      # otherwise the first one listed is used
TEMPERATURES = [500, 800, 1100, 1400, 1800, 2200]
PRESSURE_EXPONENT = -2.0                        # log10(P / bar) of the cross-sections
R_MODEL = 500

wl_model = np.exp(np.arange(np.log(0.45), np.log(5.45), 1 / R_MODEL))          # um
wl_edges = np.exp(np.log(wl_model) + 0.5 / R_MODEL * np.array([[-1], [1]]))     # (2, n)


def find_col(df, *keys):
    for c in df.columns:
        if all(k in c.lower() for k in keys):
            return c
    raise KeyError(f"No column containing {keys} in {list(df.columns)}")


def opacity_source(species):
    """(isotopologue, line list, version) for a species, from the DACE opacity database."""
    db = pd.DataFrame(Molecule.query_database(output_format="pandas"))
    iso_col = next(c for c in db.columns if db[c].astype(str).eq(ISOTOPOLOGUES[species]).any())
    rows = db[db[iso_col].astype(str) == ISOTOPOLOGUES[species]]
    ll_col, ver_col = find_col(rows, "line"), find_col(rows, "version")
    print(f"{species}: available line lists:", sorted(rows[ll_col].astype(str).unique()))
    pref = rows[rows[ll_col].astype(str) == PREFERRED_LINE_LIST.get(species, "")]
    row = (pref if len(pref) else rows).sort_values(ver_col).iloc[-1]
    return ISOTOPOLOGUES[species], str(row[ll_col]), row[ver_col]


def binned_cross_section(source, T, molar_mass):
    """
    Cross-section [cm^2/molecule] averaged in each model wavelength bin.
    DACE returns an 'opacity' column, which is a mass opacity [cm^2/g]; it is converted to a
    cross-section per molecule with sigma = kappa * (molar mass * atomic mass unit).
    The units are checked from the values: cross-sections never exceed ~1e-17 cm^2, while
    mass opacities in strong bands reach hundreds of cm^2/g.
    """
    iso, line_list, version = source
    xs = pd.DataFrame(Molecule.get_data(iso, line_list, version, int(T), PRESSURE_EXPONENT,
                                        output_format="pandas"))
    nu = xs[find_col(xs, "wave")].to_numpy(float)            # wavenumber [cm^-1]
    try:
        values = xs[find_col(xs, "cross")].to_numpy(float)
    except KeyError:
        values = xs[find_col(xs, "opac")].to_numpy(float)
    is_mass_opacity = np.nanmax(values) > 1e-10
    sigma = values * molar_mass * AMU if is_mass_opacity else values
    wl = 1e4 / np.clip(nu, 1e-6, None)                       # um
    bin_edges = np.append(wl_edges[0], wl_edges[1, -1])
    sums, _ = np.histogram(wl, bins=bin_edges, weights=sigma)
    counts, _ = np.histogram(wl, bins=bin_edges)
    return np.where(counts > 0, sums / np.maximum(counts, 1), 0.0), is_mass_opacity


xsec_file = OUTDIR / f"xsec_R{R_MODEL}_logP{PRESSURE_EXPONENT:+.1f}.npz"
if xsec_file.exists():
    XSEC = dict(np.load(xsec_file))
else:
    XSEC = {}
    for sp in SPECIES:
        source = opacity_source(sp)
        print(f"  using {source}")
        out = [binned_cross_section(source, T, MOLAR_MASS[sp]) for T in TEMPERATURES]
        XSEC[sp] = np.array([o[0] for o in out])                                     # (nT, n_wl)
        print(f"  {sp}: DACE values read as {'mass opacity [cm^2/g]' if out[0][1] else 'cross-section [cm^2]'}; "
              f"peak cross-section at {TEMPERATURES[0]} K: {XSEC[sp][0].max():.1e} cm^2")
    np.savez(xsec_file, **XSEC)

fig, ax = plt.subplots(figsize=(10, 4))
for sp in SPECIES:
    ax.plot(wl_model, XSEC[sp][TEMPERATURES.index(1100)], lw=1, label=sp)
ax.set_yscale("log")
ax.set_ylim(1e-25, 1e-17)
ax.set_xlabel("Wavelength [um]")
ax.set_ylabel(r"Cross-section [cm$^2$/molecule]")
ax.set_title(f"DACE cross-sections at 1100 K, binned to R = {R_MODEL}")
ax.legend()
plt.show()

# %%
#######################
# THE FORWARD MODEL
#######################
# Rayleigh scattering by H2 (Dalgarno & Williams 1962), with wavelength in Angstrom
wl_A = wl_model * 1e4
SIGMA_RAY_H2 = 8.14e-13 / wl_A**4 + 1.28e-6 / wl_A**6 + 1.61 / wl_A**8

# Matrix that averages the model onto each data bin (top-hat bins)
lo, hi = (data["wl"] - data["half_width"]).to_numpy(), (data["wl"] + data["half_width"]).to_numpy()
BIN_MATRIX = ((wl_model[None, :] >= lo[:, None]) & (wl_model[None, :] < hi[:, None])).astype(float)
BIN_MATRIX /= BIN_MATRIX.sum(axis=1, keepdims=True)

LOG_XSEC = {sp: np.log(np.clip(XSEC[sp], 1e-40, None)) for sp in SPECIES}
T_GRID = np.array(TEMPERATURES, float)


def cross_section_at(sp, T):
    """Cross-section at temperature T, interpolating log(sigma) linearly in T."""
    T = np.clip(T, T_GRID[0], T_GRID[-1])
    j = np.clip(np.searchsorted(T_GRID, T) - 1, 0, len(T_GRID) - 2)
    w = (T - T_GRID[j]) / (T_GRID[j + 1] - T_GRID[j])
    return np.exp((1 - w) * LOG_XSEC[sp][j] + w * LOG_XSEC[sp][j + 1])


def model_depth(T, R0_rjup, log_vmr, log_p_cloud, binned=True):
    """
    Transit depth of an isothermal atmosphere.
    log_vmr: dict {species: log10 volume mixing ratio}; species left out are absent.
    log_p_cloud: log10 cloud-top pressure [bar]; below it the atmosphere is opaque.
    """
    vmr = {sp: 10.0**v for sp, v in log_vmr.items()}
    x_bkg = 1.0 - sum(vmr.values())
    mu = sum(vmr[sp] * MOLAR_MASS[sp] for sp in vmr) + x_bkg * MU_BACKGROUND
    H = K_B * T / (mu * AMU * g)
    R0 = R0_rjup * R_JUP
    sigma = X_H2_BACKGROUND * x_bkg * SIGMA_RAY_H2
    for sp, x in vmr.items():
        sigma = sigma + x * cross_section_at(sp, T)
    kappa = sigma / (mu * AMU)                                    # mass opacity [cm^2/g]
    P0 = P0_BAR * 1e6                                             # bar -> barye
    R_gas = R0 + H * (EULER_GAMMA + np.log(P0 * kappa / g * np.sqrt(2 * np.pi * R0 / H)))
    R_cloud = R0 + H * np.log(P0_BAR / 10.0**log_p_cloud)        # radius where P = P_cloud
    depth = (np.maximum(R_gas, R_cloud) / (R_STAR_RSUN * R_SUN)) ** 2
    return BIN_MATRIX @ depth if binned else depth


# %%
#######################
# COMPARE A HAND-TUNED MODEL WITH THE DATA
#######################
# Edit these numbers and re-run the cell: a good exercise before running a sampler.
guess = dict(T=1100.0, R0=1.22, log_p_cloud=-2.0,
             log_vmr={"H2O": -3.0, "CO2": -4.5, "CO": -3.0, "CH4": -8.0, "SO2": -5.5})
m = model_depth(guess["T"], guess["R0"], guess["log_vmr"], guess["log_p_cloud"])
print(f"chi2 = {np.sum(((data['depth'] - m) / data['err']) ** 2):.0f} for {len(data)} points")

fig, ax = plt.subplots(figsize=(10, 4))
ax.errorbar(data["wl"], 1e2 * data["depth"], yerr=1e2 * data["err"], fmt="o", ms=3, label="data")
ax.plot(wl_model, 1e2 * model_depth(guess["T"], guess["R0"], guess["log_vmr"], guess["log_p_cloud"], binned=False),
        lw=0.8, color="gray", label="model (R = 500)")
ax.plot(data["wl"], 1e2 * m, "s", ms=3, color="tab:red", label="model, binned")
ax.set_xlabel("Wavelength [um]")
ax.set_ylabel("Transit depth [%]")
ax.legend()
plt.show()

# %%
#######################
# RETRIEVAL WITH NESTED SAMPLING (DYNESTY)
#######################
# Parameters and uniform priors: T [K], R0 [R_jup], log10 VMR of each molecule, log10 cloud-top
# pressure [bar]. The likelihood is Gaussian with the data errors.
import dynesty

PRIORS = {"T": (300.0, 2200.0), "R0": (1.0, 1.5), "log_vmr": (-12.0, -1.0), "log_p_cloud": (-6.0, 2.0)}


def run_retrieval(species, nlive=400, seed=1):
    names = ["T", "R0"] + [f"log_{sp}" for sp in species] + ["log_p_cloud"]
    lows = np.array([PRIORS["T"][0], PRIORS["R0"][0]] + [PRIORS["log_vmr"][0]] * len(species) + [PRIORS["log_p_cloud"][0]])
    highs = np.array([PRIORS["T"][1], PRIORS["R0"][1]] + [PRIORS["log_vmr"][1]] * len(species) + [PRIORS["log_p_cloud"][1]])
    y, e = data["depth"].to_numpy(), data["err"].to_numpy()
    norm = -0.5 * np.sum(np.log(2 * np.pi * e**2))

    def prior_transform(u):
        return lows + u * (highs - lows)

    def log_like(theta):
        log_vmr = dict(zip(species, theta[2:2 + len(species)]))
        if sum(10.0**v for v in log_vmr.values()) > 0.5:
            return -1e300
        m = model_depth(theta[0], theta[1], log_vmr, theta[-1])
        return norm - 0.5 * np.sum(((y - m) / e) ** 2)

    t0 = time.time()
    sampler = dynesty.NestedSampler(log_like, prior_transform, len(names), nlive=nlive,
                                    bound="multi", sample="rwalk", rstate=np.random.default_rng(seed))
    sampler.run_nested(dlogz=0.1, print_progress=False)
    res = sampler.results
    samples = dynesty.utils.resample_equal(res.samples, np.exp(res.logwt - res.logz[-1]))
    print(f"{len(names)} parameters, {res.ncall.sum()} likelihood calls, {time.time() - t0:.0f} s: "
          f"ln Z = {res.logz[-1]:.2f} +- {res.logzerr[-1]:.2f}")
    return dict(names=names, samples=samples, logz=res.logz[-1], logzerr=res.logzerr[-1], species=species)


full = run_retrieval(SPECIES)
post = pd.DataFrame(full["samples"], columns=full["names"])
print(post.quantile([0.16, 0.5, 0.84]).T.round(2))

# %%
#######################
# POSTERIORS AND BEST-FIT SPECTRUM
#######################
try:
    import corner
    corner.corner(post, show_titles=True, title_fmt=".2f", quantiles=[0.16, 0.5, 0.84])
    plt.show()
except ImportError:
    print("Install 'corner' for corner plots")

rng = np.random.default_rng(0)
draws = post.sample(200, random_state=1).to_numpy()
spectra = np.array([model_depth(d[0], d[1], dict(zip(SPECIES, d[2:2 + len(SPECIES)])), d[-1], binned=False)
                    for d in draws])
fig, ax = plt.subplots(figsize=(10, 4))
ax.fill_between(wl_model, *(1e2 * np.percentile(spectra, [2.5, 97.5], axis=0)), color="tab:orange", alpha=0.3, label="95% of posterior models")
ax.plot(wl_model, 1e2 * np.median(spectra, axis=0), color="tab:orange", lw=1, label="median model")
ax.errorbar(data["wl"], 1e2 * data["depth"], yerr=1e2 * data["err"], fmt="o", ms=3, color="k", label="data")
ax.set_xlabel("Wavelength [um]")
ax.set_ylabel("Transit depth [%]")
ax.legend()
plt.show()

# %%
#######################
# DETECTION SIGNIFICANCE OF ONE MOLECULE
#######################
# Retrieve again without TEST_MOLECULE. The Bayes factor B = Z_full / Z_without tells how much
# better the data are explained with the molecule; detection_sigma converts it to 'sigma'.
without = run_retrieval([sp for sp in SPECIES if sp != TEST_MOLECULE])
ln_B = full["logz"] - without["logz"]
ln_B_err = np.hypot(full["logzerr"], without["logzerr"])
print(f"\n{TEST_MOLECULE}: ln B = {ln_B:.1f} +- {ln_B_err:.1f}  ->  {detection_sigma(ln_B):.1f} sigma detection")
print("Try TEST_MOLECULE = 'SO2' or 'CH4': which molecules are actually required by the data?")
