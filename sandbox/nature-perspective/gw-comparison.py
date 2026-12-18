"""
Strain and inferred-mass comparison of GW150914 and GW250114.

Left column: whitened H1 strain, one event per row. Both events are
near-twins in total mass, so the same conditioning pipeline is applied to
each with identical parameters, and both panels are plotted on the same
time window and (whitened) strain scale. A pure low-pass filter isn't
enough on its own for two reasons: below ~20-30 Hz interferometer strain is
dominated by seismic noise many orders of magnitude louder than either
signal (so a high-pass component -- i.e. a bandpass -- is needed too), and
within the passband narrowband instrumental lines (mains harmonics,
calibration lines) are loud enough to swamp the chirp by eye. So the data
is whitened first (each detector's own ASD is flattened, which suppresses
those lines regardless of their exact frequency) and then bandpassed to
the sensitive band, following the standard gwpy recipe for this exact
plot. This is the same substance as the passband used in the original
GW150914 discovery-paper figure (Abbott et al. 2016, PRL 116, 061102, Fig.
1), which additionally hand-picked band-reject notches for each
instrumental line -- whitening achieves the same effect generically, which
matters here since GW150914 (O1) and GW250114 (O4b) have different
instrumental lines.

Strain data is fetched from GWOSC via gwpy and cached locally in ./data/
(git-ignored) so re-running the script doesn't re-download it.

Right column: a component-mass corner panel (mass_1 vs mass_2, source
frame) built from each event's public posterior-sample release, with both
events' credible-region contours overlaid on the same joint axes rather
than drawn as separate corner plots -- the point is to see directly how
much the two mass distributions overlap, which a side-by-side pair of
corner plots would make much harder to judge by eye. These are posteriors
(what the data infer the masses to be), not the analysis priors -- the
prior is an analysis choice shared by both events rather than something
that differs between them, so it wouldn't be a meaningful thing to compare
here.

Each event is coloured by the observing run it belongs to (GW150914 -> O1,
GW250114 -> O4b), using the shared per-run palette in ./palette.py -- the
same colours epoch-timeline.py and gwtc4-overview.py use for those runs,
and now shared with the mass contours too, so both columns read as the
same two events. Figure size and base font size come from ./layout.py,
shared across all four figures in this piece.

Run with an environment that has gwpy installed, e.g.:
   /cvmfs/software.igwn.org/conda/envs/igwn-py311/bin/python3 gw-comparison.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import h5py
import matplotlib.pyplot as plt
import numpy as np
from gwpy.timeseries import TimeSeries
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde

from layout import FIG_HEIGHT_IN, FIG_WIDTH_IN, FONT_SIZE
from palette import OBSERVING_RUN_COLOURS

SCRIPT_DIR = Path(__file__).resolve().parent
CACHE_DIR = SCRIPT_DIR / "data"
CACHE_DIR.mkdir(exist_ok=True)

DETECTOR = "H1"
SAMPLE_RATE = 4096

# Nominal merger GPS times and display metadata (GWOSC event portal:
# GWTC-1-confident/GW150914, GWTC-5.0/GW250114_082203). These are quoted to
# only ~0.1s precision, and don't account for the H1-specific arrival time
# (a few ms of detector-frame offset from the geocenter reference), so they
# land tens of ms away from the actual peak of the observed H1 strain --
# too coarse to use directly as the plot's zero point. They're used below
# only as a starting point to search for that peak; see find_peak_time.
#
# mass_file/mass_analysis point at each event's public PE data release
# (mass_file) and the specific analysis group within it (mass_analysis)
# used for the corner panel. GW150914's C01:Mixed is the release's own
# combined-waveform-model posterior; GW250114's release has no equivalent
# combined group, so IMRPhenomXPHM-SpinTaylor is used instead, matching the
# waveform model the release's own skymap was generated from.
EVENTS = {
    "GW150914": {
        "gps": 1126259462.4,
        "date": "14 Sep 2015",
        "snr": 25.2,
        "colour": OBSERVING_RUN_COLOURS["O1"],
        "mass_file": "/data/wiay/daniel/releases/gwtc2d1/IGWN-GWTC2p1-v2-GW150914_095045_PEDataRelease_mixed_cosmo.h5",
        "mass_analysis": "C01:Mixed",
    },
    "GW250114": {
        "gps": 1420878141.2,
        "date": "14 Jan 2025",
        "snr": 78.6,
        "colour": OBSERVING_RUN_COLOURS["O4b"],
        "mass_file": "/data/wiay/daniel/releases/gwtc5/IGWN-GWTC5p0-29ebe06b7_25-GW250114_082203-combined_PEDataRelease.hdf5",
        "mass_analysis": "C00:IMRPhenomXPHM-SpinTaylor",
    },
}

# Display window around merger -- wide enough to show the full in-band chirp
# for both events, which have similar total mass (and so similar in-band
# duration).
WINDOW_BEFORE = 0.25  # seconds before merger
WINDOW_AFTER = 0.05  # seconds after merger

# How far the nominal GPS time above can plausibly be from the true peak
# strain -- observed offsets for both events here are ~20-25ms, so 0.1s
# leaves comfortable headroom without risking a lock-on to an unrelated
# noise excursion further away.
PEAK_SEARCH_WINDOW = 0.1  # seconds

# Extra data fetched either side of the display window: whitening needs a
# long-enough stretch to estimate each detector's ASD, and the bandpass
# filter needs room to settle before/after the region we actually plot.
FETCH_PAD = 16.0  # seconds

BANDPASS = (35, 350)  # Hz -- matches the GW150914 discovery-paper passband
NOTCHES = (60, 120, 180)  # US mains harmonics; H1 and L1 are both US sites

# Credible-region contours drawn in the mass corner panel.
MASS_CRED_LEVELS = (0.5, 0.9)

# How far past each event's own sample range the KDE grid (and the axis
# limits derived from it) extend, as a fraction of that range -- enough for
# contours to close smoothly rather than clipping at the data's edge.
MASS_GRID_PAD = 0.25
MASS_GRID_SIZE = 200


def fetch_strain(name: str, gps: float) -> TimeSeries:
    """Fetch (and cache) raw open strain data around an event's merger time."""
    cache_file = CACHE_DIR / f"{name}_{DETECTOR}.hdf5"
    if cache_file.exists():
        return TimeSeries.read(cache_file)
    start = gps - WINDOW_BEFORE - FETCH_PAD
    end = gps + WINDOW_AFTER + FETCH_PAD
    data = TimeSeries.fetch_open_data(DETECTOR, start, end, sample_rate=SAMPLE_RATE, cache=True)
    data.write(cache_file)
    return data


def condition(data: TimeSeries) -> TimeSeries:
    """Whiten (per-detector ASD), bandpass, and notch mains harmonics.

    Whitening flattens each detector's own noise spectrum before the shared
    bandpass is applied, which is what actually makes the chirp visible by
    eye -- a bandpass alone leaves narrowband instrumental lines loud enough
    to dominate the plot. The result is in units of standard deviations,
    not physical strain, but that's fine here since we only care about the
    waveform *shape* and both panels get the identical treatment.
    """
    whitened = data.whiten()
    conditioned = whitened.bandpass(*BANDPASS)
    for freq in NOTCHES:
        conditioned = conditioned.notch(freq)
    return conditioned


def load_mass_posterior(path: str, analysis: str) -> tuple[np.ndarray, np.ndarray]:
    """Source-frame component-mass posterior samples (mass_1 >= mass_2) for
    one event's preferred PE analysis. Reads only the two needed columns
    out of the compound `posterior_samples` dataset, so this stays fast
    even against GW250114's ~1.7GB release file."""
    with h5py.File(path, "r") as datafile:
        posterior = datafile[analysis]["posterior_samples"]
        mass_1 = np.asarray(posterior["mass_1_source"])
        mass_2 = np.asarray(posterior["mass_2_source"])
    return mass_1, mass_2


def padded_range(values: np.ndarray, pad: float = MASS_GRID_PAD) -> tuple[float, float]:
    lo, hi = values.min(), values.max()
    margin = (hi - lo) * pad
    return lo - margin, hi + margin


def kde_grid(
    x: np.ndarray, y: np.ndarray, xlim: tuple[float, float], ylim: tuple[float, float]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate a Gaussian KDE of (x, y) on a regular grid spanning the
    given limits -- shared across events so both events' contours are drawn
    on directly comparable grids rather than each clipped to its own
    sample range."""
    xi = np.linspace(*xlim, MASS_GRID_SIZE)
    yi = np.linspace(*ylim, MASS_GRID_SIZE)
    xx, yy = np.meshgrid(xi, yi)
    kde = gaussian_kde(np.vstack([x, y]))
    zz = kde(np.vstack([xx.ravel(), yy.ravel()])).reshape(xx.shape)
    return xx, yy, zz


def kde_1d(x: np.ndarray, xlim: tuple[float, float]) -> tuple[np.ndarray, np.ndarray]:
    xi = np.linspace(*xlim, MASS_GRID_SIZE)
    return xi, gaussian_kde(x)(xi)


def credible_density_levels(zz: np.ndarray, credible_levels: tuple[float, ...] = MASS_CRED_LEVELS) -> list[float]:
    """Density thresholds enclosing each fraction of total probability mass
    in `credible_levels`, returned ascending -- the order matplotlib's
    contour/contourf need, and equivalent to descending enclosed
    probability (a 90% credible region always sits at a lower density
    threshold than a 50% one, since it covers more of the tails)."""
    descending = np.sort(zz.ravel())[::-1]
    cumulative = np.cumsum(descending)
    cumulative /= cumulative[-1]
    thresholds = [descending[min(np.searchsorted(cumulative, level), len(descending) - 1)] for level in credible_levels]
    return sorted(thresholds)


def find_peak_time(series: TimeSeries, nominal_gps: float, window: float = PEAK_SEARCH_WINDOW) -> float:
    """GPS time of the largest-magnitude sample within `window` seconds of
    `nominal_gps` -- used as the true zero point in place of the coarser
    catalogue GPS time (see the EVENTS comment above)."""
    times = series.times.value
    nearby = np.abs(times - nominal_gps) <= window
    local_times = times[nearby]
    local_values = series.value[nearby]
    return local_times[np.argmax(np.abs(local_values))]


def plot_strain_column(gridspec, conditioned: dict[str, TimeSeries]) -> None:
    """Left column: whitened strain, one row per event, sharing a time and
    strain axis so the two chirps are directly comparable."""
    axes = gridspec.subplots(sharex=True, sharey=True)

    for ax, (name, info) in zip(axes, EVENTS.items()):
        series = conditioned[name]
        peak_gps = find_peak_time(series, info["gps"])
        t_ms = (series.times.value - peak_gps) * 1000
        mask = (t_ms >= -WINDOW_BEFORE * 1000) & (t_ms <= WINDOW_AFTER * 1000)

        ax.axvline(0, color="0.7", lw=0.8, ls="--", zorder=1)
        ax.plot(t_ms[mask], series.value[mask], color=info["colour"], lw=1.2, zorder=2)
        ax.set_xlim(-WINDOW_BEFORE * 1000, WINDOW_AFTER * 1000)
        ax.tick_params(axis="both", labelsize=FONT_SIZE)
        ax.set_ylabel("Whitened strain", fontsize=FONT_SIZE)

    axes[0].tick_params(labelbottom=False)
    axes[-1].set_xlabel("Time from merger / ms", fontsize=FONT_SIZE)


def plot_mass_corner(gridspec, mass_posteriors: dict[str, tuple[np.ndarray, np.ndarray]]) -> None:
    """Right column: a component-mass corner panel -- mass_1 marginal
    (top), mass_2 marginal (right, rotated), and their joint posterior
    (bottom-left) with both events' credible-region contours overlaid in
    their own event colour, so the overlap between the two mass
    distributions reads directly off the joint panel. The top-right cell
    of the 2x2 corner grid is left empty by convention (there's no second
    joint pairing to put there with only two parameters); it hosts the
    event-colour legend instead.
    """
    (top_left, top_right), (bottom_left, bottom_right) = gridspec.subplots()

    mass_1_all = np.concatenate([mass_1 for mass_1, _ in mass_posteriors.values()])
    mass_2_all = np.concatenate([mass_2 for _, mass_2 in mass_posteriors.values()])
    xlim = padded_range(mass_1_all)
    ylim = padded_range(mass_2_all)

    # Equal-mass reference -- both events sit close to it, which the
    # contours alone don't make obvious at a glance.
    diag_lo, diag_hi = min(xlim[0], ylim[0]), max(xlim[1], ylim[1])
    bottom_left.plot([diag_lo, diag_hi], [diag_lo, diag_hi], color="0.75", lw=0.8, ls=":", zorder=1)

    for name, (mass_1, mass_2) in mass_posteriors.items():
        colour = EVENTS[name]["colour"]

        xx, yy, zz = kde_grid(mass_1, mass_2, xlim, ylim)
        # mass_1 >= mass_2 by definition (primary is the more massive
        # component) -- true density above the diagonal is exactly zero,
        # not just small, but gaussian_kde's symmetric kernel doesn't know
        # that and leaks some density across it for samples near the
        # boundary. Zero it back out before drawing contours or computing
        # credible levels, rather than let the plot suggest m_2 > m_1 is
        # part of the posterior.
        zz = np.where(yy <= xx, zz, 0.0)
        levels = credible_density_levels(zz)
        bottom_left.contourf(xx, yy, zz, levels=[levels[0], zz.max()], colors=[colour], alpha=0.15, zorder=2)
        bottom_left.contour(xx, yy, zz, levels=levels, colors=colour, linewidths=(0.9, 1.5), zorder=3)

        m1_grid, m1_density = kde_1d(mass_1, xlim)
        top_left.fill_between(m1_grid, m1_density, color=colour, alpha=0.25, lw=0, zorder=2)
        top_left.plot(m1_grid, m1_density, color=colour, lw=1.1, zorder=3)

        m2_grid, m2_density = kde_1d(mass_2, ylim)
        bottom_right.fill_betweenx(m2_grid, m2_density, color=colour, alpha=0.25, lw=0, zorder=2)
        bottom_right.plot(m2_density, m2_grid, color=colour, lw=1.1, zorder=3)

    bottom_left.set_xlim(xlim)
    bottom_left.set_ylim(ylim)
    bottom_left.set_xlabel(r"Primary mass $m_1 / M_\odot$", fontsize=FONT_SIZE)
    bottom_left.set_ylabel(r"Secondary mass $m_2 / M_\odot$", fontsize=FONT_SIZE)
    bottom_left.tick_params(axis="both", labelsize=FONT_SIZE - 1)

    top_left.set_xlim(xlim)
    top_left.set_ylim(bottom=0)
    top_left.tick_params(labelbottom=False, labelleft=False, bottom=False, left=False)
    for side in ("top", "right", "left"):
        top_left.spines[side].set_visible(False)
    # Importing gwpy (for the strain data) sets axes.grid=True globally as
    # an import side effect, which is why every axes in this figure gets a
    # grid despite no .grid() call anywhere here. On a marginal density
    # silhouette it's just visual noise -- there's nothing to read
    # coordinates off since the value axis itself is hidden above -- so
    # it's switched off on these two panels specifically; the joint panel
    # and strain panels keep it, since actual coordinates matter there.
    top_left.grid(False)

    bottom_right.set_ylim(ylim)
    bottom_right.set_xlim(left=0)
    bottom_right.tick_params(labelbottom=False, labelleft=False, bottom=False, left=False)
    for side in ("top", "right", "bottom"):
        bottom_right.spines[side].set_visible(False)
    bottom_right.grid(False)

    top_right.axis("off")
    handles = [Line2D([], [], color=EVENTS[name]["colour"], lw=1.5, label=name) for name in mass_posteriors]
    top_right.legend(handles=handles, loc="center left", frameon=False, fontsize=FONT_SIZE - 1)


def plot_comparison(
    conditioned: dict[str, TimeSeries],
    mass_posteriors: dict[str, tuple[np.ndarray, np.ndarray]],
    output: Path,
) -> None:
    fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
    outer = fig.add_gridspec(1, 2, width_ratios=(1.3, 1.0), wspace=0.45)
    strain_gs = outer[0].subgridspec(2, 1, hspace=0.08)
    corner_gs = outer[1].subgridspec(2, 2, width_ratios=(3, 1), height_ratios=(1, 3), hspace=0.06, wspace=0.06)

    plot_strain_column(strain_gs, conditioned)
    plot_mass_corner(corner_gs, mass_posteriors)

    fig.savefig(output, dpi=300)
    fig.savefig(output.with_suffix(".pdf"))
    print(f"Wrote {output} and {output.with_suffix('.pdf')}")


def main() -> None:
    conditioned = {name: condition(fetch_strain(name, info["gps"])) for name, info in EVENTS.items()}
    mass_posteriors = {
        name: load_mass_posterior(info["mass_file"], info["mass_analysis"]) for name, info in EVENTS.items()
    }
    plot_comparison(conditioned, mass_posteriors, SCRIPT_DIR / "gw150914_gw250114_comparison.png")


if __name__ == "__main__":
    main()
