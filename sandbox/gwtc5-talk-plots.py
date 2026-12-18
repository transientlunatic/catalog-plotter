"""
Generate talk plots for the GWTC catalogues: a polar "clock" diagram showing
detections across the observing runs, scatter plots of any catalogue
property against detection time, and scatter plots of one property against
another (coloured by observing run).

To plot something other than luminosity distance against time, add an entry
to ``TIME_SERIES_PLOTS`` at the bottom of this file (or call
``plot_property_vs_time`` directly with a different ``y_key``). To add
another property-vs-property plot, add an entry to ``PROPERTY_PLOTS`` (or
call ``plot_property_vs_property`` directly). To plot a property that isn't
in ``PROPERTIES`` yet, just add it there first so it gets a sensible axis
label/scale.

Pass ``--animate`` on the command line to also render an animated (GIF)
version of each time-series plot, with events appearing in chronological
order.
"""

from __future__ import annotations

import argparse
import datetime
import json
from pathlib import Path

import matplotlib.animation as animation
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
from gwpy.time import from_gps
from matplotlib import patheffects

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

SANDBOX_DIR = Path(__file__).resolve().parent
CATALOG_PATHS = [
    SANDBOX_DIR / "gwtc3.json",
    SANDBOX_DIR / "gwtc4.json",
    SANDBOX_DIR / "gwtc5.json",
]
OUTPUT_DIR = SANDBOX_DIR

# Epoch spanned by the clock diagram: start of O1 to end of O4c.
EPOCH_START_GPS = 1126623617
EPOCH_END_GPS = 1447516818

# BNS range (Mpc) used to normalise both the sensitivity arcs and the
# luminosity-distance radius in the clock diagram, so they share one scale.
BNS_RANGE_REFERENCE = 200.0

FONT_NAME = "Science Gothic"
BACKGROUND_COLOR = "#1A1A1D"
TEXT_COLOR = "white"
EVENT_MARKER_COLOR = "lightblue"

# Figure size (inches) for plots with a rectangular, 16:9 canvas, e.g.
# property-vs-property scatter plots. The clock diagram stays square since
# it's a circle.
FIGSIZE_16_9 = (7.11, 4.0)

# Animations render at a lower DPI than the static plots since they're many
# frames; "pillow" writes GIFs and needs no external binary (ffmpeg would
# give smaller/better mp4s but isn't guaranteed to be installed).
ANIMATION_FRAMES = 90
ANIMATION_FPS = 15
ANIMATION_DPI = 150
ANIMATION_WRITER = "pillow"

OBSERVING_RUNS = {
    # O1's instrumental start was 2015-09-18, but GW150914 (2015-09-14,
    # GPS 1126259462.4) predates that -- caught during an engineering run
    # just before O1 formally began. Every GWTC catalogue has always
    # counted it as an O1 detection regardless, so O1's start here is
    # pulled back to GW150914's own GPS time rather than the instrumental
    # boundary, so it reads as being in O1 rather than sitting before it.
    "O1": (1126259462.4, 1136649617),
    "O2": (1164556817, 1187733618),
    "O3a": (1238166018, 1253977218),
    "O3b": (1256655618, 1269363618),
    # "ER15": (1366556418, 1368975618),  # 2023-04-26 15:00 to 2023-05-24 15:00
    "O4a": (1368975618, 1389456018),  # 2023-05-24 15:00 to 2024-01-16 16:00
    # "ER16": (1394982018, 1396792818),  # 2024-03-20 15:00 to 2024-04-10 14:00
    "O4b": (1396792818, 1422118818),  # 2024-04-10 14:00 to 2025-01-28 17:00
    "O4c": (1422118818, 1447516818),  # 2025-01-28 17:00 to 2025-11-18 16:00
}

# H1, L1, V1 BNS range in Mpc, from arXiv:2605.27223 (GWTC-5.0 Introduction).
OBSERVING_RUN_SENSITIVITIES = {
    "O1": (80.0, 70.0, 0.0),
    "O2": (80.0, 100.0, 30.0),
    "O3a": (110.0, 140.0, 60.0),
    "O3b": (110.0, 140.0, 60.0),
    "O4a": (160.0, 170.0, 73.0),  # TODO: confirm against GWTC-4.0 Introduction
    "O4b": (160.0, 170.0, 73.0),
    "O4c": (160.0, 170.0, 73.0),
}

OBSERVING_RUN_COLORS = {
    "O1": "#FF4B2B",
    "O2": "#FF416C",
    "O3a": "#8F00FF",
    "O3b": "#00CFFF",
    "O4a": "#FFD700",
    "O4b": "#00FF7F",
    "O4c": "#F6F7E6",
}

# How to read/label/scale each catalogue property. Add an entry here to make
# a new property available to plot_property_vs_time / plot_clock_diagram.
PROPERTIES = {
    "geocent_time": {"label": "Detection time"},
    "luminosity_distance": {"label": "Luminosity distance / Mpc", "scale": "log"},
    "chirp_mass": {"label": r"Chirp mass / $M_\odot$", "scale": "log"},
    "total_mass": {"label": r"Total mass / $M_\odot$", "scale": "log"},
    "total_mass_source": {"label": r"Source-frame total mass / $M_\odot$", "scale": "log"},
    "mass_ratio": {"label": "Mass ratio", "scale": "linear"},
    "chi_eff": {"label": r"Effective spin $\chi_{eff}$", "scale": "linear"},
    "network_matched_filter_snr": {"label": "Network matched-filter SNR", "scale": "log"},
}


def _load_font(name: str):
    """Load a Google font via pyfonts, falling back to the matplotlib
    default if it can't be fetched (e.g. no network access)."""
    try:
        from pyfonts import load_google_font, set_default_font

        font = load_google_font(name)
        set_default_font(font)
        return font
    except Exception as error:
        print(f"Could not load font {name!r} ({error}); using the default font.")
        return None


FONT = _load_font(FONT_NAME)
plt.rcParams.update({"font.size": 10, "axes.labelcolor": TEXT_COLOR})

EPOCH_START_DT = from_gps(EPOCH_START_GPS)
EPOCH_END_DT = from_gps(EPOCH_END_GPS)


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------


def load_catalog(paths=CATALOG_PATHS) -> list[dict]:
    """Load and concatenate one or more GWTC-style catalogue JSON files."""
    events = []
    for path in paths:
        with open(path) as catalog_file:
            events.extend(json.load(catalog_file))
    return events


def extract(events: list[dict], keys: list[str]) -> list[dict]:
    """Pull the posterior median of each requested property out of ``events``.

    Events missing any of the requested properties are skipped (and reported)
    rather than raising, since not every catalogue entry has every property.
    """
    keys = list(dict.fromkeys(keys))
    rows = []
    for event in events:
        properties = event.get("properties", {})
        missing = [key for key in keys if key not in properties]
        if missing:
            print(f"Event {event.get('name', '<unknown>')} is missing {missing}; skipping.")
            continue
        rows.append({key: properties[key]["median"] for key in keys})
    return rows


# ---------------------------------------------------------------------------
# Small numeric helpers
# ---------------------------------------------------------------------------


def datetime_to_angle(dt, start=EPOCH_START_DT, end=EPOCH_END_DT) -> float:
    """Map a datetime onto [0, 2*pi) across the epoch spanned by start/end."""
    return (dt - start).total_seconds() / (end - start).total_seconds() * 2 * np.pi


def gps_to_angle(gps_time, start=EPOCH_START_DT, end=EPOCH_END_DT) -> float:
    return datetime_to_angle(from_gps(gps_time), start, end)


def observing_run_for_gps(gps_time) -> str | None:
    """Which entry of OBSERVING_RUNS a GPS time falls within, if any."""
    for run, (start_gps, end_gps) in OBSERVING_RUNS.items():
        if start_gps <= gps_time < end_gps:
            return run
    return None


def distance_to_radius(distance_mpc, reference=BNS_RANGE_REFERENCE) -> float:
    return 0.5 * distance_mpc / reference


def radius_to_distance(radius, reference=BNS_RANGE_REFERENCE) -> float:
    return radius * 2 * reference


def marker_size(value, scale=10.0):
    """Marker area from a (positive) property value, e.g. chirp mass."""
    return scale * np.log10(value)


def year_ticks(start=EPOCH_START_DT, end=EPOCH_END_DT):
    """Year labels/angles for the epoch axis. The first tick sits at the
    epoch start (partway through a year) rather than at a year boundary."""
    labels = [str(start.year)]
    locations = [0.0]
    for year in range(start.year + 1, end.year + 1):
        locations.append(datetime_to_angle(datetime.datetime(year, 1, 1), start, end))
        labels.append(str(year))
    return labels, locations


# ---------------------------------------------------------------------------
# Styling
# ---------------------------------------------------------------------------


def style_dark(fig, ax):
    ax.set_facecolor(BACKGROUND_COLOR)
    fig.patch.set_facecolor(BACKGROUND_COLOR)
    ax.tick_params(colors=TEXT_COLOR, which="both")
    ax.grid(color="gray", linestyle="--", linewidth=0.5, alpha=0.5)
    if ax.name == "polar":
        ax.spines["polar"].set_color("gray")


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------


def add_observing_run_arcs(ax):
    """Draw one translucent arc per detector's BNS range for each observing
    run. The arcs share a common baseline (rather than stacking), so overlaid
    alpha shows which detector had the best range."""
    for run, (start_gps, end_gps) in OBSERVING_RUNS.items():
        start_angle = gps_to_angle(start_gps)
        end_angle = gps_to_angle(end_gps)
        color = OBSERVING_RUN_COLORS.get(run, "gray")
        for bns_range in OBSERVING_RUN_SENSITIVITIES.get(run, (0.0, 0.0, 0.0)):
            ax.bar(
                x=start_angle,
                height=distance_to_radius(bns_range),
                width=end_angle - start_angle,
                bottom=0.01,
                align="edge",
                alpha=0.5,
                color=color,
                label=run,
            )
        ax.text(
            (start_angle + end_angle) / 2,
            0.25,
            run,
            ha="right",
            va="center",
            rotation=np.rad2deg((start_angle + end_angle) / 2),
            rotation_mode="anchor",
            color="white",
            alpha=0.3,
            font=FONT,
            path_effects=[patheffects.withStroke(linewidth=0.2, foreground="black")],
        )


def add_year_ticks_polar(ax):
    labels, locations = year_ticks()
    ax.set_xticks(locations)
    ax.set_xticklabels(labels, fontsize=6)


def add_year_ticks_time_axis(ax):
    """Year ticks for a plot whose x-axis is a normal (non-polar) datetime
    axis, e.g. plot_property_vs_time."""
    ax.xaxis.set_major_locator(mdates.YearLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.tick_params(axis="x", labelsize=6)


def add_observing_run_legend(ax):
    legend = ax.legend(loc="best", fontsize=6, framealpha=0.2, facecolor=BACKGROUND_COLOR, edgecolor="none")
    for text in legend.get_texts():
        text.set_color(TEXT_COLOR)


def add_bns_range_ticks(ax, radii=(0.1, 0.2, 0.5, 1.0, 3.0)):
    ax.set_yticks(radii)
    ax.set_yticklabels([str(int(radius_to_distance(r))) for r in radii], fontsize=6, ha="center")
    ax.tick_params(axis="y", which="major", pad=10, labelrotation=np.rad2deg(-np.pi / 4))


def _new_clock_axes():
    """A blank clock diagram: observing-run arcs and axis styling, no events."""
    fig, ax = plt.subplots(1, 1, dpi=300, figsize=(4, 4), subplot_kw={"projection": "polar"})
    ax.set_yscale("log")
    add_observing_run_arcs(ax)
    add_year_ticks_polar(ax)
    add_bns_range_ticks(ax)
    style_dark(fig, ax)
    return fig, ax


def _new_time_axes(y_key):
    """A blank property-vs-time plot: axis scale/labels/styling, no events."""
    prop = PROPERTIES.get(y_key, {})
    fig, ax = plt.subplots(1, 1, dpi=300, figsize=(4, 4))
    if prop.get("scale") == "log":
        ax.set_yscale("log")
    add_year_ticks_time_axis(ax)
    style_dark(fig, ax)
    ax.set_ylabel(prop.get("label", y_key), fontsize=6, labelpad=10)
    return fig, ax


def _new_property_axes(x_key, y_key):
    """A blank property-vs-property plot: axis scale/labels/styling, no
    events."""
    x_prop = PROPERTIES.get(x_key, {})
    y_prop = PROPERTIES.get(y_key, {})
    fig, ax = plt.subplots(1, 1, dpi=300, figsize=FIGSIZE_16_9)
    if x_prop.get("scale") == "log":
        ax.set_xscale("log")
    if y_prop.get("scale") == "log":
        ax.set_yscale("log")
    style_dark(fig, ax)
    ax.set_xlabel(x_prop.get("label", x_key), fontsize=6, labelpad=10)
    ax.set_ylabel(y_prop.get("label", y_key), fontsize=6, labelpad=10)
    return fig, ax


def _padded_range(values, log=False, factor=0.1):
    """Data min/max with a fractional margin, for fixing an axis range up
    front (e.g. so an animation's limits don't jump as points appear)."""
    lo, hi = float(np.min(values)), float(np.max(values))
    if log:
        pad = (np.log10(hi) - np.log10(lo)) * factor or 0.1
        return 10 ** (np.log10(lo) - pad), 10 ** (np.log10(hi) + pad)
    pad = (hi - lo) * factor or 1.0
    return lo - pad, hi + pad


def plot_clock_diagram(
    events,
    time_key="geocent_time",
    radius_key="luminosity_distance",
    size_key="chirp_mass",
    output=None,
):
    """Polar "clock" diagram: detection time as angle, ``radius_key`` as
    radius (normalised to BNS_RANGE_REFERENCE), ``size_key`` as marker size."""
    rows = extract(events, [time_key, radius_key, size_key])
    fig, ax = _new_clock_axes()

    angles = [gps_to_angle(row[time_key]) for row in rows]
    radii = [distance_to_radius(row[radius_key]) for row in rows]
    sizes = [marker_size(row[size_key]) for row in rows]
    ax.scatter(angles, radii, s=sizes, color=EVENT_MARKER_COLOR, alpha=0.5)

    if output:
        fig.savefig(output, dpi=300, bbox_inches="tight", facecolor=fig.get_facecolor())
    return fig, ax


def plot_property_vs_time(
    events,
    y_key="luminosity_distance",
    time_key="geocent_time",
    size_key="chirp_mass",
    output=None,
):
    """Scatter plot of any catalogue property against detection time."""
    rows = extract(events, [time_key, y_key, size_key])
    fig, ax = _new_time_axes(y_key)

    times = [from_gps(row[time_key]) for row in rows]
    values = [row[y_key] for row in rows]
    sizes = [marker_size(row[size_key]) for row in rows]
    ax.scatter(times, values, s=sizes, color=EVENT_MARKER_COLOR, alpha=0.5)

    if output:
        fig.savefig(output, dpi=300, bbox_inches="tight", facecolor=fig.get_facecolor())
    return fig, ax


def plot_property_vs_property(
    events,
    x_key,
    y_key,
    time_key="geocent_time",
    output=None,
):
    """Scatter plot of one catalogue property against another, with each
    event marked at its median value and coloured by the observing run that
    detected it."""
    rows = extract(events, [x_key, y_key, time_key])
    fig, ax = _new_property_axes(x_key, y_key)

    for run in OBSERVING_RUNS:
        run_rows = [row for row in rows if observing_run_for_gps(row[time_key]) == run]
        if not run_rows:
            continue
        xs = [row[x_key] for row in run_rows]
        ys = [row[y_key] for row in run_rows]
        ax.scatter(
            xs, ys, color=OBSERVING_RUN_COLORS.get(run, "gray"), label=run, alpha=0.7, edgecolor="none"
        )
    add_observing_run_legend(ax)

    if output:
        fig.savefig(output, dpi=300, bbox_inches="tight", facecolor=fig.get_facecolor())
    return fig, ax


# ---------------------------------------------------------------------------
# Animations
#
# Both animations reveal events in chronological order as a fixed number of
# frames sweep across the epoch. Axis ranges are fixed before the first frame
# so the plot doesn't rescale as points appear.
# ---------------------------------------------------------------------------


def animate_clock_diagram(
    events,
    time_key="geocent_time",
    radius_key="luminosity_distance",
    size_key="chirp_mass",
    output=None,
    n_frames=ANIMATION_FRAMES,
    fps=ANIMATION_FPS,
):
    """Animated clock diagram: events appear as detected and a "hand" sweeps
    round to show the current time."""
    rows = extract(events, [time_key, radius_key, size_key])
    rows.sort(key=lambda row: row[time_key])

    times = np.array([row[time_key] for row in rows])
    angles = np.array([gps_to_angle(row[time_key]) for row in rows])
    radii = np.array([distance_to_radius(row[radius_key]) for row in rows])
    sizes = np.array([marker_size(row[size_key]) for row in rows])

    fig, ax = _new_clock_axes()
    fig.set_dpi(ANIMATION_DPI)

    # Force autoscale over the full dataset up front, then fix it, so the
    # radial range doesn't grow frame-by-frame as points appear.
    probe = ax.scatter(angles, radii, alpha=0)
    ax.relim()
    ax.autoscale_view()
    radial_range = ax.get_ylim()
    probe.remove()
    ax.set_ylim(radial_range)

    scatter = ax.scatter([], [], color=EVENT_MARKER_COLOR, alpha=0.5)
    (hand,) = ax.plot([], [], color="white", linewidth=1, alpha=0.7, zorder=5)

    frame_times = np.linspace(EPOCH_START_GPS, EPOCH_END_GPS, n_frames)

    def update(frame_index):
        current_time = frame_times[frame_index]
        visible = times <= current_time
        offsets = np.column_stack([angles[visible], radii[visible]])
        scatter.set_offsets(offsets)
        scatter.set_sizes(sizes[visible])
        hand_angle = gps_to_angle(current_time)
        hand.set_data([hand_angle, hand_angle], radial_range)
        return scatter, hand

    anim = animation.FuncAnimation(fig, update, frames=n_frames, interval=1000 / fps)
    if output:
        anim.save(output, fps=fps, writer=ANIMATION_WRITER, dpi=ANIMATION_DPI)
    plt.close(fig)
    return anim


def animate_property_vs_time(
    events,
    y_key="luminosity_distance",
    time_key="geocent_time",
    size_key="chirp_mass",
    output=None,
    n_frames=ANIMATION_FRAMES,
    fps=ANIMATION_FPS,
):
    """Animated scatter plot of any catalogue property against detection
    time, revealing events in chronological order."""
    rows = extract(events, [time_key, y_key, size_key])
    rows.sort(key=lambda row: row[time_key])

    gps_times = np.array([row[time_key] for row in rows])
    x = mdates.date2num([from_gps(t) for t in gps_times])
    values = np.array([row[y_key] for row in rows])
    sizes = np.array([marker_size(row[size_key]) for row in rows])

    fig, ax = _new_time_axes(y_key)
    fig.set_dpi(ANIMATION_DPI)
    ax.set_xlim(EPOCH_START_DT, EPOCH_END_DT)
    is_log = PROPERTIES.get(y_key, {}).get("scale") == "log"
    ax.set_ylim(*_padded_range(values, log=is_log))

    scatter = ax.scatter([], [], color=EVENT_MARKER_COLOR, alpha=0.5)

    frame_times = np.linspace(EPOCH_START_GPS, EPOCH_END_GPS, n_frames)

    def update(frame_index):
        visible = gps_times <= frame_times[frame_index]
        offsets = np.column_stack([x[visible], values[visible]])
        scatter.set_offsets(offsets)
        scatter.set_sizes(sizes[visible])
        return (scatter,)

    anim = animation.FuncAnimation(fig, update, frames=n_frames, interval=1000 / fps)
    if output:
        anim.save(output, fps=fps, writer=ANIMATION_WRITER, dpi=ANIMATION_DPI)
    plt.close(fig)
    return anim


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

# Add (y_key, output filename) pairs here to generate more time-series plots.
TIME_SERIES_PLOTS = [
    ("luminosity_distance", "gwtc5-time-distance.png"),
    ("network_matched_filter_snr", "gwtc5-time-snr.png"),
]

# Add (x_key, y_key, output filename) triples here to generate more
# property-vs-property plots.
PROPERTY_PLOTS = [
    ("mass_ratio", "total_mass_source", "gwtc5-mass-ratio.png"),
    ("redshift", "chirp_mass_source", "gwtc5-redshift-chirp-mass.png"),
    ("chirp_mass_source", "chi_eff", "gwtc5-chirp-mass-chi-eff.png"),
    ("redshift", "chi_eff", "gwtc5-redshift-chi-eff.png"),
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--animate", action="store_true", help="Also render an animated (GIF) version of each plot."
    )
    parser.add_argument("--frames", type=int, default=ANIMATION_FRAMES, help="Number of animation frames.")
    parser.add_argument("--fps", type=int, default=ANIMATION_FPS, help="Animation frame rate.")
    args = parser.parse_args()

    events = load_catalog()

    plot_clock_diagram(events, output=OUTPUT_DIR / "gwtc5-clock.png")
    for y_key, filename in TIME_SERIES_PLOTS:
        plot_property_vs_time(events, y_key=y_key, output=OUTPUT_DIR / filename)
    for x_key, y_key, filename in PROPERTY_PLOTS:
        plot_property_vs_property(events, x_key=x_key, y_key=y_key, output=OUTPUT_DIR / filename)

    if args.animate:
        animate_clock_diagram(
            events, output=OUTPUT_DIR / "gwtc5-clock.gif", n_frames=args.frames, fps=args.fps
        )
        for y_key, filename in TIME_SERIES_PLOTS:
            gif_name = Path(filename).with_suffix(".gif").name
            animate_property_vs_time(
                events, y_key=y_key, output=OUTPUT_DIR / gif_name, n_frames=args.frames, fps=args.fps
            )


if __name__ == "__main__":
    main()
