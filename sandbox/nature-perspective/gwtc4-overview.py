"""
Overview of all GWTC-3/4/5 detections: luminosity distance against detection
time, with each observing run's H1/L1/V1 binary-neutron-star range drawn as
a stack of coloured bands beneath the events it produced.

Split out of clock-diagram.ipynb, which built this alongside a polar "clock"
version of the same idea (angle = detection time, radius = distance) that
has since been deprecated in favour of this plain time-axis version -- it's
easier to read and label. Observing-run boundaries and BNS ranges reuse the
values already established in ../gwtc5-talk-plots.py (OBSERVING_RUNS /
OBSERVING_RUN_SENSITIVITIES), so this figure stays consistent with the other
catalogue-epoch figures in this repository. Observing-run *colours*, however,
come from ./palette.py instead of gwtc5-talk-plots.py's OBSERVING_RUN_COLORS
-- that palette was tuned for gwtc5-talk-plots.py's dark background, and
reusing it here (on this figure's white background) both washed out O4c
(a near-white cream) and didn't match the run colours used in
epoch-timeline.py and gw-comparison.py, the other two figures in this
piece that also key colour to observing run. Figure size and base font size
come from ./layout.py, shared across all four figures in this piece.

Two things distinguish this from a plain time-series scatter:

* Event-type encoding: each event is classified as BBH/NSBH/BNS from its
  source-frame component masses, using the same 3 solar-mass NS/BH boundary
  already used in python/catplot/plotting.py (Posterior2D._plot_mass_component_lines).
  This is a second categorical dimension layered on top of observing-run
  colour (used for the run bands below), so it's carried by marker *shape*
  rather than a second set of hues: the eight-slot run palette is already
  spent on seven observing runs here, and the dataviz skill's own guidance
  for a categorical dimension past the slot budget is to fold it into a
  composite encoding rather than mint more hues that would collide with
  (and be mistaken for) the run colours.
* Compressed time axis: the years each run was *not* observing are squeezed
  to a fixed-width gap (see build_segments/GAP_DAYS below) rather than
  drawn at true chronological scale, so the runs -- and the events in them --
  don't have to share horizontal space with years of downtime. Each gap is
  shaded and marked with a pair of break ticks so the discontinuity reads at
  a glance. This is the opposite choice to ../epoch-timeline.py, which keeps
  true chronological scale deliberately (see that file's docstring); the two
  figures answer different questions -- this one is about the detections,
  that one is about the calendar.

Catalogue data comes from ./data/gwtc_far_consistent.json (see
./fetch_far_consistent_catalogue.py), a single FAR<1/yr cut applied
uniformly across O1-O4b via the GWOSC event API. This deliberately
replaces the older approach of trusting each era's own "confident"
disposition as published: O1-O3b's confident lists were selected on
p_astro, O4a/O4b's on FAR, and those aren't the same cut (FAR<1/yr is more
constraining than p_astro>0.5, not less -- e.g. GWTC-3-confident includes
11 events with FAR>1/yr) -- so a plot mixing both didn't have one
consistent meaning for "this event is in the catalogue" across its own
time axis. See fetch_far_consistent_catalogue.py's docstring for the full
rationale and what it changes (both drops and additions) relative to the
per-era confident lists.

Run with an environment that has gwpy installed, e.g.:
   /cvmfs/software.igwn.org/conda/envs/igwn/bin/python3 gwtc4-overview.py
"""

from __future__ import annotations

import datetime
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from gwpy.time import from_gps, to_gps
from matplotlib.transforms import blended_transform_factory

from layout import FIG_HEIGHT_IN, FIG_WIDTH_IN, FONT_SIZE
from palette import INK, MUTED, OBSERVING_RUN_COLOURS as OBSERVING_RUN_COLORS

SCRIPT_DIR = Path(__file__).resolve().parent
CATALOG_PATHS = [
    SCRIPT_DIR / "data" / "gwtc_far_consistent.json",
]

# Observing-run GPS boundaries, and each run's H1/L1/V1 BNS range in Mpc
# (arXiv:2605.27223, GWTC-5.0 Introduction) -- see ../gwtc5-talk-plots.py.
# O1's start is pulled back to GW150914's own GPS time rather than O1's
# instrumental start (2015-09-18) -- GW150914 (2015-09-14) predates that,
# caught during a pre-O1 engineering run, but every GWTC catalogue has
# always counted it as an O1 detection regardless. Without this, GW150914's
# marker below would fall just before the O1 band rather than inside it.
OBSERVING_RUNS = {
    "O1": (1126259462.4, 1136649617),
    "O2": (1164556817, 1187733618),
    "O3a": (1238166018, 1253977218),
    "O3b": (1256655618, 1269363618),
    "O4a": (1368975618, 1389456018),
    "O4b": (1396792818, 1422118818),
    #"O4c": (1422118818, 1447516818),
}

OBSERVING_RUN_SENSITIVITIES = {
    "O1": (80.0, 70.0, 0.0),
    "O2": (80.0, 100.0, 30.0),
    "O3a": (110.0, 140.0, 60.0),
    "O3b": (110.0, 140.0, 60.0),
    "O4a": (160.0, 170.0, 0),
    "O4b": (160.0, 170.0, 73.0),
    "O4c": (160.0, 170.0, 73.0),
}

# NS/BH boundary used to classify events by component masses -- matches
# python/catplot/plotting.py's m_value=3.0 default.
NS_MASS_THRESHOLD = 3.0

# Event-type is carried by marker shape, not colour -- see module docstring.
EVENT_TYPE_MARKERS = {
    "BBH": "o",
    "NSBH": "^",
    "BNS": "s",
}

Y_LABEL = "Luminosity distance / Mpc"
Y_BOTTOM = 10.0  # lower edge of the run bands and the (log-scale) y-axis

# Width (days) every inter-run gap is compressed to, regardless of its real
# duration -- see build_segments.
GAP_DAYS = 60.0


def load_events(paths: list[Path] = CATALOG_PATHS) -> list[dict]:
    """Load and concatenate one or more GWTC-style catalogue JSON files."""
    events: list[dict] = []
    for path in paths:
        with open(path) as catalog_file:
            events.extend(json.load(catalog_file))
    return events


def extract(events: list[dict], keys: list[str]) -> list[dict]:
    """Pull the posterior median of each requested property out of
    ``events``. Events missing any of the requested properties are skipped
    (and reported) rather than raising."""
    rows = []
    for event in events:
        properties = event.get("properties", {})
        missing = [key for key in keys if key not in properties]
        if missing:
            print(f"Event {event.get('name', '<unknown>')} is missing {missing}; skipping.")
            continue
        rows.append({key: properties[key]["median"] for key in keys})
    return rows


def classify_event(mass_1_source: float, mass_2_source: float) -> str:
    """BBH/NSBH/BNS from source-frame component masses either side of
    NS_MASS_THRESHOLD."""
    is_ns_1 = mass_1_source < NS_MASS_THRESHOLD
    is_ns_2 = mass_2_source < NS_MASS_THRESHOLD
    if is_ns_1 and is_ns_2:
        return "BNS"
    if is_ns_1 or is_ns_2:
        return "NSBH"
    return "BBH"


def marker_size(snr: float, scale: float = 10.0) -> float:
    # Network SNR here ranges ~8 (the FAR<1/yr sample's rough detection
    # floor) to ~79 (GW250114), so unlike the chirp-mass version this used
    # to be, log10(snr) never approaches the near-zero-area problem that
    # needed a shift -- log10(8) is already comfortably positive.
    return 1.4*snr#scale * np.log10(snr)


# ---------------------------------------------------------------------------
# Compressed time axis
#
# Each observing run keeps true chronological scale internally; the dead
# time *between* runs is squeezed to a fixed GAP_DAYS width. A "segment" is
# (run name, start_gps, end_gps, x0, x1) where x0/x1 are the run's position
# on the compressed axis, in days.
# ---------------------------------------------------------------------------


def build_segments(runs: dict = OBSERVING_RUNS, gap_days: float = GAP_DAYS) -> list[tuple]:
    ordered = sorted(runs.items(), key=lambda kv: kv[1][0])
    segments = []
    x = 0.0
    for name, (start_gps, end_gps) in ordered:
        duration_days = (end_gps - start_gps) / 86400.0
        segments.append((name, start_gps, end_gps, x, x + duration_days))
        x += duration_days + gap_days
    return segments


def gps_to_x(gps_time: float, segments: list[tuple]) -> float:
    """Map a GPS time onto the compressed axis. Times during a run scale
    linearly within that run's segment; times in a gap are placed
    proportionally within the compressed gap; times before the first run or
    after the last extrapolate at true (uncompressed) scale."""
    for _, start_gps, end_gps, x0, x1 in segments:
        if start_gps <= gps_time <= end_gps:
            frac = (gps_time - start_gps) / (end_gps - start_gps)
            return x0 + frac * (x1 - x0)
    if gps_time < segments[0][1]:
        return segments[0][3] - (segments[0][1] - gps_time) / 86400.0
    if gps_time > segments[-1][2]:
        return segments[-1][4] + (gps_time - segments[-1][2]) / 86400.0
    for (_, _, prev_end, _, prev_x1), (_, next_start, _, next_x0, _) in zip(segments, segments[1:]):
        if prev_end <= gps_time <= next_start:
            frac = (gps_time - prev_end) / (next_start - prev_end)
            return prev_x1 + frac * (next_x0 - prev_x1)
    raise AssertionError(f"GPS time {gps_time} did not match any segment or gap")


def month_year_ticks(segments: list[tuple]) -> tuple[list[str], list[float]]:
    """Month/year label at the start and end of every observing run, so
    each run's actual date range reads directly off the axis -- rather than
    the previous scheme of one tick per calendar year, which left short or
    single-year runs (e.g. O3a) with no date of their own."""
    labels: list[str] = []
    locations: list[float] = []
    for _, start_gps, end_gps, x0, x1 in segments:
        labels.append(from_gps(start_gps).strftime("%b %Y"))
        locations.append(x0)
        labels.append(from_gps(end_gps).strftime("%b %Y"))
        locations.append(x1)
    return labels, locations


def add_gap_breaks(ax, segments: list[tuple]) -> None:
    """Shade each compressed gap and mark it with a pair of diagonal break
    ticks, so the axis discontinuity reads at a glance."""
    trans = blended_transform_factory(ax.transData, ax.transAxes)
    for (_, _, _, _, prev_x1), (_, _, _, next_x0, _) in zip(segments, segments[1:]):
        ax.axvspan(prev_x1, next_x0, color=MUTED, alpha=0.12, zorder=0, lw=0)
        mid = (prev_x1 + next_x0) / 2
        dx = max((next_x0 - prev_x1) * 0.18, 0.5)
        for shift in (-dx, dx):
            ax.plot(
                [mid + shift - dx * 0.4, mid + shift + dx * 0.4],
                [-0.035, 0.035],
                transform=trans,
                color=MUTED,
                linewidth=1.1,
                solid_capstyle="round",
                clip_on=False,
                zorder=5,
            )


def add_observing_run_bands(ax, segments: list[tuple]) -> None:
    """Each run's H1/L1/V1 BNS range as a stack of translucent bars sharing
    a common baseline, so the overlaid alpha shows which detector had the
    best range that run."""
    for run, _, _, x0, x1 in segments:
        color = OBSERVING_RUN_COLORS.get(run, "gray")
        for bns_range in OBSERVING_RUN_SENSITIVITIES.get(run, (0.0, 0.0, 0.0)):
            ax.bar(
                x=x0,
                height=max(bns_range - Y_BOTTOM, 0.0),
                width=x1 - x0,
                bottom=Y_BOTTOM,
                align="edge",
                alpha=0.5,
                color=color,
                zorder=2,
            )
        ax.text(
            (x0 + x1) / 2,
            Y_BOTTOM * 2.5,
            run,
            ha="center",
            va="center",
            fontsize=7,
            color=INK,
            zorder=3,
        )


def add_event_type_legend(ax) -> None:
    handles = [
        ax.scatter([], [], marker=marker, color=INK, alpha=0.7, edgecolor="none", label=label)
        for label, marker in EVENT_TYPE_MARKERS.items()
    ]
    ax.legend(
        handles=handles,
        title="Candidate type",
        loc="upper left",
        fontsize=7,
        title_fontsize=7,
        frameon=False,
    )


def plot_overview(events: list[dict], output: Path) -> None:
    rows = extract(
        events,
        ["geocent_time", "luminosity_distance", "network_matched_filter_snr", "mass_1_source", "mass_2_source"],
    )
    segments = build_segments()

    fig, ax = plt.subplots(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
    ax.set_yscale("log")

    add_observing_run_bands(ax, segments)
    add_gap_breaks(ax, segments)

    xs = [gps_to_x(row["geocent_time"], segments) for row in rows]
    distances = [row["luminosity_distance"] for row in rows]
    sizes = [marker_size(row["network_matched_filter_snr"], scale=15) for row in rows]
    types = [classify_event(row["mass_1_source"], row["mass_2_source"]) for row in rows]

    # One scatter call per event type: marker shape can't vary within a
    # single ax.scatter call the way colour can.
    for event_type, marker in EVENT_TYPE_MARKERS.items():
        idx = [i for i, t in enumerate(types) if t == event_type]
        if not idx:
            continue
        ax.scatter(
            [xs[i] for i in idx],
            [distances[i] for i in idx],
            s=[sizes[i] for i in idx],
            marker=marker,
            color=INK,
            alpha=0.7,
            zorder=4,
            edgecolor="none",
        )
    add_event_type_legend(ax)

    labels, locations = month_year_ticks(segments)
    ax.set_xticks(locations)
    ax.set_xticklabels(labels, fontsize=6, rotation=45, ha="right")
    ax.tick_params(axis="x", colors=INK)
    ax.tick_params(axis="y", labelsize=8, colors=INK)
    ax.grid(axis="x", color=MUTED, linestyle=":", linewidth=0.5, alpha=0.6, zorder=0)

    pad_days = 15.0
    ax.set_xlim(segments[0][3] - pad_days, segments[-1][4] + pad_days)
    ax.set_ylabel(Y_LABEL, fontsize=FONT_SIZE)
    ax.set_ylim(Y_BOTTOM, None)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

    fig.tight_layout()
    fig.savefig(output, dpi=300)
    fig.savefig(output.with_suffix(".pdf"))
    print(f"Wrote {output} and {output.with_suffix('.pdf')}")


def main() -> None:
    events = load_events()
    plot_overview(events, SCRIPT_DIR / "gwtc4-overview.png")


if __name__ == "__main__":
    main()
