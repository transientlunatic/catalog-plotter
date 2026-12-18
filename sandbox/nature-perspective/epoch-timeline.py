"""
Timeline of major epochs in ground-based gravitational-wave astronomy: the
LIGO-Virgo-KAGRA observing runs and the public release date of each
cumulative Gravitational-Wave Transient Catalog.

Observing-run boundaries reuse the values already established in
../gwtc5-talk-plots.py (OBSERVING_RUNS), so this figure stays consistent with
the other catalogue-epoch figures in this repository. Observing-run colours
come from ./palette.py, shared with gwtc4-overview.py and gw-comparison.py so
a given run is the same colour in every figure of this piece. Figure size
and base font size come from ./layout.py, shared across all four figures in
this piece so they're the same physical size (and print at the same true
point size) in the LaTeX document; this figure carries no title of its own
since it's captioned there instead.

Catalogue release dates are the public announcement dates (LIGO/Virgo/KAGRA
news releases, or the arXiv v1 submission date where no separate press
release was made):
  GWTC-1    2018-12-01  https://www.ligo.caltech.edu/news/ligo20181203
  GWTC-2    2020-10-28  https://www.ligo.caltech.edu/news/ligo20201028
  GWTC-2.1  2021-08-02  arXiv:2108.01045v1
  GWTC-3    2021-11-07  https://www.ligo.caltech.edu/news/ligo20211107
  GWTC-4.0  2025-08-26  https://www.ligo.caltech.edu/news/ligo20250826
  GWTC-5.0  2026-05-26  https://www.ligo.caltech.edu/news/ligo20260526
  GWTC-6.0  2026-12     (planned; exact day not yet announced, day-of-month
                         is a placeholder)

IR1 is a planned run starting November 2026 with no confirmed end date yet
(nominally ~6 months); it's drawn as a colour fading to nothing rather than a
hard-edged span, so the uncertainty is visible rather than implied by a made
-up end date.

Event-type colouration: everything on the timeline is either *confirmed*
(already happened, as of today) or *planned* (still in the future). Confirmed
observing runs and releases are drawn in ink/their run colour as normal;
anything still planned -- IR1, and any catalogue release dated after today --
is drawn in the same accent red, so the two "not real yet" epochs read as one
category regardless of whether they're a run or a release.

The time axis is true chronological scale (no compression of the gaps
between runs).
"""

from __future__ import annotations

import datetime as dt
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb

from layout import FIG_HEIGHT_IN, FIG_WIDTH_IN, FONT_SIZE
from palette import INK, MUTED, OBSERVING_RUN_COLOURS, PLANNED

# Pale, low-saturation blue used for every release's coverage bracket and
# connector, regardless of confirmed/planned status (that distinction still
# lives on the diamond markers themselves) -- a single calm colour reads as
# one consistent system rather than seven lines competing for attention,
# and sits clearly apart from both the grey-tan year gridlines and the
# saturated run-band colours.
BRACKET_COLOUR = "#9fc1e8"

SCRIPT_DIR = Path(__file__).resolve().parent

OBSERVING_RUNS = {
    # Start pulled back to GW150914's date (2015-09-14) rather than O1's
    # instrumental start (2015-09-18) -- see ../gwtc4-overview.py's
    # OBSERVING_RUNS comment for why.
    "O1": (dt.date(2015, 9, 14), dt.date(2016, 1, 12)),
    "O2": (dt.date(2016, 11, 30), dt.date(2017, 8, 25)),
    "O3a": (dt.date(2019, 4, 1), dt.date(2019, 10, 1)),
    "O3b": (dt.date(2019, 11, 1), dt.date(2020, 3, 27)),
    "O4a": (dt.date(2023, 5, 24), dt.date(2024, 1, 16)),
    "O4b": (dt.date(2024, 4, 10), dt.date(2025, 1, 28)),
    "O4c": (dt.date(2025, 1, 28), dt.date(2025, 11, 18)),
    # Planned run, no confirmed end date; end below is only a ~6-month
    # placeholder used to size the fade (see FADING_RUNS).
    "IR1": (dt.date(2027, 1, 13), dt.date(2027, 5, 1)),
}

# Runs whose end date isn't confirmed yet: drawn as a fade to nothing
# instead of a hard edge, so the uncertainty is visible in the figure.
FADING_RUNS = {"IR1"}

RELEASES = {
    "GWTC-1.0": dt.date(2018, 12, 1),
    "GWTC-2.0": dt.date(2020, 10, 28),
    "GWTC-2.1": dt.date(2021, 8, 2),
    "GWTC-3.0": dt.date(2021, 11, 7),
    "GWTC-4.0": dt.date(2025, 8, 26),
    "GWTC-5.0": dt.date(2026, 5, 26),
    "GWTC-6.0": dt.date(2026, 12, 15),
}

# Latest run whose data appears in each release. Every GWTC release is
# cumulative back to O1, so this single value implies the full coverage --
# "GWTC-3.0: O3b" means O1 through O3b, not O3b alone. GWTC-2.0 and
# GWTC-2.1 share the same latest run (the latter a deeper re-analysis of
# O3a's data, not a new run); O4c and IR1 have no entry -- O4c's release
# (GWTC-6.0) is still planned, and IR1 hasn't happened yet at all.
RELEASE_LATEST_RUN = {
    "GWTC-1.0": "O2",
    "GWTC-2.0": "O3a",
    "GWTC-2.1": "O3a",
    "GWTC-3.0": "O3b",
    "GWTC-4.0": "O4a",
    "GWTC-5.0": "O4b",
    "GWTC-6.0": "O4c",
}

TODAY = dt.date.today()

# y-extent of the observing-run band.
RUN_BAND_Y = 0.5
RUN_BAND_HEIGHT = 0.9

# Coverage brackets, one per release, each spanning from O1's start to that
# release's own latest run (see RELEASE_LATEST_RUN) -- since every release
# is a cumulative superset of the previous one, these nest rather than
# partition, so each needs its own height (BRACKET_STEP apart) rather than
# sharing one: at a shared height, two overlapping brackets are
# indistinguishable from one continuous bracket spanning both, which reads
# as more coverage than either release actually has.
BRACKET_BASE_Y = 1.0
BRACKET_STEP = 0.14

# Vertical size (data y-units) of the 45-degree kink in each release's
# connector -- fixed rather than sized to close the whole bracket-to-tier
# gap in one diagonal, since that gap's available width varies release to
# release and is, for several releases, narrower than a gap-closing
# diagonal would need. 0.25 comfortably fits even the tightest case
# (GWTC-2.0/GWTC-6.0, ~392 days between their bracket's right edge and
# their own release date) while leaving a clearly visible horizontal leg.
BEND_KINK_DY = 0.25

# GWTC-2.1's connector, at the default kink size above, bends only ~5
# months before its own date (Aug 2021) -- close enough to GWTC-3.0's own
# bend (~5 months before Nov 2021, so only ~3 months later) that the two
# diagonals ran close and near-parallel. A bigger kink here shifts GWTC-
# 2.1's bend substantially earlier (and shortens its horizontal leg
# correspondingly, since the bend is always a fixed distance before the
# release's own date) without affecting anything about GWTC-3.0's.
BEND_KINK_DY_OVERRIDE = {
    "GWTC-2.1": 0.7,
}

# GWTC-3.0 and GWTC-6.0 each land only ~3 and ~7 months after the
# *previous* release (GWTC-2.1, GWTC-5.0), which sits a full two tiers
# taller -- close enough in time that a plain centred label under either
# one gets cut through by that taller release's connector, which passes
# directly overhead on its way up. Nudging just these two labels right and
# reanchoring them (see the ha="left" branch below) clears them of it
# without touching anything about their diamond's true date position.
LABEL_NUDGE_DAYS = {
    "GWTC-3.0": 45,
    # Smaller than GWTC-3.0's -- GWTC-6.0 is the last release on the axis,
    # close enough to the right-hand edge that a matching 45-day nudge ran
    # its label past the figure boundary.
    "GWTC-6.0": 20,
}

# Cycled stem heights so release-date labels close in time don't collide.
# Three tiers (not two) because at this figure's width, two releases two
# apart in the list -- e.g. GWTC-2 and GWTC-3, ~13 months apart -- land on
# the same tier and touch; three tiers pushes same-tier pairs far enough
# apart in time to stay clear. 0.6 apart (not the original 0.4) so a
# two-line fontsize-9 label has clear room before the next tier's diamond
# -- the tighter spacing let adjacent labels/markers brush each other.
STEM_TIERS = (2.3, 2.9, 3.5)


def add_fading_bar(ax, start_num: float, end_num: float, colour: str, y: float, height: float) -> None:
    """Draw a run's band as a colour fading to nothing, for a run whose end
    date isn't confirmed yet -- a hard edge would imply a precision the data
    doesn't have."""
    rgb = to_rgb(colour)
    n = 256
    alpha = np.linspace(1.0, 0.0, n) ** 1.5
    rgba = np.zeros((1, n, 4))
    rgba[0, :, :3] = rgb
    rgba[0, :, 3] = alpha
    ax.imshow(
        rgba,
        extent=(start_num, end_num, y - height / 2, y + height / 2),
        aspect="auto",
        interpolation="bilinear",
        zorder=2,
    )


def plot_timeline(output: Path) -> None:
    fig, ax = plt.subplots(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))

    for name, (start, end) in OBSERVING_RUNS.items():
        start_num, end_num = mdates.date2num(start), mdates.date2num(end)
        colour = OBSERVING_RUN_COLOURS[name]
        if name in FADING_RUNS:
            add_fading_bar(ax, start_num, end_num, colour, RUN_BAND_Y, RUN_BAND_HEIGHT)
            label_x = start_num + 0.2 * (end_num - start_num)
        else:
            ax.barh(
                RUN_BAND_Y,
                width=end_num - start_num,
                left=start_num,
                height=RUN_BAND_HEIGHT,
                align="center",
                color=colour,
                edgecolor="white",
                linewidth=0.5,
                zorder=2,
            )
            label_x = (start_num + end_num) / 2
        ax.text(
            label_x,
            RUN_BAND_Y - RUN_BAND_HEIGHT / 2 - 0.12,
            name,
            ha="center",
            va="top",
            # A run's own bar can be under half an inch wide at this
            # figure's width (O3a/O3b are ~6/5 months apart) -- too narrow
            # for FONT_SIZE without adjacent labels touching.
            fontsize=FONT_SIZE - 2,
            color=INK,
        )
        if name in FADING_RUNS:
            ax.text(
                label_x,
                RUN_BAND_Y - RUN_BAND_HEIGHT / 2 - 0.38,
                "duration TBC",
                ha="center",
                va="top",
                fontsize=7,
                style="italic",
                color=MUTED,
            )

    # Axes limits, ticks, spines, grid and legend are all finalised before
    # any release/bracket is drawn, since the 45-degree connectors below
    # need the axes' final pixel aspect ratio to compute a dx that actually
    # *looks* 45 degrees -- a 1:1 slope in data units wouldn't (the x-axis
    # spans ~12 years, the y-axis a handful of units).
    ax.set_ylim(-0.5, max(STEM_TIERS) + 0.65)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(MUTED)
    ax.tick_params(axis="y", length=0)

    ax.xaxis_date()
    ax.xaxis.set_major_locator(mdates.YearLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.tick_params(axis="x", colors=INK)
    ax.set_xlim(mdates.date2num(dt.date(2015, 3, 1)), mdates.date2num(dt.date(2028, 3, 1)))
    ax.grid(axis="x", color="#e1e0d9", linewidth=0.6, zorder=0)

    # Legend for the confirmed/planned colouring -- self-explanatory for runs
    # (IR1 is visibly incomplete) but not for release markers, which
    # otherwise look identical apart from colour.
    ax.plot([], [], marker="D", color=INK, markersize=5, linestyle="none", label="Released")
    ax.plot([], [], marker="D", color=PLANNED, markersize=5, linestyle="none", label="Planned")
    ax.legend(
        loc="upper left",
        frameon=False,
        fontsize=7.5,
        handletextpad=0.4,
        borderaxespad=0,
        bbox_to_anchor=(0.0, 1.0),
    )

    fig.tight_layout()
    fig.canvas.draw()
    bbox = ax.get_window_extent(renderer=fig.canvas.get_renderer())
    xlim, ylim = ax.get_xlim(), ax.get_ylim()
    data_per_px_x = (xlim[1] - xlim[0]) / bbox.width
    data_per_px_y = (ylim[1] - ylim[0]) / bbox.height

    def dx_for_45(dy: float) -> float:
        """dx (in data units) that pairs with dy to look like a true
        45-degree line on screen, given the axes' actual pixel aspect."""
        return abs(dy) * (data_per_px_x / data_per_px_y)

    first_run_start = mdates.date2num(OBSERVING_RUNS["O1"][0])

    for i, (name, date) in enumerate(RELEASES.items()):
        x = mdates.date2num(date)
        tier = STEM_TIERS[i % len(STEM_TIERS)]
        event_colour = PLANNED if date > TODAY else INK

        # Coverage bracket: O1's start through this release's own latest
        # run (RELEASE_LATEST_RUN), on a height unique to this release so
        # nested brackets stay visually distinct (see BRACKET_STEP above).
        # Drawn in the release's own confirmed/planned colour, same as its
        # diamond -- it's the same status.
        latest_run = RELEASE_LATEST_RUN.get(name)
        if latest_run is not None:
            bracket_y = BRACKET_BASE_Y + i * BRACKET_STEP
            coverage_end = mdates.date2num(OBSERVING_RUNS[latest_run][1])
            # Drawn above the connectors (zorder=2 vs 1) so a bracket
            # always reads as passing in front of any connector crossing
            # it, rather than the two swapping which is on top at every
            # crossing depending on draw order -- with seven brackets
            # stacked BRACKET_STEP apart and some connectors (GWTC-1.0
            # especially) rising through several other rows to reach a
            # tier well above their own bracket, that inconsistency was
            # what actually made the crossings look tangled.
            ax.plot(
                [first_run_start, coverage_end],
                [bracket_y, bracket_y],
                color=event_colour,
                lw=1.0,
                zorder=2,
                alpha=0.7,
            )
            for tick_x in (first_run_start, coverage_end):
                ax.plot(
                    [tick_x, tick_x],
                    [bracket_y - 0.035, bracket_y + 0.035],
                    color=event_colour,
                    lw=1.0,
                    zorder=2,
                    alpha=0.7,
                )

            # Connector from the bracket's right end to the diamond, in
            # BRACKET_COLOUR throughout (distinct from the bracket itself)
            # and London Underground-map style: horizontal off the
            # bracket, a fixed-size 45-degree kink, then straight up into
            # the diamond from directly below. BEND_KINK_DY is fixed
            # (not sized to close the whole horizontal-to-tier gap in one
            # diagonal run) because that gap varies release to release,
            # and for several releases a diagonal sized to close it
            # outright is longer than the release actually lands after
            # its run -- it would have to start before the bracket even
            # ends. A small fixed kink comfortably fits every release's
            # gap and keeps all seven connectors the same shape.
            kink_dy = BEND_KINK_DY_OVERRIDE.get(name, BEND_KINK_DY)
            kink_y = bracket_y + kink_dy
            diag_dx = dx_for_45(kink_dy)
            kink_x = x - diag_dx
            ax.plot([coverage_end, kink_x], [bracket_y, bracket_y], color=BRACKET_COLOUR, lw=0.7, zorder=1)
            ax.plot([kink_x, x], [bracket_y, kink_y], color=BRACKET_COLOUR, lw=0.7, zorder=1)
            ax.plot([x, x], [kink_y, tier], color=BRACKET_COLOUR, lw=0.7, zorder=1)
        else:
            ax.plot(
                [x, x], [RUN_BAND_Y + RUN_BAND_HEIGHT / 2, tier], color=BRACKET_COLOUR, lw=0.7, zorder=1
            )

        ax.plot(x, tier, marker="D", markersize=5, color=event_colour, zorder=3)
        nudge = LABEL_NUDGE_DAYS.get(name, 0)
        ax.text(
            x + nudge,
            tier + 0.12,
            f"{name}\n{date:%b %Y}",
            ha="left" if nudge else "center",
            va="bottom",
            fontsize=9,
            color=INK,
            linespacing=1.3,
        )

    fig.savefig(output, dpi=300)
    fig.savefig(output.with_suffix(".pdf"))
    print(f"Wrote {output} and {output.with_suffix('.pdf')}")


def main() -> None:
    plot_timeline(SCRIPT_DIR / "epoch_timeline.png")


if __name__ == "__main__":
    main()
