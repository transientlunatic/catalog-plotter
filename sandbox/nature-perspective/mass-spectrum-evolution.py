"""
Compare the inferred BBH primary-mass spectrum across three catalogue
releases: GWTC-3.0, GWTC-4.0, and GWTC-5.0.

Each catalogue's mass spectrum here comes from the *same* population model
family (a broken-power-law-plus-two-Gaussian-peaks mass function, with
Gaussian component spins and a power-law redshift evolution) fit
independently to each catalogue's event list. That keeps the comparison
about how more data changes the inferred spectrum, rather than
differences between population models. This is possible because:
  - the GWTC-4.0 population paper's data release includes a refit of the
    GWTC-3.0 event list with this exact model, specifically for this kind
    of before/after comparison (see its figure_4.py), and
  - the GWTC-5.0 release fits an updated version of the same family (an
    "mmax" refinement) to the O4b-complete event list, and its own figure
    notebooks overlay it directly against the GWTC-4.0 file above.

Data provenance (all official LVK population-paper data releases on
Zenodo):
  GWTC-3.0 (refit): record 16911563, analyses_BBH.tar ->
    BBHMassSpinRedshift_BrokenPowerLawTwoPeaks_GaussianComponentSpins_PowerLawRedshift_GWTC3.h5
  GWTC-4.0: record 16911563, analyses_BBH.tar (also bundled, for
    convenience, in record 20292639's GWTC-4.0-aux.tar.gz) ->
    BBHMassSpinRedshift_BrokenPowerLawTwoPeaks_GaussianComponentSpins_PowerLawRedshift.h5
  GWTC-5.0: record 20292639, popsummary_files.tar.gz ->
    gwtc5_updated_default_mmax_mass_TwoPeakBrokenPowerLawSmoothedMassDistribution_redshift_PowerLawRedshift_magnitude_iid_spin_magnitude_gaussian_tilt_iid_spin_orientation_popsummary_result.h5

Both source tars are tens of GB, so rather than downloading them whole this
script pulls out only the member it needs:
  - analyses_BBH.tar is uncompressed, so a member can be found and fetched
    with a handful of small HTTP range requests (read a 512-byte tar
    header, jump straight to the next one using its size field, repeat).
  - popsummary_files.tar.gz is gzip-compressed, so byte offsets aren't
    addressable; instead the stream is decompressed sequentially and
    discarded until the target member is found, at which point (and only
    at which point) its bytes are written to disk. This still means
    downloading/decompressing everything *before* the target member, but
    nothing after it, and nothing is ever staged on disk except the
    member itself. (Long member names in this archive are stored as PAX
    extended headers, which are decoded to recover the true name -- the
    plain ustar name field truncates anything past 100 bytes.)

Everything fetched is cached in ./data/ (git-ignored) so re-running the
script doesn't repeat any of this.

Run with an environment that has h5py installed, e.g.:
    /cvmfs/software.igwn.org/conda/envs/igwn-py311/bin/python3 mass-spectrum-evolution.py
"""

from __future__ import annotations

import tarfile
import urllib.request
import zlib
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgba
from matplotlib.legend_handler import HandlerBase
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from layout import FIG_HEIGHT_IN, FIG_WIDTH_IN, FONT_SIZE

SCRIPT_DIR = Path(__file__).resolve().parent
CACHE_DIR = SCRIPT_DIR / "data"
CACHE_DIR.mkdir(exist_ok=True)

MODEL_MEMBER_GWTC4 = "BBHMassSpinRedshift_BrokenPowerLawTwoPeaks_GaussianComponentSpins_PowerLawRedshift.h5"
MODEL_MEMBER_GWTC3 = (
    "BBHMassSpinRedshift_BrokenPowerLawTwoPeaks_GaussianComponentSpins_PowerLawRedshift_GWTC3.h5"
)
MODEL_MEMBER_GWTC5 = (
    "gwtc5_updated_default_mmax_mass_TwoPeakBrokenPowerLawSmoothedMassDistribution_redshift_"
    "PowerLawRedshift_magnitude_iid_spin_magnitude_gaussian_tilt_iid_spin_orientation_"
    "popsummary_result.h5"
)

GWTC4_RECORD = "16911563"  # zenodo.org/records/16911563
GWTC5_RECORD = "20292639"  # zenodo.org/records/20292639

GWTC4_AUX_URL = f"https://zenodo.org/api/records/{GWTC5_RECORD}/files/GWTC-4.0-aux.tar.gz/content"
GWTC4_BBH_TAR_URL = f"https://zenodo.org/api/records/{GWTC4_RECORD}/files/analyses_BBH.tar/content"
GWTC5_POPSUMMARY_TARGZ_URL = f"https://zenodo.org/api/records/{GWTC5_RECORD}/files/popsummary_files.tar.gz/content"

# GWTC-3.0/4.0/5.0 are an ordered progression (each supersedes the last),
# not three unrelated categories, so they're coloured as an ordinal ramp
# in one hue (light -> dark = earlier -> later) rather than three distinct
# hues -- steps 400/550/700 of the dataviz skill's blue sequential ramp.
# This deliberately stays out of the eight-hue observing-run palette in
# ./palette.py: a catalogue release spans many runs, so tying its colour to
# any single run's would misrepresent it.
#
# The skill's own "ordinal ramp" floor (light end >= 2:1 vs surface) is
# tuned for flat discrete marks, not a line sitting under two more
# translucent confidence bands stacked on top of it -- step 300 (2.44:1)
# read as almost illegible there in practice, so the light end is bumped
# to step 400 (3.54:1) for real headroom.
CATALOGUES = {
    "GWTC-3.0": {"colour": "#3987e5"},
    "GWTC-4.0": {"colour": "#1c5cab"},
    "GWTC-5.0": {"colour": "#0d366b"},
}

TAR_BLOCK = 512

BAND_ALPHA = 0.2  # shared between the plotted fill_between and its legend swatch
LINE_WIDTH = 2.0


# ---------------------------------------------------------------------------
# Remote-tar extraction helpers
# ---------------------------------------------------------------------------


def _range_get(url: str, start: int, end: int) -> bytes:
    req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read()


def _parse_pax_records(data: bytes) -> dict[str, str]:
    records = {}
    i = 0
    while i < len(data):
        j = data.index(b" ", i)
        length = int(data[i:j])
        record = data[i : i + length]
        eq = record.index(b"=")
        key = record[j - i + 1 : eq].decode("utf-8", "replace")
        value = record[eq + 1 : -1].decode("utf-8", "replace")
        records[key] = value
        i += length
    return records


def _parse_tar_header(block: bytes) -> tuple[str, int, str]:
    name = block[0:100].rstrip(b"\x00").decode("utf-8", "replace")
    size_field = block[124:136].rstrip(b"\x00 ").decode("ascii", "replace")
    size = int(size_field, 8) if size_field else 0
    typeflag = chr(block[156])
    prefix = block[345:500].rstrip(b"\x00").decode("utf-8", "replace")
    full_name = f"{prefix}/{name}" if prefix else name
    return full_name, size, typeflag


def fetch_tar_member_by_range(url: str, member_suffix: str, out_path: Path) -> None:
    """Locate and download one member of an *uncompressed* remote tar.

    Walks the tar one header at a time via small range requests, skipping
    straight to the next header (using the current entry's size) until a
    name ending in ``member_suffix`` is found, then downloads just that
    entry's bytes with a single range request.
    """
    offset = 0
    while True:
        header = _range_get(url, offset, offset + TAR_BLOCK - 1)
        if len(header) < TAR_BLOCK or header == b"\x00" * TAR_BLOCK:
            raise RuntimeError(f"Reached end of {url} without finding a member ending in {member_suffix!r}")
        name, size, typeflag = _parse_tar_header(header)
        data_offset = offset + TAR_BLOCK
        padded = ((size + TAR_BLOCK - 1) // TAR_BLOCK) * TAR_BLOCK

        if typeflag not in ("L", "K", "x") and name.endswith(member_suffix):
            print(f"Found {name} ({size} bytes); downloading...")
            content = _range_get(url, data_offset, data_offset + size - 1)
            out_path.write_bytes(content)
            return

        offset = data_offset + padded


def fetch_tar_member_by_streaming(url: str, member_suffix: str, out_path: Path) -> None:
    """Locate and download one member of a *gzip-compressed* remote tar.

    Gzip can't be byte-range-seeked, so this decompresses the stream from
    the start and discards each non-matching entry as it goes -- but never
    writes anything to disk except the target member, and stops reading
    (and downloading) the moment that member is fully captured. Long
    member names (PAX extended headers, typeflag 'x') are decoded so
    matching works against the true name, not the truncated 100-byte
    ustar placeholder.
    """
    decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
    buf = bytearray()
    state = "header"  # header | skip | capture | pax_capture
    skip_remaining = 0
    capture_remaining = 0
    out_fh = None
    total_in = 0
    last_reported = 0
    pending_name: str | None = None
    pax_buf: bytearray | None = None
    pax_real_size = 0

    req = urllib.request.Request(url)
    with urllib.request.urlopen(req, timeout=120) as resp:
        while True:
            raw = resp.read(1 << 20)
            if not raw:
                break
            total_in += len(raw)
            if total_in - last_reported > 500_000_000:
                print(f"...{total_in / 1e6:.0f} MB compressed read so far")
                last_reported = total_in
            buf.extend(decomp.decompress(raw))

            while True:
                if state == "capture":
                    take = min(len(buf), capture_remaining)
                    if take:
                        out_fh.write(buf[:take])
                        capture_remaining -= take
                        del buf[:take]
                    if capture_remaining == 0:
                        out_fh.close()
                        print(f"Done ({total_in / 1e6:.0f} MB compressed read).")
                        return
                    break

                if state == "pax_capture":
                    take = min(len(buf), capture_remaining)
                    if take:
                        pax_buf.extend(buf[:take])
                        capture_remaining -= take
                        del buf[:take]
                    if capture_remaining == 0:
                        pending_name = _parse_pax_records(bytes(pax_buf[:pax_real_size])).get("path")
                        state = "header"
                        continue
                    break

                if state == "skip":
                    take = min(len(buf), skip_remaining)
                    del buf[:take]
                    skip_remaining -= take
                    if skip_remaining == 0:
                        state = "header"
                        continue
                    break

                if len(buf) < TAR_BLOCK:
                    break
                header = bytes(buf[:TAR_BLOCK])
                del buf[:TAR_BLOCK]
                if header == b"\x00" * TAR_BLOCK:
                    continue
                name, size, typeflag = _parse_tar_header(header)
                padded = ((size + TAR_BLOCK - 1) // TAR_BLOCK) * TAR_BLOCK

                if typeflag == "x":
                    pax_buf = bytearray()
                    capture_remaining = padded
                    pax_real_size = size
                    state = "pax_capture"
                    continue

                effective_name = pending_name if pending_name is not None else name
                pending_name = None

                if typeflag not in ("L", "K") and effective_name.endswith(member_suffix):
                    out_fh = open(out_path, "wb")
                    state = "capture"
                    capture_remaining = size
                    continue

                state = "skip"
                skip_remaining = padded

    raise RuntimeError(f"Reached end of {url} without finding a member ending in {member_suffix!r}")


def fetch_small_tar_member(url: str, member_suffix: str, out_path: Path) -> None:
    """Download a whole (small) remote .tar.gz and extract one member."""
    tmp_tar = out_path.with_suffix(".download.tar.gz")
    urllib.request.urlretrieve(url, tmp_tar)
    with tarfile.open(tmp_tar) as tar:
        (member,) = [m for m in tar.getmembers() if m.name.endswith(member_suffix)]
        with tar.extractfile(member) as fh:
            out_path.write_bytes(fh.read())
    tmp_tar.unlink()


# ---------------------------------------------------------------------------
# Data loading / plotting
# ---------------------------------------------------------------------------


def fetch_catalogue_file(name: str) -> Path:
    cache_file = CACHE_DIR / f"{name}_BBH_mass_spectrum.h5"
    if cache_file.exists():
        return cache_file

    print(f"Fetching {name} mass-spectrum popsummary file...")
    if name == "GWTC-3.0":
        fetch_tar_member_by_range(GWTC4_BBH_TAR_URL, MODEL_MEMBER_GWTC3, cache_file)
    elif name == "GWTC-4.0":
        fetch_small_tar_member(GWTC4_AUX_URL, MODEL_MEMBER_GWTC4, cache_file)
    elif name == "GWTC-5.0":
        fetch_tar_member_by_streaming(GWTC5_POPSUMMARY_TARGZ_URL, MODEL_MEMBER_GWTC5, cache_file)
    else:
        raise ValueError(name)
    return cache_file


def load_mass_spectrum(path: Path) -> dict:
    with h5py.File(path, "r") as data:
        grid = data["posterior/rates_on_grids/mass_1/positions"][0]
        rates = data["posterior/rates_on_grids/mass_1/rates"][()]
        n_events = len(data.attrs["events"])
    median = np.median(rates, axis=0)
    lower = np.percentile(rates, 5, axis=0)
    upper = np.percentile(rates, 95, axis=0)
    return {"grid": grid, "median": median, "lower": lower, "upper": upper, "n_events": n_events}


class _BandSwatch:
    """Legend proxy for one catalogue's colour -- see _BandSwatchHandler."""

    def __init__(self, colour: str) -> None:
        self.colour = colour


class _BandSwatchHandler(HandlerBase):
    """Draws a _BandSwatch as a translucent rectangle (matching the plotted
    band's BAND_ALPHA) with the median line's colour and width drawn across
    its middle -- a single glyph rather than a Patch and a Line2D placed
    side by side, which is what HandlerTuple gives you."""

    def create_artists(self, legend, orig_handle, xdescent, ydescent, width, height, fontsize, trans):
        band = Rectangle(
            (-xdescent, -ydescent),
            width,
            height,
            facecolor=to_rgba(orig_handle.colour, BAND_ALPHA),
            edgecolor="none",
            transform=trans,
        )
        mid_y = -ydescent + height / 2
        line = Line2D(
            [-xdescent, -xdescent + width],
            [mid_y, mid_y],
            color=orig_handle.colour,
            lw=LINE_WIDTH,
            transform=trans,
        )
        return [band, line]


def plot_evolution(spectra: dict[str, dict], output: Path) -> None:
    fig, ax = plt.subplots(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))

    # Fills first, then medians, in two separate passes -- otherwise each
    # later series's translucent band paints over the earlier series's
    # median line (GWTC-3.0's line was getting muddied under both the
    # GWTC-4.0 and GWTC-5.0 bands), which hurts the lightest line worst.
    for name, info in CATALOGUES.items():
        spectrum = spectra[name]
        ax.fill_between(spectrum["grid"], spectrum["lower"], spectrum["upper"], color=info["colour"], alpha=BAND_ALPHA, lw=0)
    for name, info in CATALOGUES.items():
        spectrum = spectra[name]
        ax.plot(spectrum["grid"], spectrum["median"], color=info["colour"], lw=LINE_WIDTH)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(3, 100)
    ax.set_ylim(1e-3, 5e1)
    ax.set_xlabel(r"Primary mass $m_1 / M_\odot$", fontsize=FONT_SIZE)
    ax.set_ylabel(r"$(\text{d}\mathcal{R}/\text{d}m_1) / \text{Gpc}^{-3}\,\text{yr}^{-1}\,M_\odot^{-1}$", fontsize=FONT_SIZE)
    ax.tick_params(axis="both", labelsize=FONT_SIZE)

    # Legend swatches echo the figure exactly: a translucent fill (same
    # BAND_ALPHA as the 5-95th percentile band) with the median line drawn
    # across its middle, rather than a legend that only shows the line and
    # leaves the shaded region unexplained.
    handles = [_BandSwatch(info["colour"]) for info in CATALOGUES.values()]
    labels = [f"{name} ({spectra[name]['n_events']} BBH candidates)" for name in CATALOGUES]
    ax.legend(
        handles=handles,
        labels=labels,
        handler_map={_BandSwatch: _BandSwatchHandler()},
        frameon=False,
        fontsize=FONT_SIZE,
    )
    fig.tight_layout()
    fig.savefig(output, dpi=300)
    fig.savefig(output.with_suffix(".pdf"))
    print(f"Wrote {output} and {output.with_suffix('.pdf')}")


def main() -> None:
    spectra = {name: load_mass_spectrum(fetch_catalogue_file(name)) for name in CATALOGUES}
    plot_evolution(spectra, SCRIPT_DIR / "bbh_mass_spectrum_evolution.png")


if __name__ == "__main__":
    main()
