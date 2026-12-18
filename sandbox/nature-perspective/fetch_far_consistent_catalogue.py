"""
Build a FAR<1/yr-consistent event catalogue for gwtc4-overview.py.

The previous data source for that figure (gwtc3.json/gwtc4.json/gwtc5.json,
each built by running catplot's CatalogSummary over a local PE-file
catalogue) inherited each era's own "confident" disposition as published --
and that disposition isn't computed the same way across eras. O1-O3b
("GWTC-1/2.1/3-confident") and O4a/O4b ("GWTC-4.1"/"GWTC-5.0") both end up
with p_astro >= ~0.5 for everything included, but that's not the same
selection: FAR<1/yr is *more* constraining than p_astro>0.5, not less (a
p_astro-based cut can still admit some higher-FAR events; GWTC-2.1-confident
has 5 with FAR>1/yr, GWTC-3-confident has 11). Mixing selection criteria
across eras like that means the plot's event count isn't reading the same
thing over time. This script applies one FAR<1/yr cut uniformly across the
whole O1-O4b span instead, using GWOSC's event API (which reports `far` for
every event, confident or marginal, in every era) rather than the locally
cached PE files.

Two consequences of switching to a uniform FAR cut, both intentional:
  - It drops some events current "confident" catalogues include on
    p_astro grounds despite FAR>1/yr (up to 56 of them, in GWTC-5.0).
  - It picks up a handful of officially "marginal" O1-O3 candidates whose
    FAR happens to be <1/yr despite not clearing the p_astro bar -- most
    notably GW200105_162426 (far=0.2/yr), one of the two announced NSBH
    events, which GWTC-3's own confident list actually excludes
    (p_astro=0.362) even though the dedicated NSBH discovery paper
    reported it as a real detection under a different framing.

GWTC-4.1/GWTC-5.0 don't (yet) have separate GWOSC catalog names for their
confident/marginal split the way O1-O3 do -- each of those two catalog
names already covers everything down to low significance, and the FAR<1/yr
cut applied here is what actually recovers their "confident" subset (compare
GWTC-4.1's 140 total to the ~89 that pass FAR<1/yr, close to the 85-87
locally-held O4a PE files this repo already uses elsewhere).

This only needs each event's point-estimate properties (mass_1_source,
mass_2_source, chirp_mass_source, luminosity_distance, geocent_time), all
of which GWOSC's event API reports directly -- so this doesn't need to open
any PE sample files. Output matches the schema catplot's CatalogSummary
already produces (list of {"name", "properties": {key: {"median": ...}}}),
so gwtc4-overview.py's load_events()/extract() need no changes beyond
pointing at this file and using chirp_mass_source instead of the
essentially-never-populated detector-frame chirp_mass field.

Run with any environment that has network access, e.g.:
   /cvmfs/software.igwn.org/conda/envs/igwn-py311/bin/python3 fetch_far_consistent_catalogue.py
"""

from __future__ import annotations

import json
import urllib.request
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
OUTPUT_PATH = SCRIPT_DIR / "data" / "gwtc_far_consistent.json"

FAR_THRESHOLD = 1.0  # /yr -- the standard LVK "confident detection" cut

# Processed in chronological order: where GWTC-1 and GWTC-2.1 both list the
# same ten O1/O2 events, GWTC-2.1's (later, refined) values win because its
# entries are merged in second.
ERAS = [
    ("GWTC-1", ["GWTC-1-confident", "GWTC-1-marginal"]),
    ("GWTC-2.1", ["GWTC-2.1-confident", "GWTC-2.1-marginal"]),
    ("GWTC-3", ["GWTC-3-confident", "GWTC-3-marginal"]),
    # No separate confident/marginal split published (yet) for these two --
    # each name already covers the full candidate list down to low
    # significance, so the FAR cut below does the splitting itself.
    ("GWTC-4.1", ["GWTC-4.1"]),
    ("GWTC-5.0", ["GWTC-5.0"]),
]

PROPERTIES = (
    "mass_1_source",
    "mass_2_source",
    "chirp_mass_source",
    "luminosity_distance",
    "network_matched_filter_snr",
)

GWOSC_EVENT_API = "https://gwosc.org/eventapi/json/{catalog}/"


def fetch_catalog(catalog: str) -> dict:
    with urllib.request.urlopen(GWOSC_EVENT_API.format(catalog=catalog), timeout=30) as response:
        return json.load(response)["events"]


def build_catalogue(far_threshold: float = FAR_THRESHOLD) -> list[dict]:
    combined: dict[str, dict] = {}
    for era_name, catalogs in ERAS:
        kept_this_era = 0
        for catalog in catalogs:
            for entry in fetch_catalog(catalog).values():
                far = entry.get("far")
                if far is None or far >= far_threshold:
                    continue
                properties = {"geocent_time": {"median": entry["GPS"]}}
                for key in PROPERTIES:
                    value = entry.get(key)
                    if value is not None:
                        properties[key] = {"median": value}
                combined[entry["commonName"]] = {"name": entry["commonName"], "properties": properties}
                kept_this_era += 1
        print(f"{era_name}: {kept_this_era} events with FAR < {far_threshold}/yr")
    return list(combined.values())


def main() -> None:
    catalogue = build_catalogue()
    OUTPUT_PATH.parent.mkdir(exist_ok=True)
    with open(OUTPUT_PATH, "w") as output_file:
        json.dump(catalogue, output_file)
    print(f"Wrote {len(catalogue)} events to {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
