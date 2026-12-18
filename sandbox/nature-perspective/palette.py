"""
Shared colour constants for the nature-perspective figures, so a given
observing run (or the "not confirmed yet" category) reads as the same
colour in every figure that shows it: epoch-timeline.py,
gwtc4-overview.py and gw-comparison.py (mass-spectrum-evolution.py is
coloured by catalogue release rather than observing run, so it doesn't
draw from here).

OBSERVING_RUN_COLOURS assigns the dataviz-skill's validated eight-slot
categorical order (`node dataviz/scripts/validate_palette.js
"#2a78d6,#eb6834,#1baf7a,#eda100,#e87ba4,#008300,#4a3aa7,#e34948" --mode
light` -- every adjacent pair clears the CVD/contrast gates) one slot per
run in run order, with the eighth (red) slot standing for "not confirmed
yet" -- IR1 here, and reused by epoch-timeline.py for any catalogue
release still in the future -- rather than for a hypothetical run after
O4c.
"""

from __future__ import annotations

OBSERVING_RUN_COLOURS = {
    "O1": "#2a78d6",
    "O2": "#eb6834",
    "O3a": "#1baf7a",
    "O3b": "#eda100",
    "O4a": "#e87ba4",
    "O4b": "#008300",
    "O4c": "#4a3aa7",
    "IR1": "#e34948",
}

PLANNED = OBSERVING_RUN_COLOURS["IR1"]

INK = "#0b0b0b"
MUTED = "#898781"
