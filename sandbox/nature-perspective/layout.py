"""
Shared figure-sizing constants for the nature-perspective figures, so every
figure in this piece is the same physical size -- and renders its text at
the same true point size -- when dropped into the same LaTeX document at
full text width.

TEXTWIDTH_IN assumes a plain A4 `article`-style document with ~1in margins
(textwidth ~160mm); if the destination document's actual \\textwidth
differs, update this one constant -- every figure's size follows from it.
Figures are sized to TEXTWIDTH_IN exactly (rather than some smaller width)
so that including them with no further rescaling reproduces literal
matplotlib point sizes on the page: FONT_SIZE below prints as true 10pt.
"""

from __future__ import annotations

import matplotlib as mpl

TEXTWIDTH_IN = 6.30
GOLDEN_RATIO = (1 + 5**0.5) / 2
FIG_WIDTH_IN = TEXTWIDTH_IN
FIG_HEIGHT_IN = FIG_WIDTH_IN / GOLDEN_RATIO
FONT_SIZE = 10

# Computer Modern for both body text and math, matching the destination
# LaTeX document's default typeface. Uses the cmr10/cmmi10/... TTFs bundled
# with matplotlib itself (the same files backing the 'cm' mathtext fontset)
# rather than a real LaTeX subprocess (text.usetex), so this has no
# dependency on a working LaTeX install and stays fast.
mpl.rcParams["font.family"] = "serif"
mpl.rcParams["font.serif"] = ["cmr10"]
mpl.rcParams["mathtext.fontset"] = "cm"
mpl.rcParams["axes.formatter.use_mathtext"] = True
