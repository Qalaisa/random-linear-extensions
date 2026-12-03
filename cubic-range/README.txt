Rank ranges and balanced comparisons in random linear extensions

The 3 December 2026 revision proves the sharp cube-root bound for the
number of near-balanced comparisons at one element, at arbitrary width.
It includes the cubic range theorem and the width-two construction from
the 28 November 2026 version.

The complete English manuscript is cubic-range.tex. Build it with Tectonic
or run pdflatex twice from this directory. The references are in the source.

  tectonic cubic-range.tex

The following command uses the Python 3 standard library to check the
width-two examples on 64, 128 and 256 elements. Additional sizes can be
passed as arguments. Each must be a positive multiple of 64.

  python check_construction.py

The checker counts the full rank distribution of every label in two ways.
One grid encodes the defining order relations. The other imposes the
barrier on the even-length prefixes of a word. Forward and backward path
counts on the two grids must give the same distributions. All counts and
variances are exact. Only the displayed standard deviation is rounded.
The bounds for arbitrary size are proved in the manuscript.
