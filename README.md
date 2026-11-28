# Random Linear Extensions of Finite Posets

**Xiyu Chen · 28 November 2026**

A finite partial order allows many ways to arrange its elements in a line. If each valid arrangement is equally likely, how far can an element move, and which pairs have nearly even odds of appearing in either order? The four preprints below study these questions through rank distributions and the geometry of order polytopes.

| Preprint | Main result | Files |
| --- | --- | --- |
| **Beta domination for coordinates of order polytopes** | An explicit beta distribution bounds each coordinate in convex order, with a characterization of equality. The variance bound proves the sharp window conjecture of Aires and Kahn. | [PDF](beta-window/beta-window.pdf) · [TeX](beta-window/beta-window.tex) |
| **The optimal balance constant for width-two posets outside the equality family** | After excluding Aigner's equality family, the infimum is a quadratic irrational approximately equal to 0.3488423726391748. A periodic family approaches it, and every finite example lies strictly above it. | [PDF](balance-gaps/balance-gaps.pdf) · [TeX](balance-gaps/balance-gaps.tex) · [Certificates and instructions](balance-gaps/README.txt) |
| **An interval of accumulation points for the balance constants of finite posets** | For each fixed width of at least two, the accumulation set contains a left neighborhood of one half. At widths two and three it contains the entire interval from 99/224 to 1/2, even with at most six incomparable partners per element. | [PDF](interval-spectrum/interval-spectrum.pdf) · [TeX](interval-spectrum/interval-spectrum.tex) · [Constructor](interval-spectrum/construct_balance.py) |
| **A sharp cubic bound for rank ranges in random linear extensions** | If the largest rank range is $D$ and the largest rank standard deviation is $\sigma$, then $D\le C(1+\sigma)^3$. A width-two family shows that the exponent is optimal. | [PDF](cubic-range/cubic-range.pdf) · [TeX](cubic-range/cubic-range.tex) · [Construction checks](cubic-range/README.txt) |

## Reproducing the computations

Run each command from the indicated paper directory with Python 3.10 or later. The Python checks use the standard library. To build a paper, run `tectonic` on its main TeX file from that directory.

| Directory | Command | What it checks |
| --- | --- | --- |
| [beta-window](beta-window/) | `python verify_window_variance.py --through 6` | Enumerates naturally labeled posets through six elements and tests the discrete variance inequality and its equality condition for every marked element. |
| [balance-gaps](balance-gaps/) | `python sah_nine_frontier_sharp_verify.py --extremal` | Checks the three integer certificates for the width-two lower bound. The [verification instructions](balance-gaps/README.txt) also give the backward check, upper-bound construction and finite enumeration. |
| [interval-spectrum](interval-spectrum/) | `python check_interval_spectrum.py` | Reconstructs the certificate posets and checks their interval bounds by counting order ideals. To build an example close to 0.45 and verify all its comparison probabilities, run `python construct_balance.py 9/20 --width 3 --degree 6 --verify`. |
| [cubic-range](cubic-range/) | `python check_construction.py` | Counts every element's rank distribution in two ways for the width-two examples on 64, 128 and 256 elements. The paper proves the bounds for arbitrary size. |

Each manuscript closes with an authorship and AI disclosure describing the models' roles in developing the arguments, writing the paper and checking its results.
