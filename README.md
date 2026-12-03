# Random Linear Extensions of Finite Posets

**Xiyu Chen · 3 December 2026**

A finite partial order allows many ways to arrange its elements in a line. These preprints study the ranks of individual elements, the gaps between them, and the probability that one element precedes another in a uniformly chosen valid arrangement. Related papers study entropy in random permutations and algorithms for counting integer solutions.

## New and revised preprints of 3 December 2026

| Preprint | Main result | Files |
| --- | --- | --- |
| **A sharp entropy threshold for nearly uniform orders in random linear extensions** | If the relative order of a specified set $X$ has entropy with $\liminf H(\pi_X)/(\lvert X\rvert\log n)\ge 1/2$, then for each fixed $k$ some $k$ elements of $X$ have asymptotically uniform relative order. The threshold is sharp for every $k\ge3$, even on a maximum antichain. | [PDF](entropy-threshold/entropy-threshold.pdf) · [TeX](entropy-threshold/entropy-threshold.tex) |
| **Local order bias and entropy loss in random permutations** | If the relative order on every $k$-element set has total variation distance at least $\varepsilon$ from uniform, then the entropy deficit is at least $c_k\varepsilon^2\log(n!)$ for sufficiently large $n$. The direction of bias can vary with the set. | [PDF](local-order-entropy/local-order-entropy.pdf) · [TeX](local-order-entropy/local-order-entropy.tex) |
| **Deterministic relative approximation for integer fibers with bounded maximal minors** | For an integer system of rank *r* with maximal minors bounded in absolute value by Δ, a deterministic algorithm approximates the number of integer solutions in a box to relative error ε. It uses (2 + *r*Δ)<sup>O(<i>r</i>)</sup> · poly(*s*, 1/ε) bit operations, where *s* is the input length. | [PDF](bounded-minor-counting/bounded-minor-counting.pdf) · [TeX](bounded-minor-counting/bounded-minor-counting.tex) |
| **Rank ranges and balanced comparisons in random linear extensions** (revised) | For any fixed tolerance around probability $1/2$, some element has at least $c_\varepsilon D^{1/3}$ comparison partners in that interval, where $D$ is the maximum number of elements incomparable to one element. This holds at every width, and a width-two family attains the order of growth. | [PDF](cubic-range/cubic-range.pdf) · [TeX](cubic-range/cubic-range.tex) · [Construction checks](cubic-range/README.txt) |

## Preprints of 29 November 2026

| Preprint | Main result | Files |
| --- | --- | --- |
| **Boundary cross-product inequalities for linear extensions** | For three marked elements, let $F(k,\ell)$ count extensions with successive rank gaps $k,\ell$. For every finite poset and all positive $i,j$, we prove $F(1,1)F(i,j)\le F(1,j)F(i,1)$, answering the boundary question of Brightwell, Felsner and Trotter. | [PDF](boundary-cross-products/boundary-cross-products.pdf) · [TeX](boundary-cross-products/boundary-cross-products.tex) |
| **The simplex of rank distributions in random linear extensions** | Fix a mark's numbers of predecessors, successors and incomparable elements. The convex hull of its possible rank distributions has explicit vertices, each attained at width at most two. The paper characterizes all posets attaining each vertex. | [PDF](rank-simplex/rank-simplex.pdf) · [TeX](rank-simplex/rank-simplex.tex) |
| **Sharp product bounds for concave functions and deletion of two blocks in a poset** | We determine the sharp lower bound for the product moment of two nonnegative concave functions under a log-concave density. The same constant governs the deletion of two blocks without a cover relation between them and can be approached by width-three posets. | [PDF](concave-products/concave-products.pdf) · [TeX](concave-products/concave-products.tex) |

## Preprints of 28 November 2026

| Preprint | Main result | Files |
| --- | --- | --- |
| **Beta domination for coordinates of order polytopes** | An explicit beta distribution bounds each coordinate in convex order, with a characterization of equality. The variance bound proves the sharp window conjecture of Aires and Kahn. | [PDF](beta-window/beta-window.pdf) · [TeX](beta-window/beta-window.tex) |
| **The optimal balance constant for width-two posets outside the equality family** | After excluding Aigner's equality family, the infimum is a quadratic irrational approximately equal to 0.3488423726391748. A periodic family approaches it, and every finite example lies strictly above it. | [PDF](balance-gaps/balance-gaps.pdf) · [TeX](balance-gaps/balance-gaps.tex) · [Certificates and instructions](balance-gaps/README.txt) |
| **An interval of accumulation points for the balance constants of finite posets** | For each fixed width of at least two, the accumulation set contains a left neighborhood of one half. At widths two and three it contains the entire interval from 99/224 to 1/2, even with at most six incomparable partners per element. | [PDF](interval-spectrum/interval-spectrum.pdf) · [TeX](interval-spectrum/interval-spectrum.tex) · [Constructor](interval-spectrum/construct_balance.py) |

## Reproducing the computations

Run each command from the indicated paper directory with Python 3.10 or later. The Python checks use the standard library. To build a paper, run `tectonic` on its main TeX file from that directory.

| Directory | Command | What it checks |
| --- | --- | --- |
| [boundary-cross-products](boundary-cross-products/) | `python check_gap_fields.py` | Tests the boundary and separated-entry inequalities on exact gap tables for 9,792 six-element marked triples, then checks 32 larger examples by counting paths through order ideals. |
| [boundary-cross-products](boundary-cross-products/) | `python check_pinned_ranks.py --samples 35` | Tests the marked-rank coupling by exact integer transport on 225 pairs of posets, including 35 seeded examples with seven elements. |
| [rank-simplex](rank-simplex/) | `python check_rank_simplex.py` | Reconstructs 7,125 count profiles by exact arithmetic and checks rank distributions and vertex equality on 960 marked posets. |
| [concave-products](concave-products/) | `python verify_deletion_blocks.py --through 6` | Tests the equal-block lower bound on 89,105 deletion pairs and checks strictness when every cross-block pair is incomparable. |
| [beta-window](beta-window/) | `python verify_window_variance.py --through 6` | Enumerates naturally labeled posets through six elements and tests the discrete variance inequality and its equality condition for every marked element. |
| [balance-gaps](balance-gaps/) | `python sah_nine_frontier_sharp_verify.py --extremal` | Checks the three integer certificates for the width-two lower bound. The [verification instructions](balance-gaps/README.txt) also give the backward check, upper-bound construction and finite enumeration. |
| [interval-spectrum](interval-spectrum/) | `python check_interval_spectrum.py` | Reconstructs the certificate posets and checks their interval bounds by counting order ideals. To build an example close to 0.45 and verify all its comparison probabilities, run `python construct_balance.py 9/20 --width 3 --degree 6 --verify`. |
| [cubic-range](cubic-range/) | `python check_construction.py` | Counts every element's rank distribution in two ways for the width-two examples on 64, 128 and 256 elements. The paper proves the bounds for arbitrary size. |

Each manuscript closes with an authorship and AI disclosure describing the models' roles in developing the arguments, writing the paper and checking its results.

## Licenses for the 29 November preprints

In `boundary-cross-products/`, `rank-simplex/` and `concave-products/`, the PDFs and their LaTeX sources are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Please credit Xiyu Chen and cite the relevant paper by title. The Python verification scripts in these three directories are licensed under the [MIT License](LICENSES/MIT.txt).
