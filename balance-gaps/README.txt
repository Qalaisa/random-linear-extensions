The optimal balance constant for width-two posets outside the equality family
Xiyu Chen, 28 November 2026

Compile balance-gaps.tex with Tectonic or a standard LaTeX installation
with AMS, booktabs, geometry and hyperref. The research and computational
proofs were developed with GPT-6.2 Astra and GPT-6.2 Sol.

Independent checks for the exact width-two theorem (Python 3.10 or later)

  python sah_nine_frontier_sharp_verify.py --extremal
  python sah_extremal_backward_audit.py
  python sah_periodic_mirror_verify.py
  python sah_corridor_mirror_verify.py
  python verify-sah-counterexample.py
  python verify-finite-size.py

The three JSON files are the integer certificates for the positive branch,
the initial word and the repeated block. The first checker constructs the
trees and propagates certificate rows forward. The second reconstructs
the coverage and checks terminal columns backward using its companion
module sah_frontier_backward_audit.py. The periodic checker verifies the
transfer vectors and rational corner bounds for every length in the
infinite family. The corridor checker reconstructs the 41- and 81-element
examples. The 57-element check counts extensions separately for each
orientation of every pair. The finite-size check verifies the two dual period overlaps,
the rational cutoffs, the expression for the limit and both finite rows
of the table in the periodic-family section. All use standard-library
integer or rational arithmetic. The proof of the auxiliary bound 15/43
uses rank inequalities alone.

To replay the first edition's preliminary lower bound 139536949/400000000,
run sah_nine_frontier_sharp_verify.py --preliminary and
sah_frontier_backward_audit.py. These use the two sah_nine_w_*.json files.

Independent checks for the width-three theorem (Python standard library)

  python slot-bound.py
  python verify-enumeration.py --brute-order 7 exact-small.txt exact-high.txt
  python verify-enumeration.py --brute-order 0 --census-order 19 --census-endpoint-bound 3 --census-log threshold-19-20.txt
  python verify-enumeration.py --brute-order 0 --census-order 20 --census-endpoint-bound 3 --census-log threshold-19-20.txt
  python verify-enumeration.py --brute-order 0 --census-order 21 --census-max-antichain-ends 1 --census-log threshold-21.txt
  python verify-enumeration.py --brute-order 0 --census-order 22 --census-minimum-end-sum 5 --census-log threshold-22.txt

The first command checks all 45 end-shape and order combinations in the exchange
argument. The second reconstructs a minimizing poset at every order 3 through
18 and recomputes its probabilities by a subset-ideal recurrence. It also
exhausts the naturally labelled posets through order 7. The last four commands
independently count the boundary representations and admissible placements.

Complete enumeration (PowerShell 7, from this directory)

  ./run-enumeration.ps1 -FirstOrder 3 -LastOrder 18 -Exact
  ./run-enumeration.ps1 -FirstOrder 19 -LastOrder 20 -EndpointBound 3 -ThresholdNumerator 339 -ThresholdDenominator 1000
  ./run-enumeration.ps1 -FirstOrder 21 -LastOrder 21 -MinimumEndpoint 2 -EndpointBound 3 -StableEnds -MaximumAntichainEnds 1 -ThresholdNumerator 339 -ThresholdDenominator 1000
  ./run-enumeration.ps1 -FirstOrder 22 -LastOrder 22 -MinimumEndpointSum 5 -EndpointBound 3 -RigidEnds -ThresholdNumerator 339 -ThresholdDenominator 1000

Run each command in a new PowerShell process if altering the C# source in
between runs. The optional -Parallelism argument sets the worker count.
The optional -LogPath argument appends records to the chosen file.
Run times depend on the machine. Compare the numerical fields in the output
with the five supplied logs. Exact minimizers can depend on the ordering of
equally scoring jobs. Their values and the coverage counts are invariant.
