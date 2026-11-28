# Beta Window Lean 4 partial audit

Source: Xiyu Chen, *Beta domination for coordinates of order polytopes*, dated 2026-11-28. https://github.com/Qalaisa/random-linear-extensions/blob/main/beta-window/beta-window.tex

## Status

- Lean source is a **candidate formalization**, not a verified build. The authoring environment lacked Lean/Lake and network access to install them. No claim of successful Lean compilation is made.
- `audit.py` was actually executed. `python_results.txt` records the successful exact-integer checks for all naturally labelled posets of orders 1–6 and every marked element (30,915 marked instances, counting labelled representations).
- The general theorem, FKG and conditional slice arguments, Stein-kernel identities, analytic maximum principle, equality characterization and beta moments are **not fully formalized**. The algebraic implications and finite instances are targeted here. The general computational claim is a definition, not a proved theorem; a proof of enumeration coverage would also be required to use it as a universal mathematical theorem.

## Run on a machine with internet and elan

In a terminal in this directory, run:

```
lake update
lake exe cache get
lake build
lake env lean BetaWindow.lean
```

The project pins Lean and Mathlib to v4.19.0. `#print axioms` reports the dependencies of each theorem. There are no `sorry`, `admit`, or custom axioms in the source. `native_decide` uses native evaluation and has an additional trust dependency (Lean compiler); the small finite audit uses `decide` instead. Review all compiler diagnostics and axiom reports before asserting any Lean verification.

Python cross-check: `python audit.py` (standard library only).

## Next formalization targets

1. Define finite posets, linear extensions, uniform rank and window distributions; establish that the enumerator is sound and complete up to relabeling.
2. Establish conditional uniformity and the FKG-based monotone density-ratio comparison in order-polytope slices.
3. Derive the Stein-kernel bound from the slice identities and apply the analytic maximum principle to get convex domination.
4. Establish the beta moments, equality criterion, and rank variance identity. Only after proving these with the original assumptions discharged can the general theorem be claimed as Lean-verified.
