import Mathlib

/-!
Partial formalization of Xiyu Chen, "Beta domination for coordinates of
order polytopes" (2026-11-28), beta-window/beta-window.tex.

The real-valued lemmas check algebra in the pointwise Stein-kernel estimate
and the conversion to the discrete rank-variance bound. The finite audit
checks the discrete inequality and equality criterion for naturally labelled
posets of sizes 1 through 6. It does NOT prove the general poset theorem.
-/

set_option autoImplicit false

namespace BetaWindow

/-- The final scalar inequality in the proof of Lemma `lem:stein`. -/
theorem ratio_coefficient_le_one (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a * b - max (a - 1) 0 * b - max (b - 1) 0 * a ≤ 1 := by
  by_cases ha1 : a ≤ 1
  · rw [max_eq_right (sub_nonpos.mpr ha1)]
    by_cases hb1 : b ≤ 1
    · rw [max_eq_right (sub_nonpos.mpr hb1)]
      nlinarith [mul_nonneg ha (sub_nonneg.mpr hb1)]
    · rw [max_eq_left (sub_nonneg.mpr (le_of_lt (lt_of_not_ge hb1)))]
      nlinarith
  · rw [max_eq_left (sub_nonneg.mpr (le_of_lt (lt_of_not_ge ha1)))]
    by_cases hb1 : b ≤ 1
    · rw [max_eq_right (sub_nonpos.mpr hb1)]
      nlinarith
    · rw [max_eq_left (sub_nonneg.mpr (le_of_lt (lt_of_not_ge hb1)))]
      nlinarith [mul_nonneg (sub_nonneg.mpr (le_of_lt (lt_of_not_ge ha1)))
        (sub_nonneg.mpr (le_of_lt (lt_of_not_ge hb1)))]

/-- Combine the three probabilistic estimates in Lemma `lem:stein`.
    Their derivation from the order-polytope law is NOT formalized here. -/
theorem stein_scalar_step (a b B S U V : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hB : 0 ≤ B)
    (hS : S ≤ B * a * b)
    (hU : max (a - 1) 0 * B * b ≤ U)
    (hV : max (b - 1) 0 * B * a ≤ V) : S - U - V ≤ B := by
  have hc := mul_le_mul_of_nonneg_left (ratio_coefficient_le_one a b ha hb) hB
  calc
    S - U - V ≤ B * a * b - max (a - 1) 0 * B * b - max (b - 1) 0 * B * a := by
      linarith
    _ = B * (a * b - max (a - 1) 0 * b - max (b - 1) 0 * a) := by ring
    _ ≤ B := by simpa only [mul_one] using hc

/-- Algebraic implication of the continuous window-variance inequality and
    the conditional-variance identity, in the paper's section on ranks.
    `N = n+1`, `h = E[K]/N`, `w = E[window]`, `vK = Var(K)`, `vX = Var(X)`.
    This is conditional: it does NOT establish either analytic hypothesis. -/
theorem rank_variance_from_continuous (N h w vK vX : ℝ)
    (hN : 0 < N) (hw : 0 ≤ w)
    (hvar : vX = vK / (N * (N + 1)) + h * (1 - h) / (N + 1))
    (hwindow : vX ≤ (w / N) * h * (1 - h) / (2 + w / N)) :
    vK ≤ (N * h) * (N - N * h) * (w - 2) / (2 * N + w) := by
  have hN1 : 0 < N + 1 := by linarith
  have hden : 0 < 2 * N + w := by linarith
  have heq : vK = N * (N + 1) * vX - N * h * (1 - h) := by
    rw [hvar]
    field_simp [ne_of_gt hN, ne_of_gt hN1] <;> ring
  calc
    vK = N * (N + 1) * vX - N * h * (1 - h) := heq
    _ ≤ N * (N + 1) * ((w / N) * h * (1 - h) / (2 + w / N)) -
        N * h * (1 - h) := by
      exact sub_le_sub_right (mul_le_mul_of_nonneg_left hwindow (by positivity)) _
    _ = (N * h) * (N - N * h) * (w - 2) / (2 * N + w) := by
      have hrewrite : 2 + w / N = (2 * N + w) / N := by
        field_simp [ne_of_gt hN] <;> ring
      rw [hrewrite]
      field_simp [ne_of_gt hN, ne_of_gt hden] <;> ring

/-- Algebra at a positive interior maximum in the convex comparison proof.
    The analytic existence of such a maximum and the differential identities
    remain to be established in the full formalization. -/
theorem maximum_principle_step (D z dz ddz : ℝ)
    (hD : 0 ≤ D) (hz : 0 < z) (hdz : dz = 0) (hddz : ddz ≤ 0)
    (k : ℝ) : D * ddz + k * dz - z < 0 := by
  rw [hdz, mul_zero, add_zero]
  have hprod : D * ddz ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hD hddz
  linarith

/-! Finite audit (exact integer arithmetic, no floating point). -/
namespace FiniteAudit

abbrev Preds := List (List Nat)

def subsets : List Nat → List (List Nat)
  | [] => [[]]
  | x :: xs => let s := subsets xs; s ++ s.map (fun t => x :: t)

def isIdeal (p : Preds) (s : List Nat) : Bool :=
  s.all (fun x => (p.getD x []).all (fun y => s.contains y))

/-- Enumerate naturally labelled posets by adjoining the next element
    above any order ideal of the previous poset. -/
def orders : Nat → List Preds
  | 0 => [[]]
  | n + 1 => (orders n).flatMap (fun p =>
      ((subsets (List.range n)).filter (isIdeal p)).map (fun s => p ++ [s]))

def extensionsAux (p : Preds) : Nat → List Nat → List (List Nat)
  | 0, prefix => [prefix]
  | k + 1, prefix => (List.range p.length).flatMap (fun x =>
      if !prefix.contains x && (p.getD x []).all (fun y => prefix.contains y) then
        extensionsAux p k (prefix ++ [x])
      else [])

def extensions (p : Preds) : List (List Nat) := extensionsAux p p.length []

/-- One-based rank; only evaluated on genuine extensions containing x. -/
def rankOf (x : Nat) : List Nat → Nat
  | [] => 0
  | y :: ys => if x == y then 1 else 1 + rankOf x ys

def successors (p : Preds) (x : Nat) : List Nat :=
  (List.range p.length).filter (fun y => (p.getD y []).contains x)

def window (p : Preds) (x : Nat) (ext : List Nat) : Nat :=
  let lo := (p.getD x []).foldl (fun a y => max a (rankOf y ext)) 0
  let hi := (successors p x).foldl (fun a y => min a (rankOf y ext)) (p.length + 1)
  hi - lo

def comparable (p : Preds) (x y : Nat) : Bool :=
  (x == y) || (p.getD x []).contains y || (p.getD y []).contains x

/-- No comparability between the comparable and incomparable groups. -/
def split (p : Preds) (x : Nat) : Bool :=
  (List.range p.length).all (fun y => (List.range p.length).all (fun z =>
    !(comparable p x y && !comparable p x z && comparable p y z)))

/-- The paper's rank bound, after clearing denominators, plus equality test.
    For e extensions: H = rankSum/e, w = windowSum/e,
    variance = (e*squareSum - rankSum^2)/e^2. -/
def checkMarked (p : Preds) (es : List (List Nat)) (x : Nat) : Bool :=
  let N : Int := Int.ofNat (p.length + 1)
  let e : Int := Int.ofNat es.length
  let H : Int := es.foldl (fun a ext => a + Int.ofNat (rankOf x ext)) 0
  let Q : Int := es.foldl (fun a ext => a + (Int.ofNat (rankOf x ext))^2) 0
  let W : Int := es.foldl (fun a ext => a + Int.ofNat (window p x ext)) 0
  let lhs := (2 * N * e + W) * (e * Q - H^2)
  let rhs := (W - 2 * e) * H * (N * e - H)
  decide (0 < e) && decide (lhs ≤ rhs) && ((lhs == rhs) == split p x)

def checkPoset (p : Preds) : Bool :=
  let es := extensions p
  (List.range p.length).all (checkMarked p es)

def checkOrder (n : Nat) : Bool := (orders n).all checkPoset

/-- Counts are checked separately to catch an accidentally empty enumeration. -/
theorem count_orders_1_to_6 :
    ((List.range 6).map (fun n => (orders (n + 1)).length)) =
      [1, 2, 7, 40, 357, 4824] := by native_decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem finite_audit_1_to_3 : ((List.range 3).all (fun n => checkOrder (n + 1))) = true := by
  decide

/-- Larger finite check uses Lean's native evaluator (not kernel reduction).
    It is still only a finite audit. -/
set_option maxHeartbeats 0 in
theorem finite_audit_4_to_6 : (([4, 5, 6] : List Nat).all checkOrder) = true := by
  native_decide

-- General computational formulation: deliberately not asserted as a theorem.
def GeneralRankClaim : Prop := ∀ n : Nat, checkOrder n = true

end FiniteAudit

#print axioms ratio_coefficient_le_one
#print axioms stein_scalar_step
#print axioms rank_variance_from_continuous
#print axioms maximum_principle_step
#print axioms FiniteAudit.finite_audit_1_to_3
#print axioms FiniteAudit.finite_audit_4_to_6

end BetaWindow
