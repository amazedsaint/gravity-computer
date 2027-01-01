import Std

/- Integer distances and projections after clearing denominators. Lipschitz
   gain is n/s, with s positive. The geometry supplies the distance premises.
   The target amplitude is q, tolerated output error e, input radius r. -/
namespace Separation

def fits (q e y : Int) : Prop := q-e ≤ y ∧ y ≤ q+e

theorem oppositeGap (q e a b : Int) (ha : fits q e a) (hb : fits (-q) e b) :
    2*(q-e) ≤ a-b := by
  unfold fits at *
  omega

theorem noSharedValue (q e : Int) (small : e < q) :
    ¬ ∃ y : Int, fits q e y ∧ fits (-q) e y := by
  rintro ⟨y, hp, hm⟩
  have := oppositeGap q e y y hp hm
  omega

-- Twice the position along a segment connecting opposite centers is u.
-- The midpoint u=d works whenever the two closed balls touch or overlap.
theorem ballIntersection (d r : Int) (hd : 0 ≤ d) :
    (∃ u : Int, 0 ≤ u ∧ u ≤ 2*d ∧ u ≤ 2*r ∧ 2*d-u ≤ 2*r) ↔ d ≤ 2*r := by
  constructor
  · rintro ⟨u, hu⟩
    omega
  · intro h
    exact ⟨d, by omega⟩

theorem nearestEndpoints (d r x y : Int)
    (hx : x ≤ r) (hy : d-y ≤ r) : d-2*r ≤ y-x := by omega

theorem attainedGap (d r : Int) : (d-r)-r = d-2*r := by omega

theorem requiredGain (q e a b n s d r : Int) (hs : 0 < s)
    (ha : fits q e a) (hb : fits (-q) e b)
    (hL : s*(a-b) ≤ n*(d-2*r)) :
    s*(2*(q-e)) ≤ n*(d-2*r) :=
  Int.le_trans (Int.mul_le_mul_of_nonneg_left (oppositeGap _ _ _ _ ha hb)
    (Int.le_of_lt hs)) hL

-- Nearest-center ramp, multiplied by the positive width d-2r.
-- Its argument is the distance to the sole positive-target center.
def clip (w x : Int) := max 0 (min w x)
def ramp (d r m x : Int) := m*((d-2*r) - 2*clip (d-2*r) (x-r))

theorem clippedStep (w x y t : Int) (ht : 0 ≤ t) (h : y-x ≤ t) :
    clip w y - clip w x ≤ t := by
  unfold clip
  omega

theorem insidePositive (d r m x : Int) (hx : x ≤ r) :
    ramp d r m x = m*(d-2*r) := by
  have h : clip (d-2*r) (x-r) = 0 := by unfold clip; omega
  simp [ramp, h]

theorem insideNegative (d r m x : Int) (hd : 2*r < d) (hx : d-r ≤ x) :
    ramp d r m x = -m*(d-2*r) := by
  have h : clip (d-2*r) (x-r) = d-2*r := by unfold clip; omega
  unfold ramp
  rw [h]
  grind

theorem rampStep (d r m x y t : Int) (hm : 0 ≤ m) (ht : 0 ≤ t) (h : y-x ≤ t) :
    ramp d r m x - ramp d r m y ≤ 2*m*t := by
  have hc := clippedStep (d-2*r) (x-r) (y-r) t ht (by omega)
  have hh := Int.mul_le_mul_of_nonneg_left hc (show 0 ≤ 2*m by omega)
  unfold ramp
  grind

theorem rampAttains (d r m : Int) (hd : 2*r < d) :
    ramp d r m r - ramp d r m (d-r) = 2*m*(d-2*r) := by
  rw [insidePositive _ _ _ _ (Int.le_refl _), insideNegative _ _ _ _ hd (Int.le_refl _)]
  grind

-- Error at each of four signed targets allows four error terms in
-- the alternating difference, whose desired value is 2*q.
def contrast (a b c d : Int) := a-b-c+d

theorem contrastRange (q e a b c d : Int)
    (ha : fits (-q) e a) (hb : fits (-q) e b)
    (hc : fits (-q) e c) (hd : fits q e d) :
    2*q-4*e ≤ contrast a b c d ∧ contrast a b c d ≤ 2*q+4*e := by
  unfold fits at *
  unfold contrast
  omega

theorem commonOffset (a b c d u : Int) :
    contrast (a+u) (b+u) (c+u) (d+u) = contrast a b c d := by
  unfold contrast
  omega

-- v are evaluations on the additive rectangle. The four perturbations
-- each cost at most B and the additive rectangle costs at most 4*K,
-- both in scaled output units. Geometry and calculus supply B and K.
theorem contrastBudget (a b c d v w x y s B K : Int)
    (ha : s*(a-v) ≤ B) (hb : s*(w-b) ≤ B)
    (hc : s*(x-c) ≤ B) (hd : s*(d-y) ≤ B)
    (hrect : s*contrast v w x y ≤ 4*K) :
    s*contrast a b c d ≤ 4*(B+K) := by
  have h : s*contrast a b c d = s*contrast v w x y +
      s*(a-v)+s*(w-b)+s*(x-c)+s*(d-y) := by unfold contrast; grind
  omega

theorem smoothNecessary (q e s n m r H A B a b c d : Int)
    (hs : 0 < s) (good : 2*q-4*e ≤ contrast a b c d)
    (budget : s*contrast a b c d ≤ 4*(n*max 0 (m-r) + H*A*B)) :
    s*(q-2*e) ≤ 2*(n*max 0 (m-r) + H*A*B) := by
  have h := Int.mul_le_mul_of_nonneg_left good (Int.le_of_lt hs)
  have he : s*(2*q-4*e) = 2*(s*(q-2*e)) := by grind
  omega

-- For an affine map the variation across opposite perturbations of any
-- one input is twice the linear response to one perturbation.
theorem sameTarget (q e y u : Int) (hp : fits q e (y+u)) (hm : fits q e (y-u)) :
    -e ≤ u ∧ u ≤ e := by
  unfold fits at *
  omega

-- Combine the affine noise budget n*r ≤ s*e with each gain bound.
theorem affinePairRadius (q e n s d r : Int)
    (hs : 0 < s) (hr : 0 ≤ r) (hd : 2*r < d)
    (pair : s*(2*(q-e)) ≤ n*(d-2*r)) (noise : n*r ≤ s*e) :
    2*q*r ≤ e*d := by
  have h1 := Int.mul_le_mul_of_nonneg_right pair hr
  have h2 := Int.mul_le_mul_of_nonneg_right noise (show 0 ≤ d-2*r by omega)
  have h3 : s*(2*q*r) ≤ s*(e*d) := by grind
  exact Int.le_of_mul_le_mul_left h3 hs

theorem affineMixedRadius (q e n s m r : Int)
    (hs : 0 < s) (hr : 0 ≤ r) (hm : r < m)
    (mixed : s*(q-2*e) ≤ 2*(n*(m-r))) (noise : n*r ≤ s*e) :
    q*r ≤ 2*e*m := by
  have h1 := Int.mul_le_mul_of_nonneg_right mixed hr
  have h2 := Int.mul_le_mul_of_nonneg_right noise (show 0 ≤ m-r by omega)
  have h3 : s*(q*r) ≤ s*(2*e*m) := by grind
  exact Int.le_of_mul_le_mul_left h3 hs

#print axioms oppositeGap
#print axioms noSharedValue
#print axioms ballIntersection
#print axioms nearestEndpoints
#print axioms attainedGap
#print axioms requiredGain
#print axioms clippedStep
#print axioms insidePositive
#print axioms insideNegative
#print axioms rampStep
#print axioms rampAttains
#print axioms contrastRange
#print axioms commonOffset
#print axioms contrastBudget
#print axioms smoothNecessary
#print axioms sameTarget
#print axioms affinePairRadius
#print axioms affineMixedRadius
end Separation
