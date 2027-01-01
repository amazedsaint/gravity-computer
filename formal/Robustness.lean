import Std

/- Integer certificates after clearing denominators. The supplied bounds
   on the odd fraction, the shape change, distances, and pump response are
   hypotheses. These finite statements do not assert regularity in vacuum. -/
namespace Robustness

-- Project the reflection comparison chain onto the oriented unit odd
-- direction. a is the target odd fraction, G = n/d is a gain bound, and
-- h is the relative change in one launch. x,y,z are intermediate readings.
theorem signPair (a e σ n d h x y z : Int) (hd : 0 < d)
    (first : a-x ≤ e) (symmetry : x-y ≤ σ)
    (gain : d*(y-z) ≤ n*(2*h)) (last : z+a ≤ e) :
    d*(2*a) ≤ d*(2*e+σ) + 2*n*h := by
  have combined : 2*a ≤ 2*e + σ + (y-z) := by omega
  have hm := Int.mul_le_mul_of_nonneg_left combined (Int.le_of_lt hd)
  grind

-- At exactly symmetric launches the errors in the two reflected words
-- must cover the odd part of the target.
theorem symmetricPair (a e x : Int) (one : a-x ≤ e) (two : a+x ≤ e) :
    a ≤ e := by omega

-- a/m ≥ .99999593, e/m ≤ .064, h/m ≤ .00285 and zero symmetry defect.
theorem nominalGain (a e n d h m : Int) (hd : 0 < d) (hn : 0 ≤ n) (hm : 0 < m)
    (odd : 99999593*m ≤ 100000000*a)
    (err : 1000*e ≤ 64*m) (shape : 100000*h ≤ 285*m)
    (pair : d*(2*a) ≤ d*(2*e+0) + 2*n*h) :
    32841*d < 100*n := by
  have lo := Int.mul_le_mul_of_nonneg_left
    (show 93599593*m ≤ 100000000*(a-e) by omega) (Int.le_of_lt hd)
  have hi := Int.mul_le_mul_of_nonneg_left shape hn
  have pos := Int.mul_pos hd hm
  have bound : 32841*d*m < 100*n*m := by grind
  exact Int.lt_of_mul_lt_mul_right bound (Int.le_of_lt hm)

-- Let the fractional uncertainty be r/m. A fixed excluded actual
-- strength q rules out any nominal m*n/d whose open band contains q.
def interior (q n d m r : Int) : Prop :=
  (m-r)*n < q*d ∧ q*d < (m+r)*n

-- Two actual strengths x ≤ y exclude overlapping open nominal intervals
-- exactly when (m-r)y < (m+r)x. A rational midpoint supplies the witness.
theorem overlap (x y m r : Int) (hx : 0 < x) (hxy : x ≤ y)
    (hr : 0 < r) (hm : r < m) :
    (∃ n d : Int, 0 < n ∧ 0 < d ∧ interior x n d m r ∧ interior y n d m r) ↔
      (m-r)*y < (m+r)*x := by
  constructor
  · rintro ⟨n,d,_,hd,⟨hlo,_⟩,⟨_,hhi⟩⟩
    have lo := Int.mul_lt_mul_of_pos_left hlo (show 0 < m+r by omega)
    have hi := Int.mul_lt_mul_of_pos_left hhi (show 0 < m-r by omega)
    have pair : (m-r)*y*d < (m+r)*x*d := by grind
    exact Int.lt_of_mul_lt_mul_right pair (Int.le_of_lt hd)
  · intro h
    have scaled := Int.mul_le_mul_of_nonneg_right hxy (show 0 ≤ 2*m by omega)
    refine ⟨x+y,2*m,by omega,by omega,?_⟩
    unfold interior
    grind

-- If I(p) lies in [Q-w,Q), then (r/m)(2Q-w) < w.
theorem necessaryWidth (n d m r Q w : Int)
    (hd : 0 < d) (hr : 0 < r) (hm : r < m)
    (lo : (Q-w)*d ≤ (m-r)*n) (hi : (m+r)*n < Q*d) :
    r*(2*Q-w) < m*w := by
  have a := Int.mul_le_mul_of_nonneg_left lo (show 0 ≤ m+r by omega)
  have b := Int.mul_lt_mul_of_pos_left hi (show 0 < m-r by omega)
  have bound : r*(2*Q-w)*d < m*w*d := by grind
  exact Int.lt_of_mul_lt_mul_right bound (Int.le_of_lt hd)

theorem onePercentOverlap (x y : Int) (hx : 0 < x) (hxy : x ≤ y) :
    (∃ n d : Int, 0 < n ∧ 0 < d ∧ interior x n d 100 1 ∧ interior y n d 100 1) ↔
      99*y < 101*x := by
  rw [overlap x y 100 1 hx hxy (by decide) (by decide)]
  omega

-- For the illustrative model w^2 = 1/4360, Q=1. Round w upward
-- to 15145/1000000 and rule out even this enlarged band at 1%.
theorem exampleWidth : (1000000 : Int)^2 < 4360*15145^2 ∧
    100*15145 ≤ 2*1000000-15145 := by decide

theorem exampleExcluded (n d : Int) (hd : 0 < d) :
    ¬ ((1000000-15145)*d ≤ 99*n ∧ 101*n < 1000000*d) := by
  intro h
  have need := necessaryWidth n d 100 1 1000000 15145 hd (by decide) (by decide)
    (by omega) (by omega)
  omega

#print axioms signPair
#print axioms symmetricPair
#print axioms nominalGain
#print axioms overlap
#print axioms necessaryWidth
#print axioms onePercentOverlap
#print axioms exampleWidth
#print axioms exampleExcluded

end Robustness
