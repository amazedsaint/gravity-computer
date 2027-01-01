import Std

/- Coordinates and distances are integers after clearing denominators.
   Kinematics of the underlying vacuum solution remain hypotheses. -/
namespace Timing

theorem squareOrder (a b : Int) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a^2 ≤ b^2 ↔ a ≤ b := by
  have hdiff : (b-a)*(b+a) = b^2 - a^2 := by grind
  constructor
  · intro h
    by_cases h' : a ≤ b
    · exact h'
    have hpos := Int.mul_pos (show 0 < a-b by omega) (show 0 < b+a by omega)
    have hneg : (a-b)*(b+a) = -((b-a)*(b+a)) := by grind
    omega
  · intro h
    have := Int.mul_nonneg (show 0 ≤ b-a by omega) (show 0 ≤ b+a by omega)
    omega

-- Projection onto a closed interval and its unsigned distance from zero.
def nearest (lo hi : Int) : Int := max lo (min 0 hi)
def dist (lo hi : Int) : Int := max 0 (max lo (-hi))

theorem nearestInside (lo hi : Int) (h : lo ≤ hi) :
    lo ≤ nearest lo hi ∧ nearest lo hi ≤ hi := by
  unfold nearest
  omega

theorem nearestSquare (lo hi : Int) (h : lo ≤ hi) :
    (nearest lo hi)^2 = (dist lo hi)^2 := by
  have eq : nearest lo hi = dist lo hi ∨ nearest lo hi = -(dist lo hi) := by
    unfold nearest dist
    omega
  rcases eq with h1|h1 <;> rw [h1] <;> grind

theorem distanceBound (lo hi x : Int) (hx : lo ≤ x ∧ x ≤ hi) :
    (dist lo hi)^2 ≤ x^2 := by
  have hd : 0 ≤ dist lo hi := by unfold dist; omega
  by_cases h : 0 ≤ x
  · exact (squareOrder _ _ hd h).mpr (by unfold dist; omega)
  · rw [show x^2 = (-x)^2 by grind]
    exact (squareOrder _ _ hd (show 0 ≤ -x by omega)).mpr (by unfold dist; omega)

-- The projection test is exact for a rectangle and a round target,
-- without asserting an actual causal path to any point of that rectangle.
theorem rectangleBall (a b c d r : Int) :
    (∃ x z : Int, (a ≤ x ∧ x ≤ b) ∧ (c ≤ z ∧ z ≤ d) ∧ x^2+z^2 ≤ r^2) ↔
      a ≤ b ∧ c ≤ d ∧ (dist a b)^2+(dist c d)^2 ≤ r^2 := by
  constructor
  · rintro ⟨x, z, hx, hz, h⟩
    have := distanceBound _ _ _ hx
    have := distanceBound _ _ _ hz
    omega
  · rintro ⟨hab, hcd, h⟩
    refine ⟨nearest a b, nearest c d, nearestInside _ _ hab, nearestInside _ _ hcd, ?_⟩
    rw [nearestSquare _ _ hab, nearestSquare _ _ hcd]
    exact h

-- h is a half-gap, p and m are integrated directional budgets.
-- The speed allowance contributes an extra length e to every direction.
theorem pairGap (h p m e : Int) :
    h-(m+e) ≤ (p+e)-h ↔ 2*h-p-m ≤ 2*e := by omega

theorem earlyExclusion (h k p m u v e r dr x z : Int)
    (outside : (dist (h-m-e) (p+e-h))^2+(dist (k-v-e) (u+e-k))^2 > (r+dr)^2)
    (hx : h-m-e ≤ x ∧ x ≤ p+e-h)
    (hz : k-v-e ≤ z ∧ z ≤ u+e-k) :
    (r+dr)^2 < x^2+z^2 := by
  have := distanceBound _ _ _ hx
  have := distanceBound _ _ _ hz
  omega

-- The offset example has x=3, z=-4 in tenths of a unit.
theorem cornerExample :
    (dist 3 3)^2+(dist (-4) (-4))^2 = 25 ∧ (4 : Int)^2 < 25 := by decide

-- In flat space, reach from a closed ball of radius s by time t
-- means distance to its center at most s+t. For a pair of centers
-- displaced by ±a, use u along their axis and w transverse squared distance.
def both (a s t u w : Int) : Prop :=
  (u-a)^2+w ≤ (s+t)^2 ∧ (u+a)^2+w ≤ (s+t)^2

theorem pairSquares (a u w : Int) :
    ((u-a)^2+w)+((u+a)^2+w) = 2*(a^2+u^2+w) := by grind

theorem pairNecessity (a s t u w : Int) (h : both a s t u w) :
    a^2+(u^2+w) ≤ (s+t)^2 := by
  have := pairSquares a u w
  unfold both at h
  omega

theorem perpendicular (a s t w : Int) :
    both a s t 0 w ↔ a^2+w ≤ (s+t)^2 := by
  unfold both
  rw [show ((0 : Int)-a)^2 = a^2 by grind, Int.zero_add]
  simp

-- q is half a launch unit. The data centers are ±3q on x and the
-- pump centers are ±d on z. Both pairs reach the perpendicular y axis.
def common (q d t x y z : Int) : Prop :=
  both (3*q) (2*q) t x (y^2+z^2) ∧ both d q t z (x^2+y^2)

theorem radialBound (q d t x y z : Int) (h : common q d t x y z) :
    (3*q)^2+(x^2+y^2+z^2) ≤ (2*q+t)^2 ∧ d^2+(x^2+y^2+z^2) ≤ (q+t)^2 := by
  have := pairNecessity _ _ _ _ _ h.1
  have := pairNecessity _ _ _ _ _ h.2
  omega

theorem axisWitness (q d t r : Int) :
    common q d t 0 r 0 ↔
      (3*q)^2+r^2 ≤ (2*q+t)^2 ∧ d^2+r^2 ≤ (q+t)^2 := by
  unfold common
  rw [perpendicular, perpendicular]
  simp

theorem flatSphere (q d t r : Int) :
    (∃ x y z : Int, x^2+y^2+z^2 = r^2 ∧ common q d t x y z) ↔
      (3*q)^2+r^2 ≤ (2*q+t)^2 ∧ d^2+r^2 ≤ (q+t)^2 := by
  constructor
  · rintro ⟨x,y,z,hr,h⟩
    rw [←hr]
    exact radialBound _ _ _ _ _ _ h
  · intro h
    exact ⟨0,r,0,by simp,(axisWitness _ _ _ _).mpr h⟩

theorem flatBall (q d t r : Int) (hq : 0 < q) (hd : q < d) (ht : 0 ≤ t) :
    (∃ x y z : Int, x^2+y^2+z^2 ≤ r^2 ∧ common q d t x y z) ↔
      max q (d-q) ≤ t := by
  have sx := squareOrder (3*q) (2*q+t) (by omega) (by omega)
  have sz := squareOrder d (q+t) (by omega) (by omega)
  constructor
  · rintro ⟨x,y,z,_,h⟩
    have := radialBound _ _ _ _ _ _ h
    have := Int.sq_nonneg x
    have := Int.sq_nonneg y
    have := Int.sq_nonneg z
    omega
  · intro h
    refine ⟨0,0,0,?_,(axisWitness _ _ _ _).mpr ?_⟩
    · simpa using Int.sq_nonneg r
    · simp only [Int.zero_pow (by decide : 2 ≠ 0), Int.add_zero]
      omega


-- A coordinate is true for the negative sign. A mask bit is true if the
-- corresponding sign belongs to the product. W is 16 times the coefficient.
abbrev Rows := Bool → Bool → Bool → Bool → Int
abbrev Slice := Bool → Bool → Bool → Int

def pair (b : Bool) (u v : Int) := if b then u-v else u+v

def three (a b c : Bool) (f : Slice) :=
  pair a (pair b (pair c (f false false false) (f false false true))
                 (pair c (f false true false) (f false true true)))
         (pair b (pair c (f true false false) (f true false true))
                 (pair c (f true true false) (f true true true)))

def W (a b c d : Bool) (f : Rows) :=
  pair a (three b c d (f false)) (three b c d (f true))

def within (e u : Int) : Prop := -e ≤ u ∧ u ≤ e

theorem pairBound (a : Bool) (e u v : Int) (hu : within e u) (hv : within e v) :
    within (2*e) (pair a u v) := by
  unfold within at *
  cases a <;> simp only [pair, Bool.false_eq_true, ↓reduceIte] <;> omega

theorem threeBound (a b c : Bool) (e : Int) (f : Slice)
    (h : ∀ x y z, within e (f x y z)) : within (8*e) (three a b c f) := by
  rw [show 8*e = 2*(2*(2*e)) by omega]
  exact pairBound _ _ _ _
    (pairBound _ _ _ _ (pairBound _ _ _ _ (h _ _ _) (h _ _ _))
                        (pairBound _ _ _ _ (h _ _ _) (h _ _ _)))
    (pairBound _ _ _ _ (pairBound _ _ _ _ (h _ _ _) (h _ _ _))
                        (pairBound _ _ _ _ (h _ _ _) (h _ _ _)))

-- Move a selected bit to the first slot, then pair its two rows.
theorem firstFlip (b c d : Bool) (f : Rows) :
    W true b c d f = three b c d (fun x y z => f false x y z - f true x y z) := by
  cases b <;> cases c <;> cases d <;> simp [W,three,pair] <;> omega

theorem secondFlip (a c d : Bool) (f : Rows) :
    W a true c d f = three a c d (fun x y z => f x false y z - f x true y z) := by
  cases a <;> cases c <;> cases d <;> simp [W,three,pair] <;> omega

theorem thirdFlip (a b d : Bool) (f : Rows) :
    W a b true d f = three a b d (fun x y z => f x y false z - f x y true z) := by
  cases a <;> cases b <;> cases d <;> simp [W,three,pair] <;> omega

theorem fourthFlip (a b c : Bool) (f : Rows) :
    W a b c true f = three a b c (fun x y z => f x y z false - f x y z true) := by
  rfl

def flipSmall (a b c d : Bool) (e : Int) (f : Rows) : Prop :=
  (a = true ∧ ∀ x y z, within e (f false x y z - f true x y z)) ∨
  (b = true ∧ ∀ x y z, within e (f x false y z - f x true y z)) ∨
  (c = true ∧ ∀ x y z, within e (f x y false z - f x y true z)) ∨
  (d = true ∧ ∀ x y z, within e (f x y z false - f x y z true))

-- If all eight differences for even one selected bit have magnitude ≤ e,
-- then |W| ≤ 8e, or equivalently the normalized magnitude is at most e/2.
theorem walshError (a b c d : Bool) (e : Int) (f : Rows)
    (h : flipSmall a b c d e f) : within (8*e) (W a b c d f) := by
  rcases h with ⟨rfl,h⟩|⟨rfl,h⟩|⟨rfl,h⟩|⟨rfl,h⟩
  · rw [firstFlip]
    exact threeBound _ _ _ _ _ h
  · rw [secondFlip]
    exact threeBound _ _ _ _ _ h
  · rw [thirdFlip]
    exact threeBound _ _ _ _ _ h
  · rw [fourthFlip]
    exact threeBound _ _ _ _ _ h

theorem walshCancellation (a b c d : Bool) (f : Rows)
    (h : flipSmall a b c d 0 f) : W a b c d f = 0 := by
  have hzero := walshError _ _ _ _ _ _ h
  unfold within at hzero
  omega

-- Scalar projections onto a fixed unit child direction after an affine map.
-- x,y,z,w have targets -s,-s,-s,+s, with per-row error at most e.
theorem requiredContrast (x y z w s e : Int)
    (h0 : within e (x+s)) (h1 : within e (y+s))
    (h2 : within e (z+s)) (h3 : within e (w-s)) :
    2*s-4*e ≤ x-y-z+w := by
  unfold within at *
  omega

-- Units of 1/10^9 child amplitudes. Assume the norm inequality has
-- supplied |mixed output| ≤ 300000 * 1450 in these units.
theorem gainTest (x y z w : Int)
    (h0 : within 64000000 (x+1000000000)) (h1 : within 64000000 (y+1000000000))
    (h2 : within 64000000 (z+1000000000)) (h3 : within 64000000 (w-1000000000))
    (cap : x-y-z+w ≤ 4*300000*1450) : False := by
  have h := requiredContrast x y z w 1000000000 64000000 h0 h1 h2 h3
  omega

#print axioms requiredContrast
#print axioms gainTest
#print axioms pairBound
#print axioms threeBound
#print axioms firstFlip
#print axioms secondFlip
#print axioms thirdFlip
#print axioms fourthFlip
#print axioms walshError
#print axioms walshCancellation
#print axioms squareOrder
#print axioms nearestInside
#print axioms nearestSquare
#print axioms distanceBound
#print axioms rectangleBall
#print axioms pairGap
#print axioms earlyExclusion
#print axioms cornerExample
#print axioms pairSquares
#print axioms pairNecessity
#print axioms perpendicular
#print axioms radialBound
#print axioms axisWitness
#print axioms flatSphere
#print axioms flatBall
end Timing
