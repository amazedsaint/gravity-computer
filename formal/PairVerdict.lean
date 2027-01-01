import Std

/- Metric implications for a pair of opposite targets. Distances are
   abstract scalars. The differential equations, field extraction and
   applicability of each hypothesis are separate questions. -/
namespace PairVerdict

variable {R : Type} [Lean.Grind.CommRing R] [LE R] [LT R]
    [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R]

variable {X Y : Type}

def Triangle (d : X → X → R) := ∀ x y z, d x z ≤ d x y + d y z

-- The bound applies to any two input and output metric spaces.
theorem pairBudget (D : X → X → R) (d : Y → Y → R) (tri : Triangle d)
    (F : X → Y) (x y : X) (p q : Y) (e g : R)
    (pos : d p (F x) ≤ e) (neg : d (F y) q ≤ e)
    (gain : d (F x) (F y) ≤ g * D x y) :
    d p q ≤ 2*e + g * D x y := by
  have one := tri p (F x) q
  have two := tri (F x) (F y) q
  grind

-- The distance from a fixed point realizes the minimum error on two
-- rows when the output is allowed to vary along a signed unit axis.
def read (D : X → X → R) (x : X) (m : R) (z : X) := m - D x z

theorem readNonexpansive (D : X → X → R) (tri : Triangle D)
    (x : X) (m : R) (z w : X) :
    read D x m z - read D x m w ≤ D z w := by
  have h := tri x z w
  unfold read
  grind

theorem readAttains (D : X → X → R) (x y : X) (m : R)
    (self : D x x = 0) (half : D x y = 2*m) (small : m ≤ 1) :
    0 ≤ 1-m ∧ 1 - read D x m x = 1-m ∧ read D x m y - (-1) = 1-m := by
  unfold read
  grind

-- The two port metric can be the maximum, or the root mean square.
theorem rmsBound (a b d u : R) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (left : a < u) (right : b < u) (rms : 2*d^2 = a^2+b^2) : d < u := by
  have p := Lean.Grind.OrderedRing.mul_pos
    (show 0 < u-a by grind) (show 0 < u+a by grind)
  have q := Lean.Grind.OrderedRing.mul_pos
    (show 0 < u-b by grind) (show 0 < u+b by grind)
  apply Classical.byContradiction
  intro hn
  have k := Lean.Grind.OrderedRing.mul_nonneg
    (show 0 ≤ d-u by grind) (show 0 ≤ d+u by grind)
  grind

theorem finestError (e d : R) (small : 10000*d < 611)
    (budget : 2 ≤ 2*e + d) : 20000*e > 19389 := by grind

theorem perturbationCost (e d η : R) (small : 10000*d < 611)
    (required : 1000*e ≤ 64) (budget : 2 ≤ 2*e + d + 2*η) :
    20000*η > 18109 := by grind

-- Any common admissible observation defeats a deterministic readout.
theorem sharedObservation (d : Y → Y → R) (tri : Triangle d)
    (p q : Y) (F : X → Y) (e : R) (near : X → X → Prop)
    (x y z : X) (left : near x z) (right : near y z)
    (first : ∀ w, near x w → d p (F w) ≤ e)
    (second : ∀ w, near y w → d (F w) q ≤ e) : d p q ≤ 2*e := by
  have h := tri p (F z) q
  have l := first z left
  have r := second z right
  grind

-- One reflection exchanges two inputs with the same target.
theorem reflection (d : Y → Y → R) (tri : Triangle d) (S : Y → Y)
    (iso : ∀ u v, d (S u) (S v) = d u v)
    (F : X → Y) (x y : X) (t : Y) (e : R)
    (equiv : S (F x) = F y)
    (first : d t (F x) ≤ e) (second : d (F y) t ≤ e) :
    d (S t) t ≤ 2*e := by
  have h := tri (S t) (S (F x)) t
  rw [iso, equiv] at h
  grind

-- The minimax common-offset problem has two residuals, u and v.
-- For a prescribed tolerance, any admissible center implies that
-- their separation is at most twice the tolerance. The midpoint
-- gives the matching upper bound.
theorem centerFeasible (d : Y → Y → R) (tri : Triangle d)
    (u v c : Y) (e : R) (left : 2*d u c = d u v)
    (right : 2*d c v = d u v) :
    (∃ z, d u z ≤ e ∧ d z v ≤ e) ↔ d u v ≤ 2*e := by
  constructor
  · rintro ⟨z, a, b⟩
    have h := tri u z v
    grind
  · intro h
    exact ⟨c, by grind, by grind⟩

-- Per coordinate of norm²((x-t)-(y+t)).
omit [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] in
theorem signedGap (x y t : R) :
    ((x-t)-(y+t))^2 = (x-y)^2 + 4*t^2 - 4*(x*t-y*t) := by grind

theorem offsetFails (r d p q : R) (wrongSign : p < q)
    (value : 4*r^2 = d^2 + 4 - 4*(p-q)) : 1 < r^2 := by
  have h := Lean.Grind.OrderedRing.sq_nonneg (a := d)
  grind

#print axioms centerFeasible
#print axioms signedGap
#print axioms offsetFails
#print axioms pairBudget
#print axioms readNonexpansive
#print axioms readAttains
#print axioms rmsBound
#print axioms finestError
#print axioms perturbationCost
#print axioms sharedObservation
#print axioms reflection
end PairVerdict
