import Std

/- Endpoint kinematics for aligned plane-wave transport. Assume conservation
   of the v component, a symplectic Jacobi map and the stated transport law.
   See docs/ConversionProof.md for the geometry and analytic hypotheses. -/
namespace Conversion

section
variable {R : Type} [Lean.Grind.CommRing R] [LE R] [LT R]
    [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R]

-- ℓ = ω(1−n_z), where n is the future direction. Use positive magnitudes.
theorem slots (h l out : R) (first : h = 1-0) (second : 8*l = 5-3)
    (mix : out = h+h-l-l) : h = 1 ∧ 4*l = 1 ∧ 2*out = 3 := by grind

theorem headings (x y : R) (high : 3*(1-x) = 4) (low : 3*(1-y) = 1) :
    3*x = -1 ∧ 3*y = 2 ∧ x ≠ y := by grind

-- x and y are squared norms of incident slopes divided by two.
theorem incidence (x y : R) (high : 3 = 2*(1+x)) (low : 6 = 1+y) :
    2*x = 1 ∧ y = 5 := by grind

-- A parent with scale s may serve either slot of a gate at scale t.
theorem nextScale (s t p : R) (pos : 0 < s) (parent : 2*p = 3*s)
    (recipient : p = t ∨ 4*p = t) :
    (2*t = 3*s ∨ t = 6*s) ∧ s < t := by grind

theorem finite [Max R] [Std.LawfulOrderMax R] (pool : List R)
    (occupied : pool ≠ []) (pos : ∀ s ∈ pool, 0 < s)
    (closed : ∀ s ∈ pool, ∃ t ∈ pool, ∃ p, 2*p = 3*s ∧ (p = t ∨ 4*p = t)) :
    False := by
  cases e : pool.max? with
  | none => exact occupied (List.max?_eq_none_iff.mp e)
  | some s =>
    obtain ⟨hs, top⟩ := List.max?_eq_some_iff.mp e
    obtain ⟨t, ht, p, out, slot⟩ := closed s hs
    have := (nextScale s t p (pos s hs) out slot).2
    have bound := top t ht
    grind

theorem zeroSquare (x : R) (h : x^2 = 0) : x = 0 := by
  by_cases pos : 0 < x
  · have := Lean.Grind.OrderedRing.mul_pos pos pos
    have eq : x*x = 0 := by grind
    grind
  by_cases neg : x < 0
  · have t : 0 < -x := by grind
    have := Lean.Grind.OrderedRing.mul_pos t t
    have eq : -x*(-x) = 0 := by grind
    grind
  grind

theorem cancelPositive (x y : R) (a : 0 < x) (b : x*y = 0) : y = 0 := by
  by_cases pos : 0 < y
  · have := Lean.Grind.OrderedRing.mul_pos a pos
    grind
  by_cases neg : y < 0
  · have := Lean.Grind.OrderedRing.mul_pos a (show 0 < -y by grind)
    have eq : x*(-y) = 0 := by grind
    grind
  grind

-- If all four inputs carry the same ℓ, a nonzero null sum must run along +z.
theorem copies (p w x y z : R) (sum : w+z = p+p-p-p)
    (null : x^2+y^2+z^2 = w^2) : z = -w ∧ x = 0 ∧ y = 0 := by
  have hz : z = -w := by grind
  rw [hz] at null
  have xx := Lean.Grind.OrderedRing.sq_nonneg (a := x)
  have yy := Lean.Grind.OrderedRing.sq_nonneg (a := y)
  have h : x^2+y^2 = 0 := by grind
  exact ⟨hz, zeroSquare _ (by grind), zeroSquare _ (by grind)⟩

-- At the common endpoint, (u,v) = -Cᵀ X / √2 and A has rows (a,b),(c,d).
def Four (u v a b c d : R) : Prop :=
  2*((u+a)^2+(v+b)^2) = 1 ∧ 2*((u-a)^2+(v-b)^2) = 1 ∧
  (u+2*c)^2+(v+2*d)^2 = 5 ∧ (u-2*c)^2+(v-2*d)^2 = 5

theorem normal (u v a b c d : R) (matchAll : Four u v a b c d) :
    a*u+b*v = 0 ∧ c*u+d*v = 0 := by
  obtain ⟨h1,h2,h3,h4⟩ := matchAll
  grind

theorem invertible (u v a b c d : R) (det : 0 < a*d-b*c)
    (h : a*u+b*v = 0) (k : c*u+d*v = 0) : u = 0 ∧ v = 0 := by
  have h1 := congrArg (fun x => d*x) h
  have h2 := congrArg (fun x => b*x) k
  have h3 := congrArg (fun x => c*x) h
  have h4 := congrArg (fun x => a*x) k
  have hu : (a*d-b*c)*u = 0 := by grind
  have hv : (a*d-b*c)*v = 0 := by grind
  exact ⟨cancelPositive _ _ det hu, cancelPositive _ _ det hv⟩

theorem targeting (u v a b c d : R) (det : 0 < a*d-b*c) :
    Four u v a b c d ↔
      u = 0 ∧ v = 0 ∧ 2*(a^2+b^2) = 1 ∧ 4*(c^2+d^2) = 5 := by
  constructor
  · intro h
    obtain ⟨h1,h2⟩ := normal _ _ _ _ _ _ h
    obtain ⟨hu,hv⟩ := invertible _ _ _ _ _ _ det h1 h2
    obtain ⟨p,q,m,n⟩ := h
    grind
  · intro h
    unfold Four
    grind

-- For distinct rays at one source, B = A J cannot map their difference to
-- zero. The integral defining J is assumed strictly positive definite.
theorem pointSource (x y a b c d j k l : R) (det : 0 < a*d-b*c)
    (positive : x ≠ 0 ∨ y ≠ 0 → 0 < x*(j*x+k*y)+y*(k*x+l*y))
    (sameX : a*(j*x+k*y)+b*(k*x+l*y) = 0)
    (sameY : c*(j*x+k*y)+d*(k*x+l*y) = 0) :
    x = 0 ∧ y = 0 := by
  obtain ⟨hu,hv⟩ := invertible _ _ _ _ _ _ det sameX sameY
  apply Classical.byContradiction
  intro h
  have := positive (by grind)
  rw [hu,hv] at this
  grind

omit [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] in
theorem area (a b c d : R) (h : 2*(a^2+b^2) = 1) (k : 4*(c^2+d^2) = 5) :
    8*(a*d-b*c)^2+8*(a*c+b*d)^2 = 5 := by
  have := congrArg (fun x => x*(4*(c^2+d^2))) h
  grind

-- D = det A, m = dot product of the rows, g = amplitude ratio.
omit [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] in
theorem budget (D m g : R) (h : 8*D^2+8*m^2 = 5) (k : g^2*D = 1) :
    5*g^4-8 = 8*(g^2*m)^2 := by
  have := congrArg (fun x => g^4*x) h
  have := congrArg (fun x => x^2) k
  grind

theorem gain (D m g : R) (h : 8*D^2+8*m^2 = 5) (k : g^2*D = 1) :
    8 ≤ 5*g^4 ∧ (5*g^4 = 8 ↔ m = 0) := by
  have := budget _ _ _ h k
  have nn := Lean.Grind.OrderedRing.sq_nonneg (a := g^2*m)
  refine ⟨by grind, ?_, ?_⟩
  · intro eq
    have z : (g^2*m)^2 = 0 := cancelPositive 8 _ (by grind) (by grind)
    have u := zeroSquare _ z
    have q := congrArg (fun x => x*m) k
    have r := congrArg (fun x => D*x) u
    grind
  · intro eq
    grind

-- The common point and slope inverse give 2Δv = sᵀ J s in incident
-- variables. These enclosure hypotheses follow from the vacuum shear
-- estimate in the text whenever the final radius is at least 8/9.
theorem staggered (L x y qx qy : R) (interval : 0 < L)
    (highDelay : 2*x = qx) (lowDelay : 2*y = qy)
    (upper : 8*qx ≤ 27*L) (lower : 10*L ≤ 2*qy) :
    13*L ≤ 16*(y-x) ∧ x < y := by grind

-- R'' ≤ 0 gives a bound on the outgoing derivative w of R = √det A.
-- If R after a further interval t is still positive, t is bounded.
theorem deadline (r w t : R) (elapsed : 0 ≤ t)
    (slope : 9*w ≤ 4*(r-1)) (alive : 0 < r+t*w) :
    4*t*(1-r) < 9*r := by
  have := Lean.Grind.OrderedRing.mul_nonneg elapsed
    (show 0 ≤ 4*(r-1)-9*w by grind)
  grind

end

#print axioms slots
#print axioms headings
#print axioms incidence
#print axioms nextScale
#print axioms finite
#print axioms zeroSquare
#print axioms cancelPositive
#print axioms copies
#print axioms normal
#print axioms invertible
#print axioms targeting
#print axioms pointSource
#print axioms area
#print axioms budget
#print axioms gain
#print axioms staggered
#print axioms deadline

end Conversion
