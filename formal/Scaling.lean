import Std

/- Algebra for docs/Scaling.md. Natural number inequalities also apply
   to nonnegative rationals after clearing a common denominator. The
   differential identities and the analytic Cauchy bounds are separate. -/
namespace Scaling

section
variable {R : Type} [Lean.Grind.CommRing R]

-- In the commuting symbol calculus, curl of the first factor in
-- 2 A tensor A becomes 2 B tensor A. Trace terms are antisymmetric.
theorem symCurl (ai aj bi bj z : R) :
    (2*bi*aj + z) + (2*bj*ai - z) = 2*(ai*bj+aj*bi) := by grind

-- A compact trace-free potential V = 2 (U - tr(U) I / 3).
-- Diagonal entries of 3 V. Off-diagonal entries of 3 V equal 6 U.
theorem traceCost (x y z : R) :
    (4*x-2*y-2*z)^2+(4*y-2*x-2*z)^2+(4*z-2*x-2*y)^2 =
    36*(x^2+y^2+z^2)-12*(x+y+z)^2 := by grind

-- (sum w) (sum 1/w) - m^2 has one such term per unordered pair.
theorem widthGap (x y : R) :
    x^2+y^2-2*x*y = (x-y)^2 := by grind
-- Scalar completion of the square in the Hessian correction.
-- t is Delta_perp f, u is Delta w.
theorem harmonicGap (t u : R) :
    4*(t^2+u^2-t*u) = 3*t^2+(2*u-t)^2 := by grind
end

theorem squareOrder (a b : Nat) (h : a*a ≤ b*b) : a ≤ b := by
  by_cases hab : a ≤ b
  · exact hab
  have hn : b+1 ≤ a := by omega
  have hm := Nat.mul_le_mul hn hn
  rw [show (b+1)*(b+1) = b*b+2*b+1 by grind] at hm
  omega

theorem crossBound (p q : Nat) : 4*(p*q) ≤ (p+q)*(p+q) := by
  have aux (s d : Nat) : 4*(s*(s+d)) ≤ (s+(s+d))*(s+(s+d)) := by
    rw [show (s+(s+d))*(s+(s+d)) = 4*(s*(s+d)) + d*d by grind]
    exact Nat.le_add_right _ _
  rcases Nat.le_total p q with h | h
  · obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_le h
    rw [hd]
    exact aux p d
  · obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_le h
    rw [Nat.mul_comm p q, Nat.add_comm p q, hd]
    exact aux q d

-- x,u are accumulated extrinsic and curvature budgets. y,v belong
-- to the next port. The nonnegative certificates a,b add linearly.
theorem merge (x u y v a b : Nat) (hx : a*a ≤ x*u) (hy : b*b ≤ y*v) :
    (a+b)*(a+b) ≤ (x+y)*(u+v) := by
  have hm : 2*a*b ≤ x*v+y*u := by
    apply squareOrder
    calc
      2*a*b*(2*a*b) = 4*((a*a)*(b*b)) := by grind
      _ ≤ 4*((x*u)*(y*v)) := Nat.mul_le_mul_left _ (Nat.mul_le_mul hx hy)
      _ = 4*((x*v)*(y*u)) := by grind
      _ ≤ _ := crossBound _ _
  calc
    (a+b)*(a+b) = a*a+b*b+2*a*b := by grind
    _ ≤ x*u+y*v+(x*v+y*u) := Nat.add_le_add (Nat.add_le_add hx hy) hm
    _ = (x+y)*(u+v) := by grind

def total (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n+1 => total f n + f n

-- No assumption that different ports have the same width or shape.
theorem simultaneous (x y b : Nat → Nat) (m : Nat)
    (port : ∀ i, i < m → b i*b i ≤ x i*y i) :
    total b m * total b m ≤ total x m * total y m := by
  induction m with
  | zero => simp [total]
  | succ n ih =>
    simp only [total]
    exact merge _ _ _ _ _ _ (ih (fun i hi => port i (by omega))) (port n (by omega))

theorem uniformTotal (m b : Nat) :
    total (fun _ => b) m = m*b := by
  induction m with
  | zero => simp [total]
  | succ n ih => simp [total, ih, Nat.succ_mul]

theorem portCapacity (x y : Nat → Nat) (m b X Y : Nat)
    (port : ∀ i, i < m → b*b ≤ x i*y i)
    (hx : total x m ≤ X) (hy : total y m ≤ Y) :
    m*b*(m*b) ≤ X*Y := by
  have h := simultaneous x y (fun _ => b) m port
  rw [uniformTotal] at h
  exact Nat.le_trans h (Nat.mul_le_mul hx hy)

-- If x ≥ A*w and y*w ≥ B then x*y ≥ A*B. w is a port width.
theorem onePort (x y A B w : Nat)
    (hx : A*w ≤ x) (hy : B ≤ y*w) : A*B ≤ x*y := by
  calc
    A*B ≤ A*(y*w) := Nat.mul_le_mul_left _ hy
    _ = (A*w)*y := by grind
    _ ≤ x*y := Nat.mul_le_mul_right _ hx

-- For a binary layer at depth d, 2^d ports each cost k^d in
-- units of the unit-width curvature estimate.
theorem layer (d k : Nat) : 2^d*k^d = (2*k)^d := by
  induction d with
  | zero => simp
  | succ d ih =>
    simp only [Nat.pow_succ]
    rw [← ih]
    grind

-- A lower bound B on width times the slice cost holds for a duration
-- of at least tau times that width. Each event then costs at least tau*B.
theorem duration (w cost t tau B : Nat)
    (h : B ≤ w*cost) (ht : tau*w ≤ t) : tau*B ≤ t*cost := by
  calc
    tau*B ≤ tau*(w*cost) := Nat.mul_le_mul_left _ h
    _ = (tau*w)*cost := (Nat.mul_assoc _ _ _).symm
    _ ≤ t*cost := Nat.mul_le_mul_right _ ht

theorem eventFloor (n b : Nat) (e : Nat → Nat)
    (he : ∀ i, i < n → b ≤ e i) : n*b ≤ total e n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [Nat.succ_mul, total]
    exact Nat.add_le_add (ih (fun i hi => he i (by omega))) (he n (by omega))

-- The assumption on counted cost expresses overlap bounded by r.
theorem eventCapacity (n tau B r budget : Nat) (w cost t : Nat → Nat)
    (hs : ∀ i, i < n → B ≤ w i * cost i)
    (ht : ∀ i, i < n → tau*w i ≤ t i)
    (counted : total (fun i => t i*cost i) n ≤ r*budget) :
    n*(tau*B) ≤ r*budget := by
  apply Nat.le_trans _ counted
  exact eventFloor n _ _ (fun i hi => duration _ _ _ _ _ (hs i hi) (ht i hi))

-- A detector receiving noise of norm at least half the separation
-- cannot distinguish both antipodes for all admissible errors.
theorem overlap (signal noise : Int) (hs : 0 ≤ signal)
    (h : signal ≤ noise) :
    ∃ u v : Int, -noise ≤ u ∧ u ≤ noise ∧ -noise ≤ v ∧ v ≤ noise ∧
    signal+u = -signal+v := by
  exact ⟨-signal, signal, by omega⟩

-- Rational factors after evaluating N/pi, J/pi and F/pi.
theorem normalization :
    5*1502699472299025 = 273*27521968357125 ∧
    137438953472^2*1502699472299025*45869947261875 =
    12506944765952*27521968357125^2*137438953472 ∧
    137438953472^2*123030611594265375*987732864372375 =
    705591795915948032*27521968357125^2*4294967296 ∧
    137438953472^2*14367494486686070805075*7166084527561875 =
    2601444511318016*27521968357125^2*986981689324470272 := by decide +kernel

#print axioms symCurl
#print axioms traceCost
#print axioms widthGap
#print axioms harmonicGap
#print axioms squareOrder
#print axioms crossBound
#print axioms merge
#print axioms simultaneous
#print axioms uniformTotal
#print axioms portCapacity
#print axioms onePort
#print axioms layer
#print axioms duration
#print axioms eventFloor
#print axioms eventCapacity
#print axioms overlap
#print axioms normalization
end Scaling
