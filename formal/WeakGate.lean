import Std

/- Finite arithmetic in docs/WeakGate.md. Clear rational denominators
   simultaneously in each homogeneous system. Field estimates and passage
   to the closure of a bounded real alphabet are external to this file. -/
namespace WeakGate

def margin (l r c m t : Int) : Prop :=
  c+l+r+m ≤ -t ∧ c+l-r-m ≤ -t ∧ c-l+r-m ≤ -t ∧ t ≤ c-l-r+m

theorem marginFormula (l r c m t : Int) :
    margin l r c m t ↔
      (t+(l-r) ≤ m-c ∧ t+(r-l) ≤ m-c) ∧
      (t+(c+m) ≤ -l-r ∧ t-(c+m) ≤ -l-r) := by
  unfold margin
  omega

theorem perturb (l r c m t b x y z w : Int)
    (h : margin l r c m (t+b))
    (hx : x ≤ c+l+r+m+b) (hy : y ≤ c+l-r-m+b)
    (hz : z ≤ c-l+r-m+b) (hw : c-l-r+m-b ≤ w) :
    x ≤ -t ∧ y ≤ -t ∧ z ≤ -t ∧ t ≤ w := by
  unfold margin at h
  omega

-- The equal targets 01 and 10 cancel the first variation.
theorem equalTargets (y z a e b : Int)
    (sum : -2*b ≤ y+z) (hy : y ≤ -a+e) (hz : z ≤ -a+e) :
    a ≤ e+b := by omega

-- At a linear null, 00 and 11 coincide to quadratic order.
theorem oppositeTargets (x w a e b : Int)
    (diff : w-x ≤ 2*b) (hx : x ≤ -a+e) (hw : a-e ≤ w) :
    a ≤ e+b := by omega

-- For m*a*b - l*(a+b) with signs a,b and m,l positive.
theorem detuned (m l t : Int) (h : 0 ≤ l) :
    margin (-l) (-l) 0 m t ↔ t ≤ m ∧ t ≤ 2*l-m := by
  unfold margin
  omega

-- Only a scalar gain is allowed. The leading table has zero mean.
theorem zeroMeanFloor (x y z w a e : Int)
    (mean : x+y+z+w=0) (hx : x ≤ -a+e) (hy : y ≤ -a+e)
    (hz : z ≤ -a+e) (hw : w ≤ a+e) : a ≤ 2*e := by omega

theorem halfAchieved (m : Int) (h : 0 ≤ m) :
    -(2*m)-m ≤ -m ∧ -m ≤ -(2*m)+m ∧ 2*m-m ≤ 3*m ∧ 3*m ≤ 2*m+m := by
  omega

section
variable {R : Type} [Lean.Grind.CommRing R]

def gate (a b c d x y : R) := a*x*y+b*x+c*y+d

-- The slopes in x and y are constant separately.
theorem chord (a b c d v x y z w : R) :
    (z-w)*(gate a b c d x v - gate a b c d y v) =
      (x-y)*(gate a b c d z v - gate a b c d w v) ∧
    (z-w)*(gate a b c d v x - gate a b c d v y) =
      (x-y)*(gate a b c d v z - gate a b c d v w) := by
  unfold gate
  constructor <;> grind

theorem interpolation (a b c d p q x y : R) :
    (p-q)^2 * gate a b c d x y =
       (x-q)*(y-q)*gate a b c d p p +
       (x-q)*(p-y)*gate a b c d p q +
       (p-x)*(y-q)*gate a b c d q p +
       (p-x)*(p-y)*gate a b c d q q := by
  unfold gate
  grind

theorem singletonLaw (a b c d p q x y : R)
    (h00 : gate a b c d p p = q) (h01 : gate a b c d p q = q)
    (h10 : gate a b c d q p = q) (h11 : gate a b c d q q = p) :
    (p-q)^2 * gate a b c d x y =
      (p-q)*((p-q)*q+(x-p)*(y-p)) := by
  rw [interpolation, h00, h01, h10, h11]
  grind

def mix (g x y : R) := g*(x*y-x-y)

theorem goldenCode (g : R) (root : g*g+g=1) :
    mix g 1 1 = -g ∧ mix g 1 (-g) = -g ∧
    mix g (-g) 1 = -g ∧ mix g (-g) (-g) = 1 := by
  unfold mix
  have h := congrArg (fun t => (g+1)*t) root
  grind

theorem reflection (g x : R) (root : g*g+g=1) :
    mix g x (-g) = 1-g-x := by
  unfold mix
  have h := congrArg (fun t => x*t) root
  grind

end

-- The two code sets have extrema q ≤ Q < p ≤ P. With a residual
-- allowance e, a section with fixed second input Q almost reflects q to P.
theorem outerBound (q Q p P d D e a b c f : Int)
    (hd : d=p-Q) (hD : D=P-q) (hp : 0<d) (hs : d≤D) (he : 0≤e)
    (far : q-e ≤ b) (near1 : p-e ≤ c) (near2 : f ≤ Q+e)
    (slope : d*(a-b) = D*(c-f)) :
    d*(P-a) ≤ 3*(D*e) := by
  have h0 : d*(P-q) = D*(p-Q) := by rw [← hd, ← hD, Int.mul_comm]
  have h1 := Int.mul_le_mul_of_nonneg_left far (show 0 ≤ d by omega)
  have h2 := Int.mul_le_mul_of_nonneg_left near1 (show 0 ≤ D by omega)
  have h3 := Int.mul_le_mul_of_nonneg_left near2 (show 0 ≤ D by omega)
  have h4 := Int.mul_le_mul_of_nonneg_right hs he
  simp only [Int.mul_sub, Int.mul_add] at h0 h1 h2 h3 slope ⊢
  omega

-- A section with fixed first input q almost reflects Q to p.
theorem innerBound (q Q p P d D e a b c f : Int)
    (hd : d=p-Q) (hD : D=P-q) (hp : 0<d) (hs : d≤D) (he : 0≤e)
    (far1 : a ≤ P+e) (far2 : q-e ≤ b) (near : f ≤ Q+e)
    (slope : d*(a-b) = D*(c-f)) :
    d*(c-p) ≤ 3*(D*e) := by
  have h0 : d*(P-q) = D*(p-Q) := by rw [← hd, ← hD, Int.mul_comm]
  have h1 := Int.mul_le_mul_of_nonneg_left far1 (show 0 ≤ d by omega)
  have h2 := Int.mul_le_mul_of_nonneg_left far2 (show 0 ≤ d by omega)
  have h3 := Int.mul_le_mul_of_nonneg_left near (show 0 ≤ D by omega)
  have h4 := Int.mul_le_mul_of_nonneg_right hs he
  have hu : D*(c-p) ≤ 3*(D*e) := by
    simp only [Int.mul_sub, Int.mul_add] at h0 h1 h2 h3 slope ⊢
    omega
  by_cases hc : 0 ≤ c-p
  · exact Int.le_trans (Int.mul_le_mul_of_nonneg_right hs hc) hu
  · have h5 := Int.mul_le_mul_of_nonneg_left (show c-p ≤ 0 by omega)
                  (show 0 ≤ d by omega)
    have h6 := Int.mul_nonneg (show 0 ≤ D by omega) he
    rw [Int.mul_zero] at h5
    omega

-- F is the candidate separately affine scalar map. The h's are just
-- endpoint tests against the allowed code ranges enlarged by e.
theorem codeWidth (F : Int → Int → Int) (q Q p P d D e : Int)
    (hd : d=p-Q) (hD : D=P-q) (hq : q≤Q) (hp : Q<p) (hP : p≤P) (he : 0≤e)
    (h1 : q-e ≤ F P Q) (h2 : p-e ≤ F Q Q) (h3 : F p Q ≤ Q+e)
    (h4 : F q q ≤ P+e) (h5 : q-e ≤ F q P) (h6 : F q p ≤ Q+e)
    (h7 : p-e ≤ F Q q) (h8 : F p q ≤ Q+e)
    (s1 : d*(F q Q-F P Q) = D*(F Q Q-F p Q))
    (s2 : d*(F q q-F q P) = D*(F q Q-F q p))
    (s3 : d*(F q q-F Q q) = (Q-q)*(F Q q-F p q)) :
    d*(P-p) ≤ 6*(D*e) ∧ d*(Q-q) ≤ 8*(D*e) := by
  have hl := outerBound q Q p P d D e _ _ _ _ hd hD (by omega) (by omega) he h1 h2 h3 s1
  have hu := innerBound q Q p P d D e _ _ _ _ hd hD (by omega) (by omega) he h4 h5 h6 s2
  have hw : d*(P-p) ≤ 6*(D*e) := by
    simp only [Int.mul_sub] at hl hu ⊢
    omega
  refine ⟨hw, ?_⟩
  have h0 : d*(Q-q) = (Q-q)*(p-Q) := by rw [← hd, Int.mul_comm]
  have ha := Int.mul_le_mul_of_nonneg_left h4 (show 0 ≤ d by omega)
  have hb := Int.mul_le_mul_of_nonneg_left h7 (show 0 ≤ d by omega)
  have hc := Int.mul_le_mul_of_nonneg_left h7 (show 0 ≤ Q-q by omega)
  have hf := Int.mul_le_mul_of_nonneg_left h8 (show 0 ≤ Q-q by omega)
  have ht := Int.mul_le_mul_of_nonneg_right (show d+(Q-q) ≤ D by omega) he
  rw [Int.add_mul] at ht
  simp only [Int.mul_sub, Int.mul_add] at h0 ha hb hc hf s3 hw ⊢
  omega

-- The inner secant drops by at least one. If secants in a fixed
-- section differ from the same affine slope by at most e, each
-- on-code secant drops by at least one minus twice e.
theorem secant (unit inner outer base e : Int)
    (gap : unit ≤ inner) (h1 : inner ≤ base+e) (h2 : base-e ≤ outer) :
    unit-2*e ≤ outer := by omega

-- s=a/d is a positive common lower bound on the magnitude of the drop.
theorem lipWidth (a d u v : Nat) (ha : 0 < a) (hw : 0 < u+v)
    (mixing : a*u ≤ d*v) (both : 2*a*v ≤ d*u) :
    2*a*a ≤ d*d := by
  have hv : 0 < v := by
    by_cases hz : v=0
    · rw [hz, Nat.mul_zero] at mixing
      have ht := Nat.mul_pos ha (show 0 < u by omega)
      omega
    · omega
  have hs : 2*a*a*v ≤ d*d*v := by
    calc
      2*a*a*v = a*(2*a*v) := by grind
      _ ≤ a*(d*u) := Nat.mul_le_mul_left a both
      _ = d*(a*u) := by grind
      _ ≤ d*(d*v) := Nat.mul_le_mul_left d mixing
      _ = d*d*v := by grind
  exact Nat.le_of_mul_le_mul_right hs hv

#print axioms secant
#print axioms lipWidth
#print axioms marginFormula
#print axioms perturb
#print axioms equalTargets
#print axioms oppositeTargets
#print axioms detuned
#print axioms zeroMeanFloor
#print axioms halfAchieved
#print axioms chord
#print axioms interpolation
#print axioms singletonLaw
#print axioms goldenCode
#print axioms reflection
#print axioms outerBound
#print axioms innerBound
#print axioms codeWidth
end WeakGate
