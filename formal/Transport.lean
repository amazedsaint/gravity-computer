import Std

/- Finite algebra for the aligned vacuum transfer problem. The PDE, changes
   of coordinates, integration, and positivity of
   the Volterra resolvent are handled in the accompanying analysis. -/
namespace Transport

section
variable {R : Type} [Lean.Grind.CommRing R]

-- A(x,y)=1-x-y. Area changes along a fixed rail ignore the other rail.
theorem areaDrop (a b y : R) :
    (1-a-y)-(1-b-y) = b-a := by grind

-- The two area drops defining the ratio may share any transverse rescaling.
theorem areaRatio (a b c y z k l : R) :
    (k*((1-a-y)-(1-b-y))) * (l*((1-a-z)-(1-c-z))) =
    (l*((1-a-z)-(1-b-z))) * (k*((1-a-y)-(1-c-y))) := by
  simp only [areaDrop]
  grind

-- At a common cut the two incident contributions add in area coordinates.
theorem parallelogram (u v a b : R) :
    (u+a)+(v+b) = (u+b)+(v+a) := by grind

theorem exactCollapse (a b c d : R) (lin : a+d=b+c)
    (ab : a=b) (ac : a=c) : d=a := by grind

-- When p_y=q/(2A), q_x=p/(2A), the two squared derivatives agree.
-- h denotes the common coefficient. p and q can be field differences.
theorem differentialFlux (p q py qx h : R)
    (f : py=h*q) (g : qx=h*p) : 2*p*py=2*q*qx := by
  rw [f,g]
  grind

-- A centered finite cell obeys the matching difference of squares law.
theorem centeredFlux (b t l r h : R)
    (f : t-b=h*(r+l)) (g : r-l=h*(t+b)) :
    t^2-b^2=r^2-l^2 := by
  have m := congrArg (fun x => x*(t+b)) f
  have n := congrArg (fun x => x*(r+l)) g
  grind

-- The symmetric canonical approximation bound can also be summed in L2.
theorem fourErrors (a b c d : R) :
    4*(a^2+b^2+c^2+d^2)-(a+d-b-c)^2 =
      (a+b)^2+(a+c)^2+(a-d)^2+(b-c)^2+(b+d)^2+(c+d)^2 := by grind

-- The Wronskian of two radii with the same shear coefficient is constant
-- after substituting the affine focusing equation into its derivative.
theorem wronskian (r s rr ss h : R)
    (f : rr=h*r) (g : ss=h*s) : rr*s-r*ss=0 := by
  rw [f,g]
  grind
end

-- Common-denominator arithmetic. The signed NAND templates are one and zero.
theorem templateBound (a b c d one zero e : Int)
    (lin : a+d=b+c)
    (aa : one-e ≤ a ∧ a ≤ one+e)
    (bb : one-e ≤ b ∧ b ≤ one+e)
    (cc : one-e ≤ c ∧ c ≤ one+e)
    (dd : zero-e ≤ d ∧ d ≤ zero+e) :
    one-zero ≤ 4*e ∧ zero-one ≤ 4*e := by omega

theorem tagBound (a b ref e : Int)
    (left : a ≤ ref+e) (right : ref-e ≤ b) : a-b ≤ 2*e := by omega

def accumulate (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => accumulate f n + f n

theorem rowFlux (b t s : Nat → Int) (n : Nat)
    (cell : ∀ i, t i-b i=s (i+1)-s i) :
    accumulate t n-accumulate b n=s n-s 0 := by
  induction n with
  | zero => simp [accumulate]
  | succ n ih =>
    simp only [accumulate]
    have h := cell n
    omega

-- p and q are signed edge fluxes including the quadrature weights.
theorem gridFlux (p q : Nat → Nat → Int) (n m : Nat)
    (cell : ∀ i j, p i (j+1)-p i j=q (i+1) j-q i j) :
    accumulate (fun i => p i m) n - accumulate (fun i => p i 0) n =
      accumulate (q n) m - accumulate (q 0) m := by
  induction m with
  | zero => simp [accumulate]
  | succ m ih =>
    have h := rowFlux (fun i => p i m) (fun i => p i (m+1))
      (fun i => q i m) n (fun i => cell i m)
    simp only [accumulate]
    omega

theorem noContraction (before after left right : Int)
    (flux : after-before=right-left) (same : left=0) (pos : 0 ≤ right) :
    before ≤ after := by omega

#print axioms areaDrop
#print axioms areaRatio
#print axioms parallelogram
#print axioms exactCollapse
#print axioms differentialFlux
#print axioms centeredFlux
#print axioms fourErrors
#print axioms wronskian
#print axioms templateBound
#print axioms tagBound
#print axioms rowFlux
#print axioms gridFlux
#print axioms noContraction
end Transport
