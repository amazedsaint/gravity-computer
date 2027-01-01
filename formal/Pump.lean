import Std

/- Cleared scalar identities for the vacuum diagnostic and the separate
   reversible mode comparator. Field bounds are hypotheses, never solver axioms. -/
namespace Pump

def mix (x y z w : Int) : Int := x - y - z + w

theorem common (x y z w p : Int) :
    mix (x+p) (y+p) (z+p) (w+p) = mix x y z w := by
  unfold mix
  omega

theorem affine (p a b : Int) :
    mix (p+a+b) (p+a-b) (p-a+b) (p-a-b) = 0 := by
  unfold mix
  omega

theorem required (x y z w amplitude err bound : Int)
    (hx : -amplitude-err ≤ x) (hy : y ≤ -amplitude+err)
    (hz : z ≤ -amplitude+err) (hw : amplitude-err ≤ w)
    (h : mix x y z w ≤ 4*bound) :
    amplitude ≤ 2*(err+bound) := by
  unfold mix at h
  omega

theorem linearBlind (x y z w : Int) (hy : x = y) (hz : x = z) :
    w-x = mix x y z w := by
  unfold mix
  omega

theorem approximateBlind (x y z w tol bound : Int)
    (hy : y-x ≤ tol) (hz : z-x ≤ tol)
    (hm : mix x y z w ≤ bound) : w-x ≤ bound+2*tol := by
  unfold mix at hm
  omega

theorem residual (delta m u v : Int)
    (h : delta = 4*m+u+v) (a b : Int) :
    delta-(1+4*a)*u-(1+4*b)*v = 4*(m-a*u-b*v) := by
  subst delta
  grind

-- If all three histories are within e of one target, every
-- one of their scalar contrasts is at most 2e.
theorem historyLeak (a b target e : Int)
    (ha : a ≤ target+e) (hb : target-e ≤ b) :
    a-b ≤ 2*e := by omega

def phase (x : Bool) : Int := if x then -1 else 1

theorem drive (a b : Bool) :
    phase a*phase b-phase a-phase b-1 = 2*phase (!(a && b)) := by
  cases a <;> cases b <;> decide

def c (n d : Int) := d*d-n*n
def s (n d : Int) := 2*n*d
def den (n d : Int) := d*d+n*n

theorem unitCircle (n d : Int) :
    c n d*c n d + s n d*s n d = den n d*den n d := by
  unfold c s den
  grind

theorem inverse (a b p q : Int) :
    a*(a*p-b*q)+b*(b*p+a*q)=(a*a+b*b)*p ∧
    a*(b*p+a*q)-b*(a*p-b*q)=(a*a+b*b)*q := by
  constructor <;> grind

theorem rotationEnergy (a b p q : Int) :
    (a*p-b*q)^2+(b*p+a*q)^2=(a*a+b*b)*(p^2+q^2) := by
  grind

theorem exactError (n d : Int) (y : Bool) :
    den n d-phase y*s n d = (n-phase y*d)^2 := by
  cases y <;> simp [phase,den,s] <;> grind

theorem endpoint (d : Int) (y : Bool) :
    s (phase y*d) d = phase y*den (phase y*d) d ∧
    c (phase y*d) d = 0 := by
  cases y <;> simp [phase,s,den,c] <;> grind

theorem budget (g : Int) :
    10*100000+101*229*229 ≤ 64*100000 ∧
    4*111*1000+111*111 ≤ 229*2000 ∧
    2*(g*g)+g*g=3*g*g := by
  constructor
  · decide
  constructor
  · decide
  · grind

theorem cascade (a b l r : Bool) :
    let y := !(a && b)
    (phase y*phase l-phase y-phase l-1,phase y*phase r-phase y-phase r-1) =
    (2*phase (!(y && l)),2*phase (!(y && r))) := by
  simp only [drive]

-- Nonnegative integer numerators after a common rescaling.
-- gap = |n-y*d|, h = n^2+d^2, g/k is the pump ratio,
-- delta = |g-k|, err is the error numerator with denominator k*h.
theorem restoreBox (gap d h g k delta err : Nat)
    (radius : 1000*gap ≤ 229*d) (size : d*d ≤ h)
    (level : 100*g ≤ 101*k) (drift : 100*delta ≤ k)
    (triangle : err ≤ delta*h + g*(gap*gap)) :
    1000*err ≤ 64*(k*h) := by
  have square : 1000000*(gap*gap) ≤ 52441*(d*d) := by
    calc
      _ = 1000*gap*(1000*gap) := by grind
      _ ≤ 229*d*(229*d) := Nat.mul_le_mul radius radius
      _ = _ := by grind
  have scale : 1000000*(gap*gap) ≤ 52441*h :=
    Nat.le_trans square (Nat.mul_le_mul_left _ size)
  have a : 100*(delta*h) ≤ k*h := by
    rw [← Nat.mul_assoc]
    exact Nat.mul_le_mul_right _ drift
  have b : 100000000*(g*(gap*gap)) ≤ 5296541*(k*h) := by
    calc
      _ = (100*g)*(1000000*(gap*gap)) := by grind
      _ ≤ (101*k)*(52441*h) := Nat.mul_le_mul level scale
      _ = _ := by grind
  omega

#print axioms restoreBox
#print axioms common
#print axioms affine
#print axioms required
#print axioms linearBlind
#print axioms approximateBlind
#print axioms residual
#print axioms historyLeak
#print axioms drive
#print axioms unitCircle
#print axioms inverse
#print axioms rotationEnergy
#print axioms exactError
#print axioms endpoint
#print axioms budget
#print axioms cascade
end Pump
