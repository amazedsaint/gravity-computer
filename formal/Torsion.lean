import Std

namespace Torsion
variable {R : Type} [Lean.Grind.CommRing R]

-- Squared Euclidean distance in units of the line pitch.
theorem distance (d a s c t h : R) (l : s^2+c^2=1) (r : t^2+h^2=1) :
    (d+a*(t-s))^2+(a*(h-c))^2 =
    d^2+2*d*a*(t-s)+2*a^2*(1-s*t-c*h) := by
  have := congrArg (fun z => a^2*z) l
  have := congrArg (fun z => a^2*z) r
  grind

theorem torque (x a u v s c : R) :
    (a*c)*(x+a*(u-s))-(a*s)*(a*(v-c)) =
    a*c*x+a^2*(u*c-v*s) := by grind

theorem plates (v p z : R) :
    p*((v*(1+z))^2-(v*(1-z))^2)=4*p*v^2*z := by grind

-- All weights in thousandths of one bias unit.
theorem margin (link far residual noise read tail : Int)
    (a : link ≤ 29) (b : far ≤ 256) (c : residual ≤ 65)
    (d : noise ≤ 150) (e : read ≤ 40) (f : tail ≤ 6) :
    440 < 1000-link-far-residual-noise-read-tail := by omega

def nand (a b : Bool) : Bool := !(a && b)
def mix (a b : Bool) : Bool :=
  let n := nand a b
  nand (nand a n) (nand n b)

theorem exchange (a b : Bool) :
    let x := mix a b
    (mix a x, mix x b) = (b,a) := by
  cases a <;> cases b <;> decide

theorem sign (a b : Bool) :
    let x : Int := if a then 1 else -1
    let y : Int := if b then 1 else -1
    (if nand a b then (1:Int) else -1)*(1-x-y) ≥ 1 := by
  cases a <;> cases b <;> decide

theorem fullAdder (a b c : Bool) :
    let u := mix a b
    let sum := mix u c
    let carry := nand (nand a b) (nand u c)
    sum.toNat+2*carry.toNat=a.toNat+b.toNat+c.toNat := by
  cases a <;> cases b <;> cases c <;> decide

-- Absorption-front identity for target rest energy equal to beam energy.
theorem recoil (x : R) :
    (6-5*(x^2-1))+(x+2)*(x^2-3+2*(x-1)) =
      (x-1)^2*(x+1) := by grind

-- Determinant of the constant-force damped oscillator flow.
theorem flow (z c s : R) :
    (c+z*s)*(c-z*s)+s*s = c^2+(1-z^2)*s^2 := by grind

#print axioms flow
#print axioms distance
#print axioms torque
#print axioms plates
#print axioms margin
#print axioms exchange
#print axioms sign
#print axioms fullAdder
#print axioms recoil
end Torsion
