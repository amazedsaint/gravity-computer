import Std

namespace Balanced
variable {R : Type} [Lean.Grind.CommRing R]

-- Four equal tips at opposite points and quarter turns.
theorem moments (x y : R) :
    x + y + (-x) + (-y) = 0 ∧
    x*y + y*(-x) + (-x)*(-y) + (-y)*x = 0 ∧
    x^2+y^2+(-x)^2+(-y)^2=2*(x^2+y^2) := by
  constructor
  · grind
  constructor <;> grind

-- Isolate the part odd under the two independent contrast reversals.
theorem contrast (base a b c : R) :
    (base+a+b+c)-(base-a+b-c)-(base+a-b-c)+(base-a-b+c)=4*c := by grind

-- Tail polynomial at geometric ratio 4/5.
def tail (n : R) := 5*n^2+40*n+180
theorem step (n : R) : 5*tail n-4*tail (n+1)=5*n^2 := by
  unfold tail
  grind

def nand (a b : Bool) := !(a && b)
theorem loaded (a b : Bool) :
    let p := nand a b
    let u := nand a p
    let v := nand p b
    let left := nand a u
    let right := nand v b
    let x := nand u v
    let l := nand true left
    let s := left && x
    let t := x && right
    let h := nand right true
    l=h ∧ s=t ∧ s.toNat+2*l.toNat=a.toNat+b.toNat := by
  cases a <;> cases b <;> decide

-- Twelvefold sum kills a nontrivial twelfth root.
theorem twelfth (x : R) :
    (1-x)*(1+x+x^2+x^3+x^4+x^5+x^6+x^7+x^8+x^9+x^10+x^11)=1-x^12 := by grind

theorem budget :
    (21*121*(10000+1+5900) : Nat) < 41*1000000 := by decide

#print axioms moments
#print axioms contrast
#print axioms step
#print axioms loaded
#print axioms twelfth
#print axioms budget
end Balanced
