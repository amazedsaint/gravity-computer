import Std

/- Algebra at the embedded scalar stage. Ignore final masks. The outgoing
   expression is multiplied by three to avoid any division assumptions. -/
namespace Arms

section
variable {R : Type} [Lean.Grind.CommRing R]

def gate (c : R → R) (a b d e : R) := a*b*c (d*e)
def emit (c : R → R) (a : R) := gate c a a a a
def mix (c : R → R) (u v w : R) := emit c w - gate c u v w w
def restore3 (c : R → R) (h : R) := 4*emit c h - emit c (emit c h)
def circuit3 (c : R → R) (x y r : R) :=
  restore3 c (mix c (emit c x) (emit c y) (emit c r))

variable (c : R → R) (cm : ∀ a b, c (a*b) = c a * c b)
  (ci : ∀ a, c (c a) = a) (cs : ∀ a b, c (a-b) = c a - c b)
include cm

theorem fourth (a : R) : emit c a = (a*c a)^2 := by
  unfold emit gate
  rw [cm]
  grind

theorem mixed (u v w : R) : mix c u v w = (c w)^2*(w^2-u*v) := by
  unfold mix emit gate
  rw [cm]
  grind

include ci

theorem realEmission (a : R) : c (emit c a) = emit c a := by
  unfold emit gate
  rw [cm, ci]
  grind

theorem aligned (x y r : R) :
    mix c (emit c x) (emit c y) (emit c r) =
    (emit c r)^4 - emit c x * emit c y * (emit c r)^2 := by
  rw [mixed c cm, realEmission c cm ci]
  grind

theorem restorer (h : R) : restore3 c h = 4*emit c h - (emit c h)^4 := by
  unfold restore3
  rw [fourth c cm (emit c h), realEmission c cm ci h]
  grind

theorem compiled (x y r : R) :
    let u := (x*c x)^2
    let v := (y*c y)^2
    let w := (r*c r)^2
    circuit3 c x y r = restore3 c (w^4-u*v*w^2) := by
  dsimp [circuit3]
  rw [aligned c cm ci]
  simp only [fourth c cm]

-- A unit phase z with real part 1/2 in a single terminal of the first
-- data quartet flips the fully occupied case, even with lossless paths.
include cs
theorem phaseFailure (c1 : c 1 = 1) (z : R) (hz : z*c z = 1)
    (phase : z+c z = 1) :
    restore3 c (mix c (gate c z 1 1 1) (emit c 1) (emit c 1)) = 3 := by
  have e : emit c 1 = 1 := by rw [fourth c cm, c1]; grind
  have g : gate c z 1 1 1 = z := by unfold gate; grind
  have m : mix c z 1 1 = 1-z := by rw [mixed c cm, c1]; grind
  have q : (1-z)*(1-c z) = 1 := by grind
  rw [restorer c cm ci, e, g, m, fourth c cm, cs, c1, q]
  grind
end

-- Each pair denotes summands traversing one or two layers.
def wires (m : Nat) := [(8,1),(8,1),(4,1),(8*m,2),(8*m,1)]
def count (m : Nat) := ((wires m).map Prod.fst).sum
def visits (m : Nat) := ((wires m).map fun p => p.1*(2*p.2-1)).sum

theorem forkCount (m : Nat) : 3*count m = 60+48*m := by
  simp [count,wires]
  omega

theorem forkFront (m : Nat) : 3*visits m = 60+96*m := by
  simp [visits,wires]
  omega

-- Rational majorants for independent coefficient errors. The reduction
-- of the complex error boxes to these expressions is in docs/Arms.md.
-- Amplitudes have denominator 1000, path factors denominator 2500.
def base : Nat := 1000^16
def emptyD := base * 2500^5
def emptyN :=
  1001^8*(1040^8+1001^8-2*1000^8)*2500^5 +
    (2501^5-2500^5)*(1001^16+1040^8*1001^8)
def activeN := 1001^16+40^4*1040^4*1001^8
def miss (z : Nat) := 3*base^16+z^16-4*z^4*base^12
def extra :=
  4*(2501^21-2500^21)*activeN^4*base^12*2500^64 +
    (2501^85-2500^85)*activeN^16

theorem emptyLimit :
    100000*2501*(4*emptyN^4*emptyD^12*2500^4 + 2501^4*emptyN^16) <
      2913*3*2500^5*emptyD^16 := by decide

theorem activeLimit :
    base < activeN ∧ activeN < 2*base ∧
    1000*(miss activeN*2500^85+extra) < 36*3*base^16*2500^85 ∧
    1000*(miss (2*base-activeN)*2500^85+extra) < 36*3*base^16*2500^85 := by decide

#print axioms fourth
#print axioms mixed
#print axioms realEmission
#print axioms aligned
#print axioms restorer
#print axioms compiled
#print axioms phaseFailure
#print axioms forkCount
#print axioms forkFront
#print axioms emptyLimit
#print axioms activeLimit
end Arms
