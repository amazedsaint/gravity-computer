import Std
/- Finite consequences of assumptions on fields, probes and fluxes.
   Euclidean tensor calculus, the Einstein evolution and the Bondi
   hypotheses are not inferred from these algebraic statements. -/
namespace Localized

section
variable {R : Type} [Lean.Grind.CommRing R]

-- Pointwise density of two disjoint signed pulses.
theorem disjoint (x y a b : R) (hx : x*y=0) (ha : a^2=1) (hb : b^2=1) :
    (a*x+b*y)^2 = x^2+y^2 := by grind

-- The cubic TT symbol v cross xi is orthogonal to v.
theorem crossDot (x y z a b c : R) :
    x*(y*c-z*b)+y*(z*a-x*c)+z*(x*b-y*a) = 0 := by grind

theorem transverse (a b c x y z i j k : R)
    (u : a*x+b*y+c*z=0) (v : a*i+b*j+c*k=0) :
    a*(x*i+i*x) + b*(y*i+j*x) + c*(z*i+k*x) = 0 := by grind

-- A field containing only independent one-input responses and a common
-- offset has zero mixed finite difference, for any output component.
theorem affine (p a b c d : R) :
    (p+a+c) - (p+a+d) - (p+b+c) + (p+b+d) = 0 := by grind

def row (p a b t x y : R) : R := p + a*x + b*y + t*x*y

theorem isolate (p a b t : R) :
    row p a b t 1 1 - row p a b t 1 (-1) -
    row p a b t (-1) 1 + row p a b t (-1) (-1) = 4*t := by
  unfold row
  grind

-- Pairing a cubic derivative of f with a quadratic jet gives zero if
-- the zeroth, first and second signed moments vanish. Finite sum analogue.
theorem vanishMoments (x y z w a b c d m n p : R)
    (h0 : a+b+c+d=0) (h1 : a*x+b*y+c*z+d*w=0)
    (h2 : a*x^2+b*y^2+c*z^2+d*w^2=0) :
    a*(m+n*x+p*x^2)+b*(m+n*y+p*y^2)+
    c*(m+n*z+p*z^2)+d*(m+n*w+p*w^2)=0 := by
  have g := congrArg (fun s => m*s) h0
  have j := congrArg (fun s => n*s) h1
  have k := congrArg (fun s => p*s) h2
  grind

-- The cubic cutoff in x=(3+t)/5.
theorem integrand (t : R) :
    (16-6*t-t^2)^2*(1-2*t)^2 =
    4*t^6+44*t^5-31*t^4-772*t^3+1796*t^2-1216*t+256 := by grind

theorem probeScale (k x y : R) (pairing : k^5*x=y) :
    k^4*(k*x)=y := by grind
end

-- Sign coding uses +A for bit zero and -A for bit one.
def target (a b : Bool) (A : Int) := if a && b then A else -A
def sgn (a : Bool) : Int := if a then -1 else 1

theorem walsh (a b : Bool) (A : Int) :
    2 * target a b A = A * (-1-sgn a-sgn b+sgn a*sgn b) := by
  cases a <;> cases b <;> simp [target, sgn] <;> omega

-- For actual outputs x,y,z,w with common amplitude target A and max
-- error e, the sign and size of the required mixed response are fixed.
theorem required (x y z w A e : Int)
    (h0 : x ≤ -A+e) (h1 : -A-e ≤ y)
    (h2 : -A-e ≤ z) (h3 : A-e ≤ w)
    (k0 : -A-e ≤ x) (k1 : y ≤ -A+e)
    (k2 : z ≤ -A+e) (k3 : w ≤ A+e) :
    2*A-4*e ≤ x-y-z+w ∧ x-y-z+w ≤ 2*A+4*e := by omega

theorem weakLimit (x y z w A e b : Int)
    (need : 2*A-4*e ≤ x-y-z+w) (actual : x-y-z+w ≤ 4*b) :
    A ≤ 2*(e+b) := by omega

-- If the symmetry maps the 01 trace to minus the 10 trace, both of
-- which should give -A, the error is at least the entire amplitude.
theorem oddProbe (x y A e : Int) (flip : x = -y)
    (xok : x ≤ -A+e) (yok : y ≤ -A+e) : A ≤ e := by omega

-- An arbitrary isometric action on two closed ports preserves distances.
-- Pairs 00,01 have the same target. Pairs 11,10 have different targets.
theorem closedPorts (same different gap e : Nat)
    (iso : same = different) (x : same ≤ e+e)
    (y : gap ≤ e+different+e) : gap ≤ 4*e := by omega

theorem maxima :
    100*4*16^16 < 9*17^17 ∧
    10000*64*3^3*14^14 < 256*17^17 ∧
    4*(30+16)^2 < 100^2 := by decide +kernel

theorem uniqueFixed (gap : Nat) (contraction : 16*gap ≤ 7*gap) :
    gap = 0 := by omega

-- Antiderivative integral times 420, followed by the factor 18/5.
theorem cutoffIntegral :
    18*(4*60+44*70-31*84-772*105+1796*140-1216*210+256*420 : Int)*175
    =34884*420*5 := by decide +kernel

theorem dark (h c t : Nat) (bound : 175*h*h ≤ 17442*t*c) (zero : c=0) :
    h=0 := by
  subst c
  by_cases h0 : h = 0
  · exact h0
  have hp : 0 < h := Nat.pos_of_ne_zero h0
  have gt : 0 < 175*h*h := Nat.mul_pos (Nat.mul_pos (by decide) hp) hp
  rw [Nat.mul_zero] at bound
  omega

-- h=7/4 in the scaled bound, c is the product of duration and
-- collar energy in units of 1/den. A zero collar is infeasible.
theorem collarCost (den c : Nat) (bound : 175*7^2*den ≤ 17442*4^2*c) :
    8575*den ≤ 279072*c := by omega

#print axioms disjoint
#print axioms crossDot
#print axioms transverse
#print axioms affine
#print axioms isolate
#print axioms vanishMoments
#print axioms integrand
#print axioms probeScale
#print axioms walsh
#print axioms required
#print axioms weakLimit
#print axioms oddProbe
#print axioms closedPorts
#print axioms maxima
#print axioms uniqueFixed
#print axioms cutoffIntegral
#print axioms dark
#print axioms collarCost
end Localized
