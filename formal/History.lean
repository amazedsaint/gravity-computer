import Std
/- Finite statements for the two-output history model. H always denotes
   amplitudes or weights in the modal description, not an ADM mass. -/
namespace History
def nand (a b : Bool) : Bool := !(a && b)

-- The history alone needs three values given the common NAND one.
def store (a b : Bool) : Fin 3 :=
  if a then (if b then 0 else 2) else (if b then 1 else 0)
def decode (o : Bool) (g : Fin 3) : Bool × Bool :=
  if !o then (true,true) else (g.val == 2, g.val == 1)
theorem recover (a b : Bool) : decode (nand a b) (store a b) = (a,b) := by
  cases a <;> cases b <;> decide +kernel
theorem collision (f : Bool → Bool → Bool) :
    f false false = f false true ∨ f false false = f true false ∨
    f false true = f true false := by
  cases f false false <;> cases f false true <;> cases f true false <;> decide +kernel

def occ (bit rail : Bool) : Nat := if rail == bit then 1 else 0
theorem productRule (a b : Bool) :
    let x := occ a true * occ b true
    (x, 1-x) = (occ (nand a b) false, occ (nand a b) true) := by
  cases a <;> cases b <;> decide +kernel

-- For squared amplitudes p,q on active rails, r,s on dark rails.
-- Integers represent the rational case after clearing common denominators.
def weight (a b : Bool) (p q r s : Nat) (o : Bool) : Nat :=
  (if nand a b == o then p*q else 0) +
  (if nand (!a) b == o then r*q else 0) +
  (if nand a (!b) == o then p*s else 0) +
  (if nand (!a) (!b) == o then r*s else 0)

theorem rails (a b : Bool) (p q r s : Nat) :
    p*q ≤ weight a b p q r s (nand a b) ∧
    weight a b p q r s (!(nand a b)) ≤ r*q+p*s+r*s := by
  cases a <;> cases b <;> simp [weight,nand] <;> omega

theorem mixedBound (p q r s : Nat) (a : 324*r ≤ p) (b : 324*s ≤ q) :
    160*(r*q+p*s+r*s) ≤ p*q := by
  have u : 324*(r*q) ≤ p*q := by
    rw [← Nat.mul_assoc]
    exact Nat.mul_le_mul_right q a
  have v : 324*(p*s) ≤ p*q := by
    rw [Nat.mul_left_comm]
    exact Nat.mul_le_mul_left p b
  have w : 104976*(r*s) ≤ p*q := by
    have e : 104976*(r*s) = (324*r)*(324*s) := by grind
    rw [e]
    exact Nat.mul_le_mul a b
  omega

theorem railMargin (a b : Bool) (p q r s : Nat)
    (f : 324*r ≤ p) (g : 324*s ≤ q) :
    160*weight a b p q r s (!(nand a b)) ≤ weight a b p q r s (nand a b) := by
  have h := rails a b p q r s
  have j := mixedBound p q r s f g
  omega

theorem ratioClosure (c w : Nat) (leak : 160*w ≤ c) :
    324*(w*w) ≤ c*c := by
  have h : 25600*(w*w) ≤ c*c := by
    have e : 25600*(w*w) = (160*w)*(160*w) := by grind
    rw [e]
    exact Nat.mul_le_mul leak leak
  omega

-- Generic, finite trees. Each gate returns two separate reports. The common
-- interface relation can describe analog tolerances, not just a decoded bit.
inductive Tree (α : Type) where
  | leaf (x : α)
  | gate (l r : Tree α) (side : Bool)
def eval {α : Type} (gate : α → α → Bool → α) : Tree α → α
  | .leaf x => x
  | .gate l r side => gate (eval gate l) (eval gate r) side
def mapTree {α : Type} (digit : α → Bool) : Tree α → Tree Bool
  | .leaf x => .leaf (digit x)
  | .gate l r side => .gate (mapTree digit l) (mapTree digit r) side
theorem cascade {α : Type} (gate : α → α → Bool → α)
    (R : α → Bool → Prop) (digit : α → Bool) (good : ∀ x, R x (digit x))
    (step : ∀ x y a b port, R x a → R y b → R (gate x y port) (nand a b))
    (t : Tree α) :
    R (eval gate t) (eval (fun a b _ => nand a b) (mapTree digit t)) := by
  induction t with
  | leaf x => exact good x
  | gate l r side ih ik => exact step _ _ _ _ side ih ik

section
variable {R : Type} [Lean.Grind.CommRing R]
theorem products (a b c d : R) :
    (a+b)*(c+d)-b*d=a*c+a*d+b*c := by grind
theorem scaling (r a b c d : R) :
    ((r*a)^2+(r*b)^2)*((r*c)^2+(r*d)^2)-(r*b)^2*(r*d)^2 =
    r^4*((a^2+b^2)*(c^2+d^2)-b^2*d^2) := by grind
theorem radialBalance (x y e x' y' t : R) (h : t*e = x*x'+y*y') :
    -2*t*e + 2*x*x' + 2*y*y' = 0 := by grind
theorem historyBudget (k e r : R) (h : k*(1-r^2)*e=2) :
    k*(r^2*e)+2=k*e := by grind
theorem recoverScaled (x y a b u : R)
    (h : a*x=b*y) (k : u*a=1) (j : a=b) : x=y := by
  have hh := congrArg (fun t => u*t) h
  grind
theorem radialRotation (x y xd yd t : R) (hf : xd = -x*t) (hg : yd = -y*t) :
    x*yd-y*xd=0 := by grind
theorem geometricStep (k n s : R) (h : (k-2)*s=2*(1-n)) :
    (k-2)*(k*s+2*n)=2*(k-2*n) := by grind
theorem leakageError (a b : R) (h : a^2+b^2=1) :
    (1-a)^2+b^2=2*(1-a) := by grind
theorem trine (a b c : R) :
    (a-b)^2+(a-c)^2+(b-c)^2+(a+b+c)^2=3*(a^2+b^2+c^2) := by grind
end
theorem restorationNumbers :
    324*5^2=90^2 ∧ 160*649 < 324^2 ∧
    160^2*63^2>10000^2 ∧ 4*162>200 ∧
    160^2*99 > 10000 ∧ 20 < 160 := by decide +kernel
theorem fixedNoise (n : Nat) (h : 16*8^n < 21*1000000) : n ≤ 6 := by
  by_cases ht : n ≤ 6
  · exact ht
  · have hl : 7 ≤ n := by omega
    have hh : (8:Nat)^7 ≤ 8^n := Nat.pow_le_pow_right (by decide) hl
    omega
#print axioms recover
#print axioms collision
#print axioms productRule
#print axioms rails
#print axioms mixedBound
#print axioms railMargin
#print axioms ratioClosure
#print axioms cascade
#print axioms products
#print axioms scaling
#print axioms radialBalance
#print axioms historyBudget
#print axioms recoverScaled
#print axioms radialRotation
#print axioms geometricStep
#print axioms leakageError
#print axioms trine
#print axioms restorationNumbers
#print axioms fixedNoise
end History
