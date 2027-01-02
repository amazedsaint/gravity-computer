import Std

namespace Carry
structure Row where
  a : Bool
  b : Bool
  c : Bool
  d : Bool
  e : Bool
  f : Bool
  g : Bool
  h : Bool
  i : Bool

def nand (x y : Bool) := !(x && y)

-- Each line reads the preceding row simultaneously. Both guards are true.
def cell (p x y : Bool) : Row :=
  let r : Row := ⟨p,true,true,true,x,true,true,true,y⟩
  let r : Row := ⟨r.a, nand r.a r.c, r.c, r.d, r.e, nand r.e r.g, r.g, r.g && r.i, r.i⟩
  let r : Row := ⟨nand true r.b, r.b, r.b && r.d, r.d, r.d && r.f, r.f, nand r.f r.h, r.h, r.h && true⟩
  let r : Row := ⟨r.a, nand r.a r.c, r.c, r.c && r.e, r.e, nand r.e r.g, r.g, nand r.g r.i, r.i⟩
  let r : Row := ⟨nand true r.b, r.b, r.c, r.d, nand r.d r.f, r.f, r.f && r.h, r.h, r.i⟩
  let r : Row := ⟨r.a, nand r.a r.c, r.c, nand r.c r.e, r.e, nand r.e r.g, r.g, r.g && r.i, r.i⟩
  let r : Row := ⟨true && r.b, r.b, r.b && r.d, r.d, r.d && r.f, r.f, nand r.f r.h, r.h, r.i⟩
  let r : Row := ⟨r.a, r.a && r.c, r.c, nand r.c r.e, r.e, r.f, r.g, r.g && r.i, r.i⟩
  let r : Row := ⟨true && r.b, r.b, nand r.b r.d, r.d, nand r.d r.f, r.f, r.g, r.h, r.i⟩
  let r : Row := ⟨r.a, nand r.a r.c, r.c, r.c && r.e, r.e, r.e && r.g, r.g, nand r.g r.i, r.i⟩
  let r : Row := ⟨true && r.b, r.b, r.c, r.d, nand r.d r.f, r.f, r.f && r.h, r.h, nand r.h true⟩
  let r : Row := ⟨r.a, r.b, r.c, nand r.c r.e, r.e, r.e && r.g, r.g, r.h, r.h && true⟩
  let r : Row := ⟨r.a, r.a && r.c, r.c, r.d, nand r.d r.f, r.f, nand r.f r.h, r.h, r.i⟩
  let r : Row := ⟨r.a, r.b, nand r.b r.d, r.d, r.e, r.e && r.g, r.g, r.g && r.i, r.i⟩
  let r : Row := ⟨r.a, nand r.a r.c, r.c, r.d, r.e, r.f, r.f && r.h, r.h, nand r.h true⟩
  let r : Row := ⟨r.a, r.b, r.c, r.d, r.e, r.e && r.g, r.g, nand r.g r.i, r.i⟩
  let r : Row := ⟨true && r.b, r.b, r.c, r.d, r.e, r.f, nand r.f r.h, r.h, r.i⟩
  r

def kept (r : Row) : Bool × Bool × Bool × Bool × Bool × Bool × Bool × Bool := (r.a,r.b,r.c,r.d,r.e,r.f,r.g,r.h)

theorem tile (p x y : Bool) :
    let r := cell p x y
    r.h = true ∧ r.a = r.b ∧ r.g = r.i ∧
    r.a.toNat + 2*r.i.toNat = p.toNat+x.toNat+y.toNat := by
  cases p <;> cases x <;> cases y <;> decide

set_option synthInstance.maxSize 512 in
set_option maxHeartbeats 2000000 in
theorem history (p x y q u v : Bool) :
    kept (cell p x y) = kept (cell q u v) → p=q ∧ x=u ∧ y=v := by
  cases p <;> cases x <;> cases y <;> cases q <;> cases u <;> cases v <;> decide

abbrev Word := List (Bool × Bool)
def operands : Word → Nat
  | [] => 0
  | (x,y)::w => x.toNat+y.toNat + 2 * operands w

def result (p : Bool) : Word → Nat
  | [] => p.toNat
  | (x,y)::w =>
    let r := cell p x y
    r.a.toNat + 2 * result r.i w

theorem ripple (p : Bool) (w : Word) : result p w = p.toNat + operands w := by
  induction w generalizing p with
  | nil => simp [result,operands]
  | cons a w ih =>
    rcases a with ⟨x,y⟩
    have h := (tile p x y).2.2.2
    simp only [result,operands,ih]
    omega

def log (p : Bool) : Word → List (Bool × Bool × Bool × Bool × Bool × Bool × Bool × Bool)
  | [] => []
  | (x,y)::w => kept (cell p x y) :: log (cell p x y).i w

theorem recover (p q : Bool) (a b : Word) (h : log p a = log q b) : a = b := by
  induction a generalizing b p q with
  | nil => cases b <;> simp [log] at *
  | cons pair w ih =>
    rcases pair with ⟨x,y⟩
    cases b with
    | nil => simp [log] at h
    | cons pair z =>
      rcases pair with ⟨u,v⟩
      simp only [log, List.cons.injEq] at h
      have e := history _ _ _ _ _ _ h.1
      rw [e.2.1,e.2.2,ih _ _ _ h.2]

variable {R : Type} [Lean.Grind.CommRing R]
-- Finite reflected-wave train, with z the round-trip delay.
theorem echoes (z s a : R) (h : (1+z)*s = 1-a) :
    (1+z)*(s+a) = 1-(-z)*a := by grind

#print axioms tile
#print axioms history
#print axioms ripple
#print axioms recover
#print axioms echoes
end Carry
