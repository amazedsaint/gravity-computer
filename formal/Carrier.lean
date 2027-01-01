import Std

/- Frequency bookkeeping in one stationary frame at t=1/2. The four legs
   have positive carrier magnitudes x, x, y, y. Their signs in the mixed
   interaction are +,+,-,-. The path hypothesis preserves frequency. -/
namespace Carrier

section
variable {R : Type} [Lean.Grind.CommRing R]

theorem rates (w x y : R) (shape : 8*y = 5*x) (mix : w = x+x-y-y) :
    6*x = 8*w ∧ 6*y = 5*w := by grind

variable [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R]

theorem separated (w x y : R) (h : 0 < w) (a : 6*x = 8*w) (b : 6*y = 5*w) :
    y < w ∧ w < x := by grind

theorem finite [Max R] [Std.LawfulOrderMax R] (pool : List R)
    (occupied : pool ≠ []) (pos : ∀ w ∈ pool, 0 < w)
    (closed : ∀ w ∈ pool, ∃ x ∈ pool, 6*x = 8*w) : False := by
  cases e : pool.max? with
  | none => exact occupied (List.max?_eq_none_iff.mp e)
  | some w =>
    obtain ⟨hw, top⟩ := List.max?_eq_some_iff.mp e
    obtain ⟨x,hx,rate⟩ := closed w hw
    have := pos w hw
    have h := top x hx
    grind

end

-- Look backwards through i high-frequency and j low-frequency slots.
-- Each carrier relative to the target is given by a pair of integers.
def n (i j : Nat) := 8^i*5^j
def d (i j : Nat) := 6^(i+j)

theorem high (i j : Nat) : n (i+1) j = 8*n i j ∧ d (i+1) j = 6*d i j := by
  unfold n d
  rw [show i+1+j = i+j+1 by omega, Nat.pow_succ, Nat.pow_succ]
  grind

theorem low (i j : Nat) : n i (j+1) = 5*n i j ∧ d i (j+1) = 6*d i j := by
  unfold n d
  rw [← Nat.add_assoc, Nat.pow_succ, Nat.pow_succ]
  grind

theorem indivisible (i j : Nat) : n i j % 3 ≠ 0 := by
  induction i with
  | zero =>
    induction j with
    | zero => decide
    | succ j ih => rw [(low 0 j).1]; omega
  | succ i ih => rw [(high i j).1]; omega

theorem depth (i j k l : Nat) (same : n i j * d k l = n k l * d i j) :
    i+j ≤ k+l := by
  apply Classical.byContradiction
  intro h
  let r := i+j-(k+l)-1
  have hr : i+j = k+l+(r+1) := by unfold r; omega
  unfold d at same
  rw [hr, Nat.pow_add 6 (k+l) (r+1)] at same
  have h' : n i j = n k l * (6^(r+1)) := by
    apply Nat.mul_right_cancel (show 0 < 6^(k+l) by exact Nat.pow_pos (by decide))
    rw [same, Nat.mul_assoc, Nat.mul_comm (6^(r+1))]
  have ne := indivisible i j
  rw [h',Nat.pow_succ,← Nat.mul_assoc] at ne
  omega

theorem parity (i j l : Nat) : n (i+1) j ≠ n 0 l := by
  have odd : 5^l%2 = 1 := by rw [Nat.pow_mod]; simp
  rw [(high i j).1]
  simp only [n,Nat.pow_zero,Nat.one_mul]
  omega

theorem distinguish (i j k l : Nat) (same : n i j * d k l = n k l * d i j) :
    i = k ∧ j = l := by
  have a := depth i j k l same
  have b := depth k l i j same.symm
  have dep : i+j=k+l := by omega
  have den : d i j = d k l := by unfold d; rw [dep]
  rw [den] at same
  have e := Nat.mul_right_cancel (show 0 < d k l from Nat.pow_pos (by decide)) same
  suffices i = k by omega
  clear a b den same dep
  induction i generalizing k with
  | zero =>
    cases k with
    | zero => rfl
    | succ k => exact (parity k l j e.symm).elim
  | succ i ih =>
    cases k with
    | zero => exact (parity i j l e).elim
    | succ k =>
      rw [(high i j).1,(high k l).1] at e
      exact congrArg Nat.succ (ih k (Nat.mul_left_cancel (by decide) e))

theorem noCycle (i j : Nat) (walk : 0 < i+j) : n i j ≠ d i j := by
  intro h
  have a := distinguish i j 0 0 (by rw [h]; simp [n,d])
  omega

theorem span (m : Nat) :
    n m 0 * d 0 m * 5^m = n 0 m * d m 0 * 8^m := by
  simp [n,d]
  grind

-- (8/5)^m >= 1+3m/5, so the extremal ratio cannot stay bounded.
theorem growth (m : Nat) : (5+3*m)*5^m ≤ 5*8^m := by
  induction m with
  | zero => decide
  | succ m ih =>
    rw [Nat.pow_succ,Nat.pow_succ]
    have a := Nat.mul_le_mul_left 8 ih
    have b : 0 ≤ m*5^m := Nat.zero_le _
    grind

#print axioms rates
#print axioms separated
#print axioms finite
#print axioms high
#print axioms low
#print axioms indivisible
#print axioms depth
#print axioms parity
#print axioms distinguish
#print axioms noCycle
#print axioms span
#print axioms growth
end Carrier
