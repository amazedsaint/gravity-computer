import Std

/- Power counting from Cc3.2 in Vacuum I. The algebra is conditional on the
   stated transport laws. Coupling constants and ray existence are separate. -/
namespace Bridge

section
variable {R : Type} [Lean.Grind.CommRing R] [LE R] [LT R]
    [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R]

-- Gain is shrinking minus diffraction and overlap. Dropping upper
-- limits on the length and the rate only strengthens the obstruction.
def Legal (Λ i t rate g : R) : Prop :=
  1 ≤ Λ ∧ Λ ≤ rate ∧ 0 ≤ g ∧ 2*g ≤ t ∧ g = t-(rate*t-1)-2*i

theorem single (Λ i t rate g : R) (h : Legal Λ i t rate g) :
    (2*Λ-1)*g ≤ 1-2*i := by
  obtain ⟨lo,hi,zero,budget,identity⟩ := h
  have ht : 0 ≤ t := by grind
  have p := Lean.Grind.OrderedRing.mul_nonneg (show 0 ≤ rate-Λ by grind) ht
  have q := Lean.Grind.OrderedRing.mul_nonneg (show 0 ≤ Λ-1 by grind)
    (show 0 ≤ t-2*g by grind)
  grind

-- A chain may have distinct rates, gain allocations and transit times.
inductive Chain (Λ i : R) : R → R → R → Prop where
  | empty : Chain Λ i 0 0 0
  | more {n T G t rate g : R} : Chain Λ i n T G → Legal Λ i t rate g →
      Chain Λ i (n+1) (T+t) (G+g)

theorem budget {Λ i n T G : R} (p : Chain Λ i n T G) :
    (2*Λ-1)*G ≤ n*(1-2*i) ∧ 2*G ≤ T := by
  induction p with
  | empty => grind
  | more tail step ih =>
    have limit := single _ _ _ _ _ step
    have := step.2.2.2.1
    grind

-- Only the terminal chain can supply the drop when the front has gain zero.
theorem privateChain {Λ i n T G a : R} (p : Chain Λ i n T G)
    (restored : 4*a+2-2*i-G = a) :
    (2*Λ-1)*(3*a+2-2*i) ≤ n*(1-2*i) ∧ 2*(3*a+2-2*i) ≤ T := by
  have eq : 3*a+2-2*i = G := by grind
  rw [eq]
  exact budget p

-- Cc2.1 entails 1/Λ < δ = α/5 < 10^(-26)/5.
-- Thus 2Λ > 10^27. Fractions are cleared in the conclusion.
theorem hierarchy {Λ i n T G a S α L P N : R} (p : Chain Λ i n T G)
    (restored : 4*a+2-2*i-G = a) (logic : 250*a = 61*S)
    (scale : 0 ≤ S) (width : 0 ≤ i) (small : 2*i < 1)
    (pos : 0 < Λ) (margin : 10^26*α < 1) (separated : 5 < Λ*α)
    (period : 1000 < P) (cycles : 1 ≤ N) (window : N*P*Λ ≤ 10*L) :
    10^27 < 2*Λ ∧ 5*10^28 < L ∧ (10^27-1)*(183*S+500) < 250*n := by
  have scaleGap := Lean.Grind.OrderedRing.mul_pos pos
    (show 0 < 1-10^26*α by grind)
  have large : 10^27 < 2*Λ := by grind
  have reserve := Lean.Grind.OrderedRing.mul_nonneg
    (show 0 ≤ N-1 by grind) (show 0 ≤ P by grind)
  have minimum := Lean.Grind.OrderedRing.mul_pos
    (show 0 < N*P-1000 by grind) pos
  refine ⟨large, ?_, ?_⟩
  · grind
  have bound := (privateChain p restored).1
  have strict := Lean.Grind.OrderedRing.mul_pos
    (show 0 < 2*Λ-10^27 by grind) (show 0 < 3*a+2-2*i by grind)
  have correction := Lean.Grind.OrderedRing.mul_nonneg width
    (show 0 ≤ 3*a+1 by grind)
  apply Classical.byContradiction
  intro failed
  have opp := Lean.Grind.OrderedRing.mul_nonneg
    (show 0 ≤ (10^27-1)*(3*a+2)-n by grind)
    (show 0 ≤ 1-2*i by grind)
  grind

end

section
variable {R : Type} [Lean.Grind.CommRing R]

theorem scheduling {i n t g a S rate₀ rate₁ : R}
    (front : t*rate₀ = 1+t-2*i)
    (chain : t*rate₁ = 1+t-g-2*i)
    (reach : n*g = 3*a+2-2*i)
    (timing : n*t = 2*S) :
    t-(rate₀*t-1)-2*i = 0 ∧
    4*a+2-2*i-n*(t-(rate₁*t-1)-2*i) = a ∧
    (n+n)*t = 4*S ∧ (3*n+n)*t = 8*S := by grind

end

-- Four parallel arms on each of two destination gates.
theorem twoDestinations (n m : Nat) :
    8*n = 2*(4*n) ∧
    8*n+4*n+4*n+2*(4*n) = 24*n ∧
    8*n+8*n+4*n+8*m*(3*n)+8*m*n = (20+32*m)*n := by grind

-- Equal integer steps give the same elapsed cycles on the bypass
-- and the two paths through the final quartic gate.
theorem bypass (n cycles : Nat) :
    (3*n+n)*cycles = (n+n)*cycles + (n+n)*cycles := by grind

-- Amplitudes in millionths. The minimum chain count is tight for the
-- rounded-up lower bound, irrespective of the narrower construction.
theorem countBound :
    146066*999998 < 199*733999998 ∧
    199*733999998 ≤ 146067*999998 := by decide

-- Time in units 1/125. Both rates in billionths, iota = 1/1000000,
-- g in units 1/(125*10^9). Check diffraction, matching and clock.
theorem fixture :
    100000000000 ≤ 125632750001 ∧ 125632750001 ≤ 125999750000 ∧
    125999750000 ≤ 200000000000 ∧
    125999750000 + 250000 = 126000000000 ∧
    125632750001 + 250000 + 366999999 = 126000000000 ∧
    2*366999999 ≤ 1000000000 ∧
    250000*366999999*1000000 = 733999998*125*1000000000 ∧
    160000*125 = 20000000 ∧
    (250000+250000)*160000 = 4*1000*20000000 := by decide

#print axioms single
#print axioms budget
#print axioms privateChain
#print axioms hierarchy
#print axioms scheduling
#print axioms twoDestinations
#print axioms bypass
#print axioms countBound
#print axioms fixture

end Bridge
