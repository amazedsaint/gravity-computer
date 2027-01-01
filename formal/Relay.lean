import Std

/- Rational comparisons in the normal-mask convolution argument.
   All decimals are cleared against powers of ten. The Fourier estimates
   and the passage from these pointwise bounds to integrals are analytic. -/
namespace Relay

-- Half-line mass bounds for 2m >= 64, N <= 2^m.
theorem moments :
    3 * (64*100:Nat)^64 < (105*63:Nat)^64 ∧
    3^3 * (64*10:Nat)^64 < (4*3*61:Nat)^64 ∧
    40 * 2^32 * (59:Nat)^64 < (90:Nat)^64 := by decide

-- For three input tracks, four complex arms apiece.
def B : Nat := 10000000
def A : Nat := B + 21

theorem active :
    1000000 * (A^16 + 21^4*A^12) < 1000035 * B^16 := by decide

theorem quiet :
    1000000 * (2*A^16) < 2000070 * B^16 := by decide

-- The derivative of the inner expression is at most 32*s^15.
-- The radial derivative of phi near 1 is at most 64*(1+d)^14*d.
theorem slopes :
    32*A^15 < 33*B^15 ∧
    64*10000*(1000035:Nat)^14*35 < 23*(1000000:Nat)^15 ∧
    16*10000*(70:Nat)^3 < 23*3*(1000000:Nat)^3 := by decide

-- Absolute monomial majorant on the ball of radius three.
def H : Nat := 2*3^16
theorem majorant :
    4*H^4+H^16 < 3*10^128 ∧
    256*(4*H^4+H^16) < 3*10^140 := by decide

-- At most 85 path factors per monomial. Divide their binomial
-- difference by gamma and use monotonicity up to gamma = 1/1000.
theorem distort :
    (1001:Nat)^85 < 1100*(1000:Nat)^84 ∧
    100*10^128*80000000*21000*10^9 < (10:Nat)^152 := by decide

-- The two-component vertex increases the absolute coefficient sum
-- by at most two per node. Its depth-four expansion has 85 nodes.
theorem vectorMajorant :
    65536+4*1296+4*(527+336)+256 < 2*(65536:Nat) ∧
    2^85*10^128 < (10:Nat)^154 ∧
    100*10^154*80000000*21000*10^9 < (10:Nat)^180 := by decide

section
variable {R : Type} [Lean.Grind.CommRing R] [LE R] [LT R]
    [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R]

-- All errors in the following comparison are in units of 10^(-12).
-- The two row remainders cover all points outside the core, and the
-- symmetric second difference of the kernel, respectively.
theorem margin (core tail smear paths other final : R)
    (a : core ≤ 81000) (b : tail ≤ 1) (c : smear ≤ 102)
    (d : paths ≤ 1000) (e : other ≤ 1000000)
    (f : 100*final ≤ 201*core + 100*(tail+smear+paths+other)) :
    final ≤ 1200000 := by grind

theorem vectorMargin (core tail smear paths other final : R)
    (a : core ≤ 189000) (b : tail ≤ 1) (c : smear ≤ 102)
    (d : paths ≤ 1000) (e : other ≤ 1000000)
    (f : 100*final ≤ 201*core + 100*(tail+smear+paths+other)) :
    final ≤ 1400000 := by grind

theorem vectorRow (inside outside total : R)
    (a : 100*inside ≤ 9) (b : 10000*outside ≤ 1)
    (c : 100*total ≤ 201*inside+100*outside) :
    5*total < 1 := by grind

theorem row (inside outside total : R)
    (a : 10000*inside ≤ 33*23) (b : 10000*outside ≤ 1)
    (c : 100*total ≤ 201*inside+100*outside) :
    5*total < 1 := by grind

-- A tree need not be balanced. References must satisfy the same
-- error promise or be fresh inputs with the tighter specified tolerance.
inductive Tree (same : R → R → R → R → Prop) : R → Prop where
  | supplied {e : R} : e ≤ 2000000 → Tree same e
  | fork {x y r e : R} : Tree same x → Tree same y → Tree same r →
      same x y r e → Tree same e

theorem reusable {same : R → R → R → R → Prop}
    (gate : ∀ x y r e, x ≤ 2000000 → y ≤ 2000000 → r ≤ 2000000 →
      same x y r e → e ≤ 1400000)
    {e : R} (tree : Tree same e) : e ≤ 2000000 := by
  induction tree with
  | supplied h => exact h
  | fork _ _ _ step a b c =>
    have h := gate _ _ _ _ a b c step
    grind

end

#print axioms moments
#print axioms active
#print axioms quiet
#print axioms slopes
#print axioms majorant
#print axioms distort
#print axioms vectorMajorant
#print axioms vectorMargin
#print axioms vectorRow
#print axioms margin
#print axioms row
#print axioms reusable
end Relay
