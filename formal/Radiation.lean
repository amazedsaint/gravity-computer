import Std

/- Algebraic checks for the two signed radiation channels. The pole
   integrations and analytic estimates are given in docs/FinitePackets.md. -/
namespace Radiation

variable {R : Type} [Lean.Grind.CommRing R]

theorem trine (t : R) (shape : 3*t^2 = 1) :
    3*(1-t^2) = 2 ∧ 1+t^2 = 2*(1-t^2) := by grind

-- A null rotation of covectors, in the variables u=T-z and v=T+z.
theorem stabilizer (u v x y c d : R) :
    (x+c*u)^2+(y+d*u)^2-u*(v+2*c*x+2*d*y+(c^2+d^2)*u) =
    x^2+y^2-u*v := by grind

theorem fixed (v c d : R) :
    c*0 = (0:R) ∧ d*0 = (0:R) ∧ v+2*c*0+2*d*0+(c^2+d^2)*0 = v := by grind

-- Screen components in child coordinates when the e axis rotates by ±45°.
theorem diagonal (a b s : R) (half : 2*a^2 = 1) (sign : s^2 = 1) :
    (a^2-s^2*a^2)*b = 0 ∧ -2*s*a^2*b = -s*b := by
  have := congrArg (fun z => z*a^2*b) sign
  have := congrArg (fun z => -s*z*b) half
  grind

-- Assume the exact four-input contraction table and the screen quotient.
theorem product (s b t : R) (parent : b = -14) (slot : t = -s*b) :
    -14*t = -196*s := by rw [slot, parent]; grind

-- Tensors along a null covector have no screen projection.
theorem gauge (eK fK eV fV : R) (h : eK = 0) (k : fK = 0) :
    eK*eV-fK*fV = 0 ∧ eK*fV+fK*eV = 0 := by rw [h,k]; grind

-- An internal label can be used on at most one side of a disjoint product.
theorem affine (a b c d x : R) (disjoint : b*d = 0) :
    (a+b*x)*(c+d*x) = a*c+(a*d+b*c)*x := by
  have := congrArg (fun z => z*x^2) disjoint
  grind

-- At P₀ near -|P|, λ=P₀+|P|. At s=|p|-p_z the transverse area
-- element after azimuthal averaging is (s+p_z) ds.
theorem signs (l p s z : R) :
    p^2-(l-p)^2 = l*(2*p-l) ∧ (s+z)^2-z^2 = s*(s+2*z) := by grind

theorem powers : 2*21-2*7-7*3 = 7 ∧ 2*(4+3) = 14 := by decide

#print axioms trine
#print axioms stabilizer
#print axioms fixed
#print axioms diagonal
#print axioms product
#print axioms gauge
#print axioms affine
#print axioms signs
#print axioms powers

end Radiation
