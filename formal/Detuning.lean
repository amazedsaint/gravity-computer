import Std

namespace Detuning
variable {R : Type} [Lean.Grind.CommRing R]

-- The yaw contribution to the two velocities cancels exactly.
theorem differential (x y a : R) : (x+a)-(y+a)=x-y := by grind

theorem covariance (x y b : R) : (x+b)+(y+b)-2*b=x+y := by grind

-- Two projections determine the exchange mismatch.
theorem projection (s d h r f t : R) :
    (d+r-s-h)-(d+t-s-f) = f+r-h-t := by grind

-- Subtracting the two residual receiver rates leaves a phase symmetry.
theorem rotation (s d h r f t : R) :
    s+h=d+(r-(d+r-s-h)) ∧ s+f=d+(t-(d+t-s-f)) ∧
    h+(t-(d+t-s-f))=f+(r-(d+r-s-h)) := by grind

-- Twice the change in the diagonal energy for transferred actions u and v.
theorem energy (s d h f u v : R) :
    (s-u-v)^2+(d+u+v)^2+(h-u)^2+u^2+(f-v)^2+v^2
    -(s^2+d^2+h^2+f^2) =
    2*((d-s-h)*u+(d-s-f)*v+2*(u^2+u*v+v^2)) := by grind

theorem trim (s d h f u v c : R) :
    (d+u+v)+u-(s-u-v)-(h-u)+(s+h-c) = d-c+4*u+2*v ∧
    (d+u+v)+v-(s-u-v)-(f-v)+(s+f-c) = d-c+2*u+4*v := by grind

-- The 2x2 receiver block contributes a Gram matrix with these weights.
theorem gram (u v : R) :
    (u+v)^2+(u+v)^2+u^2+u^2+v^2+v^2 = u*(4*u+2*v)+v*(2*u+4*v) := by grind

#print axioms differential
#print axioms covariance
#print axioms projection
#print axioms rotation
#print axioms energy
#print axioms trim
#print axioms gram
end Detuning
