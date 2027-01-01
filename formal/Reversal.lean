import Std

/- Algebra of the two flat joins. Geometry and regularity in docs/Reversal.md. -/
namespace Reversal
variable {R : Type} [Lean.Grind.CommRing R] [LE R] [LT R]
    [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R]

-- In the child frame the arbitrary common wave axis has components x,y,z.
theorem shared (x y z l out : R)
    (h₁ : l = 1+x) (h₂ : l = 1-x)
    (l₁ : 8*l = 5+4*y-3*z) (l₂ : 8*l = 5-4*y-3*z)
    (o : 4*out = 3*(1+z)) :
    x = 0 ∧ y = 0 ∧ z = -1 ∧ l = 1 ∧ out = 0 := by grind

-- Fixed-axis recurrence to the first positive slot of the same crossing.
theorem repeating (m b k l : R) (unit : m^2+b^2+k^2 = 1)
    (child : l = 1+m) (parent : 4*l = 3*(1+k)) :
    25*l^2-42*l+9 = -9*b^2 ∧ 25*l^2-42*l+9 ≤ 0 := by
  have h := Lean.Grind.OrderedRing.sq_nonneg (a := b)
  have hm := congrArg (fun x => x^2) child
  have hk := congrArg (fun x => x^2) parent
  grind

-- If all four momenta lie within e of a single value, the output
-- cannot have more than 4e momentum across the common null cuts.
theorem spread (a b c d l e out : R)
    (ha : a ≤ l+e) (hb : b ≤ l+e) (hc : l-e ≤ c) (hd : l-e ≤ d)
    (mix : out = a+b-c-d) : out ≤ 4*e := by grind

theorem turn (p r w l f : R)
    (s : 3*p^2 = 4) (h : r^2 = 2)
    (first : 8*w = 3*(2+p^2)) (swap : 2*l+3 = 4*w)
    (second : 4*f = l*(2+r^2)) :
    4*w = 5 ∧ l = 1 ∧ f = 1 := by grind

-- x₂ q − 2(u₂−1) is independent of the ray label in a parallel input.
omit [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] in
theorem clock (a c x₂ q x s u₂ u : R)
    (launch : c*(x₂*q-2*(u₂-1)) = 2*a)
    (delay : 2*(u-u₂) = x*s-x₂*q) :
    c*(x*s-2*(u-1)) = 2*a := by
  have := congrArg (fun v => c*v) delay
  grind

-- Feedback equilibria give the exact reference restorer.
omit [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] in
theorem restore (f c s : R) (h : c = 1-f*s) (k : s = f*(c+1)) :
    (1+f^2)*s = 2*f ∧ (1+f^2)*(1-s) = (f-1)^2 := by
  rw [h] at k
  grind

omit [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] in
theorem transverse (p r e : R) :
    (p^2+e^2)-(r^2+e^2) = p^2-r^2 := by grind

omit [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] in
theorem secondScale (a b c d : R) (det : a*d-b*c=1) :
    a*a+b*c=(a+d)*a-1 := by grind

omit [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] in
theorem mismatch (p r h e : R) :
    ((p+h)^2+e^2)-((r+h)^2+e^2)-(p^2-r^2) = 2*(p-r)*h := by grind

-- k = (u,v,-x,-y) and the three fixed pumps add (a,b,-c,-d).
omit [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R] in
theorem shell (u v x y a b c d : R) (incident : 2*u*v = x^2+y^2)
    (emitted : 2*(u+a)*(v+b) = (x+c)^2+(y+d)^2) :
    b*(x^2+y^2)+2*a*v^2-2*v*(c*x+d*y)+(2*a*b-c^2-d^2)*v = 0 := by
  have := congrArg (fun z => v*z) emitted
  have := congrArg (fun z => (v+b)*z) incident
  grind

#print axioms shell
#print axioms mismatch
#print axioms transverse
#print axioms secondScale
#print axioms repeating
#print axioms shared
#print axioms spread
#print axioms turn
#print axioms clock
#print axioms restore
end Reversal
