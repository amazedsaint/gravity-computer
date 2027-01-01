import Std

/- One common field may be subtracted from all four residuals at a port.
   Coordinates are integers after clearing denominators. Keep a doubled
   center so every pair midpoint is representable on the original grid. -/
namespace Background

abbrev Vec (n : Nat) := Fin n → Int

def norm2 : {n : Nat} → Vec n → Int
  | 0, _ => 0
  | n+1, x => (x 0)^2 + norm2 (fun i : Fin n => x i.succ)

def dot : {n : Nat} → Vec n → Vec n → Int
  | 0, _, _ => 0
  | n+1, x, y =>
    x 0 * y 0 + dot (fun i : Fin n => x i.succ) (fun i : Fin n => y i.succ)

variable {n : Nat}

def diff (x y : Vec n) : Vec n := fun i => x i - y i
def center2 (x z : Vec n) : Vec n := fun i => x i + z i
def diameter2 (x z : Vec n) := norm2 (diff z x)
def error4 (x c : Vec n) := norm2 (fun i => 2*x i - c i)
def worst4 (x y z w c : Vec n) :=
  max (max (error4 x c) (error4 y c)) (max (error4 z c) (error4 w c))

theorem nonnegative (x : Vec n) : 0 ≤ norm2 x := by
  induction n with
  | zero => exact Int.le_refl _
  | succ n ih => exact Int.add_nonneg (Int.sq_nonneg _) (ih _)

theorem definite (x : Vec n) (h : norm2 x = 0) : ∀ i, x i = 0 := by
  induction n with
  | zero => exact fun i => Fin.elim0 i
  | succ n ih =>
    let tail : Vec n := fun i => x i.succ
    change (x 0)^2 + norm2 tail = 0 at h
    have hn := nonnegative tail
    have hs := Int.sq_nonneg (x 0)
    have hz : x 0 * x 0 = 0 := by
      rw [show x 0 * x 0 = (x 0)^2 by grind]
      omega
    intro i
    cases i using Fin.cases with
    | zero => exact (Int.mul_eq_zero.mp hz).elim id id
    | succ j => exact ih tail (by omega) j

theorem coordinatePair (x z c : Int) :
    2*((x-c)^2+(z-c)^2) = (z-x)^2+(x+z-2*c)^2 := by
  grind

-- c here and below is twice the subtracted common field.
theorem pairIdentity (x z c : Vec n) :
    error4 x c + error4 z c =
      2*diameter2 x z + 2*norm2 (diff (center2 x z) c) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have h := ih (fun i => x i.succ) (fun i => z i.succ) (fun i => c i.succ)
    unfold error4 diameter2 diff center2 at h ⊢
    simp only [norm2] at h ⊢
    grind

theorem displacementPenalty (x y z w c : Vec n) :
    diameter2 x w + norm2 (diff (center2 x w) c) ≤ worst4 x y z w c := by
  have h := pairIdentity x w c
  unfold worst4
  omega

theorem pairLowerBound (x y z w c : Vec n) :
    diameter2 x w ≤ worst4 x y z w c := by
  have h := displacementPenalty x y z w c
  have hp := nonnegative (diff (center2 x w) c)
  omega

theorem uniqueCenter (x y z w c : Vec n)
    (h : worst4 x y z w c ≤ diameter2 x w) : c = center2 x w := by
  have h1 := displacementPenalty x y z w c
  have h2 := nonnegative (diff (center2 x w) c)
  have h0 : norm2 (diff (center2 x w) c) = 0 := by omega
  funext i
  have hz := definite _ h0 i
  unfold diff at hz
  omega

theorem endpointErrors (x w : Vec n) :
    error4 x (center2 x w) = diameter2 x w ∧
    error4 w (center2 x w) = diameter2 x w := by
  induction n with
  | zero => exact ⟨rfl,rfl⟩
  | succ n ih =>
    have h := ih (fun i => x i.succ) (fun i => w i.succ)
    unfold error4 diameter2 diff center2 at h ⊢
    simp only [norm2] at h ⊢
    constructor <;> grind

-- A sufficient and necessary test using the two endpoints and a middle row.
theorem ballIdentity (x y w : Vec n) :
    error4 y (center2 x w) = diameter2 x w +
      4*(norm2 (diff y x) - dot (diff y x) (diff w x)) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have h := ih (fun i => x i.succ) (fun i => y i.succ) (fun i => w i.succ)
    unfold error4 diameter2 diff center2 at h ⊢
    simp only [norm2, dot] at h ⊢
    grind

theorem insideBall (x y w : Vec n) :
    error4 y (center2 x w) ≤ diameter2 x w ↔
    norm2 (diff y x) ≤ dot (diff y x) (diff w x) := by
  have h := ballIdentity x y w
  omega

theorem midpointOptimal (x y z w : Vec n)
    (hy : error4 y (center2 x w) ≤ diameter2 x w)
    (hz : error4 z (center2 x w) ≤ diameter2 x w) :
    worst4 x y z w (center2 x w) = diameter2 x w ∧
    ∀ c, worst4 x y z w (center2 x w) ≤ worst4 x y z w c := by
  have h := endpointErrors x w
  have eq : worst4 x y z w (center2 x w) = diameter2 x w := by
    unfold worst4
    omega
  rw [eq]
  exact ⟨rfl, pairLowerBound x y z w⟩

-- Both Gram tests together characterize attainment of the pair bound.
theorem diameterAttainable (x y z w : Vec n) :
    (∃ c, worst4 x y z w c = diameter2 x w) ↔
    norm2 (diff y x) ≤ dot (diff y x) (diff w x) ∧
    norm2 (diff z x) ≤ dot (diff z x) (diff w x) := by
  rw [← insideBall, ← insideBall]
  constructor
  · rintro ⟨c, hc⟩
    have eq := uniqueCenter x y z w c (Int.le_of_eq hc)
    rw [eq] at hc
    unfold worst4 at hc
    omega
  · rintro ⟨hy, hz⟩
    exact ⟨center2 x w, (midpointOptimal x y z w hy hz).1⟩

-- Checks for reconstruction from a Gram matrix and signed projections.
-- In the next identity x,y,z,w are field components, before target subtraction.
theorem fieldContrasts (x y z w u v m : Int)
    (hu : u = y-x) (hv : v = z-x) (hm : 4*m = x-y-z+w) :
    x-w = -u-v-4*m ∧ 2*y-x-w = u-v-4*m ∧
    2*z-x-w = -u+v-4*m ∧ w-x = u+v+4*m := by
  omega

theorem gramQuadratic (u v m : Vec n) (a b c : Int) :
    norm2 (fun i => a*u i+b*v i+c*m i) =
      a^2*dot u u + b^2*dot v v + c^2*dot m m +
      2*(a*b*dot u v + a*c*dot u m + b*c*dot v m) := by
  induction n with
  | zero => simp [norm2, dot]
  | succ n ih =>
    have h := ih (fun i => u i.succ) (fun i => v i.succ) (fun i => m i.succ)
    simp only [norm2, dot] at h ⊢
    grind

-- T here includes the launch amplitude. For s = ±1 this is the cleared
-- identity used to recover its squared norm from a row and a projection.
theorem templateScale (x t : Vec n) (s : Int) (hs : s = -1 ∨ s = 1) :
    norm2 (fun i => x i - s*t i) - norm2 t + 2*s*dot x t = norm2 x := by
  induction n with
  | zero => simp [norm2, dot]
  | succ n ih =>
    have h := ih (fun i => x i.succ) (fun i => t i.succ)
    simp only [norm2, dot] at h ⊢
    rcases hs with hneg | hpos <;> subst s <;> grind

-- Since the endpoint signs cancel, the doubled residual midpoint is x+w.
-- r is any row before target subtraction. No direction is fitted here.
theorem midpointProjection (x r w t : Vec n) (s : Int) (hs : s = -1 ∨ s = 1) :
    error4 (fun i => r i-s*t i) (center2 x w) =
    error4 r (center2 x w) + 4*norm2 t -
      4*s*(2*dot r t - dot x t - dot w t) := by
  induction n with
  | zero => simp [error4, norm2, dot]
  | succ n ih =>
    have h := ih (fun i => x i.succ) (fun i => r i.succ)
      (fun i => w i.succ) (fun i => t i.succ)
    unfold error4 center2 at h ⊢
    simp only [norm2, dot] at h ⊢
    rcases hs with hneg | hpos <;> subst s <;> grind

#print axioms diameterAttainable
#print axioms fieldContrasts
#print axioms gramQuadratic
#print axioms templateScale
#print axioms midpointProjection
#print axioms nonnegative
#print axioms definite
#print axioms coordinatePair
#print axioms pairIdentity
#print axioms displacementPenalty
#print axioms pairLowerBound
#print axioms uniqueCenter
#print axioms endpointErrors
#print axioms ballIdentity
#print axioms insideBall
#print axioms midpointOptimal

end Background
