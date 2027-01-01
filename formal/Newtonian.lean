import Std

/- An affine special case of a section approximation principle. The premise
   is explicit. None of the dynamics, regularization or chart construction
   is assumed as a global fact. Integer factors clear all denominators. -/
namespace Newtonian

abbrev Word := Bool × Bool

structure Point (R : Type) where
  x : R
  y : R
  p : R
  q : R

variable {R : Type} [Lean.Grind.CommRing R]

def rail (a : Bool) : R := if a then -1 else 1
def answer (i : Word) : R := rail (!(i.1 && i.2))
def tag (i : Word) : R := (if i.1 then 2 else 0) + (if i.2 then 1 else 0)

def omega (a b : Point R) : R := a.x*b.p - a.p*b.x + a.y*b.q - a.q*b.y

def linear (s : R) (a : Point R) : Point R := ⟨s*a.x, s*a.y, 4*a.p, 4*a.q⟩

def affine (s : R) (t a : Point R) : Point R :=
  ⟨s*a.x+t.x, s*a.y+t.y, 4*a.p+t.p, 4*a.q+t.q⟩

def offset (s : R) (i : Word) : Point R :=
  ⟨answer i - s*rail i.1, answer i - s*rail i.2, tag i, 0⟩

def g (s : R) (i : Word) : Point R → Point R := affine s (offset s i)

theorem symplectic (s : R) (hs : 4*s = 1) (a b : Point R) :
    omega (linear s a) (linear s b) = omega a b := by
  simp only [linear, omega]
  grind

def inverse (s : R) (t b : Point R) : Point R :=
  ⟨4*(b.x-t.x),4*(b.y-t.y),s*(b.p-t.p),s*(b.q-t.q)⟩

theorem recover (s : R) (hs : 4*s = 1) (t a : Point R) :
    inverse s t (affine s t a) = a := by
  cases a
  simp only [inverse, affine, Point.mk.injEq]
  grind

theorem oneToOne (s : R) (hs : 4*s = 1) (t : Point R) :
    Function.Injective (affine s t) := by
  intro a b h
  have eq := congrArg (inverse s t) h
  rwa [recover s hs, recover s hs] at eq

variable [LE R] [LT R] [Std.LawfulOrderLT R] [Std.IsLinearOrder R]
    [Lean.Grind.OrderedRing R]

def ball (i : Word) (a : Point R) : Prop :=
  100*((a.x - rail i.1)^2 + (a.y - rail i.2)^2 + a.p^2 + a.q^2) ≤ 1

def tenth (r : R) := -1 ≤ 10*r ∧ 10*r ≤ 1

theorem coord (x : R) (h : 100*x^2 ≤ 1) : tenth x := by
  constructor
  · apply Classical.byContradiction
    intro f
    have k := Lean.Grind.OrderedRing.mul_pos
      (show 0 < -10*x-1 by grind) (show 0 < -10*x+1 by grind)
    grind
  · apply Classical.byContradiction
    intro f
    have k := Lean.Grind.OrderedRing.mul_pos
      (show 0 < 10*x-1 by grind) (show 0 < 10*x+1 by grind)
    grind

theorem projections (i : Word) (a : Point R) (h : ball i a) :
    tenth (a.x - rail i.1) ∧ tenth (a.y - rail i.2) ∧ tenth a.p ∧ tenth a.q := by
  have x := Lean.Grind.OrderedRing.sq_nonneg (a := a.x - rail i.1)
  have y := Lean.Grind.OrderedRing.sq_nonneg (a := a.y - rail i.2)
  have p := Lean.Grind.OrderedRing.sq_nonneg (a := a.p)
  have q := Lean.Grind.OrderedRing.sq_nonneg (a := a.q)
  unfold ball at h
  exact ⟨coord _ (by grind),coord _ (by grind),coord _ (by grind),coord _ (by grind)⟩

theorem railUnique (i j : Bool) (x : R)
    (a : tenth (x - rail i)) (b : tenth (x - rail j)) : i = j := by
  cases i <;> cases j <;> simp [rail,tenth] at * <;> grind

theorem ballsSeparate (i j : Word) (a : Point R) (hi : ball i a) (hj : ball j a) :
    i = j := by
  obtain ⟨x,y,_⟩ := projections i a hi
  obtain ⟨u,v,_⟩ := projections j a hj
  exact Prod.ext (railUnique _ _ _ x u) (railUnique _ _ _ y v)

def history (i : Word) (p : R) := -81 < 200*(p-tag i) ∧ 200*(p-tag i) < 81

theorem historyUnique (i j : Word) (p : R) (hi : history i p) (hj : history j p) :
    i = j := by
  obtain ⟨i,k⟩ := i
  obtain ⟨j,l⟩ := j
  cases i <;> cases k <;> cases j <;> cases l <;> simp [history,tag] at * <;> grind

def close (x y : R) := -1 < 200*(x-y) ∧ 200*(x-y) < 1

def near (z target : Point R) :=
  close z.x target.x ∧ close z.y target.y ∧ close z.p target.p ∧ close z.q target.q

def valid (i : Word) (x : R) := -3 < 100*(x-answer i) ∧ 100*(x-answer i) < 3

theorem twoAnswers (s : R) (hs : 4*s = 1) (i : Word) (a z : Point R)
    (ha : ball i a) (hz : near z (g s i a)) :
    valid i z.x ∧ valid i z.y ∧ history i z.p ∧
    -81 < 200*z.q ∧ 200*z.q < 81 := by
  obtain ⟨x,y,p,q⟩ := projections i a ha
  unfold tenth at x y p q
  have x' : 4*((g s i a).x - answer i) = a.x - rail i.1 := by
    simp only [g, affine, offset]
    grind
  have y' : 4*((g s i a).y - answer i) = a.y - rail i.2 := by
    simp only [g, affine, offset]
    grind
  have p' : (g s i a).p - tag i = 4*a.p := by
    simp only [g, affine, offset]
    grind
  have q' : (g s i a).q = 4*a.q := by
    simp only [g, affine, offset]
    grind
  unfold near close at hz
  unfold valid history
  grind

theorem imagesSeparate (s : R) (hs : 4*s = 1) (i j : Word) (a b : Point R)
    (ha : ball i a) (hb : ball j b) (h : g s i a = g s j b) : i = j := by
  have h₁ := (twoAnswers s hs i a (g s i a) ha (by unfold near close; grind)).2.2.1
  have h₂ := (twoAnswers s hs j b (g s j b) hb (by unfold near close; grind)).2.2.1
  rw [h] at h₁
  exact historyUnique i j _ h₁ h₂

-- The application supplies the predicate for a common physical return in
-- a section chart. This premise is needed only for the fixed four balls,
-- a shared diagonal linear part, translations and coordinate error < 1/200.
def Approximation (realized : (Point R → Point R) → Prop) :=
  ∀ (s : R) (t : Word → Point R),
    (∀ a b, omega (linear s a) (linear s b) = omega a b) →
    (∀ i, Function.Injective (affine s (t i))) →
    (∀ i j (a : Point R), ball i a → ball j a → i = j) →
    (∀ i j a b, ball i a → ball j b → affine s (t i) a = affine s (t j) b → i = j) →
    ∃ F, realized F ∧ ∀ i a, ball i a → near (F a) (affine s (t i) a)

theorem conditionalReadout (s : R) (hs : 4*s = 1)
    (realized : (Point R → Point R) → Prop) (hyp : Approximation realized) :
    ∃ F, realized F ∧ ∀ i a, ball i a →
      valid i (F a).x ∧ valid i (F a).y ∧ history i (F a).p ∧
      -81 < 200*(F a).q ∧ 200*(F a).q < 81 ∧
      (∀ j, ball j (F a) → i = (false,false)) := by
  obtain ⟨F,hF,h⟩ := hyp s (offset s) (symplectic s hs)
    (fun _ => oneToOne s hs _) ballsSeparate (imagesSeparate s hs)
  refine ⟨F,hF,?_⟩
  intro i a ha
  obtain ⟨x,y,hp,q₁,q₂⟩ := twoAnswers s hs i a _ ha (h i a ha)
  refine ⟨x,y,hp,q₁,q₂,?_⟩
  intro j hj
  have q := (projections j _ hj).2.2.1
  apply historyUnique _ _ _ hp
  unfold tenth at q
  simp [history,tag]
  grind

#print axioms symplectic
#print axioms recover
#print axioms oneToOne
#print axioms coord
#print axioms projections
#print axioms railUnique
#print axioms ballsSeparate
#print axioms historyUnique
#print axioms twoAnswers
#print axioms imagesSeparate
#print axioms conditionalReadout

end Newtonian
