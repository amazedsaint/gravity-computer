import Std

/- Finite travel budgets. Slab lengths, speeds and positions are integers
   after clearing denominators, with one length unit equal to one time unit
   times one speed unit. The speed bounds themselves are hypotheses. -/
namespace Causal

structure Slab where
  dt : Nat
  plus : Nat
  minus : Nat

def duration : List Slab → Nat
  | [] => 0
  | s :: ss => s.dt + duration ss

def travel (speed : Slab → Nat) (δ : Nat) : List Slab → Nat
  | [] => 0
  | s :: ss => s.dt*(speed s + δ) + travel speed δ ss

-- A chain of signed projected positions, with each forward increment
-- bounded by the distance allowed in that slab. Reflection handles -x.
def Bounded (speed : Slab → Nat) (δ : Nat) : List Slab → Int → Int → Prop
  | [], x, y => x = y
  | s :: ss, x, y =>
    ∃ z : Int, z - x ≤ (s.dt*(speed s + δ) : Nat) ∧ Bounded speed δ ss z y

theorem totalTravel (speed : Slab → Nat) (δ : Nat) (ss : List Slab) (x y : Int)
    (h : Bounded speed δ ss x y) : y - x ≤ (travel speed δ ss : Int) := by
  induction ss generalizing x with
  | nil =>
    simp only [Bounded] at h
    simp [travel, h]
  | cons s ss ih =>
    obtain ⟨z, h1, h2⟩ := h
    have hh := ih z h2
    rw [travel]
    omega

theorem appendTravel (speed : Slab → Nat) (δ : Nat) (ss ts : List Slab) :
    travel speed δ (ss ++ ts) = travel speed δ ss + travel speed δ ts := by
  induction ss with
  | nil => simp [travel]
  | cons s ss ih => simp [travel, ih, Nat.add_assoc]

theorem addError (speed : Slab → Nat) (δ e : Nat) (ss : List Slab) :
    travel speed (δ+e) ss = travel speed δ ss + e*duration ss := by
  induction ss with
  | nil => simp [travel, duration]
  | cons s ss ih =>
    rw [travel, travel, duration, ih]
    grind

def reach (δ : Nat) (ss : List Slab) : Nat :=
  travel Slab.plus δ ss + travel Slab.minus δ ss

theorem bothDirections (δ e : Nat) (ss : List Slab) :
    reach (δ+e) ss = reach δ ss + 2*e*duration ss := by
  unfold reach
  rw [addError, addError]
  grind

-- Strict inequality is required. Equality admits projected contact.
theorem errorAllowance (δ e : Nat) (ss : List Slab) (width : Int) :
    (reach (δ+e) ss : Int) < width ↔
    ((2*e*duration ss : Nat) : Int) < width - (reach δ ss : Int) := by
  rw [bothDirections]
  omega

-- h is the initial half gap. x is reached from the left and y from the
-- right. In the application these positions are clipped to [-h,h].
theorem separation (δ : Nat) (ss : List Slab) (h x y : Int)
    (hl : Bounded Slab.plus δ ss (-h) x)
    (hr : Bounded Slab.minus δ ss (-h) (-y)) :
    2*h - (reach δ ss : Int) ≤ y - x := by
  have l := totalTravel _ _ _ _ _ hl
  have r := totalTravel _ _ _ _ _ hr
  unfold reach
  omega

theorem noOverlap (δ : Nat) (ss : List Slab) (h x : Int)
    (gap : (reach δ ss : Int) < 2*h)
    (hl : Bounded Slab.plus δ ss (-h) x)
    (hr : Bounded Slab.minus δ ss (-h) (-x)) : False := by
  have s := separation δ ss h x x hl hr
  omega

theorem leftEntry (δ : Nat) (ss : List Slab) (h r x : Int)
    (path : Bounded Slab.plus δ ss (-h) x) (inside : -r ≤ x) :
    h-r ≤ (travel Slab.plus δ ss : Int) := by
  have hh := totalTravel _ _ _ _ _ path
  omega

theorem rightEntry (δ : Nat) (ss : List Slab) (h r x : Int)
    (path : Bounded Slab.minus δ ss (-h) (-x)) (inside : x ≤ r) :
    h-r ≤ (travel Slab.minus δ ss : Int) := by
  have hh := totalTravel _ _ _ _ _ path
  omega

-- A ball of coordinate radius at most r+dr lies in the enlarged
-- projected interval. The speed allowance dv applies to each direction.
def clearance (ss : List Slab) (h r : Int) (dr dv : Nat) : Int :=
  h - r - dr - (max (travel Slab.plus 0 ss) (travel Slab.minus 0 ss) : Nat)
    - (dv*duration ss : Nat)

theorem targetClearance (ss : List Slab) (h r : Int) (dr dv : Nat) :
    (∀ x, Bounded Slab.plus dv ss (-h) x →
      clearance ss h r dr dv ≤ -(r+dr)-x) ∧
    (∀ y, Bounded Slab.minus dv ss (-h) (-y) →
      clearance ss h r dr dv ≤ y-(r+dr)) := by
  have p := addError Slab.plus 0 dv ss
  have m := addError Slab.minus 0 dv ss
  simp only [Nat.zero_add] at p m
  unfold clearance
  constructor
  · intro x hx
    have hl := totalTravel _ _ _ _ _ hx
    omega
  · intro y hy
    have hr := totalTravel _ _ _ _ _ hy
    omega

theorem strictExclusion (ss : List Slab) (h r x : Int) (dr dv : Nat)
    (positive : 0 < clearance ss h r dr dv)
    (inside : -(r+dr) ≤ x ∧ x ≤ r+dr) :
    ¬ Bounded Slab.plus dv ss (-h) x ∧ ¬ Bounded Slab.minus dv ss (-h) (-x) := by
  have bounds := targetClearance ss h r dr dv
  constructor
  · intro hl
    have := bounds.1 x hl
    omega
  · intro hr
    have := bounds.2 x hr
    omega

-- Time unit 1/16, speed unit 1/100, length unit 1/1600.
-- Radius 0.425+0.010 and speed 0.83+0.20 leave one length unit.
theorem sampleAllowance :
    clearance [⟨1,83,83⟩] 800 680 16 20 = 1 := by decide

-- An exact characterization for the projected intervals alone.
-- p and m are cumulative distances in the positive and negative directions.
theorem localOverlap (h r p m : Int) (hr : 0 ≤ r) :
    (∃ x : Int, -r ≤ x ∧ x ≤ r ∧ x+h ≤ p ∧ h-x ≤ m) ↔
    2*h ≤ p+m ∧ h-r ≤ p ∧ h-r ≤ m := by
  constructor
  · rintro ⟨x,h1,h2,h3,h4⟩
    omega
  · intro bounds
    exact ⟨max (-r) (h-m), by omega⟩

-- A first crossing inside the current slab has local time (target-b)/v.
-- The denominator is positive and the time is in (0,dt].
theorem firstCrossing (b target v dt : Int) (hv : 0 ≤ v)
    (before : b < target) (after : target ≤ b + dt*v) :
    0 < v ∧ 0 < target-b ∧ target-b ≤ dt*v := by
  have hn : v ≠ 0 := by
    intro eq
    subst v
    simp only [Int.mul_zero, Int.add_zero] at after
    omega
  omega

-- At local time n/d the accumulated budget reaches target precisely when
-- that rational time is no earlier than (target-b)/v, for v,d positive.
theorem crossingTest (b target v n d : Int) :
    target*d ≤ b*d + v*n ↔ (target-b)*d ≤ n*v := by
  grind

#print axioms totalTravel
#print axioms appendTravel
#print axioms addError
#print axioms bothDirections
#print axioms errorAllowance
#print axioms separation
#print axioms noOverlap
#print axioms leftEntry
#print axioms rightEntry
#print axioms targetClearance
#print axioms strictExclusion
#print axioms sampleAllowance
#print axioms localOverlap
#print axioms firstCrossing
#print axioms crossingTest
end Causal
