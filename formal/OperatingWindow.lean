import Std

/- Integer checks with denominators cleared. Input intervals and error
   budgets are hypotheses. Establishing them requires separate evidence. -/
namespace OperatingWindow

structure Window where
  lower : Int
  upper : Int

def erode (w : Window) (δ : Int) : Window :=
  ⟨w.lower + δ, w.upper - δ⟩

def intersect (u v : Window) : Window :=
  ⟨max u.lower v.lower, min u.upper v.upper⟩

-- Start with a required row so the collection cannot be empty.
def common (w : Window) : List Window → Window
  | [] => w
  | v :: vs => intersect v (common w vs)

-- The closed range [lo/d, hi/d] must fit inside [lower, upper).
def Fits (w : Window) (lo hi d : Int) : Prop :=
  w.lower*d ≤ lo ∧ hi < w.upper*d

theorem erodedFits (w : Window) (δ lo hi d : Int) :
    Fits (erode w δ) lo hi d ↔ Fits w (lo-δ*d) (hi+δ*d) d := by
  simp only [Fits, erode]
  grind

theorem endpointTest (w : Window) (lo hi d : Int) (h : lo ≤ hi) :
    Fits w lo hi d ↔ ∀ p : Int, lo ≤ p → p ≤ hi → w.lower*d ≤ p ∧ p < w.upper*d := by
  constructor
  · unfold Fits
    intro hfit p h1 h2
    omega
  · intro hall
    exact ⟨(hall lo (Int.le_refl lo) h).1, (hall hi h (Int.le_refl hi)).2⟩

theorem intersectFits (u v : Window) (lo hi d : Int) (hd : 0 < d) :
    Fits (intersect u v) lo hi d ↔ Fits u lo hi d ∧ Fits v lo hi d := by
  have ordered (x y : Int) : x*d ≤ y*d ↔ x ≤ y := by
    constructor
    · intro h
      by_cases xy : x ≤ y
      · exact xy
      · have := Int.mul_lt_mul_of_pos_right (show y < x by omega) hd
        omega
    · intro h
      exact Int.mul_le_mul_of_nonneg_right h (Int.le_of_lt hd)
  have left := ordered u.lower v.lower
  have right := ordered u.upper v.upper
  simp only [Fits, intersect, Int.max_def, Int.min_def]
  split <;> split <;> omega

theorem commonFits (w : Window) (ws : List Window) (lo hi d : Int) (hd : 0 < d) :
    Fits (common w ws) lo hi d ↔
    Fits w lo hi d ∧ ∀ v ∈ ws, Fits v lo hi d := by
  induction ws with
  | nil => simp [common]
  | cons v vs ih =>
    rw [common, intersectFits _ _ _ _ _ hd, ih]
    simp only [List.forall_mem_cons]
    grind

-- For fractional uncertainty r/m use a=m-r, b=m+r and nominal p=m*n/d.
-- The extreme amplitudes are a*n/d and b*n/d.
def gap (w : Window) (a b : Int) := a*w.upper - b*w.lower

theorem balancedSlacks (w : Window) (a b : Int) :
    a*(w.lower+w.upper)-w.lower*(a+b) = gap w a b ∧
    w.upper*(a+b)-b*(w.lower+w.upper) = gap w a b := by
  unfold gap
  constructor <;> grind

-- For any setting, if both endpoint slacks are at least s/d then
-- s/d cannot exceed the balanced value gap/(a+b).
theorem optimalMargin (w : Window) (a b n d s : Int) (ha : 0 < a) (hb : 0 < b)
    (lo : w.lower*d+s ≤ a*n) (hi : b*n+s ≤ w.upper*d) :
    (a+b)*s ≤ gap w a b*d := by
  have hl := Int.mul_le_mul_of_nonneg_left lo (Int.le_of_lt hb)
  have hh := Int.mul_le_mul_of_nonneg_left hi (Int.le_of_lt ha)
  unfold gap
  grind

theorem feasible (w : Window) (a b : Int) (ha : 0 < a) (hb : a ≤ b)
    (hmid : 0 < w.lower+w.upper) :
    (∃ n d : Int, 0 < n ∧ 0 < d ∧ Fits w (a*n) (b*n) d) ↔ 0 < gap w a b := by
  constructor
  · rintro ⟨n,d,hn,hd,hlo,hhi⟩
    have hl := Int.mul_le_mul_of_nonneg_left hlo (show 0 ≤ b by omega)
    have hh := Int.mul_lt_mul_of_pos_left hhi ha
    have h : 0*d < gap w a b*d := by
      unfold gap
      grind
    exact Int.lt_of_mul_lt_mul_right h (Int.le_of_lt hd)
  · intro h
    have hslack := balancedSlacks w a b
    exact ⟨w.lower+w.upper, a+b, hmid, by omega, by unfold Fits; omega⟩

-- At one percent, the usable width must exceed two percent of its midpoint.
theorem onePercent (w : Window) :
    0 < gap w 99 101 ↔ w.lower+w.upper < 100*(w.upper-w.lower) := by
  unfold gap
  omega

-- Projected amplitudes in row order 00, 01, 10, 11. A launch has
-- amplitude s. The reported directional coefficient is mix x / (4*s).
structure Rows where
  aa : Int
  ab : Int
  ba : Int
  bb : Int

def target (s : Int) : Rows := ⟨-s, -s, -s, s⟩
def mix (x : Rows) := x.aa - x.ab - x.ba + x.bb
def distance (x y : Int) := max (x-y) (y-x)
def maxError (x y : Rows) :=
  max (max (distance x.aa y.aa) (distance x.ab y.ab))
      (max (distance x.ba y.ba) (distance x.bb y.bb))

theorem mixedError (x y : Rows) :
    distance (mix x) (mix y) ≤ 4*maxError x y := by
  suffices ∀ e, maxError x y ≤ e → distance (mix x) (mix y) ≤ 4*e by
    exact this _ (Int.le_refl _)
  intro e h
  simp only [maxError, distance, mix, Int.max_le] at h ⊢
  omega

theorem directional (x : Rows) (s : Int) :
    distance (mix x) (2*s) ≤ 4*maxError x (target s) := by
  have ht : mix (target s) = 2*s := by simp [mix, target]; omega
  rw [← ht]
  exact mixedError x (target s)

-- The factor four is attained for alternating residuals, even if the
-- numerical and physical errors point in the same direction.
def alternating (s e : Int) : Rows := ⟨-s+e, -s-e, -s-e, s+e⟩

theorem attained (s e δ : Int) (he : 0 ≤ e) (hd : 0 ≤ δ) :
    maxError (alternating s e) (target s) = e ∧
    maxError (alternating s (e+δ)) (alternating s e) = δ ∧
    distance (mix (alternating s (e+δ))) (2*s) = 4*(e+δ) := by
  have plus (v z : Int) (h : 0 ≤ z) : distance (v+z) v = z := by
    unfold distance
    omega
  have minus (v z : Int) (h : 0 ≤ z) : distance (v-z) v = z := by
    unfold distance
    omega
  have a : -s+(e+δ) = -s+e+δ := by omega
  have b : -s-(e+δ) = -s-e-δ := by omega
  have c : s+(e+δ) = s+e+δ := by omega
  refine ⟨?_, ?_, ?_⟩
  · simp [maxError, alternating, target, plus _ _ he, minus _ _ he]
  · simp [maxError, alternating, a, b, c, plus _ _ hd, minus _ _ hd]
  · simp only [distance, mix, alternating]
    omega

theorem measuredBound (obs x : Rows) (s e δ : Int)
    (physical : maxError x (target s) ≤ e) (noise : maxError obs x ≤ δ) :
    distance (mix obs) (2*s) ≤ 4*(e+δ) := by
  have one := directional x s
  have two := mixedError obs x
  unfold distance at one two ⊢
  omega

theorem reject (obs x : Rows) (s tolerance δ : Int)
    (noise : maxError obs x ≤ δ)
    (miss : 4*(tolerance+δ) < distance (mix obs) (2*s)) :
    tolerance < maxError x (target s) := by
  have h := measuredBound obs x s _ δ (Int.le_refl _) noise
  omega

-- Counts a signed increase. Moving past the target may increase the error.
theorem signedIncrease (on off x y : Rows) (δon δoff margin : Int)
    (h1 : maxError on x ≤ δon) (h2 : maxError off y ≤ δoff)
    (h : 4*(margin+δon+δoff) < mix on - mix off) :
    4*margin < mix x - mix y := by
  have a := mixedError on x
  have b := mixedError off y
  unfold distance at a b
  omega

-- Improvement means closer to the desired mixed coefficient.
theorem directionalImprovement (on off x y : Rows) (s δon δoff margin : Int)
    (h1 : maxError on x ≤ δon) (h2 : maxError off y ≤ δoff)
    (h : 4*(margin+δon+δoff) < distance (mix off) (2*s) - distance (mix on) (2*s)) :
    4*margin < distance (mix y) (2*s) - distance (mix x) (2*s) := by
  have a := mixedError on x
  have b := mixedError off y
  unfold distance at a b h ⊢
  omega

-- Also applies to an independently supplied norm error or any other
-- smaller-is-better scalar score with a justified absolute uncertainty.
theorem scoreImprovement (on off x y δon δoff margin : Int)
    (h1 : distance on x ≤ δon) (h2 : distance off y ≤ δoff)
    (h : margin + δon + δoff < off - on) :
    margin < y - x := by
  unfold distance at h1 h2
  omega

#print axioms mixedError
#print axioms directional
#print axioms attained
#print axioms measuredBound
#print axioms reject
#print axioms signedIncrease
#print axioms directionalImprovement
#print axioms scoreImprovement
#print axioms erodedFits
#print axioms endpointTest
#print axioms intersectFits
#print axioms commonFits
#print axioms balancedSlacks
#print axioms optimalMargin
#print axioms feasible
#print axioms onePercent
end OperatingWindow
