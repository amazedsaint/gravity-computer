import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Arcosh
import Mathlib.Analysis.SpecialFunctions.Arsinh
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FunProp

/- Exact solutions and first variations for phase-matched, classical, lossless
   three-wave mixing. Time here denotes normalized propagation distance. -/
noncomputable section
open Real
namespace Optical

/-- Restriction of the complex flow to the real plane. -/
def Flow (s b : ℝ → ℝ) : Prop :=
  ∀ z, HasDerivAt s (s z * b z) z ∧ HasDerivAt b (-(s z)^2) z

/-- Every signal and harmonic perturbation is a real pair, (x,y) and (p,q). -/
def Variation (s b x y p q : ℝ → ℝ) : Prop :=
  ∀ z, HasDerivAt x (b z * x z + s z * p z) z ∧
       HasDerivAt y (-b z * y z + s z * q z) z ∧
       HasDerivAt p (-2 * s z * x z) z ∧
       HasDerivAt q (-2 * s z * y z) z

/-- One nominal trajectory, with positive length and no signal zeros. -/
def Section (a B t u v : ℝ) (s b : ℝ → ℝ) : Prop :=
  0 < t ∧ Flow s b ∧ (∀ z, s z ≠ 0) ∧ s 0 = a ∧ b 0 = B ∧ s t = u ∧ b t = v

def sig (k E h z : ℝ) := k * E / cosh (h - E*z)
def pump (E h z : ℝ) := E * sinh (h - E*z) / cosh (h - E*z)

theorem path (k E h : ℝ) (hk : k^2 = 1) : Flow (sig k E h) (pump E h) := by
  intro z
  have c : cosh (h-E*z) ≠ 0 := (cosh_pos _).ne'
  have d : HasDerivAt (fun r : ℝ => h - E*r) (-E) z := by
    simpa using (((hasDerivAt_id' z).const_mul E).const_sub h)
  constructor
  · unfold sig pump
    convert (hasDerivAt_const z (k*E)).div d.cosh c using 1
    field_simp
    ring
  · unfold sig pump
    convert (d.sinh.const_mul E).div d.cosh c using 1
    field_simp
    linear_combination E^2 * (cosh_sq_sub_sinh_sq (h-E*z)) - E^2 * hk

theorem constant {f : ℝ → ℝ} (h : ∀ z, HasDerivAt f 0 z) (t : ℝ) :
    f t = f 0 :=
  is_const_of_deriv_eq_zero (fun z => (h z).differentiableAt) (fun z => (h z).deriv) t 0

def H (s b x p : ℝ → ℝ) (z : ℝ) := s z * x z + b z * p z
def J (s b y q : ℝ → ℝ) (z : ℝ) := 2*s z * b z * y z - (s z)^2*q z

/-- Four first integrals of the first variation, checked by differentiation. -/
theorem integrals {s b x y p q : ℝ → ℝ}
    (f : Flow s b) (nz : ∀ z, s z ≠ 0) (v : Variation s b x y p q) (t : ℝ) :
    H s b x p t = H s b x p 0 ∧ J s b y q t = J s b y q 0 ∧
    p t - b t * x t / s t + t * H s b x p t = p 0 - b 0 * x 0 / s 0 ∧
    2*s t*y t + b t*q t + t * J s b y q t = 2*s 0*y 0 + b 0*q 0 := by
  have dh : ∀ z, HasDerivAt (H s b x p) 0 z := by
    intro z
    obtain ⟨ds, db⟩ := f z
    obtain ⟨dx, _, dp, _⟩ := v z
    unfold H
    convert (ds.mul dx).add (db.mul dp) using 1
    ring
  have dj : ∀ z, HasDerivAt (J s b y q) 0 z := by
    intro z
    obtain ⟨ds, db⟩ := f z
    obtain ⟨_, dy, _, dq⟩ := v z
    unfold J
    convert (((ds.const_mul 2).mul db).mul dy).sub ((ds.pow 2).mul dq) using 1
    norm_num
    ring
  refine ⟨constant dh t, constant dj t, ?_, ?_⟩
  · have e : ∀ z, HasDerivAt (fun r => p r - b r * x r / s r + r * H s b x p r) 0 z := by
      intro z
      obtain ⟨ds, db⟩ := f z
      obtain ⟨dx, _, dp, _⟩ := v z
      convert (dp.sub ((db.mul dx).div ds (nz z))).add ((hasDerivAt_id' z).mul (dh z)) using 1
      unfold H
      simp only [Pi.mul_apply]
      field_simp [nz z]
      ring
    simpa using constant e t
  · have e : ∀ z, HasDerivAt (fun r => 2*s r*y r + b r*q r + r * J s b y q r) 0 z := by
      intro z
      obtain ⟨ds, db⟩ := f z
      obtain ⟨_, dy, _, dq⟩ := v z
      convert (((ds.const_mul 2).mul dy).add (db.mul dq)).add
        ((hasDerivAt_id' z).mul (dj z)) using 1
      unfold J
      ring
    simpa using constant e t

/-- A fixed harmonic input means p(0)=q(0)=0. Both signal responses vanish.
    The *same* argument works for negative signed launches. -/
def Stationary (s b : ℝ → ℝ) (t : ℝ) : Prop :=
  ∀ x y p q, Variation s b x y p q → p 0 = 0 → q 0 = 0 →
    x t = 0 ∧ y t = 0 ∧ b 0 * p t = -s 0 * x 0 ∧ s 0 * q t = -2*b 0 * y 0

theorem cancellation {a B t : ℝ} {s b : ℝ → ℝ}
    (r : Section a B t a (-B) s b) (bal : a^2 - B^2 - t*a^2*B = 0) :
    Stationary s b t := by
  obtain ⟨_, f, nz, sa, bb, st, bt⟩ := r
  have ha : a ≠ 0 := sa ▸ nz 0
  have pos : 0 < a^2+B^2 := by positivity
  intro x y p q v hp hq
  obtain ⟨h, j, l, m⟩ := integrals f nz v t
  rw [h] at l
  rw [j] at m
  simp only [H, J, st, bt, sa, bb, hp, hq, mul_zero, add_zero, sub_zero] at h j l m
  have l' : a*p t + B*x t + t*a^2*x 0 = -B*x 0 := by
    linear_combination (norm := (field_simp [ha]; ring)) a * l
  have j' : -2*B*y t - a*q t = 2*B*y 0 := by
    apply mul_left_cancel₀ ha
    linear_combination j
  have hx : x t = 0 := by
    apply mul_left_cancel₀ pos.ne'
    linear_combination a * h + B * l' + (x 0) * bal
  have hy : y t = 0 := by
    apply mul_left_cancel₀ (show 2*(a^2+B^2) ≠ 0 by positivity)
    linear_combination a * m - B * j' + (2*y 0) * bal
  refine ⟨hx, hy, ?_, ?_⟩
  · rw [sa, bb]
    rw [hx] at h
    linarith
  · rw [sa, bb]
    rw [hy] at j'
    linarith

/-- A parameterization of the calibration condition in terms of rapidity. -/
def balance (w : ℝ) := (1 - sinh w ^ 2) * cosh w - 2*w*sinh w

theorem positiveRoot : ∃ w : ℝ, 0 < w ∧ balance w = 0 := by
  have hi : 0 < arsinh 1 := arsinh_pos_iff.mpr one_pos
  have con : Continuous balance := by unfold balance; fun_prop
  have z : balance 0 = 1 := by simp [balance]
  have neg : balance (arsinh 1) < 0 := by
    simp only [balance, sinh_arsinh]
    linarith
  obtain ⟨w, hw, he⟩ := intermediate_value_Icc' hi.le con.continuousOn
    (show (0 : ℝ) ∈ Set.Icc (balance (arsinh 1)) (balance 0) from ⟨neg.le, by linarith⟩)
  exact ⟨w, lt_of_le_of_ne hw.1 (by intro e; rw [← e] at he; linarith), he⟩

def A : ℝ := √2 / 3
def seed : ℝ := 1 / √3
def w₁ : ℝ := arcosh (√(3/2))
def t₁ : ℝ := w₁ / seed
def t₂ (w : ℝ) := 2*w / (A*cosh w)
def B₂ (w : ℝ) := A*sinh w
def t₃ : ℝ := arcosh 3 / √2
def mark (v : Bool) : ℝ := if v then -1 else 1

theorem markSq (v : Bool) : mark v ^ 2 = 1 := by cases v <;> norm_num [mark]

theorem Apos : 0 < A := by unfold A; positivity
theorem seedpos : 0 < seed := by unfold seed; positivity
theorem w₁pos : 0 < w₁ := by
  apply arcosh_pos
  rw [Real.lt_sqrt (by norm_num)]
  norm_num

theorem arrive {k E h t a B u v : ℝ}
    (hk : k^2 = 1) (hE : 0 < E) (ht : 0 < t)
    (sa : k*E/cosh h = a) (bb : E*sinh h/cosh h = B)
    (st : k*E/cosh (h-E*t) = u) (bt : E*sinh (h-E*t)/cosh (h-E*t) = v) :
    Section a B t u v (sig k E h) (pump E h) := by
  have nk : k ≠ 0 := by intro e; simp [e] at hk
  refine ⟨ht, path k E h hk, ?_, ?_, ?_, st, bt⟩
  · intro z
    exact div_ne_zero (mul_ne_zero nk hE.ne') (cosh_pos _).ne'
  · simpa only [sig, mul_zero, sub_zero] using sa
  · simpa only [pump, mul_zero, sub_zero] using bb

theorem equalizer (k : ℝ) (hk : k^2=1) (u : ℝ) (hu : u = seed ∨ u = 3*seed) :
    ∃ s b v, Section (k*u) 0 t₁ (k*A) v s b := by
  have h : 1 < √((3:ℝ)/2) := by
    rw [Real.lt_sqrt (by norm_num)]
    norm_num
  have cw : cosh w₁ = √((3:ℝ)/2) := cosh_arcosh h.le
  have sq : cosh w₁ ^ 2 = 3 / 2 := by rw [cw, Real.sq_sqrt (by norm_num)]
  have ca : cosh (3*w₁) = 3 * cosh w₁ := by
    rw [cosh_three_mul]
    linear_combination 4 * cosh w₁ * sq
  have lev : A * cosh w₁ = seed := by
    have ap := Apos
    have sp := seedpos
    have hs : (A * cosh w₁)^2 = seed^2 := by
      rw [mul_pow, sq]
      unfold A seed
      rw [div_pow, div_pow, Real.sq_sqrt (by norm_num), Real.sq_sqrt (by norm_num)]
      norm_num
    nlinarith [mul_pos ap (cosh_pos w₁)]
  have sp := seedpos
  have up : 0 < u := by rcases hu with rfl|rfl <;> positivity
  refine ⟨sig k u 0, pump u 0, pump u 0 t₁, arrive hk up (div_pos w₁pos sp)
    (by simp) (by simp) ?_ rfl⟩
  rw [zero_sub, cosh_neg, div_eq_iff (cosh_pos _).ne']
  rcases hu with rfl|rfl
  · have e : seed*t₁ = w₁ := by unfold t₁; field_simp
    rw [e]
    linear_combination -k * lev
  · have e : 3*seed*t₁ = 3*w₁ := by unfold t₁; field_simp
    rw [e, ca]
    linear_combination -3*k * lev

theorem middle {w k : ℝ} (hw : 0 < w) (root : balance w = 0) (hk : k^2 = 1) :
    ∃ s b, Section (k*A) (B₂ w) (t₂ w) (k*A) (-B₂ w) s b ∧ Stationary s b (t₂ w) := by
  let E := A * cosh w
  have ep : 0 < E := mul_pos Apos (cosh_pos w)
  have e : w-E*t₂ w = -w := by
    change w - E*(2*w/E) = -w
    field_simp
    ring
  have s : k*E/cosh w = k*A := by unfold E; field_simp
  have b : E*sinh w/cosh w = B₂ w := by unfold E B₂; field_simp
  have ht : 0 < t₂ w := div_pos (by positivity) ep
  have r : Section (k*A) (B₂ w) (t₂ w) (k*A) (-B₂ w) (sig k E w) (pump E w) :=
    arrive hk ep ht s b (by rw [e, cosh_neg, s]) (by rw [e, cosh_neg, sinh_neg, mul_neg, neg_div, b])
  refine ⟨_, _, r, cancellation r ?_⟩
  rw [mul_pow, hk, one_mul]
  unfold t₂ B₂
  have ap := Apos
  unfold balance at root
  apply mul_right_cancel₀ (cosh_pos w).ne'
  linear_combination (norm := (field_simp; ring)) A^2 * root

theorem output (k : ℝ) (hk : k^2=1) :
    ∃ s b, Section (k*A) (4/3) t₃ (k*√2) 0 s b ∧ k*√2/√2 = k := by
  have h : cosh (arcosh 3) = 3 := cosh_arcosh (by norm_num)
  have hp : 0 < arcosh 3 := arcosh_pos (by norm_num)
  have sh : √2*sinh (arcosh 3) = 4 := by
    have z := cosh_sq_sub_sinh_sq (arcosh 3)
    rw [h] at z
    have ps := sinh_pos_iff.mpr hp
    have l : (√2 * sinh (arcosh 3))^2 = 16 := by
      rw [mul_pow, Real.sq_sqrt (by norm_num)]
      linarith
    nlinarith [mul_pos (show 0 < √2 by positivity) ps]
  have e : arcosh 3 - √2*t₃ = 0 := by unfold t₃; field_simp; ring
  have ht : 0 < t₃ := div_pos hp (by positivity)
  refine ⟨sig k (√2) (arcosh 3), pump (√2) (arcosh 3), ?_, by field_simp⟩
  apply arrive hk (by positivity) ht
  · rw [h]; unfold A; ring
  · rw [h, sh]
  · simp [e]
  · simp [e]

/-- Explicit solutions of the variational equations give non-vacuity for
    every input direction. The invariant coordinates may be arbitrary. -/
theorem directions {s b : ℝ → ℝ} (f : Flow s b) (nz : ∀ z, s z ≠ 0)
    (h j c r D : ℝ) :
    Variation s b
      (fun z => s z * (h - b z*(c-z*h)) / D)
      (fun z => (s z*(r-z*j) + b z*j/s z) / (2*D))
      (fun z => ((s z)^2*(c-z*h)+b z*h)/D)
      (fun z => (b z*(r-z*j)-j)/D) := by
  intro z
  obtain ⟨ds, db⟩ := f z
  have dc := ((hasDerivAt_id' z).mul_const h).const_sub c
  have dr := ((hasDerivAt_id' z).mul_const j).const_sub r
  refine ⟨?_, ?_, ?_, ?_⟩
  · convert (ds.mul ((db.mul dc).const_sub h)).div_const D using 1
    simp only [Pi.mul_apply]
    ring
  · convert ((ds.mul dr).add ((db.mul_const j).div ds (nz z))).div_const (2*D) using 1
    by_cases hd : D = 0
    · simp [hd]
    · field_simp [nz z]
      ring
  · convert (((ds.pow 2).mul dc).add (db.mul_const h)).div_const D using 1
    norm_num
    ring
  · convert ((db.mul dr).sub_const j).div_const D using 1
    by_cases hd : D = 0
    · simp [hd]
    · field_simp [nz z]
      ring

theorem variationExists {s b : ℝ → ℝ} (f : Flow s b) (nz : ∀ z, s z ≠ 0)
    (X Y : ℝ) :
    ∃ x y p q, Variation s b x y p q ∧ x 0 = X ∧ y 0 = Y ∧ p 0 = 0 ∧ q 0 = 0 := by
  have n := nz 0
  have ep : 0 < s 0 ^ 2 + b 0 ^ 2 := by positivity
  refine ⟨_, _, _, _, directions f nz (s 0*X) (2*s 0*b 0*Y)
    (-(b 0)*X/s 0) (2*s 0*Y) (s 0^2+b 0^2), ?_, ?_, ?_, ?_⟩ <;>
    simp only [zero_mul, sub_zero] <;> field_simp <;> ring

theorem zeroOut {a B t u v : ℝ} {s b x y p q : ℝ → ℝ}
    (r : Section a B t u v s b) (j : Variation s b x y p q)
    (hx : x 0 = 0) (hy : y 0 = 0) (hp : p 0 = 0) (hq : q 0 = 0) :
    x t = 0 ∧ y t = 0 := by
  obtain ⟨_, f, nz, _⟩ := r
  obtain ⟨h, i, l, m⟩ := integrals f nz j t
  rw [h] at l
  rw [i] at m
  simp [H, J, hx, hy, hp, hq] at h i l m
  have n := nz t
  have pos : 0 < s t^2+b t^2 := by positivity
  constructor
  · apply mul_left_cancel₀ pos.ne'
    linear_combination (norm := (field_simp; ring)) s t * h - b t * s t * l
  · apply mul_left_cancel₀ (show 2*s t*(s t^2+b t^2) ≠ 0 by positivity)
    linear_combination b t * i + (s t)^2 * m

def launch (a b : Bool) := -(mark a + mark b + 1)*seed

/-- A single calibration for all four words. Each output of the ideal
    balanced splitter is the same field s₃(t₃)/√2. -/
theorem exactNAND :
    ∃ w : ℝ, 0 < w ∧ balance w = 0 ∧ ∀ a b : Bool,
      ∃ s₁ b₁ s₂ b₂ s₃ b₃ v,
        Section (launch a b) 0 t₁ (mark (!(a && b))*A) v s₁ b₁ ∧
        Section (s₁ t₁) (B₂ w) (t₂ w) (s₁ t₁) (-B₂ w) s₂ b₂ ∧
        Section (s₂ (t₂ w)) (4/3) t₃ (mark (!(a && b))*√2) 0 s₃ b₃ ∧
        s₃ t₃/√2 = mark (!(a && b)) ∧ Stationary s₂ b₂ (t₂ w) := by
  obtain ⟨w, hw, root⟩ := positiveRoot
  refine ⟨w, hw, root, ?_⟩
  intro a b
  have shape : ∃ u : ℝ, launch a b = mark (!(a && b))*u ∧ (u = seed ∨ u = 3*seed) := by
    cases a <;> cases b
    · exact ⟨3*seed, by norm_num [launch,mark], .inr rfl⟩
    all_goals exact ⟨seed, by norm_num [launch,mark], .inl rfl⟩
  obtain ⟨u, hu, h⟩ := shape
  have hk := markSq (!(a && b))
  obtain ⟨s₁, b₁, v, r₁⟩ := equalizer _ hk u h
  obtain ⟨s₂, b₂, r₂, flat⟩ := middle hw root hk
  obtain ⟨s₃, b₃, r₃, split⟩ := output _ hk
  refine ⟨s₁,b₁,s₂,b₂,s₃,b₃,v, ?_, ?_, ?_, ?_, flat⟩
  · rwa [hu]
  · rwa [r₁.2.2.2.2.2.1]
  · rwa [r₂.2.2.2.2.2.1]
  · rwa [r₃.2.2.2.2.2.1]

/-- The middle and final sections, with both supplies held fixed, transmit
    zero first-order input perturbation in either output quadrature. -/
theorem stationaryOutput {w k : ℝ} {s b u v : ℝ → ℝ}
    (flat : Stationary s b (t₂ w)) (last : Section (s (t₂ w)) (4/3) t₃ (k*√2) 0 u v)
    {x y p q X Y P Q : ℝ → ℝ}
    (m : Variation s b x y p q) (fp : p 0 = 0) (fq : q 0 = 0)
    (n : Variation u v X Y P Q) (gp : P 0 = 0) (gq : Q 0 = 0)
    (ix : X 0 = x (t₂ w)) (iy : Y 0 = y (t₂ w)) :
    X t₃/√2 = 0 ∧ Y t₃/√2 = 0 := by
  obtain ⟨hx, hy, _⟩ := flat _ _ _ _ m fp fq
  obtain ⟨x0, y0⟩ := zeroOut last n (ix.trans hx) (iy.trans hy) gp gq
  simp [x0, y0]

/-- Real and imaginary components of the full complex equations. -/
def ComplexFlow (a c d e : ℝ → ℝ) : Prop :=
  ∀ z, HasDerivAt a (a z * d z + c z * e z) z ∧
       HasDerivAt c (a z * e z - c z * d z) z ∧
       HasDerivAt d (c z^2 - a z^2) z ∧
       HasDerivAt e (-2*a z*c z) z

def power (a c d e : ℝ → ℝ) (z : ℝ) := a z^2 + c z^2 + d z^2 + e z^2

theorem conserved {a c d e : ℝ → ℝ} (f : ComplexFlow a c d e) (t : ℝ) :
    power a c d e t = power a c d e 0 := by
  apply constant
  intro z
  obtain ⟨da, dc, dd, de⟩ := f z
  unfold power
  convert (((da.pow 2).add (dc.pow 2)).add (dd.pow 2)).add (de.pow 2) using 1
  norm_num
  ring

def W (x y p q : ℝ) := 2*(x^2+y^2)+p^2+q^2
def dot (x y p q : ℝ) := (x^2-y^2)*p + 2*x*y*q
def weight (x y p q : ℝ → ℝ) (z : ℝ) := W (x z) (y z) (p z) (q z)
def rate (x y p q X Y P Q : ℝ) := 4*(X*(x*p+y*q)+Y*(x*q-y*p))+2*(P*(y^2-x^2)-2*Q*x*y)

theorem dWeight {x y p q : ℝ → ℝ} {z a b c d : ℝ}
    (hx : HasDerivAt x a z) (hy : HasDerivAt y b z)
    (hp : HasDerivAt p c z) (hq : HasDerivAt q d z) :
    HasDerivAt (weight x y p q) (4*(x z*a+y z*b)+2*(p z*c+q z*d)) z := by
  unfold weight W
  convert (((((hx.pow 2).add (hy.pow 2)).const_mul 2).add (hp.pow 2)).add (hq.pow 2)) using 1
  norm_num
  ring

theorem dotBound (x y p q : ℝ) (hp : p^2 ≤ 16) (hq : q^2 ≤ 16) :
    dot x y p q ≤ 8*(x^2+y^2) := by
  have a : 0 ≤ 4-p := by nlinarith
  have b : 0 ≤ 4+p := by nlinarith
  have c : 0 ≤ 4-q := by nlinarith
  have d : 0 ≤ 4+q := by nlinarith
  unfold dot
  linarith only [mul_nonneg a (sq_nonneg x), mul_nonneg b (sq_nonneg y),
    mul_nonneg c (sq_nonneg (x+y)), mul_nonneg d (sq_nonneg (x-y))]

theorem rateBound (x y p q X Y P Q : ℝ) :
    rate x y p q X Y P Q ≤ W X Y P Q + W x y p q ^ 2 := by
  have gap : W x y p q ^ 2 - 2*W (x*p+y*q) (x*q-y*p) (y^2-x^2) (-2*x*y) =
      2*(x^2+y^2)^2 + (p^2+q^2)^2 := by unfold W; ring
  have pos : ∀ a b c d, 0 ≤ W a b c d := by intros; unfold W; positivity
  have sq : rate x y p q X Y P Q ≤ W X Y P Q + W (x*p+y*q) (x*q-y*p) (y^2-x^2) (-2*x*y) := by
    have h := pos (X-(x*p+y*q)) (Y-(x*q-y*p)) (P-(y^2-x^2)) (Q+2*x*y)
    unfold rate W at *
    linarith only [h]
  linarith only [sq, gap, sq_nonneg (x^2+y^2), sq_nonneg (p^2+q^2),
    pos (x*p+y*q) (x*q-y*p) (y^2-x^2) (-2*x*y)]

theorem comparison {f : ℝ → ℝ} (c : ℝ)
    (h : ∀ z, ∃ d : ℝ, HasDerivAt f d z ∧ d ≤ c*f z)
    {t : ℝ} (ht : 0 ≤ t) : f t ≤ exp (c*t)*f 0 := by
  choose d hd le using h
  have ant : Antitone (fun z => exp (-c*z)*f z) := by
    apply antitone_of_hasDerivAt_nonpos
      (f' := fun z => exp (-c*z)*(d z-c*f z))
    · intro z
      convert (((hasDerivAt_id' z).const_mul (-c)).exp.mul (hd z)) using 1
      ring
    · intro z
      exact mul_nonpos_of_nonneg_of_nonpos (exp_pos _).le (sub_nonpos.mpr (le z))
  have u := ant ht
  simp only [mul_zero, exp_zero, one_mul, neg_mul, exp_neg] at u
  exact (inv_mul_le_iff₀ (exp_pos _)).mp u

/-- Rate bounds for a complex displacement from a real nominal solution
    and the difference left after subtracting its first variation. -/
theorem estimates {s b a c d e X Y P Q : ℝ → ℝ}
    (f : Flow s b) (g : ComplexFlow a c d e) (v : Variation s b X Y P Q)
    (z : ℝ) (hb : b z ^ 2 ≤ 16) (hd : d z ^ 2 ≤ 16) (he : e z ^ 2 ≤ 16) :
    let u := weight (a-s) c (d-b) e
    let r := weight (a-s-X) (c-Y) (d-b-P) (e-Q)
    (∃ m, HasDerivAt u m z ∧ m ≤ 16 * u z) ∧
    (∃ n, HasDerivAt r n z ∧ n ≤ 17 * r z + (u z)^2) := by
  intro u r
  obtain ⟨ds,db⟩ := f z
  obtain ⟨da,dc,dd,de⟩ := g z
  obtain ⟨dx,dy,dp,dq⟩ := v z
  constructor
  · refine ⟨_, dWeight (da.sub ds) dc (dd.sub db) de, ?_⟩
    have h1 := dotBound (a z-s z) (c z) (b z) 0 hb (by norm_num)
    have h2 := dotBound (a z-s z) (c z) (d z) (e z) hd he
    simp only [u, weight, W, dot, Pi.sub_apply] at *
    linarith only [h1,h2,sq_nonneg (d z-b z),sq_nonneg (e z)]
  · refine ⟨_, dWeight ((da.sub ds).sub dx) (dc.sub dy) ((dd.sub db).sub dp) (de.sub dq), ?_⟩
    have h1 := dotBound (a z-s z-X z) (c z-Y z) (b z) 0 hb (by norm_num)
    have h2 := rateBound (a z-s z) (c z) (d z-b z) (e z)
      (a z-s z-X z) (c z-Y z) (d z-b z-P z) (e z-Q z)
    simp only [u, r, rate, weight, W, dot, Pi.sub_apply] at *
    linarith only [h1,h2,sq_nonneg (d z-b z-P z),sq_nonneg (e z-Q z)]

theorem regularBounds {s b a c d e : ℝ → ℝ} (f : Flow s b) (g : ComplexFlow a c d e)
    (base : s 0^2 + b 0^2 ≤ 16) (pert : power a c d e 0 ≤ 16) (z : ℝ) :
    b z^2 ≤ 16 ∧ d z^2 ≤ 16 ∧ e z^2 ≤ 16 := by
  have h := (conserved g z).le.trans pert
  have i : ComplexFlow s (fun _ => 0) b (fun _ => 0) := by
    intro x
    obtain ⟨ds,db⟩ := f x
    simp only [zero_mul, mul_zero, add_zero, sub_zero, ne_eq, OfNat.ofNat_ne_zero,
      not_false_eq_true, zero_pow, zero_sub]
    exact ⟨ds, hasDerivAt_const x 0, db, hasDerivAt_const x 0⟩
  have j := conserved i z
  simp only [power] at h j
  refine ⟨?_, ?_, ?_⟩ <;>
    linarith [sq_nonneg (s z),sq_nonneg (a z),sq_nonneg (c z),sq_nonneg (d z),sq_nonneg (e z)]

/-- Nearby *nonlinear* solutions, under a loose power ceiling. The constants
    are for differentiability only. Both harmonic inputs are fixed. -/
theorem quadraticTransfer {s b a c d e : ℝ → ℝ} {t : ℝ}
    (ht : 0 < t) (f : Flow s b) (nz : ∀ z, s z ≠ 0)
    (g : ComplexFlow a c d e) (base : s 0^2 + b 0^2 ≤ 16)
    (pert : power a c d e 0 ≤ 16) (hd : d 0 = b 0) (he : e 0 = 0)
    (flat : Stationary s b t) :
    2*((a t-s t)^2+c t^2) ≤ exp (33*t)*(2*((a 0-s 0)^2+c 0^2))^2 := by
  obtain ⟨X,Y,P,Q,v,hx,hy,hp,hq⟩ := variationExists f nz (a 0 - s 0) (c 0)
  let u := weight (a-s) c (d-b) e
  let r := weight (a-s-X) (c-Y) (d-b-P) (e-Q)
  let L := fun z => r z + (u z)^2
  have un : ∀ z, 0 ≤ u z := by intro z; unfold u weight W; positivity
  have rn : ∀ z, 0 ≤ r z := by intro z; unfold r weight W; positivity
  have rateL : ∀ z, ∃ D : ℝ, HasDerivAt L D z ∧ D ≤ 33 * L z := by
    intro z
    obtain ⟨hb, hD, hE⟩ := regularBounds f g base pert z
    obtain ⟨⟨m, dm, ub⟩, ⟨n, dn, rb⟩⟩ := estimates f g v z hb hD hE
    change HasDerivAt u m z at dm
    change HasDerivAt r n z at dn
    change n ≤ 17 * r z + (u z)^2 at rb
    change m ≤ 16 * u z at ub
    refine ⟨_, dn.add (dm.pow 2), ?_⟩
    norm_num [L]
    linarith only [rb, rn z, mul_le_mul_of_nonneg_left ub (un z)]
  have comp := comparison 33 rateL ht.le
  have l0 : L 0 = (2*((a 0-s 0)^2+c 0^2))^2 := by
    simp [L,r,u,weight,W,hd,he,hx,hy,hp,hq]
  rw [l0] at comp
  refine le_trans ?_ comp
  obtain ⟨x0, y0, _⟩ := flat _ _ _ _ v hp hq
  have nonneg := sq_nonneg (u t)
  unfold L r
  simp only [weight,W,Pi.sub_apply,x0,y0,sub_zero]
  linarith only [nonneg, sq_nonneg (d t-b t-P t), sq_nonneg (e t-Q t)]

theorem ordinaryTransfer {s b a c d e : ℝ → ℝ} {t : ℝ}
    (ht : 0 < t) (f : Flow s b) (nz : ∀ z, s z ≠ 0)
    (g : ComplexFlow a c d e) (base : s 0^2 + b 0^2 ≤ 16)
    (pert : power a c d e 0 ≤ 16) (hd : d 0 = b 0) (he : e 0 = 0) :
    2*((a t-s t)^2+c t^2) ≤ exp (16*t)*(2*((a 0-s 0)^2+c 0^2)) := by
  obtain ⟨X,Y,P,Q,v,_⟩ := variationExists f nz 0 0
  have rateU : ∀ z, ∃ m, HasDerivAt (weight (a-s) c (d-b) e) m z ∧
      m ≤ 16 * weight (a-s) c (d-b) e z := by
    intro z
    obtain ⟨hb, hD, hE⟩ := regularBounds f g base pert z
    exact (estimates f g v z hb hD hE).1
  have comp := comparison 16 rateU ht.le
  simp [weight,W,hd,he] at comp
  linarith only [comp, sq_nonneg (d t-b t), sq_nonneg (e t)]

/-- x and y are twice the squared complex signal errors at the endpoints.
    Supplies are fixed at their real setpoints. -/
def Nearby (s b : ℝ → ℝ) (t x y : ℝ) : Prop :=
  ∃ a c d e, ComplexFlow a c d e ∧ s 0^2+b 0^2 ≤ 16 ∧ power a c d e 0 ≤ 16 ∧
    d 0 = b 0 ∧ e 0 = 0 ∧ x = 2*((a 0-s 0)^2+c 0^2) ∧ y = 2*((a t-s t)^2+c t^2)

/-- A genuinely nonlinear statement. The same incoming field discrepancy
    enters the next section directly. Each split error is half the final
    W-value in these units. The coefficient is deliberately conservative. -/
theorem quadraticCascade {s b S B u v : ℝ → ℝ} {t T l x y z w : ℝ}
    {a₁ a₂ a₃ a₄ b₁ b₂ b₃ c₁ c₂ c₃ : ℝ}
    (r₁ : Section a₁ b₁ t a₂ c₁ s b) (r₂ : Section a₂ b₂ T a₃ c₂ S B)
    (r₃ : Section a₃ b₃ l a₄ c₃ u v) (flat : Stationary S B T)
    (n₁ : Nearby s b t x y) (n₂ : Nearby S B T y z) (n₃ : Nearby u v l z w) :
    w ≤ exp (16*l) * (exp (33*T) * (exp (16*t) * x)^2) := by
  have one : y ≤ exp (16*t) * x := by
    obtain ⟨a,c,d,e,g,h,i,j,k,m,n⟩ := n₁
    rw [m,n]
    exact ordinaryTransfer r₁.1 r₁.2.1 r₁.2.2.1 g h i j k
  have yn : 0 ≤ y := by
    obtain ⟨a,c,d,e,_,_,_,_,_,_,n⟩ := n₁
    rw [n]
    positivity
  have two : z ≤ exp (33*T) * y^2 := by
    obtain ⟨a,c,d,e,g,h,i,j,k,m,n⟩ := n₂
    rw [m,n]
    exact quadraticTransfer r₂.1 r₂.2.1 r₂.2.2.1 g h i j k flat
  have three : w ≤ exp (16*l) * z := by
    obtain ⟨a,c,d,e,g,h,i,j,k,m,n⟩ := n₃
    rw [m,n]
    exact ordinaryTransfer r₃.1 r₃.2.1 r₃.2.2.1 g h i j k
  exact three.trans (mul_le_mul_of_nonneg_left
    (two.trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ yn one 2) (exp_pos _).le))
    (exp_pos _).le)

/-- Common rotations give a control in which the supplies also move.
    The fundamental rotates by c+i d and the harmonic by its square. -/
theorem rotate {s b : ℝ → ℝ} (f : Flow s b) {c d : ℝ} (unit : c^2 + d^2 = 1) :
    ComplexFlow (fun z => c*s z) (fun z => d*s z)
      (fun z => (c^2-d^2)*b z) (fun z => 2*c*d*b z) := by
  intro z
  obtain ⟨ds,db⟩ := f z
  refine ⟨?_, ?_, ?_, ?_⟩
  · convert ds.const_mul c using 1
    linear_combination c*s z*b z * unit
  · convert ds.const_mul d using 1
    linear_combination d*s z*b z * unit
  · convert db.const_mul (c^2-d^2) using 1
    ring
  · convert db.const_mul (2*c*d) using 1
    ring

#print axioms path
#print axioms constant
#print axioms integrals
#print axioms cancellation
#print axioms positiveRoot
#print axioms markSq
#print axioms Apos
#print axioms seedpos
#print axioms w₁pos
#print axioms arrive
#print axioms equalizer
#print axioms middle
#print axioms output
#print axioms directions
#print axioms variationExists
#print axioms zeroOut
#print axioms exactNAND
#print axioms stationaryOutput
#print axioms conserved
#print axioms dWeight
#print axioms dotBound
#print axioms rateBound
#print axioms comparison
#print axioms estimates
#print axioms regularBounds
#print axioms quadraticTransfer
#print axioms ordinaryTransfer
#print axioms quadraticCascade
#print axioms rotate

end Optical
end
