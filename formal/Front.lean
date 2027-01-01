import Std
/- At width 7/8 the two incident normals are (±12,5,0)/13.
   Check the full leading contractions using integers after clearing 2*13^5.
   The angular integral, the PDE reduction and the asymptotics are on paper. -/
namespace Front

abbrev Vec := Nat → Int
abbrev Mat := Nat → Nat → Int
def X : Vec := fun i => if i = 0 then 1 else 0
def Y : Vec := fun i => if i = 1 then 1 else 0
def Z : Vec := fun i => if i = 2 then 1 else 0
def nL : Vec := fun i => 12 * X i + 5 * Y i
def nR : Vec := fun i => -12 * X i + 5 * Y i
def jL : Vec := fun i => -5 * X i + 12 * Y i
def jR : Vec := fun i => -5 * X i - 12 * Y i
def A : Mat := fun i j => jL i * Z j + Z i * jL j
def B : Mat := fun i j => jR i * jR j - 169 * Z i * Z j
def P : Mat := fun i j => X i * Z j + Z i * X j
def G (n : Vec) (h : Mat) (k i j : Nat) : Int :=
  n i * h j k + n j * h i k - n k * h i j
def sum3 (f : Nat → Int) : Int := f 0 + f 1 + f 2
def contract (f : Nat → Nat → Nat → Int) : Int :=
  sum3 fun i => sum3 fun j => -(P i j) * (sum3 fun m => f i j m)

set_option maxHeartbeats 2500000
set_option maxRecDepth 4096

theorem leftTerm :
    contract (fun i j m => sum3 fun k => A k m * nR k * G nR B m i j) =
    -4*12^2*5*13^2 := by decide +kernel

theorem rightTerm :
    contract (fun i j m => sum3 fun k => B k m * nL k * G nL A m i j) =
    -4*12^2*5*13^2 := by decide +kernel

theorem connections :
    contract (fun i j m => sum3 fun k => G nL A k j m * G nR B m i k) =
    -4*12^2*5*13^2 := by decide +kernel

theorem velocities :
    contract (fun i j m => 338 * A i m * B m j) =
    -4*12^2*5*13^2 := by decide +kernel

-- Common factorial moments convert h_L * d²h_R
-- and dh_L * dh_R to the same positive weight.
theorem moment :
    56 * 40320 * 720 =
    64 * 5040 * 5040 := by decide

theorem contactGeometry :
    12^2 + 5^2 = (13:Nat)^2 ∧ 5+7 = (12:Nat) ∧
    13 - 8 = (5:Nat) ∧ 12^2 > (5:Nat)^2 := by decide

-- Bounds after dividing by the positive common scale and clearing denominators.
-- C represents self bias. l,r are signed linear terms, m is the mixed response.
theorem signWindow (c l r m scale : Int)
    (_pos : 0 < scale)
    (hc : -scale ≤ 8*c ∧ 8*c ≤ scale)
    (hl : -9*scale ≤ 8*l ∧ 8*l ≤ -7*scale)
    (hr : -9*scale ≤ 8*r ∧ 8*r ≤ -7*scale)
    (hm : 7*scale ≤ 8*m ∧ 8*m ≤ 9*scale) :
    2*(c+l+r+m) ≤ -scale ∧ 2*(c+l-r-m) ≤ -scale ∧
    2*(c-l+r-m) ≤ -scale ∧ 5*scale ≤ 2*(c-l-r+m) := by omega

#print axioms leftTerm
#print axioms rightTerm
#print axioms connections
#print axioms velocities
#print axioms moment
#print axioms contactGeometry
#print axioms signWindow
end Front
