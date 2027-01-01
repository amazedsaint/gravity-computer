import Std

/- Arithmetic checks for docs/SelfCertificate.md after clearing denominators.
   The reduction to a polynomial, radial estimates, quadrature theorem and
   directed interval evaluation are outside this file. In particular the
   hexadecimal endpoints below are inputs from that computation. -/
namespace SelfCertificate

-- 2.12 < rho < 2.13 where rho^2 = 9/2. In thousandths,
-- 620 < r <= 1625 and 495 < l <= 1500. Check the 0.51 bound
-- for |8r/9-1| and |l-1|, and 1/2 < r,l/lambda < 2.
theorem geometry :
    2*212^2 < 9*100^2 ∧ 9*100^2 < 2*213^2 ∧
    2120-1500 = 620 ∧ 2120-1625 = 495 ∧
    490*9 < 620*8 ∧ 1625*8 < 1510*9 ∧ 490 < 495 ∧ 1500 < 1510 ∧
    500 < 620 ∧ 1625 < 2000 ∧ 875 < 2*495 ∧ 1500 < 2*875 :=
  by decide +kernel

-- Norm bounds for the active radial branches, receiver scaling and
-- normalization. Last line bounds each normalized cube integrand.
theorem size :
    4*5 < 9*3 ∧ 30+3+20 < 2*30 ∧
    2*2^11*3 < 31680 ∧ 2*2^10*(1+3) < 6*1440 ∧
    8^6 < 3*7^6 ∧ 3*6*10^4 < 2*10^5 ∧
    4*8*27521968357125 < 200*9*7*137438953472 ∧
    148*(2*10^8)*3^11*(2*10^5)^3*4*200 < 10^40 :=
  by decide +kernel

theorem degree :
    3*22+3*8+22+2 ≤ 120 ∧ 120+360 ≤ 2*248-1 := by decide +kernel

def falling (n : Nat) : Nat → Nat
  | 0 => 1
  | j+1 => (n-j)*falling n j

-- Relative tail <= (151/100)^25 * binom(385,24) * (51/100)^361 * (5/2).
theorem tail :
    51*386*5 < 3*100*362 ∧
    151^25 * falling 385 24 * 51^361 * 5 * 10^63 <
      6 * falling 24 24 * 100^386 ∧
    2*3*10^40*3*10^22 < 2*10^63 :=
  by decide +kernel

-- Common denominator 2^87 for the weighted sum bounds. Allow an
-- additional 2/10^22 on each side for the quadrature remainder.
theorem endpoints :
    (46074*10^7+2)*2^87 < 0x195466cdb4ad76*10^22 ∧
    0x195466cdb4ad76 < 0x195466cdb82934 ∧
    0x195466cdb82934*10^22+2*2^87 < 46075*10^7*2^87 :=
  by decide +kernel

#print axioms geometry
#print axioms size
#print axioms degree
#print axioms tail
#print axioms endpoints
end SelfCertificate
