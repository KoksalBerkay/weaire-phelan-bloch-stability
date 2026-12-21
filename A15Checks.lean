import Init
namespace A15Checks

theorem cubeRootBracket :
    (12599210498948730 : Nat)^3 < 2*(10:Nat)^48 ∧
    2*(10:Nat)^48 < (12599210498948734:Nat)^3 := by decide

theorem faceNormBrackets :
    (2236067977499789:Nat)^2 < 5*(10:Nat)^30 ∧
    5*(10:Nat)^30 < (2236067977499792:Nat)^2 ∧
    (2449489742783177:Nat)^2 < 6*(10:Nat)^30 ∧
    6*(10:Nat)^30 < (2449489742783180:Nat)^2 := by decide

def fac : Nat → Nat
 | 0 => 1
 | n+1 => (n+1)*fac n

theorem exponentialTail :
    257*(6401:Nat)^44*49000*(10:Nat)^22 <
      (1000:Nat)^44*fac 48*(49000-6401) := by decide

-- After multiplication by 8*20^2*1000 or 8*40^2*1000, respectively.
theorem interpolationMargins :
    (248*8*20^2 : Nat) > 3*260*1000 ∧
    300*(248*8*20^2 - 3*260*1000 : Nat) > 8*20^2*1000 ∧
    (70*8*40^2 : Nat) > 3*260*1000 ∧
    300*(70*8*40^2 - 3*260*1000 : Nat) > 8*40^2*1000 := by decide

theorem boxCount : 3056+3664 = (6720:Nat) ∧ 8*3664 = (29312:Nat) := by decide

#print axioms cubeRootBracket
#print axioms faceNormBrackets
#print axioms exponentialTail
#print axioms interpolationMargins
#print axioms boxCount
end A15Checks

namespace A15Checks
-- Sum from j=0 through 43 with common denominator 100^43 * 47!.
def majorant : Nat → Nat
  | 0 => 0
  | j+1 => majorant j + 259*641^j*100^(43-j)*(fac 47 / fac (j+4))

theorem seriesMass :
    (401:Nat)^4 < 259*100^4 ∧ majorant 44 < 83*100^43*fac 47 := by
  decide +kernel

-- The exponents on the geometric roots and the contracted radial interval.
theorem kernelSizes :
    (4001:Nat)^4 < 257*1000^4 ∧ (1601:Nat)^4 < 658*10^10 ∧
    4^3 < 17*6 ∧ (4:Nat)^4 < 17*24 := by decide

-- Row uncertainty at 237 offsets. Units of 10^-13, with both sides doubled.
theorem rowAllowance :
    (237*32:Nat)*(75*30000+2*17*3751) < 2*91*10^8 := by decide

-- Roundoff in 300 operations, compared with 4*10^-14.
theorem roundBudget :
    (300:Nat)*10^14 < 4*(2^53-300) ∧
    (83:Nat)*4*658 < 3*10^5 ∧
    (91:Nat)*10^3+2*100+1 < 2*10^5 := by decide

-- 1/300 times 2/5 times 1/4.
theorem physicalFactor : (300:Nat)*5*4 = 2*3000 := by decide

theorem gridSize : (32:Nat)*(20*21/2)=6720 ∧ 65*41^2=(109265:Nat) := by decide

#print axioms seriesMass
#print axioms kernelSizes
#print axioms rowAllowance
#print axioms roundBudget
#print axioms physicalFactor
#print axioms gridSize
end A15Checks
