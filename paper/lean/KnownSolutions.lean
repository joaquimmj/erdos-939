import Mathlib

/-! Kernel-checked arithmetic facts about the two known r = 5 solutions of Erdős #939
(Kitamura 2026, Cambie 2026). Run from `lean/`: `lake env lean ../paper/lean/KnownSolutions.lean`. -/

-- Kitamura: 2^5·17^6 + 7^11 + 2^5·3^6·7^8 = 3^7·13^7
example : 2^5 * 17^6 + 7^11 + 2^5 * 3^6 * 7^8 = 3^7 * 13^7 := by norm_num
example : (2^5 * 17^6 : ℕ) = 772402208 ∧ (7^11 : ℕ) = 1977326743 ∧
    (2^5 * 3^6 * 7^8 : ℕ) = 134481277728 ∧ (3^7 * 13^7 : ℕ) = 137231006679 := by norm_num
example : Nat.gcd (Nat.gcd 772402208 1977326743) 134481277728 = 1 := by norm_num

-- Cambie: 2^8·3^10·5^7 + 2^12·23^6 + 11^5·13^5 = 3^7·61^5
example : 2^8 * 3^10 * 5^7 + 2^12 * 23^6 + 11^5 * 13^5 = 3^7 * 61^5 := by norm_num
example : (2^8 * 3^10 * 5^7 : ℕ) = 1180980000000 ∧ (2^12 * 23^6 : ℕ) = 606355001344 ∧
    (11^5 * 13^5 : ℕ) = 59797108943 ∧ (3^7 * 61^5 : ℕ) = 1847132110287 := by norm_num
example : Nat.gcd (Nat.gcd 1180980000000 606355001344) 59797108943 = 1 := by norm_num

-- the bases are prime, so every term is 5-powerful (all exponents >= 5)
example : Nat.Prime 2 ∧ Nat.Prime 3 ∧ Nat.Prime 5 ∧ Nat.Prime 7 ∧ Nat.Prime 11 ∧
    Nat.Prime 13 ∧ Nat.Prime 17 ∧ Nat.Prime 23 ∧ Nat.Prime 61 := by norm_num

-- the K = 4 identity over Q(√5), checked as a polynomial identity with s^2 = 5 substituted
example (X Y s : ℚ) (hs : s ^ 2 = 5) :
    5 * s * Y * ((X + Y)^5 + (X - Y)^5) = X * ((X + s*Y)^5 - (X - s*Y)^5) := by
  linear_combination (-2 * X * Y^3 * s * (10 * X^2 + Y^2 * s^2 + 5 * Y^2)) * hs
