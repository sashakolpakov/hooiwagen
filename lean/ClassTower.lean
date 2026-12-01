import Mathlib.GroupTheory.OrderOfElement

/-!
The algebraic core of WITTPIC_ALLOCATION.md.

For ideal class extension E and norm N in degree d, the mathematical
instantiation has N(E(x)) = x^d. Here that identity is an explicit
hypothesis: this file does not construct number fields, their ideal class
groups, or their norm maps. It proves the persistence and binary-domain
claims from the stated algebraic data, without new axioms.
-/

namespace Rumor.ClassTower

variable {G H : Type*} [Group G] [Group H]

theorem eq_one_of_coprime_powers (x : G) (m d : ℕ)
    (hm : x ^ m = 1) (hd : x ^ d = 1) (hcoprime : Nat.Coprime m d) :
    x = 1 := by
  have horder : orderOf x ∣ Nat.gcd m d :=
    Nat.dvd_gcd (orderOf_dvd_of_pow_eq_one hm) (orderOf_dvd_of_pow_eq_one hd)
  have hgcd : Nat.gcd m d = 1 := hcoprime
  rw [hgcd] at horder
  exact orderOf_eq_one_iff.mp (Nat.dvd_one.mp horder)

theorem extension_kernel_coprime (extend : G →* H) (norm : H →* G)
    (x : G) (m d : ℕ) (hm : x ^ m = 1)
    (hcompat : norm (extend x) = x ^ d) (hcoprime : Nat.Coprime m d)
    (hkill : extend x = 1) : x = 1 := by
  have hd : x ^ d = 1 := by
    rw [← hcompat, hkill, map_one]
  exact eq_one_of_coprime_powers x m d hm hd hcoprime

theorem odd_class_survives_power_two (extend : G →* H) (norm : H →* G)
    (x : G) (m k : ℕ) (hm : x ^ m = 1) (hne : x ≠ 1)
    (hodd : Nat.Coprime m 2)
    (hcompat : norm (extend x) = x ^ (2 ^ k)) :
    extend x ≠ 1 := by
  intro hkill
  exact hne (extension_kernel_coprime extend norm x m (2 ^ k) hm hcompat
    (Nat.Coprime.pow_right k hodd) hkill)

theorem order_seventeen_survives (extend : G →* H) (norm : H →* G)
    (x : G) (k : ℕ) (hpow : x ^ 17 = 1) (hne : x ≠ 1)
    (hcompat : norm (extend x) = x ^ (2 ^ k)) :
    extend x ≠ 1 :=
  odd_class_survives_power_two extend norm x 17 k hpow hne
    (by decide) hcompat

theorem no_order_two_image (f : G →* H) (a : G) (c : H)
    (ha : a ^ 2 = 1) (hc : c ^ 17 = 1) (hne : c ≠ 1) :
    f a ≠ c := by
  intro hmap
  have hc2 : c ^ 2 = 1 := by
    rw [← hmap, ← map_pow, ha, map_one]
  exact hne (eq_one_of_coprime_powers c 17 2 hc hc2 (by decide))

end Rumor.ClassTower
