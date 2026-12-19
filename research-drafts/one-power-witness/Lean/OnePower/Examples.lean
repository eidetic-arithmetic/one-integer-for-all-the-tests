import OnePower.Sums

open PresburgerPowers
namespace OnePower

/-- The guard must reject the zero remainder, independently of the inner formula. -/
theorem zero_remainder (k : ℕ) (φ : MatrixTest) :
    ¬ checkTen 3 2 k unrestricted φ 1 := by
  intro h
  have bad := (h 3 2 1 ⟨1, by norm_num⟩ ⟨1, by norm_num⟩ (one_pow 2)
    trivial trivial trivial (by norm_num [Det])).1
  norm_num at bad

set_option exponentiation.threshold 400 in
/-- The address in Reid's Remark 7.2, followed by our padding and pair reading. -/
theorem example_readout :
    Det 3 2 (2^339) (3^214) (2^336) ∧
    Leading 2 (2^332) (3^214 - 2^339 - 2^336) ∧
    (2:ℚ)^4 * 2^332 = 2^336 ∧
    padding 3 2 5 ∧
    read 3 2 false (term 3 2 344) (term 3 2 345) = 2^344 ∧
    (2:ℚ)^344 / 2^5 = 2^339 := by
  refine ⟨?_, ⟨⟨332, rfl⟩, ?_, ?_⟩, ?_, ?_, ?_, ?_⟩ <;>
    norm_num [Det, padding, read, term]

end OnePower
