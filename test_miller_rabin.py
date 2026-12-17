"""idea: https://en.wikipedia.org/wiki/Miller-Rabin_primality_test"""
import pytest

from miller_rabin import perform_the_miller_rabin_algorithm

@pytest.mark.parametrize(
    "prime_candidate, expected_result",
    [
        (0, False),
        (1, False),
        (2, True),
        (3, True),
        (5, True),
        (7, True),
        (11, True),
        (13, True),
        (17, True),
        (19, True),
        (23, True),
        (29, True),
        (31, True),
        (9, False),
        (49, False),
        (121, False),
        (561, False),
        (1105, False),
        (1367, True),
        (1368, False),
        (1369, False),
        (1370, False),
        (1527, False)
    ],
)
def test_small_prime_prefiltering_and_trivial_exiting_cases(
    prime_candidate: int,
    expected_result: bool,
) -> None:
    assert perform_the_miller_rabin_algorithm(
        prime_candidate=prime_candidate,
    ) == expected_result


@pytest.mark.parametrize(
    "prime_candidate, expected_result",
    [
        # Mersenne primes
        pytest.param(2**61 - 1, True, id="mersenne-prime-61"),
        pytest.param(2**89 - 1, True, id="mersenne-prime-89"),
        pytest.param(2**107 - 1, True, id="mersenne-prime-107"),
        pytest.param(2**127 - 1, True, id="mersenne-prime-127"),
        pytest.param(2**521 - 1, True, id="mersenne-prime-521"),
        pytest.param(2**607 - 1, True, id="mersenne-prime-607"),
        pytest.param(2**1279 - 1, True, id="mersenne-prime-1279"),
        pytest.param(2**2203 - 1, True, id="mersenne-prime-2203"),
        pytest.param(2**2281 - 1, True, id="mersenne-prime-2281"),
        # Non-Mersenne primes
        pytest.param(2**255 - 19, True, id="curve25519-prime"),
        pytest.param(2**448 - 2**224 - 1, True, id="curve448-prime"),
        # Squares of large primes
        pytest.param((2**89 - 1) ** 2, False, id="square-of-mersenne-prime-89"),
        pytest.param((2**127 - 1) ** 2, False, id="square-of-mersenne-prime-127"),
        pytest.param((2**255 - 19) ** 2, False, id="square-of-curve25519-prime"),
        pytest.param((2**521 - 1) ** 2, False, id="square-of-mersenne-prime-521"),
        pytest.param((2**1279 - 1) ** 2, False, id="square-of-mersenne-prime-1279"),
        # Products of distinct large primes
        pytest.param(
            (2**89 - 1) * (2**107 - 1),
            False,
            id="product-of-mersenne-primes-89-and-107",
        ),
        pytest.param(
            (2**127 - 1) * (2**255 - 19),
            False,
            id="product-of-mersenne-prime-127-and-curve25519-prime",
        ),
        pytest.param(
            (2**521 - 1) * (2**607 - 1),
            False,
            id="product-of-mersenne-primes-521-and-607",
        ),
        pytest.param(
            (2**1279 - 1) * (2**2203 - 1),
            False,
            id="product-of-mersenne-primes-1279-and-2203",
        ),
        # Large composites rejected by prefiltering
        pytest.param(2**1024, False, id="large-composite-rejected-by-bitwise-parity"),
        pytest.param(2**1024 - 1, False, id="large-composite-mersenne-number"),
        pytest.param(
            3 * (2**1279 - 1),
            False,
            id="large-composite-rejected-by-primorial-gcd",
        ),
    ],
)
def test_large_numbers(
    prime_candidate: int,
    expected_result: bool,
) -> None:
    assert (
        perform_the_miller_rabin_algorithm(
            prime_candidate=prime_candidate,
            number_of_rounds=20,
        )
        == expected_result
    )


@pytest.mark.parametrize(
    "prime_candidate, expected_result",
    [
        pytest.param(47, True, id="largest-prefiltering-prime"),
        pytest.param(48, False, id="even-number-after-largest-prefiltering-prime"),
        pytest.param(53, True, id="smallest-prime-surviving-prefiltering"),
        pytest.param(59, True, id="another-prime-surviving-prefiltering"),
        pytest.param(47 * 53, False, id="composite-rejected-by-primorial-gcd"),
        pytest.param(2801, True, id="prime-close-to-survivor-threshold"),
        pytest.param(2803, True, id="largest-prime-below-survivor-threshold"),
        pytest.param(2807, False, id="odd-composite-below-survivor-threshold"),
        pytest.param(2808, False, id="immediately-below-survivor-threshold"),
        pytest.param(2809, False, id="exactly-at-survivor-threshold"),
        pytest.param(2810, False, id="immediately-above-survivor-threshold"),
        pytest.param(2819, True, id="smallest-prime-above-survivor-threshold"),
        pytest.param(
            53 * 59, False, id="composite-survivor-with-distinct-prime-factors"
        ),
        pytest.param(59**2, False, id="composite-survivor-with-repeated-prime-factor"),
    ],
)
def test_small_prime_prefiltering_survivors(
    prime_candidate: int,
    expected_result: bool,
) -> None:
    assert (
        perform_the_miller_rabin_algorithm(
            prime_candidate=prime_candidate,
        )
        == expected_result
    )


@pytest.mark.parametrize(
    "prime_candidate, expected_result",
    [
        # Lower boundary
        pytest.param(53**2, False, id="smallest-composite-survivor"),
        pytest.param(2819, True, id="smallest-prime-requiring-deterministic-testing"),

        # Composite survivors
        pytest.param(53 * 59, False, id="product-of-distinct-primes"),
        pytest.param(59**2, False, id="square-of-prime"),

        # Primes requiring a deterministic base to be skipped
        pytest.param(407_521, True, id="prime-in-two-base-deterministic-range"),
        pytest.param(299_210_837, True, id="prime-in-three-base-deterministic-range"),

        # Strong pseudoprimes
        pytest.param(1_373_653, False, id="strong-pseudoprime-to-base-2"),
        pytest.param(3_215_031_751, False, id="strong-pseudoprime-to-multiple-bases"),
        pytest.param(341_550_071_728_321, False, id="strong-pseudoprime-surviving-first-three-rounds"),
        pytest.param(3_825_123_056_546_413_051, False, id="large-strong-pseudoprime"),

        # Large primes
        pytest.param(2**61 - 1, True, id="mersenne-prime-61"),
        pytest.param(2**64 - 59, True, id="largest-unsigned-64-bit-prime"),

        # Large composites
        pytest.param((2**32 - 5)**2, False, id="large-prime-square-below-64-bit-limit"),

        # Determinism bounds
        pytest.param(2**64 + 13,True,id="prime-above-64-bit-deterministic-bound",),
        pytest.param(318_665_857_834_031_151_167_461,False, id="smallest-strong-pseudoprime-to-first-12-prime-bases",),
    ],
)
def test_deterministic_miller_rabin_branch(
    prime_candidate: int,
    expected_result: bool,
) -> None:
    def unexpected_random_number_generation(threshold: int) -> int:
        pytest.fail("The deterministic branch must not generate random numbers.")

    assert perform_the_miller_rabin_algorithm(
        prime_candidate=prime_candidate,
        number_of_rounds=2,
        obtain_a_random_number_below_a_threshold=unexpected_random_number_generation,
    ) == expected_result