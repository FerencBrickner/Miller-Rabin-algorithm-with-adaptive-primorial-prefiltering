"""
    ideas:
    https://en.wikipedia.org/wiki/Miller-Rabin_primality_test
    https://www.ams.org/journals/mcom/1993-61-204/S0025-5718-1993-1192971-8/S0025-5718-1993-1192971-8.pdf
    https://arxiv.org/pdf/1509.00864
    https://miller-rabin.appspot.com/
"""

from typing import Final, Callable, Optional

def perform_the_miller_rabin_algorithm(
    *,
    prime_candidate: int,
    number_of_rounds: int = 20,
    obtain_a_random_number_below_a_threshold: Optional[Callable[[int], int]] = None
) -> bool:
    """
        ideas:
        https://en.wikipedia.org/wiki/Miller-Rabin_primality_test
        https://www.ams.org/journals/mcom/1993-61-204/S0025-5718-1993-1192971-8/S0025-5718-1993-1192971-8.pdf
        https://arxiv.org/pdf/1509.00864
        https://miller-rabin.appspot.com/
    """

    _ = "handling negative cases"

    if prime_candidate < 0:
        return perform_the_miller_rabin_algorithm(
            prime_candidate=-prime_candidate,
            number_of_rounds=number_of_rounds,
            obtain_a_random_number_below_a_threshold=obtain_a_random_number_below_a_threshold
        )

    _ = "selecting PRNG/RNG"

    if obtain_a_random_number_below_a_threshold is None:
        from secrets import randbelow
        obtain_a_random_number_below_a_threshold = randbelow

    _ = "precondition handling"

    assert number_of_rounds >= 2, "We need at least 2 rounds."

    _ = "exiting condition for trivial cases"

    if prime_candidate < 2:
        return False

    _ = "small prime prefiltering"

    SMALL_PRIMES: Final[tuple[int, ...]] = (
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31,
        37, 41, 43, 47
    )

    if prime_candidate <= SMALL_PRIMES[-1]:
        return prime_candidate in SMALL_PRIMES

    if (prime_candidate & 1) == 0:
        return False

    _ = "adaptive primorial prefiltering"

    PRECOMPUTED_CUMULATIVE_PRIMORIALS: Final[tuple[int, ...]] = (
        1,
        2,
        6,
        30,
        210,
        2_310,
        30_030,
        510_510,
        9_699_690,
        223_092_870,
        6_469_693_230,
        200_560_490_130,
        7_420_738_134_810,
        304_250_263_527_210,
        13_082_761_331_670_030,
        614_889_782_588_491_410,
    )

    PRECOMPUTED_SMALL_PRIME_SQUARES: Final[tuple[int, ...]] = (
        4, 9, 25, 49, 121,
        169, 289, 361, 529, 841,
        961, 1369, 1681, 1849, 2209,
    )

    _ = "selecting the appropriate cumulative primorial"

    from bisect import bisect_right

    primorial_index: int = bisect_right(
        PRECOMPUTED_SMALL_PRIME_SQUARES,
        prime_candidate,
    )

    greatest_common_divisor, greatest_common_divisor_helper = (
        prime_candidate,
        PRECOMPUTED_CUMULATIVE_PRIMORIALS[primorial_index],
    )

    _ = "computing primorial gcd"

    while greatest_common_divisor_helper != 0:
        greatest_common_divisor, greatest_common_divisor_helper = (
            greatest_common_divisor_helper,
            greatest_common_divisor % greatest_common_divisor_helper,
        )

    if greatest_common_divisor != 1:
        return False

    _ = "Handling survivors of the small prime prefiltering"

    if prime_candidate < 53 ** 2:
        return True

    _ =  "defining acceptable and rejectable modular residues and test bases"

    ACCEPTABLE_INITIAL_RESIDUES: Final[tuple[int, int]] = (
        1,
        prime_candidate - 1,
    )

    ACCEPTABLE_SUBSEQUENT_RESIDUES: Final[tuple[int]] = (
        prime_candidate - 1,
    )

    REJECTABLE_SUBSEQUENT_RESIDUES: Final[tuple[int, int]] = (
        0,
        1,
    )

    IMMEDIATELY_REJECTABLE_INITIAL_RESIDUES: Final[tuple[int]] = (
        0,
    )

    _ = "defining skippable Miller-Rabin test bases"

    SKIPPABLE_MILLER_RABIN_TEST_BASES: Final[tuple[int]] = (
        0,
    )

    candidate_minus_one: int = prime_candidate - 1

    _ = "decomposing n-1 into an odd part and a power of 2 using bitwise operations"

    multiplicity_of_the_prime_factor_2_in_n_minus_1: int = (
        (
                candidate_minus_one & -candidate_minus_one
        ).bit_length() - 1
    )

    the_remaining_odd_part_of_n_minus_1: int = (
        candidate_minus_one
        >> multiplicity_of_the_prime_factor_2_in_n_minus_1
    )

    _ = "defining the deterministic 64 bit test bases"

    DETERMINISTIC_64_BIT_TEST_BASES: Final[tuple[int, ...]] = (
        2,
        325,
        9375,
        28178,
        450775,
        9780504,
        1795265022,
    )

    _ = "compute variable-length deterministic test bases"

    deterministic_test_bases: Optional[tuple[int, ...]]

    if prime_candidate < 1_373_653:
        deterministic_test_bases = (2, 3)

    elif prime_candidate < 4_759_123_141:
        deterministic_test_bases = (2, 7, 61)

    elif prime_candidate < 10 ** 12:
        deterministic_test_bases = (2, 13, 23, 1662803)

    elif prime_candidate < 7_999_252_175_582_851:
        deterministic_test_bases = (
            2,
            4130806001517,
            149795463772692060,
            186635894390467037,
            3967304179347715805,
        )

    elif prime_candidate < 585_226_005_592_931_977:
        deterministic_test_bases = (
            2,
            123635709730000,
            9233062284813009,
            43835965440333360,
            761179012939631437,
            1263739024124850375,
        )

    elif prime_candidate < 2 ** 64:
        deterministic_test_bases = DETERMINISTIC_64_BIT_TEST_BASES

    elif prime_candidate < 318_665_857_834_031_151_167_461:
        deterministic_test_bases = SMALL_PRIMES[:12]

    elif prime_candidate < 3_317_044_064_679_887_385_961_981:
        deterministic_test_bases = SMALL_PRIMES[:13]
    else:
        deterministic_test_bases = None

    _ = "deciding whether the algorithm will be deterministic"

    if deterministic_test_bases is not None:
        miller_rabin_test_bases = (
            test_base % prime_candidate
            for test_base in deterministic_test_bases
        )
    else:
        miller_rabin_test_bases = (
            obtain_a_random_number_below_a_threshold(prime_candidate - 3) + 2
            for _ in range(number_of_rounds)
        )

    _ = "performing all rounds"

    for miller_rabin_test_base in miller_rabin_test_bases:
        if miller_rabin_test_base in SKIPPABLE_MILLER_RABIN_TEST_BASES:
            continue

        _ = "computing initial modular residue"

        modular_residue: int = pow(
            miller_rabin_test_base,
            the_remaining_odd_part_of_n_minus_1,
            prime_candidate,
        )

        _ = "going to the next round if residue is consistent with primeness"

        if modular_residue in ACCEPTABLE_INITIAL_RESIDUES:
            continue

        _ = "checking if first modular residue is rejectable"

        if modular_residue in IMMEDIATELY_REJECTABLE_INITIAL_RESIDUES:
            return False

        _ = "checking quadratic residues"

        for _ in range(multiplicity_of_the_prime_factor_2_in_n_minus_1 - 1):
            modular_residue = (
                modular_residue * modular_residue
            ) % prime_candidate

            _ = "exiting the loop if the quadratic residue is consistent with primeness"

            if modular_residue in ACCEPTABLE_SUBSEQUENT_RESIDUES:
                break

            _ = "checking whether quadratic residue is rejectable and candidate cannot be a prime"

            if modular_residue in REJECTABLE_SUBSEQUENT_RESIDUES:
                return False

        _ = "checking whether we reached a residue which is inconsistent with primeness"

        if modular_residue not in ACCEPTABLE_SUBSEQUENT_RESIDUES:
            return False
    return True
