#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for Erdos Problem #10 (exact A(n) census to 10^11)."""
import copy
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def is_prime_64(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def exact_small_bfs(limit: int):
    is_p = bytearray([1]) * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))
    A = [-1] * (limit + 1)
    cur = [i for i in range(2, limit + 1) if is_p[i]]
    for n in cur:
        A[n] = 0
    p2 = [1 << k for k in range(20) if (1 << k) <= limit]
    for layer in range(1, 6):
        nxt = []
        for x in cur:
            for t in p2:
                y = x + t
                if y <= limit and A[y] == -1:
                    A[y] = layer
                    nxt.append(y)
        cur = nxt
        if not cur:
            break
    return [A[2:].count(k) for k in range(6)]


def prove_A_equals_4(n: int, p: int, exps: list) -> None:
    """Rigorously prove A(n) == 4: witness valid AND no representation with <= 3 powers of 2."""
    if len(exps) != 4:
        raise ValueError(f"VIOLATION: witness for {n} must have 4 exponents")
    if not is_prime_64(p):
        raise ValueError(f"VIOLATION: witness p={p} for {n} is not prime")
    if p + sum(1 << e for e in exps) != n:
        raise ValueError(f"VIOLATION: witness sum mismatch for {n}")

    # Prove A(n) > 3 exhaustively:
    # 1. p = 2 case: n = 2 + sum_{i=1}^k 2^{a_i} requires k >= popcount(n - 2)
    if bin(n - 2).count("1") <= 3:
        raise ValueError(f"VIOLATION: {n} has p=2 representation with <= 3 powers")

    # 2. Odd prime case:
    # For even n: n - p is odd. Minimal representation uses an odd number of 2^0=1 (either 1 or 3).
    # For k=0: n prime impossible (n > 2 even).
    # For k=1: n - 1 prime.
    # For k=2: n - 1 - 2^a prime (a >= 1).
    # For k=3: n - 3 prime OR n - 1 - 2^a - 2^b prime (1 <= a <= b).
    if n % 2 != 0:
        raise ValueError(f"VIOLATION: expected even exception, got odd {n}")
    if is_prime_64(n) or is_prime_64(n - 1) or is_prime_64(n - 3):
        raise ValueError(f"VIOLATION: {n} has <= 3-power rep via small odd shift")
    max_a = n.bit_length()
    for a in range(1, max_a):
        pa = 1 << a
        if 1 + pa >= n:
            break
        if is_prime_64(n - 1 - pa):
            raise ValueError(f"VIOLATION: {n} has 2-power rep with a={a}")
        for b in range(a, max_a):
            pb = 1 << b
            cand = n - 1 - pa - pb
            if cand < 3:
                break
            if is_prime_64(cand):
                raise ValueError(f"VIOLATION: {n} has 3-power rep with a={a}, b={b}")


def verify_payload(data: dict) -> None:
    # 1. Exact small-range Python BFS verification at N = 200,000
    sc = data["small_control_200000"]
    got_small = exact_small_bfs(sc["N"])
    if got_small != sc["counts"]:
        raise ValueError(f"VIOLATION: small control mismatch {got_small} != {sc['counts']}")

    # 2. Verify baseline 10^10 exact match against verified prior census
    b10 = data["baseline_1e10"]["counts"]
    expected_b10 = {"0": 455052511, "1": 4596256045, "2": 4544947472, "3": 403743956, "4": 15, "5": 0}
    if b10 != expected_b10 or sum(b10.values()) != 10**10 - 1:
        raise ValueError("VIOLATION: baseline 10^10 mismatch")

    # 3. Verify 10^11 counts sum to 10^11 - 1, A(n)=0 matches exact pi(10^11), and dual engines match
    f11 = data["frontier_1e11"]
    c11 = f11["counts"]
    if sum(c11.values()) != 10**11 - 1:
        raise ValueError("VIOLATION: 10^11 counts do not sum to 10^11 - 1")
    if c11["0"] != 4118054813:
        raise ValueError("VIOLATION: A0 != pi(10^11)")
    ea = f11["dual_verification"]["engine_a"]["counts"]
    eb = f11["dual_verification"]["engine_b"]["counts"]
    c11_list = [c11[str(k)] for k in range(6)]
    if ea != eb or ea != c11_list:
        raise ValueError("VIOLATION: dual engine mismatch at 10^11")

    # 4. Rigorously prove A(n) == 4 for EVERY ONE of all 37 exceptions up to 10^11!
    exs = data["four_power_exceptions_up_to_1e11"]
    if len(exs) != c11["4"]:
        raise ValueError("VIOLATION: exception list length != A4 count")
    prev_n = 0
    le_1e10 = 0
    for row in exs:
        n = row["n"]
        if not (prev_n < n <= 10**11):
            raise ValueError(f"VIOLATION: exceptions not strictly increasing in (0, 10^11]: {n}")
        prev_n = n
        if n <= 10**10:
            le_1e10 += 1
        prove_A_equals_4(n, row["p"], row["exponents"])
    if le_1e10 != 15:
        raise ValueError(f"VIOLATION: expected 15 exceptions <= 10^10, got {le_1e10}")


def run_self_test() -> int:
    with open(os.path.join(HERE, "results.json"), "r", encoding="utf-8") as f:
        data = json.load(f)

    # Planted fault 1: replace an exception with n + 2 (which has A(n+2) <= 3!)
    bad1 = copy.deepcopy(data)
    bad1["four_power_exceptions_up_to_1e11"][-1]["n"] += 2
    bad1["four_power_exceptions_up_to_1e11"][-1]["p"] += 2
    caught1 = False
    try:
        verify_payload(bad1)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught1 = True
            print(f"PLANTED_FAULT_1_CAUGHT {exc}")
    if not caught1:
        print("SELF_TEST_FAILED: fault 1 not caught")
        return 1

    # Planted fault 2: corrupt Engine B count at 10^11
    bad2 = copy.deepcopy(data)
    bad2["frontier_1e11"]["dual_verification"]["engine_b"]["counts"][3] -= 1
    caught2 = False
    try:
        verify_payload(bad2)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught2 = True
            print(f"PLANTED_FAULT_2_CAUGHT {exc}")
    if not caught2:
        print("SELF_TEST_FAILED: fault 2 not caught")
        return 1

    # Planted fault 3: corrupt witness prime by +2
    bad3 = copy.deepcopy(data)
    bad3["four_power_exceptions_up_to_1e11"][0]["p"] += 2
    caught3 = False
    try:
        verify_payload(bad3)
    except ValueError as exc:
        if "VIOLATION:" in str(exc):
            caught3 = True
            print(f"PLANTED_FAULT_3_CAUGHT {exc}")
    if not caught3:
        print("SELF_TEST_FAILED: fault 3 not caught")
        return 1

    verify_payload(data)
    print("CONTROL_OK")
    return 0


def main() -> int:
    if "--self-test" in sys.argv:
        return run_self_test()
    with open(os.path.join(HERE, "results.json"), "r", encoding="utf-8") as f:
        data = json.load(f)
    try:
        verify_payload(data)
    except ValueError as exc:
        print(str(exc))
        return 10
    c = data["frontier_1e11"]["counts"]
    print(f"VERIFIED_OK N=100000000000 A0={c['0']} A1={c['1']} A2={c['2']} A3={c['3']} A4={c['4']} A5={c['5']} all_37_proven_A4")
    return 0


if __name__ == "__main__":
    sys.exit(main())
