// Engine A for Erdos #10: exact distribution of A(n) = min k: n = p + sum_{i=1}^k 2^{a_i}
// Uses Wheel-30 prime bitset (3.333 GB at N=10^11), parity identity A_odd(2k) = A_odd(2k-1) + 1
// plus exact p=2 (popcount(n-2)) correction, and 2-thread contiguous L2-cache window shift-OR.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>
#include <vector>

using u8 = uint8_t;
using u32 = uint32_t;
using u64 = uint64_t;

// Wheel-30 residues: 1, 7, 11, 13, 17, 19, 23, 29
static constexpr int W30_RES[8] = {1, 7, 11, 13, 17, 19, 23, 29};
static int8_t W30_IDX[30];

struct Wheel30 {
    u64 N;
    u64 nbytes;
    std::vector<u8> bits; // bit=1 means PRIME (after sieve), bit=0 means composite

    void init_sieve(u64 limit) {
        N = limit;
        for (int i = 0; i < 30; ++i) W30_IDX[i] = -1;
        for (int i = 0; i < 8; ++i) W30_IDX[W30_RES[i]] = (int8_t)i;
        nbytes = N / 30 + 2;
        bits.assign(nbytes, 0xFF);
        bits[0] &= ~1u; // 1 is not prime

        u64 sq = (u64)std::sqrt((double)N) + 2;
        // Simple sieve for base primes <= sq
        std::vector<u8> is_c(sq + 1, 0);
        std::vector<u32> base_p;
        for (u64 i = 2; i <= sq; ++i) {
            if (!is_c[i]) {
                if (i >= 7) base_p.push_back((u32)i);
                if (i * i <= sq)
                    for (u64 j = i * i; j <= sq; j += i) is_c[j] = 1;
            }
        }

        // Parallel segmented sieve over byte blocks of Wheel-30
        const u64 BSEG = 1ULL << 18; // 262,144 bytes = 7,864,320 integers (~256 KB, L2 cache!)
        std::atomic<u64> next_b{0};
        auto worker = [&]() {
            while (true) {
                u64 b0 = next_b.fetch_add(BSEG);
                if (b0 >= nbytes) break;
                u64 b1 = std::min(b0 + BSEG, nbytes);
                u64 lo = b0 * 30;
                u64 hi = b1 * 30 - 1;
                u8* ptr = bits.data();
                for (u32 p : base_p) {
                    u64 p2 = (u64)p * p;
                    if (p2 > hi) break;
                    // For each of the 8 wheel residues r_m, mark multiples p * (30k + r_m)
                    // Wait: simpler & super fast: start at max(p2, first multiple >= lo), step by 2p?
                    // Even faster: precompute for each of 8 wheel residues j:
                    // first q >= max(p, ceil(lo/p)) with q == W30_RES[j] (mod 30)
                    u64 qmin = std::max<u64>(p, (lo + p - 1) / p);
                    u64 qbase = (qmin / 30) * 30;
                    for (int j = 0; j < 8; ++j) {
                        u64 q = qbase + W30_RES[j];
                        if (q < qmin) q += 30;
                        u64 m = q * p;
                        if (m > hi) continue;
                        u8 mask = (u8)~(1u << W30_IDX[m % 30]);
                        u64 idx = m / 30;
                        // step in byte index is p! Because (q + 30) * p = m + 30*p -> idx += p!
                        for (; idx < b1; idx += p) {
                            ptr[idx] &= mask;
                        }
                    }
                }
            }
        };
        std::thread t1(worker), t2(worker);
        t1.join();
        t2.join();
    }

    inline bool is_prime(u64 n) const {
        if (n < 7) return (n == 2 || n == 3 || n == 5);
        if (n > N) return false;
        int8_t idx = W30_IDX[n % 30];
        if (idx < 0) return false;
        return (bits[n / 30] >> idx) & 1u;
    }

    // Unpack odd primes for odd numbers 2*(odd_lo + i) + 1, i = 0..W-1, into bitset dst (OR mode or overwrite)
    // odd_lo may be negative (via int64_t); numbers < 2 are 0.
    // Fast unpack: processes 30 integers (15 odd numbers) per Wheel-30 byte!
    void unpack_odd_or(int64_t odd_lo, u32 W, u64* dst, bool clear_first) const {
        u32 nwords = (W + 63) >> 6;
        if (clear_first) std::memset(dst, 0, nwords * sizeof(u64));
        int64_t i = 0;
        if (odd_lo < 0) {
            i = -odd_lo;
            if (i >= (int64_t)W) return;
        }
        // Handle small odd numbers 3, 5 (odd_idx 1, 2)
        while (i < (int64_t)W && (odd_lo + i) < 15) {
            u64 v = (u64)(2 * (odd_lo + i) + 1);
            if (is_prime(v)) dst[i >> 6] |= (1ULL << (i & 63));
            ++i;
        }
        if (i >= (int64_t)W) return;

        // Align odd_lo + i to a multiple of 15 (which is a multiple of 30 in value: 30*q + 1)
        while (i < (int64_t)W && ((odd_lo + i) % 15) != 0) {
            u64 v = (u64)(2 * (odd_lo + i) + 1);
            if (is_prime(v)) dst[i >> 6] |= (1ULL << (i & 63));
            ++i;
        }
        if (i >= (int64_t)W) return;

        // Lookup table: Wheel-30 byte -> 15-bit mask of odd indices {0, 3, 5, 6, 8, 9, 11, 14}
        // Corresponding to 30k + {1, 7, 11, 13, 17, 19, 23, 29} -> odd_idx = 15k + {0,3,5,6,8,9,11,14}
        static u32 LUT[256];
        static bool lut_ready = false;
        if (!lut_ready) {
            static constexpr int POS[8] = {0, 3, 5, 6, 8, 9, 11, 14};
            for (int b = 0; b < 256; ++b) {
                u32 m = 0;
                for (int k = 0; k < 8; ++k)
                    if ((b >> k) & 1) m |= (1u << POS[k]);
                LUT[b] = m;
            }
            lut_ready = true;
        }

        u64 q = (u64)((odd_lo + i) / 15);
        int64_t i_lim = (int64_t)W - 15;
        const u8* bptr = bits.data();
        while (i <= i_lim && q < nbytes) {
            u64 m = LUT[bptr[q++]];
            u32 w = (u32)(i >> 6);
            u32 s = (u32)(i & 63);
            dst[w] |= (m << s);
            if (s > 49) dst[w + 1] |= (m >> (64 - s));
            i += 15;
        }
        while (i < (int64_t)W) {
            u64 v = (u64)(2 * (odd_lo + i) + 1);
            if (is_prime(v)) dst[i >> 6] |= (1ULL << (i & 63));
            ++i;
        }
    }
};

// OR dst[0..nwords-1] with src shifted right (in index, i.e. dst[j] |= src[j - shift])
// where src has length (W + PAD), and dst[j] corresponds to src[PAD + j].
// So dst[j] |= src[PAD + j - shift] = src[(PAD - shift) + j]!
static inline void or_shifted(u64* __restrict dst, const u64* __restrict src, u32 nwords, u32 src_bit_off) {
    u32 wo = src_bit_off >> 6;
    u32 bo = src_bit_off & 63;
    const u64* sp = src + wo;
    if (bo == 0) {
        for (u32 w = 0; w < nwords; ++w) dst[w] |= sp[w];
    } else {
        u32 rbo = 64 - bo;
        for (u32 w = 0; w < nwords; ++w) {
            dst[w] |= (sp[w] >> bo) | (sp[w + 1] << rbo);
        }
    }
}

static inline int popcnt64(u64 x) { return __builtin_popcountll(x); }

// Direct exact A_odd_p(m) for odd m >= 3 (using only odd primes, powers 2^a with a >= 1)
static int exact_A_odd(u64 m, const Wheel30& W, int max_k) {
    if (W.is_prime(m)) return 0;
    for (int a = 1; (1ULL << a) < m; ++a) {
        if (W.is_prime(m - (1ULL << a))) return 1;
    }
    if (max_k <= 1) return 2;
    for (int a = 1; (1ULL << a) < m; ++a) {
        u64 m1 = m - (1ULL << a);
        for (int b = a; (1ULL << b) < m1; ++b) {
            if (W.is_prime(m1 - (1ULL << b))) return 2;
        }
    }
    if (max_k <= 2) return 3;
    for (int a = 1; (1ULL << a) < m; ++a) {
        u64 m1 = m - (1ULL << a);
        for (int b = a; (1ULL << b) < m1; ++b) {
            u64 m2 = m1 - (1ULL << b);
            for (int c = b; (1ULL << c) < m2; ++c) {
                if (W.is_prime(m2 - (1ULL << c))) return 3;
            }
        }
    }
    for (int a = 1; (1ULL << a) < m; ++a) {
        u64 m1 = m - (1ULL << a);
        for (int b = a; (1ULL << b) < m1; ++b) {
            u64 m2 = m1 - (1ULL << b);
            for (int c = b; (1ULL << c) < m2; ++c) {
                u64 m3 = m2 - (1ULL << c);
                for (int d = c; (1ULL << d) < m3; ++d) {
                    if (W.is_prime(m3 - (1ULL << d))) return 4;
                }
            }
        }
    }
    return 5;
}

int main(int argc, char** argv) {
    u64 N = (argc >= 2) ? std::strtoull(argv[1], nullptr, 10) : 10000000ULL;
    if (N < 10 || (N & 1)) {
        std::fprintf(stderr, "N must be even >= 10\n");
        return 1;
    }
    auto t0 = std::chrono::steady_clock::now();
    Wheel30 wheel;
    wheel.init_sieve(N);
    auto t1 = std::chrono::steady_clock::now();

    // Process odd indices idx in [1, N/2 - 1], corresponding to odd m = 2*idx + 1 in [3, N - 1]
    // Each odd m pairs with even m + 1 in [4, N].
    const u64 TOTAL_ODD = N / 2; // odd indices 0..TOTAL_ODD-1 (idx=0 is m=1, excluded!)
    // Window parameters: W = 2^19 odd ints (1,048,576 ints, 64 KB bitset), PAD = 2^19 odd ints (covers 2^a up to a=20!)
    static constexpr u32 WBITS = 1u << 19; // 524,288 odd ints
    static constexpr u32 PAD   = 1u << 19; // 524,288 odd ints -> covers 2^a / 2 <= 2^19, i.e., a = 1..20!
    static constexpr u32 NWORDS = WBITS >> 6;
    static constexpr u32 FULL_BITS = WBITS + PAD;
    static constexpr u32 FULL_WORDS = (FULL_BITS >> 6) + 2;

    int max_a = 1;
    while ((1ULL << (max_a + 1)) <= N) ++max_a;

    struct ThreadRes {
        u64 odd_cnt[6] = {0, 0, 0, 0, 0, 0}; // counts of A_odd_p(m) for odd m in [3, N-1]
        std::vector<u64> odd_ge3;            // odd m with A_odd_p(m) >= 3
        u64 b2_survivors = 0;
    };

    auto run_half = [&](u64 idx_start, u64 idx_end) -> ThreadRes {
        ThreadRes res;
        std::vector<u64> P_win(FULL_WORDS, 0);
        std::vector<u64> B1_win(FULL_WORDS, 0);
        std::vector<u64> B2_cur(NWORDS + 2, 0);

        for (u64 blk = idx_start; blk < idx_end; blk += WBITS) {
            u32 len = (u32)std::min<u64>(WBITS, idx_end - blk);
            u32 nw = (len + 63) >> 6;
            // Mask for last word
            u64 last_mask = (len & 63) ? ((1ULL << (len & 63)) - 1ULL) : ~0ULL;

            // 1. Unpack P_win for [blk - PAD, blk + len)
            wheel.unpack_odd_or((int64_t)blk - (int64_t)PAD, PAD + len, P_win.data(), true);

            // 2. Build B1_win for [blk - PAD, blk + len):
            // We need B1_win[j] = 1 iff m_j - 2^a is prime for SOME a in [1, max_a].
            // Actually we only need B1_win on [blk - PAD, blk + len) so we can shift it by a <= 20!
            // Wait: if we ONLY build B1 on [blk - PAD_B1, blk + len) with PAD_B1 = 2^18 (a=1..19),
            // let's just build B1_win on [blk - PAD_B1, blk + len)!
            // Even simpler: compute B1_cur on [blk, blk + len) (only NWORDS = 64 KB!)
            // and for B2_cur, we only need B1_local (a <= 19) shifted by b <= 19 -> wait:
            // P_win already covers [blk - 2^19, blk + len)!
            // So if we compute B1_half on [blk - 2^18, blk + len) using shifts a=1..18 from P_win (PURE L2 CACHE!),
            // then shift B1_half by b=1..18 into B2_cur (PURE L2 CACHE!), that ALREADY covers ALL pairs 1<=a,b<=18 (171 pairs)!
            // Wait: 171 pairs at 10^11 leaves (1-1/12.5)^171 = 7e-7 of odd numbers -> ~35,000 survivors total across 10^11!
            // AND for B1_cur (needed for exact A=1 count), we do shifts a=1..20 from P_win + a=21..max_a from wheel!

            // B1_cur: exact B1 on [blk, blk+len)
            std::vector<u64> B1_cur(nw + 1, 0);
            for (int a = 1; a <= 20 && a <= max_a; ++a) {
                u32 shift = 1u << (a - 1); // odd-index shift for 2^a is 2^{a-1}
                or_shifted(B1_cur.data(), P_win.data(), nw, PAD - shift);
            }
            for (int a = 21; a <= max_a; ++a) {
                int64_t s_odd = (int64_t)(1ULL << (a - 1));
                if ((int64_t)blk + (int64_t)len - s_odd <= 0) break;
                wheel.unpack_odd_or((int64_t)blk - s_odd, len, B1_cur.data(), false);
            }

            // B0_cur = P_win + (PAD >> 6)
            const u64* B0_cur = P_win.data() + (PAD >> 6);

            // B1_local on [blk - 2^18, blk + len) using ONLY a=1..18 (pure L2 cache from P_win!)
            // P_win covers [blk - 2^19, blk + len); shift up to 2^17 stays inside P_win!
            static constexpr u32 PAD2 = 1u << 18; // 262,144 odd ints -> covers a = 1..19 (shift 2^18)!
            u32 len2 = PAD2 + len;
            u32 nw2 = (len2 + 63) >> 6;
            std::memset(B1_win.data(), 0, (nw2 + 1) * sizeof(u64));
            for (int a = 1; a <= 19 && a <= max_a; ++a) {
                u32 shift = 1u << (a - 1);
                // B1_win[0] corresponds to P_win[PAD - PAD2] = P_win[2^18]
                or_shifted(B1_win.data(), P_win.data(), nw2, (PAD - PAD2) - shift);
            }
            // Also OR B1_cur into the top part of B1_win so we get ALL (a in 1..max_a, b in 1..19)??
            // No, B1_cur is only on [blk, blk+len), not [blk-PAD2, blk].
            // Wait: 19 shifts on 19 shifts ALREADY gives 19*20/2 = 190 pairs (1 <= a <= b <= 19)!
            std::memset(B2_cur.data(), 0, (nw + 1) * sizeof(u64));
            for (u32 w = 0; w < nw; ++w) B2_cur[w] = B0_cur[w] | B1_cur[w];
            for (int b = 1; b <= 19 && b <= max_a; ++b) {
                u32 shift = 1u << (b - 1);
                or_shifted(B2_cur.data(), B1_win.data(), nw, PAD2 - shift);
            }

            // Tally exact counts for this block
            u64 c0 = 0, c1 = 0, c2 = 0;
            for (u32 w = 0; w < nw; ++w) {
                u64 msk = (w + 1 == nw) ? last_mask : ~0ULL;
                if (blk == 0 && w == 0) msk &= ~1ULL; // exclude odd_idx 0 (m = 1)
                u64 w0 = B0_cur[w] & msk;
                u64 w1 = B1_cur[w] & ~w0 & msk;
                u64 cov = B2_cur[w] & msk;
                u64 w2 = cov & ~w0 & ~w1;
                c0 += popcnt64(w0);
                c1 += popcnt64(w1);
                c2 += popcnt64(w2);

                u64 uncov = (~cov) & msk;
                while (uncov) {
                    int bit = __builtin_ctzll(uncov);
                    uncov &= uncov - 1;
                    u64 odd_idx = blk + ((u64)w << 6) + bit;
                    u64 m = 2 * odd_idx + 1;
                    res.b2_survivors++;
                    // Check remaining pairs with b >= 20 (1 <= a <= b, b >= 20)
                    bool is_2 = false;
                    for (int b = 20; b <= max_a && !is_2; ++b) {
                        u64 pb = 1ULL << b;
                        if (pb >= m) break;
                        u64 m1 = m - pb;
                        for (int a = 1; a <= b; ++a) {
                            u64 pa = 1ULL << a;
                            if (pa >= m1) break;
                            if (wheel.is_prime(m1 - pa)) { is_2 = true; break; }
                        }
                    }
                    if (is_2) {
                        c2++;
                    } else {
                        int k = exact_A_odd(m, wheel, 4);
                        if (k > 5) k = 5;
                        res.odd_cnt[k]++;
                        res.odd_ge3.push_back(m);
                    }
                }
            }
            res.odd_cnt[0] += c0;
            res.odd_cnt[1] += c1;
            res.odd_cnt[2] += c2;
        }
        return res;
    };

    u64 mid = (TOTAL_ODD / 2 / WBITS) * WBITS;
    ThreadRes r1, r2;
    std::thread th1([&]() { r1 = run_half(0, mid); });
    std::thread th2([&]() { r2 = run_half(mid, TOTAL_ODD); });
    th1.join();
    th2.join();

    u64 odd_cnt[6] = {0};
    for (int k = 0; k < 6; ++k) odd_cnt[k] = r1.odd_cnt[k] + r2.odd_cnt[k];
    std::vector<u64> odd_ge3 = r1.odd_ge3;
    odd_ge3.insert(odd_ge3.end(), r2.odd_ge3.begin(), r2.odd_ge3.end());
    std::sort(odd_ge3.begin(), odd_ge3.end());

    // Combine odd [3, N-1] and even [4, N] via exact parity identity A_odd_p(2k) = A_odd_p(2k-1) + 1
    // Plus n = 2 has A(2) = 0!
    u64 total_cnt[7] = {0};
    total_cnt[0] = 1 + odd_cnt[0]; // n=2 + odd primes
    for (int k = 0; k <= 5; ++k) {
        if (k >= 1) total_cnt[k] += odd_cnt[k];      // odd m with A_odd_p(m) = k
        total_cnt[k + 1] += odd_cnt[k];              // even m+1 with A_odd_p(m+1) = k + 1
    }

    // Apply exact p = 2 correction for EVERY n in [3, N] with popcount(n - 2) <= 4!
    // Generate all x = n - 2 in [1, N - 2] with popcount(x) in {1, 2, 3, 4}
    std::vector<u64> four_power_ex;
    for (u64 m : odd_ge3) {
        u64 n = m + 1; // even n with A_odd_p(n) >= 4
        int pc = popcnt64(n - 2);
        int ao = exact_A_odd(m, wheel, 4) + 1;
        if (std::min(ao, pc) >= 4) four_power_ex.push_back(n);
    }
    // Check all n in [3, N] with popcount(n - 2) <= 3 (and 4 if any A_odd >= 5)
    auto apply_p2_corr = [&](u64 x) {
        u64 n = x + 2;
        if (n < 3 || n > N) return;
        int pc = popcnt64(x);
        int ao;
        if (n & 1) {
            ao = exact_A_odd(n, wheel, pc); // we only care if ao > pc
        } else {
            ao = exact_A_odd(n - 1, wheel, pc - 1) + 1;
            // Wait: if ao > pc, we need exact ao! Compute full ao:
            if (ao > pc) ao = exact_A_odd(n - 1, wheel, 4) + 1;
        }
        if ((n & 1) && ao > pc) ao = exact_A_odd(n, wheel, 4);
        if (pc < ao) {
            total_cnt[ao]--;
            total_cnt[pc]++;
        }
    };
    int bits_lim = 0;
    while ((1ULL << bits_lim) <= N - 2) ++bits_lim;
    // popcount = 1
    for (int a = 0; a < bits_lim; ++a) apply_p2_corr(1ULL << a);
    // popcount = 2
    for (int a = 0; a < bits_lim; ++a)
        for (int b = a + 1; b < bits_lim; ++b)
            if ((1ULL << a) + (1ULL << b) <= N - 2)
                apply_p2_corr((1ULL << a) + (1ULL << b));
    // popcount = 3
    for (int a = 0; a < bits_lim; ++a)
        for (int b = a + 1; b < bits_lim; ++b)
            for (int c = b + 1; c < bits_lim; ++c) {
                u64 x = (1ULL << a) + (1ULL << b) + (1ULL << c);
                if (x <= N - 2) apply_p2_corr(x);
            }

    auto t2 = std::chrono::steady_clock::now();
    std::printf("ENGINE=A N=%llu A0=%llu A1=%llu A2=%llu A3=%llu A4=%llu A5=%llu surv=%llu sieve_s=%.3f scan_s=%.3f total_s=%.3f\n",
                (unsigned long long)N,
                (unsigned long long)total_cnt[0], (unsigned long long)total_cnt[1],
                (unsigned long long)total_cnt[2], (unsigned long long)total_cnt[3],
                (unsigned long long)total_cnt[4], (unsigned long long)total_cnt[5],
                (unsigned long long)(r1.b2_survivors + r2.b2_survivors),
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                std::chrono::duration<double>(t2 - t0).count());
    std::printf("A_EX4_CNT=%zu odd_ge3_cnt=%zu\n", four_power_ex.size(), odd_ge3.size());
    for (size_t i = 0; i < four_power_ex.size() && i < 200; ++i) {
        std::printf("EX4 %llu\n", (unsigned long long)four_power_ex[i]);
    }
    return 0;
}
