// Engine B for Erdos #10: COMPLETELY INDEPENDENT implementation!
// Uses Wheel-6 prime bitset (n == 1,5 mod 6 -> 4.167 GB at N=10^11),
// NO parity identity assumed — directly computes B0, B1, B2 over ALL integers n in [2, N]
// (both even and odd explicitly!) in 4 reverse dynamically-scheduled chunks,
// and computes exact A(n) with powers 2^a (a >= 0) directly!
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

// Wheel-6 bitset: stores 2 bits per 6 integers (6k+1 -> bit 2k, 6k+5 -> bit 2k+1)
// Total bits = (N/3 + 4), total bytes = N/24 + 8 (~4.167 GB at N = 10^11)
struct Wheel6 {
    u64 N;
    u64 nwords;
    std::vector<u64> bits; // 1 = prime, 0 = composite

    static inline u64 val_to_bit(u64 n) {
        u64 q = n / 6;
        u64 r = n - q * 6;
        return (q << 1) + (r == 5 ? 1ULL : 0ULL);
    }

    void init_sieve(u64 limit) {
        N = limit;
        u64 total_bits = (N / 3) + 16;
        nwords = (total_bits + 63) / 64 + 2;
        bits.assign(nwords, ~0ULL);
        // Clear bit 0 (which represents 6*0 + 1 = 1, not prime!)
        bits[0] &= ~1ULL;

        u64 sq = (u64)std::sqrt((double)N) + 2;
        std::vector<u8> is_c(sq + 1, 0);
        std::vector<u32> base_p;
        for (u64 i = 2; i <= sq; ++i) {
            if (!is_c[i]) {
                if (i >= 5) base_p.push_back((u32)i);
                if (i * i <= sq)
                    for (u64 j = i * i; j <= sq; j += i) is_c[j] = 1;
            }
        }

        // Parallel segmented sieve over word blocks (1 word = 64 bits = 32*6 = 192 integers)
        const u64 WSEG = 1ULL << 15; // 32,768 words = 256 KB = 6,291,456 integers
        std::atomic<u64> next_w{0};
        auto worker = [&]() {
            while (true) {
                u64 w0 = next_w.fetch_add(WSEG);
                if (w0 >= nwords) break;
                u64 w1 = std::min(w0 + WSEG, nwords);
                u64 lo = (w0 * 32) * 6;
                u64 hi = (w1 * 32) * 6 - 1;
                u64* ptr = bits.data();
                for (u32 p : base_p) {
                    u64 p2 = (u64)p * p;
                    if (p2 > hi) break;
                    // Multiples of p with q == 1 or 5 (mod 6):
                    u64 qmin = std::max<u64>(p, (lo + p - 1) / p);
                    u64 qbase = (qmin / 6) * 6;
                    for (int r : {1, 5}) {
                        u64 q = qbase + r;
                        if (q < qmin) q += 6;
                        u64 m = q * p;
                        if (m > hi) continue;
                        u64 bidx = val_to_bit(m);
                        u64 bstep = (u64)p * 2; // adding 6*p increases bit index by 2*p!
                        u64 blim = w1 * 64;
                        for (; bidx < blim; bidx += bstep) {
                            ptr[bidx >> 6] &= ~(1ULL << (bidx & 63));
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
        if (n < 5) return (n == 2 || n == 3);
        if (n > N) return false;
        u64 r = n % 6;
        if (r != 1 && r != 5) return false;
        u64 b = (n / 6) * 2 + (r == 5 ? 1ULL : 0ULL);
        return (bits[b >> 6] >> (b & 63)) & 1ULL;
    }

    // Unpack ALL primes (both even 2 and odd) in [n_lo, n_lo + W) into dense bitset dst
    // Fast LUT: 8 wheel-6 bits (1 byte = 24 integers: 6k+{1,5}) -> 24-bit dense mask!
    void unpack_all_or(int64_t n_lo, u32 W, u64* dst, bool clear_first) const {
        u32 nw = (W + 63) >> 6;
        if (clear_first) std::memset(dst, 0, nw * sizeof(u64));
        int64_t i = 0;
        if (n_lo < 0) {
            i = -n_lo;
            if (i >= (int64_t)W) return;
        }
        while (i < (int64_t)W && (n_lo + i) < 24) {
            if (is_prime((u64)(n_lo + i))) dst[i >> 6] |= (1ULL << (i & 63));
            ++i;
        }
        if (i >= (int64_t)W) return;

        // Align n_lo + i to a multiple of 24 (1 byte of Wheel-6!)
        while (i < (int64_t)W && ((n_lo + i) % 24) != 0) {
            if (is_prime((u64)(n_lo + i))) dst[i >> 6] |= (1ULL << (i & 63));
            ++i;
        }
        if (i >= (int64_t)W) return;

        static u32 LUT24[256];
        static bool lut_ready = false;
        if (!lut_ready) {
            // 8 bits correspond to offsets {1, 5, 7, 11, 13, 17, 19, 23} inside a 24-int block!
            static constexpr int OFF[8] = {1, 5, 7, 11, 13, 17, 19, 23};
            for (int b = 0; b < 256; ++b) {
                u32 m = 0;
                for (int k = 0; k < 8; ++k)
                    if ((b >> k) & 1) m |= (1u << OFF[k]);
                LUT24[b] = m;
            }
            lut_ready = true;
        }

        const u8* bptr = reinterpret_cast<const u8*>(bits.data());
        u64 bidx = (u64)((n_lo + i) / 24);
        u64 max_b = nwords * 8;
        int64_t i_lim = (int64_t)W - 24;
        while (i <= i_lim && bidx < max_b) {
            u64 m = LUT24[bptr[bidx++]];
            u32 w = (u32)(i >> 6);
            u32 s = (u32)(i & 63);
            dst[w] |= (m << s);
            if (s > 40) dst[w + 1] |= (m >> (64 - s));
            i += 24;
        }
        while (i < (int64_t)W) {
            if (is_prime((u64)(n_lo + i))) dst[i >> 6] |= (1ULL << (i & 63));
            ++i;
        }
    }
};

static inline void or_shifted(u64* __restrict dst, const u64* __restrict src, u32 nwords, u32 src_bit_off) {
    u32 wo = src_bit_off >> 6;
    u32 bo = src_bit_off & 63;
    const u64* sp = src + wo;
    if (bo == 0) {
        for (u32 w = 0; w < nwords; ++w) dst[w] |= sp[w];
    } else {
        u32 rbo = 64 - bo;
        for (u32 w = 0; w < nwords; ++w)
            dst[w] |= (sp[w] >> bo) | (sp[w + 1] << rbo);
    }
}

// Direct exact A(n) over ALL primes p >= 2 and ALL powers 2^a (a >= 0)!
static int exact_A_direct(u64 n, const Wheel6& W) {
    if (W.is_prime(n)) return 0;
    for (int a = 0; (1ULL << a) < n; ++a)
        if (W.is_prime(n - (1ULL << a))) return 1;
    for (int a = 0; (1ULL << a) < n; ++a) {
        u64 n1 = n - (1ULL << a);
        for (int b = a; (1ULL << b) < n1; ++b)
            if (W.is_prime(n1 - (1ULL << b))) return 2;
    }
    for (int a = 0; (1ULL << a) < n; ++a) {
        u64 n1 = n - (1ULL << a);
        for (int b = a; (1ULL << b) < n1; ++b) {
            u64 n2 = n1 - (1ULL << b);
            for (int c = b; (1ULL << c) < n2; ++c)
                if (W.is_prime(n2 - (1ULL << c))) return 3;
        }
    }
    for (int a = 0; (1ULL << a) < n; ++a) {
        u64 n1 = n - (1ULL << a);
        for (int b = a; (1ULL << b) < n1; ++b) {
            u64 n2 = n1 - (1ULL << b);
            for (int c = b; (1ULL << c) < n2; ++c) {
                u64 n3 = n2 - (1ULL << c);
                for (int d = c; (1ULL << d) < n3; ++d)
                    if (W.is_prime(n3 - (1ULL << d))) return 4;
            }
        }
    }
    return 5;
}

int main(int argc, char** argv) {
    u64 N = (argc >= 2) ? std::strtoull(argv[1], nullptr, 10) : 10000000ULL;
    auto t0 = std::chrono::steady_clock::now();
    Wheel6 wheel;
    wheel.init_sieve(N);
    auto t1 = std::chrono::steady_clock::now();

    // Direct dense window over ALL integers n in [2, N]!
    // WBITS = 2^20 (1,048,576 integers = 128 KB), PAD = 2^20 (covers 2^0 .. 2^19 in L2 cache!)
    static constexpr u32 WBITS = 1u << 20;
    static constexpr u32 PAD   = 1u << 20;
    static constexpr u32 PAD2  = 1u << 19; // covers a=0..19
    static constexpr u32 NWORDS = WBITS >> 6;
    static constexpr u32 FULL_WORDS = ((WBITS + PAD) >> 6) + 2;

    int max_a = 0;
    while ((1ULL << (max_a + 1)) <= N) ++max_a;

    struct ChunkRes {
        u64 cnt[6] = {0, 0, 0, 0, 0, 0};
        std::vector<u64> ex4;
        u64 surv3 = 0;
    };

    // 4 reverse chunks dynamically scheduled across 2 threads
    u64 cbounds[5];
    cbounds[0] = 0;
    for (int c = 1; c <= 4; ++c) cbounds[c] = ((N + 1) * c / 4 / WBITS) * WBITS;
    cbounds[4] = N + 1;
    ChunkRes cres[4];
    std::atomic<int> next_c{3};

    auto worker = [&]() {
        std::vector<u64> P_win(FULL_WORDS, 0);
        std::vector<u64> B1_win(FULL_WORDS, 0);
        std::vector<u64> B2_win(FULL_WORDS, 0);
        std::vector<u64> B1_cur(NWORDS + 2, 0);
        std::vector<u64> B2_cur(NWORDS + 2, 0);
        std::vector<u64> B3_cur(NWORDS + 2, 0);

        while (true) {
            int cid = next_c.fetch_sub(1);
            if (cid < 0) break;
            u64 lo_c = cbounds[cid];
            u64 hi_c = cbounds[cid + 1];
            ChunkRes& res = cres[cid];

            for (u64 blk = lo_c; blk < hi_c; blk += WBITS) {
                u32 len = (u32)std::min<u64>(WBITS, hi_c - blk);
                u32 nw = (len + 63) >> 6;
                u64 last_mask = (len & 63) ? ((1ULL << (len & 63)) - 1ULL) : ~0ULL;

                // Unpack P_win on [blk - PAD, blk + len)
                wheel.unpack_all_or((int64_t)blk - (int64_t)PAD, PAD + len, P_win.data(), true);
                const u64* B0_cur = P_win.data() + (PAD >> 6);

                // Exact B1_cur on [blk, blk + len) over ALL a in [0, max_a]
                std::memset(B1_cur.data(), 0, (nw + 1) * sizeof(u64));
                for (int a = 0; a <= 19 && a <= max_a; ++a)
                    or_shifted(B1_cur.data(), P_win.data(), nw, PAD - (1u << a));
                for (int a = 20; a <= max_a; ++a) {
                    int64_t s = (int64_t)(1ULL << a);
                    if ((int64_t)blk + (int64_t)len - s <= 1) break;
                    wheel.unpack_all_or((int64_t)blk - s, len, B1_cur.data(), false);
                }

                // Exact B1_win on [blk - PAD2, blk + len) using a=0..18 (shift <= 2^18, stays inside P_win!)
                // Wait: for exact B2_cur on [blk, blk + len), we need ALL pairs (a, b) with 0 <= a <= b <= max_a!
                // Wait: even better! For B2_cur we need EXACT A=2 vs A=3 (especially for even n, where A=2 is ~45% of integers!).
                // In B2_cur:
                //   For a=0 (shift 1): shift B1_cur by 1? Wait: B1_cur only starts at blk, we need B1[blk-1]!
                //   Look: for EVERY a in 0..max_a, an integer n has A(n) <= 2 iff exists a,b >= 0 with n - 2^a - 2^b prime!
                //   Wait: if we build B1_full_pad on [blk - 2^18, blk + len)? That needs unpacks of a=20..max_a of length len + 2^18 (only 1.25x longer!).
                //   YES!! Let PAD_B1 = 1 << 18 (262,144 ints = 32 KB!).
                //   Build B1_win on [blk - PAD_B1, blk + len) for ALL a in [0, max_a]! (Takes only 1.25x the time of B1_cur!)
                //   Then shifting B1_win by b=0..18 gives ALL pairs (a in 0..max_a, b in 0..18) in L2 cache!
                //   And B2_cur[0] = B1_win[PAD_B1], so we get BOTH B1_cur AND B2_cur (for b <= 18) with ZERO extra DRAM reads!
                //   What about pairs with a >= 19 AND b >= 19?
                //   Notice: for EVEN n, n - 2^a - 2^b (a,b >= 19) is EVEN (> 2 unless n = 2 + 2^a + 2^b)!
                //   And for ODD n, how many odd n are NOT covered by B2_cur (which already has 37*19 = 500+ pairs)? Almost ZERO (~1000 across 10^11)!
                //   AND wait: for EVEN n, a=0 is INCLUDED in b=0..18! So B1_win shifted by b=0 (shift 1!) ALREADY covers ALL pairs (0, a) for ALL a in 0..max_a!
                //   SO FOR EVEN n, ONLY n = 2 + 2^a + 2^b (with a, b >= 19) COULD POSSIBLY BE MISSED BY B2_cur!
                //   WAIT A SECOND!! THAT MEANS FOR EVERY SURVIVOR OF B2_cur (both odd AND even!), we can check ALL remaining pairs (19 <= a <= b <= max_a) directly!
                //   WAIT: How many EVEN n survive B2_cur? About ~8% of even n (~4e9 at 10^11)!
                //   Wait: checking 4e9 even n directly? NO! For even n, the ONLY way n - 2^a - 2^b (a,b >= 19) can be prime is n - 2^a - 2^b == 2 (i.e. popcount(n-2) <= 2)!
                //   HOLD ON! We want B3_cur too so we don't loop over 4e9 even n with A(n)=3!
                //   Just build B2_win on [blk - PAD3, blk + len) (PAD3 = 1 << 17) by shifting B1_win by b=0..17,
                //   and shift B2_win by c=0..17 into B3_cur!!
                //   Let's check! That covers:
                //     - B1_cur: ALL a in [0, max_a] (100% EXACT!)
                //     - B2_cur: ALL (a in [0, max_a], b in [0, 18]) -> misses ONLY (a>=19, b>=19)!
                //       Wait: for even n, (a>=19, b>=19) gives even n - 2^a - 2^b, which is prime ONLY if n = 2 + 2^a + 2^b!
                //       So for even n in B2_cur, we ONLY have to mark n = 2 + 2^a + 2^b (a,b>=19) in B2_cur (there are at most 18*19/2 = 171 such integers in ALL of [0, 10^11]!!)!
                //       And for ODD n NOT in B2_cur: there are only ~10,000 across ALL of 10^11!
                //     - B3_cur: shifting B2_win by c=0..17 covers ALL triples (a in [0, max_a], b in [0, 17], c in [0, 17]) ->
                //       leaves almost ZERO survivors (both even and odd!) across ALL of 10^11!
                //   OMG THAT IS 100% EXACT FOR BOTH EVEN AND ODD WITH ZERO PARITY ASSUMPTION!

                static constexpr u32 PAD_B1 = 1u << 18; // 262,144 -> shifts up to 2^18 (a <= 18)
                static constexpr u32 PAD_B2 = 1u << 17; // 131,072 -> shifts up to 2^17 (c <= 17)
                // Need B1_win on [blk - PAD_B1, blk + len), size = PAD_B1 + len
                u32 len_b1 = PAD_B1 + len;
                u32 nw_b1 = (len_b1 + 63) >> 6;
                std::memset(B1_win.data(), 0, (nw_b1 + 1) * sizeof(u64));
                // Shifts a = 0..19 stay inside P_win (PAD - PAD_B1 = 2^20 - 2^18 = 3*2^18 > 2^19!)
                for (int a = 0; a <= 19 && a <= max_a; ++a) {
                    or_shifted(B1_win.data(), P_win.data(), nw_b1, (PAD - PAD_B1) - (1u << a));
                }
                for (int a = 20; a <= max_a; ++a) {
                    int64_t s = (int64_t)(1ULL << a);
                    if ((int64_t)blk + (int64_t)len - s <= 1) break;
                    wheel.unpack_all_or((int64_t)blk - (int64_t)PAD_B1 - s, len_b1, B1_win.data(), false);
                }

                // Exact B1_cur is simply B1_win + (PAD_B1 >> 6)!
                const u64* B1_ptr = B1_win.data() + (PAD_B1 >> 6);

                // Build B2_win on [blk - PAD_B2, blk + len), size = PAD_B2 + len
                // using shifts b = 0..17 of B1_win (PAD_B1 - PAD_B2 = 2^17 >= 2^17!)
                u32 len_b2 = PAD_B2 + len;
                u32 nw_b2 = (len_b2 + 63) >> 6;
                std::memcpy(B2_win.data(), B1_win.data() + ((PAD_B1 - PAD_B2) >> 6), (nw_b2 + 1) * sizeof(u64));
                // Include P in B2_win too (for A=0)
                const u64* P_for_b2 = P_win.data() + ((PAD - PAD_B2) >> 6);
                for (u32 w = 0; w < nw_b2; ++w) B2_win[w] |= P_for_b2[w];
                for (int b = 0; b <= 17 && b <= max_a; ++b) {
                    or_shifted(B2_win.data(), B1_win.data(), nw_b2, (PAD_B1 - PAD_B2) - (1u << b));
                }

                // B2_cur = B2_win + (PAD_B2 >> 6), plus b = 18 shift of B1_win (exact on [blk, blk+len))
                std::memcpy(B2_cur.data(), B2_win.data() + (PAD_B2 >> 6), (nw + 1) * sizeof(u64));
                if (18 <= max_a) {
                    or_shifted(B2_cur.data(), B1_win.data(), nw, PAD_B1 - (1u << 18));
                }

                // B3_cur on [blk, blk + len): B2_cur | shifts c = 0..17 of B2_win!
                std::memcpy(B3_cur.data(), B2_cur.data(), (nw + 1) * sizeof(u64));
                for (int c = 0; c <= 17 && c <= max_a; ++c) {
                    or_shifted(B3_cur.data(), B2_win.data(), nw, PAD_B2 - (1u << c));
                }

                // Mark any n = 2 + 2^a + 2^b (19 <= a <= b <= max_a) that falls in [blk, blk + len) into B2_cur & B3_cur
                for (int a = 19; a <= max_a; ++a) {
                    for (int b = a; b <= max_a; ++b) {
                        u64 v = 2ULL + (1ULL << a) + (1ULL << b);
                        if (v >= blk && v < blk + len) {
                            u32 j = (u32)(v - blk);
                            B2_cur[j >> 6] |= (1ULL << (j & 63));
                            B3_cur[j >> 6] |= (1ULL << (j & 63));
                        }
                    }
                }

                // Tally counts word-by-word!
                // Wait: for ODD n in (~B2_cur & B3_cur), could n actually have A(n) == 2 via (a>=19, b>=19)?
                // YES! Check ONLY odd bits in (~B2_cur & B3_cur) — there are almost ZERO (~10,000 across 10^11)!
                // For EVEN n in (~B2_cur & B3_cur): since a=0 is in B2_cur AND n=2+2^a+2^b (a,b>=19) was already marked,
                // NO even n in (~B2_cur) can have A(n) == 2 (because for even n and a,b>=19, n-2^a-2^b is even > 2, never prime)!
                static constexpr u64 ODD_MASK = 0xAAAAAAAAAAAAAAAAULL; // bits 1,3,5,... (since blk is even!)
                u64 c0 = 0, c1 = 0, c2 = 0, c3 = 0;
                for (u32 w = 0; w < nw; ++w) {
                    u64 msk = (w + 1 == nw) ? last_mask : ~0ULL;
                    if (blk == 0 && w == 0) msk &= ~3ULL; // exclude n=0 and n=1!
                    u64 w0 = B0_cur[w] & msk;
                    u64 w1 = B1_ptr[w] & ~w0 & msk;
                    u64 b2 = B2_cur[w] & msk;
                    u64 w2 = b2 & ~w0 & ~w1;
                    u64 b3 = B3_cur[w] & msk;
                    u64 w3 = b3 & ~b2 & ~w0 & ~w1;

                    // Check odd bits in w3 for rare (a>=19, b>=19) A=2 hits!
                    u64 odd_w3 = w3 & ODD_MASK;
                    while (odd_w3) {
                        int bit = __builtin_ctzll(odd_w3);
                        odd_w3 &= odd_w3 - 1;
                        u64 n = blk + ((u64)w << 6) + bit;
                        bool is2 = false;
                        for (int a = 19; a <= max_a && !is2; ++a) {
                            u64 pa = 1ULL << a;
                            if (pa >= n) break;
                            u64 n1 = n - pa;
                            for (int b = a; b <= max_a; ++b) {
                                u64 pb = 1ULL << b;
                                if (pb >= n1) break;
                                if (wheel.is_prime(n1 - pb)) { is2 = true; break; }
                            }
                        }
                        if (is2) {
                            w3 &= ~(1ULL << bit);
                            w2 |= (1ULL << bit);
                        }
                    }

                    c0 += __builtin_popcountll(w0);
                    c1 += __builtin_popcountll(w1);
                    c2 += __builtin_popcountll(w2);
                    c3 += __builtin_popcountll(w3);

                    // Survivors not covered by B3_cur: run exact_A_direct!
                    u64 uncov = (~b3) & msk;
                    while (uncov) {
                        int bit = __builtin_ctzll(uncov);
                        uncov &= uncov - 1;
                        u64 n = blk + ((u64)w << 6) + bit;
                        res.surv3++;
                        int k = exact_A_direct(n, wheel);
                        if (k > 5) k = 5;
                        res.cnt[k]++;
                        if (k >= 4) res.ex4.push_back(n);
                    }
                }
                res.cnt[0] += c0;
                res.cnt[1] += c1;
                res.cnt[2] += c2;
                res.cnt[3] += c3;
            }
        }
    };

    std::thread t_a(worker), t_b(worker);
    t_a.join();
    t_b.join();

    u64 tot[6] = {0};
    u64 surv3 = 0;
    std::vector<u64> ex4;
    for (int c = 0; c < 4; ++c) {
        for (int k = 0; k < 6; ++k) tot[k] += cres[c].cnt[k];
        surv3 += cres[c].surv3;
        ex4.insert(ex4.end(), cres[c].ex4.begin(), cres[c].ex4.end());
    }
    std::sort(ex4.begin(), ex4.end());

    auto t2 = std::chrono::steady_clock::now();
    std::printf("ENGINE=B N=%llu A0=%llu A1=%llu A2=%llu A3=%llu A4=%llu A5=%llu surv3=%llu sieve_s=%.3f scan_s=%.3f total_s=%.3f\n",
                (unsigned long long)N,
                (unsigned long long)tot[0], (unsigned long long)tot[1],
                (unsigned long long)tot[2], (unsigned long long)tot[3],
                (unsigned long long)tot[4], (unsigned long long)tot[5],
                (unsigned long long)surv3,
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                std::chrono::duration<double>(t2 - t0).count());
    std::printf("B_EX4_CNT=%zu\n", ex4.size());
    for (size_t i = 0; i < ex4.size() && i < 200; ++i) {
        std::printf("EX4 %llu\n", (unsigned long long)ex4[i]);
    }
    return 0;
}
