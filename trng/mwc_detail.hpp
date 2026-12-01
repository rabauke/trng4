// Copyright (c) 2000-2026, Heiko Bauke
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions
// are met:
//
//   * Redistributions of source code must retain the above copyright
//     notice, this list of conditions and the following disclaimer.
//
//   * Redistributions in binary form must reproduce the above
//     copyright notice, this list of conditions and the following
//     disclaimer in the documentation and/or other materials provided
//     with the distribution.
//
//   * Neither the name of the copyright holder nor the names of its
//     contributors may be used to endorse or promote products derived
//     from this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
// FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
// COPYRIGHT HOLDERS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT,
// INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
// (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
// SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
// HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT,
// STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
// ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED
// OF THE POSSIBILITY OF SUCH DAMAGE.

#if !(defined TRNG_MWC_DETAIL_HPP)

#define TRNG_MWC_DETAIL_HPP

#include <trng/cuda.hpp>
#include <trng/int_types.hpp>
#if defined _MSC_VER && (defined _M_X64 || defined _M_AMD64)
#include <intrin.h>
#pragma intrinsic(_umul128)
#elif defined _MSC_VER && (defined _M_ARM64 || defined _M_ARM64EC)
#include <intrin.h>
#endif

namespace trng {

  // Internal helpers of the scrambled multiply-with-carry engines.  The state of such an
  // engine is an integer s modulo m = A * b^k - 1.  Each step multiplies s by b^-1 mod m,
  // such that a jump by n steps is a multiplication by (b^-1)^n mod m.  The moduli exceed
  // 64 bits, therefore integers are stored as arrays of 32-bit limbs (least significant
  // limb first) and the arithmetic needs neither division nor 128-bit integer types.
  // Products modulo m are computed by Montgomery multiplication: for integers of N limbs
  // and R = 2^(32 N), mont_mul() returns a * b / R mod m, and an integer is in Montgomery
  // form when it is multiplied by R modulo m.  This code was inspired by the CUDA
  // implementation of these generators in NVIDIA's CCCL, for which Rory Mitchell suggested
  // the method.
  namespace mwc_detail {

    // The standard SplitMix64 output function.
    inline uint64_t splitmix64(uint64_t &state) {
      uint64_t z{(state += 0x9e3779b97f4a7c15ull)};
      z = (z ^ (z >> 30u)) * 0xbf58476d1ce4e5b9ull;
      z = (z ^ (z >> 27u)) * 0x94d049bb133111ebull;
      return z ^ (z >> 31u);
    }

    // hi * 2^64 + lo = a * b + c
    TRNG_CUDA_ENABLE
    inline void mul_add(const uint64_t a, const uint64_t b, const uint64_t c, uint64_t &hi,
                        uint64_t &lo) {
#if !defined TRNG_MWC_DETAIL_PORTABLE &&                                                   \
    defined __CUDA_ARCH__ && defined __CUDACC_VER_MAJOR__ &&                                 \
    (__CUDACC_VER_MAJOR__ > 11 ||                                                            \
     (__CUDACC_VER_MAJOR__ == 11 && __CUDACC_VER_MINOR__ >= 5))
      __extension__ typedef unsigned __int128 uint128_native;
      const uint128_native t{static_cast<uint128_native>(a) * b + c};
      lo = static_cast<uint64_t>(t);
      hi = static_cast<uint64_t>(t >> 64u);
#elif !defined TRNG_MWC_DETAIL_PORTABLE &&                                                   \
    (defined __CUDA_ARCH__ || defined __HIP_DEVICE_COMPILE__)
      lo = a * b + c;
      hi = __umul64hi(a, b) + (lo < c);
#elif !defined TRNG_MWC_DETAIL_PORTABLE &&                                                  \
    defined _MSC_VER && (defined _M_X64 || defined _M_AMD64) && !defined _M_ARM64EC
      uint64_t lo_with_c;
      lo = _umul128(a, b, &hi);
      lo_with_c = lo + c;
      hi += (lo_with_c < lo);
      lo = lo_with_c;
#elif !defined TRNG_MWC_DETAIL_PORTABLE &&                                                  \
    defined _MSC_VER && (defined _M_ARM64 || defined _M_ARM64EC)
      lo = a * b + c;
      hi = __umulh(a, b) + (lo < c);
#elif !defined TRNG_MWC_DETAIL_PORTABLE && defined __SIZEOF_INT128__
      __extension__ typedef unsigned __int128 uint128_native;
      const uint128_native t{static_cast<uint128_native>(a) * b + c};
      lo = static_cast<uint64_t>(t);
      hi = static_cast<uint64_t>(t >> 64u);
#else
      const uint64_t mask{0xffffffffu};
      const uint64_t a0{a & mask}, a1{a >> 32u}, b0{b & mask}, b1{b >> 32u};
      const uint64_t t0{a0 * b0 + (c & mask)};
      const uint64_t t1{a0 * b1 + (t0 >> 32u) + (c >> 32u)};
      const uint64_t t2{a1 * b0 + (t1 & mask)};
      hi = a1 * b1 + (t1 >> 32u) + (t2 >> 32u);
      lo = (t2 << 32u) | (t0 & mask);
#endif
    }

    template<int N>
    struct limbs {
      uint32_t w[N];
    };

    // a -= b, modulo 2^(32 N)
    template<int N>
    TRNG_CUDA_ENABLE void sub(limbs<N> &a, const limbs<N> &b) {
      uint64_t borrow{0};
      for (int i{0}; i < N; ++i) {
        const uint64_t t{static_cast<uint64_t>(a.w[i]) - b.w[i] - borrow};
        a.w[i] = static_cast<uint32_t>(t);
        borrow = (t >> 32u) & 1u;
      }
    }

    // a >= b ?
    template<int N>
    TRNG_CUDA_ENABLE bool geq(const limbs<N> &a, const limbs<N> &b) {
      for (int i{N - 1}; i >= 0; --i) {
        if (a.w[i] > b.w[i])
          return true;
        if (a.w[i] < b.w[i])
          return false;
      }
      return true;
    }

    // a = a * b / 2^(32 N) mod m (Montgomery multiplication), requires b < m and
    // 2^(32 N - 1) < m; as m = A * b^k - 1, the usual factor -1 / m mod 2^32 is one
    template<int N>
    TRNG_CUDA_ENABLE void mont_mul(limbs<N> &a, const limbs<N> &b, const limbs<N> &m) {
      uint32_t t[N + 1];
      for (int i{0}; i <= N; ++i)
        t[i] = 0;
      for (int i{0}; i < N; ++i) {
        // t = (t + a_i * b + u * m) / 2^32, where u makes the division exact
        const uint64_t ai{a.w[i]};
        const uint64_t u{static_cast<uint32_t>(t[0] + ai * b.w[0])};
        uint64_t cb{0}, cm{0};
        for (int j{0}; j < N; ++j) {
          cb += t[j] + ai * b.w[j];
          cm += static_cast<uint32_t>(cb) + u * m.w[j];
          if (j != 0)
            t[j - 1] = static_cast<uint32_t>(cm);
          cb >>= 32u;
          cm >>= 32u;
        }
        cb += t[N] + cm;
        t[N - 1] = static_cast<uint32_t>(cb);
        t[N] = static_cast<uint32_t>(cb >> 32u);
      }
      for (int i{0}; i < N; ++i)
        a.w[i] = t[i];
      // t < 2 m, such that one subtraction suffices; if t does not fit into N limbs, the
      // subtraction wraps around to the correct value
      if (t[N] != 0 or geq(a, m))
        sub(a, m);
    }

    // r = base^n, base and r in Montgomery form
    template<int N>
    TRNG_CUDA_ENABLE void mont_pow(limbs<N> &r, const limbs<N> &base, unsigned long long n,
                                   const limbs<N> &m) {
      limbs<N> p{base};
      // one in Montgomery form is 2^(32 N) - m; there is no carry, because m is odd
      for (int i{0}; i < N; ++i)
        r.w[i] = ~m.w[i];
      ++r.w[0];
      while (n != 0) {
        if ((n & 1u) != 0)
          mont_mul(r, p, m);
        n >>= 1u;
        if (n != 0)
          mont_mul(p, p, m);
      }
    }

    // r = base^(2^s), base and r in Montgomery form
    template<int N>
    TRNG_CUDA_ENABLE void mont_pow2(limbs<N> &r, const limbs<N> &base, unsigned s,
                                    const limbs<N> &m) {
      r = base;
      for (unsigned i{0}; i < s; ++i)
        mont_mul(r, r, m);
    }

  }  // namespace mwc_detail

}  // namespace trng

#endif
