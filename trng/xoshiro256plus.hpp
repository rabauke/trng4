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

#if !(defined TRNG_XOSHIRO256PLUS_HPP)

#define TRNG_XOSHIRO256PLUS_HPP

#include <trng/cuda.hpp>
#include <trng/limits.hpp>
#include <trng/utility.hpp>
#include <trng/int_types.hpp>
#include <trng/generate_canonical.hpp>
#include <climits>
#include <stdexcept>
#include <ostream>
#include <istream>
#if defined _MSC_VER && __cplusplus <= 201703
#include <ciso646>
#endif

namespace trng {

  class xoshiro256plus {
  public:
    // Uniform random number generator concept
    using result_type = uint64_t;
    TRNG_CUDA_ENABLE
    result_type operator()();

  private:
    static constexpr result_type min_ = 0;
    static constexpr result_type max_ = ~result_type(0);

  public:
    TRNG_CUDA_ENABLE
    static constexpr result_type min() { return min_; }
    TRNG_CUDA_ENABLE
    static constexpr result_type max() { return max_; }

    // Status class
    class status_type {
      result_type r[4]{result_type(1) << 63, 0, 0, 0};

    public:
      status_type() = default;
      explicit status_type(result_type r0, result_type r1, result_type r2, result_type r3)
          : r{r0, r1, r2, r3} {}

      friend class xoshiro256plus;

      // Equality comparable concept
      friend bool operator==(const status_type &, const status_type &);
      friend bool operator!=(const status_type &, const status_type &);

      // Streamable concept
      template<typename char_t, typename traits_t>
      friend std::basic_ostream<char_t, traits_t> &operator<<(
          std::basic_ostream<char_t, traits_t> &out, const status_type &S) {
        std::ios_base::fmtflags flags(out.flags());
        out.flags(std::ios_base::dec | std::ios_base::fixed | std::ios_base::left);
        out << '(' << S.r[0] << ' ' << S.r[1] << ' ' << S.r[2] << ' ' << S.r[3] << ')';
        out.flags(flags);
        return out;
      }

      template<typename char_t, typename traits_t>
      friend std::basic_istream<char_t, traits_t> &operator>>(
          std::basic_istream<char_t, traits_t> &in, status_type &S) {
        status_type S_new;
        std::ios_base::fmtflags flags(in.flags());
        in.flags(std::ios_base::dec | std::ios_base::fixed | std::ios_base::left);
        in >> utility::delim('(') >> S_new.r[0] >> utility::delim(' ') >> S_new.r[1] >>
            utility::delim(' ') >> S_new.r[2] >> utility::delim(' ') >> S_new.r[3] >>
            utility::delim(')');
        if (in)
          S = S_new;
        in.flags(flags);
        return in;
      }
    };

    // Random number engine concept
    explicit xoshiro256plus();
    explicit xoshiro256plus(unsigned long);
    explicit xoshiro256plus(result_type s0, result_type s1, result_type s2, result_type s3);

    template<typename gen>
    explicit xoshiro256plus(gen &g) {
      seed(g);
    }

    void seed();
    void seed(unsigned long);
    template<typename gen>
    void seed(gen &g) {
      for (int k{0}; k < 4; ++k) {
        result_type r{0};
        for (int i{0}; i < 2; ++i) {
          r <<= 32u;
          r += g();
        }
        S.r[k] = r;
      }
      if (S.r[0] == 0 and S.r[1] == 0 and S.r[2] == 0 and S.r[3] == 0)
        S.r[0] |= result_type(1) << 63u;
    }
    void seed(result_type s0, result_type s1, result_type s2, result_type s3);

    // Equality comparable concept
    friend bool operator==(const xoshiro256plus &, const xoshiro256plus &);
    friend bool operator!=(const xoshiro256plus &, const xoshiro256plus &);

    // Streamable concept
    template<typename char_t, typename traits_t>
    friend std::basic_ostream<char_t, traits_t> &operator<<(
        std::basic_ostream<char_t, traits_t> &out, const xoshiro256plus &R) {
      std::ios_base::fmtflags flags(out.flags());
      out.flags(std::ios_base::dec | std::ios_base::fixed | std::ios_base::left);
      out << '[' << name() << ' ' << R.S << ']';
      out.flags(flags);
      return out;
    }

    template<typename char_t, typename traits_t>
    friend std::basic_istream<char_t, traits_t> &operator>>(
        std::basic_istream<char_t, traits_t> &in, xoshiro256plus &R) {
      status_type S_new;
      std::ios_base::fmtflags flags(in.flags());
      in.flags(std::ios_base::dec | std::ios_base::fixed | std::ios_base::left);
      in >> utility::ignore_spaces();
      in >> utility::delim('[') >> utility::delim(name()) >>
          utility::delim(' ') >> S_new >> utility::delim(']');
      if (in) {
        R.S = S_new;
      }
      in.flags(flags);
      return in;
    }

    // Parallel random number generator concept
    //    TRNG_CUDA_ENABLE
    //    void split(unsigned int, unsigned int);
    TRNG_CUDA_ENABLE
    void jump2(unsigned int);
    TRNG_CUDA_ENABLE
    void jump(unsigned long long);
    TRNG_CUDA_ENABLE
    void discard(unsigned long long);

    // Other useful methods
    static const char *name();
    TRNG_CUDA_ENABLE
    long operator()(long);

  private:
    status_type S;
    static const char *const name_str;

    TRNG_CUDA_ENABLE
    void step();

    // The state transition is a linear map over F_2. Its characteristic polynomial p lets us
    // represent a jump by n steps with x^n mod p: evaluating that polynomial at the transition
    // map gives the same result as applying the map n times (see
    // https://prng.di.unimi.it/f2x.c).

    struct polynomial {
      result_type c[4];

      TRNG_CUDA_ENABLE
      constexpr polynomial() : c{0, 0, 0, 0} {}

      TRNG_CUDA_ENABLE
      constexpr polynomial(const result_type c0, const result_type c1, const result_type c2,
                           const result_type c3)
          : c{c0, c1, c2, c3} {}

      TRNG_CUDA_ENABLE
      result_type &operator[](const int i) { return c[i]; }

      TRNG_CUDA_ENABLE
      constexpr const result_type &operator[](const int i) const { return c[i]; }
    };

    template<unsigned int... Is>
    struct index_seq {};

    template<typename A, typename B>
    struct concat_seq;

    template<unsigned int... As, unsigned int... Bs>
    struct concat_seq<index_seq<As...>, index_seq<Bs...>> {
      using type = index_seq<As..., (static_cast<unsigned int>(sizeof...(As)) + Bs)...>;
    };

    template<unsigned int N, typename = void>
    struct make_index_seq : concat_seq<typename make_index_seq<N / 2u>::type,
                                       typename make_index_seq<N - N / 2u>::type> {};

    template<typename Dummy>
    struct make_index_seq<0u, Dummy> {
      using type = index_seq<>;
    };

    template<typename Dummy>
    struct make_index_seq<1u, Dummy> {
      using type = index_seq<0u>;
    };

    struct byte_reduction_table {
      polynomial entry[256];

      TRNG_CUDA_ENABLE
      static constexpr polynomial shift_left1(const polynomial &a) {
        return polynomial(a.c[0] << 1u, (a.c[1] << 1u) | (a.c[0] >> 63u),
                          (a.c[2] << 1u) | (a.c[1] >> 63u), (a.c[3] << 1u) | (a.c[2] >> 63u));
      }

      TRNG_CUDA_ENABLE
      static constexpr polynomial xor_poly(const polynomial &a, const polynomial &b) {
        return polynomial(a.c[0] ^ b.c[0], a.c[1] ^ b.c[1], a.c[2] ^ b.c[2], a.c[3] ^ b.c[3]);
      }

      TRNG_CUDA_ENABLE
      static constexpr polynomial build_entry(const unsigned int n, const unsigned int bit,
                                              const polynomial &p) {
        return bit == 8u ? polynomial()
                         : xor_poly(((n >> bit) & 1u) ? p : polynomial(),
                                    build_entry(n, bit + 1u, shift_left1(p)));
      }

      TRNG_CUDA_ENABLE
      static constexpr polynomial make_entry(const unsigned int n) {
        // The 256 low-order coefficients of the characteristic polynomial of xoshiro256.
        // Its degree is 241, so multiplying by any byte (degree <= 7) fits in 256 bits.
        return build_entry(n, 0u,
                           polynomial(0x9d116f2bb0f0f001ull, 0x0280002bcefd1a5eull,
                                      0x04b4edcf26259f85ull, 0x0003c03c3f3ecb19ull));
      }

      template<unsigned int... Is>
      TRNG_CUDA_ENABLE
      constexpr byte_reduction_table(index_seq<Is...>) : entry{make_entry(Is)...} {}

      TRNG_CUDA_ENABLE
      constexpr byte_reduction_table()
          : byte_reduction_table(typename make_index_seq<256u>::type()) {}
    };

    TRNG_CUDA_ENABLE
    static result_type spread_bits(uint32_t);

    TRNG_CUDA_ENABLE
    static void mul_x(polynomial &);

    TRNG_CUDA_ENABLE
    static void square_mod(polynomial &);

    TRNG_CUDA_ENABLE
    void jump_poly(const polynomial &);
  };

  // Inline and template methods

  TRNG_CUDA_ENABLE
  inline void xoshiro256plus::step() {
    const result_type t{S.r[1] << 17};
    S.r[2] ^= S.r[0];
    S.r[3] ^= S.r[1];
    S.r[1] ^= S.r[2];
    S.r[0] ^= S.r[3];
    S.r[2] ^= t;
    S.r[3] = (S.r[3] << 45) | (S.r[3] >> (64 - 45));
  }

  TRNG_CUDA_ENABLE
  inline xoshiro256plus::result_type xoshiro256plus::operator()() {
    step();
    return S.r[0] + S.r[3];
  }

  TRNG_CUDA_ENABLE
  inline long xoshiro256plus::operator()(long x) {
    return static_cast<long>(utility::uniformco<double, xoshiro256plus>(*this) * x);
  }

  // Parallel random number generator concept

  // Interleave zeros between the 32 bits of v to square a 32-bit F_2 polynomial.
  TRNG_CUDA_ENABLE
  inline xoshiro256plus::result_type xoshiro256plus::spread_bits(const uint32_t v) {
    result_type x{v};
    x = (x | (x << 16u)) & 0x0000ffff0000ffffull;
    x = (x | (x << 8u)) & 0x00ff00ff00ff00ffull;
    x = (x | (x << 4u)) & 0x0f0f0f0f0f0f0f0full;
    x = (x | (x << 2u)) & 0x3333333333333333ull;
    x = (x | (x << 1u)) & 0x5555555555555555ull;
    return x;
  }

  // Multiply a by x modulo p. The four words store coefficients in increasing degree order;
  // when the x^256 term appears, reduce it using the characteristic polynomial p.
  TRNG_CUDA_ENABLE
  inline void xoshiro256plus::mul_x(polynomial &a) {
    // The 256 low-order coefficients of the characteristic polynomial of xoshiro256.
    const polynomial p{0x9d116f2bb0f0f001ull, 0x0280002bcefd1a5eull, 0x04b4edcf26259f85ull,
                       0x0003c03c3f3ecb19ull};
    const result_type mask{result_type(0) - (a[3] >> 63u)};
    a[3] = ((a[3] << 1u) | (a[2] >> 63u)) ^ (p[3] & mask);
    a[2] = ((a[2] << 1u) | (a[1] >> 63u)) ^ (p[2] & mask);
    a[1] = ((a[1] << 1u) | (a[0] >> 63u)) ^ (p[1] & mask);
    a[0] = (a[0] << 1u) ^ (p[0] & mask);
  }

  // Square a modulo p in F_2[x]: (sum a_k x^k)^2 = sum a_k x^(2k), then reduce the upper
  // 256 bits modulo x^256 + p one byte at a time using precomputed multiples of p.
  TRNG_CUDA_ENABLE
  inline void xoshiro256plus::square_mod(polynomial &a) {
    static constexpr byte_reduction_table tbl{};
    const result_type s0{spread_bits(static_cast<uint32_t>(a[0]))};
    const result_type s1{spread_bits(static_cast<uint32_t>(a[0] >> 32u))};
    const result_type s2{spread_bits(static_cast<uint32_t>(a[1]))};
    const result_type s3{spread_bits(static_cast<uint32_t>(a[1] >> 32u))};
    result_type r0{spread_bits(static_cast<uint32_t>(a[2]))};
    result_type r1{spread_bits(static_cast<uint32_t>(a[2] >> 32u))};
    result_type r2{spread_bits(static_cast<uint32_t>(a[3]))};
    result_type r3{spread_bits(static_cast<uint32_t>(a[3] >> 32u))};
    for (int i{0}; i < 32; ++i) {
      const polynomial &red{tbl.entry[r3 >> 56u]};
      r3 = ((r3 << 8u) | (r2 >> 56u)) ^ red[3];
      r2 = ((r2 << 8u) | (r1 >> 56u)) ^ red[2];
      r1 = ((r1 << 8u) | (r0 >> 56u)) ^ red[1];
      r0 = (r0 << 8u) ^ red[0];
    }
    a[0] = r0 ^ s0;
    a[1] = r1 ^ s1;
    a[2] = r2 ^ s2;
    a[3] = r3 ^ s3;
  }

  // Apply poly to the state: coefficient k selects the state after k transitions, and XOR
  // combines the selected states. For a jump by n steps, poly is x^n mod p.
  TRNG_CUDA_ENABLE
  inline void xoshiro256plus::jump_poly(const polynomial &poly) {
    result_type t0{0}, t1{0}, t2{0}, t3{0};
    for (int w{0}; w < 4; ++w) {
      result_type word{poly[w]};
      for (int b{0}; b < 64; ++b) {
        const result_type mask{result_type(0) - (word & 1u)};
        t0 ^= S.r[0] & mask;
        t1 ^= S.r[1] & mask;
        t2 ^= S.r[2] & mask;
        t3 ^= S.r[3] & mask;
        step();
        word >>= 1u;
      }
    }
    S.r[0] = t0;
    S.r[1] = t1;
    S.r[2] = t2;
    S.r[3] = t3;
  }

  TRNG_CUDA_ENABLE
  inline void xoshiro256plus::jump2(const unsigned int s) {
    // Repeated squaring gives x^(2^s) mod p, the polynomial for a jump of 2^s steps.
    polynomial poly{2, 0, 0, 0};  // x
    for (unsigned int i{0}; i < s; ++i)
      square_mod(poly);
    jump_poly(poly);
  }

  TRNG_CUDA_ENABLE
  inline void xoshiro256plus::jump(unsigned long long s) {
    if (s < 8192) {  // stepping is faster for short distances
      for (unsigned long long i{0}; i < s; ++i)
        step();
    } else {
      // Binary exponentiation computes x^s mod p, the polynomial for a jump of s steps.
      polynomial poly{1, 0, 0, 0};
      int k{63};
      while (((s >> k) & 1u) == 0)
        --k;
      for (; k >= 0; --k) {
        square_mod(poly);
        if ((s >> k) & 1u)
          mul_x(poly);
      }
      jump_poly(poly);
    }
  }

  TRNG_CUDA_ENABLE
  inline void xoshiro256plus::discard(unsigned long long s) {
    jump(s);
  }

}  // namespace trng

#endif
