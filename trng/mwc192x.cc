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

#include "mwc192x.hpp"

namespace trng {

  // Uniform random number generator concept

  // Status class

  // Equality comparable concept
  bool operator==(const mwc192x::status_type &S1, const mwc192x::status_type &S2) {
    return S1.x == S2.x and S1.y == S2.y and S1.c == S2.c;
  }

  bool operator!=(const mwc192x::status_type &S1, const mwc192x::status_type &S2) {
    return not(S1 == S2);
  }

  // Random number engine concept
  mwc192x::mwc192x() = default;

  mwc192x::mwc192x(unsigned long s) {
    seed(s);
  }

  mwc192x::mwc192x(result_type x, result_type y, result_type c) {
    seed(x, y, c);
  }

  void mwc192x::seed() {
    (*this) = mwc192x();
  }

  void mwc192x::seed(unsigned long s) {
    uint64_t z{s};
    S.x = mwc_detail::splitmix64(z);
    S.y = mwc_detail::splitmix64(z);
    result_type hi, lo;
    mwc_detail::mul_add(mwc_detail::splitmix64(z), mult - 2u, 0u, hi, lo);
    S.c = hi + 1u;
  }

  void mwc192x::seed(result_type x, result_type y, result_type c) {
    S.x = x;
    S.y = y;
    S.c = clamp_carry(c);
  }

  // Equality comparable concept
  bool operator==(const mwc192x &R1, const mwc192x &R2) {
    return R1.S == R2.S;
  }

  bool operator!=(const mwc192x &R1, const mwc192x &R2) {
    return not(R1 == R2);
  }

  // Parallel random number generator concept

  // Other useful methods
  const char *const mwc192x::name_str = "mwc192x";

  const char *mwc192x::name() {
    return name_str;
  }

}  // namespace trng
