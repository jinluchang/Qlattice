// vim: set ts=2 sw=2 expandtab:

// Copyright (c) 2022 Luchang Jin
// All rights reserved.

// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

#include <qlat-utils/config.h>
#include <qlat-utils/qassert.h>
#include <qlat-utils/rng-state.h>
#include <qlat-utils/sha256.h>
#include <qlat-utils/show.h>
#include <qlat-utils/timer.h>
#include <stdint.h>

#include <climits>
#include <cmath>
#include <cstring>
#include <istream>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace qlat
{  //

RngState& get_global_rng_state()
{
  static RngState rs;
  return rs;
}

void set_type(RngState& rs, const uint64_t type)
{
  qassert(ULONG_MAX == rs.type);
  qassert(ULONG_MAX != type);
  rs.type = type;
  rs.cacheAvail = 0;
  rs.gaussianAvail = false;
}

const size_t RNG_STATE_NUM_OF_INT32 = 2 + 8 + 2 + 2 + 3 * 2 + 2 + 1 + 1;

uint64_t patchTwoUint32(const uint32_t a, const uint32_t b)
{
  return (uint64_t)a << 32 | (uint64_t)b;
}

void splitTwoUint32(uint32_t& a, uint32_t& b, const uint64_t x)
{
  b = (uint32_t)x;
  a = (uint32_t)(x >> 32);
  qassert(x == patchTwoUint32(a, b));
}

void exportRngState(uint32_t* v, const RngState& rs)
{
  qassert(24 == RNG_STATE_NUM_OF_INT32);
  splitTwoUint32(v[0], v[1], rs.numBytes);
  for (Int i = 0; i < 8; ++i) {
    v[2 + i] = rs.hash[i];
  }
  splitTwoUint32(v[10], v[11], rs.type);
  splitTwoUint32(v[12], v[13], rs.index);
  for (Int i = 0; i < 3; ++i) {
    splitTwoUint32(v[14 + i * 2], v[14 + i * 2 + 1], rs.cache[i]);
  }
  union {
    RealD d;
    uint64_t l;
  } g;
  g.d = rs.gaussian;
  splitTwoUint32(v[20], v[21], g.l);
  v[22] = rs.cacheAvail;
  v[23] = rs.gaussianAvail;
}

void importRngState(RngState& rs, const uint32_t* v)
{
  qassert(24 == RNG_STATE_NUM_OF_INT32);
  rs.numBytes = patchTwoUint32(v[0], v[1]);
  for (Int i = 0; i < 8; ++i) {
    rs.hash[i] = v[2 + i];
  }
  rs.type = patchTwoUint32(v[10], v[11]);
  rs.index = patchTwoUint32(v[12], v[13]);
  for (Int i = 0; i < 3; ++i) {
    rs.cache[i] = patchTwoUint32(v[14 + i * 2], v[14 + i * 2 + 1]);
  }
  union {
    RealD d;
    uint64_t l;
  } g;
  g.l = patchTwoUint32(v[20], v[21]);
  rs.gaussian = g.d;
  rs.cacheAvail = v[22];
  rs.gaussianAvail = v[23];
}

void exportRngState(std::vector<uint32_t>& v, const RngState& rs)
{
  v.resize(RNG_STATE_NUM_OF_INT32);
  exportRngState(v.data(), rs);
}

void importRngState(RngState& rs, const std::vector<uint32_t>& v)
{
  qassert(RNG_STATE_NUM_OF_INT32 == v.size());
  importRngState(rs, v.data());
}

const char* RNG_STATE_BYTES_MAGIC = "QLATRNG";

const unsigned char RNG_STATE_BYTES_VERSION = 0x01;

static void append_uint32_le(std::string& data, const uint32_t x)
{
  data += (char)(x & 0xFF);
  data += (char)((x >> 8) & 0xFF);
  data += (char)((x >> 16) & 0xFF);
  data += (char)((x >> 24) & 0xFF);
}

static uint32_t read_uint32_le(const unsigned char* p)
{
  return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) |
         ((uint32_t)p[3] << 24);
}

std::string get_rng_state_bytes(const RngState& rs)
//  Serialize the complete state (hash, byte counter, type, index, word cache
//  and Box-Muller cache) so that a restored state continues the identical
//  stream.
{
  std::vector<uint32_t> v(RNG_STATE_NUM_OF_INT32);
  exportRngState(v, rs);
  std::string data;
  data.reserve(RNG_STATE_BYTES_SIZE);
  data.append(RNG_STATE_BYTES_MAGIC, RNG_STATE_BYTES_HEADER_SIZE - 1);
  data += (char)RNG_STATE_BYTES_VERSION;
  for (size_t i = 0; i < v.size(); ++i) {
    append_uint32_le(data, v[i]);
  }
  qassert(RNG_STATE_BYTES_SIZE == data.size());
  return data;
}

void set_rng_state_bytes(RngState& rs, const std::string& data)
//  Restore a state written by get_rng_state_bytes().
//  Validates everything BEFORE assigning, so a malformed ``data`` leaves ``rs``
//  untouched.  Throws std::invalid_argument (Cython maps it to ValueError).
{
  if (RNG_STATE_BYTES_SIZE != data.size()) {
    throw std::invalid_argument(ssprintf(
        "RngState.set_state: expected %lu bytes, got %lu",
        (unsigned long)RNG_STATE_BYTES_SIZE, (unsigned long)data.size()));
  }
  if (0 != std::memcmp(data.data(), RNG_STATE_BYTES_MAGIC,
                       RNG_STATE_BYTES_HEADER_SIZE - 1)) {
    throw std::invalid_argument(std::string("RngState.set_state: bad magic ") +
                                "(expected \"QLATRNG\")");
  }
  const unsigned char version =
      (unsigned char)data[RNG_STATE_BYTES_HEADER_SIZE - 1];
  if (RNG_STATE_BYTES_VERSION != version) {
    throw std::invalid_argument(
        ssprintf("RngState.set_state: unsupported version %d (expected %d)",
                 (int)version, (int)RNG_STATE_BYTES_VERSION));
  }
  std::vector<uint32_t> v(RNG_STATE_NUM_OF_INT32);
  const unsigned char* p =
      (const unsigned char*)data.data() + RNG_STATE_BYTES_HEADER_SIZE;
  for (size_t i = 0; i < v.size(); ++i) {
    v[i] = read_uint32_le(p + 4 * i);
  }
  if (3 < v[22]) {
    throw std::invalid_argument(
        ssprintf("RngState.set_state: invalid cacheAvail %u (expected 0..3)",
                 (unsigned)v[22]));
  }
  if (1 < v[23]) {
    throw std::invalid_argument(ssprintf(
        "RngState.set_state: invalid gaussianAvail %u (expected 0 or 1)",
        (unsigned)v[23]));
  }
  RngState rs_new;
  importRngState(rs_new, v);
  rs = rs_new;
}

std::ostream& operator<<(std::ostream& os, const RngState& rs)
{
  std::vector<uint32_t> v(RNG_STATE_NUM_OF_INT32);
  exportRngState(v, rs);
  for (size_t i = 0; i < v.size() - 1; ++i) {
    os << v[i] << " ";
  }
  os << v.back();
  return os;
}

std::istream& operator>>(std::istream& is, RngState& rs)
{
  std::vector<uint32_t> v(RNG_STATE_NUM_OF_INT32);
  for (size_t i = 0; i < v.size(); ++i) {
    is >> v[i];
  }
  importRngState(rs, v);
  return is;
}

std::string show(const RngState& rs) { return shows(rs); }

bool operator==(const RngState& rs1, const RngState& rs2)
{
  return 0 == std::memcmp(&rs1, &rs2, sizeof(RngState));
}

bool operator!=(const RngState& rs1, const RngState& rs2)
{
  return !(rs1 == rs2);
}

void reset(RngState& rs)
{
  memset((void*)&rs, 0, sizeof(RngState));
  rs.numBytes = 0;
  sha256::setInitialHash(rs.hash);
  rs.type = ULONG_MAX;
  rs.index = 0;
  rs.cache[0] = 0;
  rs.cache[1] = 0;
  rs.cache[2] = 0;
  rs.gaussian = 0.0;
  rs.cacheAvail = 0;
  rs.gaussianAvail = false;
}

void reset(RngState& rs, const std::string& seed)
{
  reset(rs);
  split_rng_state(rs, rs, seed);
}

void reset(RngState& rs, const Long seed) { reset(rs, show(seed)); }

void split_rng_state(RngState& rs, const RngState& rs0,
                     const std::string& sindex)
// produce a new rng ``rs'' uniquely identified by ``rs0'' and ``sindex''
// will not affect old rng ``rs0''
// the function should behave correctly even if ``rs'' is actually ``rs0''
{
  // The label is a byte string: ``sindex'' is appended verbatim (not through
  // printf's "%s" on c_str(), which would cut it at an embedded NUL byte), so
  // that every byte of the label participates in the hash.  The prefix format
  // is unchanged, so labels without a NUL byte hash exactly as before.
  std::string data;
  if (ULONG_MAX == rs0.type) {
    data = ssprintf("[%lu] {", rs0.index);
  } else {
    data = ssprintf("[%lu,%lu] {", rs0.type, rs0.index);
  }
  data += sindex;
  data += "}";
  const Int nBlocks = (data.length() - 1) / 64 + 1;
  data.resize(nBlocks * 64, ' ');
  sha256::processBlock(rs.hash, rs0.hash, (const uint8_t*)data.c_str());
  for (Int i = 1; i < nBlocks; ++i) {
    sha256::processBlock(rs.hash, rs.hash,
                         (const uint8_t*)data.c_str() + i * 64);
  }
  rs.numBytes = rs0.numBytes + nBlocks * 64;
  rs.type = ULONG_MAX;
  rs.index = 0;
  rs.cache[0] = 0;
  rs.cache[1] = 0;
  rs.cache[2] = 0;
  rs.gaussian = 0.0;
  rs.cacheAvail = 0;
  rs.gaussianAvail = false;
}

void split_rng_state(RngState& rs, const RngState& rs0, const Long sindex)
{
  split_rng_state(rs, rs0, show(sindex));
}

void compute_hash_with_input(uint32_t hash[8], const RngState& rs,
                             const std::string& input)
{
  sha256::processInput(hash, rs.hash, rs.numBytes,
                       (const uint8_t*)input.c_str(), input.length());
}

uint64_t rand_gen(RngState& rs)
{
  qassert(0 <= rs.cacheAvail && rs.cacheAvail <= 3);
  rs.index += 1;
  if (rs.cacheAvail > 0) {
    rs.cacheAvail -= 1;
    uint64_t r = rs.cache[rs.cacheAvail];
    rs.cache[rs.cacheAvail] = 0;
    return r;
  } else {
    uint32_t hash[8];
    if (ULONG_MAX == rs.type) {
      compute_hash_with_input(hash, rs, ssprintf("[%lu]", rs.index));
    } else {
      compute_hash_with_input(hash, rs,
                              ssprintf("[%lu,%lu]", rs.type, rs.index));
    }
    rs.cache[0] = patchTwoUint32(hash[0], hash[1]);
    rs.cache[1] = patchTwoUint32(hash[2], hash[3]);
    rs.cache[2] = patchTwoUint32(hash[4], hash[5]);
    rs.cacheAvail = 3;
    return patchTwoUint32(hash[6], hash[7]);
  }
}

RealD u_rand_gen(RngState& rs, const RealD lower, const RealD upper)
//  Uniform random number in [lower, upper) for lower < upper.
//  The (lower, upper) argument order matches std::uniform_real_distribution.
{
  uint64_t u = rand_gen(rs);
  const RealD fac =
      1.0 / (256.0 * 256.0 * 256.0 * 256.0) / (256.0 * 256.0 * 256.0 * 256.0);
  return u * fac * (upper - lower) + lower;
}

RealD g_rand_gen(RngState& rs, const RealD center, const RealD sigma)
{
  rs.index += 1;
  if (rs.gaussianAvail) {
    rs.gaussianAvail = false;
    return rs.gaussian * sigma + center;
  } else {
    // pick 2 uniform numbers in the square extending from
    // -1 to 1 in each direction, see if they are in the
    // unit circle, and try again if they are not.
    Int num_try = 1;
    RealD v1, v2, rsq;
    do {
      v1 = u_rand_gen(rs, -1.0, 1.0);
      v2 = u_rand_gen(rs, -1.0, 1.0);
      if ((num_try % 1000) == 0) {
        printf("WARNING: g_rand_gen: num_try=%d v1=%e v2=%e\n", num_try, v1,
               v2);
      }
      rsq = v1 * v1 + v2 * v2;
      num_try++;
    } while ((num_try < 10000) && (rsq >= 1.0 || rsq == 0));
    if (num_try > 9999) {
      printf(
          "WARNING: g_rand_gen: failed after 10000 tries (corrupted RNG?), "
          "returning ridiculous numbers (1e+10)\n");
      return 1e+10;
    }
    RealD fac = std::sqrt(-2.0 * std::log(rsq) / rsq);
    rs.gaussian = v1 * fac;
    rs.gaussianAvail = true;
    return v2 * fac * sigma + center;
  }
}

}  // namespace qlat
