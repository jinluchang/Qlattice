#include <qlat-utils/mpi-auto.h>

#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

static bool check(const bool ok, const std::string& label)
{
  if (not ok) {
    std::cerr << "FAILED: " << label << std::endl;
    return false;
  }
  return true;
}

static qlat::Int fail_allgather(void*, const void*, const qlat::Long)
{
  return 1;
}

static qlat::Int oversize_allgather(void* recvbuf, const void* sendbuf,
                                    const qlat::Long size)
{
  // The qlat-utils wire record is two fixed fields: a 64-bit length first,
  // followed by the 64-bit priority.  Mirror the two rank records so the
  // helper sees a selected length that cannot be broadcast.
  if (size < (qlat::Long)sizeof(std::uint64_t)) {
    return 2;
  }
  std::memcpy(recvbuf, sendbuf, (std::size_t)size);
  std::memcpy((char*)recvbuf + size, sendbuf, (std::size_t)size);
  const std::uint64_t huge =
      (std::uint64_t)std::numeric_limits<qlat::Int>::max() + 1;
  std::memcpy(recvbuf, &huge, sizeof(huge));
  std::memcpy((char*)recvbuf + size, &huge, sizeof(huge));
  return 0;
}

int main()
{
  using qlat::mpi_auto_error;
  bool ok = true;
  ok = check(mpi_auto_error("") == "", "empty input") and ok;
  ok = check(mpi_auto_error(std::string()) == "", "default empty input") and ok;
  ok = check(mpi_auto_error("", 123) == "", "empty input ignores priority") and
       ok;
  const std::string error = "ValueError: bad root: [1]\nsecond line";
  const std::string got = mpi_auto_error(error);
  ok = check(got == error, "exact default-priority message") and ok;
  const std::string got_priority = mpi_auto_error(error, 7);
  ok = check(got_priority == error, "exact explicit-priority message") and ok;
  const std::string long_error = "ValueError: " + std::string(1 << 20, 'x');
  ok = check(mpi_auto_error(long_error) == long_error,
             "exact long message on single-rank fast path") and
       ok;
  if (not ok) {
    return 1;
  }
  // Exercise the two multi-rank error paths without an MPI session by using
  // the public hook getters with two simulated nodes.
  qlat::Int& num_node = qlat::get_num_node_internal();
  const qlat::Int saved_num_node = num_node;
  const qlat::MpiAllgatherFuncPtr saved_allgather =
      qlat::get_allgather_byte_vec_ptr();
  num_node = 2;
  qlat::get_allgather_byte_vec_ptr() = fail_allgather;
  bool transport_threw = false;
  try {
    (void)mpi_auto_error("ValueError: transport failure");
  } catch (const std::runtime_error&) {
    transport_threw = true;
  }
  ok = check(transport_threw, "allgather transport failure throws") and ok;
  qlat::get_allgather_byte_vec_ptr() = oversize_allgather;
  bool oversize_threw = false;
  try {
    (void)mpi_auto_error("ValueError: oversize failure");
  } catch (const std::runtime_error&) {
    oversize_threw = true;
  }
  ok = check(oversize_threw, "oversize selected error throws") and ok;
  qlat::get_allgather_byte_vec_ptr() = saved_allgather;
  num_node = saved_num_node;
  ok = check(qlat::get_num_node() == saved_num_node,
             "restored simulated node count") and
       ok;
  if (not ok) {
    return 1;
  }
  std::cout << "mpi_auto_error C++ contract checks passed" << std::endl;
  return 0;
}
