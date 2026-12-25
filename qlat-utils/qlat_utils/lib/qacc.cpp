#include <qlat-utils/qacc-func.h>
#include <qlat-utils/qacc.h>
#include <qlat-utils/qassert.h>
#include <qlat-utils/timer.h>

namespace qlat
{  //

std::string show(const MemType mem_type)
{
  if (mem_type == MemType::Cpu) {
    return "cpu";
  } else if (mem_type == MemType::Acc) {
    return "acc";
  } else if (mem_type == MemType::Uvm) {
    return "uvm";
  } else if (mem_type == MemType::Both) {
    return "both";
  } else if (mem_type == MemType::Comm) {
    return "comm";
  } else if (mem_type == MemType::CommAcc) {
    return "comm_acc";
  } else {
    qassert(false);
    return "";
  }
}

MemType read_mem_type(const std::string& mem_type_str)
{
  if (mem_type_str == "cpu") {
    return MemType::Cpu;
  } else if (mem_type_str == "acc") {
    return MemType::Acc;
  } else if (mem_type_str == "uvm") {
    return MemType::Uvm;
  } else if (mem_type_str == "both") {
    return MemType::Both;
  } else if (mem_type_str == "comm") {
    return MemType::Comm;
  } else if (mem_type_str == "comm_acc") {
    return MemType::CommAcc;
  } else {
    qassert(false);
    return MemType::Cpu;
  }
}

// Process default memory type: host-only Cpu unless overridden by the
// q_default_mem_type environment variable (cpu, acc, uvm, comm, comm_acc).
// Both is dual-storage and must be requested explicitly per container.
MemType read_default_mem_type()
{
  const MemType mem_type =
      read_mem_type(get_env_default("q_default_mem_type", "cpu"));
  if (mem_type == MemType::Both) {
    qerr("q_default_mem_type=both is not supported; Both is explicit-only");
  }
  return mem_type;
}

MemType& get_default_mem_type()
{
  static MemType mem_type = read_default_mem_type();
  return mem_type;
}

Int& qacc_num_threads()
{
  static Int nt = get_env_long_default("q_acc_num_threads", 32);
  return nt;
}

}  // namespace qlat
