#pragma once

#include <qlat-utils/show.h>

#include <vector>

namespace qlat
{  //

struct API CommPackInfo {
  Long offset;
  Long buffer_idx;
  Long size;
};

struct API CommMsgInfo {
  Int id_node;
  Long buffer_idx;
  Long size;
};

struct API CommPlan {
  Long total_send_size;  // send buffer size
  std::vector<CommMsgInfo> send_msg_infos;
  std::vector<CommPackInfo> send_pack_infos;
  Long total_recv_size;  // recv buffer size
  std::vector<CommMsgInfo> recv_msg_infos;
  std::vector<CommPackInfo> recv_pack_infos;
};

}  // namespace qlat
