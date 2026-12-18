#include <qlat/qlat.h>
#include <qlat-utils/lat-data-func.h>

#include <complex>
#include <iostream>
#include <string>
#include <vector>

using namespace qlat;
using namespace std;

inline std::string show_lat_data_any(const LatData& any)
{
  switch (any.dtype) {
    case DataType::ComplexD: {
      const LatDataT<ComplexD>& view = any.as_typed<ComplexD>();
      return show(view);
    }
    case DataType::RealD: {
      const LatDataT<RealD>& view = any.as_typed<RealD>();
      return show(view);
    }
    case DataType::ComplexF: {
      const LatDataT<ComplexF>& view = any.as_typed<ComplexF>();
      return show(view);
    }
    case DataType::RealF: {
      const LatDataT<RealF>& view = any.as_typed<RealF>();
      return show(view);
    }
    case DataType::Int: {
      const LatDataT<Int>& view = any.as_typed<Int>();
      return show(view);
    }
    case DataType::Long: {
      const LatDataT<Long>& view = any.as_typed<Long>();
      return show(view);
    }
  }
  return "";
}

int main(int argc, char* argv[])
{
  std::vector<Coordinate> size_node_list;
  size_node_list.push_back(Coordinate(1, 1, 1, 1));
  begin(&argc, &argv, size_node_list);
  if (argc != 2) {
    displayln_info("usage: ./lat-data-show filename");
    exit(-1);
  }
  const std::string fn(argv[1]);
  LatData any;
  any.load(fn);
  display_info(show_lat_data_any(any));
  end();
  return 0;
}
