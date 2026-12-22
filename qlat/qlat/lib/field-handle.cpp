#include <qlat/core.h>

#include <stdexcept>
#include <type_traits>
#include <utility>
#include <variant>

namespace qlat
{  //

namespace
{  //

template <typename Enum>
void throw_invalid_field_elem_type(const Enum elem_type)
{
  throw std::invalid_argument(
      "ValueError: Field: invalid field element type '" +
      std::to_string(static_cast<std::uint32_t>(elem_type)) + "'");
}

FieldPayload make_field_payload(const FieldElemType elem_type)
{
  switch (elem_type) {
    case FieldElemType::ColorMatrix:
      return FieldPayload(std::in_place_type<FieldT<ColorMatrix>>);
    case FieldElemType::WilsonMatrix:
      return FieldPayload(std::in_place_type<FieldT<WilsonMatrix>>);
    case FieldElemType::NonRelWilsonMatrix:
      return FieldPayload(std::in_place_type<FieldT<NonRelWilsonMatrix>>);
    case FieldElemType::IsospinMatrix:
      return FieldPayload(std::in_place_type<FieldT<IsospinMatrix>>);
    case FieldElemType::SpinMatrix:
      return FieldPayload(std::in_place_type<FieldT<SpinMatrix>>);
    case FieldElemType::WilsonVector:
      return FieldPayload(std::in_place_type<FieldT<WilsonVector>>);
    case FieldElemType::ComplexD:
      return FieldPayload(std::in_place_type<FieldT<ComplexD>>);
    case FieldElemType::ComplexF:
      return FieldPayload(std::in_place_type<FieldT<ComplexF>>);
    case FieldElemType::RealD:
      return FieldPayload(std::in_place_type<FieldT<RealD>>);
    case FieldElemType::RealF:
      return FieldPayload(std::in_place_type<FieldT<RealF>>);
    case FieldElemType::Long:
      return FieldPayload(std::in_place_type<FieldT<Long>>);
    case FieldElemType::Int:
      return FieldPayload(std::in_place_type<FieldT<Int>>);
    case FieldElemType::Char:
      return FieldPayload(std::in_place_type<FieldT<Char>>);
    case FieldElemType::Coordinate:
      return FieldPayload(std::in_place_type<FieldT<Coordinate>>);
    case FieldElemType::CoordinateD:
      return FieldPayload(std::in_place_type<FieldT<CoordinateD>>);
    case FieldElemType::None:
      break;
  }
  throw_invalid_field_elem_type(elem_type);
  return FieldPayload(std::in_place_type<FieldT<ComplexD>>);
}

SelectedFieldPayload make_selected_field_payload(const FieldElemType elem_type)
{
  switch (elem_type) {
    case FieldElemType::ColorMatrix:
      return SelectedFieldPayload(
          std::in_place_type<SelectedFieldT<ColorMatrix>>);
    case FieldElemType::WilsonMatrix:
      return SelectedFieldPayload(
          std::in_place_type<SelectedFieldT<WilsonMatrix>>);
    case FieldElemType::NonRelWilsonMatrix:
      return SelectedFieldPayload(
          std::in_place_type<SelectedFieldT<NonRelWilsonMatrix>>);
    case FieldElemType::IsospinMatrix:
      return SelectedFieldPayload(
          std::in_place_type<SelectedFieldT<IsospinMatrix>>);
    case FieldElemType::SpinMatrix:
      return SelectedFieldPayload(
          std::in_place_type<SelectedFieldT<SpinMatrix>>);
    case FieldElemType::WilsonVector:
      return SelectedFieldPayload(
          std::in_place_type<SelectedFieldT<WilsonVector>>);
    case FieldElemType::ComplexD:
      return SelectedFieldPayload(std::in_place_type<SelectedFieldT<ComplexD>>);
    case FieldElemType::ComplexF:
      return SelectedFieldPayload(std::in_place_type<SelectedFieldT<ComplexF>>);
    case FieldElemType::RealD:
      return SelectedFieldPayload(std::in_place_type<SelectedFieldT<RealD>>);
    case FieldElemType::RealF:
      return SelectedFieldPayload(std::in_place_type<SelectedFieldT<RealF>>);
    case FieldElemType::Long:
      return SelectedFieldPayload(std::in_place_type<SelectedFieldT<Long>>);
    case FieldElemType::Int:
      return SelectedFieldPayload(std::in_place_type<SelectedFieldT<Int>>);
    case FieldElemType::Char:
      return SelectedFieldPayload(std::in_place_type<SelectedFieldT<Char>>);
    case FieldElemType::Coordinate:
      return SelectedFieldPayload(
          std::in_place_type<SelectedFieldT<Coordinate>>);
    case FieldElemType::CoordinateD:
      return SelectedFieldPayload(
          std::in_place_type<SelectedFieldT<CoordinateD>>);
    case FieldElemType::None:
      break;
  }
  throw_invalid_field_elem_type(elem_type);
  return SelectedFieldPayload(std::in_place_type<SelectedFieldT<ComplexD>>);
}

SelectedPointsPayload make_selected_points_payload(
    const FieldElemType elem_type)
{
  switch (elem_type) {
    case FieldElemType::ColorMatrix:
      return SelectedPointsPayload(
          std::in_place_type<SelectedPointsT<ColorMatrix>>);
    case FieldElemType::WilsonMatrix:
      return SelectedPointsPayload(
          std::in_place_type<SelectedPointsT<WilsonMatrix>>);
    case FieldElemType::NonRelWilsonMatrix:
      return SelectedPointsPayload(
          std::in_place_type<SelectedPointsT<NonRelWilsonMatrix>>);
    case FieldElemType::IsospinMatrix:
      return SelectedPointsPayload(
          std::in_place_type<SelectedPointsT<IsospinMatrix>>);
    case FieldElemType::SpinMatrix:
      return SelectedPointsPayload(
          std::in_place_type<SelectedPointsT<SpinMatrix>>);
    case FieldElemType::WilsonVector:
      return SelectedPointsPayload(
          std::in_place_type<SelectedPointsT<WilsonVector>>);
    case FieldElemType::ComplexD:
      return SelectedPointsPayload(
          std::in_place_type<SelectedPointsT<ComplexD>>);
    case FieldElemType::ComplexF:
      return SelectedPointsPayload(
          std::in_place_type<SelectedPointsT<ComplexF>>);
    case FieldElemType::RealD:
      return SelectedPointsPayload(std::in_place_type<SelectedPointsT<RealD>>);
    case FieldElemType::RealF:
      return SelectedPointsPayload(std::in_place_type<SelectedPointsT<RealF>>);
    case FieldElemType::Long:
      return SelectedPointsPayload(std::in_place_type<SelectedPointsT<Long>>);
    case FieldElemType::Int:
      return SelectedPointsPayload(std::in_place_type<SelectedPointsT<Int>>);
    case FieldElemType::Char:
      return SelectedPointsPayload(std::in_place_type<SelectedPointsT<Char>>);
    case FieldElemType::Coordinate:
      return SelectedPointsPayload(
          std::in_place_type<SelectedPointsT<Coordinate>>);
    case FieldElemType::CoordinateD:
      return SelectedPointsPayload(
          std::in_place_type<SelectedPointsT<CoordinateD>>);
    case FieldElemType::None:
      break;
  }
  throw_invalid_field_elem_type(elem_type);
  return SelectedPointsPayload(std::in_place_type<SelectedPointsT<ComplexD>>);
}

}  // namespace

bool is_valid_field_elem_type(const FieldElemType elem_type) noexcept
{
  return is_valid_dtype(elem_type);
}

std::string field_elem_type_name(const FieldElemType elem_type)
{
  if (elem_type == FieldElemType::None) {
    return "None";
  }
  return dtype_name(elem_type);
}

FieldElemType field_elem_type_from_name(
    const std::string& elem_type_name) noexcept
{
  return dtype_from_name(elem_type_name);
}

DataType field_elem_type_data_type(const FieldElemType elem_type) noexcept
{
  switch (elem_type) {
    case FieldElemType::ColorMatrix:
    case FieldElemType::WilsonMatrix:
    case FieldElemType::NonRelWilsonMatrix:
    case FieldElemType::IsospinMatrix:
    case FieldElemType::SpinMatrix:
    case FieldElemType::WilsonVector:
    case FieldElemType::ComplexD:
      return DataType::ComplexD;
    case FieldElemType::ComplexF:
      return DataType::ComplexF;
    case FieldElemType::RealD:
      return DataType::RealD;
    case FieldElemType::RealF:
      return DataType::RealF;
    case FieldElemType::Long:
      return DataType::Long;
    case FieldElemType::Int:
      return DataType::Int;
    case FieldElemType::Char:
    case FieldElemType::Coordinate:
    case FieldElemType::CoordinateD:
    case FieldElemType::None:
      return DataType::None;
  }
  return DataType::None;
}

Field::Field()
    : data(std::in_place_type<FieldT<ComplexD>>),
      elem_type(FieldElemType::ComplexD)
{
}

Field::Field(const FieldElemType elem_type_arg)
    : data(make_field_payload(elem_type_arg)), elem_type(elem_type_arg)
{
}

Field::Field(const Geometry& geo, const Int multiplicity,
             const FieldElemType elem_type_arg)
    : Field(elem_type_arg)
{
  std::visit([&](auto& f) { f.init(geo, multiplicity); }, data);
}

Field& Field::operator=(const Field& other)
{
  if (this == &other) {
    return *this;
  }
  std::visit(
      [&](const auto& src) {
        using T = std::decay_t<decltype(src)>;
        T tmp;
        tmp.init(src);
        data = std::move(tmp);
      },
      other.data);
  elem_type = other.elem_type;
  return *this;
}

void Field::set_mem_type(const MemType mem_type) const
{
  // Only the payload vector changes memory type; the geometry box stays Both.
  std::visit([&](const auto& f) { f.field.set_mem_type(mem_type); }, data);
}

MemType Field::get_mem_type() const
{
  return std::visit([](const auto& f) { return f.field.get_mem_type(); }, data);
}

bool Field::is_initialized() const
{
  return std::visit([](const auto& f) { return f.initialized; }, data);
}

Int Field::get_multiplicity() const
{
  return std::visit([](const auto& f) { return f.multiplicity; }, data);
}

Geometry Field::get_geo() const
{
  return std::visit([](const auto& f) { return f.get_geo(); }, data);
}

DataView Field::view()
{
  return std::visit([](auto& f) { return f.view(); }, data);
}

DataView Field::view() const
{
  return std::visit([](const auto& f) { return f.view(); }, data);
}

SelectedField::SelectedField()
    : data(std::in_place_type<SelectedFieldT<ComplexD>>),
      elem_type(FieldElemType::ComplexD)
{
}

SelectedField::SelectedField(const FieldElemType elem_type_arg)
    : data(make_selected_field_payload(elem_type_arg)), elem_type(elem_type_arg)
{
}

SelectedField::SelectedField(const FieldSelection& fsel, const Int multiplicity,
                             const FieldElemType elem_type_arg)
    : SelectedField(elem_type_arg)
{
  if (multiplicity > 0) {
    std::visit([&](auto& sf) { sf.init(fsel, multiplicity); }, data);
  } else {
    std::visit([&](auto& sf) { share_field_selection(sf.fsel, fsel); }, data);
  }
}

SelectedField& SelectedField::operator=(const SelectedField& other)
{
  if (this == &other) {
    return *this;
  }
  std::visit(
      [&](const auto& src) {
        using T = std::decay_t<decltype(src)>;
        T tmp;
        tmp = src;
        data = std::move(tmp);
      },
      other.data);
  elem_type = other.elem_type;
  return *this;
}

void SelectedField::set_mem_type(const MemType mem_type) const
{
  std::visit([&](const auto& sf) { sf.field.set_mem_type(mem_type); }, data);
}

MemType SelectedField::get_mem_type() const
{
  return std::visit([](const auto& sf) { return sf.field.get_mem_type(); },
                    data);
}

bool SelectedField::is_initialized() const
{
  return std::visit([](const auto& sf) { return sf.initialized; }, data);
}

Int SelectedField::get_multiplicity() const
{
  return std::visit([](const auto& sf) { return sf.multiplicity; }, data);
}

Long SelectedField::get_n_elems() const
{
  return std::visit([](const auto& sf) { return sf.n_elems; }, data);
}

Geometry SelectedField::get_geo() const
{
  return std::visit([](const auto& sf) { return sf.get_geo(); }, data);
}

DataView SelectedField::view()
{
  return std::visit([](auto& sf) { return sf.view(); }, data);
}

DataView SelectedField::view() const
{
  return std::visit([](const auto& sf) { return sf.view(); }, data);
}

FieldSelection& SelectedField::get_fsel()
{
  return std::visit([](auto& sf) -> FieldSelection& { return sf.fsel; }, data);
}

const FieldSelection& SelectedField::get_fsel() const
{
  return std::visit(
      [](const auto& sf) -> const FieldSelection& { return sf.fsel; }, data);
}

SelectedPoints::SelectedPoints()
    : data(std::in_place_type<SelectedPointsT<ComplexD>>),
      elem_type(FieldElemType::ComplexD)
{
}

SelectedPoints::SelectedPoints(const FieldElemType elem_type_arg)
    : data(make_selected_points_payload(elem_type_arg)),
      elem_type(elem_type_arg)
{
}

SelectedPoints::SelectedPoints(const PointsSelection& psel,
                               const Int multiplicity,
                               const FieldElemType elem_type_arg)
    : SelectedPoints(elem_type_arg)
{
  if (multiplicity > 0) {
    std::visit([&](auto& sp) { sp.init(psel, multiplicity); }, data);
  } else {
    std::visit([&](auto& sp) { share_points_selection(sp.psel, psel); }, data);
  }
}

SelectedPoints::SelectedPoints(const Long n_points, const Int multiplicity,
                               const PointsDistType points_dist_type,
                               const FieldElemType elem_type_arg)
    : SelectedPoints(elem_type_arg)
{
  std::visit(
      [&](auto& sp) { sp.init(n_points, multiplicity, points_dist_type); },
      data);
}

SelectedPoints& SelectedPoints::operator=(const SelectedPoints& other)
{
  if (this == &other) {
    return *this;
  }
  std::visit(
      [&](const auto& src) {
        using T = std::decay_t<decltype(src)>;
        T tmp;
        tmp = src;
        data = std::move(tmp);
      },
      other.data);
  elem_type = other.elem_type;
  return *this;
}

void SelectedPoints::set_mem_type(const MemType mem_type) const
{
  std::visit([&](const auto& sp) { sp.points.set_mem_type(mem_type); }, data);
}

MemType SelectedPoints::get_mem_type() const
{
  return std::visit([](const auto& sp) { return sp.points.get_mem_type(); },
                    data);
}

bool SelectedPoints::is_initialized() const
{
  return std::visit([](const auto& sp) { return sp.initialized; }, data);
}

Int SelectedPoints::get_multiplicity() const
{
  return std::visit([](const auto& sp) { return sp.multiplicity; }, data);
}

Long SelectedPoints::get_n_points() const
{
  return std::visit([](const auto& sp) { return sp.n_points; }, data);
}

PointsDistType SelectedPoints::get_points_dist_type() const
{
  return std::visit([](const auto& sp) { return sp.points_dist_type; }, data);
}

DataView SelectedPoints::view()
{
  return std::visit([](auto& sp) { return sp.view(); }, data);
}

DataView SelectedPoints::view() const
{
  return std::visit([](const auto& sp) { return sp.view(); }, data);
}

PointsSelection& SelectedPoints::get_psel()
{
  return std::visit([](auto& sp) -> PointsSelection& { return sp.psel; }, data);
}

const PointsSelection& SelectedPoints::get_psel() const
{
  return std::visit(
      [](const auto& sp) -> const PointsSelection& { return sp.psel; }, data);
}

}  // namespace qlat
