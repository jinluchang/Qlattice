#include <qlat/core.h>

#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <variant>

#include "field-dispatch.h"

namespace qlat
{  //

namespace
{  //

FieldPayload make_field_payload(const FieldElemType elem_type)
{
  if (!is_valid_field_elem_type(elem_type)) {
    throw std::invalid_argument(
        field_detail::invalid_field_elem_type_message(elem_type));
  }
  return field_detail::visit_field_elem_type(
      elem_type, [](auto tag) -> FieldPayload {
        using M = typename decltype(tag)::type;
        return FieldPayload(std::in_place_type<FieldT<M>>);
      });
}

SelectedFieldPayload make_selected_field_payload(const FieldElemType elem_type)
{
  if (!is_valid_field_elem_type(elem_type)) {
    throw std::invalid_argument(
        field_detail::invalid_field_elem_type_message(elem_type));
  }
  return field_detail::visit_field_elem_type(
      elem_type, [](auto tag) -> SelectedFieldPayload {
        using M = typename decltype(tag)::type;
        return SelectedFieldPayload(std::in_place_type<SelectedFieldT<M>>);
      });
}

SelectedPointsPayload make_selected_points_payload(
    const FieldElemType elem_type)
{
  if (!is_valid_field_elem_type(elem_type)) {
    throw std::invalid_argument(
        field_detail::invalid_field_elem_type_message(elem_type));
  }
  return field_detail::visit_field_elem_type(
      elem_type, [](auto tag) -> SelectedPointsPayload {
        using M = typename decltype(tag)::type;
        return SelectedPointsPayload(std::in_place_type<SelectedPointsT<M>>);
      });
}

}  // namespace

Field::Field()
    : data(std::in_place_type<FieldT<ComplexD>>),
      elem_type(FieldElemType::ComplexD)
{
  (void)field_elem_type_info(elem_type);
}

Field::Field(const FieldElemType elem_type_arg)
    : data(make_field_payload(elem_type_arg)), elem_type(elem_type_arg)
{
  field_detail::check_handle_metadata(*this, "Field::Field");
}

Field::Field(const Geometry& geo, const Int multiplicity,
             const FieldElemType elem_type_arg)
    : Field(elem_type_arg)
{
  field_detail::visit_payload(
      data, [&](auto& f, auto) { f.init(geo, multiplicity); });
}

Field& Field::operator=(const Field& other)
{
  if (this == &other) {
    return *this;
  }
  field_detail::check_handle_metadata(other, "Field::operator=");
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

Long Field::get_n_sites() const
{
  field_detail::check_handle_metadata(*this, "Field::get_n_sites");
  return std::visit(
      [](const auto& f) -> Long {
        if (f.multiplicity > 0) {
          return static_cast<Long>(f.field.size()) / f.multiplicity;
        }
        return 0;
      },
      data);
}

std::size_t Field::get_sizeof_m() const
{
  const DataType dtype =
      field_detail::checked_handle_dtype(*this, "Field::get_sizeof_m");
  return field_elem_type_info(dtype).sizeof_m;
}

Coordinate Field::get_total_site() const { return get_geo().total_site(); }

Geometry Field::get_geo() const
{
  return std::visit(
      [](const auto& f) {
        if (!f.initialized || f.geo.null()) {
          return Geometry();
        }
        return f.get_geo();
      },
      data);
}

DataView Field::view()
{
  field_detail::check_handle_metadata(*this, "Field::view");
  return std::visit([](auto& f) { return f.view(); }, data);
}

DataView Field::view() const
{
  field_detail::check_handle_metadata(*this, "Field::view");
  return std::visit([](const auto& f) { return f.view(); }, data);
}

SelectedField::SelectedField()
    : data(std::in_place_type<SelectedFieldT<ComplexD>>),
      elem_type(FieldElemType::ComplexD)
{
  (void)field_elem_type_info(elem_type);
}

SelectedField::SelectedField(const FieldElemType elem_type_arg)
    : data(make_selected_field_payload(elem_type_arg)), elem_type(elem_type_arg)
{
  field_detail::check_handle_metadata(*this, "SelectedField::SelectedField");
}

SelectedField::SelectedField(const FieldSelection& fsel, const Int multiplicity,
                             const FieldElemType elem_type_arg)
    : SelectedField(elem_type_arg)
{
  if (multiplicity > 0) {
    field_detail::visit_payload(
        data, [&](auto& sf, auto) { sf.init(fsel, multiplicity); });
  } else {
    field_detail::visit_payload(
        data, [&](auto& sf, auto) { share_field_selection(sf.fsel, fsel); });
  }
}

SelectedField& SelectedField::operator=(const SelectedField& other)
{
  if (this == &other) {
    return *this;
  }
  field_detail::check_handle_metadata(other, "SelectedField::operator=");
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

Long SelectedField::get_n_sites() const { return get_n_elems(); }

std::size_t SelectedField::get_sizeof_m() const
{
  const DataType dtype =
      field_detail::checked_handle_dtype(*this, "SelectedField::get_sizeof_m");
  return field_elem_type_info(dtype).sizeof_m;
}

Coordinate SelectedField::get_total_site() const
{
  return get_geo().total_site();
}

Geometry SelectedField::get_geo() const
{
  return std::visit(
      [](const auto& sf) {
        if (!sf.initialized || sf.geo.null()) {
          return Geometry();
        }
        return sf.get_geo();
      },
      data);
}

DataView SelectedField::view()
{
  field_detail::check_handle_metadata(*this, "SelectedField::view");
  return std::visit([](auto& sf) { return sf.view(); }, data);
}

DataView SelectedField::view() const
{
  field_detail::check_handle_metadata(*this, "SelectedField::view");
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
  (void)field_elem_type_info(elem_type);
}

SelectedPoints::SelectedPoints(const FieldElemType elem_type_arg)
    : data(make_selected_points_payload(elem_type_arg)),
      elem_type(elem_type_arg)
{
  field_detail::check_handle_metadata(*this, "SelectedPoints::SelectedPoints");
}

SelectedPoints::SelectedPoints(const PointsSelection& psel,
                               const Int multiplicity,
                               const FieldElemType elem_type_arg)
    : SelectedPoints(elem_type_arg)
{
  if (multiplicity > 0) {
    field_detail::visit_payload(
        data, [&](auto& sp, auto) { sp.init(psel, multiplicity); });
  } else {
    field_detail::visit_payload(
        data, [&](auto& sp, auto) { share_points_selection(sp.psel, psel); });
  }
}

SelectedPoints::SelectedPoints(const Long n_points, const Int multiplicity,
                               const PointsDistType points_dist_type,
                               const FieldElemType elem_type_arg)
    : SelectedPoints(elem_type_arg)
{
  field_detail::visit_payload(data, [&](auto& sp, auto) {
    sp.init(n_points, multiplicity, points_dist_type);
  });
}

SelectedPoints& SelectedPoints::operator=(const SelectedPoints& other)
{
  if (this == &other) {
    return *this;
  }
  field_detail::check_handle_metadata(other, "SelectedPoints::operator=");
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

Long SelectedPoints::get_n_sites() const { return get_n_points(); }

std::size_t SelectedPoints::get_sizeof_m() const
{
  const DataType dtype =
      field_detail::checked_handle_dtype(*this, "SelectedPoints::get_sizeof_m");
  return field_elem_type_info(dtype).sizeof_m;
}

Coordinate SelectedPoints::get_total_site() const
{
  return get_psel().total_site;
}

Geometry SelectedPoints::get_geo() const
{
  const PointsSelection& psel = get_psel();
  if (!psel.initialized || volume(psel.total_site) == 0) {
    return Geometry();
  }
  return Geometry(psel.total_site);
}

PointsDistType SelectedPoints::get_points_dist_type() const
{
  return std::visit([](const auto& sp) { return sp.points_dist_type; }, data);
}

void SelectedPoints::set_points_dist_type(const PointsDistType points_dist_type)
{
  std::visit([&](auto& sp) { sp.points_dist_type = points_dist_type; }, data);
}

DataView SelectedPoints::view()
{
  field_detail::check_handle_metadata(*this, "SelectedPoints::view");
  return std::visit([](auto& sp) { return sp.view(); }, data);
}

DataView SelectedPoints::view() const
{
  field_detail::check_handle_metadata(*this, "SelectedPoints::view");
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
