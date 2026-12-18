# Structure of C++ code

All qlat C++ record types are plain `struct`s with public members and no
redundant `public:` labels. Members are ordered with data first, then the
remaining support declarations, constructors, methods and friends (required
dependency exceptions are documented in the C++ style section of `AGENTS.md`).

```c++
const int DIMN = 4;
struct Coordinate : public array<int, DIMN> {};
```

## GeometryNode

```c++
struct GeometryNode {
  bool initialized;
  int num_node;
  int id_node;
  Coordinate size_node;
  Coordinate coor_node;
};
```

## Geometry

```c++
struct Geometry {
  bool initialized;
  GeometryNode geon;
  int eo;  // 0:full; 1:odd; 2:even
  Coordinate node_site;
  Coordinate expansion_left;
  Coordinate expansion_right;
  Coordinate node_site_expanded;
};
```

Geometry is also registered in `qlat/qlat/include/qlat/core.h`, immediately
after the class, as `IsBasicDataType<Geometry>` (mirroring
`IsBasicDataType<RngState>` in qlat-utils `types.h`); `IsDataValueType<Geometry>`
derives `true` with no direct specialization.

## vector and box

```c++
template <typename M>
struct vector {
  bool is_copy;  // do not free memory if is_copy=true
  bool is_acc; // if place data on cudaMallocManaged memory (default false)
  Vector<M> v;
};
template <typename M>
struct vector_acc : vector<M> {
  // default is_acc = true
};
```

```c++
template <typename M>
struct box {
  bool is_copy;  // do not free memory if is_copy=true
  bool is_acc; // if place data on cudaMallocManaged memory (default false)
  Handle<M> v;
};
template <typename M>
struct box_acc : box<M> {
  // default is_acc = true
};
```

```c++
template <typename M>
struct API Vector {
  M* p;
  Long n;
};
```

```c++
template <typename M>
struct API Handle {
	M* p;
};
```

## Field

```c++
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct Field {
  bool initialized;
  int multiplicity;
  box_acc<Geometry> geo;
  vector_acc<M> field;
};
```

## FieldM

```c++
template <typename M, int multiplicity>
struct FieldM : Field<M> {};
```

## SelectedPoints

```c++
enum struct PointsDistType {
  Global,
  Local,
  Random, // shuffle based on coordinate
};
```

```c++
struct API PointsSelection {
  bool initialized;
  PointsDistType points_dist_type;  // default PointsDistType::Global (all node has the same data)
  Coordinate total_site;
  vector_acc<Coordinate> xgs;
};
```

```c++
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct SelectedPoints;

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value)>
struct SelectedPoints {
  bool initialized;
  PointsDistType points_dist_type;  // default PointsDistType::Global (all node has the same data)
  int multiplicity;
  long n_points;
  vector_acc<M> points;
  // points.size() == n_points * multiplicity if initialized = true
};
```

## SelectedField

```c++
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct SelectedField {
  bool initialized;
  long n_elems;
  int multiplicity;
  box_acc<Geometry> geo;
  vector_acc<M> field;
};
```

`Field`, `SelectedPoints`, and `SelectedField` use the LatDataT-style
`IsDataValueType<M>` class-head guards (`SelectedPoints` is defaulted at its
forward declaration and `QLAT_ENABLE_IF_ND` at its definition). Default uses
mangle with a second `true` bool parameter, so a full rebuild is required;
`FieldM` and the other derived templates keep their heads and inherit the base
guard.
