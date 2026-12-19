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

## Generic storage bases: vector and box

```c++
template <typename M>
struct vectorGeneric {
  VectorGeneric<M> v;
  mutable MemType mem_type;
  bool is_copy;  // do not free memory if is_copy=true
  // constructors, resize/clear, access helpers ...
};
template <typename M>
struct boxGeneric {
  bool is_copy;  // do not free memory if is_copy=true
  mutable MemType mem_type;
  HandleGeneric<M> v;
};
```

```c++
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct vector : vectorGeneric<M> {
  using Base = vectorGeneric<M>;
  using Base::Base;
  vector() = default;
  vector& operator=(const std::vector<M>& vp);
};
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct box : boxGeneric<M> {
  using Base = boxGeneric<M>;
  using Base::Base;
  box() = default;
};
```

`vectorGeneric`/`boxGeneric` retain the original storage fields and
operations; public `vector`/`box` are guarded data derived classes with
defaulted special members and unchanged layouts. Their defaulted bool class
parameters change mangled names, so a full rebuild is required.
`vectorGeneric<M>::v` is a `VectorGeneric<M>` and `boxGeneric<M>::v` is a
`HandleGeneric<M>`; Cython/external code that passes `.v` to a public
`Vector<M>` parameter constructs `Vector<M>(v.p, v.n)` explicitly (as
`qm_action.pyx` does).

## Data container views and handles

Bases (unguarded):

```c++
template <typename M>
struct HandleGeneric { mutable M* p; /* ... */ };
template <typename M>
struct ConstHandleGeneric { mutable const M* p; /* ... */ };

template <typename M>
struct VectorGeneric {
  mutable M* p;
  Long n;
  ConstVectorGeneric<M> as_const() const;
  // ...
};
template <typename M>
struct ConstVectorGeneric {
  const M* p;
  Long n;
  ConstVectorGeneric<M> as_const() const;
  // ...
};

template <typename M, std::size_t N>
struct ArrayGeneric { mutable M* p; /* access-only view */ };
template <typename M, std::size_t N>
struct ConstArrayGeneric { const M* p; /* access-only view */ };
```

Public constrained derived classes:

```c++
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API Handle : HandleGeneric<M> {
  using Base = HandleGeneric<M>;
  using Base::Base;
  explicit Handle(const Base& h);
};
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API ConstHandle : ConstHandleGeneric<M> {
  using Base = ConstHandleGeneric<M>;
  using Base::Base;
  ConstHandle(const Handle<M>& h);
  explicit ConstHandle(const Base& h);
};
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API ConstVector;
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API Vector : VectorGeneric<M> {
  using Base = VectorGeneric<M>;
  using Base::Base;
  explicit Vector(const Base& vec);
  ConstVector<M> as_const() const;
};
template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
struct API ConstVector : ConstVectorGeneric<M> {
  using Base = ConstVectorGeneric<M>;
  using Base::Base;
  ConstVector(const Vector<M>& vec);
  explicit ConstVector(const Base& vec);
  ConstVector& operator=(const Vector<M>& vec);
};
template <typename M, std::size_t N, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API ConstArray;
template <typename M, std::size_t N, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API Array : ArrayGeneric<M, N> {
  using Base = ArrayGeneric<M, N>;
  using Base::Base;
  explicit Array(const Base& arr);
  Array(const Vector<M>& vec);
  Array& operator=(const Vector<M>& vec);
  ConstArray<M, N> as_const() const;
};
template <typename M, std::size_t N,
          QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
struct API ConstArray : ConstArrayGeneric<M, N> {
  using Base = ConstArrayGeneric<M, N>;
  using Base::Base;
  explicit ConstArray(const Base& arr);
  ConstArray(const Array<M, N>& arr);
  ConstArray& operator=(const Array<M, N>& arr);
};
```

The public classes inherit constructors with `using Base::Base`, default their
special members, and provide one-way non-const to const conversions:
`ConstHandle(const Handle<M>&)`, `ConstVector(const Vector<M>&)`/assignment
and `ConstArray(const Array<M, N>&)`/assignment. `Vector::as_const()` returns
`ConstVector`, `Array::as_const()` returns the new `ConstArray`, and the const
classes' `as_const()` return themselves; no reverse conversion exists. The
const-class definitions and the out-of-line `Vector::as_const()`/
`Array::as_const()` definitions use `QLAT_ENABLE_IF_ND(...) B`. Defaulted bool
parameters change mangled names (`Handle<M, true>`, `Vector<M, true>`,
`Array<M, N, true>`, etc.) but preserve layouts: `Vector`/`ConstVector` are
16-byte views; `Array`/`ConstArray` are pointer-sized standard-layout views
with `offsetof(..., p)==0`; `ArrayGeneric` is an access-only fixed-`N`
non-owning view with no arithmetic, storage, resize, variable-length behavior
or `get_data`. `handle.h` includes `type-traits.h`; public wrapper
instantiation needs the `IsDataValueType<M>` specializations visible (include
`types.h` or a header that includes it first), while the generic bases remain
usable without data traits. `IsDataVectorType` has 10 specializations (8 in
`utils.h`, including `ConstVector`/`ConstArray`; 2 in `vector.h`),
`IsGetDataType` derives true for the read-only wrappers, and no new
`get_data`/`get_data_const` overloads were added. All 27 `box<Geometry>` uses
remain on public `box`; the 16 concrete non-data boxes use `boxGeneric`.

## Field

```c++
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct Field {
  bool initialized;
  int multiplicity;
  box<Geometry> geo;
  vector<M> field;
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
  vector<Coordinate> xgs;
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
  vector<M> points;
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
  box<Geometry> geo;
  vector<M> field;
};
```

`Field`, `SelectedPoints`, and `SelectedField` use the LatDataT-style
`IsDataValueType<M>` class-head guards (`SelectedPoints` is defaulted at its
forward declaration and `QLAT_ENABLE_IF_ND` at its definition). Default uses
mangle with a second `true` bool parameter, so a full rebuild is required;
`FieldM` and the other derived templates keep their heads and inherit the base
guard.
