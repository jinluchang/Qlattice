:orphan:

# Contraction

> Luchang Jin

[TOC]

## Notation

### Gamma matrix

$$
\gamma^{\text{va}}_{{\mu}} = \left\{ \begin{array}{ll} \gamma_{{\mu}} & 0 \leqslant {\mu}< 4 \cr \gamma_{{\mu}} \gamma_5 & 4 \leqslant {\mu}< 8 \end{array} \right.
\tag{1}
$$

$$
\Gamma_{a + 2 b + 4 c + 8 d} = \gamma_x^a \gamma_y^b \gamma_z^c \gamma_t^d
\tag{2}
$$

$$
\gamma_5 = \Gamma_{15} = \gamma_x \gamma_y \gamma_z \gamma_t
\tag{3}
$$

$$
\theta_\mu =  \left\{ \begin{array}{ll} 1 & 0 \leqslant {\mu}< 4 \cr -1 & 4 \leqslant {\mu}< 8 \end{array} \right.
\tag{4}
$$

### Propagator

Wall source propagator, with Coulomb gauge fixing:

$$
S (\vec{x}, t_{\text{snk}} ; t_{\text{src}}) = \sum_{\vec{y}} S (\vec{x}, t_{\text{snk}} ; \vec{y}, t_{\text{src}})
\tag{5}
$$

$$
S (t_{\text{snk}} ; \vec{y}, t_{\text{src}}) = \sum_{\vec{x}} S (\vec{x}, t_{\text{snk}} ; \vec{y}, t_{\text{src}})
\tag{6}
$$

$$
S (t_{\text{snk}} ; t_{\text{src}}) = \sum_{\vec{x}, \vec{y}} S (\vec{x}, t_{\text{snk}} ; \vec{y}, t_{\text{src}})
\tag{7}
$$

## ```contraction-pion.h```

The in-memory contraction tables are complex double `LatDataT<ComplexD>` values
(element-typed C++ storage, no hidden `re-im` dimension); any complex table
shown below is a `LatDataT<ComplexD>`.  The `.lat` file encoding is
handled by the codec and is not part of these in-memory tables.

### pion or kaon correlation function

```cpp
inline LatDataT<ComplexD> mk_pion_corr_table(const Coordinate& total_site)
{
  LatDataT<ComplexD> ld;
  ld.info.push_back(lat_dim_number("tsep", 0, total_site[3] - 1));
  lat_data_alloc(ld);
  set_zero(ld);
  return ld;
}
```

$$
\text{ld}[0\le t_\text{sep} < T]
\tag{8}
$$

```cpp
inline LatDataT<ComplexD> contract_pion(const SelProp& prop, const int tslice_src,
                             const FieldSelection& fsel);

inline LatDataT<ComplexD> contract_kaon(const SelProp& prop1, const SelProp& prop2,
                             const int tslice_src, const FieldSelection& fsel);
```

$$
\text{ld}[t_\text{sep}] = \sum_{\vec x} \text{Tr}\big(\text{prop}_1(\vec x,t_\text{snk})\text{prop}_2(\vec x,t_\text{snk})^\dagger\big)
\tag{9}
$$

```cpp
inline LatDataT<ComplexD> contract_pion_wall_snk(const SelProp& prop, const int tslice_src,
                                      const FieldSelection& fsel);

inline LatDataT<ComplexD> contract_kaon_wall_snk(const SelProp& prop1,
                                      const SelProp& prop2,
                                      const int tslice_src,
                                      const FieldSelection& fsel);
```

$$
\text{ld}[t_\text{sep}] = \text{Tr}\big(\sum_{\vec x}\text{prop}_1(\vec x,t_\text{snk})\sum_{\vec y}\text{prop}_2(\vec y,t_\text{snk})^\dagger\big)
\tag{10}
$$

### two point function

```cpp
inline LatDataT<ComplexD> mk_two_point_table(const Coordinate& total_site)
{
  LatDataT<ComplexD> ld;
  ld.info.push_back(lat_dim_number("tsep", 0, total_site[3] - 1));
  ld.info.push_back(lat_dim_number("op-src", 0, 15));
  ld.info.push_back(lat_dim_number("op-snk", 0, 15));
  lat_data_alloc(ld);
  set_zero(ld);
  return ld;
}
```

$$
\text{ld} [0\le t_\text{sep} < T][0\le\text{op}_\text{src}<16][0\le\text{op}_\text{snk}<16]
\tag{11}
$$

```cpp
inline LatDataT<ComplexD> contract_two_point_function(const SelProp& prop1,
                                           const SelProp& prop2,
                                           const int tslice,
                                           const FieldSelection& fsel);

inline LatDataT<ComplexD> contract_two_point_function(const WallSrcProps& wsp1,
                                           const WallSrcProps& wsp2,
                                           const FieldSelection& fsel);
```

$$
\text{ld}[t_\text{sep}][\text{op}_\text{src}][\text{op}_\text{snk}] = \text{Tr}\Big( \big(\sum_\vec x S_1(\vec x,t_\text{snk};t_\text{src}) \Gamma_{\text{op}_\text{src}} \gamma_5 S_2(\vec x,t_\text{snk};t_\text{src})^\dagger \gamma_5\big) \Gamma_{\text{op}_\text{snk}} \Big)
\tag{12}
$$

```cpp
inline LatDataT<ComplexD> contract_two_point_wall_snk_function(
    const std::vector<WilsonMatrix>& prop1,
    const std::vector<WilsonMatrix>& prop2, const int tslice,
    const Coordinate& total_site);
// need to be sparse corrected

inline LatDataT<ComplexD> contract_two_point_wall_snk_function(const WallSrcProps& wsp1,
                                                    const WallSrcProps& wsp2,
                                                    const FieldSelection& fsel);
// need to be sparse corrected

inline LatDataT<ComplexD> contract_two_point_wall_snk_function(
    const LatDataT<ComplexD>& ld_two_point_wall_snk_func, const LatDataT<ComplexD>& ld_two_point_func,
    const FieldSelection& fsel);
// perform sparse correction
```

The `ld_two_point_wall_snk_func`/`ld_two_point_func` overload deep-assigns its
const `LatDataT<ComplexD>` input before the sparse correction
(`LatDataT<ComplexD> ld; ld = ld_two_point_func;`) because `LatDataT` copy
construction shares its payload vector; this keeps the caller's shared data
unchanged. The same shared-copy alias audit fixed `lat_data_cratio`,
`lat_data_cratio_sqrt` and `get_wall_src_prop_norm_ratio_compute` in
`examples-cpp/__load-select-data__/compute-wall-src-prop-norm-ratio.h`.

$$
\text{ld}[t_\text{sep}][\text{op}_\text{src}][\text{op}_\text{snk}] = \text{Tr}\Big( \big(\sum_\vec x S_1(\vec x,t_\text{snk};t_\text{src}) \Gamma_{\text{op}_\text{src}} \sum_\vec y S_2(t_\text{src};\vec y,t_\text{snk})\big) \Gamma_{\text{op}_\text{snk}} \Big) = \text{Tr}\Big( \big(\sum_\vec x S_1(\vec x,t_\text{snk};t_\text{src}) \Gamma_{\text{op}_\text{src}} \gamma_5 \sum_\vec y S_2(\vec y,t_\text{snk};t_\text{src})^\dagger \gamma_5\big) \Gamma_{\text{op}_\text{snk}} \Big)
\tag{13}
$$

### three point function

```cpp
inline LatDataT<ComplexD> mk_three_point_table(const Coordinate& total_site)
{
  LatDataT<ComplexD> ld;
  ld.info.push_back(lat_dim_number("tsep", 0, total_site[3] - 1));
  ld.info.push_back(lat_dim_number("top", 0, total_site[3] - 1));
  ld.info.push_back(lat_dim_number("op", 0, 15));
  lat_data_alloc(ld);
  set_zero(ld);
  return ld;
}
```

$$
\text{ld} [0\le t_\text{sep} < T][0\le t_\text{op} < T][0\le \text{op} < 16]
\tag{14}
$$

```cpp
inline LatDataT<ComplexD> contract_three_point_function(const SelProp& prop_a,
                                             const SelProp& prop_b,
                                             const WilsonMatrix& wm_ab,
                                             const int ta, const int tb,
                                             const FieldSelection& fsel);
// ``wm_ab'' is prop from ``tb'' to ``ta''.
// |  ->- prop_a ->- op ->- inv prop_b ->- |
// a (gamma5)                              b (gamma5)
// |            -<- wm_ab -<-              |
//
// prop_a (type1)
// prop_b (type2)
// wm_ab (type3)

inline LatDataT<ComplexD> contract_three_point_function(
    const WallSrcProps& wsp1, const WallSrcProps& wsp2,
    const WallSrcProps& wsp3, const FieldSelection& fsel,
    const int yt_measurement_sparsity = 1, const int yt_measurement_start = 0);
```

$$
\text{ld}[t_\text{sep}][t_\text{op}][\text{op}] = \text{Tr} \sum_\vec x \Big( S_1(t_\text{op},\vec x;t_\text{src})  \gamma_5 S_3(t_\text{src};t_\text{snk}) \gamma_5 \big( \gamma_5 S_2(t_\text{snk};t_\text{op},\vec x)^\dagger \gamma_5 \big) \Big) \Gamma_{\text{op}}
\tag{15}
$$

## ```contraction-field.h```

$$
t_\text{src} = \min(x_t,y_t) - t_\text{sep}
\tag{16}
$$

$$
t_\text{snk} = \max(x_t,y_t) + t_\text{sep}
\tag{17}
$$

### psel-fsel-distribution

Use ``xg_y`` as point source location, contraction for all available ``xg_x``.

Proper factor is compensated so it can be treated as if ``xg_x`` is contracted for all lattice sites.

```cpp
inline void contract_psel_fsel_distribution_acc(FieldM<ComplexD, 1>& pos,
                                                const Coordinate& xg_y,
                                                const FieldSelection& fsel,
                                                const ShiftShufflePlan& ssp);
// ssp = make_shift_shuffle_plan(fsel, -xg_y);

template <typename M>
void rescale_field_with_psel_fsel_distribution(FieldT<M>& f,
                                               const FieldM<ComplexD, 1>& pfdist);
```

$$
H(x-y) \texttt{ += } 1
\tag{18}
$$

### utils

```cpp
template <typename M>
void reflect_field(FieldT<M>& f);
```

From ``field-shuffle.h``

$$
H(x) \to H(-x)
\tag{19}
$$

```cpp
inline void field_permute_mu_nu(FieldM<ComplexD, 8 * 8>& f);
```

$$
H(x)[8\mu+\nu] = H(x)[8\nu+\mu]
\tag{20}
$$

```cpp
inline void field_conjugate_mu_nu(FieldM<ComplexD, 8 * 8>& f);
```

$$
H(x)[8\mu+\nu] = \theta_\mu \theta_\nu H(x)[8\mu+\nu]
\tag{21}
$$

```cpp
inline void field_complex_conjugate(FieldT<ComplexD>& f);
```

$$
H(x) = H(x)^*
\tag{22}
$$

### meson-vv

Use ``xg_y`` as point source location, contraction for all available ``xg_x``.

Proper factor is compensated so it can be treated as if ``xg_x`` is contracted for all lattice sites.

```cpp
inline void contract_meson_vv_acc(
    FieldM<ComplexD, 8 * 8>& decay, FieldM<ComplexD, 8 * 8>& fission,
    const WallSrcProps& wsp1, const WallSrcProps& wsp2,
    const SelProp& prop3_x_y, const Coordinate& xg_y, const long xg_y_psel_idx,
    const int tsep, const PointSelection& psel, const FieldSelection& fsel,
    const ShiftShufflePlan& ssp);
// xg_y = psel[xg_y_psel_idx] is the point src location for prop3_x_y
// ssp = make_shift_shuffle_plan(fsel, -xg_y);
```

$$
H_\text{decay-1-2-3}(x-y)[8\mu+\nu] \texttt{ += } \mathrm{Tr}[S_3(x;y)\gamma^{\mathrm{va}}_\nu S_2(y;t_\text{src})\gamma_5 S_1(t_\text{src};x)\gamma^{\mathrm{va}}_\mu]
\tag{23}
$$

$$
H_\text{fission-1-2-3}(x-y)[8\mu+\nu] \texttt{ += } \mathrm{Tr}[S_3(x;y)\gamma^{\mathrm{va}}_\nu S_2(y;t_\text{snk})\gamma_5 S_1(t_\text{snk};x)\gamma^{\mathrm{va}}_\mu]
\tag{24}
$$

Some properties:

$$
\big(H_\text{decay-1-2-3}(x-y)[8\mu+\nu]\big)^\dagger = \mathrm{Tr}[S_3(x;y)\gamma^{\mathrm{va}}_\nu S_2(y;t_\text{src})\gamma_5 S_1(t_\text{src};x)\gamma^{\mathrm{va}}_\mu]^\dagger = \mathrm{Tr}[{\gamma^{\mathrm{va}}_\mu}^\dagger S_1(x;t_\text{src}) \gamma_5 S_2(t_\text{src};y){\gamma^{\mathrm{va}}_\nu}^\dagger S_3(y;x)] = \mathrm{Tr}[ S_3(y;x) {\gamma^{\mathrm{va}}_\mu}^\dagger S_1(x;t_\text{src}) \gamma_5 S_2(t_\text{src};y){\gamma^{\mathrm{va}}_\nu}^\dagger] = \theta_\mu \theta_\nu H_\text{decay-2-1-3}(y-x)[8\nu+\mu]
\tag{25}
$$

$$
\big(H_\text{fission-1-2-3}(x-y)[8\mu+\nu]\big)^\dagger = \theta_\mu \theta_\nu  H_\text{fission-2-1-3}(y-x)[8\nu+\mu]
\tag{26}
$$

$$
H_\text{fission-1-2-3}(x-y)[8\mu+\nu] \iff \mathrm{Tr}[S_3(-x;-y)\gamma^{\mathrm{va}}_\nu S_2(-y;-t_\text{snk})\gamma_5 S_1(-t_\text{snk};-x)\gamma^{\mathrm{va}}_\mu]
\tag{27}
$$

$$
\mathrm{Tr}[S_3(-x;-y)\gamma^{\mathrm{va}}_\nu S_2(-y;-t_\text{snk})\gamma_5 S_1(-t_\text{snk};-x)\gamma^{\mathrm{va}}_\mu] = \mathrm{Tr}[S_3(y;x)\gamma^{\mathrm{va}}_\nu S_2(x;t_\text{src})\gamma_5 S_1(t_\text{src};y)\gamma^{\mathrm{va}}_\mu] = H_\text{decay-1-2-3}(y-x)[8\mu+\nu]
\tag{28}
$$

Possible post processing:

```cpp
reflect_field(fission);
decay += fission;
decay *= 0.5;
```

and

```cpp
FieldM<ComplexD, 8 * 8> avg;
avg = decay_2_1_3;
reflect_field(avg);
field_permute_mu_nu(avg);
field_conjugate_mu_nu(avg);
field_complex_conjugate(avg);
avg += decay_1_2_3;
avg *= 0.5;
```

### meson-vv-meson

Use ``xg_y`` as point source location, contraction for all available ``xg_x``.

Proper factor is compensated so it can be treated as if ``xg_x`` is contracted for all lattice sites.

```cpp
inline void contract_meson_vv_meson_acc(
    FieldM<ComplexD, 8 * 8>& forward, FieldM<ComplexD, 8 * 8>& backward,
    const WallSrcProps& wsp1, const WallSrcProps& wsp2,
    const WallSrcProps& wsp3, const SelProp& prop4_x_y, const Coordinate& xg_y,
    const long xg_y_psel_idx, const int tsep, const PointSelection& psel,
    const FieldSelection& fsel, const ShiftShufflePlan& ssp);
// xg_y = psel[xg_y_psel_idx] is the point src location for prop3_x_y
// ssp = make_shift_shuffle_plan(fsel, -xg_y);
```

$$
H_\text{forward-1-2-3-4}(x-y)[8\mu+\nu] \texttt{ += } \mathrm{Tr}[ S_1(t_\text{snk};x)\gamma^{\mathrm{va}}_\mu S_4(x;y) \gamma^{\mathrm{va}}_\nu S_2(y;t_\text{src}) \gamma_5 S_3(t_\text{src};t_\text{snk})\gamma_5 ]
\tag{29}
$$

$$
H_\text{backward-1-2-3-4}(x-y)[8\mu+\nu] \texttt{ += }\mathrm{Tr}[ S_1(t_\text{src};x)\gamma^{\mathrm{va}}_\mu S_4(x;y) \gamma^{\mathrm{va}}_\nu S_2(y;t_\text{snk}) \gamma_5 S_3(t_\text{snk};t_\text{src})\gamma_5 ]
\tag{30}
$$

Some properties:

$$
\big(H_\text{forward-1-2-3-4}(x-y)[8\mu+\nu]\big)^\dagger = \mathrm{Tr}[ S_1(t_\text{snk};x)\gamma^{\mathrm{va}}_\mu S_4(x;y) \gamma^{\mathrm{va}}_\nu S_2(y;t_\text{src}) \gamma_5 S_3(t_\text{src};t_\text{snk})\gamma_5 ]^\dagger = \mathrm{Tr}[ \gamma_5 S_3(t_\text{snk};t_\text{src})\gamma_5 S_2(t_\text{src};y) {\gamma^{\mathrm{va}}_\nu}^\dagger S_4(y;x) {\gamma^{\mathrm{va}}_\mu}^\dagger S_1(x;t_\text{snk}) ] = \mathrm{Tr}[ S_2(t_\text{src};y) {\gamma^{\mathrm{va}}_\nu}^\dagger S_4(y;x) {\gamma^{\mathrm{va}}_\mu}^\dagger S_1(x;t_\text{snk}) \gamma_5 S_3(t_\text{snk};t_\text{src})\gamma_5 ] = \theta_\mu \theta_\nu H_\text{backward-2-1-3-4}(y-x)[8\nu+\mu]
\tag{31}
$$

$$
\big(H_\text{backward-1-2-3-4}(x-y)[8\mu+\nu]\big)^\dagger = \theta_\mu \theta_\nu H_\text{forward-2-1-3-4}(y-x)[8\nu+\mu]
\tag{32}
$$

$$
H_\text{backward-1-2-3-4}(x-y)[8\mu+\nu] \iff \mathrm{Tr}[ S_1(-t_\text{src};-x)\gamma^{\mathrm{va}}_\mu S_4(-x;-y) \gamma^{\mathrm{va}}_\nu S_2(-y;-t_\text{snk}) \gamma_5 S_3(-t_\text{snk};-t_\text{src})\gamma_5 ]
\tag{33}
$$

$$
\mathrm{Tr}[ S_1(-t_\text{src};-x)\gamma^{\mathrm{va}}_\mu S_4(-x;-y) \gamma^{\mathrm{va}}_\nu S_2(-y;-t_\text{snk}) \gamma_5 S_3(-t_\text{snk};-t_\text{src})\gamma_5 ] = \mathrm{Tr}[ S_1(t_\text{snk};y)\gamma^{\mathrm{va}}_\mu S_4(y;x) \gamma^{\mathrm{va}}_\nu S_2(x;t_\text{src}) \gamma_5 S_3(t_\text{src};t_\text{snk})\gamma_5 ] = H_\text{forward-1-2-3-4}(y-x)[8\mu+\nu]
\tag{34}
$$

Possible post processing:

```cpp
reflect_field(backward);
forward += backward;
forward *= 0.5;
```

and

```cpp
FieldM<ComplexD, 8 * 8> tmp;
tmp = forward_2_1_3_4;
field_permute_mu_nu(tmp);
field_conjugate_mu_nu(tmp);
field_complex_conjugate(tmp);
forward_1_2_3_4 += tmp;
forward_1_2_3_4 *= 0.5;
```

### meson-snk-src

```cpp
inline LatDataT<ComplexD> contract_meson(const WallSrcProps& wsp1,
                              const WallSrcProps& wsp2)
```

$$
\text{ld-1-2}[t_\text{snk}][t_\text{src}] = \mathrm{Tr}[ S_1(t_\text{snk};t_\text{src}) \gamma_5 S_2(t_\text{src};t_\text{snk})\gamma_5 ]
\tag{35}
$$

Some properties:

$$
\text{ld-1-2}[t_\text{snk}][t_\text{src}]^\dagger = \text{ld-2-1}[t_\text{snk}][t_\text{src}] = \text{ld-1-2}[t_\text{src}][t_\text{snk}]
\tag{36}
$$

## chvp

Use ``xg_y`` as point source location, contraction for all available ``xg_x``.

Proper factor is compensated so it can be treated as if ``xg_x`` is contracted for all lattice sites.


```cpp
inline void contract_chvp(SelectedFieldT<ComplexD>& chvp,
                          const SelProp& prop1_x_y, const SelProp& prop2_x_y,
                          const FieldSelection& fsel);
```

$$
H_\text{chvp-1-2} (x-y) [8\mu+\nu] = \mathrm{Tr}[ S_1(x;y)\gamma^{\mathrm{va}}_\nu S_2(y;x)\gamma^{\mathrm{va}}_\mu ]
\tag{37}
$$

Some properties:

$$
H_\text{chvp-1-2} (x-y) [8\mu+\nu] = H_\text{chvp-2-1} (y-x)[8\nu+\mu]
\tag{38}
$$

$$
\big(H_\text{chvp-1-2} (x-y) [8\mu+\nu] \big)^\dagger = \mathrm{Tr}[ {\gamma^{\mathrm{va}}_\mu}^\dagger S_2(x;y){\gamma^{\mathrm{va}}_\nu}^\dagger S_1(y;x) ] = \theta_\mu \theta_\nu H_\text{chvp-2-1}(x-y)[8\mu+\nu] = \theta_\mu \theta_\nu H_\text{chvp-1-2}(y-x)[8\nu+\mu]
\tag{39}
$$

Possible post processing:

```cpp
FieldM<ComplexD, 8 * 8> tmp;
tmp = chvp;
reflect_field(tmp);
field_permute_mu_nu(tmp);
field_conjugate_mu_nu(tmp);
field_complex_conjugate(tmp);
chvp += tmp;
chvp *= 0.5;
```

### meson-chvp

Use ``xg_y`` as point source location, contraction for all available ``xg_x``.

Proper factor is compensated so it can be treated as if ``xg_x`` is contracted for all lattice sites.


```cpp
inline void contract_meson_chvp_acc(FieldM<ComplexD, 8 * 8>& mchvp,
                                    const LatDataT<ComplexD>& ld_meson_snk_src_1_2,
                                    const FieldM<ComplexD, 8 * 8>& chvp_3_4,
                                    const int tsep);
// ld_meson_snk_src_1_2 should already shifted to origin (t_y -> 0)
// chvp_3_4 should already shifted to origin (xg_y -> 0)
```


$$
H_\text{1-2-3-4}(x-y)[8\mu+\nu] \texttt{ += } \mathrm{Tr}[ S_1(t_\text{snk};t_\text{src}) \gamma_5 S_2(t_\text{src};t_\text{snk})\gamma_5 ] \mathrm{Tr}[ S_3(x;y)\gamma^{\mathrm{va}}_\nu S_4(y;x)\gamma^{\mathrm{va}}_\mu ]
\tag{40}
$$

Some properties:

$$
H_\text{1-2-3-4}(x-y)[8\mu+\nu] = H_\text{1-2-4-3}(y-x)[8\nu+\mu]
\tag{41}
$$

$$
\big(H_\text{1-2-3-4}(x-y)[8\mu+\nu]\big)^\dagger = \mathrm{Tr}[ S_1(t_\text{src};t_\text{snk}) \gamma_5 S_2(t_\text{snk};t_\text{src})\gamma_5 ] \mathrm{Tr}[ S_4(x;y){\gamma^{\mathrm{va}}_\nu}^\dagger S_3(y;x){\gamma^{\mathrm{va}}_\mu}^\dagger ] = \theta_\mu \theta_\nu H_\text{2-1-4-3}(x-y)[8\mu+\nu] = \theta_\mu \theta_\nu H_\text{2-1-3-4}(y-x)[8\nu+\mu]
\tag{42}
$$

$$
H_\text{1-2-3-4}(x-y)[8\mu+\nu] \iff \mathrm{Tr}[ S_1(t_\text{src};t_\text{snk}) \gamma_5 S_2(t_\text{snk};t_\text{src})\gamma_5 ] \mathrm{Tr}[ S_3(y;x)\gamma^{\mathrm{va}}_\nu S_4(x;y)\gamma^{\mathrm{va}}_\mu ]
\tag{43}
$$

$$
\mathrm{Tr}[ S_1(t_\text{src};t_\text{snk}) \gamma_5 S_2(t_\text{snk};t_\text{src})\gamma_5 ] \mathrm{Tr}[ S_3(y;x)\gamma^{\mathrm{va}}_\nu S_4(x;y)\gamma^{\mathrm{va}}_\mu ] = H_\text{2-1-3-4}(y-x)[8\mu+\nu] = \big(\theta_\mu \theta_\nu H_\text{1-2-3-4}(x-y)[8\nu+\mu]\big)^\dagger
\tag{44}
$$

Possible post processing:

```cpp
FieldM<ComplexD, 8 * 8> tmp;
tmp = mchvp_2_1_3_4;
reflect_field(tmp);
tmp += mchvp_1_2_3_4;
tmp *= 0.5;
mchvp_1_2_3_4 = tmp;
field_permute_mu_nu(tmp);
field_conjugate_mu_nu(tmp);
field_complex_conjugate(tmp);
mchvp_1_2_3_4 += tmp;
mchvp_1_2_3_4 *= 0.5;
```

### meson-v-v-meson

Require each entire time slice be stored on single processes, i.e. ``size_node=Coordinate(1,1,1,size_node_t)``.

Selectively contract all possible combinations. No point source propagators are needed.

Proper factor is compensated so it can treated as if ``xg_x`` is contracted for all lattice sites and ``xg_y`` is contracted only on a single site.

```cpp
inline void contract_meson_v_v_meson_acc(
    FieldM<ComplexD, 8 * 8>& mf_v_v,
    const WallSrcProps& wsp1, const WallSrcProps& wsp2,
    const WallSrcProps& wsp3, const SelProp& prop4_x_y, const Coordinate& xg_y,
    const long xg_y_psel_idx, const int tsep, const PointSelection& psel,
    const FieldSelection& fsel, const ShiftShufflePlan& ssp);
// xg_y = psel[xg_y_psel_idx] is the point src location for prop3_x_y
// ssp = make_shift_shuffle_plan(fsel, -xg_y);
```

$$
H_\text{1-2-3-4}(x-y)[8\mu+\nu] \texttt{ += } \mathrm{Tr}[ S_1(t_\text{snk};x)\gamma^{\mathrm{va}}_\mu S_2(x;t_\text{src})\gamma_5 S_3(t_\text{src};y) \gamma^{\mathrm{va}}_\nu S_4(y;t_\text{snk})\gamma_5 ]
\tag{45}
$$
