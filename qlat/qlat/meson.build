subdir('scripts')
subdir('include')
subdir('lib')

init_files = files(
  '__init__.py',
  )

py_files = files(
  'c.py',
  'field.py',
  'field_utils.py',
  'field_truncation.py',
  '__main__.py',
  'mpi_utils.py',
  'field_analysis.py',
  'cgfhmc.py',
  'hmc_utils.py',
  'qcd_utils.py',
  'propagator_utils.py',
  'topology_utils.py',
  'wilson_flow_utils.py',
  'fields_io_utils.py',
  'fields_io.py',
  'field_selection.py',
  'scalar_action_utils.py',
  'qcd.py',
  'hmc.py',
  'fthmc.py',
  'hmc_stats.py',
  'inverter.py',
  'hlbl_contract.py',
  'propagator.py',
  'inverter_utils.py',
  'mat_mpi.py',
  'psel_split.py',
  'selected_points_io.py',
  'smear_prop.py',
  'instanton_map.py',
  'flow_scale.py',
  'vector_utils.py',
  'contract_hvp.py',
  'contract_field.py',
  'contract_pion.py',
  'topology.py',
  'wilson_flow.py',
  'gauge_fixing.py',
  'smear.py',
  )

pxd_files = files(
  '__init__.pxd',
  'all.pxd',
  'everything.pxd',
  'geometry.pxd',
  'geometry_ops.pxd',
  'field_core.pxd',
  'fields_io_core.pxd',
  'field_selection_core.pxd',
  'field_utils_core.pxd',
  'hlbl_contract_core.pxd',
  'gauge_action.pxd',
  'fermion_action.pxd',
  'muon_line.pxd',
  )

py3.install_sources(init_files + py_files + pxd_files, subdir: 'qlat')

pxd_tgts = []
foreach f: init_files + pxd_files
  pxd_tgts += fs.copyfile(f)
endforeach

name_pyx_list = [
  'geometry',
  'field_core',
  'hmc_core',
  'propagator_core',
  'fthmc_core',
  'hmc_stats_core',
  'inverter_core',
  'hlbl_contract_core',
  'fields_io_core',
  'field_selection_core',
  'selected_shuffle_core',
  'field_utils_core',
  'leaf_ops_core',
  '_field_core_probe',
  'utils_io',
  'mpi',
  'scalar_action',
  'fermion_action',
  'qm_action',
  'gauge_action',
  'muon_line',
  ]

foreach name: name_pyx_list
  pyx = files(f'@name@.pyx')
  cpyx = fs.copyfile(pyx)
  lib = py3.extension_module(name,
    cpyx, pxd_tgts,
    dependencies: deps,
    include_directories: incdir,
    link_with: clib,
    install: true,
    subdir: 'qlat',
    install_rpath: ':'.join(qlat_utils_lib + [ '$ORIGIN/lib', ]),
    )
endforeach
