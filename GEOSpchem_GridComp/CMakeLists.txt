esma_set_this ()

# MAPL_cfio_r4 dropped: PCHEM uses no CFIO, and MAPL3 has no such library
esma_add_library (${this}
  SRCS GEOS_PChemGridComp.F90
  DEPENDENCIES MAPL Chem_Base ESMF::ESMF NetCDF::NetCDF_Fortran TYPE SHARED)

mapl_acg (${this} PChem_StateSpecs.rc
  IMPORT_SPECS EXPORT_SPECS INTERNAL_SPECS)
