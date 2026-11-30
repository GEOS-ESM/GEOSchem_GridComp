esma_set_this ()

# On release/MAPL-v3 only the modules that need neither GFIO (GMAO_gfio is not
# built on this line) nor MAPL2 SimpleBundle I/O are built. Restore the rest
# (and the executables below) when they are ported to MAPL3.
set (srcs
  Chem_RegistryMod.F90
  Runtime_RegistryMod.F90
  Chem_ArrayMod.F90
  Species_ArrayMod.F90
  # Chem_BundleMod.F90         # not yet ported to MAPL3 - needs GFIO
  # Species_BundleMod.F90      # not yet ported to MAPL3 - needs GFIO
  # Chem_Mod.F90               # not yet ported to MAPL3 - uses Chem_BundleMod, Chem_AodMod
  Chem_InitMod.F90
  Chem_MieTableMod.F90
  Chem_MieMod.F90
  # Chem_AodMod.F90            # not yet ported to MAPL3
  # Chem_SimpleBundleMod.F90   # not yet ported to MAPL3 - needs GFIO, MAPL_SimpleBundleRead/Write
  )
esma_add_library(${this} SRCS ${srcs} DEPENDENCIES GMAO_mpeu MAPL ESMF::ESMF NetCDF::NetCDF_Fortran)
target_compile_definitions (${this} PRIVATE GEOS5)

# Not yet ported to MAPL3 - restore when Chem_Mod is ported.
# ecbuild_add_executable(TARGET gogo.x SOURCES gogo.F90 LIBS ${this})

include_directories (${esma_include}/${this})

# Not yet ported to MAPL3 - restore when Chem_Mod is ported.
# if (USE_F2PY)
#    find_package(F2PY3)
#    if (F2PY3_FOUND)
#       add_f2py3_module(MieObs_ SOURCES MieObs_py.F90
#          DESTINATION lib/Python
#          LIBRARIES Chem_Base MAPL GMAO_mpeu ${ESMF_LIBRARY}
#          INCLUDEDIRS ${CMAKE_CURRENT_BINARY_DIR} ${CMAKE_BINARY_DIR}/lib ${include_${this}}
#          USE_MPI USE_NETCDF
#          )
#       add_dependencies(MieObs_ ${this})
#    endif ()
# endif ()

# Not yet ported to MAPL3 - restore when Chem_Mod is ported.
# foreach (exe Chem_Aod.x Chem_Aod3d.x ctl_crst.x Chem_BundleToG5rs.x reff_calculator.xx ext_calculator.xx)
#   get_filename_component (basename ${exe} NAME_WE) # base file name
#   ecbuild_add_executable (
#     TARGET ${exe}
#     SOURCES ${basename}.F90
#     LIBS ${this} OpenMP::OpenMP_Fortran)
# endforeach ()

# Copy RC files to build tree
file (GLOB_RECURSE rc_files CONFIGURE_DEPENDS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} *.rc)
foreach ( file ${rc_files} )
   get_filename_component( dir ${file} DIRECTORY )
   install( FILES ${file} DESTINATION etc/${dir} )
endforeach()

# Not yet ported to MAPL3 - restore with the executables and f2py module above.
# install(PROGRAMS ext_calculator.py reff.py extinction_calculator.csh DESTINATION bin)
# install(PROGRAMS mieobs.py DESTINATION lib/Python)
