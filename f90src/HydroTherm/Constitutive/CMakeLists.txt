set(SOIL_HYDRAULIC_SOURCES
  AirResistanceSchemeMod.F90
  AndreasSnowResistanceMod.F90
  ScalarConsistentResistanceMod.F90
  AirResistanceSelectionMod.F90
  PorousSurfaceResistanceMod.F90
  BETResistanceMod.F90
  SoilHydraulicModelMod.F90
  EcoSIMSoilHydraulicMod.F90
  VanGenuchtenSoilHydraulicMod.F90
  SoilHydraulicSchemeMod.F90
  LitterHydraulicMod.F90
)
include(add_ecosim_library)
add_ecosim_library(SoilHydraulics ${SOIL_HYDRAULIC_SOURCES})
target_include_directories(SoilHydraulics PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  PUBLIC ${CMAKE_CURRENT_BINARY_DIR})
set(ECOSIM_LIBRARIES ${ECOSIM_LIBRARIES};SoilHydraulics PARENT_SCOPE)
if (NOT CMAKE_INSTALL_PREFIX STREQUAL "INSTALL_DISABLED")
  install(TARGETS SoilHydraulics DESTINATION lib)
endif()
