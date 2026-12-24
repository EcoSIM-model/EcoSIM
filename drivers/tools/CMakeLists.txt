set(TOOLS_SOURCES
	ClimTransformer.F90
  SoilManagementReader.F90
  PlantManagementReader.F90
  ClimReader.F90
  etimerTest.F90
  restartTest.F90
  NamelistTest.F90
  HFileTest.F90
  HistoryRolloverTest.F90
  SoilWarmReadTest.F90
  GroundResistanceTest.F90
  ThinSnowEnergyTest.F90
  SaltTransportDataTest.F90
  SoilHydraulicTest.F90
  SoilHydraulicSchemeTest.F90
  VanGenuchtenTest.F90
	EcoATSTest.F90
)
include(add_ecosim_library)
include(add_ecosim_executable)
add_ecosim_executable(ClimTransformer.x ClimTransformer.F90)
add_ecosim_executable(SoilManagementReader.x SoilManagementReader.F90)
add_ecosim_executable(PlantManagementReader.x PlantManagementReader.F90)
add_ecosim_executable(ClimReader.x ClimReader.F90)
add_ecosim_executable(etimerTest.x etimerTest.F90)
add_ecosim_executable(NamelistTest.x NamelistTest.F90)
add_ecosim_executable(HFileTest.x HFileTest.F90)
add_ecosim_executable(HistoryRolloverTest.x HistoryRolloverTest.F90)
add_ecosim_executable(restartTest.x restartTest.F90)
#add_ecosim_executable(EcoATSTest.x EcoATSTest.F90)
add_ecosim_executable(SoilWarmReadTest.x SoilWarmReadTest.F90)

#target_include_directories(EcoATSTest.x PRIVATE
#  ${CMAKE_BINARY_DIR}/f90src/ATSUtils/
#  )

target_include_directories(ClimTransformer.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/)

target_include_directories(SoilManagementReader.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/)

target_include_directories(PlantManagementReader.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/)

target_include_directories(ClimReader.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/)

target_include_directories(etimerTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/)

target_include_directories(NamelistTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/)

target_include_directories(HFileTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/)

target_include_directories(HistoryRolloverTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/)
foreach(mode plain restart)
  set(history_test_dir "${CMAKE_CURRENT_BINARY_DIR}/history_rollover_${mode}")
  file(MAKE_DIRECTORY "${history_test_dir}")
  add_test(NAME history_rollover_${mode}_write COMMAND HistoryRolloverTest.x ${mode})
  set_tests_properties(history_rollover_${mode}_write PROPERTIES
    WORKING_DIRECTORY "${history_test_dir}" FIXTURES_SETUP history_rollover_${mode})
  add_test(NAME history_rollover_${mode}_verify COMMAND HistoryRolloverTest.x verify)
  set_tests_properties(history_rollover_${mode}_verify PROPERTIES
    WORKING_DIRECTORY "${history_test_dir}" FIXTURES_REQUIRED history_rollover_${mode})
endforeach()

target_include_directories(restartTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/)

  target_include_directories(SoilWarmReadTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/Disturbances/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/)


if (NOT CMAKE_INSTALL_PREFIX STREQUAL "INSTALL_DISABLED")
  install(TARGETS ClimTransformer.x DESTINATION bin)
  install(TARGETS SoilManagementReader.x DESTINATION bin)
  install(TARGETS PlantManagementReader.x DESTINATION bin)
  install(TARGETS ClimReader.x DESTINATION bin)
  install(TARGETS etimerTest.x DESTINATION bin)
  install(TARGETS NamelistTest.x DESTINATION bin)
  install(TARGETS HFileTest.x DESTINATION bin)
  install(TARGETS restartTest.x DESTINATION bin)
  #install(TARGETS EcoATSTest.x DESTINATION bin)
  install(TARGETS SoilWarmReadTest.x DESTINATION bin)

  file(GLOB HEADERS *.mod)
  install(FILES ${HEADERS} DESTINATION include/)
endif()

add_ecosim_executable(GroundResistanceTest.x GroundResistanceTest.F90)
add_ecosim_executable(StandingDeadCanopyTest.x StandingDeadCanopyTest.F90)
add_test(NAME standing_dead_canopy_exchange COMMAND StandingDeadCanopyTest.x)
add_ecosim_executable(CanopySnowRadiationTest.x CanopySnowRadiationTest.F90)
add_test(NAME canopy_snow_radiation COMMAND CanopySnowRadiationTest.x)
target_include_directories(CanopySnowRadiationTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/APIData/
  ${CMAKE_BINARY_DIR}/f90src/Plant_bgc/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/)
add_ecosim_executable(CanopyAccountingTest.x CanopyAccountingTest.F90)
add_test(NAME canopy_exchange_accounting COMMAND CanopyAccountingTest.x)
add_ecosim_executable(RootUptakeSplitTest.x RootUptakeSplitTest.F90)
add_test(NAME root_water_chemical_separation COMMAND RootUptakeSplitTest.x)
add_ecosim_executable(PlantPhaseWorkTest.x PlantPhaseWorkTest.F90)
add_test(NAME plant_hydraulic_bgc_handoff COMMAND PlantPhaseWorkTest.x)
target_include_directories(PlantPhaseWorkTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/APIData/
  ${CMAKE_BINARY_DIR}/f90src/APIs/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_mods/
  ${CMAKE_BINARY_DIR}/f90src/Plant_bgc/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/)
target_include_directories(RootUptakeSplitTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/APIData/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_mods/
  ${CMAKE_BINARY_DIR}/f90src/Plant_bgc/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/)
target_include_directories(CanopyAccountingTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/APIData/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_mods/
  ${CMAKE_BINARY_DIR}/f90src/Plant_bgc/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/)
target_include_directories(StandingDeadCanopyTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/APIData/
  ${CMAKE_BINARY_DIR}/f90src/Plant_bgc/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/)
add_test(NAME ground_resistance_paths COMMAND GroundResistanceTest.x)
target_include_directories(GroundResistanceTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/APIData/
  ${CMAKE_BINARY_DIR}/f90src/Plant_bgc/
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/PhysData/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/SurfPhys/)
target_include_directories(GroundResistanceTest.x PRIVATE ${CMAKE_BINARY_DIR}/f90src/HydroTherm/SnowPhys/)

add_ecosim_executable(ThinSnowEnergyTest.x ThinSnowEnergyTest.F90)
add_test(NAME thin_snow_energy_conservation COMMAND ThinSnowEnergyTest.x)
target_include_directories(ThinSnowEnergyTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/PhysData/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/SnowPhys/)

add_ecosim_executable(SaltTransportDataTest.x SaltTransportDataTest.F90)
target_include_directories(SaltTransportDataTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_mods/)

add_ecosim_executable(SoilHydraulicTest.x SoilHydraulicTest.F90)
target_include_directories(SoilHydraulicTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/ModelDiags/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/PhysData/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/SoilPhys/)
add_test(NAME soil_hydraulic_properties COMMAND SoilHydraulicTest.x)

add_ecosim_executable(MoistureFactorTest.x MoistureFactorTest.F90)
target_include_directories(MoistureFactorTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/PhysData/)
add_test(NAME soil_evap_moisture_factor COMMAND MoistureFactorTest.x)
foreach(mode negative nan infinite)
  add_test(NAME soil_evap_dmeff_${mode} COMMAND MoistureFactorTest.x ${mode})
  set_tests_properties(soil_evap_dmeff_${mode}
    PROPERTIES PASS_REGULAR_EXPRESSION "soil_evap_dmeff must be finite and nonnegative")
endforeach()

add_ecosim_executable(SoilHydraulicSchemeTest.x SoilHydraulicSchemeTest.F90)
target_include_directories(SoilHydraulicSchemeTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/)
foreach(mode matching legacy unknown_option scheme_mismatch revision_mismatch policy_mismatch incomplete)
  add_test(NAME soil_hydraulic_scheme_${mode} COMMAND SoilHydraulicSchemeTest.x ${mode})
endforeach()
set_tests_properties(soil_hydraulic_scheme_matching soil_hydraulic_scheme_legacy
  PROPERTIES PASS_REGULAR_EXPRESSION "SoilHydraulicSchemeTest passed")
set_tests_properties(soil_hydraulic_scheme_unknown_option
  PROPERTIES PASS_REGULAR_EXPRESSION "Unsupported soil hydraulic scheme")
set_tests_properties(soil_hydraulic_scheme_scheme_mismatch
  PROPERTIES PASS_REGULAR_EXPRESSION "Soil hydraulic restart scheme mismatch")
set_tests_properties(soil_hydraulic_scheme_revision_mismatch
  PROPERTIES PASS_REGULAR_EXPRESSION "Soil hydraulic restart revision mismatch")
set_tests_properties(soil_hydraulic_scheme_policy_mismatch
  PROPERTIES PASS_REGULAR_EXPRESSION "Soil hydraulic restart drainage-policy mismatch")
set_tests_properties(soil_hydraulic_scheme_incomplete
  PROPERTIES PASS_REGULAR_EXPRESSION "Incomplete soil hydraulic restart metadata")

add_ecosim_executable(VanGenuchtenTest.x VanGenuchtenTest.F90)
target_include_directories(VanGenuchtenTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/)
add_test(NAME van_genuchten_properties COMMAND VanGenuchtenTest.x)
foreach(mode invalid_n invalid_alpha invalid_residual missing_parameters)
  add_test(NAME van_genuchten_${mode} COMMAND VanGenuchtenTest.x ${mode})
endforeach()
set_tests_properties(van_genuchten_invalid_n van_genuchten_invalid_alpha van_genuchten_invalid_residual
  PROPERTIES PASS_REGULAR_EXPRESSION "Invalid van Genuchten parameters")
set_tests_properties(van_genuchten_missing_parameters
  PROPERTIES PASS_REGULAR_EXPRESSION "Van Genuchten parameters are not initialized")
add_test(NAME van_genuchten_invalid_l COMMAND VanGenuchtenTest.x invalid_l)
set_tests_properties(van_genuchten_invalid_l PROPERTIES PASS_REGULAR_EXPRESSION "Van Genuchten l must exceed -2/m")
find_package(Python3 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME planting_thermal_inventory
    COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/check_planting_thermal_inventory.py
      --fc ${CMAKE_Fortran_COMPILER})
  add_test(NAME boundary_drainage_shared_donor
    COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/check_boundary_drainage_budget.py
      --fc ${CMAKE_Fortran_COMPILER})
  add_test(NAME van_genuchten_decimal_reference
    COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/check_van_genuchten_reference.py
      --executable $<TARGET_FILE:VanGenuchtenTest.x>)
endif()

add_ecosim_executable(CanopyWaterStoreTest.x CanopyWaterStoreTest.F90)
target_include_directories(CanopyWaterStoreTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/CanopyPhys/)
add_test(NAME canopy_retained_water_energy COMMAND CanopyWaterStoreTest.x)

add_ecosim_executable(TillageWeightsTest.x TillageWeightsTest.F90)
add_test(NAME tillage_weights_conservation COMMAND TillageWeightsTest.x)
target_include_directories(TillageWeightsTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/Balances/)

add_ecosim_executable(ThinLitterEnergyTest.x ThinLitterEnergyTest.F90)
add_test(NAME thin_litter_energy_conservation COMMAND ThinLitterEnergyTest.x)
target_include_directories(ThinLitterEnergyTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/PhysData/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/SurfPhys/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/SnowPhys/)

add_ecosim_executable(SurfaceVaporTest.x SurfaceVaporTest.F90)
add_test(NAME surface_vapor_phase_partition COMMAND SurfaceVaporTest.x)
target_include_directories(SurfaceVaporTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/PhysData/)

add_ecosim_executable(RootHydraulicGeometryTest.x RootHydraulicGeometryTest.F90)
target_include_directories(RootHydraulicGeometryTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/APIData/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_mods/
  ${CMAKE_BINARY_DIR}/f90src/Plant_bgc/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Modelpars/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/)
add_test(NAME root_hydraulic_geometry COMMAND RootHydraulicGeometryTest.x)

add_ecosim_executable(AnnualMortalityTest.x AnnualMortalityTest.F90)
target_include_directories(AnnualMortalityTest.x PRIVATE
  $<TARGET_PROPERTY:RootHydraulicGeometryTest.x,INCLUDE_DIRECTORIES>)
add_test(NAME annual_mortality_transfers COMMAND AnnualMortalityTest.x)

add_ecosim_executable(PlantProductivityTest.x PlantProductivityTest.F90)
target_include_directories(PlantProductivityTest.x PRIVATE
  $<TARGET_PROPERTY:RootHydraulicGeometryTest.x,INCLUDE_DIRECTORIES>)
add_test(NAME plant_productivity_accounting COMMAND PlantProductivityTest.x)

# Polymorphic air exchange and checkpoint identity (all files isolated by mode).
add_ecosim_executable(AirResistanceSchemeTest.x AirResistanceSchemeTest.F90)
target_include_directories(AirResistanceSchemeTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/
  ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/
  ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/
  ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/
  ${CMAKE_BINARY_DIR}/f90src/HydroTherm/PhysData/)
foreach(mode matching legacy legacy_custom mismatch malformed locked)
  set(air_test_dir "${CMAKE_CURRENT_BINARY_DIR}/air_resistance_${mode}")
  file(MAKE_DIRECTORY "${air_test_dir}")
  add_test(NAME air_resistance_${mode} COMMAND AirResistanceSchemeTest.x ${mode})
  set_tests_properties(air_resistance_${mode} PROPERTIES WORKING_DIRECTORY "${air_test_dir}")
endforeach()
set_tests_properties(air_resistance_matching air_resistance_legacy
  PROPERTIES PASS_REGULAR_EXPRESSION "AirResistanceSchemeTest passed")
set_tests_properties(air_resistance_legacy_custom
  PROPERTIES PASS_REGULAR_EXPRESSION "Legacy checkpoint requires the default air resistance scheme")
set_tests_properties(air_resistance_mismatch
  PROPERTIES PASS_REGULAR_EXPRESSION "Air resistance restart scheme mismatch")
set_tests_properties(air_resistance_malformed
  PROPERTIES PASS_REGULAR_EXPRESSION "Invalid air resistance checkpoint metadata")
set_tests_properties(air_resistance_locked
  PROPERTIES PASS_REGULAR_EXPRESSION "Reset air resistance scheme before starting a new scheme lifetime")

add_ecosim_executable(SnowResistanceTest.x SnowResistanceTest.F90)
target_include_directories(SnowResistanceTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/ ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/ ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/ ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/ ${CMAKE_BINARY_DIR}/f90src/HydroTherm/PhysData/)
foreach(mode matching unknown bad_geometry bad_viscosity mismatch)
  set(snow_test_dir "${CMAKE_CURRENT_BINARY_DIR}/snow_resistance_${mode}")
  file(MAKE_DIRECTORY "${snow_test_dir}")
  add_test(NAME snow_resistance_${mode} COMMAND SnowResistanceTest.x ${mode})
  set_tests_properties(snow_resistance_${mode} PROPERTIES WORKING_DIRECTORY "${snow_test_dir}")
endforeach()
set_tests_properties(snow_resistance_matching PROPERTIES PASS_REGULAR_EXPRESSION "SnowResistanceTest passed")
set_tests_properties(snow_resistance_unknown PROPERTIES PASS_REGULAR_EXPRESSION "Unsupported air resistance scheme")
set_tests_properties(snow_resistance_bad_geometry PROPERTIES PASS_REGULAR_EXPRESSION "Invalid Andreas snow log-profile geometry or forcing")
set_tests_properties(snow_resistance_bad_viscosity PROPERTIES PASS_REGULAR_EXPRESSION "Invalid Andreas snow roughness inputs")
set_tests_properties(snow_resistance_mismatch PROPERTIES PASS_REGULAR_EXPRESSION "Air resistance restart scheme mismatch")

add_ecosim_executable(ScalarConsistentResistanceTest.x ScalarConsistentResistanceTest.F90)
target_include_directories(ScalarConsistentResistanceTest.x PRIVATE
  ${CMAKE_BINARY_DIR}/f90src/Utils/ ${CMAKE_BINARY_DIR}/f90src/DebugTools/
  ${CMAKE_BINARY_DIR}/f90src/Modelconfig/ ${CMAKE_BINARY_DIR}/f90src/Minimath/
  ${CMAKE_BINARY_DIR}/f90src/Mesh/ ${CMAKE_BINARY_DIR}/f90src/Ecosim_datatype/
  ${CMAKE_BINARY_DIR}/f90src/IOutils/ ${CMAKE_BINARY_DIR}/f90src/HydroTherm/PhysData/)
foreach(mode matching bad_film mismatch)
  set(consistent_test_dir "${CMAKE_CURRENT_BINARY_DIR}/scalar_consistent_${mode}")
  file(MAKE_DIRECTORY "${consistent_test_dir}")
  add_test(NAME scalar_consistent_${mode} COMMAND ScalarConsistentResistanceTest.x ${mode})
  set_tests_properties(scalar_consistent_${mode} PROPERTIES WORKING_DIRECTORY "${consistent_test_dir}")
endforeach()
set_tests_properties(scalar_consistent_matching PROPERTIES PASS_REGULAR_EXPRESSION "ScalarConsistentResistanceTest passed")
set_tests_properties(scalar_consistent_bad_film PROPERTIES PASS_REGULAR_EXPRESSION "Invalid litter interfacial resistance")
set_tests_properties(scalar_consistent_mismatch PROPERTIES PASS_REGULAR_EXPRESSION "Air resistance restart scheme mismatch")
