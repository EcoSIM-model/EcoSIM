# Explicit consumers opt in; the production water drivers keep their current path.
add_library(RootWaterExchange STATIC
  RootExchangeStatusMod.F90
  RootWaterBudgetMod.F90
  RootWaterProjectionMod.F90
  RootWaterExchangeMod.F90
)
target_link_libraries(RootWaterExchange PUBLIC APIData DebugTools)
target_include_directories(RootWaterExchange PUBLIC
  ${CMAKE_CURRENT_BINARY_DIR}
  ${CMAKE_BINARY_DIR}/f90src/APIData
  ${CMAKE_BINARY_DIR}/f90src/Utils
  ${CMAKE_BINARY_DIR}/f90src/DebugTools
)
