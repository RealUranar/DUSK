add_executable(molscf_smoke smoke.cpp)
target_include_directories(molscf_smoke PRIVATE ${CMAKE_SOURCE_DIR}/third_party/doctest)
target_link_libraries(molscf_smoke PRIVATE molscf::molscf)
target_compile_definitions(molscf_smoke PRIVATE MOLSCF_BASIS_DIR="${CMAKE_SOURCE_DIR}/data/basis")

# libiomp5md.dll next to the exe (not via PATH)
if(gtoint_OPENMP_RUNTIME AND EXISTS "${gtoint_OPENMP_RUNTIME}")
  add_custom_command(TARGET molscf_smoke POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${gtoint_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:molscf_smoke>")
endif()

add_test(NAME smoke COMMAND molscf_smoke)
set_tests_properties(smoke PROPERTIES LABELS fast)
