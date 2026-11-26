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

file(GLOB MOLSCF_TEST_SOURCES CONFIGURE_DEPENDS test_*.cpp)
add_executable(molscf_tests main.cpp ${MOLSCF_TEST_SOURCES})
target_include_directories(molscf_tests PRIVATE ${CMAKE_SOURCE_DIR}/third_party/doctest ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(molscf_tests PRIVATE molscf::molscf)
target_compile_definitions(molscf_tests PRIVATE MOLSCF_TEST_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
if(gtoint_OPENMP_RUNTIME AND EXISTS "${gtoint_OPENMP_RUNTIME}")
  add_custom_command(TARGET molscf_tests POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${gtoint_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:molscf_tests>")
endif()
# one ctest entry per doctest name prefix: a test case named "jk: ..." runs in entry "jk"
foreach(suite unit physics reference jk dft perturbation convergence capi ecp hard)
  add_test(NAME ${suite} COMMAND molscf_tests -tc=${suite}*)
  set_tests_properties(${suite} PROPERTIES LABELS fast)
endforeach()
# long cases are named "slow-<suite>: ..." and only run with ctest -L slow
add_test(NAME slow COMMAND molscf_tests -tc=slow*)
set_tests_properties(slow PROPERTIES LABELS slow)
