add_executable(dusk_smoke smoke.cpp)
target_include_directories(dusk_smoke PRIVATE ${PROJECT_SOURCE_DIR}/third_party/doctest ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(dusk_smoke PRIVATE dusk::dusk)
target_compile_definitions(dusk_smoke PRIVATE DUSK_BASIS_DIR="${PROJECT_SOURCE_DIR}/data/basis")

# libiomp5md.dll next to the exe (not via PATH)
if(bite_OPENMP_RUNTIME AND EXISTS "${bite_OPENMP_RUNTIME}")
  add_custom_command(TARGET dusk_smoke POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${bite_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:dusk_smoke>")
endif()

add_test(NAME smoke COMMAND dusk_smoke)
set_tests_properties(smoke PROPERTIES LABELS fast)

file(GLOB DUSK_TEST_SOURCES CONFIGURE_DEPENDS test_*.cpp)
add_executable(dusk_tests main.cpp ${DUSK_TEST_SOURCES})
target_include_directories(dusk_tests PRIVATE ${PROJECT_SOURCE_DIR}/third_party/doctest ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(dusk_tests PRIVATE dusk::dusk)
target_compile_definitions(dusk_tests PRIVATE DUSK_TEST_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
if(bite_OPENMP_RUNTIME AND EXISTS "${bite_OPENMP_RUNTIME}")
  add_custom_command(TARGET dusk_tests POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different "${bite_OPENMP_RUNTIME}" "$<TARGET_FILE_DIR:dusk_tests>")
endif()
# one ctest entry per doctest name prefix: a test case named "jk: ..." runs in entry "jk"
foreach(suite unit physics reference jk dft perturbation convergence capi ecp hard solver input mp2 cc mpn eeq d4 gradient ce local response ci tddft d3 dh lindep)
  add_test(NAME ${suite} COMMAND dusk_tests -tc=${suite}*)
  set_tests_properties(${suite} PROPERTIES LABELS fast)
endforeach()
# long cases are named "slow-<suite>: ..." and only run with ctest -L slow
add_test(NAME slow COMMAND dusk_tests -tc=slow*)
set_tests_properties(slow PROPERTIES LABELS slow)
