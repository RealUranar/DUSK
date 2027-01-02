# ctest `manual-<page>` (label slow): runs the examples of docs/manual as the page prints them and compares the numbers
# (tools/check_manual.py). The C++ snippets are built by the entry `manual-build` only, not by every build.
# `manual-keys-up-to-date` (label fast): docs/manual/keys.md is that of examples/dusk_cli.cpp (tools/manual_keys.py).
if(Python3_Interpreter_FOUND AND TARGET dusk_cli)
  set(_manual ${PROJECT_SOURCE_DIR}/docs/manual)
  add_custom_target(manual_snippets DEPENDS dusk_cli)
  file(GLOB _snippets CONFIGURE_DEPENDS ${_manual}/examples/*/*.cpp)
  foreach(_source ${_snippets})
    get_filename_component(_name ${_source} NAME_WE)
    add_executable(manual_${_name} EXCLUDE_FROM_ALL ${_source})
    target_link_libraries(manual_${_name} PRIVATE dusk::dusk dusk_program_init)
    set_target_properties(manual_${_name} PROPERTIES RUNTIME_OUTPUT_DIRECTORY $<TARGET_FILE_DIR:dusk_cli>)  # beside the OpenMP runtime
    add_dependencies(manual_snippets manual_${_name})
  endforeach()
  add_test(NAME manual-build COMMAND ${CMAKE_COMMAND} --build ${PROJECT_BINARY_DIR} --target manual_snippets)
  set_tests_properties(manual-build PROPERTIES LABELS "slow;slow-manual" TIMEOUT 3600 PROCESSORS 4 FIXTURES_SETUP manual)
  add_test(NAME manual-keys-up-to-date COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/manual_keys.py --check)
  set_tests_properties(manual-keys-up-to-date PROPERTIES LABELS fast PROCESSORS 1)
  file(GLOB _pages CONFIGURE_DEPENDS ${_manual}/*.md)
  foreach(_page ${_pages})
    get_filename_component(_name ${_page} NAME_WE)
    add_test(NAME manual-${_name} COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_manual.py
             --bin $<TARGET_FILE_DIR:dusk_cli> "--lib=${_pylib}" ${_page})
    set_tests_properties(manual-${_name} PROPERTIES LABELS "slow;slow-manual" TIMEOUT 3600 PROCESSORS 4
                         ENVIRONMENT OMP_NUM_THREADS=4 FIXTURES_REQUIRED manual)
  endforeach()
endif()
