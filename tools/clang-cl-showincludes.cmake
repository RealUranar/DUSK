# CMAKE_USER_MAKE_RULES_OVERRIDE for clang-cl under ccache (tools/build.sh): CMake gives clang-cl gcc-style depfile
# flags (-clang:-MD -clang:-MF), which ccache >= 4.14.1 refuses; /showIncludes, as for MSVC's cl, it caches.
foreach(lang C CXX)
  set(CMAKE_DEPFILE_FLAGS_${lang} "/showIncludes")
  set(CMAKE_${lang}_DEPFILE_FORMAT msvc)
endforeach()
