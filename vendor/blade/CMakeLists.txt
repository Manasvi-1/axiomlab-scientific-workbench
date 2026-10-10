cmake_minimum_required(VERSION 3.5)

# load user defined paths.

file(READ install.in.txt INPUT_STRINGS)

# MacOS compiler
if(APPLE)
        string(REGEX MATCH "DMacOS_C_COMPILER=([^\n]+)" dmacos_c_compiler ${INPUT_STRINGS})
        string(REGEX REPLACE "DMacOS_C_COMPILER=|\"" "" dmacos_c_compiler "${dmacos_c_compiler}")
        set(CMAKE_C_COMPILER "${dmacos_c_compiler}")

        string(REGEX MATCH "DMacOS_CXX_COMPILER=([^\n]+)" dmacos_cxx_compiler ${INPUT_STRINGS})
        string(REGEX REPLACE "DMacOS_CXX_COMPILER=|\"" "" dmacos_cxx_compiler "${dmacos_cxx_compiler}")
        set(CMAKE_CXX_COMPILER "${dmacos_cxx_compiler}")
endif()

project(blade CXX C)

set(CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)
set(CMAKE_CXX_STANDARD 11)

#rpath  https://gitlab.kitware.com/cmake/community/-/wikis/doc/cmake/RPATH-handling
set(CMAKE_SKIP_BUILD_RPATH FALSE)
set(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)
set(CMAKE_INSTALL_RPATH "${CMAKE_CURRENT_SOURCE_DIR}/lib")
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
list(FIND CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/lib" isSystemDir)
if("${isSystemDir}" STREQUAL "-1")
    set(CMAKE_INSTALL_RPATH "${CMAKE_CURRENT_SOURCE_DIR}/lib")
endif("${isSystemDir}" STREQUAL "-1")


# ./uninstall
execute_process(COMMAND chmod +x ${CMAKE_CURRENT_SOURCE_DIR}/uninstall)
# ./update
execute_process(COMMAND chmod +x ${CMAKE_CURRENT_SOURCE_DIR}/update)

# fflowmlink.so (fflowmlink.dylib)
string(REGEX MATCH "DFFLOWMLINK_DIR=([^\n]+)" dfflowmlink_dir ${INPUT_STRINGS})
string(REGEX REPLACE "DFFLOWMLINK_DIR=|\"" "" dfflowmlink_dir "${dfflowmlink_dir}") 
set(FFLOWMLINK_DIR "${dfflowmlink_dir}" CACHE PATH
	"Installation path for fflowmlink.so(fflowmlink.dylib)")
# no-Wolfram build: fflowmlink.so (MathLink artifact) does not
# exist here and this path is only used to emit install.m; accept the dir as given.
set(fflowmlink_dir "${FFLOWMLINK_DIR}")

# FiniteFlow.m
set(FFLOWM_DIR "" CACHE PATH
        "Installation path for FiniteFlow.m")
# no-Wolfram build: FiniteFlow.m only feeds the install.m convenience file for
# the optional Mathematica layer, so its absence must not fail the configure.
find_path(fflowm_dir FiniteFlow.m PATHS ${fflowmlink_dir}/mathlink)
if(NOT fflowm_dir)
        message(STATUS "FiniteFlow.m not found; install.m will omit $BLFiniteFlowPath (only the optional Mathematica layer uses it)")
endif()
set(CMAKE_PREFIX_PATH ${CMAKE_PREFIX_PATH} ${FFLOWMLINK_DIR})

# gmp and flint
string(REGEX MATCH "DCMAKE_PREFIX_PATH=([^\n]+)" dcmake_prefix_path ${INPUT_STRINGS})
string(REGEX REPLACE "DCMAKE_PREFIX_PATH=|\"" "" dcmake_prefix_path "${dcmake_prefix_path}")
set(CMAKE_PREFIX_PATH ${CMAKE_PREFIX_PATH} "${dcmake_prefix_path}")


# OpenMP dependencies

find_package(OpenMP REQUIRED)

# external dependencies

find_package(GMP REQUIRED)
include_directories(SYSTEM ${GMP_INCLUDE_DIRS})
set(LIBS ${LIBS} ${GMP_TARGETS})

find_package(MPFR REQUIRED)
include_directories(SYSTEM ${MPFR_INCLUDE_DIRS})
set(LIBS ${LIBS} ${MPFR_TARGETS})

find_package(FLINT REQUIRED)
include_directories(SYSTEM ${FLINT_INCLUDE_DIRS})
include_directories(SYSTEM ${FLINT_INCLUDE_DIRS}/flint)
set(LIBS ${LIBS} ${FLINT_TARGETS})

find_package(FFLOW REQUIRED)
include_directories(SYSTEM ${FFLOW_INCLUDE_DIRS})
include_directories(SYSTEM ${FFLOW_INCLUDE_DIRS}/fflow)

#libsearch.so is independent with libfflow.so
#set(LIBS ${LIBS} ${FFLOW_TARGETS})

# search library

set(SEARCH_SOURCES
	src/search/block.c
	src/search/database.c
	src/search/file.c
	src/search/kinematics.c
	src/search/list.c
	src/search/searchalg.c
	src/search/sparse.c
	src/search/template.c
	)

set(SEARCH_HEADERS
	include/search/block.h
	include/search/database.h
	include/search/file.h
	include/search/kinematics.h
	include/search/list.h
	include/search/searchalg.h
	include/search/sparse.h
	include/search/template.h
	)

add_library(search SHARED ${SEARCH_SOURCES})
target_include_directories(search PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include/search)
target_link_libraries(search ${LIBS})

#install(FILES ${SEARCH_HEADERS} DESTINATION ${CMAKE_CURRENT_SOURCE_DIR}/include/search)
install(TARGETS search LIBRARY DESTINATION ${CMAKE_CURRENT_SOURCE_DIR}/lib)

# executable redg1,fitrel

set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
add_executable(redg1 src/search/redg1.c)
target_include_directories(redg1 PUBLIC ${CMAKE_SOURCE_DIR}/include/search)
target_link_libraries(redg1 PUBLIC search)

add_executable(fitrel src/search/fitrel.c)
target_include_directories(fitrel PUBLIC ${CMAKE_SOURCE_DIR}/include/search)
target_link_libraries(fitrel PUBLIC search ${LIBS})

foreach(target
        redg1
        fitrel)
install(TARGETS ${target} DESTINATION ${CMAKE_CURRENT_SOURCE_DIR}/bin)
endforeach()

# external dependence fflow
set(LIBS ${LIBS} ${FFLOW_TARGETS})

# executable:   recmod, dynamicrr

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
add_executable(recmod src/fflow_interface/recmod.cc src/fflow_interface/fflowC.cc)
target_include_directories(recmod PUBLIC include/fflow_interface)
target_link_libraries(recmod PUBLIC ${LIBS})

add_executable(dynamicrr src/fflow_interface/dynamicrr.cc src/fflow_interface/fflowC.cc)
target_include_directories(dynamicrr PUBLIC include/fflow_interface)
target_link_libraries(dynamicrr PUBLIC ${LIBS})

# dumppoints (FFDumpSamplePoints replacement) and fflowcli (CLI over the fflowC
# extension wrappers)
add_executable(dumppoints src/fflow_interface/dumppoints.cc src/fflow_interface/fflowC.cc)
target_include_directories(dumppoints PUBLIC include/fflow_interface)
target_link_libraries(dumppoints PUBLIC ${LIBS})

add_executable(fflowcli src/fflow_interface/fflowcli.cc src/fflow_interface/fflowC.cc)
target_include_directories(fflowcli PUBLIC include/fflow_interface)
target_link_libraries(fflowcli PUBLIC ${LIBS})

# fflowcli_stream: sibling binary adding streaming/resumable evalmany +
# subgraph build modes.  Compiled from its own TUs (fflowC_stream.cc includes
# fflowC.cc verbatim); no stock target is touched and it is never the default
# fflowcli.
add_executable(fflowcli_stream src/fflow_interface/fflowcli_stream.cc src/fflow_interface/fflowC_stream.cc)
target_include_directories(fflowcli_stream PUBLIC include/fflow_interface src/fflow_interface)
target_link_libraries(fflowcli_stream PUBLIC ${LIBS})

foreach(target
        recmod
        dynamicrr
        dumppoints
        fflowcli
        fflowcli_stream)
install(TARGETS ${target} DESTINATION ${CMAKE_CURRENT_SOURCE_DIR}/bin)
endforeach()


#executable: ssolve

set(SSOLVE_SOURCES
	src/ssolve/ssolve.cpp
	src/ssolve/block.c
	src/ssolve/common.c
	src/ssolve/file.c
	src/ssolve/iofflow.cpp
	)

set(SSOLVE_HEADERS
	include/ssolve/block.h
	include/ssolve/common.h
	include/ssolve/file.h
	include/ssolve/iofflow.h
	)

add_executable(ssolve ${SSOLVE_SOURCES})
target_include_directories(ssolve PUBLIC include/ssolve)
target_link_libraries(ssolve ${LIBS})
target_compile_options(ssolve PUBLIC -O2)

install(TARGETS ssolve DESTINATION ${CMAKE_CURRENT_SOURCE_DIR}/bin)

# export install.m, which is called by Blade.wl

file(WRITE ${CMAKE_CURRENT_SOURCE_DIR}/install.m "\n")
file(APPEND ${CMAKE_CURRENT_SOURCE_DIR}/install.m "$BLRedG1Path= \"${CMAKE_CURRENT_SOURCE_DIR}/bin/redg1\"\n")
file(APPEND ${CMAKE_CURRENT_SOURCE_DIR}/install.m "$BLFitRelPath= \"${CMAKE_CURRENT_SOURCE_DIR}/bin/fitrel\"\n")
file(APPEND ${CMAKE_CURRENT_SOURCE_DIR}/install.m "$BLSSolvePath= \"${CMAKE_CURRENT_SOURCE_DIR}/bin/ssolve\"\n")
file(APPEND ${CMAKE_CURRENT_SOURCE_DIR}/install.m "$BLRecModPath= \"${CMAKE_CURRENT_SOURCE_DIR}/bin/recmod\"\n")
file(APPEND ${CMAKE_CURRENT_SOURCE_DIR}/install.m "$BLDynamicRRPath= \"${CMAKE_CURRENT_SOURCE_DIR}/bin/dynamicrr\"\n")
if(fflowm_dir)
file(APPEND ${CMAKE_CURRENT_SOURCE_DIR}/install.m "$BLFiniteFlowPath= \"${fflowm_dir}\"\n")
endif()
file(APPEND ${CMAKE_CURRENT_SOURCE_DIR}/install.m "$BLFiniteFlowLibraryPath= \"${fflowmlink_dir}\"\n")


########### Add uninstall target ###############
#  https://gitlab.kitware.com/cmake/community/-/wikis/doc/cmake/recipe/AddUninstallTarget
CONFIGURE_FILE(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/cmake_uninstall.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/cmake/cmake_uninstall.cmake"
  IMMEDIATE @ONLY)
ADD_CUSTOM_TARGET(uninstall
  "${CMAKE_COMMAND}" -P "${CMAKE_CURRENT_BINARY_DIR}/cmake/cmake_uninstall.cmake")

