cmake_minimum_required(VERSION 2.6.0)
set(POD_NAME lie)

# pull in the pods macros. See cmake/pods.cmake for documentation
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_SOURCE_DIR}/cmake/modules/")
include(cmake/pods.cmake)
include(cmake/util.cmake)

# CXX flags
add_flag(CMAKE_CXX_FLAGS "-std=c++14")

include(cmake/installgtest.cmake)

# # enable testing
# enable_testing ()
# #find_package(GMock REQUIRED)



# # add_flag(CMAKE_CXX_FLAGS "-Wall")
# # add_flag(CMAKE_CXX_FLAGS "-Wpedantic")

# # add_flag(CMAKE_CXX_FLAGS "-Werror=format-security")
# # add_flag(CMAKE_CXX_FLAGS "-Werror=missing-braces")
# # add_flag(CMAKE_CXX_FLAGS "-Werror=reorder")
# # add_flag(CMAKE_CXX_FLAGS "-Werror=return-type")
# # add_flag(CMAKE_CXX_FLAGS "-Werror=uninitialized")

# # add_flag(CMAKE_CXX_FLAGS "-Wno-strict-aliasing")
# # add_flag(CMAKE_CXX_FLAGS "-Wno-unused-function")
# # add_flag(CMAKE_CXX_FLAGS "-Wno-unused-but-set-variable")
# # add_flag(CMAKE_CXX_FLAGS "-Wno-unused-macros")
# # add_flag(CMAKE_CXX_FLAGS "-Wno-dev")

# if(CMAKE_BUILD_TYPE STREQUAL "Release")
#   add_flag(CMAKE_CXX_FLAGS "-O3 -DNDEBUG")
# elseif(CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
#   add_flag(CMAKE_CXX_FLAGS "-O3 -g -DNDEBUG")
# elseif(CMAKE_BUILD_TYPE STREQUAL "Debug")
#   add_flag(CMAKE_CXX_FLAGS "-g")
# else()
#   message(FATAL_ERROR "Unknown CMAKE_BUILD_TYPE: ${CMAKE_BUILD_TYPE}")
# endif()

# # Download and unpack googletest at configure time
# configure_file(CMakeLists.txt.in googletest-download/CMakeLists.txt)
# execute_process(COMMAND "${CMAKE_COMMAND}" -G "${CMAKE_GENERATOR}" .
#   WORKING_DIRECTORY "${CMAKE_BINARY_DIR}/googletest-download" )
# execute_process(COMMAND "${CMAKE_COMMAND}" --build .
#   WORKING_DIRECTORY "${CMAKE_BINARY_DIR}/googletest-download" )
 
# # Prevent GoogleTest from overriding our compiler/linker options
# # when building with Visual Studio
# set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
 
# # Add googletest directly to our build. This adds
# # the following targets: gtest, gtest_main, gmock
# # and gmock_main
# add_subdirectory("${CMAKE_BINARY_DIR}/googletest-src"
#                  "${CMAKE_BINARY_DIR}/googletest-build")
 
# # The gtest/gmock targets carry header search path
# # dependencies automatically when using CMake 2.8.11 or
# # later. Otherwise we have to add them here ourselves.
# if(CMAKE_VERSION VERSION_LESS 2.8.11)
#   include_directories("${gtest_SOURCE_DIR}/include"
#                       "${gmock_SOURCE_DIR}/include")
# endif()
 
#Now simply link your own targets against gtest, gmock,
#gtest_main, gmock_main etc. as appropriate


# tell cmake to build these subdirectories (order matters)
add_subdirectory(src)
