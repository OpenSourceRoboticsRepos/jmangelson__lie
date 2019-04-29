file(GLOB implem_files *.c *.cpp *.cc)

file(GLOB_RECURSE include_files RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/*.hpp)

#file(GLOB_RECURSE detail_files RELATIVE ${CMAKE_SOURCE_DIR}/src/cereal/ *.h *.hpp)



enable_language(CXX)
set (CMAKE_CXX_FLAGS "-std=c++11 -O3 ${CMAKE_CXX_FLAGS}")

set(LIB_NAME cereal)

add_library(${LIB_NAME} STATIC ${implem_files} ${header_files})

# # link against libraries via pkg-config
# set(REQUIRED_PACKAGES)
# PODS_USE_PKG_CONFIG_PACKAGES(${LIB_NAME} ${REQUIRED_PACKAGES})

# INSTALL
PODS_INSTALL_LIBRARIES(${LIB_NAME})
PODS_INSTALL_HEADERS_RELATIVE(${include_files} DESTINATION ${LIB_NAME} )
#PODS_INSTALL_HEADERS_RELATIVE(${detail_files} DESTINATION ${LIB_NAME})
# CREATE A PKG_CONFIG FILE FOR THE LIBRARY
PODS_INSTALL_PKG_CONFIG_FILE(${LIB_NAME}
  LIBS -lcereal
  CFLAGS ${REQUIRED_CFLAGS}  -std=c++11 -O3
  REQUIRES ${REQUIRED_PACKAGES} 
  VERSION 0.0.1)



# # PROCESS THE TEST DIRECTORY
# ADD_SUBDIRECTORY(TESTS)


# cmake_minimum_required (VERSION 2.6.2)
# project (cereal)

# option(SKIP_PORTABILITY_TEST "Skip portability (32 bit) tests" OFF)
# if(NOT CMAKE_VERSION VERSION_LESS 3.0) # installing cereal requires INTERFACE lib
#     option(JUST_INSTALL_CEREAL "Don't do anything besides installing the library" OFF)
# endif()

# option(THREAD_SAFE "Use mutexes to ensure thread safety" OFF)
# if(THREAD_SAFE)
#     add_definitions(-DCEREAL_THREAD_SAFE=1)
#     set(CEREAL_THREAD_LIBS "pthread")
# else()
#     set(CEREAL_THREAD_LIBS "")
# endif()

# if(MSVC)
#     set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /bigobj /W3 /WX")
# else()
#     set(CMAKE_CXX_FLAGS "-Wall -g -Wextra -Wshadow -pedantic -Wold-style-cast ${CMAKE_CXX_FLAGS}")
#     option(WITH_WERROR "Compile with '-Werror' C++ compiler flag" ON)
#     if(WITH_WERROR)
#         set(CMAKE_CXX_FLAGS "-Werror ${CMAKE_CXX_FLAGS}")
#     endif(WITH_WERROR)
#     if(CMAKE_VERSION VERSION_LESS 3.1)
#         set(CMAKE_CXX_FLAGS "-std=c++11 ${CMAKE_CXX_FLAGS}")
#     else()
#         if(NOT DEFINED CMAKE_CXX_STANDARD OR CMAKE_CXX_STANDARD STREQUAL "98")
#             set(CMAKE_CXX_STANDARD 11)
#         endif()
#         set(CMAKE_CXX_STANDARD_REQUIRED ON)
#     endif()
# endif()

# if(NOT CMAKE_VERSION VERSION_LESS 3.0)
#     add_library(cereal INTERFACE)
#     target_include_directories(cereal INTERFACE
#         $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
#         $<INSTALL_INTERFACE:include>
#     )
#     install(TARGETS cereal EXPORT cereal
#         DESTINATION lib) # ignored
#     install(EXPORT cereal FILE cereal-config.cmake
#         DESTINATION share/cmake/cereal)
#     install(DIRECTORY include/cereal DESTINATION include)
# endif()

# if(JUST_INSTALL_CEREAL)
#     return()
# endif()

# include_directories(./include)

# # Boost serialization for performance sandbox
# find_package(Boost COMPONENTS serialization)

# if(Boost_FOUND)
#   include_directories(SYSTEM ${Boost_INCLUDE_DIRS})
# endif(Boost_FOUND)
  
# enable_testing()
# add_subdirectory(unittests)

# add_subdirectory(sandbox)

# add_subdirectory(doc)
