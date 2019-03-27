file(GLOB implem_files *.c *.cpp *.cc)
file(GLOB header_files *.h *.hpp)

list(REMOVE_ITEM implem_files ${CMAKE_CURRENT_SOURCE_DIR}/camera.cpp ${CMAKE_CURRENT_SOURCE_DIR}/ellipse.cpp)
list(REMOVE_ITEM header_files ${CMAKE_CURRENT_SOURCE_DIR}/camera.hpp ${CMAKE_CURRENT_SOURCE_DIR}/ellipse.hpp)

enable_language(CXX)
set (CMAKE_CXX_FLAGS "-std=c++11 -O3 ${CMAKE_CXX_FLAGS}")

set(LIB_NAME mr)

add_library(${LIB_NAME} STATIC ${implem_files} ${header_files})

# # link against libraries via pkg-config
set(REQUIRED_PACKAGES eigen3)
pods_use_pkg_config_packages(${LIB_NAME} ${REQUIRED_PACKAGES})

# install library
pods_install_libraries(${LIB_NAME})
pods_install_headers(${header_files} DESTINATION ${LIB_NAME})
# create a pkg_config file for the library
pods_install_pkg_config_file(${LIB_NAME}
  LIBS -lmr
  CFLAGS ${REQUIRED_CFLAGS}  -std=c++11 -O3
  REQUIRES ${REQUIRED_PACKAGES} 
  VERSION 0.0.1)

# # Process the test directory
# add_subdirectory(tests)
