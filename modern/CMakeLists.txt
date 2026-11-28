cmake_minimum_required(VERSION 3.25)
project(neuralpop_ekf LANGUAGES CXX)

find_package(Eigen3 REQUIRED NO_MODULE)

add_executable(demo demo.cpp)
target_compile_features(demo PRIVATE cxx_std_23)
target_link_libraries(demo PRIVATE Eigen3::Eigen)
target_compile_options(demo PRIVATE -Wall -Wextra -Wpedantic)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
