cmake_minimum_required(VERSION 3.16)
project(lu_decomposition CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_executable(lu_decomposition lu_decomposition.cpp)

if(MSVC)
    target_compile_options(lu_decomposition PRIVATE /W4 /permissive-)
else()
    target_compile_options(lu_decomposition PRIVATE -O2 -Wall -Wextra)
endif()
