cmake_minimum_required(VERSION 3.16)
project(raytracer CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_executable(raytracer raytracer.cpp)

find_package(Threads REQUIRED)
target_link_libraries(raytracer PRIVATE Threads::Threads)

if(MSVC)
    target_compile_options(raytracer PRIVATE /W4 /permissive-)
else()
    target_compile_options(raytracer PRIVATE -O2 -Wall -Wextra)
endif()
