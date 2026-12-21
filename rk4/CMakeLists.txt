cmake_minimum_required(VERSION 3.16)
project(rk4 CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(SFML 3 REQUIRED COMPONENTS Graphics)

add_executable(rk4 rk4.cpp)
target_link_libraries(rk4 PRIVATE SFML::Graphics)

if(MSVC)
    target_compile_options(rk4 PRIVATE /W4 /permissive-)
else()
    target_compile_options(rk4 PRIVATE -O2 -Wall -Wextra)
endif()
