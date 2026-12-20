cmake_minimum_required(VERSION 3.16)
project(mmc_queue CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(SFML 3 REQUIRED COMPONENTS Graphics)

add_executable(mmc_queue mmc_queue.cpp)
target_link_libraries(mmc_queue PRIVATE SFML::Graphics)

if(MSVC)
    target_compile_options(mmc_queue PRIVATE /W4 /permissive-)
else()
    target_compile_options(mmc_queue PRIVATE -O2 -Wall -Wextra)
endif()
