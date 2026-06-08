cmake_minimum_required(VERSION 3.20)
project(diplom_mag C)

set(CMAKE_C_STANDARD 11)

add_executable(diplom_mag
        main.c
        read.c
        filter.c
        trim.c
)

target_link_libraries(diplom_mag m)

add_executable(coef
        coef.c
)

target_link_libraries(coef m)