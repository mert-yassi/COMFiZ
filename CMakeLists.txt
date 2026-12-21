cmake_minimum_required(VERSION 3.13)
project(COMFiZ C)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)

# Settings; a change takes effect at the next build.
set(MASKORDERS 1 2 3 4 5)                 # masking orders to build
set(COMPARE_ORDERS 1 2 4 6 7 8 10 12 15)  # orders of compare_exp.sh
set(COMPARE_CALLS 10000)                  # timed calls per compare_exp.sh binary
set(BATCHES 10)                           # timed batches per benchmark binary
set(BATCH_SIZE 1000)                      # calls per timed batch

add_compile_options(-O3
    -ftrapv -fstack-protector-strong -Wall -Wextra -Wpedantic
    -Wconversion -Wsign-conversion -Wformat=2 -Wvla -Winit-self)

if(CMAKE_C_COMPILER_ID STREQUAL "GNU")
    set(FALSE_POSITIVES "-Wno-maybe-uninitialized;-Wno-stringop-overflow")
endif()
set_source_files_properties(COMFiZ/gadgets.c BPTBC24/gadgets.c PROPERTIES
    COMPILE_OPTIONS "${FALSE_POSITIVES}")

file(GLOB COMFIZ_SRC  CONFIGURE_DEPENDS COMFiZ/*.c)
file(GLOB BPTBC24_SRC CONFIGURE_DEPENDS BPTBC24/*.c)

# Remove the targets of earlier configurations, so the scripts find no stale order.
file(GLOB STALE LIST_DIRECTORIES true
    ${CMAKE_BINARY_DIR}/*_d[0-9]*
    ${CMAKE_BINARY_DIR}/CMakeFiles/*_d[0-9]*.dir)
if(STALE)
    file(REMOVE_RECURSE ${STALE})
endif()

function(bench name lib src)
    add_executable(${name} ${src})
    target_compile_definitions(${name} PRIVATE BATCHES=${BATCHES} BATCH_SIZE=${BATCH_SIZE} ${ARGN})
    target_link_libraries(${name} ${lib} m)
endfunction()

function(comfiz_gadgets d)
    if(NOT TARGET comfiz_gadgets_d${d})
        add_library(comfiz_gadgets_d${d} SHARED ${COMFIZ_SRC})
        target_include_directories(comfiz_gadgets_d${d} PUBLIC COMFiZ)
        target_compile_definitions(comfiz_gadgets_d${d} PUBLIC MASKORDER=${d})
        target_link_libraries(comfiz_gadgets_d${d} m)
    endif()
endfunction()

foreach(d IN LISTS MASKORDERS)
    comfiz_gadgets(${d})

    add_library(bptbc24_gadgets_d${d} SHARED ${BPTBC24_SRC})
    target_include_directories(bptbc24_gadgets_d${d} PUBLIC BPTBC24)
    target_compile_definitions(bptbc24_gadgets_d${d} PUBLIC MASKORDER=${d})
    target_link_libraries(bptbc24_gadgets_d${d} m)

    add_library(bptbc24_nr_gadgets_d${d} SHARED ${BPTBC24_SRC})
    target_include_directories(bptbc24_nr_gadgets_d${d} PUBLIC BPTBC24)
    target_compile_definitions(bptbc24_nr_gadgets_d${d} PUBLIC MASKORDER=${d} BPTBC24_NR)
    target_link_libraries(bptbc24_nr_gadgets_d${d} m)

    # samplers
    bench(comfiz_d${d}     comfiz_gadgets_d${d}     apps/main.c SAMPLER_COMFIZ)
    bench(bptbc24_d${d}    bptbc24_gadgets_d${d}    apps/main.c SAMPLER_BPTBC24)
    bench(bptbc24_nr_d${d} bptbc24_nr_gadgets_d${d} apps/main.c SAMPLER_BPTBC24 BPTBC24_NR)

    # gadgets of run_gadgets.sh
    foreach(g SECFXPINV SECFXPEXP SECFXPBEREXP)
        string(TOLOWER ${g} gl)
        bench(bench_${gl}_d${d} comfiz_gadgets_d${d} apps/bench_gadgets_main.c BENCH_${g})
    endforeach()
    foreach(g SECFPRINVNR SECAPPROXEXP SECFPRBEREXP)
        string(TOLOWER ${g} gl)
        bench(bench_${gl}_d${d} bptbc24_gadgets_d${d} apps/bench_gadgets_main.c BENCH_${g})
    endforeach()

    # COMFiZ with 1/sigma' precomputed
    bench(comfiz_pre_d${d} comfiz_gadgets_d${d} apps/precomputed.c)
endforeach()

# compare_exp.sh: CORDIC against the fixed-point polynomial with each B2A, as the
# median of single calls.
foreach(d IN LISTS COMPARE_ORDERS)
    comfiz_gadgets(${d})
    foreach(g SECFXPEXP SECFXPPOLYEXP SECFXPPOLYEXPQ)
        string(TOLOWER ${g} gl)
        add_executable(compare_${gl}_d${d} apps/bench_gadgets_main.c)
        target_compile_definitions(compare_${gl}_d${d} PRIVATE
            BATCHES=${COMPARE_CALLS} BATCH_SIZE=1 BENCH_${g})
        target_link_libraries(compare_${gl}_d${d} comfiz_gadgets_d${d} m)
    endforeach()
endforeach()
