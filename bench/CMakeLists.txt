add_executable(origami_bench bench_kernels.cc)
target_link_libraries(origami_bench PRIVATE liborigami)
target_compile_options(origami_bench PRIVATE -Wall -Wextra)
