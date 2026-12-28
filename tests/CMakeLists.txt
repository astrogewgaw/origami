CPMAddPackage(
  NAME Catch2
  GITHUB_REPOSITORY catchorg/Catch2
  VERSION 3.16.1
)
list(APPEND CMAKE_MODULE_PATH "${Catch2_SOURCE_DIR}/extras")
include(Catch)

add_executable(origami_tests parity_test.cc sigproc_test.cc)
target_link_libraries(
  origami_tests PRIVATE liborigami Catch2::Catch2WithMain nlohmann_json::nlohmann_json
)
target_include_directories(origami_tests PRIVATE "${PROJECT_SOURCE_DIR}")
target_compile_definitions(
  origami_tests PRIVATE ORIGAMI_TEST_DATA="${CMAKE_CURRENT_SOURCE_DIR}/data"
)
catch_discover_tests(origami_tests)

# End-to-end parity of the whole pipeline with riptide's, on riptide's own test setup, and tests of
# what riptide does not have
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  foreach(cfg A B)
    add_test(
      NAME pipeline_parity_${cfg}
      COMMAND
        ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/pipeline_parity.py --origami
        $<TARGET_FILE:origami> --config ${CMAKE_CURRENT_SOURCE_DIR}/data/config_${cfg}.toml
        --reference ${CMAKE_CURRENT_SOURCE_DIR}/data/reference/pipeline_${cfg} --workdir
        ${CMAKE_CURRENT_BINARY_DIR}/pipeline_${cfg}
    )
  endforeach()
  add_test(
    NAME filterbank_search
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/filterbank_search.py --origami
            $<TARGET_FILE:origami> --workdir ${CMAKE_CURRENT_BINARY_DIR}/filterbank_search
  )
endif()
