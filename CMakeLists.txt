cmake_minimum_required(VERSION 3.16)
project(
  origami
  VERSION 1.0
  LANGUAGES CXX
)
add_executable(
  ${PROJECT_NAME} "${CMAKE_CURRENT_SOURCE_DIR}/hdr/CLI11.hpp"
                  "${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp"
)
set_target_properties(${PROJECT_NAME} PROPERTIES CXX_STANDARD 17)
target_include_directories(
  ${PROJECT_NAME} PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/hdr>
                         $<INSTALL_INTERFACE:hdr/${PROJECT_NAME}-${PROJECT_VERSION}>
)
target_link_libraries(${PROJECT_NAME})
