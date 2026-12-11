cmake_minimum_required(VERSION 3.25)
if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
  set(CMAKE_CXX_COMPILER /usr/bin/clang++-14 CACHE FILEPATH "C++ compiler")
endif()
project(thermal_handoff LANGUAGES CXX)
option(THERMAL_ASAN "Enable AddressSanitizer" OFF)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
add_compile_options(-Wall -Wextra -Wpedantic -Werror)
if(THERMAL_ASAN)
  add_compile_options(-fsanitize=address -fno-omit-frame-pointer -fno-pie)
  add_link_options(-fsanitize=address -no-pie)
endif()
add_library(thermal
  model/config.cpp
  thermal/operator.cpp
  thermal/integrate.cpp
  evidence/exposure.cpp
  evidence/field-review.cpp
  evidence/survey.cpp
  evidence/mobile.cpp
  continuity/checkpoint.cpp
  continuity/report.cpp
  continuity/files.cpp)
target_include_directories(thermal PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
add_executable(thermal-handoff app/main.cpp)
target_link_libraries(thermal-handoff PRIVATE thermal)
include(CTest)
if(BUILD_TESTING)
  add_executable(thermal-tests tests/main.cpp tests/numerics.cpp tests/continuity.cpp tests/contract.cpp tests/mobile.cpp)
  target_link_libraries(thermal-tests PRIVATE thermal)
  target_compile_definitions(thermal-tests PRIVATE THERMAL_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures")
  foreach(suite numerics continuity contract mobile)
    add_test(NAME ${suite} COMMAND thermal-tests ${suite})
  endforeach()
  add_test(NAME representative-boundary COMMAND thermal-handoff run
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/handoff.therm" "${CMAKE_CURRENT_BINARY_DIR}/handoff.report")
  add_test(NAME representative-verification COMMAND thermal-handoff verify
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/handoff.therm" "${CMAKE_CURRENT_BINARY_DIR}/handoff.report")
  set_tests_properties(representative-verification PROPERTIES DEPENDS representative-boundary)

  set(mobile_scene "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/mobile/boxchange.therm")
  set(mobile_record "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/mobile/boxchange.mobile")
  set(mobile_locations "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/mobile/boxchange.locations")
  set(mobile_survey "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/mobile/boxchange-ref.survey")
  add_test(NAME mobile-checkpoint COMMAND thermal-handoff pause
    "${mobile_scene}" 3 "${CMAKE_CURRENT_BINARY_DIR}/mobile-box.ckpt")
  add_test(NAME mobile-old-verdict COMMAND thermal-handoff mobile
    "${mobile_scene}" "${CMAKE_CURRENT_BINARY_DIR}/mobile-box.ckpt"
    "${mobile_record}" "${CMAKE_CURRENT_BINARY_DIR}/mobile-old.verdict")
  set_tests_properties(mobile-old-verdict PROPERTIES DEPENDS mobile-checkpoint)
  add_test(NAME mobile-located-verdict COMMAND thermal-handoff mobile
    "${mobile_scene}" "${CMAKE_CURRENT_BINARY_DIR}/mobile-box.ckpt"
    "${mobile_record}" "${mobile_locations}" "${CMAKE_CURRENT_BINARY_DIR}/mobile-located.verdict")
  set_tests_properties(mobile-located-verdict PROPERTIES DEPENDS mobile-checkpoint)
  add_test(NAME mobile-recheck-old COMMAND thermal-handoff recheck
    "${mobile_scene}" "${CMAKE_CURRENT_BINARY_DIR}/mobile-box.ckpt"
    "${mobile_record}" "${CMAKE_CURRENT_BINARY_DIR}/mobile-old.verdict")
  set_tests_properties(mobile-recheck-old PROPERTIES DEPENDS mobile-old-verdict)
  add_test(NAME mobile-recheck-located COMMAND thermal-handoff recheck
    "${mobile_scene}" "${CMAKE_CURRENT_BINARY_DIR}/mobile-box.ckpt"
    "${mobile_record}" "${mobile_locations}" "${CMAKE_CURRENT_BINARY_DIR}/mobile-located.verdict")
  set_tests_properties(mobile-recheck-located PROPERTIES DEPENDS mobile-located-verdict)
  add_test(NAME fixed-certify COMMAND thermal-handoff certify
    "${mobile_scene}" "${CMAKE_CURRENT_BINARY_DIR}/mobile-box.ckpt"
    "${mobile_survey}" "${CMAKE_CURRENT_BINARY_DIR}/fixed-ref.cert")
  set_tests_properties(fixed-certify PROPERTIES DEPENDS mobile-checkpoint)
  add_test(NAME fixed-cert-verify COMMAND thermal-handoff verify-cert
    "${mobile_scene}" "${mobile_survey}" "${CMAKE_CURRENT_BINARY_DIR}/fixed-ref.cert")
  set_tests_properties(fixed-cert-verify PROPERTIES DEPENDS fixed-certify)
  add_test(NAME mobile-old-survey-format COMMAND thermal-handoff compare
    "${mobile_scene}" "${CMAKE_CURRENT_BINARY_DIR}/mobile-box.ckpt"
    "${mobile_survey}")
  set_tests_properties(mobile-old-survey-format PROPERTIES DEPENDS mobile-checkpoint)
endif()
