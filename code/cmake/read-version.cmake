# Reads the version from the VERSION file at the repository root into
# CNETA_VERSION, and stops unless it is MAJOR.MINOR.PATCH (e.g. 2.1.0).
# CMake reads the first line only and removes spaces at its ends.
#
# Two users, so that both read VERSION the same way:
# - CMakeLists.txt includes it when the programs are built;
# - the release-tag check (.github/workflows/release-tag.yml) runs it on its
#   own, with the tag to compare:
#     cmake -D CNETA_CHECK_TAG=v2.1.0 -P code/cmake/read-version.cmake
#   It then also stops unless the tag is "v" plus the version.
# CNETA_VERSION_FILE names another file to read (the tests use this).

if(CMAKE_SCRIPT_MODE_FILE)
    cmake_minimum_required(VERSION 3.16)
endif()

if(NOT DEFINED CNETA_VERSION_FILE)
    set(CNETA_VERSION_FILE "${CMAKE_CURRENT_LIST_DIR}/../../VERSION")
endif()

file(STRINGS "${CNETA_VERSION_FILE}" CNETA_VERSION LIMIT_COUNT 1)
string(STRIP "${CNETA_VERSION}" CNETA_VERSION)
if(NOT CNETA_VERSION MATCHES "^[0-9]+\\.[0-9]+\\.[0-9]+$")
    message(FATAL_ERROR "The VERSION file must hold MAJOR.MINOR.PATCH, e.g. 2.1.0; found '${CNETA_VERSION}'")
endif()

if(DEFINED CNETA_CHECK_TAG)
    if(NOT "${CNETA_CHECK_TAG}" STREQUAL "v${CNETA_VERSION}")
        message(FATAL_ERROR "Tag ${CNETA_CHECK_TAG} does not match VERSION (${CNETA_VERSION}); expected v${CNETA_VERSION}.")
    endif()
    message(STATUS "Tag ${CNETA_CHECK_TAG} matches VERSION (${CNETA_VERSION}).")
endif()
