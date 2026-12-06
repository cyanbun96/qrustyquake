cmake_minimum_required(VERSION 3.22)
project(qrustyquake LANGUAGES C HOMEPAGE_URL "https://github.com/cyanbun96/qrustyquake/" VERSION 1.0.3)
list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)

find_package(Math)

option(QRUSTYQUAKE_VENDOR_SDL "Build a local vendored copy of SDL3 and SDL3_mixer" OFF)

if(QRUSTYQUAKE_VENDOR_SDL OR MSVC)
	set(QRUSTYQUAKE_SDL3_VERSION "3.4.8")
	set(QRUSTYQUAKE_SDL3_MIXER_VERSION "3.2.2")
endif()

#Patch for steam build to still run.
if (POLICY CMP0135)
	cmake_policy(SET CMP0135 NEW)
endif()
include(FetchContent)

if(QRUSTYQUAKE_VENDOR_SDL)
	FetchContent_Declare(
		sdl3
		GIT_REPOSITORY "https://github.com/libsdl-org/SDL.git"
		GIT_TAG "release-${QRUSTYQUAKE_SDL3_VERSION}"
		EXCLUDE_FROM_ALL
	)
	FetchContent_MakeAvailable(sdl3)
	FetchContent_Declare(
		sdl3_mixer
		GIT_REPOSITORY "https://github.com/libsdl-org/SDL_mixer.git"
		GIT_TAG "release-${QRUSTYQUAKE_SDL3_MIXER_VERSION}"
		EXCLUDE_FROM_ALL
	)
	FetchContent_MakeAvailable(sdl3_mixer)
else()
	if(MSVC)
		FetchContent_Declare(
			sdl3_msvc
			URL "https://github.com/libsdl-org/SDL/releases/download/release-${QRUSTYQUAKE_SDL3_VERSION}/SDL3-devel-${QRUSTYQUAKE_SDL3_VERSION}-VC.zip"
			URL_HASH MD5=93a24a36087db120373162fc7f0ea91f
		)
		FetchContent_MakeAvailable(sdl3_msvc)
		set(SDL3_DIR "${sdl3_msvc_SOURCE_DIR}/cmake")
		FetchContent_Declare(
			sdl3_mixer_msvc
			URL "https://github.com/libsdl-org/SDL_mixer/releases/download/release-${QRUSTYQUAKE_SDL3_MIXER_VERSION}/SDL3_mixer-devel-${QRUSTYQUAKE_SDL3_MIXER_VERSION}-VC.zip"
			URL_HASH MD5=dbe6ed719adc0b09b8882a111e12373d
		)
		FetchContent_MakeAvailable(sdl3_mixer_msvc)
		set(SDL3_mixer_DIR "${sdl3_mixer_msvc_SOURCE_DIR}/cmake")
	endif()
	if(EMSCRIPTEN)
		find_package(SDL3 REQUIRED CONFIG COMPONENTS SDL3-static)
		find_package(SDL3_mixer CONFIG)
	else()
		find_package(SDL3 REQUIRED CONFIG COMPONENTS SDL3)
		find_package(SDL3_mixer REQUIRED CONFIG)
	endif()
endif()

file(GLOB QRUSTYQUAKE_HEADERS CONFIGURE_DEPENDS "${PROJECT_SOURCE_DIR}/src/*.h")
file(GLOB QRUSTYQUAKE_SOURCES CONFIGURE_DEPENDS "${PROJECT_SOURCE_DIR}/src/*.c")

if(ANDROID) # loaded by SDLActivity, see android/
	add_library(qrustyquake SHARED)
else()
	add_executable(qrustyquake)
endif()

if(EMSCRIPTEN)
	if(CMAKE_BUILD_TYPE STREQUAL "Release")
		target_compile_options(qrustyquake PRIVATE -O3)
		target_link_options(qrustyquake PRIVATE -O3)
	endif()
	target_link_options(qrustyquake PRIVATE -sALLOW_MEMORY_GROWTH=1 -sINITIAL_MEMORY=1gb -sSTACK_SIZE=10mb -sASYNCIFY)
	# 16K modes take ~3 GiB, past the 2 GiB default
	target_link_options(qrustyquake PRIVATE -sMAXIMUM_MEMORY=4gb)
	target_link_options(qrustyquake PRIVATE --preload-file id1)
	# the link packs id1, so a changed file there has to relink
	file(GLOB_RECURSE QRUSTYQUAKE_PRELOAD CONFIGURE_DEPENDS
		"${PROJECT_BINARY_DIR}/id1/*")
	set_property(TARGET qrustyquake APPEND PROPERTY
		LINK_DEPENDS ${QRUSTYQUAKE_PRELOAD})
	if(CMAKE_BUILD_TYPE STREQUAL "Debug")
		target_compile_options(qrustyquake PRIVATE -gsource-map)
	endif()
endif()

if(WIN32 OR MSVC OR CMAKE_SYSTEM_NAME STREQUAL "Windows")
	target_link_libraries(qrustyquake PRIVATE ws2_32)
	set(QRUSTYQUAKE_RC "${PROJECT_SOURCE_DIR}/windows/qrustyquake.rc")
	target_sources(qrustyquake PRIVATE ${QRUSTYQUAKE_RC})
	# the RC dependency scan doesn't follow ICON lines
	set_source_files_properties(${QRUSTYQUAKE_RC} PROPERTIES
		OBJECT_DEPENDS "${PROJECT_SOURCE_DIR}/windows/qqicon.ico")
endif()

if(CMAKE_SYSTEM_NAME STREQUAL "Haiku")
	target_link_libraries(qrustyquake PRIVATE network)
endif()

target_sources(qrustyquake PRIVATE ${QRUSTYQUAKE_SOURCES})

target_include_directories(qrustyquake PRIVATE "${PROJECT_SOURCE_DIR}/src/")

# the commit for the version command, asked of git on every build rather
# than at configure time, so it can't go stale; see cmake/commit.cmake
find_package(Git QUIET)
add_custom_target(qrustyquake_commit
	COMMAND ${CMAKE_COMMAND} -DSRC=${PROJECT_SOURCE_DIR}
		-DOUT=${PROJECT_BINARY_DIR}/gen/qq_commit.h
		-DGIT=${GIT_EXECUTABLE}
		-P ${PROJECT_SOURCE_DIR}/cmake/commit.cmake
	BYPRODUCTS ${PROJECT_BINARY_DIR}/gen/qq_commit.h
	VERBATIM)
add_dependencies(qrustyquake qrustyquake_commit)
target_include_directories(qrustyquake PRIVATE "${PROJECT_BINARY_DIR}/gen")
target_compile_definitions(qrustyquake PRIVATE AVAIL_SDL3MIXER)
target_link_libraries(qrustyquake PRIVATE SDL3::SDL3 SDL3_mixer::SDL3_mixer $<TARGET_NAME_IF_EXISTS:Math::Math>)

if(EMSCRIPTEN)
	configure_file(${PROJECT_SOURCE_DIR}/emscripten/index.html
		${PROJECT_BINARY_DIR}/index.html COPYONLY)
endif()

if(WIN32 OR MSVC OR CMAKE_SYSTEM_NAME STREQUAL "Windows" OR QRUSTYQUAKE_VENDOR_SDL)
	add_custom_command(TARGET qrustyquake POST_BUILD
		COMMAND ${CMAKE_COMMAND} -E copy_if_different
			$<TARGET_FILE:SDL3::SDL3>
			$<TARGET_FILE:SDL3_mixer::SDL3_mixer>
			$<TARGET_FILE_DIR:qrustyquake>
	)
endif()
