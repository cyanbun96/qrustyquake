#!/bin/bash

set -xe

# one of: amd64, arm64, i386, armhf
DPKG_ARCH=$(dpkg --print-architecture)

force_link_glibc=$1
if [ $force_link_glibc -eq 1 ]; then
    FORCE_LINK_INCLUDE="$(pwd)/force_link_glibc_$DPKG_ARCH.h"
    [ -f $FORCE_LINK_INCLUDE ] && FORCE_LINK_GLIBC_CFLAGS="-include $FORCE_LINK_INCLUDE" || force_link_glibc=0
fi

SDL_VERSION=3.4.20
SDL_MIXER_VERSION=3.2.4

MAKE_OPTS="-j$(nproc) -O VERBOSE=1 V=1"
CMAKE_C_FLAGS="${FORCE_LINK_GLIBC_CFLAGS}"
# on 32-bit archs force fcntl instead of fcntl64 which is glibc 2.28 only
[ "$DPKG_ARCH" = "i386" ] && CMAKE_C_FLAGS+=" -D_FILE_OFFSET_BITS=32"

### Compile SDL3 as static lib (libSDL.a) that dynamically loads (dlopen) its dependencies at runtime

wget https://github.com/libsdl-org/SDL/releases/download/release-$SDL_VERSION/SDL3-$SDL_VERSION.tar.gz
tar zxvf SDL3-$SDL_VERSION.tar.gz
pushd SDL3-$SDL_VERSION


# edit 1: disable check for sem_clockwait() introduced in glibc 2.30
#     -e 's#\${COMPILER_HAS_SEM_CLOCKWAIT}#0#' 
# edit 2: remove the pipewire version check. bullsyeye ships 0.3.19
# edit 3: disable pipewire camera support that requires a newer version of pipewire and that we don't need anyway
sed -i \
    -e 's/libpipewire-0.3>=0.3.44/libpipewire-0.3/' \
    -e 's/SDL_CAMERA_DRIVER_PIPEWIRE 1/SDL_CAMERA_DRIVER_PIPEWIRE 0/' \
    cmake/sdlchecks.cmake

# replace these PW_KEY_* pipewire #define by their value as they are not present in the old pipepire version of bullseye
sed -i \
    -e 's/PW_KEY_CONFIG_NAME/"config.name"/' \
    -e 's/PW_KEY_NODE_RATE/"node.rate"/' \
    -e 's/PW_KEY_TARGET_OBJECT/"target.object"/' \
    src/audio/pipewire/SDL_pipewire.c

mkdir build
cd build

cmake .. \
      -DCMAKE_INSTALL_PREFIX=/usr \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_C_FLAGS="$CMAKE_C_FLAGS" \
      -DSDL_STATIC=ON \
      -DSDL_TEST_LIBRARY=OFF\
      -DSDL_INSTALL_DOCS=OFF

make $MAKE_OPTS
make install

popd

### Compile SDL Mixer as a static lib (libSDL3_mixer.a) with vendored deps (libmpg123 and Ogg Vorbis)

wget https://github.com/libsdl-org/SDL_mixer/archive/refs/tags/release-$SDL_MIXER_VERSION.tar.gz
tar zxvf release-$SDL_MIXER_VERSION.tar.gz
pushd SDL_mixer-release-$SDL_MIXER_VERSION

# Download only required vendored libs instead of them all
cat > .gitmodules <<EOF
[submodule "external/ogg"]
	path = external/ogg
	url = https://github.com/libsdl-org/ogg.git
	branch = v1.3.5-SDL
[submodule "external/vorbis"]
	path = external/vorbis
	url = https://github.com/libsdl-org/vorbis.git
	branch = v1.3.7-SDL
[submodule "external/mpg123"]
	path = external/mpg123
	url = https://github.com/libsdl-org/mpg123.git
	branch = v1.33.4-SDL
EOF
external/download.sh

# workaround for cmake FPU detection on amd64/armhf causing compilation failure 
sed -i \
    's/cmake_host_system_information(RESULT HAVE_FPU QUERY HAS_FPU)/set(HAVE_FPU 1)/' \
    external/mpg123/ports/cmake/src/CMakeLists.txt

mkdir build
cd build

cmake .. \
      -DCMAKE_INSTALL_PREFIX=/usr \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_C_FLAGS="$CMAKE_C_FLAGS" \
      -DBUILD_SHARED_LIBS=OFF \
      -DSDLMIXER_VENDORED=ON \
      -DSDLMIXER_AIFF=OFF \
      -DSDLMIXER_AU=OFF \
      -DSDLMIXER_DEPS_SHARED=OFF \
      -DSDLMIXER_EXAMPLES=OFF \
      -DSDLMIXER_FLAC=ON \
      -DSDLMIXER_FLAC_DRFLAC=ON \
      -DSDLMIXER_FLAC_LIBFLAC=OFF \
      -DSDLMIXER_GME=OFF \
      -DSDLMIXER_MIDI=OFF \
      -DSDLMIXER_MOD=OFF \
      -DSDLMIXER_MP3=ON \
      -DSDLMIXER_MP3_DRMP3=OFF \
      -DSDLMIXER_MIDI=OFF \
      -DSDLMIXER_OPUS=OFF \
      -DSDLMIXER_TESTS=OFF \
      -DSDLMIXER_VOC=OFF \
      -DSDLMIXER_VORBIS_VORBISFILE=ON \
      -DSDLMIXER_VORBIS_STB=OFF \
      -DSDLMIXER_WAVE=ON \
      -DSDLMIXER_WAVPACK=OFF

# hack to force the linker to link statically with libSDL3.a (instead of linking with the .so)
# for some reason the cmake execution above will fail if this .so is not present, that's why it is done after it
MULTIARCH=$(dpkg-architecture -qDEB_HOST_MULTIARCH)
rm /usr/lib/$MULTIARCH/libSDL3.so*

make $MAKE_OPTS
make install

# workaround cmake/CMakeList.txt bug in sdl3-mixer.pc where the TARGET_FILE_BASE_NAME generator does not expand
# when compiling SDL mixer as a static lib with vendored deps
sed -i \
    's/-l$<TARGET_FILE_BASE_NAME:vorbisfile> -l$<TARGET_FILE_BASE_NAME:MPG123::mpg123>/-lmpg123 -logg -lvorbisfile -lvorbis/' \
    /usr/lib/$MULTIARCH/pkgconfig/sdl3-mixer.pc


popd
      
rm -rf /build
