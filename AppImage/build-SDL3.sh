#!/bin/bash

set -xe

CMAKE_VERSION=4.5.1
SDL_VERSION=3.4.20
SDL_MIXER_VERSION=3.2.4

MAKE_OPTS="-j$(nproc) -O VERBOSE=1 V=1"

### Install cmake

# system arch: x86_64, aarch64, armv7l
ARCH=$(uname -m)

# https://wiki.debian.org/SupportedArchitectures
# distro packaging arch: amd64, arm64, i386, armhf
DPKG_ARCH=$(dpkg --print-architecture)

case $DPKG_ARCH in
    amd64|arm64)

        # install pre-built cmake binary hosted on Kitware
        
        CMAKE_INSTALL_SCRIPT=cmake-$CMAKE_VERSION-linux-$ARCH.sh
        wget https://github.com/Kitware/CMake/releases/download/v$CMAKE_VERSION/$CMAKE_INSTALL_SCRIPT
        sh ./$CMAKE_INSTALL_SCRIPT --skip-license --prefix=/usr
        rm $CMAKE_INSTALL_SCRIPT
        ;;

    i386|armhf)

        # install local pre-built binary
        CMAKE_INSTALL_ARCHIVE=cmake-$CMAKE_VERSION-$DPKG_ARCH.tar.gz
        tar zxvf $CMAKE_INSTALL_ARCHIVE -C /
        ;;

    *)
        echo "Unsupported architecure"
        exit 1
        ;;
esac

rm cmake-$CMAKE_VERSION-*.tar.gz

### Compile SDL3 as static lib (libSDL.a) that dynamically loads (dlopen) its dependencies at runtime

wget https://github.com/libsdl-org/SDL/releases/download/release-$SDL_VERSION/SDL3-$SDL_VERSION.tar.gz
tar zxvf SDL3-$SDL_VERSION.tar.gz
rm SDL3-$SDL_VERSION.tar.gz
pushd SDL3-$SDL_VERSION

# Debian Buster ships wayland-client 1.16 while SDL3 expects >= 1.18
sed -i 's/wayland-client>=1.18/wayland-client>=1.16/' cmake/sdlchecks.cmake

mkdir build
cd build

cmake .. \
      -DCMAKE_INSTALL_PREFIX=/usr \
      -DCMAKE_BUILD_TYPE=Release \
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

# workaround for cmake FPU detection on aarch64 causing compilation failure 
sed -i \
    's/cmake_host_system_information(RESULT HAVE_FPU QUERY HAS_FPU)/set(HAVE_FPU 1)/' \
    external/mpg123/ports/cmake/src/CMakeLists.txt

mkdir build
cd build

cmake .. \
      -DCMAKE_INSTALL_PREFIX=/usr \
      -DCMAKE_BUILD_TYPE=Release \
      -DBUILD_SHARED_LIBS=OFF \
      -DSDLMIXER_VENDORED=ON \
      -DSDLMIXER_AIFF=OFF \
      -DSDLMIXER_AU=OFF \
      -DSDLMIXER_DEPS_SHARED=OFF \
      -DSDLMIXER_EXAMPLES=OFF \
      -DSDLMIXER_FLAC=OFF \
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
      -DSDLMIXER_WAVE=OFF \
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
