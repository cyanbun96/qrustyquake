#!/bin/sh
#shellcheck disable=SC2086,SC2046

# supported platforms: linux/amd64, linux/arm64, linux/i386, linux/arm/v7
# can be passed as first parameter
PLATFORM=${1:-linux/amd64}

# multi-arch image (linux/amd64, linux/arm64, linux/i386, linux/arm/v7) hosted on Docker Hub
# it can be built and uploaded with:
# docker buildx build --progress=plain --platform=linux/amd64,linux/arm64,linux/i386,linux/arm/v7 -t <docker hub username>/qrustyquake-build-debian11  --push .
IMAGE_NAME=bubblesoftapps/qrustyquake-build-debian11

# if you prefer a local image, generate it locally once with:
# docker buildx build --progress=plain --platform=linux/amd64,linux/arm64,linux/i386,linux/arm/v7 -t qrustyquake-build --load .
# and uncomment following line
# this needs docker with multi-image support
#IMAGE_NAME=qrustyquake-build

GAME_BIN=qrustyquake

if [ "$1" = "clean" ]; then
    rm -rf AppDir $GAME_BIN $GAME_BIN*.AppImage $GAME_BIN*-static $GAME_BIN*-static.tar.gz
    exit 0
fi

set -xe

GAME_VERSION=$(grep "#define VERSION" ../src/defines.h  | cut -d ' ' -f 3)

# Docker also accepts linux/x86_64 and linux/i386 for these
case $PLATFORM in
    linux/amd64|linux/x86_64)
        GAME_ARCH=x86_64
        ;;
    linux/arm64)
        GAME_ARCH=aarch64
        ;;
    linux/386|linux/i386)
        GAME_ARCH=x86
        ;;
    linux/arm/v7)
        GAME_ARCH=armhf
        ;;
    *)
        echo "Unsupported platform: $PLATFORM"
        exit 1
        ;;
esac

# Docker 29.4.2's seccomp profile makes socketcall fail with ENOSYS, and
# Debian 11's i386 glibc opens every socket through it, so downloads
# fail. 29.4.3 reverted it, but GitHub's runners shipped 29.4.2
DOCKER_OPTS=
if [ "$GAME_ARCH" = "x86" ]; then
    DOCKER_OPTS="--security-opt seccomp=unconfined"
fi

# produces "qrustyquake.AppImage" and static "qrustyquake" binaries
docker run \
	--platform="$PLATFORM" \
	--rm \
	$DOCKER_OPTS \
	-v "$(cd .. && pwd):/build" \
	-e HOST_UID="$(id -u)" \
	-e HOST_GID="$(id -g)" \
	"$IMAGE_NAME"

BASENAME=$GAME_BIN-$GAME_VERSION-linux-$GAME_ARCH

# if upx is passed as second param and host is x86_64, compress the static qrustyquake binary
if [ "$2" = "upx" ]; then

    if [ "$(uname -m)" = "x86_64" ]; then

        # Download a recent and deterministic version of upx as using recent versions is recommended
        # The upx'd binary is entirely static but this is compatible with qrustyquake dynamically
        # linking with just the glibc (so SDL3 can dlopen its deps at runtime)
        # upx amd4 can compress all architectures

        UPX_VERSION=5.3.1
        UPX_DIR=upx-$UPX_VERSION-amd64_linux

        if [ ! -d "$UPX_DIR" ]; then
            UPX_ARCHIVE=$UPX_DIR.tar.xz
            curl -L -O https://github.com/upx/upx/releases/download/v$UPX_VERSION/$UPX_ARCHIVE
            tar xf $UPX_ARCHIVE
            rm $UPX_ARCHIVE
        fi
        
        $UPX_DIR/upx -v $GAME_BIN
    fi
fi

# give AppImage, static binary archive and standalone static binary a proper name including version and arch
mv $GAME_BIN.AppImage $BASENAME.AppImage
QRUSTY_STATIC=$BASENAME-static
tar zcf $QRUSTY_STATIC.tar.gz $GAME_BIN
mv $GAME_BIN $QRUSTY_STATIC
