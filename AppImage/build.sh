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

# if upx is passed as second param and host arch is x86_64 or aarch64, compress the static qrustyquake binary. These 2 host archs also generate x86 and armhf binaries thus sufficient. upx itself can process binaries for any arch
if [ "$2" = "upx" ]; then
    KERNEL_HOST_ARCH=$(uname -m)
    case $KERNEL_HOST_ARCH in
        x86_64)
            UPX_HOST_ARCH=amd64
            ;;
        aarch64)
            UPX_HOST_ARCH=arm64
            ;;
        *)
            echo "Unsupported upx platform: $KERNEL_HOST_ARCH"
            exit 1
            ;;
    esac
fi

# Docker 29.4.2's seccomp profile makes socketcall fail with ENOSYS, and
# Debian 11's i386 glibc opens every socket through it, so downloads
# fail. 29.4.3 reverted it, but GitHub's runners shipped 29.4.2
DOCKER_OPTS=
if [ "$GAME_ARCH" = "x86" ]; then
    DOCKER_OPTS="--security-opt seccomp=unconfined"
fi

# 125 is docker's own exit status, not the build's: on CI that's mostly a
# failed pull of the image, so try again in a minute
TRIES=1
if [ -n "$CI" ]; then
    TRIES=3
fi

# produces "qrustyquake.AppImage" and static "qrustyquake" binaries
until docker run \
	--platform="$PLATFORM" \
	--rm \
	$DOCKER_OPTS \
	-v "$(cd .. && pwd):/build" \
	-e HOST_UID="$(id -u)" \
	-e HOST_GID="$(id -g)" \
	"$IMAGE_NAME"
do
    STATUS=$?
    TRIES=$((TRIES - 1))
    if [ $STATUS -ne 125 ] || [ $TRIES -eq 0 ]; then
        exit $STATUS
    fi
    sleep 60
done

BASENAME=$GAME_BIN-$GAME_VERSION-linux-$GAME_ARCH

if [ -n "$UPX_HOST_ARCH" ]; then

    # Download a recent and deterministic version of upx as using recent versions is recommended
    # The upx'd binary is entirely static but this is compatible with qrustyquake dynamically
    # linking with just the glibc (so SDL3 can dlopen its deps at runtime)
    
    UPX_VERSION=5.3.1
    UPX_DIR=upx-$UPX_VERSION-${UPX_HOST_ARCH}_linux
    
    if [ ! -d "$UPX_DIR" ]; then
        UPX_ARCHIVE=$UPX_DIR.tar.xz
        curl -L -O https://github.com/upx/upx/releases/download/v$UPX_VERSION/$UPX_ARCHIVE
        tar xf $UPX_ARCHIVE
        rm $UPX_ARCHIVE
    fi
    
    $UPX_DIR/upx -v $GAME_BIN

fi

# give AppImage, static binary archive and standalone static binary a proper name including version and arch
mv $GAME_BIN.AppImage $BASENAME.AppImage
QRUSTY_STATIC=$BASENAME-static
tar zcf $QRUSTY_STATIC.tar.gz $GAME_BIN
mv $GAME_BIN $QRUSTY_STATIC
