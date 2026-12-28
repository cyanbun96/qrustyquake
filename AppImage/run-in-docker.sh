#!/bin/bash
#shellcheck disable=SC2086

set -xe

# one of: amd64, arm64, i386, armhf
DPKG_ARCH=$(dpkg --print-architecture)

force_link_glibc=$1

if [ $force_link_glibc -eq 1 ]; then
    FORCE_LINK_INCLUDE="$(pwd)/AppImage/force_link_glibc_$DPKG_ARCH.h"
    [ -f $FORCE_LINK_INCLUDE ] && FORCE_LINK_GLIBC_CFLAGS="-include $FORCE_LINK_INCLUDE" || force_link_glibc=0
fi

# Use the distro's packaging arch. uname -m reports the kernel's, which in
# a 32-bit container on a 64-bit kernel is the host's (x86_64 or aarch64)
case $DPKG_ARCH in
    amd64)
        DEPLOYBIN_ARCH=x86_64
        DEPLOYBIN_PLUGIN_ARCH=x86_64
        ;;
    i386)
        DEPLOYBIN_ARCH=i386
        # you'd think it is the same than DEPLOYBIN_ARCH but nope
        DEPLOYBIN_PLUGIN_ARCH=i686
        ;;
    arm64)
        DEPLOYBIN_ARCH=aarch64
        DEPLOYBIN_PLUGIN_ARCH=aarch64
        ;;
    armhf)
        DEPLOYBIN_ARCH=armhf
        DEPLOYBIN_PLUGIN_ARCH=armhf
        ;;
    *)
        echo "Unsupported architecture: $DPKG_ARCH"
        exit 1
        ;;
esac

GAME_BIN=qrustyquake
APPDIR=AppDir
DEPLOYBIN=linuxdeploy-${DEPLOYBIN_ARCH}.AppImage
DEPLOYBIN_PLUGIN=linuxdeploy-plugin-appimage-${DEPLOYBIN_PLUGIN_ARCH}.AppImage
# for running linuxdeploy AppImage without needing FUSE
export APPIMAGE_EXTRACT_AND_RUN=1

patch_appimage_elf_header() {
    # replace bytes 8-10 of the ELF header with zeros
    # https://refspecs.linuxfoundation.org/elf/gabi4+/ch4.eheader.html#elfid
    dd if=/dev/zero of=$1 bs=1 count=3 seek=8 conv=notrunc
}

# build qrustyquake

# git won't read a checkout owned by another user, and the Makefile asks it
# for the commit, for the version command; the setting dies with the container
git config --global --add safe.directory "$(pwd)" || :
cd src
make clean

if [ $force_link_glibc -eq 1 ]; then
    export CFLAGS="$FORCE_LINK_GLIBC_CFLAGS"
    # link in one piece: LTO splits the program up and puts the header's
    # .symver lines in the first part only, so that calls in the others get
    # the newest symbols
    export LDFLAGS="-flto-partition=none"
fi

make -O V=1 VERBOSE=1 -j$(nproc) PKGCONFIG="pkg-config --static"

cd ../AppImage

trap 'rm -rf $APPDIR; chown -R $HOST_UID:$HOST_GID ..' EXIT

if [ ! -x $DEPLOYBIN ]; then
    wget --retry-on-host-error --retry-connrefused \
         --retry-on-http-error=429,500,502,503,504 \
         https://github.com/linuxdeploy/linuxdeploy/releases/download/1-alpha-20250213-2/$DEPLOYBIN \
         https://github.com/linuxdeploy/linuxdeploy-plugin-appimage/releases/download/1-alpha-20250213-1/$DEPLOYBIN_PLUGIN
    chmod +x $DEPLOYBIN $DEPLOYBIN_PLUGIN
fi

if [ "$DPKG_ARCH" = "arm64" -o "$DPKG_ARCH" = "armhf" ]; then
    # need to patch ELF header of linuxdeploy binaries for them to run on qemu on aarch64
    # otherwise it fails with "cannot execute binary file: Exec format error"
    # https://github.com/AppImage/AppImageKit/issues/828
    patch_appimage_elf_header $DEPLOYBIN
    patch_appimage_elf_header $DEPLOYBIN_PLUGIN
fi

rm -rf "$APPDIR"

./$DEPLOYBIN --appdir "$APPDIR" --executable ../src/$GAME_BIN --desktop-file qrustyquake.desktop --icon-file qqicon.png --output appimage

mv QrustyQuake-$DEPLOYBIN_PLUGIN_ARCH.AppImage $GAME_BIN.AppImage

# qrustyquake binary is statically linked (except for the glibc) thus can also run standalone
cp $APPDIR/usr/bin/$GAME_BIN .

if [ $force_link_glibc -eq 1 ]; then
    # list glibc symbols newer than 2.17. if FORCE_LINK_GLIBC_CFLAGS worked there should not be any
    # (grep finding nothing must not end the script under set -e)
    SYMBOLS=$(readelf -W --dyn-syms $GAME_BIN | grep -E "@GLIBC_2\.(1[89]|[2-9][0-9])" || true)
    if [ -n "$SYMBOLS" ]; then
        printf 'exiting: unwanted glibc version symbols > 2.17'
        exit 1
    fi
fi
