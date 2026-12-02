#!/bin/bash
#shellcheck disable=SC2086

set -xe

# one of: amd64, arm64, i386, armhf
DPKG_ARCH=$(dpkg --print-architecture)

force_link_glibc=$1

if [ $force_link_glibc -eq 1 ]; then
    FORCE_LINK_INCLUDE="$(pwd)/AppImage/force_link_glibc_$DPKG_ARCH.h"
    [ -f $FORCE_LINK_INCLUDE ] && FORCE_LINK_GLIBC_CFLAGS="-include $FORCE_LINK_INCLUDE" || force_link#_glibc=0
fi

# System arch. When running in a linux/i386 Docker container it will return the host arch thus possibly x86_64 instead of i386
# Must use the packaging' sytem arch to get the actual proper arch of the distro
ARCH=$(uname -m)

DEPLOYBIN_ARCH=$ARCH
DEPLOYBIN_PLUGIN_ARCH=$ARCH

case $ARCH in

    x86_64)
        # i386 or x86_64
        ARCH=$DPKG_ARCH
        if [ "$ARCH" = "i386" ]; then
            DEPLOYBIN_ARCH=i386
            # you'd think it is the same than DEPLOYBIN_ARCH but nope
            DEPLOYBIN_PLUGIN_ARCH=i686
        fi
        ;;
    armv7l)
        DEPLOYBIN_ARCH=armhf
        DEPLOYBIN_PLUGIN_ARCH=armhf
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

# patch replacing exp(), pow() and powf() by their SDL version
# for not using the glibc version of those symbols that are v2.27+
patch -p1 < AppImage/glibc_pow_exp.patch

cd src
make clean

export CFLAGS="$FORCE_LINK_GLIBC_CFLAGS"
[ "$DPKG_ARCH" = "i386" -o "$DPKG_ARCH" = "armhf" ] && CFLAGS+=" -D_FILE_OFFSET_BITS=32"

make -O V=1 VERBOSE=1 -j$(nproc) PKGCONFIG="pkg-config --static"

cd ..
patch -p1 -R < AppImage/glibc_pow_exp.patch
cd AppImage

trap 'rm -rf $APPDIR; chown -R $HOST_UID:$HOST_GID ..' EXIT

if [ ! -x $DEPLOYBIN ]; then
    wget https://github.com/linuxdeploy/linuxdeploy/releases/download/1-alpha-20250213-2/$DEPLOYBIN \
         https://github.com/linuxdeploy/linuxdeploy-plugin-appimage/releases/download/1-alpha-20250213-1/$DEPLOYBIN_PLUGIN
    chmod +x $DEPLOYBIN $DEPLOYBIN_PLUGIN
fi

if [ "$ARCH" = "aarch64" -o "$ARCH" = "armv7l" ]; then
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
    SYMBOLS=$(readelf -W -a $GAME_BIN | grep -E "@GLIBC_2\.(1[89]|[2-9][0-9])" || true)
    if [ -n "$SYMBOLS" ]; then
        printf 'warning: unwanted glibc version symbols:\n\n%s\n' "$SYMBOLS"
    fi
fi
