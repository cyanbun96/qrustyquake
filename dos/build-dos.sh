#!/bin/sh
# Reproducible MS-DOS build of Qrusty Quake
#
# usage: sh build-dos.sh [commit, default the working tree] [work
#        directory, default build next to this script]
#        ("" as the commit gives the working tree a work directory)
#
# Builds the working tree of the git checkout this script is in: its
# tracked files as they are, changes included, and new files once they
# are git added; untracked ones are left out. Or a commit of it; commits
# from before the DOS support stop with an error. Fetches the rest at
# pinned versions and checks them, and leaves the game in <work>/dist,
# where it replaces only its own files, so an ID1 put there stays.
# Rerunning reuses the downloads in <work>/downloads. Two runs for the
# same commit, or an unchanged working tree, give a byte-identical
# QRUSTYQ.EXE; a changed working tree builds with the time of the build.
#
# Host: Linux x86_64 (the DJGPP below is a Linux build) with git, curl,
# tar, bzip2, unzip, cmake 3.22 or newer, make and sha256sum, and flex's
# libfl.so.2, which DJGPP's ar loads (package libfl2 on Debian and Ubuntu).
#
# The same steps by hand:
#
# 1. DJGPP cross compiler, GCC 12.2.0 from build-djgpp v3.4:
#    https://github.com/andrewwutw/build-djgpp/releases/download/v3.4/
#    djgpp-linux64-gcc1220.tar.bz2, sha256
#    8464f17017d6ab1b2bb2df4ed82357b5bf692e6e2b7fee37e315638f3d505f00
#    Unpack it and put djgpp/bin on PATH.
# 2. CWSDPMI r7, the DPMI host DJGPP programs load at startup:
#    https://www.delorie.com/pub/djgpp/current/v2misc/csdpmi7b.zip, sha256
#    deacda0488e1cdd7c4a9f32fab45662b34c0ed6b2d7d4d13bc07041b62004a8c
#    Its terms (CWSDPMI.DOC) ask whoever passes it on without its source
#    to tell users they have the right to the source and where it is,
#    which CWSDPMI.TXT does:
#    https://www.delorie.com/pub/djgpp/current/v2misc/csdpmi7s.zip
# 3. The Qrusty Quake source at that commit (git archive), or of the working
#    tree (git archive of what git stash create gives, a commit of the
#    tracked files that leaves them and the stash alone). Its DOS code is all
#    behind SDL_PLATFORM_DOS: it turns off the render threads (SDL's DOS
#    threads are cooperative) and networking (DJGPP has no sockets, so single
#    player only), stands in for fenv.h, fmin and fmax with the x87 control
#    word and inline functions, makes the first hunk segment 24 MB (DOSBox
#    crashed when CWSDPMI swapped the usual 384 MB request), includes
#    SDL_main.h, whose DOS main locks memory for SDL's interrupt handlers and
#    enables the near pointers its video driver needs, and prints a fatal
#    error a second time, after SDL's switch back to text mode has cleared
#    the screen. It also reads the mouse driver's motion counters (SDL's DOS
#    mouse has no relative mode), sets a VESA mode of the game's size for
#    every window mode, 8-bit where the card has one (video memory took about
#    45 MB/s on real cards, so 32 bits capped 640x480 at 37 fps), fills it,
#    adds vid_vsync (0 sets SDL_DOS_ALLOW_DIRECT_FRAMEBUFFER at the next
#    start), writes the end screen into text mode and keeps console messages
#    off stdout, which the BIOS would draw into the video mode.
# 4. SDL at commit fff6448f523f01e705d771a9f0ae782982b71482 of main (no
#    release had the DOS port yet), and the SDL_mixer release the commit's
#    CMakeLists.txt names in QRUSTYQUAKE_SDL3_MIXER_VERSION, tag
#    release-<version>, without its submodules.
# 5. Configure and build from the source:
#    CFLAGS=-DSDL_DISABLE_SSE cmake -B build \
#        -DCMAKE_TOOLCHAIN_FILE=<SDL>/build-scripts/i586-pc-msdosdjgpp.cmake \
#        -DCMAKE_BUILD_TYPE=Release -DQRUSTYQUAKE_VENDOR_SDL=ON \
#        -DFETCHCONTENT_FULLY_DISCONNECTED=ON \
#        -DFETCHCONTENT_SOURCE_DIR_SDL3=<SDL> \
#        -DFETCHCONTENT_SOURCE_DIR_SDL3_MIXER=<SDL_mixer> \
#        -DBUILD_SHARED_LIBS=OFF -DSDL_SHARED=OFF -DSDL_STATIC=ON \
#        -DCMAKE_POSITION_INDEPENDENT_CODE=OFF
#    cmake --build build
#    Without SDL_DISABLE_SSE, SDL_mixer refuses to start on CPUs without
#    SSE, which is every DOS-era one and DOSBox's. SDL_mixer also turns on
#    position independent code for every target by default; DJGPP warns
#    that it ignores -fPIC, yet SDL_mixer.c still compiles differently, so
#    the script has it off. For identical builds the script also sets
#    SOURCE_DATE_EPOCH to the commit time (the exe prints its build time;
#    git stash create's commit has the current time) and maps the work
#    directory out of file names with -ffile-prefix-map.
# 6. Rename build/qrustyquake.exe to QRUSTYQ.EXE, since plain DOS has 8.3
#    file names, and put CWSDPMI.EXE next to it. The script also adds
#    CWSDPMI.DOC, CWSDPMI.TXT and LICENSE.TXT.
#
# Tested with 1.0.0 and these DOS changes on an i5-12600KF, with the
# shareware ID1, timedemo demo1, against the original QUAKE.EXE 1.06. In
# DOSBox 0.74-3, Quake ran at 112 fps and this build at 95. In FreeDOS 1.4
# under QEMU with KVM (JEMMEX, 128 MB, Sound Blaster 16), Quake ran at
# 680 fps and this build at 920. Sound and music worked in both.
#
# Known problems, which will not be fixed:
# - Sound and music get choppy below about 22 fps. SDL's DOS Sound Blaster
#   driver queues only about 45 ms of audio and refills it when the game
#   yields to it, once a frame, so a real machine that slow has it too.
# - vid_vsync 0 under QEMU with KVM ran demo1 at 30 fps instead of 825:
#   SDL's direct path writes through the VGA window at A0000, which QEMU
#   emulates write by write. Real cards are faster through it.
set -eu

SDL_URL=https://github.com/libsdl-org/SDL.git
SDL_COMMIT=fff6448f523f01e705d771a9f0ae782982b71482
MIX_URL=https://github.com/libsdl-org/SDL_mixer.git
DJGPP_TAR=djgpp-linux64-gcc1220.tar.bz2
DJGPP_URL=https://github.com/andrewwutw/build-djgpp/releases/download/v3.4
DJGPP_SHA=8464f17017d6ab1b2bb2df4ed82357b5bf692e6e2b7fee37e315638f3d505f00
CWS_URL=https://www.delorie.com/pub/djgpp/current/v2misc/csdpmi7b.zip
# for when delorie.com is down: its author's site and a mirror of delorie
CWS_URL2=https://sandmann.dotster.com/cwsdpmi/csdpmi7b.zip
CWS_URL3=https://www.mirrorservice.org/sites/ftp.delorie.com/pub/djgpp
CWS_URL3=$CWS_URL3/current/v2misc/csdpmi7b.zip
CWS_SHA=deacda0488e1cdd7c4a9f32fab45662b34c0ed6b2d7d4d13bc07041b62004a8c
CWS_SRC=https://www.delorie.com/pub/djgpp/current/v2misc/csdpmi7s.zip

die() { echo "build-dos.sh: $*" >&2; exit 1; }
for c in git curl tar bzip2 unzip cmake make sha256sum; do
	command -v $c >/dev/null || die "needs $c"
done
[ "$(uname -s) $(uname -m)" = "Linux x86_64" ] ||
	die "needs a Linux x86_64 host for the DJGPP toolchain"
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel 2>/dev/null) ||
	die "$here is not in a git checkout"
ref=${1-}
if [ -n "$ref" ]; then
	commit=$(git -C "$repo" rev-parse -q --verify "$ref^{commit}") ||
		die "no commit $ref in $repo"
	what="commit $commit"
	QQ_COMMIT=$commit QQ_MODIFIED=0
else # nothing when it's unchanged; the identity is for CI's checkouts
	commit=$(git -C "$repo" -c user.name=build-dos.sh \
		-c user.email=build-dos.sh@localhost stash create) ||
		die "couldn't take the working tree of $repo"
	head=$(git -C "$repo" rev-parse HEAD)
	if [ -n "$commit" ]; then
		what="working tree: commit $head plus changes"
	else
		commit=$head
		what="working tree: commit $commit, unchanged"
	fi
	ref="the working tree"
	QQ_COMMIT=$head QQ_MODIFIED=0 # the edits cmake/commit.cmake counts
	[ -z "$(git -C "$repo" status --porcelain -uno -- . ':!docs' \
		':!*.md')" ] || QQ_MODIFIED=1
fi
git -C "$repo" show "$commit:src/sys_sdl.c" | grep -q SDL_PLATFORM_DOS ||
	die "$ref has no DOS support"
mixver=$(git -C "$repo" show "$commit:CMakeLists.txt" | sed -n \
	's/.*QRUSTYQUAKE_SDL3_MIXER_VERSION "\([0-9.]*\)".*/\1/p' | head -1)
[ -n "$mixver" ] || die "no SDL_mixer version in $ref's CMakeLists.txt"
work=${2:-$here/build}
mkdir -p "$work/downloads"
work=$(cd "$work" && pwd)
case $work in *[[:space:]]*) die "the work directory path has spaces";; esac
dl=$work/downloads

retry() { # command...
	"$@" && return
	for pause in 20 60; do
		echo "failed, trying again in $pause seconds" >&2
		sleep $pause
		"$@" && return
	done
	return 1
}
fetch() { # file url...
	out=$1
	shift
	for url; do
		echo "downloading $url"
		curl -fsSL --connect-timeout 30 -o "$out.part" "$url" &&
			mv "$out.part" "$out" && return
	done
	return 1
}
download() { # sha256 file url [the same file elsewhere...]
	sum=$1
	shift
	[ -f "$1" ] || retry fetch "$@" || die "couldn't download $1"
	echo "$sum  $1" | sha256sum -c --quiet - || die "$1: wrong checksum"
}
checkout() { # url ref dir [commit it must be]
	[ -d "$3/.git" ] || git init -q "$3"
	echo "fetching $1 $2"
	retry git -C "$3" fetch -q --depth 1 "$1" "$2" ||
		die "couldn't fetch $1 $2"
	git -C "$3" checkout -q --force FETCH_HEAD
	git -C "$3" clean -q -fdx
	[ -z "${4-}" ] || [ "$(git -C "$3" rev-parse HEAD)" = "$4" ] ||
		die "$1 $2 is not $4"
}

download $DJGPP_SHA "$dl/$DJGPP_TAR" "$DJGPP_URL/$DJGPP_TAR"
download $CWS_SHA "$dl/csdpmi7b.zip" "$CWS_URL" "$CWS_URL2" "$CWS_URL3"
rm -rf "$work/djgpp" "$work/cwsdpmi" "$work/qrustyquake"
tar -xjf "$dl/$DJGPP_TAR" -C "$work"
"$work/djgpp/bin/i586-pc-msdosdjgpp-ar" --version >/dev/null 2>&1 ||
	die "DJGPP's ar does not run, is libfl.so.2 (flex) missing?"
unzip -q "$dl/csdpmi7b.zip" bin/CWSDPMI.EXE bin/cwsdpmi.doc \
	-d "$work/cwsdpmi"
echo "taking from $repo the $what"
mkdir "$work/qrustyquake"
git -C "$repo" archive "$commit" | tar -x -C "$work/qrustyquake"
checkout $SDL_URL $SDL_COMMIT "$work/SDL" $SDL_COMMIT
checkout $MIX_URL refs/tags/release-$mixver "$work/SDL_mixer"

PATH=$work/djgpp/bin:$PATH
SOURCE_DATE_EPOCH=$(git -C "$repo" log -1 --format=%ct "$commit")
CFLAGS="-DSDL_DISABLE_SSE -ffile-prefix-map=$work=/qq-dos"
# the archive has no .git for the version command's commit, so hand it over
QQ_DESCRIBE=$(git -C "$repo" describe --tags --match 'v[0-9]*' \
	"$QQ_COMMIT" 2>/dev/null) || QQ_DESCRIBE=
export PATH SOURCE_DATE_EPOCH CFLAGS QQ_COMMIT QQ_DESCRIBE QQ_MODIFIED
tc=$work/SDL/build-scripts/i586-pc-msdosdjgpp.cmake
rm -rf "$work/build"
cmake -S "$work/qrustyquake" -B "$work/build" -G "Unix Makefiles" \
	-DCMAKE_TOOLCHAIN_FILE="$tc" \
	-DCMAKE_BUILD_TYPE=Release -DQRUSTYQUAKE_VENDOR_SDL=ON \
	-DFETCHCONTENT_FULLY_DISCONNECTED=ON \
	-DFETCHCONTENT_SOURCE_DIR_SDL3="$work/SDL" \
	-DFETCHCONTENT_SOURCE_DIR_SDL3_MIXER="$work/SDL_mixer" \
	-DBUILD_SHARED_LIBS=OFF -DSDL_SHARED=OFF -DSDL_STATIC=ON \
	-DCMAKE_POSITION_INDEPENDENT_CODE=OFF >/dev/null
cmake --build "$work/build" --parallel "$(getconf _NPROCESSORS_ONLN)"

d=$work/dist
mkdir -p "$d"
cp "$work/build/qrustyquake.exe" "$d/QRUSTYQ.EXE"
cp "$work/cwsdpmi/bin/CWSDPMI.EXE" "$d/CWSDPMI.EXE"
sed 's/\r*$/\r/' "$work/cwsdpmi/bin/cwsdpmi.doc" > "$d/CWSDPMI.DOC"
sed 's/$/\r/' > "$d/CWSDPMI.TXT" <<EOF
CWSDPMI.EXE is CWSDPMI r7, unmodified, Copyright (C) 1995-2010 Charles W
Sandmann; see CWSDPMI.DOC. You have the right to receive the source code
and binary updates for CWSDPMI. Its source:
$CWS_SRC
EOF
sed 's/\r*$/\r/' "$work/qrustyquake/LICENSE" > "$d/LICENSE.TXT"
echo
echo "done: $d"
echo "$what"
(cd "$d" && sha256sum QRUSTYQ.EXE)
