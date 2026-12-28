#!/bin/sh
# Plays the shareware's demo1 as a timedemo, with no screen or sound, and
# fails unless it plays to its end without errors or sanitizer reports:
#   .github/play-demo.sh qrustyquake [directory]
# The directory is the game's -basedir, build/shareware here by default. The
# pak is downloaded into its id1 when it isn't there. Needs curl, unzip, 7z.
set -eu

ZIP_URL=https://ftp.gwdg.de/pub/misc/ftp.idsoftware.com/idstuff/quake
ZIP_URL2=https://www.gamers.org/pub/idgames/idstuff/quake
ZIP_SHA=ec6c9d34b1ae0252ac0066045b6611a7919c2a0d78a3a66d9387a8f597553239
PAK_SHA=35a9c55e5e5a284a159ad2a62e0e8def23d829561fe2f54eb402dbc0a9a946af
FRAMES=969 # in demo1, whatever the speed

die() { echo "play-demo.sh: $*" >&2; exit 1; }
[ -x "${1-}" ] || die "usage: play-demo.sh qrustyquake [directory]"
game=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
dir=${2:-$(dirname "$0")/../build/shareware}
mkdir -p "$dir/id1"
cd "$dir"

if [ ! -f id1/pak0.pak ]; then
	for url in $ZIP_URL $ZIP_URL2 $ZIP_URL $ZIP_URL2; do
		echo "downloading $url/quake106.zip"
		curl -fsSL --connect-timeout 30 --max-time 300 \
			-o quake106.zip $url/quake106.zip && break
		rm -f quake106.zip
	done
	[ -f quake106.zip ] || die "couldn't download the shareware"
	echo "$ZIP_SHA  quake106.zip" | sha256sum -c --quiet - ||
		die "quake106.zip: wrong checksum"
	unzip -qo quake106.zip resource.1 # an LHA archive
	7z e -y -bso0 resource.1 ID1/PAK0.PAK
	mv PAK0.PAK id1/pak0.pak
	rm quake106.zip resource.1
fi
echo "$PAK_SHA  id1/pak0.pak" | sha256sum -c --quiet - ||
	die "pak0.pak: wrong checksum"

# A wait is a frame, so quit comes some time after the demo's last one. If
# the demo stops early or never starts, it comes too, and the frames are short
{
	echo "exitstyle 2" # quit without asking
	echo "cl_startdemos 0" # with no demo loop to go on with after it,
	echo "startdemos demo1" # which is an error when none is listed
	echo "timedemo demo1"
	yes wait | head -n $((FRAMES + 100))
	echo "quit"
} > id1/play-demo.cfg
rm -f id1/config.cfg # the last run's

status=0
SDL_VIDEODRIVER=dummy SDL_AUDIODRIVER=dummy \
	ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=print_stacktrace=1 \
	timeout -k 10 300 "$game" -basedir . -winsize 640 480 \
	+exec play-demo.cfg > play-demo.log 2>&1 || status=$?
cat play-demo.log
[ $status -ne 124 ] || die "still running after 5 minutes"
[ $status -eq 0 ] || die "the game exited with $status"
! grep -q "Host_Error" play-demo.log || die "Host_Error, see above"
! grep -q "runtime error:" play-demo.log || die "UBSan reports, see above"
grep -q "^$FRAMES frames " play-demo.log ||
	die "demo1 didn't play its $FRAMES frames"
echo "play-demo.sh: passed"
