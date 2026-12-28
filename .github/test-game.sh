#!/bin/sh
# Plays the shareware with no screen or sound, and fails on an error or a
# sanitizer report, or when one of these goes wrong:
# - demo1 as a timedemo plays all its frames
# - a fight on e1m1 is saved, loaded, saved again and goes on to a last save:
#   the first two are the same, and the first and last are the known ones
#   .github/test-game.sh qrustyquake [directory]
# The directory is the game's -basedir, build/shareware here by default. The
# pak is downloaded into its id1 when it isn't there. Needs curl, unzip, 7z.
set -eu

ZIP_URL=https://ftp.gwdg.de/pub/misc/ftp.idsoftware.com/idstuff/quake
ZIP_URL2=https://www.gamers.org/pub/idgames/idstuff/quake
ZIP_SHA=ec6c9d34b1ae0252ac0066045b6611a7919c2a0d78a3a66d9387a8f597553239
PAK_SHA=35a9c55e5e5a284a159ad2a62e0e8def23d829561fe2f54eb402dbc0a9a946af
FRAMES=969 # in demo1, whatever the speed
# The fight's saves. A change to physics, the server, QuakeC's builtins or the
# save format can change them. If it's meant to, put the new ones here; an
# older build's saves, from this script, show what is different. They are
# x86_64 Linux's: rand() and the last bits of floats can differ elsewhere
SAVE_SHA=6b32fc2fbbf8097608ef6d5e536a1a2166f169d37f39a6e299a737e28495ac7f
LAST_SHA=3bbd220dd406da93650dd84a094f0202e0586c2a8d12151ce45f9ccf13aae1c3

die() { echo "test-game.sh: $*" >&2; exit 1; }
[ -x "${1-}" ] || die "usage: test-game.sh qrustyquake [directory]"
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

waits() { yes wait | head -n "$1"; }
play() { # name [options]: runs id1/name.cfg, up to its quit
	name=$1
	shift
	echo "test-game.sh: $name"
	rm -f id1/config.cfg # the last run's
	status=0
	SDL_VIDEODRIVER=dummy SDL_AUDIODRIVER=dummy \
		ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=print_stacktrace=1 \
		timeout -k 10 300 "$game" -basedir . -winsize 640 480 "$@" \
		+exec "$name.cfg" > "$name.log" 2>&1 || status=$?
	cat "$name.log"
	[ $status -ne 124 ] || die "$name: still running after 5 minutes"
	[ $status -eq 0 ] || die "$name: the game exited with $status"
	! grep -q "Host_Error" "$name.log" ||
		die "$name: Host_Error, see above"
	! grep -q "runtime error:" "$name.log" ||
		die "$name: UBSan reports, see above"
}

# A wait is a frame, so quit comes some time after the demo's last one. If
# the demo stops early or never starts, it comes too, and the frames are short
{
	echo "exitstyle 2" # quit without asking
	echo "cl_startdemos 0" # with no demo loop to go on with after it,
	echo "startdemos demo1" # which is an error when none is listed
	echo "timedemo demo1"
	waits $((FRAMES + 100))
	echo "quit"
} > id1/demo.cfg
play demo
grep -q "^$FRAMES frames " demo.log ||
	die "demo1 didn't play its $FRAMES frames"

# The same every time, as host_framerate sets the clock and nothing seeds
# rand(). -nosound because two of a sound in one frame take a rand() more,
# depending on how far the sound thread is
{
	echo "exitstyle 2"
	echo "host_maxfps 0" # as fast as it goes
	echo "host_framerate 0.01"
	echo "skill 1"
	echo "map e1m1"
	waits 30
	echo "god; impulse 9" # all weapons
	echo "setpos 34 1950 -165 0 90 0" # among some grunts
	waits 5
	echo "noclip" # off, setpos turns it on
	waits 10
	echo "impulse 7; +attack; +left" # rockets all around
	waits 150
	echo "save fight1; wait; load fight1; save fight2"
	waits 30
	echo "impulse 5; +forward; +jump" # nails
	waits 300
	echo "save fight3"
	echo "quit"
} > id1/fight.cfg
rm -f id1/fight?.sav
play fight -nosound
for i in 1 2 3; do
	[ -s id1/fight$i.sav ] || die "fight$i.sav wasn't saved"
done
# but for the second line, the title: there's no player yet right after a load
for i in 1 2; do sed 2d id1/fight$i.sav > fight$i.txt; done
diff fight1.txt fight2.txt || die "a loaded save isn't what was saved"
sum() { sha256sum < "$1" | cut -d' ' -f1; }
save=$(sum id1/fight1.sav)
last=$(sum id1/fight3.sav)
[ "$save" = $SAVE_SHA ] || die "fight1.sav isn't the known one: $save"
[ "$last" = $LAST_SHA ] || die "fight3.sav isn't the known one: $last"
echo "test-game.sh: passed"
