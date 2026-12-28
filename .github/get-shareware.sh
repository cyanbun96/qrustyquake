#!/bin/sh
# Puts the shareware's pak0.pak in a directory, from id's quake106.zip, unless
# it's there already:
#   .github/get-shareware.sh directory
# Needs curl, unzip, 7z.
set -eu

ZIP_URL=https://ftp.gwdg.de/pub/misc/ftp.idsoftware.com/idstuff/quake
ZIP_URL2=https://www.gamers.org/pub/idgames/idstuff/quake
ZIP_SHA=ec6c9d34b1ae0252ac0066045b6611a7919c2a0d78a3a66d9387a8f597553239
PAK_SHA=35a9c55e5e5a284a159ad2a62e0e8def23d829561fe2f54eb402dbc0a9a946af

die() { echo "get-shareware.sh: $*" >&2; exit 1; }
[ -n "${1-}" ] || die "usage: get-shareware.sh directory"
mkdir -p "$1"
cd "$1"

if [ ! -f pak0.pak ]; then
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
	mv PAK0.PAK pak0.pak
	rm quake106.zip resource.1
fi
echo "$PAK_SHA  pak0.pak" | sha256sum -c --quiet - ||
	die "pak0.pak: wrong checksum"
