PKGCONFIG ?= pkg-config
CC = gcc
CFLAGS := -c -Wall -Wextra -D_DEFAULT_SOURCE $(shell $(PKGCONFIG) --cflags sdl3) -MD $(CFLAGS)
LDFLAGS := -lm $(shell $(PKGCONFIG) --libs sdl3) $(LDFLAGS)
SDL3_MIXER_CFLAGS := $(shell $(PKGCONFIG) --cflags sdl3-mixer 2>/dev/null)
SDL3_MIXER_LIBS := $(shell $(PKGCONFIG) --libs sdl3-mixer 2>/dev/null)
TARGET = qrustyquake
SRCS = cdaudio.c chase.c cl_aim.c cl_demo.c cl_input.c cl_main.c cl_parse.c \
	cl_tent.c cmd.c common.c console.c crc.c \
	cvar.c d_edge.c \
	d_part.c d_polyse.c d_scan.c d_sky.c d_sprite.c \
	d_surf.c d_fog.c d_common.c host.c \
	host_cmd.c in_sdl.c keys.c menu.c \
	model.c net_bsd.c net_dgrm.c net_loop.c net_main.c \
	cvarlist.c net_udp.c pr_cmds.c pr_edict.c \
	pr_exec.c r_aclip.c r_alias.c r_bsp.c r_coarse.c r_draw.c \
	r_hints.c r_edge.c r_efrag.c r_light.c r_main.c r_misc.c r_thread.c \
	globals.c r_part.c r_sky.c r_sprite.c r_surf.c \
	sbar.c screen.c snd_dma.c snd_mem.c snd_mix.c \
	snd_sdl.c sv_main.c sv_move.c sv_phys.c sv_user.c \
	sys_sdl.c vid_sdl.c view.c wad.c world.c \
	zone.c rgbtoi.c vgatext.c image.c version.c

OBJS := $(SRCS:.c=.o)

# works in conjunction with -MD cflag
OBJS_DEPS := $(OBJS:.o=.d)

BUILD_TYPE ?= release

ifeq ($(strip $(SDL3_MIXER_LIBS)),)
$(warning SDL3_Mixer not found, disabling music support)
else
CFLAGS += $(SDL3_MIXER_CFLAGS) -DAVAIL_SDL3MIXER
LDFLAGS += $(SDL3_MIXER_LIBS)
endif

# technically for Haiku we should strip -lm since it is not needed there, but
# they have a dummy library in its place so... shrug?
ifeq ($(shell uname), Haiku)
LDFLAGS+=-lnetwork
endif

ifeq ($(CC),tcc)
CFLAGS += -DSDL_DISABLE_IMMINTRIN_H
endif

DEBUG_FLAGS ?= -g -O0 -DDEBUG
RELEASE_FLAGS ?= -O3 -flto=auto -g

ifeq ($(CC),clang)
LDFLAGS += -fuse-ld=lld
endif

ifeq ($(BUILD_TYPE), debug)
	CFLAGS += $(DEBUG_FLAGS)
	ifeq ($(ASAN), 1)
		CFLAGS += -fsanitize=address -fsanitize-recover=address -fno-omit-frame-pointer
		LDFLAGS += -fsanitize=address
	endif
else
	CFLAGS += $(RELEASE_FLAGS)
endif

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $^ $(LDFLAGS) -o $@

# the commit for the version command, asked of git on every build; the
# header, and so version.o, only change when the commit or its edits do.
# Untracked files don't count, and neither do the docs
GIT_TOP = GIT_OPTIONAL_LOCKS=0 git -C ..
version.o: gen/qq_commit.h
version.o: CFLAGS += -Igen
gen/qq_commit.h: FORCE
	@mkdir -p gen
	@c= d= m=0; \
	if [ -e ../.git ] && \
		c=$$($(GIT_TOP) rev-parse HEAD 2>/dev/null); then \
		d=$$($(GIT_TOP) describe --tags --match 'v[0-9]*' \
			2>/dev/null); \
		s=$$($(GIT_TOP) status --porcelain -uno -- . ':!docs' \
			':!*.md' 2>/dev/null) && [ -z "$$s" ] || m=1; \
	fi; \
	printf '#define QQ_COMMIT "%s"\n#define QQ_DESCRIBE "%s"\n' \
		"$$c" "$$d" > $@.tmp; \
	printf '#define QQ_MODIFIED %s\n' $$m >> $@.tmp; \
	if cmp -s $@.tmp $@; then rm $@.tmp; else mv $@.tmp $@; fi

FORCE:

debug:
	$(MAKE) BUILD_TYPE=debug

asan:
	$(MAKE) BUILD_TYPE=debug ASAN=1

asan-run:
	$(MAKE) asan && ASAN_OPTIONS="allocator_may_return_null=1" ./$(TARGET) $(GAME_OPTS)

release:
	$(MAKE) BUILD_TYPE=release

clean:
	rm -f $(OBJS) $(OBJS_DEPS) $(TARGET)
	rm -rf gen

appimage: appimage-x86_64

appimage-x86_64:
	(cd ../AppImage && ./build.sh linux/amd64)

appimage-aarch64:
	(cd ../AppImage && ./build.sh linux/arm64)

appimage-x86:
	(cd ../AppImage && ./build.sh linux/i386)

appimage-armhf:
	(cd ../AppImage && ./build.sh linux/arm/v7)

appimage-clean:
	(cd ../AppImage && ./build.sh clean)

-include $(OBJS_DEPS)
