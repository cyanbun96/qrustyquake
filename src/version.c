// The commit this build was made from, for the version command and the
// console background. Every build writes qq_commit.h (src/Makefile,
// cmake/commit.cmake). With no git to ask, as in a source archive, the
// strings below stand in: git archive, and so GitHub's source downloads,
// fills them in (export-subst in .gitattributes). A checkout leaves them be.
#include "quakedef.h"
#include "qq_commit.h"

static const c8 archive_commit[] = "$Format:%H$";
static const c8 archive_describe[] =
	"$Format:%(describe:tags,match=v[0-9]*)$";

static bool Version_FromArchive()
{ return !QQ_COMMIT[0] && archive_commit[0] != '$'; }

const c8 *Version_Commit() // the full hash, "" when nothing says
{ return Version_FromArchive() ? archive_commit : QQ_COMMIT; }

bool Version_Modified() // edited since the commit; an archive can't tell
{ return QQ_MODIFIED; }

// The CPU it was built for, by the release files' names where there's one
#if defined(__x86_64__) || defined(_M_X64)
#define CPU "x86_64"
#elif defined(__i386__) || defined(_M_IX86)
#define CPU "x86"
#elif defined(__aarch64__) || defined(_M_ARM64)
#define CPU "aarch64"
#elif defined(__arm__) && defined(__ARM_PCS_VFP)
#define CPU "armhf"
#elif defined(__arm__) || defined(_M_ARM)
#define CPU "arm"
#elif defined(__riscv) && __riscv_xlen == 64
#define CPU "riscv64"
#elif defined(__powerpc64__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
#define CPU "ppc64le"
#elif defined(__powerpc64__)
#define CPU "ppc64"
#elif defined(__powerpc__)
#define CPU "ppc"
#elif defined(__loongarch64)
#define CPU "loongarch64"
#elif defined(__wasm32__)
#define CPU "wasm32"
#elif UINTPTR_MAX > 0xffffffff
#define CPU "64-bit"
#else
#define CPU "32-bit"
#endif

const c8 *Version_Platform() // the system and CPU, as "Linux x86_64"
{
	static c8 s[64];
#ifdef SDL_PLATFORM_DOS // its SDL_GetPlatform() looks for another name
	const c8 *sys = "DOS";
#else
	const c8 *sys = SDL_GetPlatform();
#endif
	if(!*s) snprintf(s, sizeof(s), "%s " CPU, sys);
	return s;
}

void Version_Print()
{
	const c8 *c = Version_Commit(), *d = QQ_DESCRIBE;
	if(!*c) return;
	if(Version_FromArchive()) // a git older than 2.32 leaves %(describe)
		d = archive_describe[0] == '$' || archive_describe[0] == '%' ?
			"" : archive_describe;
	Con_Printf("Commit %s%s\n", c, QQ_MODIFIED ? ", modified" : "");
	// v1.0.2-23-gb8047f6 is 23 commits after v1.0.2, v1.0.2 the tag itself
	const c8 *g = strrchr(d, '-'), *n = g;
	if(g && g[1] == 'g')
		while(n > d && n[-1] >= '0' && n[-1] <= '9') n--;
	if(g && g[1] == 'g' && n < g && n - 1 > d && n[-1] == '-'){
		s32 count = atoi(n);
		Con_Printf("%d commit%s after %.*s\n", count,
			count == 1 ? "" : "s", (s32)(n - 1 - d), d);
	}else if(*d) Con_Printf("Release %s\n", d);
}
