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
