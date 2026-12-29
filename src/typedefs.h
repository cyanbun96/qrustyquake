#ifndef QTYPEDEFS_
#define QTYPEDEFS_
// This file stores typedefs that are used in more than a single file
// d*_t structures are on-disk representations
// m*_t structures are in-memory
typedef char     c8; // char differs in signedness depending on platform
typedef uint8_t  u8;
typedef int8_t   s8;
typedef uint16_t u16;
typedef int16_t  s16;
typedef uint32_t u32;
typedef int32_t  s32;
typedef uint64_t u64;
typedef int64_t  s64;
typedef float    f32;
typedef double   f64;

typedef struct { // specified by the host system                   // quakedef.h
	c8 *basedir;
	c8 *userdir;
	s32 argc;
	c8 **argv;
	void *membase;
	s32 memsize;
} quakeparms_t;

typedef f32 vec_t;                                                 // q_stdinc.h
typedef vec_t vec3_t[3];
typedef vec_t vec5_t[5];

typedef struct sizebuf_s {                                           // common.h
	bool allowoverflow; // if 0, do a Sys_Error
	bool overflowed; // set to 1 if the buffer size failed
	u8 *data;
	s32 maxsize;
	s32 cursize;
} sizebuf_t;
typedef enum {
	CPE_NOTRUNC, // return parse error in case of overflow
	CPE_ALLOWTRUNC // truncate com_token in case of overflow
} cpe_mode;
typedef struct link_s {
	struct link_s *prev, *next;
} link_t;
typedef struct {
	c8 name[MAX_QPATH];
	s32 filepos, filelen;
} packfile_t;
typedef struct pack_s {
	c8 filename[MAX_OSPATH];
	s32 handle;
	s32 numfiles;
	packfile_t *files;
} pack_t;
typedef struct searchpath_s {
	u32 path_id; // identifier assigned to the game directory
	c8 filename[MAX_OSPATH];
	pack_t *pack; // only one of filename / pack will be used
	struct searchpath_s *next;
} searchpath_t;
typedef struct filelist_item_s {
	c8 name[32];
	c8 desc[128];
	time_t date;
	s32 data1; // monsters
	s32 data2; // secrets
	struct filelist_item_s *next;
} filelist_item_t;

typedef struct texinfo_s {                                          // bspfile.h
	f32 vecs[2][4]; // [s/t][xyz offset]
	s32 miptex;
	s32 flags;
} texinfo_t;

typedef struct cvar_s cvar_t;                                          // cvar.h
typedef void (*cvarcallback_t)(cvar_t *);
struct cvar_s {
	const c8 *name;
	const c8 *string;
	u32 flags;
	f32  value;
	const c8 *default_string; // remember defaults for reset function
	cvarcallback_t callback;
	cvar_t *next;
};

typedef struct vrect_s {                                                // vid.h
	s32 x,y,width,height;
} vrect_t;
typedef struct {
	u8 *buffer; // invisible buffer
	u32 width;
	u32 height;
	f32 aspect; // width / height -- < 0 is taller than wide
	u32 numpages;
	u32 recalc_refdef; // if 1, recalc vid-based stuff
} viddef_t;

typedef struct {                                                      // model.h
	vec3_t position;
} mvertex_t;
typedef struct texture_s {
	c8 name[16];
	unsigned width, height;
	s32 anim_total; // total tenths in sequence ( 0 = no)
	s32 anim_min, anim_max; // time for this frame min <=time< max
	struct texture_s *anim_next; // in the animation sequence
	struct texture_s *alternate_anims; // bmodels in frmae 1 use these
	unsigned offsets[MIPLEVELS]; // four mip maps stored
} texture_t;
typedef struct {
	f32 vecs[2][4];
	f32 mipadjust;
	texture_t *texture;
	s32 flags;
} mtexinfo_t;
typedef struct mplane_s {
	vec3_t normal;
	f32 dist;
	u8 type; // for texture axis selection and fast side tests
	u8 signbits; // signx + signy<<1 + signz<<1
} mplane_t;
typedef struct msurface_s { // pointers first, no padding on 64 bit
	mplane_t *plane;
	mtexinfo_t *texinfo;
	u8 *samples; // [numstyles*surfsize]
	struct surfcache_s *cachespots[MIPLEVELS]; // surface generation data
	s32 visframe; // should be drawn when node is crossed
	s32 flags;
	s32 firstedge; // look up in model->surfedges[], negative numbers
	s32 numedges; // are backwards edges
	s32 dlightframe;
	u64 dlightbits; // one bit per MAX_DLIGHTS
	s32 texturemins[2];
	s16 extents[2];
	u8 styles[MAXLIGHTMAPS];
	u8 lightpeak[MAXLIGHTMAPS]; // brightest sample of each lightmap
} msurface_t;

typedef struct { // viewmodel lighting                              // r_local.h
	s32 ambientlight;
	s32 shadelight;
	f32 *plightvec;
} alight_t;
typedef struct bedge_s // clipped bmodel edges
{
	mvertex_t *v[2];
	struct bedge_s *pnext;
} bedge_t;
typedef struct {
	f32 fv[3]; // viewspace x, y
} auxvert_t;
typedef struct clipplane_s {
	vec3_t normal;
	f32 dist;
	struct clipplane_s *next;
	u8 leftedge;
	u8 rightedge;
} clipplane_t;

typedef enum { ST_SYNC=0, ST_RAND } synctype_t;                    // modelgen.h
typedef enum { ALIAS_SINGLE=0, ALIAS_GROUP } aliasframetype_t;
typedef enum { ALIAS_SKIN_SINGLE=0, ALIAS_SKIN_GROUP } aliasskintype_t;
typedef struct {
	s32 ident;
	s32 version;
	vec3_t scale;
	vec3_t scale_origin;
	f32 boundingradius;
	vec3_t eyeposition;
	s32 numskins;
	s32 skinwidth;
	s32 skinheight;
	s32 numverts;
	s32 numtris;
	s32 numframes;
	synctype_t synctype;
	s32 flags;
	f32 size;
} mdl_t;
typedef struct {
	s32 onseam;
	s32 s;
	s32 t;
} stvert_t;
typedef struct {
	u8 v[3];
	u8 lightnormalindex;
} trivertx_t;

typedef enum {SPR_SINGLE=0,SPR_GROUP,SPR_ANGLED}spriteframetype_t; // spritegn.h

typedef struct cache_user_s { void *data; } cache_user_t;              // zone.h

typedef struct {                                                   // protocol.h
	vec3_t  origin;
	vec3_t  angles;
	u16 modelindex; //johnfitz -- was s32
	u16 frame;  //johnfitz -- was s32
	u8 colormap; //johnfitz -- was s32
	u8 skin;  //johnfitz -- was s32
	u8 alpha;  //johnfitz -- added
	u8 scale;  //Quakespasm: for model scale support.
	s32 effects;
} entity_state_t;
typedef struct {
	f32 forwardmove; // intended velocities
	f32 sidemove;
	f32 upmove;
} usercmd_t;

typedef struct entity_s {                                            // render.h
	bool forcelink; // model changed
	entity_state_t baseline; // to fill in defaults in updates
	f64 msgtime; // time of last update
	vec3_t msg_origins[2]; // last two updates (0 is newest)
	vec3_t origin;
	vec3_t msg_angles[2]; // last two updates (0 is newest)
	vec3_t angles;
	struct model_s *model; // NULL = no model
	struct efrag_s *efrag; // linked list of efrags
	s32 frame;
	f32 syncbase; // for client-side animations
	u8 *colormap;
	s32 effects; // light, particles, etc
	s32 skinnum; // for Alias models
	s32 visframe; // last frame this entity was found in an active leaf
	s32 trivial_accept;
	struct mnode_s *topnode; // for bmodels, first world node that splits
				 // bmodel, or NULL if not split
	u8 alpha; //johnfitz -- alpha
	u8 lerpflags; //johnfitz -- lerping
	u8 scale; // ENTSCALE_ENCODE'd, brush models ignore it
	f32 lerpstart; //johnfitz -- animation lerping
	f32 lerptime; //johnfitz -- animation lerping
	f32 lerpfinish; //johnfitz -- lerping
	s16 previouspose; //johnfitz -- animation lerping
	s16 currentpose; //johnfitz -- animation lerping
	f32 movelerpstart; //johnfitz -- transform lerping
	vec3_t previousorigin; //johnfitz -- transform lerping
	vec3_t currentorigin; //johnfitz -- transform lerping
	vec3_t previousangles; //johnfitz -- transform lerping
	vec3_t currentangles;  //johnfitz -- transform lerping
	vec3_t trailorg; // where the next particle trail starts
	f32 traildelay; // time left until it's drawn
} entity_t;
typedef struct {//johnfitz -- for passing lerp information to drawing functions
        s32 pose1;
        s32 pose2;
        f32 blend;
        vec3_t origin;
        vec3_t angles;
} lerpdata_t;
typedef struct efrag_s {
	struct mleaf_s *leaf;
	struct efrag_s *leafnext;
	struct entity_s *entity;
	struct efrag_s *entnext;
} efrag_t;
typedef struct {
	vrect_t vrect; // subwindow in video for refresh
	vrect_t aliasvrect; // scaled Alias version
	s64 vrectright, vrectbottom; // right & bottom screen coords
	s64 aliasvrectright, aliasvrectbottom; // scaled Alias versions
	f32 fvrectx, fvrecty; // for floating-point compares
	f32 fvrectx_adj, fvrecty_adj; // left and top edges, for clamping
	s64 vrect_x_adj_shift20; //(vrect.x + 0.5 - epsilon) << 20
	s64 vrectright_adj_shift20; //(vrectright + 0.5 - epsilon) << 20
	f32 fvrectright_adj, fvrectbottom_adj; // right and bottom edges,
					       // for clamping
	f32 fvrectright; // rightmost edge, for Alias clamping
	f32 fvrectbottom; // bottommost edge, for Alias clamping
	f32 horizontalFieldOfView; // at Z = 1.0, this many X is visible
				   // 2.0 = 90 degrees
	f32 xOrigin; // should probably allways be 0.5
	f32 yOrigin; // between be around 0.3 to 0.5
	vec3_t vieworg;
	vec3_t viewangles;
	f32 basefov; // fov or zoom_fov or between, before r_fovmode widens it
	f32 fov_x;
	s32 ambientlight;
} refdef_t;

typedef struct {                                                      // model.h
	aliasskintype_t type;
	s32 skin;
} maliasskindesc_t;
typedef struct {
	s32 numskins;
	s32 intervals;
	maliasskindesc_t skindescs[1];
} maliasskingroup_t;
typedef struct {
	u32 v[2];
	u32 cachededgeoffset;
} medge_t;
typedef struct mnode_s {
	s32 contents; // common with leaf. 0, to differentiate from leafs
	s32 visframe; // node needs to be traversed if current
	s32 keypass; // r_worldpass when the world traversal went into it
	s32 key; // BSP sequence number for brush entity faces in its plane
	f32 minmaxs[6]; // for bounding box culling
	struct mnode_s *parent;
	mplane_t *plane; // node specific
	struct mnode_s *children[2];
	u32 firstsurface;
	u32 numsurfaces;
} mnode_t;
typedef struct mleaf_s {
	s32 contents; // common with node. Will be a negative contents number
	s32 visframe; // node needs to be traversed if current
	s32 keypass; // r_worldpass when key was assigned, else it is stale
	s32 key; // BSP sequence number for leaf's contents
	f32 minmaxs[6]; // for bounding box culling
	struct mnode_s *parent;
	u8 *compressed_vis; // leaf specific
	efrag_t *efrags;
	msurface_t **firstmarksurface;
	s32 nummarksurfaces;
	u8 ambient_sound_level[NUM_AMBIENTS];
} mleaf_t;
typedef struct mclipnode_s { //johnfitz -- for clipnodes>32k
	s32 planenum;
	s32 children[2]; // negative numbers are contents
} mclipnode_t;
typedef struct {
	mclipnode_t *clipnodes; //johnfitz -- was dclipnode_t
	mplane_t *planes;
	s32 firstclipnode;
	s32 lastclipnode;
	vec3_t clip_mins;
} hull_t;
typedef struct mspriteframe_s {
	s32 width, height;
	f32 up, down, left, right;
	u8 pixels[4];
} mspriteframe_t;
typedef struct {
	s32 numframes;
	f32 *intervals;
	mspriteframe_t *frames[1];
} mspritegroup_t;
typedef struct {
	spriteframetype_t type;
	mspriteframe_t *frameptr;
} mspriteframedesc_t;
typedef struct {
	s32 type;
	s32 maxwidth;
	s32 maxheight;
	s32 numframes;
	f32 beamlength;
	mspriteframedesc_t frames[1];
} msprite_t;
typedef struct {
	s32 firstpose;
	s32 numposes;
	f32 interval;
	trivertx_t bboxmin;
	trivertx_t bboxmax;
	s32 frame;
	c8 name[16];
} maliasframedesc_t;
typedef struct {
	s32 frame;
} maliasgroupframedesc_t;
typedef struct {
	s32 intervals;
	maliasgroupframedesc_t frames[1];
} maliasgroup_t;
typedef struct mtriangle_s {
	s32 facesfront;
	s32 vertindex[3];
} mtriangle_t;
typedef struct {
	vec3_t scale;
	vec3_t scale_origin;
	s32 skinwidth;
	s32 skinheight;
	s32 numverts;
	s32 numtris;
	s32 numframes;
	s32 numposes;
	s32 posedata; // offset of numposes s32: each pose's trivertx_t
	s32 model;
	s32 stverts;
	s32 skindesc;
	s32 triangles;
	s32 skinmask; // offset of a bit per skin texel, see Mod_BuildSkinMask
	maliasframedesc_t frames[1]; // variable sized
} aliashdr_t;
typedef struct { // a classic scrolling sky texture, see R_InitSky
	c8 name[16];
	s32 made; // source is up to date for this frame
	s32 xlast, ylast; // scroll position source was made for
	u8 source[128*256]; // left half the composited sky, right the back
	u8 bottomsky[128*128]; // front layer
	u8 bottommask[128*128]; // 0xff where the front layer is see-through
	bool blend; // Q64: the front layer is mixed 50% over the back
} sky_t;
typedef struct dithermeaning_s dithermeaning_t; // rgbtoi.c
typedef enum {mod_brush, mod_sprite, mod_alias} modtype_t;
typedef struct {
	f32 mins[3], maxs[3];
	f32 origin[3];
	s32 headnode[MAX_MAP_HULLS];
	s32 visleafs; // not including the solid leaf 0
	s32 firstface, numfaces;
} dmodel_t;
typedef struct model_s {
	c8 name[MAX_QPATH];
	u32 path_id; // path id of game dir that this model came from
	bool needload; // bmodels and sprites don't cache normally
	modtype_t type;
	s32 numframes;
	synctype_t synctype;
	s32 flags;
	vec3_t mins, maxs; // volume occupied by the model graphics
	vec3_t ymins, ymaxs; //johnfitz -- bounds for entities with nonzero yaw
	vec3_t rmins, rmaxs; //johnfitz -- same for pitch or roll
	vec3_t clipmins, clipmaxs;
	s32 firstmodelsurface, nummodelsurfaces; // brush model
	bool facetree; // each face is on exactly one of its nodes, see model.c
	bool translucentfaces; // has SURF_WINQUAKE_DRAWTRANSLUCENT faces
	s32 numsubmodels;
	dmodel_t *submodels;
	s32 numplanes;
	mplane_t *planes;
	s32 numleafs; // number of visible leafs, not counting 0
	mleaf_t *leafs;
	s32 numvertexes;
	mvertex_t *vertexes;
	s32 numedges;
	medge_t *edges;
	s32 numnodes;
	mnode_t *nodes;
	f32 (*facebounds)[6]; // by node, of the faces on it and below
	s32 numtexinfo;
	mtexinfo_t *texinfo;
	s32 numsurfaces;
	msurface_t *surfaces;
	s32 numsurfedges;
	s32 *surfedges;
	s32 numclipnodes;
	msurface_t **marksurfaces;
	hull_t hulls[MAX_MAP_HULLS];
	s32 numtextures;
	texture_t **textures;
	u8 *visdata;
	mleaf_t **visorphans; // pairs: solid leaf no PVS has, leaf touching it
	s32 numvisorphans;
	mleaf_t **vislinks; // pairs of leaves vis kept apart across one
	s32 numvislinks;
	u8 *lightdata;
	c8 *entities;
	bool viswarn; // for Mod_DecompressVis()
	s32 bspversion;
	s32 contentstransparent; //spike -- added this so we can disable glitchy
				 //wateralpha where its not supported.
	bool haslitwater;
	bool haslit; // coloured lightmaps, a .lit file or Quake 64 lighting
	cache_user_t cache;//extra model data, only access through Mod_Extradata
} model_t;

typedef struct espan_s {                                           // r_shared.h
	s64 u;
	s32 v, count;
	struct espan_s *pnext;
} espan_t;
typedef struct surf_s {
	struct surf_s *next; // active surface stack in r_edge.c
	struct surf_s *prev; // used in r_edge.c for active surf stack
	struct espan_s *spans; // pointer to linked list of spans to draw
	s32 key; // sorting key (BSP order)
	s64 last_u; // set during tracing
	s32 spanstate; // 0 = not in span
		       // 1 = in span
		       // -1 = in inverted span (end before start)
	s32 flags; // currentface flags
	void *data; // associated data like msurface_t
	entity_t *entity;
	f32 nearzi; // nearest 1/z on surface, for mipmapping
	bool insubmodel;
	bool cross; // may cross faces of another brush entity, R_NextCross
	f32 d_ziorigin, d_zistepu, d_zistepv;
} surf_t;
typedef struct edge_s {
	s64 u;
	s64 u_step;
	struct edge_s *prev, *next;
	medge_t *owner;
	u32 surfs[2]; // u16 wrapped on maps with over 64k surfs in view
	s32 vlast; // last scanline this edge is active on
	f32 nearzi;
	u8 rev; // reverse edge, used for detecting cache conflicts
	s32 vstart; // first scanline
} edge_t;

typedef struct {                                                    // d_iface.h
	f32 u, v;
	f32 zi;
} emitpoint_t;
typedef enum {
	pt_static, pt_grav, pt_slowgrav, pt_fire,
	pt_explode, pt_explode2, pt_blob, pt_blob2, pt_oneframe
} ptype_t;
typedef struct particle_s {
	// driver-usable fields
	vec3_t org;
	f32 color;
	// drivers never touch the following fields
	struct particle_s *next;
	vec3_t vel;
	f32 ramp;
	f32 die;
	ptype_t type;
} particle_t;
typedef struct finalvert_s {
	s32 v[6]; // u, v, s, t, l, 1/z
	s32 flags;
} finalvert_t;
typedef struct {
	void *pskin;
	s32 skinwidth;
	s32 skinheight;
	mtriangle_t *ptriangles;
	finalvert_t *pfinalverts;
	s32 numtriangles;
	s32 drawtype;
	s32 seamfixupX16;
	const u8 *pskinmask;
} affinetridesc_t;
typedef struct {
	s32 nump;
	emitpoint_t *pverts; // there's room for an extra element at [nump],
	// if the driver wants to duplicate element [0] at element [nump] to
	// avoid dealing with wrapping
	mspriteframe_t *pspriteframe;
	vec3_t vup, vright, vpn; // in worldspace
	f32 nearzi;
	f32 scale; // the entity's
} spritedesc_t;
typedef struct {
	u8 *surfdat; // destination for generated surface
	s32 rowbytes; // destination logical width in bytes
	msurface_t *surf; // description for surface to generate
	s32 lightadj[MAXLIGHTMAPS];
	// adjust for lightmap levels for dynamic lighting
	texture_t *texture; // corrected for animating textures
	s32 surfmip; // mipmapped ratio of surface texels / world pixels
	s32 surfwidth; // in mipmapped texels
	s32 surfheight; // in mipmapped texels
} drawsurf_t;

typedef enum {key_game, key_console, key_message, key_menu} keydest_t; // keys.h
typedef struct { c8 *name; s32 keynum; } keyname_t;

#ifndef SDL_PLATFORM_WINDOWS                                        // net_sys.h
typedef s32 sys_socket_t;
#else
typedef u_long in_addr_t;
typedef SOCKET sys_socket_t;
#endif

struct qsockaddr {                                                 // net_defs.h
	s16 qsa_family;
	u8 qsa_data[14];
};
typedef struct qsocket_s {
	struct qsocket_s *next;
	f64 connecttime;
	f64 lastMessageTime;
	f64 lastSendTime;
	bool disconnected;
	bool canSend;
	bool sendNext;
	s32 driver;
	s32 landriver;
	sys_socket_t socket;
	void *driverdata;
	u32 ackSequence;
	u32 sendSequence;
	u32 unreliableSendSequence;
	s32 sendMessageLength;
	u8 sendMessage [NET_MAXMESSAGE];
	u32 receiveSequence;
	u32 unreliableReceiveSequence;
	s32 receiveMessageLength;
	u8 receiveMessage [NET_MAXMESSAGE];
	struct qsockaddr addr;
	c8 address[NET_NAMELEN];
} qsocket_t;
typedef struct {
	bool initialized;
	sys_socket_t controlSock;
	sys_socket_t (*Init) ();
	void (*Shutdown) ();
	void (*Listen) (bool state);
	sys_socket_t (*Open_Socket) (s32 port);
	s32 (*Close_Socket) (sys_socket_t socketid);
	s32 (*Connect) (sys_socket_t socketid, struct qsockaddr *addr);
	sys_socket_t (*CheckNewConnections) ();
	s32 (*Read) (sys_socket_t socketid, u8 *buf, s32 len,
			struct qsockaddr *addr);
	s32 (*Write) (sys_socket_t socketid, u8 *buf, s32 len,
			struct qsockaddr *addr);
	s32 (*Broadcast) (sys_socket_t socketid, u8 *buf, s32 len);
	const c8 * (*AddrToString) (struct qsockaddr *addr);
	s32 (*GetSocketAddr) (sys_socket_t socketid, struct qsockaddr *addr);
	s32 (*GetNameFromAddr) (struct qsockaddr *addr, c8 *name);
	s32 (*GetAddrFromName) (const c8 *name, struct qsockaddr *addr);
	s32 (*AddrCompare) (struct qsockaddr *addr1, struct qsockaddr *addr2);
	s32 (*GetSocketPort) (struct qsockaddr *addr);
	s32 (*SetSocketPort) (struct qsockaddr *addr, s32 port);
} net_landriver_t;
typedef struct {
	bool initialized;
	s32 (*Init) ();
	void (*Listen) (bool state);
	void (*SearchForHosts) (bool xmit);
	qsocket_t *(*Connect) (const c8 *host);
	qsocket_t *(*CheckNewConnections) ();
	s32 (*QGetMessage) (qsocket_t *sock);
	s32 (*QSendMessage) (qsocket_t *sock, sizebuf_t *data);
	s32 (*SendUnreliableMessage) (qsocket_t *sock, sizebuf_t *data);
	bool (*CanSendMessage) (qsocket_t *sock);
	void (*Close) (qsocket_t *sock);
	void (*Shutdown) ();
} net_driver_t;
typedef struct {
	c8 name[16];
	c8 map[16];
	c8 cname[32];
	s32 users;
	s32 maxusers;
	s32 driver;
	s32 ldriver;
	struct qsockaddr addr;
} hostcache_t;
typedef struct _PollProcedure {
	struct _PollProcedure *next;
	f64 nextTime;
	void (*procedure)(void *);
	void *arg;
} PollProcedure;

typedef enum hudstyle_t {                                            // screen.h
	HUD_CLASSIC,
	HUD_MODERN_CENTERAMMO, // Modern 1
	HUD_MODERN_SIDEAMMO, // Modern 2
	HUD_QUAKEWORLD,
	HUD_COUNT,
} hudstyle_t;

typedef struct {                                                        // wad.h
	s32 width, height;
	u8 data[]; // variably sized
} qpic_t;

typedef struct surfcache_s {                                        // d_local.h
	struct surfcache_s *next;
	struct surfcache_s **owner; // NULL is an empty chunk of memory
	s32 lightadj[MAXLIGHTMAPS]; // checked for strobe flush
	u32 dlight : 1; // built with dynamic lights
	u32 frame : 31; // the last frame it was drawn from, with r_threads
	s32 size; // including header
	unsigned width;
	unsigned height; // DEBUG only needed for debug
	struct texture_s *texture; // checked for animating textures
	u8 data[4]; // width*height elements
} surfcache_t;
typedef struct sspan_s {
	s32 u, v, count;
} sspan_t;
typedef void (*rcmdfn_t)(void *arg); // a command for the render threads
typedef struct { u32 surf; espan_t *spans; } scanrec_t; // see R_ScanBand
typedef struct { // D_RecordBandJob
	s32 band, n;
	const scanrec_t *recs;
} drecjob_t;
typedef struct { // the span gradients and texture block, see D_SaveGradients
	f32 sdivzstepu, tdivzstepu, zistepu;
	f32 sdivzstepv, tdivzstepv, zistepv;
	f32 sdivzorigin, tdivzorigin, ziorigin;
	s64 sadjust, tadjust;
	s32 bbextents, bbextentt;
	u8 *cacheblock;
	s32 cachewidth, cacheheight;
} dgrad_t;
typedef struct { // the light rows of lit water, see D_TurbSetLight
	const u8 *base;
	s32 width; // in texels
	s32 mip;
	s32 soff, toff; // turb coords minus these = lightmap coords, 16.16
	s32 smax, tmax;
	s32 mode;
} turblight_t;
typedef struct { // a translucent span's fog, see R_FogUnder
	const u8 *level; // fog amount by the top bits of a float z
	const u32 *pair; // fog_pair
	const u8 *bay; // the row's Bayer thresholds
	const f32 *cos; // fog_cos from screen column x on, NULL for planar
	s32 x; // the span's first column
} fogrow_t;
typedef struct { // what Turbulent draws with, see D_TurbSetup
	turblight_t light;
	f32 opacity;
	bool trans; // the alpha pass's, drawn over what's there
	s32 func;
	s32 *turb;
	u8 *pbase;
} turbstate_t;

typedef s32 func_t;                                                 // pr_comp.h
typedef s32 string_t;
typedef enum {
	ev_bad = -1, ev_void = 0, ev_string, ev_float,
	ev_vector, ev_entity, ev_field, ev_function,
	ev_pointer, ev_ext_integer
} etype_t;
enum { OP_DONE, OP_MUL_F, OP_MUL_V, OP_MUL_FV, OP_MUL_VF,
	OP_DIV_F, OP_ADD_F, OP_ADD_V, OP_SUB_F, OP_SUB_V,
	OP_EQ_F, OP_EQ_V, OP_EQ_S, OP_EQ_E, OP_EQ_FNC,
	OP_NE_F, OP_NE_V, OP_NE_S, OP_NE_E, OP_NE_FNC,
	OP_LE, OP_GE, OP_LT, OP_GT,
	OP_LOAD_F, OP_LOAD_V, OP_LOAD_S,
	OP_LOAD_ENT, OP_LOAD_FLD, OP_LOAD_FNC,
	OP_ADDRESS,
	OP_STORE_F, OP_STORE_V, OP_STORE_S,
	OP_STORE_ENT, OP_STORE_FLD, OP_STORE_FNC,
	OP_STOREP_F, OP_STOREP_V, OP_STOREP_S,
	OP_STOREP_ENT, OP_STOREP_FLD, OP_STOREP_FNC,
	OP_RETURN, OP_NOT_F, OP_NOT_V, OP_NOT_S, OP_NOT_ENT,
	OP_NOT_FNC, OP_IF, OP_IFNOT,
	OP_CALL0, OP_CALL1, OP_CALL2, OP_CALL3, OP_CALL4,
	OP_CALL5, OP_CALL6, OP_CALL7, OP_CALL8,
	OP_STATE, OP_GOTO, OP_AND, OP_OR,
	OP_BITAND, OP_BITOR
};
typedef struct statement_s {
	u16 op;
	s16 a, b, c;
} dstatement_t;
typedef struct {
	u16 type;
	u16 ofs;
	s32 s_name;
} ddef_t;
typedef struct {
	s32 first_statement; // negative numbers are builtins
	s32 parm_start;
	s32 locals; // total ints of parms + locals
	u32 profile; // runtime, wraps in a long game
	s32 s_name;
	s32 s_file; // source file defined in
	s32 numparms;
	u8 parm_size[MAX_PARMS];
} dfunction_t;
typedef struct {
	s32 version;
	s32 crc; // check of header file
	s32 ofs_statements;
	s32 numstatements; // statement 0 is an error
	s32 ofs_globaldefs;
	s32 numglobaldefs;
	s32 ofs_fielddefs;
	s32 numfielddefs;
	s32 ofs_functions;
	s32 numfunctions; // function 0 is an empty
	s32 ofs_strings;
	s32 numstrings; // first string is a null string
	s32 ofs_globals;
	s32 numglobals;
	s32 entityfields;
} dprograms_t;

typedef struct {                                                   // progdefs.h
	s32 pad[28];
	s32 self;
	s32 other;
	s32 world;
	f32 time;
	f32 frametime;
	f32 force_retouch;
	string_t mapname;
	f32 deathmatch;
	f32 coop;
	f32 teamplay;
	f32 serverflags;
	f32 total_secrets;
	f32 total_monsters;
	f32 found_secrets;
	f32 killed_monsters;
	f32 parm1;
	f32 parm2;
	f32 parm3;
	f32 parm4;
	f32 parm5;
	f32 parm6;
	f32 parm7;
	f32 parm8;
	f32 parm9;
	f32 parm10;
	f32 parm11;
	f32 parm12;
	f32 parm13;
	f32 parm14;
	f32 parm15;
	f32 parm16;
	vec3_t v_forward;
	vec3_t v_up;
	vec3_t v_right;
	f32 trace_allsolid;
	f32 trace_startsolid;
	f32 trace_fraction;
	vec3_t trace_endpos;
	vec3_t trace_plane_normal;
	f32 trace_plane_dist;
	s32 trace_ent;
	f32 trace_inopen;
	f32 trace_inwater;
	s32 msg_entity;
	func_t main;
	func_t StartFrame;
	func_t PlayerPreThink;
	func_t PlayerPostThink;
	func_t ClientKill;
	func_t ClientConnect;
	func_t PutClientInServer;
	func_t ClientDisconnect;
	func_t SetNewParms;
	func_t SetChangeParms;
} globalvars_t;
typedef struct {
	f32 modelindex;
	vec3_t absmin;
	vec3_t absmax;
	f32 ltime;
	f32 movetype;
	f32 solid;
	vec3_t origin;
	vec3_t oldorigin;
	vec3_t velocity;
	vec3_t angles;
	vec3_t avelocity;
	vec3_t punchangle;
	string_t classname;
	string_t model;
	f32 frame;
	f32 skin;
	f32 effects;
	vec3_t mins;
	vec3_t maxs;
	vec3_t size;
	func_t touch;
	func_t use;
	func_t think;
	func_t blocked;
	f32 nextthink;
	s32 groundentity;
	f32 health;
	f32 frags;
	f32 weapon;
	string_t weaponmodel;
	f32 weaponframe;
	f32 currentammo;
	f32 ammo_shells;
	f32 ammo_nails;
	f32 ammo_rockets;
	f32 ammo_cells;
	f32 items;
	f32 takedamage;
	s32 chain;
	f32 deadflag;
	vec3_t view_ofs;
	f32 button0;
	f32 button1;
	f32 button2;
	f32 impulse;
	f32 fixangle;
	vec3_t v_angle;
	f32 idealpitch;
	string_t netname;
	s32 enemy;
	f32 flags;
	f32 colormap;
	f32 team;
	f32 max_health;
	f32 teleport_time;
	f32 armortype;
	f32 armorvalue;
	f32 waterlevel;
	f32 watertype;
	f32 ideal_yaw;
	f32 yaw_speed;
	s32 aiment;
	s32 goalentity;
	f32 spawnflags;
	string_t target;
	string_t targetname;
	f32 dmg_take;
	f32 dmg_save;
	s32 dmg_inflictor;
	s32 owner;
	vec3_t movedir;
	string_t message;
	f32 sounds;
	string_t noise;
	string_t noise1;
	string_t noise2;
	string_t noise3;
} entvars_t;

typedef union eval_s {                                                // progs.h
	string_t string;
	f32 _float;
	f32 vector[3];
	func_t function;
	s32 _int;
	s32 edict;
} eval_t;
typedef struct edict_s {
	bool free;
	link_t freechain;
	link_t area;
	s32 num_leafs;
	s32 leafnums[MAX_ENT_LEAFS];
	entity_state_t baseline;
	u8 alpha;
	u8 scale;
	bool sendinterval;
	f32 oldframe;
	f32 oldthinktime;
	f32 freetime;
	entvars_t v;
} edict_t;
typedef void (*builtin_t) ();

typedef struct {                                                      // world.h
	vec3_t normal;
	f32 dist;
} plane_t;
typedef struct {
	bool allsolid; // if 1, plane is not valid
	bool startsolid; // if 1, the initial point was in a solid area
	bool inopen, inwater;
	f32 fraction; // time completed, 1.0 = didn't hit anything
	vec3_t endpos; // final position
	plane_t plane; // surface normal at impact
	edict_t *ent; // entity the surface is on
} trace_t;

typedef void (*xcommand_t) ();                                          // cmd.h
typedef enum
{
	src_client,     // came in over a net connection as a clc_stringcmd
			// host_client will be valid during this state.
	src_command,    // from the command buffer
	src_server      // from a svc_stufftext
} cmd_source_t;
typedef struct cmd_function_s {
	struct cmd_function_s *next;
	c8 *name;
	xcommand_t function;
	cmd_source_t srctype;
} cmd_function_t;

typedef struct { s32 left; s32 right; } portable_samplepair_t;      // q_sound.h
typedef struct sfx_s { c8 name[MAX_QPATH]; cache_user_t cache; } sfx_t;
typedef struct {
	s32 length;
	s32 loopstart;
	s32 speed;
	s32 width;
	s32 stereo;
	u8 data[1]; /* variable sized */
} sfxcache_t;
typedef struct {
	s32 channels;
	s32 samples; /* mono samples in buffer */
	s32 submission_chunk; /* don't mix less than this # */
	s32 samplepos; /* in mono samples */
	s32 samplebits;
	s32 signed8; /* device opened for S8 format? (e.g. Amiga AHI) */
	s32 speed;
	u8 *buffer;
} dma_t;
typedef struct {
	sfx_t *sfx; /* sfx number */
	s32 leftvol; /* 0-255 volume */
	s32 rightvol; /* 0-255 volume */
	s32 end; /* end time in global paintsamples */
	s32 pos; /* sample position in sfx */
	s32 entnum; /* to allow overriding a specific sound */
	s32 entchannel;
	vec3_t origin; /* origin of sound effect */
	vec_t dist_mult; /* distance multiplier (attenuation/clipK) */
	s32 master_vol; /* 0-255 master volume */
} channel_t;

struct pr_extfuncs_s {                                             // pr_edict.c
#define QCEXTFUNCS_SV \
QCEXTFUNC(SV_ParseClientCommand, "void(string cmd)") \

#define QCEXTFUNCS_CS \
QCEXTFUNC(CSQC_Init, \
	"void(float apilevel, string enginename, float engineversion)") \
QCEXTFUNC(CSQC_Shutdown, "void()") \
QCEXTFUNC(CSQC_DrawHud, "void(vector virtsize, float showscores)") \
QCEXTFUNC(CSQC_DrawScores, "void(vector virtsize, float showscores)") \

#define QCEXTFUNC(n,t) func_t n;
	QCEXTFUNCS_SV
		QCEXTFUNCS_CS
#undef QCEXTFUNC
};
struct pr_extglobals_s {
#define QCEXTGLOBALS_CSQC \
	QCEXTGLOBAL_FLOAT(cltime)\
	QCEXTGLOBAL_FLOAT(clframetime)\
	QCEXTGLOBAL_FLOAT(maxclients)\
	QCEXTGLOBAL_FLOAT(intermission)\
	QCEXTGLOBAL_FLOAT(intermission_time)\
	QCEXTGLOBAL_FLOAT(player_localnum)\
	QCEXTGLOBAL_FLOAT(player_localentnum)\
//end
#define QCEXTGLOBAL_FLOAT(n) f32 *n;
	QCEXTGLOBALS_CSQC
#undef QCEXTGLOBAL_FLOAT
};
//various fields that might be wanted by the engine. -1 == invalid
struct pr_extfields_s {
#define QCEXTFIELDS_ALL \
	/*renderscene means we need a number of fields here*/ \
	QCEXTFIELD(alpha, ".float") \
	//end of list

#define QCEXTFIELD(n,t) s32 n;
	QCEXTFIELDS_ALL
#undef QCEXTFIELD
};

#define QCEXTENSIONS_ALL \
	QCEXTENSION(FRIK_FILE) \
	QCEXTENSION(FTE_STRINGS) \
	QCEXTENSION(FTE_QC_CHECKCOMMAND) \
	QCEXTENSION(DP_QC_ETOS) \
	QCEXTENSION(DP_QC_MINMAXBOUND) \
	QCEXTENSION(DP_QC_SINCOSSQRTPOW) \
	QCEXTENSION(DP_QC_ASINACOSATANATAN2TAN) \
	QCEXTENSION(DP_QC_VECTORVECTORS) \
	QCEXTENSION(DP_QC_STRING_CASE_FUNCTIONS) \
	QCEXTENSION(DP_QC_SPRINTF) \
	QCEXTENSION(DP_QC_TOKENIZE_CONSOLE) \
	QCEXTENSION(DP_QC_STRFTIME) \
	QCEXTENSION(KRIMZON_SV_PARSECLIENTCOMMAND) \

typedef enum {
	STD_QC,
#define QCEXTENSION(name) name,
	QCEXTENSIONS_ALL
#undef QCEXTENSION
	QCEXT_COUNT,
} qcextension_t;

typedef struct prhashtable_s {
	s32 capacity;
	const c8 **strings;
	s32 *indices;
} prhashtable_t;

typedef struct { s32 s; dfunction_t *f; } prstack_t;                // pr_exec.c
typedef struct qcvm_s
{
	dprograms_t *progs;
	dfunction_t *functions;
	dstatement_t *statements;
	f32 *globals; // same as pr_global_struct
	ddef_t *fielddefs; //yay reflection.
	s32 edict_size; // in bytes
	// only enable 2021 rerelease quad/penta dlights when applicable
	s32 effects_mask;
	builtin_t builtins[MAX_BUILTINS];
	s32 numbuiltins;
	s32 argc;
	bool trace;
	dfunction_t *xfunction;
	s32 xstatement;
	u16 crc;
	struct pr_extfuncs_s extfuncs;
	struct pr_extglobals_s extglobals;
	struct pr_extfields_s extfields;
	bool alphafield; // alpha is the progs' own field, not merged in
	qcextension_t builtin_ext[MAX_BUILTINS];
	u32 warned_builtin[2][(MAX_BUILTINS + 31) / 32];
	u32 checked_ext[(QCEXT_COUNT + 31) / 32];
	u32 advertised_ext[(QCEXT_COUNT + 31) / 32];
	c8 *strings; //was static inside pr_edict
	s32 stringssize;
	const c8 **knownstrings;
	s32 maxknownstrings;
	s32 numknownstrings;
	const c8 **firstfreeknownstring; // free list (singly linked)
	u8 *knownzone;
	size_t knownzonesize;
	ddef_t *globaldefs;
	prhashtable_t ht_fields;
	prhashtable_t ht_functions;
	prhashtable_t ht_globals;
//originally defined in pr_exec, but moved into the switchable qcvm struct
	prstack_t stack[MAX_STACK_DEPTH];
	s32 depth;
	s32 localstack[LOCALSTACK_SIZE];
	s32 localstack_used;
	//originally part of the sv_state_t struct
	f64 time;
	s32 num_edicts;
	s32 max_edicts;
	link_t free_edicts; // linked list of free edicts
	edict_t *edicts; //can NOT be array indexed, because edict_t is variable
			 //sized, but can be used to reference the world ent
	s32 numentityfields;
	s32 *entityfieldofs;
	ddef_t **entityfields;
	s32 *functionsizes; // number of statements in each function
	s32 maxfieldofs;
	s32 *ofstofield; // index of field at offset, or -1
	s32 maxglobalofs;
	s32 *ofstoglobal; // index of global at offset, or -1
} qcvm_t;

typedef struct {                                                     // client.h
	s32 length;
	c8 map[MAX_STYLESTRING];
	c8 average, peak; // for r_flatlightstyles 1 and 2 -- johnfitz
} lightstyle_t;
typedef struct {
	c8 name[MAX_SCOREBOARDNAME];
	f32 entertime;
	s32 frags;
	s32 colors; // two 4 bit fields
	u8 translations[VID_GRADES*256];
} scoreboard_t;
typedef struct {
	s32 destcolor[3];
	f32 percent; // 0-256, fractional so slow fades survive high framerates
} cshift_t;
typedef struct {
	vec3_t origin;
	f32 radius;
	f32 die; // stop lighting after this time
	f32 decay; // drop this each second
	f32 minlight; // don't add when contributing less
	s32 key;
	vec3_t color; //johnfitz -- lit support via lordhavoc
} dlight_t;
typedef struct {
	s32 entity;
	struct model_s *model;
	f32 endtime;
	vec3_t start, end;
} beam_t;
typedef enum {
	ca_dedicated, // dedicated server with no ability to start a client
	ca_disconnected, // full screen console with no connection
	ca_connected // valid netcon, talking to a server
} cactive_t;
typedef struct {
	cactive_t state; // personalization data sent to server
	c8 spawnparms[MAX_MAPSTRING]; // to restart a level
	s32 demonum; // -1 = don't play demos
	c8 demos[MAX_DEMOS][MAX_DEMONAME];
	bool demorecording;
	bool demoplayback;
	bool timedemo;
	s32 forcetrack; // -1 = use normal cd track
	FILE *demofile;
	s32 td_lastframe; // to meter out one message a frame
	s32 td_startframe; // host_framecount at start
	f32 td_starttime; // realtime at second frame of timedemo
	s32 signon; // 0 to SIGNONS
	s32 usedentities; // cl_entities past these are still all zero
	struct qsocket_s *netcon;
	sizebuf_t message; // writing buffer to send to server
	s32 sellscreen;
} client_static_t;
typedef struct {
	s32 movemessages;
	usercmd_t cmd; // last command sent to the server
	usercmd_t pendingcmd;
	s32 stats[MAX_CL_STATS]; // health, etc
	f32 statsf[MAX_CL_STATS];
	c8 *statss[MAX_CL_STATS];
	s32 items; // inventory bit flags
	f32 item_gettime[32]; // cl.time of aquiring item, for blinking
	f32 faceanimtime; // use anim frame if cl.time < this
	cshift_t cshifts[NUM_CSHIFTS]; // color shifts for damage, powerups
	vec3_t mviewangles[2];
	vec3_t viewangles;
	vec3_t mvelocity[2];
	vec3_t velocity; // lerped between mvelocity[0] and [1]
	vec3_t punchangle; // temporary offset
	f64 punchtime;
	f32 idealpitch;
	f32 pitchvel;
	bool nodrift;
	f32 driftmove;
	f64 laststop;
	f32 viewheight;
	f32 zoom; // 0 at fov, 1 at zoom_fov
	f32 zoomdir; // 1 zooming in, -1 out, 0 still
	f32 turn; // degrees still to go for the turn command
	f32 turntime; // and the seconds left for them
	bool paused; // send over by server
	bool onground;
	bool fixangle; // svc_setangle since the last svc_time
	s32 intermission; // don't change view angle, full screen, etc
	s32 completed_time; // latched at intermission start
	f64 mtime[2]; // the timestamp of last two messages
	f64 time;
	f64 oldtime;
	f32 last_received_message;
	struct model_s *model_precache[MAX_MODELS];
	struct sfx_s *sound_precache[MAX_SOUNDS];
	c8 mapname[128];
	c8 levelname[128];
	s32 viewentity; // cl_entitites[cl.viewentity] = player
	s32 maxclients;
	s32 gametype;
	struct model_s *worldmodel; // cl_entitites[0].model
	struct efrag_s *free_efrags;
	s32 num_efrags;
	s32 num_entities; // held in cl_entities array
	s32 num_statics; // held in cl_staticentities array
	entity_t viewent; // the gun model
	s32 cdtrack; // cd audio
	scoreboard_t *scores; // [cl.maxclients]
	unsigned protocol; //johnfitz
	unsigned protocolflags;
	bool sendprespawn;
	c8 stuffcmdbuf[1024];
	qcvm_t qcvm; //for csqc.
} client_state_t;
typedef struct {
	s32 down[2]; // key nums holding it down
	s32 state; // low bit is down state
} kbutton_t;
typedef struct builtindef_s {
	const c8 *name;
	builtin_t ssqcfunc;
	builtin_t csqcfunc;
	s32 number;
	qcextension_t ext;
} builtindef_t;

typedef struct {                                                     // client.h
	s32 maxclients;
	s32 maxclientslimit;
	struct client_s *clients; // [maxclients]
	s32 serverflags; // episode completion information
	bool changelevel_issued; // cleared when at SV_SpawnServer
} server_static_t;
typedef enum {ss_loading, ss_active} server_state_t;
typedef struct {
	bool active; // 0 if only a net client
	bool paused;
	bool loadgame; // handle connections specially
	bool nomonsters; // server started with 'nomonsters' cvar active
	s32 lastcheck; // used by PF_checkclient
	f64 lastchecktime;
	qcvm_t qcvm; // Spike: entire qcvm state
	c8 name[64]; // map name
	c8 modelname[64]; // maps/<name>.bsp, for model_precache[0]
	struct model_s *worldmodel;
	const c8 *model_precache[MAX_MODELS]; // NULL terminated
	struct model_s *models[MAX_MODELS];
	const c8 *sound_precache[MAX_SOUNDS]; // NULL terminated
	const c8 *lightstyles[MAX_LIGHTSTYLES];
	server_state_t state; // some actions are only valid during load
	sizebuf_t datagram;
	u8 datagram_buf[MAX_DATAGRAM];
	s32 datagram_cuts[MAX_DATAGRAM / 16]; // where sounds and particles
	s32 num_datagram_cuts; // end: the datagram can be cut there, between
		// whole messages, for a client without room for all of it
	sizebuf_t reliable_datagram;
	u8 reliable_datagram_buf[MAX_DATAGRAM];
	sizebuf_t *signon;
	s32 num_signon_buffers;
	sizebuf_t *signon_buffers[MAX_SIGNON_BUFFERS];
	unsigned protocol; //johnfitz
	unsigned protocolflags;
	struct svcustomstat_s {
		s32 idx;
		s32 type;
		s32 fld;
		eval_t *ptr;
	} customstats[MAX_CL_STATS*2];  //strings or numeric...
	size_t numcustomstats;
	c8 lastsave[MAX_OSPATH];
	bool autoloading;
	struct {
		f32 secret_boost;
		f32 prev_health;
		s32 prev_secrets;
		f64 time; // last autosave time
		f64 hurt_time; // last time the player was hurt
		f64 shoot_time; // last time the player attacked
		f64 cheat; // time spent with cheats active since last autosave
	} autosave;
} server_t;
enum sendsignon_e {
	PRESPAWN_DONE,
	PRESPAWN_FLUSH=1,
	PRESPAWN_SIGNONBUFS,
	PRESPAWN_SIGNONMSG,
};
typedef struct client_s {
	bool active; // 0 = client is free
	bool spawned; // 0 = don't send datagrams
	enum sendsignon_e sendsignon; // only valid before spawned
	s32 signonidx;
	s32 signon; // the last svc_signonnum sent on this level
	f64 last_message; // reliable messages must be sent periodically
	struct qsocket_s *netconnection; // communications handle
	usercmd_t cmd; // movement
	sizebuf_t message;
	u8 msgbuf[MAX_MSGLEN];
	edict_t *edict; // EDICT_NUM(clientnum+1)
	c8 name[32]; // for printing to other people
	s32 colors;
	f32 ping_times[NUM_PING_TIMES];
	s32 num_pings; // ping_times[num_pings%NUM_PING_TIMES]
	f32 spawn_parms[NUM_SPAWN_PARMS];
	s32 old_frags;
	s32 weaponmodel; // last one held alive, resurrect gives it back
	s32 oldstats_i[MAX_CL_STATS]; //previous values of stats.
	f32 oldstats_f[MAX_CL_STATS]; //if these differ from the current values,
	c8 *oldstats_s[MAX_CL_STATS]; //reflag resendstats.
} client_t;

typedef struct {                                                       // zone.c
	s32 sentinel;
	s32 size; // including sizeof(hunk_t), -1 = not allocated
	c8 name[HUNKNAME_LEN];
} hunk_t;
#endif
