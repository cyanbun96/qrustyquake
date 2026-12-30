#include "quakedef.h"
u8 color_mix_lut[256][256][FOG_LUT_LEVELS];                          // rgbtoi.c
s32 fog_lut_built = 0;
u8 lit_lut[LIT_LUT_RES][LIT_LUT_RES][LIT_LUT_RES];
u8 lit_lut_initialized = 0;
s32 lit_chan[3][256];
u8 *lit_chan_pal;
f32 fog_density;                                                      // d_fog.c
u32 oldmodes[NUM_OLDMODES * 2] = {                                  // vid_sdl.c
	320, 240,       640, 480,       800, 600,
	320, 200,       320, 240,       640, 350,
	640, 400,       640, 480,       800, 600 };
SDL_FRect destRect;
SDL_Window *window;
// scrbuffs[0] = screen; 1 = screentop; 2 = screenui; 3 = screensbar;
SDL_Surface *screen; // custom world palette, not scaled
SDL_Surface *screentop; // default palette, not scaled
SDL_Surface *screenui; // custom ui palette, scaled
SDL_Surface *screensbar; // custom ui palette, scaled
SDL_Surface *scrbuffs[4]; // contains the above four
c8 modelist[NUM_OLDMODES][8]; // "320x240" etc. for menus
u32 SDLWindowFlags;
u32 uiscale;
u32 vimmode;
s32 vid_modenum;
s32 vid_testingmode;
s32 vid_realmode;
f64 vid_testendtime;
viddef_t vid; // global video state
s32 fadescreen;
u64 d_pzbuffer_size;
c8 scrshot_name[MAX_OSPATH*2];
u8 r_foundtranswater, r_alphapass;                                   // r_main.c
s32 r_outofsurfaces;
s32 r_needsurfs, r_neededges;
Q_TLS s32 r_coarse_rejected;
bool r_coarse_active; // set once per frame, see R_CoarseOcclusionBeginFrame
Q_TLS f32 winquake_surface_liquid_alpha; // set by R_SurfaceInPass
bool r_dowarp, r_dowarpold, r_viewchanged;
mvertex_t *r_pcurrentvertbase;
s32 c_surf;
s32 r_maxsurfsseen, r_maxedgesseen;
s32 r_clipflags;
u8 *r_warpbuffer;
vec3_t vup, base_vup; // view origin
vec3_t vpn, base_vpn;
vec3_t vright, base_vright;
vec3_t r_origin;
refdef_t r_refdef; // screen size info
f32 xcenter, ycenter;
f32 xscale, yscale;
f32 xscaleinv, yscaleinv;
f32 xscaleshrink, yscaleshrink;
f32 aliasxscale, aliasyscale, aliasxcenter, aliasycenter;
s32 screenwidth;
f32 pixelAspect;
mplane_t screenedge[4];
s64 r_visframecount; // refresh flags
s64 r_framecount = 1; // so frame counts initialized to 0 don't match
Q_TLS s32 r_polycount;
s32 r_drawnpolycount;
s32 frustum_indexes[4][6];
mleaf_t *r_viewleaf, *r_oldviewleaf;
texture_t *r_notexture_mip;
f32 r_aliastransition, r_resfudge;
s32 d_lightstylevalue[256]; // 8.8 fraction of base light value
f64 d_times[15];
s32 colored_aliaslight;
s32 alias_tint[3];
s32 r_numdebuglines = 0; // r_showtris
s32 r_numdebugpoints = 0;
bool coccl_enable = 0;
bool r_bmodel_occ_active = 0;
bool r_ent_occ_active = 0;
bool r_bmodel_occ_faces = 0;
bool r_bcross;
u8 r_crossrow[MAXHEIGHT];
s32 r_bmodels_occluded;
s32 r_bmodel_faces_occluded;
Q_TLS s32 r_nodes_occluded;
s32 r_worldpass;
vec3_t v_punchangles[2];
Q_TLS f32 d_sdivzstepu, d_tdivzstepu, d_zistepu;                     // d_vars.c
Q_TLS f32 d_sdivzstepv, d_tdivzstepv, d_zistepv;
Q_TLS f32 d_sdivzorigin, d_tdivzorigin, d_ziorigin;
Q_TLS s64 sadjust, tadjust;
Q_TLS s32 bbextents, bbextentt;
Q_TLS u8 *cacheblock;
Q_TLS s32 cachewidth, cacheheight;
u8 *d_viewbuffer;
s32 *d_pzbuffer;
u32 d_zwidth;
kbutton_t in_mlook, in_strafe, in_attack;                         // cl_input.c
s32 jaxis_move_x = 0;                                                // in_sdl.c
s32 jaxis_move_y = 0;
s32 jaxis_look_x = 0;
s32 jaxis_look_y = 0;
s32 jaxis_trig_1 = -32768;
s32 jaxis_trig_2 = -32768;
edict_t *sv_player;                                                 // sv_user.c
f32 *angles;
f32 *origin;
f32 *velocity;
bool onground;
usercmd_t cmd;
client_static_t cls;                                                // cl_main.c
client_state_t cl;
entity_t cl_entities[MAX_EDICTS];
lightstyle_t cl_lightstyle[MAX_LIGHTSTYLES];
dlight_t cl_dlights[MAX_DLIGHTS];
s32 cl_numvisedicts;
entity_t *cl_visedicts[MAX_VISEDICTS];
entity_t cl_temp_entities[MAX_TEMP_ENTITIES];                       // cl_tent.c
beam_t cl_beams[MAX_BEAMS];
s32 safemode;                                                        // common.c
c8 com_token[2048];
s32 com_argc;
c8 **com_argv;
bool standard_quake = 1, rogue, hipnotic;
s32 msg_readcount;
bool msg_badread;
s32 com_filesize;
c8 com_gamedir[MAX_OSPATH];
c8 com_basedir[MAX_OSPATH];
bool con_forcedup; // because no entities to refresh                // console.c
s32 con_totallines; // total lines in console scrollback
s32 con_backscroll; // lines up from bottom to display
bool con_initialized;
s32 con_notifylines; // scan lines to clear for notify lines
s32 con_current; // where next message will be printed
c8 *con_text = 0;
s32 con_linewidth;
surfcache_t *d_initial_rover;                                        // d_init.c
bool d_roverwrapped;
s32 d_minmip;
f32 d_scalemip[NUM_MIPS - 1];
s32 d_pix_min, d_pix_max, d_pix_shift;                             // d_modech.c
s32 d_vrectx, d_vrecty;
s32 d_scantable[MAXHEIGHT];
s32 *zspantable[MAXHEIGHT];
u32 sb_updates; // if >= vid.numpages, no update needed                // sbar.c
s32 sb_lines; // scan lines to draw
bool r_cache_thrash; // set if surface cache is thrashing            // d_surf.c
surfcache_t *sc_rover;
Q_TLS s32 r_lightonly; // cache light rows only, for lit water
s32 drawlayer = 0;                                                     // draw.c
u8 drawnrows[4][MAXHEIGHT]; // rows of each layer drawn on this frame
qpic_t *draw_disc;
quakeparms_t host_parms;                                               // host.c
f32 host_netinterval;
bool host_initialized; // 1 if into command execution
f64 host_frametime;
f64 realtime; // without any filtering or bounding
s32 host_framecount;
client_t *host_client; // current client
u8 *host_basepal;
u8 *host_colormap;
s32 current_skill;                                                 // host_cmd.c
bool noclip_anglehack;
cvar_t *cvar_vars;                                                     // cvar.c
c8 key_lines[32][MAXCMDLINE];                                          // keys.c
s32 key_linepos;
s32 key_lastpress;
s32 edit_line = 0;
keydest_t key_dest;
bool key_modal; // SCR_ModalMessage takes the keys
c8 *keybindings[256];
c8 chat_buffer[32];
bool team_message = 0;
bool insubmodel; // current entity info                               // r_bsp.c
entity_t *currententity;
vec3_t modelorg, base_modelorg; // viewpoint reletive to currently rendering ent
vec3_t r_entorigin; // the currently rendering entity in world coordinates
s32 r_currentbkey;
Q_TLS s32 c_faceclip; // number of faces clipped                     // r_draw.c
clipplane_t view_clipplanes[4];
s32 sintable[SIN_BUFFER_SIZE];
s32 intsintable[SIN_BUFFER_SIZE];
edge_t *ledges;                                                      // r_edge.c
surf_t *lsurfs;
s32 r_ledges_size = 0;
s32 r_lsurfs_size = 0;
edge_t *r_edges, *edge_max;
Q_TLS edge_t *edge_p;
surf_t *surfaces, *surf_max, *skybox_surf_p;
Q_TLS surf_t *surface_p;
edge_t *newedges[MAXHEIGHT];
Q_TLS s32 r_currentkey;
s32 net_driverlevel;                                               // net_main.c
f64 net_time;
s32 hostCacheCount = 0;
hostcache_t hostcache[HOSTCACHESIZE];
qsocket_t *net_activeSockets = NULL;
qsocket_t *net_freeSockets = NULL;
bool tcpipAvailable = 0;
s32 net_hostport;
s32 default_net_hostport = 26000;
c8 my_tcpip_address[NET_NAMELEN];
bool slistSilent = 0;
bool slistLocal = 1;
bool slistInProgress = 0;
sizebuf_t net_message;
s32 net_activeconnections = 0;
s32 messagesSent = 0;
s32 messagesReceived = 0;
s32 unreliableMessagesSent = 0;
s32 unreliableMessagesReceived = 0;
u32 clearnotify;                                                     // screen.c
vrect_t scr_vrect;
bool scr_disabled_for_loading;
f32 scr_centertime_off;
f32 scr_con_current;
hudstyle_t hudstyle;
mnode_t *r_pefragtopnode;                                           // r_efrag.c
vec3_t r_emins, r_emaxs;
dma_t *shm = NULL;                                                  // snd_dma.c
channel_t snd_channels[MAX_CHANNELS];
s32 total_channels;
s32 paintedtime; // sample PAIRS
server_t sv;                                                        // sv_main.c
server_static_t svs;
globalvars_t *pr_global_struct;                                    // pr_edict.c
qcvm_t *qcvm;
u8 r_skypixels[6][SKYBOX_MAX_SIZE*SKYBOX_MAX_SIZE];                   // r_sky.c
f32 r_skymeaning[256][3]; // what each index of r_skypixels stands for
s32 r_skymeaning_id; // which skybox r_skymeaning is for, from 1
Q_TLS s32 r_skyframe; // the last frame a skybox surface was seen
f32 skyspeed;
f32 skytime;
sky_t *r_skies; // grows as maps bring more sky textures
s32 r_numskies;
c8 skybox_name[1024]; // name of current skybox, or "" if no skybox
f32 map_skyfog;
Q_TLS drawsurf_t r_drawsurf;                                         // r_surf.c
u8 lit_loaded = 0;
u8 worldpal[768]; // custom world palette, set with "worldpal"       // common.c
u8 worldcmap[64*256];
u8 uipal[768];
c8 worldpalname[MAX_OSPATH];
c8 worldcmapname[MAX_OSPATH];
c8 uipalname[MAX_OSPATH];
searchpath_t *com_searchpaths;
filelist_item_t *extralevels;
filelist_item_t *extralevels_mod;
filelist_item_t *modlist;
s32 refresh_palette = 0;                                               // view.c
vec3_t vec3_origin = {0,0,0};                                       // mathlib.h
sspan_t spans[MAXHEIGHT + 1];                                      // d_sprite.c
s32 r_dlightframecount;                                             // r_light.c
vec3_t r_pright, r_pup, r_ppn;                                       // r_part.c
spritedesc_t r_spritedesc;                                         // r_sprite.c
cmd_source_t cmd_source;                                                // cmd.c
f32 scale_for_mip;                                                   // d_edge.c
Q_TLS s32 miplevel;
f32 cur_ent_alpha = 1;                                             // d_polyse.c
vec3_t lightcolor; //johnfitz -- lit support via lordhavoc          // r_light.c
const s32 dither_s[4] = { // Unreal-style 2×2 dither matrix scaled   // d_scan.c
	(s32)(-0.25 * 65536.0f), // negative values move the sampling the other
	(s32)(-0.50 * 65536.0f), // way, for the sole purpose of making skill
	(s32)(-0.75 * 65536.0f), // gates not sample the texels from that weird
	(s32)(-0.00 * 65536.0f)  // unused right side of the texture
};
const s32 dither_t[4] = {
	(s32)(-0.00 * 65536.0f),
	(s32)(-0.75 * 65536.0f),
	(s32)(-0.50 * 65536.0f),
	(s32)(-0.25 * 65536.0f)
};
const u8 d_bayer[8][8] = { // 8x8 Bayer thresholds, 0 to 63        // d_common.c
	{ 0, 32,  8, 40,  2, 34, 10, 42}, {48, 16, 56, 24, 50, 18, 58, 26},
	{12, 44,  4, 36, 14, 46,  6, 38}, {60, 28, 52, 20, 62, 30, 54, 22},
	{ 3, 35, 11, 43,  1, 33,  9, 41}, {51, 19, 59, 27, 49, 17, 57, 25},
	{15, 47,  7, 39, 13, 45,  5, 37}, {63, 31, 55, 23, 61, 29, 53, 21}};
Q_TLS affinetridesc_t r_affinetridesc;                              // r_alias.c
Q_TLS void *acolormap;
finalvert_t *pfinalverts;
auxvert_t *pauxverts;
s32 r_amodels_drawn;
s32 r_amodels_occluded;
f32 r_avertexnormals[NUMVERTEXNORMALS][3] = {
{-0.525731,0.0,0.850651},{-0.442863,0.238856,0.864188},
{-0.295242,0.0,0.955423},{-0.309017,0.5,0.809017},
{-0.162460,0.262866,0.951056},{0.0,0.0,1.0},
{0.0,0.850651,0.525731},{-0.147621,0.716567,0.681718},
{0.147621,0.716567,0.681718},{0.0,0.525731,0.850651},
{0.309017,0.5,0.809017},{0.525731,0.0,0.850651},
{0.295242,0.0,0.955423},{0.442863,0.238856,0.864188},
{0.162460,0.262866,0.951056},{-0.681718,0.147621,0.716567},
{-0.809017,0.309017,0.5},{-0.587785,0.425325,0.688191},
{-0.850651,0.525731,0.0},{-0.864188,0.442863,0.238856},
{-0.716567,0.681718,0.147621},{-0.688191,0.587785,0.425325},
{-0.5,0.809017,0.309017},{-0.238856,0.864188,0.442863},
{-0.425325,0.688191,0.587785},{-0.716567,0.681718,-0.147621},
{-0.5,0.809017,-0.309017},{-0.525731,0.850651,0.0},
{0.0,0.850651,-0.525731},{-0.238856,0.864188,-0.442863},
{0.0,0.955423,-0.295242},{-0.262866,0.951056,-0.162460},
{0.0,1.0,0.0},{0.0,0.955423,0.295242},
{-0.262866,0.951056,0.162460},{0.238856,0.864188,0.442863},
{0.262866,0.951056,0.162460},{0.5,0.809017,0.309017},
{0.238856,0.864188,-0.442863},{0.262866,0.951056,-0.162460},
{0.5,0.809017,-0.309017},{0.850651,0.525731,0.0},
{0.716567,0.681718,0.147621},{0.716567,0.681718,-0.147621},
{0.525731,0.850651,0.0},{0.425325,0.688191,0.587785},
{0.864188,0.442863,0.238856},{0.688191,0.587785,0.425325},
{0.809017,0.309017,0.5},{0.681718,0.147621,0.716567},
{0.587785,0.425325,0.688191},{0.955423,0.295242,0.0},
{1.0,0.0,0.0},{0.951056,0.162460,0.262866},
{0.850651,-0.525731,0.0},{0.955423,-0.295242,0.0},
{0.864188,-0.442863,0.238856},{0.951056,-0.162460,0.262866},
{0.809017,-0.309017,0.5},{0.681718,-0.147621,0.716567},
{0.850651,0.0,0.525731},{0.864188,0.442863,-0.238856},
{0.809017,0.309017,-0.5},{0.951056,0.162460,-0.262866},
{0.525731,0.0,-0.850651},{0.681718,0.147621,-0.716567},
{0.681718,-0.147621,-0.716567},{0.850651,0.0,-0.525731},
{0.809017,-0.309017,-0.5},{0.864188,-0.442863,-0.238856},
{0.951056,-0.162460,-0.262866},{0.147621,0.716567,-0.681718},
{0.309017,0.5,-0.809017},{0.425325,0.688191,-0.587785},
{0.442863,0.238856,-0.864188},{0.587785,0.425325,-0.688191},
{0.688191,0.587785,-0.425325},{-0.147621,0.716567,-0.681718},
{-0.309017,0.5,-0.809017},{0.0,0.525731,-0.850651},
{-0.525731,0.0,-0.850651},{-0.442863,0.238856,-0.864188},
{-0.295242,0.0,-0.955423},{-0.162460,0.262866,-0.951056},
{0.0,0.0,-1.0},{0.295242,0.0,-0.955423},
{0.162460,0.262866,-0.951056},{-0.442863,-0.238856,-0.864188},
{-0.309017,-0.5,-0.809017},{-0.162460,-0.262866,-0.951056},
{0.0,-0.850651,-0.525731},{-0.147621,-0.716567,-0.681718},
{0.147621,-0.716567,-0.681718},{0.0,-0.525731,-0.850651},
{0.309017,-0.5,-0.809017},{0.442863,-0.238856,-0.864188},
{0.162460,-0.262866,-0.951056},{0.238856,-0.864188,-0.442863},
{0.5,-0.809017,-0.309017},{0.425325,-0.688191,-0.587785},
{0.716567,-0.681718,-0.147621},{0.688191,-0.587785,-0.425325},
{0.587785,-0.425325,-0.688191},{0.0,-0.955423,-0.295242},
{0.0,-1.0,0.0},{0.262866,-0.951056,-0.162460},
{0.0,-0.850651,0.525731},{0.0,-0.955423,0.295242},
{0.238856,-0.864188,0.442863},{0.262866,-0.951056,0.162460},
{0.5,-0.809017,0.309017},{0.716567,-0.681718,0.147621},
{0.525731,-0.850651,0.0},{-0.238856,-0.864188,-0.442863},
{-0.5,-0.809017,-0.309017},{-0.262866,-0.951056,-0.162460},
{-0.850651,-0.525731,0.0},{-0.716567,-0.681718,-0.147621},
{-0.716567,-0.681718,0.147621},{-0.525731,-0.850651,0.0},
{-0.5,-0.809017,0.309017},{-0.238856,-0.864188,0.442863},
{-0.262866,-0.951056,0.162460},{-0.864188,-0.442863,0.238856},
{-0.809017,-0.309017,0.5},{-0.688191,-0.587785,0.425325},
{-0.681718,-0.147621,0.716567},{-0.442863,-0.238856,0.864188},
{-0.587785,-0.425325,0.688191},{-0.309017,-0.5,0.809017},
{-0.147621,-0.716567,0.681718},{-0.425325,-0.688191,0.587785},
{-0.162460,-0.262866,0.951056},{0.442863,-0.238856,0.864188},
{0.162460,-0.262866,0.951056},{0.309017,-0.5,0.809017},
{0.147621,-0.716567,0.681718},{0.0,-0.525731,0.850651},
{0.425325,-0.688191,0.587785},{0.587785,-0.425325,0.688191},
{0.688191,-0.587785,0.425325},{-0.955423,0.295242,0.0},
{-0.951056,0.162460,0.262866},{-1.0,0.0,0.0},
{-0.850651,0.0,0.525731},{-0.955423,-0.295242,0.0},
{-0.951056,-0.162460,0.262866},{-0.864188,0.442863,-0.238856},
{-0.951056,0.162460,-0.262866},{-0.809017,0.309017,-0.5},
{-0.864188,-0.442863,-0.238856},{-0.951056,-0.162460,-0.262866},
{-0.809017,-0.309017,-0.5},{-0.681718,0.147621,-0.716567},
{-0.681718,-0.147621,-0.716567},{-0.850651,0.0,-0.525731},
{-0.688191,0.587785,-0.425325},{-0.587785,0.425325,-0.688191},
{-0.425325,0.688191,-0.587785},{-0.425325,-0.688191,-0.587785},
{-0.587785,-0.425325,-0.688191},{-0.688191,-0.587785,-0.425325} };
