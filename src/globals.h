#include "quakedef.h"
#ifndef QGLOBALS_
#define QGLOBALS_
#define EX extern
EX u8 color_mix_lut[256][256][FOG_LUT_LEVELS];                       // rgbtoi.c
EX u8 lit_lut[LIT_LUT_RES][LIT_LUT_RES][LIT_LUT_RES];
EX u8 lit_lut_initialized;
// QUANT of each channel of each CURWORLDPAL color, times its lit_lut stride
EX s32 lit_chan[3][256];
EX u8 *lit_chan_pal; // the palette lit_chan was built from
EX s32 fog_lut_built;
void R_BuildColorMixLUT(cvar_t *cvar);
void R_LabMixPalChanged(cvar_t *cvar);
void R_WorldPalChanged();
// The fog density of this frame, 0 without fog
EX f32 fog_density;                                                   // d_fog.c
void Fog_FogCommand_f();
void Fog_ParseWorldspawn();
void Fog_PaletteChanged();
void Fog_Update(f32 d, f32 r, f32 g, f32 b, f32 time);
void R_FogSetupFrame();
void R_DrawFog();
void R_FogMarkAlloc();
void R_FogMarkSky(const espan_t *span);
s32 R_FogUnder(const espan_t *span, fogrow_t *f);
u8 R_FogTexel(const fogrow_t *f, u8 pix, s32 z, s32 x);
void IN_InitJoystick(cvar_t *cvar);                                  // in_sdl.c
s32 IN_JoyButtons();
s32 IN_JoyAxes();
bool IN_JoyButtonHeld(s32 b);
EX s32 jaxis_move_x;
EX s32 jaxis_move_y;
EX s32 jaxis_look_x;
EX s32 jaxis_look_y;
EX s32 jaxis_trig_1;
EX s32 jaxis_trig_2;
EX u32 oldmodes[NUM_OLDMODES*2];                                    // vid_sdl.c
EX c8 modelist[NUM_OLDMODES][8];
EX SDL_FRect destRect;
EX SDL_Window *window;
EX SDL_Surface *screen, *screentop, *screenui, *screensbar;
EX SDL_Surface *scrbuffs[4];
EX u32 SDLWindowFlags;
EX u32 uiscale;
EX u32 vimmode;
EX s32 vid_modenum;
EX s32 vid_testingmode;
EX s32 vid_realmode;
EX f64 vid_testendtime;
EX viddef_t vid;
EX cvar_t _vid_default_mode_win;
EX cvar_t _windowed_mouse;
EX cvar_t scr_uiscale;
EX cvar_t newoptions;
EX cvar_t sensitivityyscale;
EX s32 fadescreen;
EX u64 d_pzbuffer_size;
EX c8 scrshot_name[MAX_OSPATH*2];
c8 *VID_GetModeDescription(s32 mode);
void VID_SetPalette(u8 *palette, SDL_Surface *dest);
void VID_Init();
void VID_Shutdown();
void VID_CalcScreenDimensions(cvar_t *cvar);
void VID_SetMode(s32 moden, s32 custw, s32 custh, s32 custwinm);
void VID_TestMode(s32 modenum);
bool VID_SizeOK(s32 w, s32 h);
s32 VID_MaxUIScale();
void VID_Update();
void VID_VidSetModeCommand_f();
void VID_SetScaleModeCommand_f();
void VID_SetRenderScaleCommand_f(SDL_UNUSED cvar_t *cvar);
EX u8 r_foundtranswater, r_alphapass;                                // r_main.c
EX bool r_dowarp;
// Q_TLS keeps what the world walk writes for each face or node off the cache
// lines its jobs read (R_EmitFaceJob, R_RunAheadNode). edge_p, surface_p and
// r_polycount are the emit job's own while it runs.
EX Q_TLS s32 r_coarse_rejected;
EX bool r_coarse_active;
EX Q_TLS f32 winquake_surface_liquid_alpha;
EX refdef_t r_refdef;
EX s64 r_framecount;
EX texture_t *r_notexture_mip;
EX s32 colored_aliaslight;
EX s32 alias_tint[3];
EX s32 r_numdebuglines;
EX s32 r_numdebugpoints;
EX bool coccl_enable;
EX bool r_bmodel_occ_active; // brush entity occlusion is on this frame
EX bool r_ent_occ_active; // alias entity occlusion is on this frame
EX bool r_bmodel_occ_faces; // test the faces of the brush entity being drawn
EX bool r_bcross; // the brush entity being drawn overlaps another one
EX u8 r_crossrow[MAXHEIGHT]; // rows where brush faces may cross, R_NextCross
EX s32 r_bmodels_occluded, r_bmodel_faces_occluded;
EX Q_TLS s32 r_nodes_occluded;
EX s32 r_worldpass; // counts R_RenderWorld calls, see mleaf_t keypass
EX vec3_t v_punchangles[2];
void R_DrawDebugLine3D(vec3_t p1, vec3_t p2);
void R_DrawBox(vec3_t mins, vec3_t maxs, u8 color);
void R_DrawLine(vec3_t from, vec3_t to, u8 color);
void R_DrawHints();
void R_ShowHints_f();
bool R_ProjectPointToScreen(vec3_t world, s32 *screenX, s32 *screenY);
void R_DrawDebugLine(s32 x0, s32 y0, s32 x1, s32 y1, u8 color);
void R_CoarseOcclusionBeginFrame();
bool R_CoarseOcclusionTestBmodelFace(msurface_t *fa);
bool R_SurfaceInPass(msurface_t *fa);
bool R_CoarseOcclusionTestBox(const f32 *mn, const f32 *mx);
bool R_CoarseOcclusionTestNode(mnode_t *node);
bool R_CoarseOcclusionTestSurface(msurface_t *fa);
void R_CoarseOcclusionAddSurface(msurface_t *fa, const surf_t *surf);
bool R_CoarsePreReady();
void R_CoarsePreOn();
void R_CoarsePreFace(msurface_t *fa);
bool R_CoarseOcclusionWillFill(msurface_t *fa);
bool R_CoarseFaceSure(msurface_t *fa);
bool R_EmitSure(msurface_t *fa);
void R_WalkBegin();
void R_WalkEnd();
void M_Init();                                                         // menu.h
void M_Keydown(s32 key);
void M_Draw();
void M_ToggleMenu_f();
bool M_BindGrab();
void M_QuakeRCRan();
void M_MouseCursor(s32 x, s32 y);
s32 vgatext_main(SDL_Window *window, Uint16 *screen);               // vgatext.h
void V_Init();                                                         // view.h
f32 V_CalcRoll(vec3_t angles, vec3_t velocity);
EX s32 refresh_palette;
void IN_Init();                                                       // input.h
void IN_Shutdown();
void IN_JoyMove(usercmd_t *cmd);
void IN_Move(usercmd_t *cmd);
void Sys_SendKeyEvents();
void CRC_Init(u16 *crcvalue);                                           // crc.h
void CRC_ProcessByte(u16 *crcvalue, u8 data);
u16 CRC_Block(const u8 *start, s32 count);
EX keydest_t key_dest;                                                 // keys.h
void Key_Event(s32 key, bool down);
void Key_Init();
void Key_ClearStates();
void Key_WriteBindings(FILE *f);
void Key_SetBinding(s32 keynum, c8 *binding);
c8 *Key_TypedSequence();
EX s32 sb_lines;                                                       // sbar.h
void Sbar_Init();
void Sbar_Changed();
void Sbar_Draw();
void Sbar_IntermissionOverlay();
void Sbar_FinaleOverlay();
void Sbar_CalcPos();
s32 Sys_FileType(const c8 *path);                                       // sys.h
s32 Sys_FileOpenRead(const c8 *path, s32 *hndl);
void Sys_FileClose(s32 handle);
void Sys_FileSeek(s32 handle, s32 position);
s32 Sys_FileRead(s32 handle, void *dest, s32 count);
s32 Sys_FileTime(const c8 *path);
void Sys_Error(const c8 *error, ...);
void Sys_Printf(const c8 *fmt, ...);
void Sys_Quit();
f64 Sys_DoubleTime();
const c8 *Version_Commit();                                         // version.c
bool Version_Modified();
const c8 *Version_Platform();
void Version_Print();
s32 Loop_Init();                                                   // net_loop.h
void Loop_Listen(bool state);
void Loop_SearchForHosts(bool xmit);
qsocket_t *Loop_Connect(const c8 *host);
qsocket_t *Loop_CheckNewConnections();
s32 Loop_GetMessage(qsocket_t *sock);
s32 Loop_SendMessage(qsocket_t *sock, sizebuf_t *data);
s32 Loop_SendUnreliableMessage(qsocket_t *sock, sizebuf_t *data);
bool Loop_CanSendMessage(qsocket_t *sock);
void Loop_Close(qsocket_t *sock);
void Loop_Shutdown();
EX qsocket_t *net_activeSockets;                                   // net_defs.h
EX qsocket_t *net_freeSockets;
EX net_landriver_t net_landrivers[];
EX const s32 net_numlandrivers;
EX net_driver_t net_drivers[];
EX const s32 net_numdrivers;
EX s32 net_driverlevel;
EX s32 messagesSent;
EX s32 messagesReceived;
EX s32 unreliableMessagesSent;
EX s32 unreliableMessagesReceived;
EX hostcache_t hostcache[HOSTCACHESIZE];
qsocket_t *NET_NewQSocket();
void NET_FreeQSocket(qsocket_t *);
f64 SetNetTime();
void SchedulePollProcedure(PollProcedure *pp, f64 timeOffset);
void Con_CheckResize();                                             // console.h
void Con_LogCenterPrint(const c8 *str);
void Con_CenterPrintf(s32 linewidth, const c8 *fmt, ...);
void Con_Init();
void Con_DrawConsole(s32 lines);
void Con_Print(c8 *txt);
void Con_Printf(const c8 *fmt, ...);
void Con_DPrintf(c8 *fmt, ...);
void Con_SafePrintf(c8 *fmt, ...);
void Con_DrawNotify();
void Con_ClearNotify();
void Con_ToggleConsole_f();
EX bool m_return_onerror;                                          // net_dgrm.h
EX c8 m_return_reason[32];
s32 Datagram_Init();
void Datagram_Listen(bool state);
void Datagram_SearchForHosts(bool xmit);
qsocket_t *Datagram_Connect(const c8 *host);
qsocket_t *Datagram_CheckNewConnections();
s32 Datagram_GetMessage(qsocket_t *sock);
s32 Datagram_SendMessage(qsocket_t *sock, sizebuf_t *data);
s32 Datagram_SendUnreliableMessage(qsocket_t *sock, sizebuf_t *data);
bool Datagram_CanSendMessage(qsocket_t *sock);
void Datagram_Close(qsocket_t *sock);
void Datagram_Shutdown();
EX qpic_t *draw_disc;                                                  // draw.h
void Draw_Init();
void Draw_CharacterScaled(s32 x, s32 y, s32 num, s32 scale, s32 effect);
void Draw_Character_Ex(f32 *pos, f32 *sz, s32 num, f32 *color, f32 alpha);
void Draw_PicScaled(s32 x, s32 y, qpic_t *pic, s32 scale);
void Draw_PicScaledPartial(s32 x,s32 y,s32 l,s32 t,s32 w,s32 h,qpic_t *p,s32 s);
void Draw_TransPicScaled(s32 x, s32 y, qpic_t *pic, s32 scale);
void Draw_TransPicTranslateScaled(s32 x, s32 y, qpic_t *p, u8 *tl, s32 scale);
void Draw_Pic_Ex(f32 *pos, f32 *sz, qpic_t *pic, f32 *srcpos, f32 *srcsz,
		f32 *color, f32 alpha);
void Draw_ConsoleBackground(s32 lines);
void Draw_TileClear(s32 x, s32 y, s32 w, s32 h);
void Draw_PaletteChanged();
void Draw_Fill(s32 x, s32 y, s32 w, s32 h, s32 c);
void Draw_FillEx(s32 x, s32 y, s32 w, s32 h, f32 *rgb, f32 alpha);
void Draw_SetClipRect(s32 x0, s32 x1, s32 y0, s32 y1);
void Draw_ResetClipping();
void Draw_FadeScreen();
void Draw_StringScaled(s32 x, s32 y, c8 *str, s32 scale);
void Draw_StringRamp(s32 x, s32 y, const c8 *str, s32 scale, const u8 *ramp);
qpic_t *Draw_PicFromWad(c8 *name);
qpic_t *Draw_CachePic(c8 *path);
qpic_t *Draw_TryCachePic(c8 *path);
void Mod_Init();                                                      // model.h
void Mod_ClearAll();
void Mod_ResetAll();
model_t *Mod_ForName(const c8 *name, bool crash);
void *Mod_Extradata(model_t *mod);
void Mod_TouchModel(const c8 *name);
mleaf_t *Mod_PointInLeaf(vec3_t p, model_t *model);
u8 *Mod_LeafPVS(mleaf_t *leaf, model_t *model);
u8 *Mod_NoVisPVS(model_t *model);
void SCR_Init();                                                   // screen.h
void SCR_UpdateScreen();
void SCR_CenterPrint(const c8 *str);
void SCR_BeginLoadingPlaque();
void SCR_EndLoadingPlaque();
void SCR_MinLoadTime();
void SCR_UpdateZoom();
s32 SCR_ModalMessage(c8 *text, s32 adj);
EX f32 scr_con_current;
EX u32 clearnotify;
EX bool scr_disabled_for_loading;
EX f32 scr_centertime_off;
EX hudstyle_t hudstyle;
sys_socket_t UDP_Init();                                            // net_udp.h
void UDP_Shutdown();
void UDP_Listen(bool state);
sys_socket_t UDP_OpenSocket(s32 port);
s32 UDP_CloseSocket(sys_socket_t socketid);
s32 UDP_Connect(sys_socket_t socketid, struct qsockaddr *addr);
sys_socket_t UDP_CheckNewConnections();
s32 UDP_Read(sys_socket_t socketid, u8 *buf, s32 len, struct qsockaddr *addr);
s32 UDP_Write(sys_socket_t socketid, u8 *buf, s32 len, struct qsockaddr *addr);
s32 UDP_Broadcast(sys_socket_t socketid, u8 *buf, s32 len);
const c8 *UDP_AddrToString(struct qsockaddr *addr);
s32 UDP_GetSocketAddr(sys_socket_t socketid, struct qsockaddr *addr);
s32 UDP_GetNameFromAddr(struct qsockaddr *addr, c8 *name);
s32 UDP_GetAddrFromName(const c8 *name, struct qsockaddr *addr);
s32 UDP_AddrCompare(struct qsockaddr *addr1, struct qsockaddr *addr2);
s32 UDP_GetSocketPort(struct qsockaddr *addr);
s32 UDP_SetSocketPort(struct qsockaddr *addr, s32 port);
void W_LoadWadFile();                                                   // wad.h
void *W_GetLumpName(const c8 *name);
EX vec3_t r_origin, vpn, vright, vup;                                // render.h
void R_Init();
void R_InitTextures();
void R_RenderView();
void R_ViewChanged(vrect_t *pvrect, s32 lineadj, f32 aspect);
void R_InitSky(struct texture_s *mt);
void R_AddEfrags(entity_t *ent);
void R_RemoveEfrags(entity_t *ent);
void R_NewMap();
void R_ParseParticleEffect();
void R_RunParticleEffect(vec3_t org, vec3_t dir, s32 color, s32 count);
void R_RocketTrail(vec3_t start, vec3_t end, s32 type);
void R_EntityParticles(entity_t *ent);
void R_BlobExplosion(vec3_t org);
void R_ParticleExplosion(vec3_t org);
void R_ParticleExplosion2(vec3_t org, s32 colorStart, s32 colorLength);
void R_LavaSplash(vec3_t org);
void R_TeleportSplash(vec3_t org);
void R_PushDlights();
void D_FlushCaches(SDL_UNUSED cvar_t *cvar);
void R_SetVrect(vrect_t *pvrect, vrect_t *pvrectin, s32 lineadj);
void D_AllocCaches();
EX Q_TLS affinetridesc_t r_affinetridesc;                           // d_iface.h
EX spritedesc_t r_spritedesc;
EX Q_TLS void *acolormap;
EX Q_TLS drawsurf_t r_drawsurf;
EX f32 skyspeed;
EX f32 skytime;
EX s32 c_surf;
EX vrect_t scr_vrect;
EX u8 *r_warpbuffer;
EX sky_t *r_skies;
EX s32 r_numskies;
void D_PolysetDraw();
void D_PolysetDrawFinalVerts(finalvert_t *fv, s32 numverts);
void D_PolysetBeginModel(bool cull);
void D_PolysetModelVerts(finalvert_t *fv, s32 numverts, bool projected);
void D_PolysetEndModel();
void D_DrawParticle(particle_t *pparticle);
void D_EndParticles();
void D_DrawSprite();
void D_Init();
void D_ViewChanged();
void D_SetupFrame();
void D_WarpScreen();
void D_AllocCutoutBuf(s32 size);
s32 R_DrawSurface();
void D_DrawSurfaces(s32 act);
void D_DrawSurfacesAlpha(s32 act);
bool D_SkyAllFog();
void D_PolysetUpdateTables();
EX Q_TLS s32 cachewidth, cacheheight;                              // r_shared.h
EX Q_TLS u8 *cacheblock;
EX f32 pixelAspect;
EX s32 r_drawnpolycount;
EX s32 sintable[SIN_BUFFER_SIZE];
EX s32 intsintable[SIN_BUFFER_SIZE];
EX vec3_t base_vup;
EX vec3_t base_vpn;
EX vec3_t base_vright;
EX entity_t *currententity;
EX vec3_t modelorg, base_modelorg;
EX f32 xcenter, ycenter;
EX f32 xscale, yscale;
EX f32 xscaleinv, yscaleinv;
EX f32 xscaleshrink, yscaleshrink;
EX s32 d_lightstylevalue[256];
EX c8 skybox_name[1024];
EX f32 map_skyfog; // r_skyfog, or the map's own value until that changes
EX surf_t *surfaces, *surf_max, *skybox_surf_p;
EX Q_TLS surf_t *surface_p;
void R_MakeSky(texture_t *mt);
void Sky_LoadSkyBox(const c8 *name);
void R_EmitSkyBox();
void SV_ClearWorld();                                                 // world.h
void SV_UnlinkEdict(edict_t *ent);
void SV_LinkEdict(edict_t *ent, bool touch_triggers);
s32 SV_PointContents(vec3_t p);
edict_t *SV_TestEntityPosition(edict_t *ent);
trace_t SV_Move(vec3_t start, vec3_t mins, vec3_t maxs, vec3_t end, s32 type,
		edict_t *passedict);
trace_t SV_TraceLine(vec3_t start, vec3_t end, s32 type, edict_t *passedict);
EX Q_TLS f32 d_sdivzstepu, d_tdivzstepu, d_zistepu;                 // d_local.h
EX Q_TLS f32 d_sdivzstepv, d_tdivzstepv, d_zistepv;
EX Q_TLS f32 d_sdivzorigin, d_tdivzorigin, d_ziorigin;
EX s32 *d_pzbuffer; // 1/z * 0x8000 * 0x10000, WinQuake kept the top 16 bits
EX u32 d_zwidth;
EX u8 *d_viewbuffer;
void D_DrawSpans(espan_t *pspans, s32 type, f32 opacity);
void D_DrawSpansDithered(espan_t *pspans, s32 type, f32 opacity);
void D_DrawZSpans(espan_t *pspans);
void D_DrawZSpansTrans(espan_t *pspans);
s32 D_ZiStep(f32 zistep);
s32 D_ZiSplitView();
s32 D_SplitDepth(const espan_t *pspan, espan_t part[3]);
void D_SaveGradients(dgrad_t *g);
void D_LoadGradients(const dgrad_t *g);
void D_TurbSetup(turbstate_t *ts, f32 opacity);
void Turbulent(espan_t *pspan, const turbstate_t *ts);
void D_TurbSetLight(turblight_t *l, const surfcache_t *cache,
		const msurface_t *pface, s32 mip);
s32 R_LitWaterRGB();
void D_DrawSkyScans(espan_t *pspan, msurface_t *pface, const vec3_t *view);
s32 R_SkyIndexForTexture(texture_t *mt);
surfcache_t *D_CacheSurface(msurface_t *surface, s32 miplevel, s32 frame);
surfcache_t *D_CacheLookup(msurface_t *surface, s32 miplevel, s32 frame);
void D_UseBlock(surfcache_t *c);
s32 D_DitherLevel(f32 opacity);
EX s32 default_net_hostport;                                            // net.h
EX s32 net_hostport;
EX f64 net_time;
EX sizebuf_t net_message;
EX s32 net_activeconnections;
EX bool slistInProgress;
EX bool slistSilent;
EX bool slistLocal;
EX s32 hostCacheCount;
EX bool tcpipAvailable;
EX c8 my_tcpip_address[NET_NAMELEN];
void NET_Init();
void NET_Shutdown();
struct qsocket_s *NET_CheckNewConnections();
struct qsocket_s *NET_Connect(const c8 *host);
bool NET_CanSendMessage(struct qsocket_s *sock);
s32 NET_GetMessage(struct qsocket_s *sock);
s32 NET_SendMessage(struct qsocket_s *sock, sizebuf_t *data);
s32 NET_SendUnreliableMessage(struct qsocket_s *sock, sizebuf_t *data);
s32 NET_SendToAll(sizebuf_t *data, f64 blocktime);
void NET_Close(struct qsocket_s *sock);
void NET_Poll();
void NET_Slist_f();
void PR_Init();                                                       // progs.h
void PR_ExecuteProgram(func_t fnum);
bool PR_LoadProgs(const c8 *filename, bool fatal);
const c8 *PR_GetString(s32 num);
s32 PR_SetEngineString(const c8 *s);
s32 PR_AllocString(s32 bufferlength, c8 **ptr);
void PR_Profile_f();
edict_t *ED_Alloc();
void ED_Free(edict_t *ed);
void ED_Print(edict_t *ed);
void PR_SaveFloat(c8 *s, size_t n, f64 v, s32 digits);
const c8 *ED_ParseEdict(const c8 *data, edict_t *ent, bool save);
void ED_WriteSave(FILE *f);
const c8 *ED_ParseGlobals(const c8 *data);
void ED_LoadFromFile(const c8 *data);
dfunction_t *ED_FindFunction(const c8 *fn_name);
edict_t *EDICT_NUM(s32);
s32 NUM_FOR_EDICT(edict_t*);
void PR_PrintErrorWithStackTrace(const c8 *error, ...);
void PR_RunError(const c8 *error, ...);
void ED_PrintEdicts();
void ED_PrintNum(s32 ent);
eval_t *GetEdictFieldValue(edict_t *ed, s32 fldofs);
s32 PR_FindExtensionByName (const c8 *name);
void Cvar_SetCallback(cvar_t *var, cvarcallback_t func);               // cvar.h
void Cvar_Set(const c8 *var_name, const c8 *value);
void Cvar_SetValue(const c8 *var_name, const f32 value);
void Cvar_SetQuick(cvar_t *var, const c8 *value);
void Cvar_SetROM(const c8 *var_name, const c8 *value);
f32 Cvar_VariableValue(const c8 *var_name);
const c8 *Cvar_VariableString(const c8 *var_name);
bool Cvar_Command();
void Cvar_Reset(const c8 *name);
void Cvar_WriteVariables(FILE *f);
cvar_t *Cvar_FindVar(const c8 *var_name);
const c8 *Cvar_CompleteVariable(const c8 *partial);
void Memory_Init(void *buf, s32 size);                                 // zone.h
void Z_Free(void *ptr);
void *Z_Malloc(s32 size);
void *Z_Realloc(void *ptr, s32 size);
c8 *Z_Strdup(const c8 *s);
void *Hunk_Alloc(s32 size);
void *Hunk_AllocNoFill(s32 size);
void *Hunk_AllocName(s32 size, const c8 *name);
s32 Hunk_LowMark();
void Hunk_FreeToLowMark(s32 mark);
bool Hunk_Restart(s32 mark);
bool Hunk_Contains(const void *p);
void Hunk_Check();
void Cache_Flush();
void Cache_Free(cache_user_t *c);
void *Cache_Check(cache_user_t *c);
void *Cache_Alloc(cache_user_t *c, s32 size, const c8 *name);
void Cache_Report();
EX cvar_t *cvar_vars;                                                  // cvar.c
void Cvar_Init();
cvar_t *Cvar_Create (const c8 *name, const c8 *value);
EX cmd_source_t cmd_source;                                             // cmd.h
void Cmd_Init();
void Cbuf_Init();
void Cbuf_AddText(const c8 *text);
void Cbuf_AddTextLen (const c8 *text, s32 l);
void Cbuf_InsertText(c8 *text);
void Cbuf_Execute();
bool Cbuf_RanQuakeRC();
cmd_function_t *Cmd_AddCommand2(const c8 *cmd_name, xcommand_t function,
		cmd_source_t srctype);
bool Cmd_Exists(const c8 *cmd_name);
bool Cmd_AliasExists (const c8 *aliasname);
void Cmd_ListCompletions(const c8 *text);
c8 *Cmd_CompleteCommand(c8 *partial);
s32 Cmd_Argc();
c8 *Cmd_Argv(s32 arg);
c8 *Cmd_Args();
bool Cmd_ExecuteString(const c8 *text, cmd_source_t src);
void Cmd_ForwardToServer();
void S_Init();                                                      // q_sound.h
void S_Shutdown();
void S_NewGame();
void S_StartSound(s32 entnum, s32 entchannel, sfx_t *sfx, vec3_t origin,
		f32 fvol, f32 attenuation);
void S_StaticSound(sfx_t *sfx, vec3_t origin, f32 vol, f32 attenuation);
void S_StopSound(s32 entnum, s32 entchannel);
void S_ClearBuffer();
void S_Update(vec3_t origin, vec3_t forward, vec3_t right, vec3_t up);
sfx_t *S_PrecacheSound(const c8 *sample);
void S_TouchSound(const c8 *sample);
void S_PaintChannels(s32 endtime, bool paused);
bool SNDDMA_Init(dma_t *dma);
s32 SNDDMA_GetDMAPos();
void SNDDMA_LockBuffer();
void SNDDMA_UnlockBuffer();
void SNDDMA_Shutdown(); // DOS only
EX channel_t snd_channels[MAX_CHANNELS];
EX dma_t *shm;
EX s32 total_channels;
EX s32 paintedtime;
void S_LocalSound(const c8 *name);
sfxcache_t *S_LoadSound(sfx_t *s);
void SND_InitScaletable();
void S_StopAllSounds();
EX globalvars_t *pr_global_struct;                                 // pr_edict.c
EX qcvm_t *qcvm;
void PR_SwitchQCVM(qcvm_t *nvm);
void PR_PushQCVM(qcvm_t *newvm, qcvm_t **oldvm);
void PR_PopQCVM(qcvm_t *oldvm);
void PR_ClearProgs(qcvm_t *vm);
void ED_ClearEdict (edict_t *e);
eval_t *GetEdictFieldValueByName(edict_t *ed, const c8 *name);
s32 ED_FindFieldOffset(const c8 *name);
void PR_ClearEngineString(s32 num);
void PR_AutoCvarChanged(cvar_t *var);
EX clipplane_t view_clipplanes[4];                                  // r_local.h
EX mplane_t screenedge[4];
EX vec3_t r_entorigin;
EX s64 r_visframecount;
EX bool insubmodel;
EX Q_TLS s32 c_faceclip;
EX Q_TLS s32 r_polycount;
EX s32 frustum_indexes[4][6];
EX Q_TLS s64 sadjust, tadjust;
EX Q_TLS s32 bbextents, bbextentt;
EX Q_TLS s32 r_currentkey;
EX s32 r_currentbkey;
EX finalvert_t *pfinalverts;
EX auxvert_t *pauxverts;
EX s32 r_amodels_drawn;
EX s32 r_amodels_occluded;
EX edge_t *r_edges, *edge_max;
EX Q_TLS edge_t *edge_p;
EX edge_t *newedges[MAXHEIGHT];
EX s32 screenwidth;
EX f32 aliasxscale, aliasyscale, aliasxcenter, aliasycenter;
EX f32 r_aliastransition, r_resfudge;
EX s32 r_outofsurfaces;
EX s32 r_needsurfs, r_neededges; // what the frame's faces took, see view.c
EX mvertex_t *r_pcurrentvertbase;
EX f64 d_times[15];
EX s32 r_maxsurfsseen, r_maxedgesseen;
EX bool r_dowarpold, r_viewchanged;
EX mleaf_t *r_viewleaf, *r_oldviewleaf;
EX vec3_t r_emins, r_emaxs;
EX mnode_t *r_pefragtopnode;
EX s32 r_clipflags;
EX s32 r_dlightframecount;
void R_DrawSprite();
void R_RenderFace(msurface_t *fa, s32 clipflags);
void R_RenderBmodelFace(bedge_t *pedges, msurface_t *psurf);
void R_TransformFrustum();
void R_SetSkyFrame();
texture_t *R_TextureAnimation(texture_t *base, s32 frame);
void R_DrawSubmodelPolygons(model_t *pmodel, s32 clipflags);
void R_DrawSolidClippedSubmodelPolygons(model_t *pmodel);
void R_AliasDrawModel(alight_t *plighting, bool cull);
void R_BeginEdgeFrame();
void R_ScanEdges();
void D_DrawSurfacesFlat(s32 act);
void D_BeginRecords();
void D_RecordBandJob(void *arg);
void D_StampBlocks();
void D_SurfCacheHazard();
void R_RotateBmodel();
void R_EntityRotation(const entity_t *e, f32 m[3][3]);
void R_RotateBy(f32 m[3][3], vec3_t vec);
void R_AliasValidateFrame();
bool R_AliasCheckBBox();
bool R_AliasOccluded();
bool R_AliasScreenBounds(s32 *rx0, s32 *ry0, s32 *rx1, s32 *ry1,
		s32 *rzbound);
bool R_ZBufferRectBehind(s32 x0, s32 y0, s32 x1, s32 y1, s32 zbound);
void R_AliasSyncLerpState();
void R_DrawParticles();
void R_InitParticles();
void R_ClearParticles();
void R_ReadPointFile_f();
void R_AliasClipTriangle(mtriangle_t *ptri);
void R_RenderWorld();
void R_RecordAlphaFace(msurface_t *surf, s32 clipflags);
void R_StoreEfrags(efrag_t **ppefrag);
void R_TimeRefresh_f();
void R_AnimateLight();
s32 R_LightPoint(vec3_t p, f32 ofs);
void R_SetupFrame();
void R_SplitEntityOnNode2(mnode_t *node);
void R_MarkLights(dlight_t *light, u64 bit, mnode_t *node);
u8 rgbtoi_lab(u8 r, u8 g, u8 b);
u8 rgbtoi(u8 r, u8 g, u8 b);
void R_DitherRGBA(u8 *pic, s32 w, s32 h, f32 dither, dithermeaning_t *dm);
dithermeaning_t *R_DitherMeaningBegin();
void R_DitherMeaningEnd(dithermeaning_t *dm, f32 (*q)[3]);
void R_NearestColors(const f32 *rgb, s32 n, s32 *cand, f32 *dist);
void R_NearestDither(const f32 *rgb, u8 *lo, u8 *hi, s32 *t);
void R_BuildLitLUT();
void R_BuildLitChan();
f32 R_LiquidAlphaForFlags(s32 flags);
void R_PrintDSpeeds();
EX client_state_t cl;                                                // client.h
dlight_t *CL_AllocDlight(s32 key);
void CL_DecayLights();
void CL_Init();
void CL_EstablishConnection(c8 *host);
void CL_Disconnect();
void CL_Disconnect_f();
void CL_NextDemo();
EX kbutton_t in_mlook, in_strafe, in_attack;
void CL_InitInput();
void CL_SendCmd();
void CL_SendMove(const usercmd_t *cmd);
void CL_ParseTEnt();
void CL_UpdateTEnts();
void CL_ClearState();
void CL_ReadFromServer();
void CL_TranslateRanges(u8 *dest, u8 *source, s32 top, s32 bottom);
void CL_BaseMove(usercmd_t *cmd);
c8 *Key_KeynumToString(s32 keynum);
void CL_StopPlayback();
s32 CL_GetMessage();
void CL_DemoSetAngle();
void CL_Stop_f();
void CL_Record_f();
void CL_PlayDemo_f();
void CL_TimeDemo_f();
void CL_TimeDemoThreads_f();
void CL_ParseServerMessage();
void CL_KeepaliveMessage();
void V_StartPitchDrift();
void V_StopPitchDrift();
void V_RenderView();
void V_UpdatePalette();
void V_ResetCshift();
void V_ParseDamage();
void V_SetContentsColor(s32 contents);
void CL_InitTEnts();
void CL_SignonReply();
EX server_static_t svs;                                              // server.h
EX server_t sv;
void SV_Init();
s32 SV_Fit(f32 v, s32 lo, s32 hi);
void SV_StartParticle(vec3_t org, vec3_t dir, s32 color, s32 count);
void SV_StartSound(edict_t *entity, s32 channel, const c8 *sample, s32 volume,
		f32 attenuation);
void SV_LocalSound(client_t *client, const c8 *sample);
void SV_DropClient(bool crash);
void SV_SendClientMessages();
void SV_ClearDatagram();
void SV_ReserveSignonSpace(s32 numbytes);
s32 SV_ModelIndex(const c8 *name);
void SV_SetIdealPitch();
void SV_ClientThink();
void SV_ClientPrintf(const c8 *fmt, ...);
void SV_BroadcastPrintf(const c8 *fmt, ...);
void SV_Physics();
bool SV_CheckBottom(edict_t *ent);
bool SV_movestep(edict_t *ent, vec3_t move, bool relink);
void SV_WriteClientdataToMessage(edict_t *ent, sizebuf_t *msg);
void SV_MoveToGoal();
void SV_CheckForNewClients();
void SV_RunClients();
void SV_SaveSpawnparms();
void SV_SpawnServer(c8 *server);
void Cvar_RegisterVariable(cvar_t *variable);
bool SV_RecursiveHullCheck(hull_t *hull, s32 num, f32 p1f, f32 p2f, vec3_t p1,
		vec3_t p2, trace_t *trace);
void Chase_Init();
void Chase_Update();
f32 CL_AimAssist(const vec3_t want, f32 look, f32 move, bool fire, // cl_aim.c
		f32 zoom);
void CL_AdjustAngles();                                            // cl_input.c
bool CL_InCutscene();
void IN_MLookDown();
EX edict_t *sv_player;                                              // sv_user.c
EX f32 *angles;
EX f32 *origin;
EX f32 *velocity;
EX bool onground;
EX usercmd_t cmd;
EX client_static_t cls;                                             // cl_main.c
EX entity_t cl_entities[MAX_EDICTS];
EX lightstyle_t cl_lightstyle[MAX_LIGHTSTYLES];
EX dlight_t cl_dlights[MAX_DLIGHTS];
EX s32 cl_numvisedicts;
EX entity_t *cl_visedicts[MAX_VISEDICTS];
void CL_AccumulateCmd();
void CL_FreeState();
EX entity_t cl_temp_entities[MAX_TEMP_ENTITIES];                    // cl_tent.c
EX beam_t cl_beams[MAX_BEAMS];
void Cbuf_Waited();                                                     // cmd.c
EX s32 safemode;                                                     // common.c
EX c8 com_token[2048];
EX s32 com_argc;
EX c8 **com_argv;
EX s32 msg_readcount;
EX bool msg_badread;
EX c8 key_lines[32][MAXCMDLINE];
EX s32 edit_line;
EX s32 key_linepos;
EX bool team_message;
size_t UTF8_FromQuake(c8 *dst, size_t maxbytes, const c8 *src);
void Host_WriteConfiguration();
u32 COM_HashString(const c8 *str);
void COM_WordWrap(c8 *dst, const c8 *src, s32 dstsize, s32 maxcols);
s32 COM_CheckParm(const c8 *parm);
void COM_Init();
void COM_InitArgv(s32 argc, c8 **argv);
void COM_InitFilesystem();
const c8 *COM_Parse(const c8 *data);
const c8 *COM_ParseEx(const c8 *data, cpe_mode mode);
bool COM_ParseEntityPair(const c8 **data, c8 *key, c8 *value);
const c8 *COM_SkipPath(const c8 *pathname);
void COM_StripExtension(const c8 *in, c8 *out, size_t outsize);
void COM_FileBase(const c8 *in, c8 *out, size_t outsize);
void COM_AddExtension(c8 *path, const c8 *extension, size_t len);
const c8 *COM_FileGetExtension(const c8 *in);
void SZ_Alloc(sizebuf_t *buf, s32 startsize);
void SZ_Clear(sizebuf_t *buf);
void *SZ_GetSpace(sizebuf_t *buf, s32 length);
void SZ_Write(sizebuf_t *buf, const void *data, s32 length);
void SZ_Print(sizebuf_t *buf, const c8 *data); 
void ClearLink(link_t *l);
void RemoveLink(link_t *l);
void InsertLinkBefore(link_t *l, link_t *before);
void MSG_WriteChar(sizebuf_t *sb, s32 c);
void MSG_WriteByte(sizebuf_t *sb, s32 c);
void MSG_WriteShort(sizebuf_t *sb, s32 c);
void MSG_WriteLong(sizebuf_t *sb, s32 c);
void MSG_WriteFloat(sizebuf_t *sb, f32 f);
void MSG_WriteString(sizebuf_t *sb, const c8 *s);
void MSG_WriteCoord(sizebuf_t *sb, f32 f, u32 flags);
void MSG_WriteAngle(sizebuf_t *sb, f32 f, u32 flags);
void MSG_WriteAngle16(sizebuf_t *sb, f32 f, u32 flags); 
void MSG_BeginReading();
s32 MSG_ReadChar();
s32 MSG_ReadByte();
s32 MSG_ReadShort();
s32 MSG_ReadLong();
f32 MSG_ReadFloat();
const c8 *MSG_ReadString();
f32 MSG_ReadCoord(u32 flags);
f32 MSG_ReadAngle(u32 flags);
f32 MSG_ReadAngle16(u32 flags); 
c8 *va(const c8 *format, ...);
bool LOC_Init();
const c8* LOC_GetString(const c8 *key);
bool LOC_HasPlaceholders(const c8 *str);
size_t LOC_Format(const c8*format,const c8*(*getarg_fn)(s32 idx,void*userdata),
		void*userdata,c8*out,size_t len);
EX s32 com_filesize;
EX c8 com_basedir[MAX_OSPATH];
EX c8 com_gamedir[MAX_OSPATH];
bool COM_FileExists(const c8 *filename);
s32 COM_OpenFile(const c8 *filename, s32 *handle, u32 *path_id);
s32 COM_FOpenFile(const c8 *filename, FILE **file, u32 *path_id);
u8 *COM_LoadHunkFile(const c8 *path, u32 *path_id);
void COM_LoadCacheFile(const c8 *path, struct cache_user_s *cu);
u8 *COM_LoadMallocFile(const c8 *path, u32 *path_id);
EX struct cvar_s registered;
EX bool standard_quake, rogue, hipnotic;
EX bool con_forcedup;                                               // console.c
EX s32 con_totallines;
EX s32 con_backscroll;
EX bool con_initialized;
EX s32 con_notifylines;
EX s32 con_current;
EX c8 *con_text;
EX s32 con_linewidth;
void M_Menu_Main_f();
EX edge_t *ledges;                                                   // r_edge.c
EX surf_t *lsurfs;
EX s32 r_ledges_size;
EX s32 r_lsurfs_size;
EX f32 scale_for_mip;                                                // d_edge.c
EX Q_TLS s32 miplevel;
EX surfcache_t *d_initial_rover;                                     // d_init.c
EX bool d_roverwrapped;
EX s32 d_minmip;
EX f32 d_scalemip[NUM_MIPS - 1];
EX s32 d_pix_min, d_pix_max, d_pix_shift;                          // d_modech.c
EX s32 d_vrectx, d_vrecty;
EX s32 d_scantable[MAXHEIGHT];
EX s32 *zspantable[MAXHEIGHT];
EX bool r_cache_thrash;                                              // d_surf.c
EX surfcache_t *sc_rover;
EX Q_TLS s32 r_lightonly;
EX s32 drawlayer;                                                      // draw.c
EX u8 drawnrows[4][MAXHEIGHT];
EX quakeparms_t host_parms;                                            // host.c
EX f32 host_netinterval;
EX bool host_initialized;
EX f64 host_frametime;
EX f64 realtime;
EX s32 host_framecount;
EX client_t *host_client;
EX u8 *host_basepal;
EX u8 *host_colormap;
void Host_ClearMemory();
void Host_InitCommands();
void Host_Init();
void Host_Shutdown();
SDL_NORETURN void Host_Error(c8 *error, ...);
void Host_EndGame(c8 *message, ...);
void Host_Frame(f32 time);
void Host_Quit_f();
void Host_ClientCommands(c8 *fmt, ...);
void Host_ShutdownServer(bool crash);
bool Host_LoadPalette();
f64 Host_GetFrameInterval();
EX s32 current_skill;                                              // host_cmd.c
EX bool noclip_anglehack;
void M_Menu_Quit_f();
void ExtraMaps_NewGame();
void Modlist_Init();
EX s32 key_lastpress;                                                  // keys.c
EX bool key_modal;
EX c8 *keybindings[256];
EX c8 chat_buffer[32];
void R_SetWateralpha_f(cvar_t *var);                                 // r_misc.c
void R_SetLavaalpha_f(cvar_t *var);
void R_SetTelealpha_f(cvar_t *var);
void R_SetSlimealpha_f(cvar_t *var);
void R_ParseWorldspawn();
void R_InitSkyBox();                                                  // r_sky.c
void Sky_NewMap();
void Sky_ResetFog();
void Sky_NewGame();
void Sky_Init();
void Sky_PaletteChanged();
EX Q_TLS s32 r_skyframe;
EX u8 lit_loaded;                                                     //r_surf.c
EX u8 worldpal[768];                                                 // common.c
EX u8 worldcmap[64*256];
EX u8 uipal[768];
EX c8 worldpalname[MAX_OSPATH];
EX c8 worldcmapname[MAX_OSPATH];
EX c8 uipalname[MAX_OSPATH];
EX bool SetWorldPal(c8 *path, c8 *cmappath);
EX void ResetWorldPal();
EX searchpath_t *com_searchpaths;
EX filelist_item_t *extralevels;
EX filelist_item_t *extralevels_mod;
EX filelist_item_t *modlist;
EX vec3_t vec3_origin;                                              // mathlib.c
EX f32 cur_ent_alpha;                                              // d_polyse.c
EX sspan_t spans[MAXHEIGHT + 1];                                   // d_sprite.c
EX vec3_t lightcolor;                                               // r_light.c
EX f32 r_avertexnormals[NUMVERTEXNORMALS][3];                       // r_alias.c
EX vec3_t r_pright, r_pup, r_ppn;                                    // r_part.c
EX u8 r_skypixels[6][SKYBOX_MAX_SIZE*SKYBOX_MAX_SIZE];                // r_sky.c
EX f32 r_skymeaning[256][3];
EX s32 r_skymeaning_id;
EX u32 sb_updates; // if >= vid.numpages, no update needed             // sbar.c
u8 *Image_LoadImage(const c8 *name, s32 *width, s32 *height);         // image.c
bool nameInList(const c8 *list, const c8 *name);                      // model.c
bool Mod_LoadMapDescription(c8 *desc, size_t maxchars, const c8 *map);
s32 Mod_CountSecrets(const c8 *map);
s32 Mod_CountMonsters(const c8 *map);
void PF_changeyaw();                                                // pr_cmds.c
void PR_ReloadPics();
void PF_Fixme();
EX s32 pr_numbuiltindefs;
EX builtindef_t pr_builtindefs[];
void CDAudio_Play(u8 track);                          // cdaudio.c
void CDAudio_Stop();
void CDAudio_Pause();
void CDAudio_Resume();
void CDAudio_Update();
bool CDAudio_Init();
void CDAudio_Shutdown();
EX const s32 dither_s[4], dither_t[4];                               // d_scan.c
// By screen y & 7 and x & 7, see D_DitherLevel                    // d_common.c
EX const u8 d_bayer[8][8];
EX u64 *r_surfmarks;                                                 // r_edge.c
EX u64 *r_flushmarks;
EX struct dsurf_s **r_surfdsurf;
EX SDL_AtomicInt *r_surfscan; // r_scan when set up, see D_SetupSurf
EX u32 r_scan;
EX bool r_scanbanded; // scanned in bands, see R_ScanBand
EX s16 r_bandof[MAXHEIGHT]; // the scan band of each row
void R_CarryEdge(edge_t *e, s32 b0, s32 b1);
EX bool r_threaded; // this frame is drawn by the workers          // r_thread.c
EX Q_TLS s32 r_slot; // the worker's number, R_MAXWORKERS on the main thread
EX s32 r_nbands, r_bandrows;
EX s32 r_recordband; // the band D_DrawSurfaces records the spans for
EX Q_TLS s32 d_bandy0, d_bandy1; // the rows the thread is drawing
void R_ThreadsBeginFrame();
void R_ThreadsFPEnv();
void R_ThreadsEndFrame();
bool R_ThreadsAwake();
void R_ThreadsIdle();
void R_ThreadsFrameDone();
s32 R_ThreadsAutoMax();
s32 R_ThreadsCPUs();
s32 R_ThreadsActive();
void R_ThreadsSync();
void R_ThreadsHelp();
void R_ThreadsShutdown();
void *R_FrameAlloc(size_t size);
void R_BandAdd(s32 band, rcmdfn_t fn, void *arg);
void R_BandPublish(s32 band);
void R_RowsAdd(s32 y0, s32 y1, rcmdfn_t fn, void *arg);
s32 R_JobAdd(rcmdfn_t fn, void *arg);
void R_JobsPublish();
void R_JobWait(s32 job);
void R_JobCancel(s32 job);
s32 R_JobTry(rcmdfn_t fn, void *arg);
bool R_JobTakeBack(s32 job);
#undef EX
#endif
