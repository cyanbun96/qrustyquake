// Copyright(C) 1996-1997 Id Software, Inc. GPLv3 See LICENSE for details.
// screen.c -- master for refresh, status bar, console, chat, notify, etc
#include "quakedef.h"

static bool scr_initialized; // ready to draw
static qpic_t *scr_ram;
static qpic_t *scr_net;
static qpic_t *scr_turtle;
static u32 clearconsole;
static bool scr_drawloading;
static f32 scr_disabled_time;
static f64 scr_loadstart; // when the load began, 0 between loads
static c8 scr_centerstring[MAXPRINTMSG]; // center printing
static f32 scr_centertime_start; // for slow victory printing
static s32 scr_center_lines;
static s32 scr_erase_lines;
static u32 scr_erase_center;
static c8 *scr_notifystring;
static bool scr_drawdialog;

void SCR_ScreenShot_f();
void SCR_HUDStyle_f(cvar_t *cvar);

void SCR_DrawSellScreen()
{
	qpic_t *pic;
	if(!cls.sellscreen) return;
	// Clear the background to black
	Draw_Fill(0, 0, vid.width, vid.height, 0);
	// Load and draw the sell screen lump centered on the screen
	pic = Draw_CachePic("gfx/sell.lmp");
	if(!pic){
		Cbuf_AddText("disconnect\n");
		Cbuf_AddText("help\n");
		return;
	}
	Draw_PicScaled((vid.width - pic->width * uiscale) / 2,
	               (vid.height - pic->height * uiscale) / 2,
	               pic, uiscale);
}

void SCR_CenterPrint(const c8 *str) // Called for important messages
{ // that should stay in the center of the screen for a few moments
	if(con_logcenterprint.value)
		Con_LogCenterPrint(str);
	s32 cols = vid.width / (8*uiscale);
	COM_WordWrap(scr_centerstring, str, sizeof(scr_centerstring), cols);
	scr_centertime_off = scr_centertime.value;
	scr_centertime_start = cl.time;
	scr_center_lines = 1; // count the number of lines for centering
	while(*str){
		if(*str == '\n')
			scr_center_lines++;
		str++;
	}
}

void SCR_EraseCenterString()
{
	if(scr_erase_center++ > vid.numpages){
		scr_erase_lines = 0;
		return;
	}
	s32 y = 48;
	if(scr_center_lines <= 4)
		y = vid.height * 0.35;
	Draw_TileClear(0, y, vid.width, 8 * scr_erase_lines);
}

void SCR_DrawCenterString()
{
	s32 remaining = cl.intermission ? scr_printspeed.value // the finale
		* (cl.time - scr_centertime_start) : 9999; // c8-by-c8 print
	scr_erase_center = 0;
	c8 *start = scr_centerstring;
	s32 y = scr_center_lines <= 4 ? vid.height * 0.35 : 48 * uiscale;
	drawlayer = lyr_centerprint.value;
	do{
		s32 l = 0;
		for(; l<(s32)(vid.width/(8*uiscale)); l++) // scan width
			if(start[l] == '\n' || !start[l])
				break;
		s32 x = (vid.width - l * 8 * uiscale) / 2;
		for(s32 j = 0; j < l; j++, x += 8 * uiscale){
			Draw_CharacterScaled(x, y, start[j], uiscale,
					scr_saturntext.value);
			if(!remaining--){drawlayer = lyr_main.value; return;}
		}
		y += 8 * uiscale;
		while(*start && *start != '\n')
			start++;
		if(!*start)
			break;
		start++; // skip the \n
	}while(1);
	drawlayer = lyr_main.value;
}

void SCR_CheckDrawCenterString()
{
	if(scr_center_lines > scr_erase_lines)
		scr_erase_lines = scr_center_lines;
	scr_centertime_off -= host_frametime;
	if((scr_centertime_off <= 0 && !cl.intermission)
		|| key_dest != key_game)
		return;
	SCR_DrawCenterString();
}

static void SCR_CalcRefdef() // Must be called whenever vid changes
{ // Internal use only
	vid.recalc_refdef = 0;
	Sbar_CalcPos();
	Sbar_Changed(); // force the status bar to redraw
	if(scr_viewsize.value < 30) // bound viewsize
		Cvar_Set("viewsize", "30");
	if(scr_viewsize.value > 120)
		Cvar_Set("viewsize", "120");
	if(scr_fov.value < 10) // bound field of view
		Cvar_Set("fov", "10");
	if(scr_fov.value > 170)
		Cvar_Set("fov", "170");
	if(scr_zoomfov.value < 10)
		Cvar_Set("zoom_fov", "10");
	if(scr_zoomfov.value > 170)
		Cvar_Set("zoom_fov", "170");
	f32 zoom = cl.zoom * cl.zoom * (3 - 2 * cl.zoom); // smoothstep
	r_refdef.basefov = scr_fov.value +
		(scr_zoomfov.value - scr_fov.value) * zoom;
	r_refdef.fov_x = r_refdef.basefov;
	if(r_fovmode.value == 1) // fov is for 4:3, widen it like modern ports
		r_refdef.fov_x = atan(tan(r_refdef.basefov / 360 * M_PI) *
			(f32)vid.width / vid.height * 0.75) * 360 / M_PI;
	f32 size = cl.intermission ? 120 : scr_viewsize.value;
	if(size >= 120 || hudstyle != HUD_CLASSIC ||
			(cl.qcvm.extfuncs.CSQC_DrawHud && !cl_nocsqc.value))
		sb_lines = 0; // no status bar at all
	else if(size >= 110)
		sb_lines = 24 * uiscale; // no inventory
	else
		sb_lines = (24 + 16 + 8) * uiscale;
	vrect_t vrect;
	vrect.x = 0; // these calculations mirror those in R_Init()
	vrect.y = 0; // for r_refdef, but take no account of water warping
	vrect.width = vid.width;
	vrect.height = vid.height;
	R_SetVrect(&vrect, &scr_vrect, sb_lines);
	// guard against going from one mode to another that's
	// less than half the vertical resolution
	if(scr_con_current > vid.height)
		scr_con_current = vid.height;
	// notify the refresh of the change
	R_ViewChanged(&vrect, sb_lines, vid.aspect);
}

void SCR_SizeUp_f() // Keybinding command
{
	Cvar_SetValue("viewsize", scr_viewsize.value + 10);
	vid.recalc_refdef = 1;
}

void SCR_SizeDown_f() // Keybinding command
{
	Cvar_SetValue("viewsize", scr_viewsize.value - 10);
	vid.recalc_refdef = 1;
}

static void SCR_ToggleZoom_f()
{ // reverses a zoom under way, else goes to the end it's further from
	if(cl.zoomdir) cl.zoomdir = -cl.zoomdir;
	else cl.zoomdir = cl.zoom > 0.5 ? -1 : 1;
}

static void SCR_ZoomDown_f() { cl.zoomdir = 1; }
static void SCR_ZoomUp_f() { cl.zoomdir = -1; }

void SCR_UpdateZoom()
{ // zoom_speed is the whole way per second, 0 or less is instant
	if(!cl.zoomdir) return;
	f32 step = scr_zoomspeed.value <= 0 ? 1 :
		scr_zoomspeed.value * (cl.time - cl.oldtime);
	cl.zoom = CLAMP(0, cl.zoom + cl.zoomdir * step, 1);
	if(cl.zoom == 0 || cl.zoom == 1) cl.zoomdir = 0;
}

void SCR_Init()
{
	scr_ram = Draw_PicFromWad("ram");
	scr_net = Draw_PicFromWad("net");
	scr_turtle = Draw_PicFromWad("turtle");
	if(scr_initialized) return;
	Cvar_RegisterVariable(&scr_fov);
	Cvar_RegisterVariable(&scr_viewsize);
	Cvar_RegisterVariable(&scr_conspeed);
	Cvar_RegisterVariable(&scr_showram);
	Cvar_RegisterVariable(&scr_showturtle);
	Cvar_RegisterVariable(&scr_showpause);
	Cvar_RegisterVariable(&scr_centertime);
	Cvar_RegisterVariable(&scr_printspeed);
	Cvar_RegisterVariable(&scr_showfps);
	Cvar_RegisterVariable(&scr_showspeed);
	Cvar_RegisterVariable(&scr_showspeed_ofs);
	Cvar_RegisterVariable(&scr_sbaralpha); // only affects CSQC HUDs
	Cvar_RegisterVariable(&scr_sbarscale); // only affects CSQC HUDs
	Cvar_RegisterVariable(&scr_qchudscale); // only affects CSQC HUDs
	Cvar_RegisterVariable(&scr_hudstyle);
	Cvar_RegisterVariable(&scr_centermenus);
	Cvar_SetCallback(&scr_hudstyle, SCR_HUDStyle_f);
	Cmd_AddCommand("screenshot", SCR_ScreenShot_f);
	Cmd_AddCommand("sizeup", SCR_SizeUp_f);
	Cmd_AddCommand("sizedown", SCR_SizeDown_f);
	Cvar_RegisterVariable(&scr_zoomfov);
	Cvar_RegisterVariable(&scr_zoomspeed);
	Cmd_AddCommand("togglezoom", SCR_ToggleZoom_f);
	Cmd_AddCommand("+zoom", SCR_ZoomDown_f);
	Cmd_AddCommand("-zoom", SCR_ZoomUp_f);
	scr_initialized = 1;
}

void SCR_DrawFPS()
{ // -- johnfitz
	static f64 oldtime = 0;
	static f64 lastfps = 0;
	static s32 oldframecount = 0;
	if(con_forcedup){
		oldtime = realtime;
		oldframecount = r_framecount;
		lastfps = 0;
		return;
	}
	f64 elapsed_time = realtime - oldtime;
	s32 frames = r_framecount - oldframecount;
	if(elapsed_time < 0 || frames < 0){
		oldtime = realtime;
		oldframecount = r_framecount;
		return;
	}
	if(elapsed_time > 0.75){ // update value every 3/4 second
		lastfps = frames / elapsed_time;
		oldtime = realtime;
		oldframecount = r_framecount;
	}
	if(scr_showfps.value && scr_viewsize.value < 130 && lastfps){
		c8 st[16];
		if(scr_showfps.value > 0.f)
			sprintf(st, "%4.0f fps", lastfps);
		else
			sprintf(st, "%.2f ms", 1000.f / lastfps);
		s32 x = vid.width - (strlen(st) * 8 * uiscale);
		Draw_StringScaled(x, 0, st, uiscale);
	}
}

static void SCR_DrawSpeed()
{ // the fastest horizontal speed of each 20th of a second, under the
  // crosshair -- Ironwail
	static f32 maxspeed, shown = -1;
	static f64 lasttime;
	if(cl.intermission || CL_InCutscene() || scr_viewsize.value >= 130
			|| con_forcedup)
		return;
	if(lasttime > realtime){
		lasttime = 0;
		shown = -1;
		maxspeed = 0;
	}
	f32 speed = sqrtf(cl.velocity[0] * cl.velocity[0]
			+ cl.velocity[1] * cl.velocity[1]);
	maxspeed = q_max(maxspeed, speed);
	if(scr_showspeed.value && shown >= 0){
		c8 st[16];
		snprintf(st, sizeof(st), "%d", (s32)shown);
		s32 x = scr_vrect.x + scr_vrect.width / 2 + cl_crossx.value
			- strlen(st) * 4 * uiscale;
		s32 y = scr_vrect.y + scr_vrect.height / 2 + cl_crossy.value
			+ (4 + scr_showspeed_ofs.value) * uiscale;
		x = CLAMP(0, x, (s32)(vid.width - strlen(st) * 8 * uiscale));
		y = CLAMP(0, y, (s32)(vid.height - 8 * uiscale));
		drawlayer = lyr_crosshair.value;
		Draw_StringScaled(x, y, st, uiscale);
		drawlayer = lyr_main.value;
	}
	if(realtime - lasttime >= 0.05){
		lasttime = realtime;
		shown = maxspeed;
		maxspeed = 0;
	}
}

static void SCR_DrawKeySequence()
{ // the keys typed so far of a bind #keys, over the crosshair
	c8 *st = Key_TypedSequence();
	if(!st[0]) return;
	s32 x = scr_vrect.x + scr_vrect.width / 2 + cl_crossx.value
		- (s32)strlen(st) * 4 * uiscale;
	s32 y = scr_vrect.y + scr_vrect.height / 2 + cl_crossy.value
		- 14 * uiscale;
	drawlayer = lyr_crosshair.value;
	Draw_StringScaled(q_max(x, 0), q_max(y, 0), st, uiscale);
	drawlayer = lyr_main.value;
}

void SCR_DrawRam()
{
	if(!scr_showram.value || !r_cache_thrash)
		return;
	drawlayer = lyr_menu.value;
	Draw_PicScaled(scr_vrect.x + 32*uiscale, scr_vrect.y, scr_ram, uiscale);
	drawlayer = lyr_main.value;
}

void SCR_DrawTurtle()
{
	static s32 count;
	if(!scr_showturtle.value)
		return;
	if(host_frametime < 0.1){
		count = 0;
		return;
	}
	count++;
	if(count < 3)
		return;
	drawlayer = lyr_menu.value;
	Draw_PicScaled(scr_vrect.x, scr_vrect.y, scr_turtle, uiscale);
	drawlayer = lyr_main.value;
}

void SCR_DrawNet()
{
	if(realtime - cl.last_received_message < 0.3 || cls.demoplayback ||
			cls.state == ca_disconnected)
		return;
	drawlayer = lyr_menu.value;
	Draw_PicScaled(scr_vrect.x + 64*uiscale, scr_vrect.y, scr_net, uiscale);
	drawlayer = lyr_main.value;
}

void SCR_DrawPause()
{
	if(!scr_showpause.value || !cl.paused) // turn off for screenshots
		return;
	qpic_t *pic = Draw_CachePic("gfx/pause.lmp");
	drawlayer = lyr_menu.value;
	Draw_TransPicScaled((vid.width - pic->width * uiscale) / 2,
		       (vid.height - 48 * uiscale - pic->height * uiscale) / 2,
		       pic, uiscale);
	drawlayer = lyr_main.value;
}

void SCR_DrawLoading()
{
	if(!scr_drawloading)
		return;
	qpic_t *pic = Draw_CachePic("gfx/loading.lmp");
	drawlayer = lyr_menu.value;
	Draw_TransPicScaled((vid.width - pic->width * uiscale) / 2,
		       (vid.height - 48 * uiscale - pic->height * uiscale) / 2,
		       pic, uiscale);
	drawlayer = lyr_main.value;
}

static void SCR_DrawDisc()
{ // id's showed around each file read, which are too quick now to see it,
  // so it stays up over the plaque or console for the whole load
	drawlayer = lyr_menu.value;
	Draw_TransPicScaled(vid.width - draw_disc->width * uiscale, 0,
			draw_disc, uiscale);
	drawlayer = lyr_main.value;
}

void SCR_SetUpToDrawConsole()
{
	Con_CheckResize();
	if(scr_drawloading)
		return;	// never a console with loading plaque
	con_forcedup = !cl.worldmodel || cls.signon != SIGNONS; // height
	static f32 scr_conlines; // lines of console to display
	if(con_forcedup){
		scr_conlines = vid.height; // full screen
		scr_con_current = scr_conlines;
	}else if(key_dest == key_console)
		scr_conlines = vid.height / 2; // half screen
	else
		scr_conlines = 0; // none visible
	if(scr_conlines < scr_con_current){
		scr_con_current -= scr_conspeed.value * host_frametime
			* (vid.height/200);
		if(scr_conlines > scr_con_current)
			scr_con_current = scr_conlines;

	}else if(scr_conlines > scr_con_current){
		scr_con_current += scr_conspeed.value * host_frametime
			* (vid.height/200);
		if(scr_conlines < scr_con_current)
			scr_con_current = scr_conlines;
	}
	if(clearconsole++ < vid.numpages){
		Draw_TileClear(0, (s32)scr_con_current, vid.width,
			       vid.height - (s32)scr_con_current);
		Sbar_Changed();
	}else if(clearnotify++ < vid.numpages){
		Draw_TileClear(0, 0, vid.width, con_notifylines);
	}else
		con_notifylines = 0;
}

void SCR_DrawConsole()
{
	if(scr_con_current){
		Con_DrawConsole(scr_con_current);
		clearconsole = 0;
	}else
		if(key_dest == key_game || key_dest == key_message)
			Con_DrawNotify(); // only draw notify in game
}

void SCR_ScreenShot_f()
{
	c8 bmpname[80];
	c8 checkname[MAX_OSPATH*2];
	strcpy(bmpname, "quake00.bmp"); // find a file name to save it to
	s32 i = 0;
	for(; i <= 99; i++){
		bmpname[5] = i / 10 + '0';
		bmpname[6] = i % 10 + '0';
		sprintf(checkname, "%s/%s", com_gamedir, bmpname);
		if(Sys_FileTime(checkname) == -1)
			break; // file doesn't exist
	}
	if(i == 100){
		Con_Printf("SCR_ScreenShot_f: Couldn't create a BMP file\n");
		return;
	}
	snprintf(scrshot_name,sizeof(scrshot_name),"%s/%s",com_gamedir,bmpname);
}

void SCR_BeginLoadingPlaque()
{ // the reconnect after map, load or connect and a demo's serverinfo call it
  // again partway through a load: keep the time the load began
	if(!scr_loadstart || cls.state != ca_connected
			|| cls.signon == SIGNONS)
		scr_loadstart = Sys_DoubleTime();
	S_StopAllSounds();
	if(cls.state != ca_connected || cls.signon != SIGNONS)
		return;
	Con_ClearNotify(); // redraw with no console and the loading plaque
	scr_centertime_off = 0;
	scr_con_current = 0;
	scr_drawloading = 1;
	Sbar_Changed();
	SCR_UpdateScreen();
#ifdef __EMSCRIPTEN__ // let the browser show it before the loading
	emscripten_sleep(0);
#endif
	scr_drawloading = 0;
	scr_disabled_for_loading = 1;
	scr_disabled_time = realtime;
}

void SCR_EndLoadingPlaque()
{
	scr_disabled_for_loading = 0;
	scr_loadstart = 0;
	Con_ClearNotify();
}

void SCR_MinLoadTime()
{ // stretch the load to cl_minloadtime seconds as on a slow PC, where the
  // client's precaching ends, before the player spawns: the plaque or
  // console stays up, sounds are stopped, music plays on its own thread
	// 10 s at most, well under SCR_UpdateScreen's 60 s load failed timeout
	f64 end = scr_loadstart + CLAMP(0, cl_minloadtime.value, 10);
	if(!scr_loadstart || cls.timedemo)
		end = 0;
	scr_loadstart = 0;
	while(Sys_DoubleTime() < end){
		SDL_PumpEvents(); // keys wait in the queue, as in DOS
		CL_KeepaliveMessage(); // as the precaching does
#ifdef __EMSCRIPTEN__ // SDL_Delay spins without SDL's sleeps, see main
		emscripten_sleep(10);
#else
		SDL_Delay(10);
#endif
	}
}

void SCR_DrawNotifyString()
{
	c8 *start = scr_notifystring;
	s32 y = vid.height * 0.35;
	do{
		s32 l = 0;
		for(; l < 40; l++) // scan the width of the line
			if(start[l] == '\n' || !start[l])
				break;
		s32 x = (vid.width - l * 8 * uiscale) / 2;
		for(s32 j = 0; j < l; j++, x += 8 * uiscale)
			Draw_CharacterScaled(x, y, start[j], uiscale, 0);
		y += 8 * uiscale;
		while(*start && *start != '\n')
			start++;
		if(!*start)
			break;
		start++; // skip the \n
	}while(1);
}

s32 SCR_ModalMessage(c8 *text, s32 adj) // Displays a text string in the center
{ // of the screen and waits for a Y or N keypress.
	if(cls.state == ca_dedicated)
		return 1;
	scr_notifystring = text;
	scr_drawdialog = 1;
	f32 oldcvar = lyr_centerprint.value; // so that the message gets drawn
	Cvar_SetValue("lyr_centerprint", 2); // over the menu backgroung
	SCR_UpdateScreen();
	Cvar_SetValue("lyr_centerprint", oldcvar);
	scr_drawdialog = 0;
	S_ClearBuffer(); // so dma doesn't loop current sound
	// CyanBun96: pressing Enter in the main single player menu triggers an
	// Enter press in this loop, that's why we have to check thrice for a
	// single press
	s32 pressedEnter = adj;
	s32 pressedM1 = adj;
	bool olddisabled = scr_disabled_for_loading; // a Con_Printf from the
	scr_disabled_for_loading = 1; // input would redraw without the dialog
	Key_ClearStates(); // the game won't see the held keys' releases, so the
	key_modal = 1; // click that brought this up would fire until the next
	do{
		key_lastpress = 0;
		Sys_SendKeyEvents();
#ifdef __EMSCRIPTEN__
		emscripten_sleep(0);
#endif
		pressedEnter += key_lastpress == K_ENTER;
		pressedM1 += (key_lastpress == K_MOUSE1 && ui_mouse.value);
	}while(key_lastpress != 'y' && key_lastpress != 'n'
		&& key_lastpress != K_ESCAPE && pressedEnter < 3 && pressedM1<3
		&& !(key_lastpress == K_MOUSE2 && ui_mouse.value));
	key_modal = 0;
	scr_disabled_for_loading = olddisabled;
	SCR_UpdateScreen();
	return key_lastpress == 'y' || key_lastpress == K_ENTER
		|| (key_lastpress == K_MOUSE1 && ui_mouse.value);
}

static void SCR_ClearAroundView()
{ // the view paints all of its own rectangle, if there's a view at all
	if(con_forcedup){
		Draw_TileClear(0, 0, vid.width, vid.height);
		return;
	}
	s32 top = scr_vrect.y, bottom = top + scr_vrect.height;
	s32 left = scr_vrect.x, right = left + scr_vrect.width;
	Draw_TileClear(0, 0, vid.width, top);
	Draw_TileClear(0, bottom, vid.width, vid.height - bottom);
	Draw_TileClear(0, top, left, scr_vrect.height);
	Draw_TileClear(right, top, vid.width - right, scr_vrect.height);
}

void SCR_UpdateScreen() // This is called every frame,
{ // and can also be called explicitly to flush text to the screen.
	static f32 oldscr_viewsize;
	if(scr_disabled_for_loading){
		if(realtime - scr_disabled_time > 60){
			scr_disabled_for_loading = 0;
			Con_Printf("load failed.\n");
		}else
			return;
	}
	if(cls.state == ca_dedicated || !scr_initialized || !con_initialized)
		return;
	if(scr_viewsize.value != oldscr_viewsize){
		oldscr_viewsize = scr_viewsize.value;
		vid.recalc_refdef = 1;
	}
	static f32 oldscreensize, oldfov, oldzoomfov, oldzoom;
	if(oldfov != scr_fov.value || oldzoomfov != scr_zoomfov.value
			|| oldzoom != cl.zoom){ // check for vid changes
		oldfov = scr_fov.value;
		oldzoomfov = scr_zoomfov.value;
		oldzoom = cl.zoom;
		vid.recalc_refdef = 1;
	}
	if(oldscreensize != scr_viewsize.value){
		oldscreensize = scr_viewsize.value;
		vid.recalc_refdef = 1;
	}
	if(vid.recalc_refdef){ // something changed, so reorder the screen
		SCR_CalcRefdef();
	}
	// do 3D refresh drawing, and then update the screen
	Sbar_Changed();
	SCR_SetUpToDrawConsole();
	SCR_ClearAroundView();
	SCR_EraseCenterString();
	V_RenderView(); // stay mapped in for linear writes all the time
	if(scr_drawdialog){
		Sbar_Draw();
		fadescreen = 1;
		drawlayer = lyr_centerprint.value;
		SCR_DrawNotifyString();
		drawlayer = lyr_main.value;
	}else if(scr_drawloading){
		SCR_DrawLoading();
		Sbar_Draw();
		SCR_DrawDisc();
	}else if(cl.intermission == 1 && key_dest == key_game){
		Sbar_IntermissionOverlay();
	}else if(cl.intermission == 2 && key_dest == key_game){
		Sbar_FinaleOverlay();
		SCR_CheckDrawCenterString();
	}else if(cl.intermission == 3 && key_dest == key_game){
		SCR_CheckDrawCenterString();
	}else{
		SCR_DrawRam();
		SCR_DrawNet();
		SCR_DrawTurtle();
		SCR_DrawPause();
		SCR_CheckDrawCenterString();
		if(cls.sellscreen) SCR_DrawSellScreen();
		else Sbar_Draw();
		SCR_DrawConsole();
		M_Draw();
		SCR_DrawFPS();
		SCR_DrawSpeed();
		SCR_DrawKeySequence();
		if(cls.state == ca_connected && cls.signon != SIGNONS)
			SCR_DrawDisc(); // signing on, over the full console
	}
	V_UpdatePalette();
	VID_Update();
}

void SCR_HUDStyle_f(cvar_t *cvar)
{ // Updates hudstyle variable and invalidates refdef when scr_hudstyle changes
	s32 val = (s32) cvar->value;
	hudstyle = (hudstyle_t) CLAMP(0, val, (s32) HUD_COUNT - 1);
	vid.recalc_refdef = 1;
}
