#include "quakedef.h"

static SDL_Renderer *renderer;
static SDL_Surface *argbbuffer;
static SDL_Texture *texture;
static SDL_Rect blitRect;
static u8 *screenpixels;
static u8 *toppixels;
static u8 *uipixels;
static u8 *sbarpixels;
static SDL_PixelFormat window_format;
static SDL_Palette *sdlpals[4]; // indexed like scrbuffs
static u32 pallut[4][256]; // the same palettes in window_format
// GPU renderers since SDL 3.4 take the 8-bit layers as they are and look the
// palette up themselves, which saves the conversion and 3/4 of the upload.
// The overlays go on top with 255 transparent in their palettes.
static SDL_Texture *idxtex[3]; // world, top, ui, NULL to convert on the CPU
static SDL_Palette *idxpals[3]; // top and ui, the world uses sdlpals[0]
static u8 idxrows[3][MAXHEIGHT]; // overlay rows the textures hold drawings in
static bool idxany[3]; // anything drawn in the overlay textures
// scr_uixscale and scr_uiyscale stretch the ui and sbar layers here, SDL's
// scaled blits of colour-keyed 8-bit surfaces go through its slow generic loop
static struct {
	u32 x0, x1, y0, y1; // the part of the screen the layers cover
	u16 x[MAXWIDTH], y[MAXHEIGHT]; // the source column and row of each
} vid_str;
static u8 *uiscaledpixels; // the stretched ui layer
static u8 uiscaledrows[MAXHEIGHT]; // its rows that hold a drawing
static u8 sbarmap[256]; // the sbar palette's indices in the world palette
static bool sbarmapok;
static s32 renderscale;
static s32 scalemode;
// what a mode test from the video menu returns to
static s32 testwidth, testheight, testwinmode, testwinw, testwinh;
static u32 testuiscale;

void VID_CalcScreenDimensions(cvar_t *cvar);
void VID_AllocBuffers();
void VID_VidFullscreenCommand_f();

s32 VID_GetConfigCvar(FILE *file, const c8 *cvname)
{
	// CyanBun96: _vid_default_mode_win gets read from config.cfg only after
	// video is initialized. To avoid creating a window and textures just to
	// destroy them right away and only then replace them with valid ones,
	// this function reads the default mode independently of the cvar status
	if(!file) return -2;
	c8 line[256];
	s32 ret = -1, len = strlen(cvname);
	rewind(file);
	while(fgets(line, sizeof(line), file)){
		c8 *p = line;
		while(*p == ' ' || *p == '\t') ++p;
		if(strncmp(p, cvname, len) || (p[len] != ' ' && p[len] != '\t'))
			continue; // not this cvar, or a bind/alias mentioning it
		c8 *start = strchr(p + len, '"');
		if(start){
			c8 *end = strchr(start + 1, '"');
			if(end){
				*end = '\0';
				ret = atoi(start + 1);
				break;
			}
		}
	}
	if(ret != -1) printf("%s: %d\n", cvname, ret);
	else printf("%s not found in config.cfg\n", cvname);
	return ret;
}

s32 VID_DetermineMode(s32 win)
{
	for(s32 i = 0; i < NUM_OLDMODES; ++i){
		if((i > 2 ? !win : win) && vid.width == oldmodes[i * 2]
				&& vid.height == oldmodes[i * 2 + 1])
			return i;
	}
	return -1;
}

void VID_SetPalette(u8 *palette, SDL_Surface *dest)
{
	SDL_Color colors[256];
	s32 l = dest == screentop ? 1 : dest == screenui ? 2
		: dest == screensbar ? 3 : 0;
	const SDL_PixelFormatDetails *fmt =
		SDL_GetPixelFormatDetails(window_format);
	for(s32 i = 0; i < 256; ++i){
		colors[i].r = *palette++;
		colors[i].g = *palette++;
		colors[i].b = *palette++;
		colors[i].a = 255;
		pallut[l][i] = SDL_MapRGB(fmt, 0, colors[i].r, colors[i].g,
				colors[i].b);
	}
	SDL_SetPaletteColors(sdlpals[l], colors, 0, 256);
	if(l == 0 || l == 3) sbarmapok = false;
	if(l == 1 || l == 2){
		if(!idxpals[l] && !(idxpals[l] = SDL_CreatePalette(256)))
			return;
		colors[255].a = 0;
		SDL_SetPaletteColors(idxpals[l], colors, 0, 256);
	}
}

#ifdef SDL_PLATFORM_DOS
// SDL's page flips wait for the retrace on real cards (VBE 4F07h BL=80h),
// its direct framebuffer path draws to the shown page, no flips, no waits
static cvar_t vid_vsync = {.name = "vid_vsync", .string = "1", .flags = 1};
static s32 vsyncstart; // the hint is read once, as the mode is set

static void VID_VSync_f(SDL_UNUSED cvar_t *cvar)
{ // a +vid_vsync on the command line decides every start, see VID_Init
	if((vid_vsync.value != 0) != vsyncstart
			&& !COM_CheckParm("+vid_vsync"))
		Con_Printf("vid_vsync takes effect at the next start\n");
}

static bool VID_DOSMode(s32 w, s32 h, bool set)
{ // every window is a VESA mode, there's no desktop: the smallest that the
  // picture fits in, the closest shape first, then the fewest bits, as video
  // memory takes only some 45 MB/s on real cards (8 bits, like DOS Quake)
	s32 n = 0;
	SDL_DisplayMode **m = SDL_GetFullscreenDisplayModes(
			SDL_GetPrimaryDisplay(), &n), *best = 0;
	f32 bestd = 0;
	for(s32 i = 0; i < n; ++i){ // a size's last mode has the fewest bits
		f32 d = fabsf((f32)m[i]->w / m[i]->h - (f32)w / h);
		if(m[i]->w < w || m[i]->h < h
		|| SDL_BITSPERPIXEL(m[i]->format) < 8
		|| (best && (d > bestd || (d == bestd
			&& m[i]->w * m[i]->h > best->w * best->h))))
			continue;
		best = m[i];
		bestd = d;
	}
	bool found = best;
	if(best && set){
		SDL_SetWindowFullscreenMode(window, best);
		SDL_SetWindowFullscreen(window, 1);
	}else if(set) Con_Printf("No video mode for %dx%d\n", w, h);
	SDL_free(m);
	return found;
}

static void VID_DOSPalette()
{ // 8-bit modes show the world palette: the frame maps the overlays to it,
  // the texture and window surface share it, so SDL copies indices as they
  // are, and its DOS driver loads the DAC from the window surface's. That's
  // new at each mode change, whose size event makes the renderer get it too
	if(!SDL_ISPIXELFORMAT_INDEXED(window_format)) return;
	SDL_SetSurfacePalette(argbbuffer, sdlpals[0]);
	SDL_SetTexturePalette(texture, sdlpals[0]);
	SDL_Surface *s = SDL_GetWindowSurface(window);
	if(s) SDL_SetSurfacePalette(s, sdlpals[0]);
}
#endif

void VID_SetWindowed()
{
#ifdef SDL_PLATFORM_DOS
	VID_DOSMode(vid.width * renderscale, vid.height * renderscale, 1);
	return;
#endif
#ifdef SDL_PLATFORM_ANDROID // the window is the whole screen either way,
	SDL_SetWindowFullscreenMode(window, 0); // but this hides the bars
	SDL_SetWindowFullscreen(window, 1);
	return;
#endif
	SDL_SetWindowFullscreen(window, 0);
#ifndef __EMSCRIPTEN__ // the page's CSS sizes the canvas, a set size stretches
	SDL_SetWindowSize(window,vid.width*renderscale,vid.height*renderscale);
	SDL_SetWindowPosition(window, SDL_WINDOWPOS_UNDEFINED,
			SDL_WINDOWPOS_UNDEFINED);
#endif
}

void VID_SetFullscreen(s32 w, s32 h)
{
#ifdef SDL_PLATFORM_DOS
	VID_DOSMode(w, h, 1);
	return;
#endif
	s32 moden = -1;
	SDL_DisplayMode *mode = 0;
	SDL_DisplayMode **modes = SDL_GetFullscreenDisplayModes(
			SDL_GetDisplayForWindow(window), &moden);
	for(s32 i = 0; i < moden; ++i){
		if(modes[i]->w == w && modes[i]->h == h){
			mode = modes[i];
			break;
		}}
	if(!mode)Con_Printf("Couldn't find an exclusive fullscreen mode with specified dimensions(%dx%d), using borderless fullscreen\n", w, h);
	else Con_Printf("Setting exclusive fullscreen mode(%dx%d)\n", w, h);
	SDL_SetWindowFullscreenMode(window, mode);
	SDL_SetWindowFullscreen(window, 1);
	SDL_free(modes);
}

void VID_SetBorderless()
{
#ifdef SDL_PLATFORM_DOS // the desktop mode is just SDL's 640x480 default
	VID_DOSMode(vid.width * renderscale, vid.height * renderscale, 1);
	return;
#endif
	SDL_SetWindowFullscreenMode(window, 0);
	SDL_SetWindowFullscreen(window, 1);
}

bool VID_SizeOK(s32 w, s32 h)
{ return w >= 320 && w <= MAXWIDTH && h >= 200 && h <= MAXHEIGHT; }

s32 VID_MaxUIScale()
{ // the biggest scale that fits the 320x200 UI in both directions
	s32 w = vid.width / 320, h = vid.height / 200;
	return w < h ? w : h;
}

void VID_UpdateUIScale(SDL_UNUSED cvar_t *cvar)
{
	if(VID_MaxUIScale() >= scr_uiscale.value && scr_uiscale.value >= 1){
		uiscale = scr_uiscale.value;
		vid.recalc_refdef = 1;
	}else{
		Con_Printf("Invalid UI scale value %d\n",
				(s32)scr_uiscale.value);
		Con_Printf("Max %d for current resolution\n",
				VID_MaxUIScale());
		Cvar_SetValue("scr_uiscale", uiscale);
	}
}

void VID_AutoUIScale()
{ // a locked scale only has to keep fitting
	if(!scr_lockuiscale.value || (s32)uiscale > VID_MaxUIScale())
		uiscale = VID_MaxUIScale();
	Cvar_SetValue("scr_uiscale", uiscale);
}

static void VID_CreateSurfaces()
{
	SDL_Surface **s[4] = {&screen, &screentop, &screenui, &screensbar};
	for(s32 i = 0; i < 4; i++){
		*s[i] = SDL_CreateSurfaceFrom(vid.width, vid.height,
				SDL_PIXELFORMAT_INDEX8, NULL, vid.width);
		sdlpals[i] = SDL_CreateSurfacePalette(*s[i]);
	}
}

static void VID_DestroyIndexedTextures()
{
	for(s32 i = 0; i < 3; i++){
		if(idxtex[i]) SDL_DestroyTexture(idxtex[i]);
		idxtex[i] = NULL;
	}
}

static void VID_CreateIndexedTextures()
{ // SDL's software renderer draws them 3x slower than VID_Composite does
	VID_DestroyIndexedTextures();
#if SDL_VERSION_ATLEAST(3, 4, 0)
	const c8 *name = SDL_GetRendererName(renderer);
	if(!name || !strcmp(name, SDL_SOFTWARE_RENDERER))
		return;
	for(s32 i = 0; i < 3; i++){
		SDL_Texture *t = SDL_CreateTexture(renderer,
			SDL_PIXELFORMAT_INDEX8, SDL_TEXTUREACCESS_STREAMING,
			vid.width, vid.height);
		idxtex[i] = t;
		if(!t || !SDL_SetTexturePalette(t, i ? idxpals[i] : sdlpals[0])
		|| !SDL_SetTextureBlendMode(t, i ? SDL_BLENDMODE_BLEND
			: SDL_BLENDMODE_NONE)
		|| !SDL_SetTextureScaleMode(t, SDL_SCALEMODE_NEAREST)){
			Con_DPrintf("No 8-bit textures: %s\n", SDL_GetError());
			VID_DestroyIndexedTextures();
			return;
		}
	}
	memset(idxrows, 1, sizeof(idxrows)); // new textures hold garbage
#endif
}

void VID_Init()
{
	c8 caption[50];
	Cvar_RegisterVariable(&_windowed_mouse);
	Cvar_RegisterVariable(&_vid_default_mode_win);
	Cvar_RegisterVariable(&vid_mode);
	Cvar_RegisterVariable(&scr_uiscale);
	Cvar_RegisterVariable(&sensitivityyscale);
	Cvar_RegisterVariable(&newoptions);
	Cvar_RegisterVariable(&aspectr);
	Cvar_RegisterVariable(&aspectr_lock);
	Cvar_RegisterVariable(&realwidth);
	Cvar_RegisterVariable(&realheight);
	void(*vid_callback)(cvar_t *) =
		(void(*)(cvar_t *))VID_CalcScreenDimensions;
	Cvar_SetCallback(&aspectr, vid_callback);
	Cvar_SetCallback(&realwidth, vid_callback);
	Cvar_SetCallback(&realheight, vid_callback);
	Cvar_SetCallback(&scr_uiscale, VID_UpdateUIScale);
	Cmd_AddCommand("vid_fullscreen", VID_VidFullscreenCommand_f);
	Cmd_AddCommand("vid_autouiscale", VID_AutoUIScale);
	// Set up display mode(width and height)
	vid.width = 320;
	vid.height = 240;
	s32 winmode = 0;
#ifdef __EMSCRIPTEN__
	// erysdren: emscripten requires windowed mode
	winmode = 1;
#endif
	c8 cfgpath[MAX_OSPATH];
	snprintf(cfgpath, sizeof(cfgpath), "%s/config.cfg", com_gamedir);
	FILE *cfg = fopen(cfgpath, "r");
	if(!cfg) printf("VID_Init: Failed to open %s\n", cfgpath);
	s32 defmode = -1;
	if(!(COM_CheckParm("-width") || COM_CheckParm("-height")
	   || COM_CheckParm("-window") || COM_CheckParm("-fullscreen")
	   || COM_CheckParm("-borderless") || COM_CheckParm("-winsize"))){
		defmode = VID_GetConfigCvar(cfg, "_vid_default_mode_win");
		if(defmode >= 0 && defmode < NUM_OLDMODES){
			vid.width = oldmodes[defmode * 2];
			vid.height = oldmodes[defmode * 2 + 1];
			winmode = defmode < 3;
		}
	}
	s32 confwidth = VID_GetConfigCvar(cfg, "vid_cwidth");
	s32 confheight = VID_GetConfigCvar(cfg, "vid_cheight");
	s32 confwmode = VID_GetConfigCvar(cfg, "vid_cwmode");
	renderscale = VID_GetConfigCvar(cfg, "r_renderscale");
#ifdef SDL_PLATFORM_DOS
	Cvar_RegisterVariable(&vid_vsync);
	Cvar_SetCallback(&vid_vsync, VID_VSync_f);
	vsyncstart = VID_GetConfigCvar(cfg, "vid_vsync") != 0;
	s32 vsyncarg = COM_CheckParm("+vid_vsync"); // this start, not the next
	if(vsyncarg && vsyncarg < com_argc - 1)
		vsyncstart = atoi(com_argv[vsyncarg + 1]) != 0;
	if(!vsyncstart)
		SDL_SetHint(SDL_HINT_DOS_ALLOW_DIRECT_FRAMEBUFFER, "1");
#endif
	if(cfg) fclose(cfg);
	if(renderscale < 1) renderscale = 1;
	if(VID_SizeOK(confwidth, confheight)){
		vid.width = confwidth;
		vid.height = confheight;
		Sys_Printf("Using vid_cwidth x vid_cheight to set mode\n");
	}
	else if(defmode != -1)
		Sys_Printf("Using _vid_default_mode_win to set mode\n");
	s32 pnum;
	if((pnum = COM_CheckParm("-winsize"))){
		if(pnum >= com_argc - 2)
			Sys_Error("VID: -winsize <width> <height>\n");
		vid.width = atoi(com_argv[pnum + 1]);
		vid.height = atoi(com_argv[pnum + 2]);
		if(!vid.width || !vid.height)
			Sys_Error("VID: Bad window width/height\n");
	}
	if((pnum = COM_CheckParm("-width"))){
		if(pnum >= com_argc - 1)
			Sys_Error("VID: -width <width>\n");
		vid.width = atoi(com_argv[pnum + 1]);
		if(!vid.width)
			Sys_Error("VID: Bad window width\n");
	}
	if((pnum = COM_CheckParm("-height"))){
		if(pnum >= com_argc - 1)
			Sys_Error("VID: -height <height>\n");
		vid.height = atoi(com_argv[pnum + 1]);
		if(!vid.height)
			Sys_Error("VID: Bad window height\n");
	}
	if(!VID_SizeOK(vid.width, vid.height))
		Sys_Error("VID: Size must be from 320x200 to %dx%d\n",
				MAXWIDTH, MAXHEIGHT);
	vimmode = COM_CheckParm("-vimmode");
	if(vid.width > 1280 || vid.height > 1024)
		Sys_Printf("vanilla maximum resolution is 1280x1024\n");
	aspectr.value = 1.333333;
	realwidth.value = vid.width*renderscale;
	realheight.value = (s32)(vid.width / aspectr.value + 0.5) * renderscale;
#ifdef SDL_PLATFORM_DOS // a config from another machine can ask for more
	if(!VID_DOSMode(vid.width * renderscale, // than the card has
			vid.height * renderscale, 0)){
		Con_Printf("No video mode for %dx%d, using 320x240\n",
			vid.width * renderscale, vid.height * renderscale);
		realwidth.value = vid.width = 320;
		realheight.value = vid.height = 240;
		renderscale = 1;
	}
#endif
	// the size is in points, with high pixel density the window has as
	// many pixels as the screen gives it, and the picture is scaled by us
	window = SDL_CreateWindow("QrustyQuake", realwidth.value,
		realheight.value,
		SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY);
	if(!window) Sys_Error("Couldn't create window: %s", SDL_GetError());
	window_format = SDL_GetWindowPixelFormat(window); // for VID_SetPalette
	SDL_SetWindowMinimumSize(window, 320, 200);
#ifdef SDL_PLATFORM_DOS // the minimum size sets SDL's mode for the size the
	VID_DOSMode(vid.width * renderscale, // window was made with again
			vid.height * renderscale, 1);
	window_format = SDL_GetWindowPixelFormat(window);
#endif
	VID_CreateSurfaces();
	screen->pixels = screenpixels;
	screenui->pixels = uipixels;
	screensbar->pixels = sbarpixels;
	screentop->pixels = toppixels;
	screen->pitch = vid.width;
	screenui->pitch = vid.width;
	screensbar->pitch = vid.width;
	screentop->pitch = vid.width;
	vid.buffer = screenpixels;
	scrbuffs[0] = screen; scrbuffs[1] = screentop;
	scrbuffs[2] = screenui; scrbuffs[3] = screensbar;
	VID_SetPalette(host_basepal, screen);
	VID_SetPalette(host_basepal, screentop);
	SDL_SetSurfaceColorKey(screentop, 1, 255);
	VID_SetPalette(host_basepal, screenui);
	SDL_SetSurfaceColorKey(screenui, 1, 255);
	VID_SetPalette(host_basepal, screensbar);
	SDL_SetSurfaceColorKey(screensbar, 1, 255);
	renderer = SDL_CreateRenderer(window, NULL);
	if(!renderer)
		Sys_Error("Couldn't create renderer: %s", SDL_GetError());
	// pixels and pitch are filled in by SDL_LockTexture every frame
	argbbuffer = SDL_CreateSurfaceFrom(vid.width*renderscale,
			vid.height*renderscale, window_format, 0, 0);
	texture = SDL_CreateTexture(renderer, window_format,
			SDL_TEXTUREACCESS_STREAMING, vid.width*renderscale,
			vid.height * renderscale);
	if(!texture) Sys_Error("Couldn't create texture: %s", SDL_GetError());
	SDL_SetTextureScaleMode(texture, scalemode);
	VID_CreateIndexedTextures();
	sprintf(caption, "QrustyQuake - Version %4.2f", VERSION);
	SDL_SetWindowTitle(window, (const c8 *)&caption);
	vid.aspect = ((f32)vid.height / (f32)vid.width) * (320.0 / 240.0);
	vid.numpages = 1;
	VID_AllocBuffers(); // allocate z buffer, surface cache and the fbuffer
	s32 win = 0;
	if(COM_CheckParm("-fullscreen") || confwmode == 1)
		VID_SetFullscreen(vid.width*renderscale,vid.height*renderscale);
	else if(COM_CheckParm("-borderless")||confwmode==2)VID_SetBorderless();
	else if(COM_CheckParm("-window") || confwmode == 0 || winmode){
		VID_SetWindowed();
		win = 1;
	}else VID_SetBorderless();
	if(defmode >= 0) vid_modenum = defmode;
	else vid_modenum = VID_DetermineMode(win);
	if(vid_modenum < 0) Con_Printf("WARNING: non-standard video mode\n");
	else Con_Printf("Detected video mode %d\n", vid_modenum);
	Cvar_SetROM("vid_mode", va("%d", vid_modenum));
	SDLWindowFlags = SDL_GetWindowFlags(window);
	realwidth.value = 0;
	VID_CalcScreenDimensions(0);
	memset(scrshot_name, 0, sizeof(scrshot_name));
}

void VID_Shutdown(){ SDL_QuitSubSystem(SDL_INIT_VIDEO); }

void VID_CalcScreenDimensions(SDL_UNUSED cvar_t *cvar)
{
	static u32 scalewidth, scaleheight;
	if(vid.width != scalewidth || vid.height != scaleheight){
		scalewidth = vid.width; // resizing the window keeps the scale
		scaleheight = vid.height;
		VID_AutoUIScale();
	}
	blitRect.x = 0;
	blitRect.y = 0;
	blitRect.w = vid.width;
	blitRect.h = vid.height;
	s32 winW, winH;
	if(realwidth.value == 0 || realheight.value == 0){ // rendered to
		SDL_GetWindowSizeInPixels(window, &winW, &winH);
	}else{
		winW = realwidth.value;
		winH = realheight.value;
	}
	s32 bufW = vid.width * renderscale;
	s32 bufH = vid.height * renderscale;
	f32 bufAspect;
	if(aspectr.value == 0)
		bufAspect = (f32)bufW / bufH;
	else
		bufAspect = aspectr.value;
	Cvar_SetValue("aspectr", bufAspect);
#ifdef SDL_PLATFORM_DOS // the monitor shows any mode 4:3, as vid.aspect
	bufAspect = (f32)winW / winH; // assumes, so the picture fills it
#endif
	s32 destW, destH;
	if((f32)winW / winH > bufAspect){
		// Window is wider than buffer, black bars on sides
		destH = winH;
		destW = (s32)(winH * bufAspect + 0.5);
	}else{
		// Window is taller than buffer, black bars on top/bottom
		destW = winW;
		destH = (s32)(winW / bufAspect + 0.5);
	}
	destRect.x = (winW - destW) / 2; // Center the destination rectangle
	destRect.y = (winH - destH) / 2;
	destRect.w = destW;
	destRect.h = destH;
	Sbar_CalcPos();
}

static struct { // the composite of the frame, see VID_CompositeRuns
	u32 *pixels;
	s32 pitch, rs1;
	const u8 *ui; // screenui's pixels or the stretched copy
	u8 rows[MAXHEIGHT]; // which layers each row has
} vid_comp;

Q_SIL void VID_CompositeRows(u32 *d, s32 pitch, s32 rs, s32 ui, s32 top,
		u32 y0, u32 y1)
{ // world, ui and top layers to window_format in one pass, rs x rs nearest
	const u8 *w = (u8 *)screen->pixels + y0 * vid.width;
	const u8 *u = vid_comp.ui + y0 * vid.width;
	const u8 *t = (u8 *)screentop->pixels + y0 * vid.width;
	const u32 *wl = pallut[0], *tl = pallut[1], *ul = pallut[2];
	u32 width = vid.width; // a local, the u32 stores could change vid
	d += (size_t)pitch * rs * y0;
	for(u32 y = y0; y < y1; ++y){
		u32 *row = d;
		for(u32 x = 0; x < width; ++x){
			u32 c = wl[w[x]];
			if(ui && u[x] != 255) c = ul[u[x]];
			if(top && t[x] != 255) c = tl[t[x]];
			for(s32 k = 0; k < rs; ++k) *row++ = c;
		}
		for(s32 k = 1; k < rs; ++k)
			memcpy(d + k * pitch, d, width * rs * sizeof(u32));
		w += width; u += width; t += width;
		d += pitch * rs;
	}
}

#define COMPFUNC(rs1, ui, top) \
static void VID_Composite##rs1##ui##top(u32 *d, s32 pitch, u32 y0, u32 y1) \
{ VID_CompositeRows(d, pitch, rs1 ? 1 : renderscale, ui, top, y0, y1); }
#define COMPFUNC_LIST(X) X(0, 0, 0) X(0, 0, 1) X(0, 1, 0) X(0, 1, 1) \
	X(1, 0, 0) X(1, 0, 1) X(1, 1, 0) X(1, 1, 1)
COMPFUNC_LIST(COMPFUNC)
#define COMPFUNC_PTR(rs1, ui, top) VID_Composite##rs1##ui##top,
static void (*const compfuncs[8])(u32 *, s32, u32, u32) =
	{COMPFUNC_LIST(COMPFUNC_PTR)};

static u32 VID_RowRun(const u8 *rows, u32 y)
{ // the end of the run of rows that are drawn on as much as row y is
	u32 e = y + 1;
	while(e < vid.height && rows[e] == rows[y]) ++e;
	return e;
}

static void VID_CompositeRuns(u32 y0, u32 y1)
{
	for(u32 y = y0, e; y < y1; y = e){
		e = q_min(VID_RowRun(vid_comp.rows, y), y1);
		compfuncs[vid_comp.rs1 * 4 + vid_comp.rows[y]](vid_comp.pixels,
				vid_comp.pitch, y, e);
	}
}

static void VID_CompositeCmd(SDL_UNUSED void *arg)
{ VID_CompositeRuns(d_bandy0, q_min((u32)d_bandy1, vid.height)); }

static void VID_CompositeFrame()
{ // the render threads take the bands of the frame they just drew
	if(!R_ThreadsAwake()){
		VID_CompositeRuns(0, vid.height);
		return;
	}
	R_RowsAdd(0, vid.height, VID_CompositeCmd, NULL);
	R_ThreadsHelp();
}

static void VID_StretchMaps(const SDL_Rect *r)
{ // SDL's nearest stepping, from the middle of each pixel
	vid_str.x0 = vid_str.x1 = vid_str.y0 = vid_str.y1 = 0;
	if(r->w <= 0 || r->h <= 0) return;
	vid_str.x0 = q_max(r->x, 0);
	vid_str.x1 = q_min(r->x + r->w, (s32)vid.width);
	vid_str.y0 = q_max(r->y, 0);
	vid_str.y1 = q_min(r->y + r->h, (s32)vid.height);
	u32 inc = (vid.width << 16) / r->w;
	for(u32 x = vid_str.x0; x < vid_str.x1; ++x)
		vid_str.x[x] = (inc / 2 + (u32)((s32)x - r->x) * inc) >> 16;
	inc = (vid.height << 16) / r->h;
	for(u32 y = vid_str.y0; y < vid_str.y1; ++y)
		vid_str.y[y] = (inc / 2 + (u32)((s32)y - r->y) * inc) >> 16;
}

static void VID_SbarMap()
{ // as SDL maps 8-bit blits: the same index if the colours match, else nearest
	const SDL_Color *s = sdlpals[3]->colors, *w = sdlpals[0]->colors;
	bool same = !memcmp(s, w, 256 * sizeof(SDL_Color));
	for(s32 i = 0; i < 256; ++i){
		sbarmap[i] = i;
		for(u32 j = 0, best = ~0u; !same && j < 256 && best; ++j){
			s32 r = w[j].r - s[i].r, g = w[j].g - s[i].g,
				b = w[j].b - s[i].b;
			u32 d = r * r + g * g + b * b;
			if(d < best){ best = d; sbarmap[i] = j; }
		}
	}
	sbarmapok = true;
}

static void VID_StretchSbar()
{ // keyed onto the world, the rows from drawn source rows only
	if(!sbarmapok) VID_SbarMap();
	const u8 *s = screensbar->pixels;
	for(u32 y = vid_str.y0; y < vid_str.y1; ++y){
		if(!drawnrows[3][vid_str.y[y]]) continue;
		const u8 *sr = s + vid_str.y[y] * vid.width;
		u8 *d = (u8 *)screen->pixels + y * vid.width;
		for(u32 x = vid_str.x0; x < vid_str.x1; ++x){
			u8 c = sr[vid_str.x[x]];
			if(c != 255) d[x] = sbarmap[c];
		}
	}
}

static void VID_StretchUI()
{ // a layer of the screen's size for the paths that take the layers as is
	const u8 *s = screenui->pixels;
	for(u32 y = 0; y < vid.height; ++y){
		u8 *d = uiscaledpixels + y * vid.width;
		if(y < vid_str.y0 || y >= vid_str.y1
				|| !drawnrows[2][vid_str.y[y]]){
			if(uiscaledrows[y]) memset(d, 255, vid.width);
			uiscaledrows[y] = 0;
			continue;
		}
		const u8 *sr = s + vid_str.y[y] * vid.width;
		memset(d, 255, vid_str.x0);
		for(u32 x = vid_str.x0; x < vid_str.x1; ++x)
			d[x] = sr[vid_str.x[x]];
		memset(d + vid_str.x1, 255, vid.width - vid_str.x1);
		uiscaledrows[y] = 1;
	}
}

static void VID_UploadOverlay(s32 l, const u8 *pixels, const u8 *drawn,
		bool used)
{ // the rows drawn in now and the ones still holding an older drawing
	u8 rows[MAXHEIGHT];
	idxany[l] = false;
	for(u32 y = 0; y < vid.height; ++y){
		rows[y] = (used && drawn[y]) || idxrows[l][y];
		idxrows[l][y] = used && drawn[y];
		idxany[l] |= idxrows[l][y];
	}
	for(u32 y = 0, e; y < vid.height; y = e){
		e = VID_RowRun(rows, y);
		SDL_Rect r = {0, y, vid.width, e - y};
		if(rows[y]) SDL_UpdateTexture(idxtex[l], &r,
				pixels + y * vid.width, vid.width);
	}
}

static void VID_Screenshot()
{
	// wait for the game to actually start before taking the screenshot
	// returning without wiping scrshot_name will try again the next frame
	if(key_dest == key_game && cls.signon != SIGNONS)
		return;
	if(!SDL_SaveBMP(argbbuffer, scrshot_name))
		Con_SafePrintf("Screenshot: couldn't save %s: "
			"%s\n", scrshot_name, SDL_GetError());
	else
		Con_SafePrintf("Wrote %s\n", scrshot_name);
	memset(scrshot_name, 0, sizeof(scrshot_name));
}

void VID_Update()
{
#ifdef SDL_PLATFORM_DOS
	VID_DOSPalette();
#endif
	bool blitscreentop = false;
	bool blitscreenui = false;
	bool blitscreensbar = false;
	if(lyr_main.value==1||lyr_sbar.value==1||lyr_menu.value==1||
		lyr_centerprint.value==1||lyr_console.value==1||
		lyr_notify.value==1||lyr_crosshair.value==1)blitscreentop=true;
	if(lyr_main.value==2||lyr_sbar.value==2||lyr_menu.value==2||
		lyr_centerprint.value==2||lyr_console.value==2||
		lyr_notify.value==2||lyr_crosshair.value==2)blitscreenui=true;
	if(lyr_main.value==3||lyr_sbar.value==3||lyr_menu.value==3||
		lyr_centerprint.value==3||lyr_console.value==3||
		lyr_notify.value==3||lyr_crosshair.value==3)blitscreensbar=true;
	SDL_Rect dst = {0, 0, vid.width*renderscale, vid.height*renderscale};
	static SDL_Rect scRect;
	scRect.w = vid.width * (scr_uixscale.value>0 ? scr_uixscale.value : 1);
	scRect.h = vid.height * (scr_uiyscale.value>0 ? scr_uiyscale.value : 1);
	scRect.x = ((s32)vid.width - scRect.w) / 2;
	scRect.y = ((s32)vid.height - scRect.h) / 2;
	static SDL_Rect scRect2;
	scRect2.w = vid.width * renderscale * (scr_uixscale.value>0 ?
			scr_uixscale.value : 1);
	scRect2.h = vid.height * renderscale * (scr_uiyscale.value>0 ?
			scr_uiyscale.value : 1);
	scRect2.x = ((s32)vid.width*renderscale - scRect2.w) / 2;
	scRect2.y = ((s32)vid.height*renderscale - scRect2.h) / 2;
	u8 *sbrows = drawnrows[3];
	bool scaled = scRect.w != blitRect.w || scRect.h != blitRect.h;
	if(scaled) VID_StretchMaps(&scRect);
	if(blitscreensbar && scaled) VID_StretchSbar();
	else if(blitscreensbar) // unscaled, the other rows are clear
		for(u32 y = 0, e; y < vid.height; y = e){
			e = VID_RowRun(sbrows, y);
			SDL_Rect r = {0, y, vid.width, e - y};
			if(sbrows[y]) SDL_BlitSurfaceScaled(screensbar,
				&r, screen, &r, SDL_SCALEMODE_NEAREST);
		}
	if(fadescreen == 1 && lyr_menu.value != 0) Draw_FadeScreen();
	// nearest sampling and alpha 0 or 1 make the GPU's layering exact,
	// screenshots need the converted pixels
	bool indexed = idxtex[0] && renderscale == 1 && !scrshot_name[0]
		&& scalemode == SDL_SCALEMODE_NEAREST;
	bool composite = SDL_BYTESPERPIXEL(window_format) == 4
		&& (renderscale == 1 || scalemode != SDL_SCALEMODE_LINEAR);
	vid_comp.ui = screenui->pixels;
	const u8 *uirows = drawnrows[2];
	if(blitscreenui && scaled && (indexed || composite)){
		VID_StretchUI();
		vid_comp.ui = uiscaledpixels;
		uirows = uiscaledrows;
	}
	if(indexed){
		SDL_UpdateTexture(idxtex[0], NULL, screen->pixels, vid.width);
		VID_UploadOverlay(1, screentop->pixels, drawnrows[1],
				blitscreentop);
		VID_UploadOverlay(2, vid_comp.ui, uirows, blitscreenui);
	}else
	if(SDL_LockTexture(texture,0, &argbbuffer->pixels, &argbbuffer->pitch)){
		if(composite){ // rows without overlays take the plain loop
			u8 *rows = vid_comp.rows;
			for(u32 y = 0; y < vid.height; ++y)
				rows[y] = (blitscreenui && uirows[y]) * 2
					+ (blitscreentop && drawnrows[1][y]);
			vid_comp.pixels = argbbuffer->pixels;
			vid_comp.pitch = argbbuffer->pitch / 4;
			vid_comp.rs1 = renderscale == 1;
			VID_CompositeFrame();
		}
		else{ // linear filtering at a render scale, or not 32-bit
			SDL_BlitSurfaceScaled(screen, &blitRect, argbbuffer,
					&dst, scalemode);
			if(blitscreenui)
				SDL_BlitSurfaceScaled(screenui, &blitRect,
					argbbuffer, &scRect2, scalemode);
			if(blitscreentop)
				SDL_BlitSurfaceScaled(screentop, &blitRect,
					argbbuffer, &dst, scalemode);
		}
		// the pixels are only valid while locked, and a redraw
		// from the message would lock it again
		if(scrshot_name[0])
			VID_Screenshot();
		SDL_UnlockTexture(texture);
	}else{ printf("Couldn't lock texture %s\n", SDL_GetError()); }
	s32 outw, outh; // only the bars around the picture need clearing
	SDL_GetCurrentRenderOutputSize(renderer, &outw, &outh);
	if(destRect.x > 0 || destRect.y > 0 || destRect.w < outw
			|| destRect.h < outh)
		SDL_RenderClear(renderer);
	if(indexed){
		SDL_RenderTexture(renderer, idxtex[0], NULL, &destRect);
		if(idxany[2])
			SDL_RenderTexture(renderer, idxtex[2], NULL, &destRect);
		if(idxany[1])
			SDL_RenderTexture(renderer, idxtex[1], NULL, &destRect);
	}else
		SDL_RenderTexture(renderer, texture, NULL, &destRect);
	R_ThreadsFrameDone(); // the workers sleep until the next one
	SDL_RenderPresent(renderer);
	if(vid_testingmode && realtime >= vid_testendtime){
		VID_SetMode(vid_realmode, testwidth, testheight, testwinmode);
		if(!testwinmode) SDL_SetWindowSize(window, testwinw, testwinh);
		Cvar_SetValue("scr_uiscale", testuiscale);
		vid_testingmode = 0;
	}
	for(s32 i = 1; i < 4; ++i){ // only the rows that were drawn on
		u8 *rows = drawnrows[i];
		for(u32 y = 0, e; y < vid.height; y = e){
			e = VID_RowRun(rows, y);
			if(rows[y]) memset((u8 *)scrbuffs[i]->pixels
				+ y * vid.width, 255, (e - y) * vid.width);
		}
		memset(rows, 0, vid.height);
	}
}

c8 *VID_GetModeDescription(s32 mode)
{
	static c8 pinfo[40];
	if((mode < 0) || (mode >= NUM_OLDMODES))
		sprintf(pinfo, "Custom fullscreen");
	else if(mode >= 3)
		sprintf(pinfo, "%s fullscreen", modelist[mode]);
	else
		sprintf(pinfo, "%s windowed", modelist[mode]);
	return pinfo;
}

void VID_AllocBuffers()
{
	R_ThreadsSync();
	s32 area = vid.width * (vid.height + 1); // +safety padding line
	screenpixels = realloc(screenpixels, area);
	toppixels = realloc(toppixels, area);
	uipixels = realloc(uipixels, area);
	sbarpixels = realloc(sbarpixels, area);
	uiscaledpixels = realloc(uiscaledpixels, area);
	free(r_warpbuffer); // calloc doesn't touch it until it's used
	r_warpbuffer = calloc(area, 1);
	if(!screenpixels||!toppixels||!uipixels||!sbarpixels||!uiscaledpixels
			||!r_warpbuffer)
		Sys_Error("Not enough memory for video mode");
	D_AllocCutoutBuf(area);
	memset(toppixels, 255, area); // 255 is transparent in the overlays
	memset(uipixels, 255, area);
	memset(uiscaledpixels, 255, area);
	memset(uiscaledrows, 0, sizeof(uiscaledrows));
	memset(sbarpixels, 255, area);
	memset(drawnrows, 0, sizeof(drawnrows));
	screen->pixels = vid.buffer = screenpixels;
	screentop->pixels = toppixels;
	screenui->pixels = uipixels;
	screensbar->pixels = sbarpixels;
	d_pzbuffer_size = 0; // reallocate caches
	D_AllocCaches();
}

void VID_SetMode(s32 modenum, s32 custw, s32 custh, s32 custwinm)
{
	Con_DPrintf("SetMode: %d %dx%d %d\n", modenum, custw, custh, custwinm);
	R_ThreadsIdle(); // the bands are cut for the old size
	if(modenum == vid_modenum && (!custw || !custh))
		return;
	bool olddisabled = scr_disabled_for_loading; // so Con_Printfs don't
	scr_disabled_for_loading = 1; // draw a half-made mode
	u32 oldw = vid.width, oldh = vid.height;
	if(custw && custh){
		vid.width = custw;
		vid.height = custh;
	}else{
		vid.width = oldmodes[modenum * 2];
		vid.height = oldmodes[modenum * 2 + 1];
	}
	vid_modenum = modenum;
#ifdef SDL_PLATFORM_DOS // before the texture, which takes the mode's format
	VID_DOSMode(vid.width * renderscale, vid.height * renderscale, 1);
	window_format = SDL_GetWindowPixelFormat(window); // modes differ in it
#endif
	SDL_DestroySurface(screen);
	SDL_DestroySurface(screentop);
	SDL_DestroySurface(screenui);
	SDL_DestroySurface(screensbar);
	VID_CreateSurfaces();
	scrbuffs[0] = screen; scrbuffs[1] = screentop;
	scrbuffs[2] = screenui; scrbuffs[3] = screensbar;
	SDL_DestroySurface(argbbuffer);
	// pixels and pitch are filled in by SDL_LockTexture every frame
	argbbuffer = SDL_CreateSurfaceFrom(vid.width*renderscale,
			vid.height*renderscale, window_format, 0, 0);
	SDL_DestroyTexture(texture);
	texture = SDL_CreateTexture(renderer, window_format,
		SDL_TEXTUREACCESS_STREAMING, vid.width*renderscale,
		vid.height * renderscale);
	if(!texture) Sys_Error("Couldn't create texture: %s", SDL_GetError());
	SDL_SetTextureScaleMode(texture, scalemode);
	VID_CreateIndexedTextures();
	vid.aspect = ((f32)vid.height / (f32)vid.width) * (320.0 / 240.0);
	screen->pixels = screenpixels;
	screenui->pixels = uipixels;
	screensbar->pixels = sbarpixels;
	screentop->pixels = toppixels;
	screen->pitch = vid.width;
	screenui->pitch = vid.width;
	screensbar->pitch = vid.width;
	screentop->pitch = vid.width;
	vid.buffer = screen->pixels;
	VID_AllocBuffers();
	vid.recalc_refdef = 1;
	VID_SetPalette(worldpalname[0]?worldpal:host_basepal, screen);
	VID_SetPalette(uipalname[0]?uipal:host_basepal, screenui);
	SDL_SetSurfaceColorKey(screenui, 1, 255);
	VID_SetPalette(uipalname[0]?uipal:host_basepal, screensbar);
	SDL_SetSurfaceColorKey(screensbar, 1, 255);
	VID_SetPalette(host_basepal, screentop);
	SDL_SetSurfaceColorKey(screentop, 1, 255);
	refresh_palette++;
	if(!custw || !custh){
		if(modenum <= 2) VID_SetWindowed();
		else VID_SetBorderless();
	}else{
		if(custwinm == 0) VID_SetWindowed();
		else if(custwinm== 1) VID_SetFullscreen(custw*renderscale,
							custh*renderscale);
		else VID_SetBorderless();
	}
	realwidth.value = 0;
	if(!aspectr_lock.value && (vid.width != oldw || vid.height != oldh))
		aspectr.value = 0; // follow the new shape
	VID_CalcScreenDimensions(0);
	Cvar_SetROM("vid_mode", va("%d", vid_modenum));
	scr_disabled_for_loading = olddisabled;
	if(vid_testingmode) return; // the config keeps the mode to return to
	Cvar_SetValue("vid_cwidth", (f32)custw);
	Cvar_SetValue("vid_cheight", (f32)custh);
	Cvar_SetValue("vid_cwmode", (f32)custwinm);
}

void VID_VidSetModeCommand_f()
{
	s32 custw, custh; // keep here for OpenBSD
	switch(Cmd_Argc()){
	default:
	case 1:
		Con_Printf("usage:\n");
		Con_Printf("   vid_setmode <width> <height> <mode>\n");
		Con_Printf("   modes: 0 - windowed\n");
		Con_Printf("          1 - fullscreen\n");
		Con_Printf("          2 - borderless\n");
		return;
	case 4:
		custw = atoi(Cmd_Argv(1));
		custh = atoi(Cmd_Argv(2));
		if(!VID_SizeOK(custw, custh)){
			Con_Printf("320 <= width <= %d\n", MAXWIDTH);
			Con_Printf("200 <= height <= %d\n", MAXHEIGHT);
			return;
		}
		VID_SetMode(-1, custw, custh, atoi(Cmd_Argv(3)));
		break;
	}
}

void VID_VidFullscreenCommand_f()
{
	s32 m = 0;
	switch(Cmd_Argc()){
	default:
	case 1:
		Con_Printf("usage:\n");
		Con_Printf("   vid_fullscreen <mode>\n");
		Con_Printf("   modes: 0 - windowed\n");
		Con_Printf("          1 - fullscreen\n");
		Con_Printf("          2 - borderless\n");
		return;
	case 2:
		m = atoi(Cmd_Argv(1));
		if(!m)
			VID_SetWindowed();
		else if(m == 1)
			VID_SetFullscreen(vid.width * renderscale,
					vid.height * renderscale);
		else{
			VID_SetBorderless();
			m = 2;
		}
		Cvar_SetValue("vid_cwmode", m);
		break;
	}
}

s32 VID_GetWinMode()
{ // 0 - windowed, 1 - exclusive fullscreen, 2 - borderless
	if(!(SDL_GetWindowFlags(window) & SDL_WINDOW_FULLSCREEN)) return 0;
	return SDL_GetWindowFullscreenMode(window) ? 1 : 2;
}

void VID_TestMode(s32 modenum)
{ // VID_Update puts everything back when the time runs out
	vid_realmode = vid_modenum;
	testwidth = vid.width;
	testheight = vid.height;
	testwinmode = VID_GetWinMode();
	SDL_GetWindowSize(window, &testwinw, &testwinh);
	testuiscale = uiscale;
	vid_testingmode = 1;
	vid_testendtime = realtime + 5.0;
	VID_SetMode(modenum, 0, 0, 0);
}

void VID_SetRenderScaleCommand_f(SDL_UNUSED cvar_t *cvar)
{
	if((s32)r_renderscale.value < 1)
		r_renderscale.value = 1;
	if(renderscale == (s32)r_renderscale.value)
		return; // e.g. config.cfg, VID_Init already used it
	renderscale = r_renderscale.value;
	s32 winm = VID_GetWinMode(); // keep the current window mode
	VID_SetMode(VID_DetermineMode(!winm), vid.width, vid.height, winm);
}

void VID_SetScaleModeCommand_f()
{
	s32 i;
	switch(Cmd_Argc()){
	default:
	case 1:
		Con_Printf("valid values:\n");
		Con_Printf("   0 - nearest(default, pixelated)\n");
		Con_Printf("   1 - linear(smooth)\n");
		Con_Printf("   2 - pixelart(pixelated, smoother)\n");
		Con_Printf("   current: %d\n", scalemode);
		return;
	case 2:
		i = atoi(Cmd_Argv(1));
		if(i < 0 || i > 2){
			Con_Printf("valid values:\n");
			Con_Printf("   0 - nearest(default, pixelated)\n");
			Con_Printf("   1 - linear(smooth)\n");
			Con_Printf("   2 - pixelart(pixelated, smoother)\n");
			Con_Printf("   current: %d\n", scalemode);
			return;
		}
		else{
			scalemode = i;
			SDL_SetTextureScaleMode(texture, scalemode);
		}
		break;
	}
}
