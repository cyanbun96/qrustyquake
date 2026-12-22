// Copyright(C) 1996-1997 Id Software, Inc. GPLv3 See LICENSE for details.

#include "quakedef.h"

static f32 con_cursorspeed = 4;
static s32 con_vislines;
static bool con_debuglog;
static f32 con_times[NUM_CON_TIMES];
static s32 con_x; // offset in current line for next print

void Con_ToggleConsole_f()
{
	if(key_dest == key_console){
		if(cls.state == ca_connected){
			key_dest = key_game;
			key_lines[edit_line][1] = 0; // clear any typing
			key_linepos = 1;
		}else{ M_Menu_Main_f(); }
	}else key_dest = key_console;
	SCR_EndLoadingPlaque();
	memset(con_times, 0, sizeof(con_times));
}

void Con_Clear_f()
{ if(con_text) memset(con_text, ' ', CON_TEXTSIZE); }
void Con_ClearNotify()
{ memset(con_times, 0, sizeof(con_times)); }
void Con_MessageMode_f()
{ key_dest = key_message; team_message = 0; }
void Con_MessageMode2_f()
{ key_dest = key_message; team_message = 1; }

void Con_CheckResize()
{ // If the line width has changed, reformat the buffer.
	c8 tbuf[CON_TEXTSIZE];
	s32 width = vid.width / 8;
	if(uiscale) width /= uiscale;
	width -= 2; // one column of margin on each side
	if(width == con_linewidth) return;
	if(width < 1){	// video hasn't been initialized yet
		width = 38;
		con_linewidth = width;
		con_totallines = CON_TEXTSIZE / con_linewidth;
		memset(con_text, ' ', CON_TEXTSIZE);
	}else{
		s32 oldwidth = con_linewidth;
		con_linewidth = width;
		s32 oldtotallines = con_totallines;
		con_totallines = CON_TEXTSIZE / con_linewidth;
		s32 numlines = oldtotallines;
		if(con_totallines < numlines) numlines = con_totallines;
		s32 numchars = oldwidth;
		if(con_linewidth < numchars) numchars = con_linewidth;
		memcpy(tbuf, con_text, CON_TEXTSIZE);
		memset(con_text, ' ', CON_TEXTSIZE);
		for(s32 i = 0; i < numlines; i++){
		for(s32 j = 0; j < numchars; j++){
			con_text[(con_totallines - 1 - i) * con_linewidth + j] =
				tbuf[((con_current - i + oldtotallines) %
						oldtotallines) * oldwidth + j];
		}}
		Con_ClearNotify();
	}
	con_backscroll = 0;
	con_current = con_totallines - 1;
}

static void Con_Dump_f()
{ // the console's text to condump.txt or the name given -- johnfitz
	c8 rel[MAX_OSPATH], name[MAX_OSPATH * 2];
	SDL_strlcpy(rel, Cmd_Argc() > 1 ? Cmd_Argv(1) : "condump",
			sizeof(rel));
	if(!rel[0] || strstr(rel, "..") || strpbrk(rel, "/\\:")){
		Con_Printf("condump [filename] : not a path, it goes in %s\n",
				COM_SkipPath(com_gamedir));
		return; // a server can stuffcmd this
	}
	COM_AddExtension(rel, ".txt", sizeof(rel));
	snprintf(name, sizeof(name), "%s/%s", com_gamedir, rel);
	FILE *f = fopen(name, "w");
	if(!f){
		Con_Printf("ERROR: couldn't open file %s.\n", rel);
		return;
	}
	s32 l = con_current - con_totallines + 1;
	for(; l < con_current; l++){ // skip the empty lines at the start
		const c8 *line = con_text
			+ (l % con_totallines) * con_linewidth;
		s32 x = 0;
		while(x < con_linewidth && line[x] == ' ') x++;
		if(x < con_linewidth) break;
	}
	for(; l <= con_current; l++){
		const c8 *line = con_text
			+ (l % con_totallines) * con_linewidth;
		s32 n = con_linewidth;
		while(n > 0 && line[n - 1] == ' ')
			n--; // and the spaces at the end
		for(s32 x = 0; x < n; x++)
			fputc(line[x] & 0x7f, f);
		fputc('\n', f);
	}
	fclose(f);
	Con_Printf("Dumped console text to %s.\n", rel);
}

void Con_Init()
{
	c8 temp[MAX_OSPATH];
	c8 *t2 = "qconsole.log";
	con_debuglog = COM_CheckParm("-condebug");
	if(con_debuglog){
		snprintf(temp, sizeof(temp), "%s/%s", com_gamedir, t2);
		SDL_RemovePath(temp);
	}
	con_text = Hunk_AllocName(CON_TEXTSIZE, "context");
	memset(con_text, ' ', CON_TEXTSIZE);
	con_linewidth = -1;
	Con_CheckResize();
	Con_Printf("Console initialized.\n");
	Cvar_RegisterVariable(&con_notifytime);
	Cvar_RegisterVariable(&con_notifycenter);
	Cvar_RegisterVariable(&con_logcenterprint);
	Cmd_AddCommand("toggleconsole", Con_ToggleConsole_f);
	Cmd_AddCommand("messagemode", Con_MessageMode_f);
	Cmd_AddCommand("messagemode2", Con_MessageMode2_f);
	Cmd_AddCommand("clear", Con_Clear_f);
	Cmd_AddCommand("condump", Con_Dump_f);
	con_initialized = 1;
}

//johnfitz-returns a bar of the desired length, but never wider than the console
//includes a newline, unless len >= con_linewidth.
const c8 *Con_Quakebar(s32 len)
{
	static c8 bar[42];
	len = q_min(len, (s32)sizeof(bar) - 2);
	len = q_min(len, con_linewidth);
	bar[0] = '\35';
	for(s32 i = 1; i < len - 1; i++)
		bar[i] = '\36';
	bar[len-1] = '\37';
	if(len < con_linewidth){
		bar[len] = '\n';
		bar[len+1] = 0;
	}
	else
		bar[len] = 0;
	return bar;
}

void Con_LogCenterPrint(const c8 *str)
{
	static c8 con_lastcenterstring[MAXPRINTMSG];
	if(!strcmp(str, con_lastcenterstring))
		return; //ignore duplicates
	if(cl.gametype == GAME_DEATHMATCH && con_logcenterprint.value != 2)
		return; //don't log in deathmatch
	SDL_strlcpy(con_lastcenterstring, str, sizeof(con_lastcenterstring));
	if(con_logcenterprint.value){
		bool trailing_newline = *str && str[strlen(str) - 1] == '\n';
		Con_Printf("%s", Con_Quakebar(con_linewidth-1));
		Con_CenterPrintf(40, trailing_newline ? "%s" : "%s\n", str);
		Con_Printf("%s", Con_Quakebar(con_linewidth-1));
		Con_ClearNotify();
	}
}

void Con_CenterPrintf(s32 linewidth, const c8 *fmt, ...)
{
	c8 msg[MAXPRINTMSG]; //the original message
	c8 line[MAXPRINTMSG]; //one line from the message
	c8 spaces[21]; //buffer for spaces
	va_list argptr;
	va_start(argptr, fmt);
	vsnprintf(msg, sizeof(msg), fmt, argptr);
	va_end(argptr);
	linewidth = q_min(linewidth, con_linewidth);
	for(c8 *src = msg; *src;){
		c8 *dst = line;
		while(*src && *src != '\n')
			*dst++ = *src++;
		*dst = 0;
		if(*src == '\n')
			src++;
		s32 len = strlen(line);
		if(len < linewidth){
			s32 s = (linewidth-len)/2;
			memset(spaces, ' ', s);
			spaces[s] = 0;
			Con_Printf("%s%s\n", spaces, line);
		}
		else
			Con_Printf("%s\n", line);
	}
}

void Con_Linefeed()
{
	if(!con_initialized) return;
	con_x = 0;
	con_current++;
	memset(&con_text[(con_current % con_totallines) * con_linewidth]
		 , ' ', con_linewidth);
}

// Handles cursor positioning, line wrapping, etc
// All console printing must go through this in order to be logged to disk
// If no console is visible, the notify window will pop up.
void Con_Print(c8 *txt)
{
	static s32 cr;
	if(!con_initialized) return;
	con_backscroll = 0;
	s32 mask = 0;
	if(txt[0] == 1){
		mask = 128; // go to colored text
		S_LocalSound("misc/talk.wav"); // play talk wav
		txt++;
	}else if(txt[0] == 2){
		mask = 128; // go to colored text
		txt++;
	}
	s32 c, l, y; // keep here for OpenBSD compiler
	while((c = *txt)){
		for(l = 0; l < con_linewidth; l++) // count word length
			if(txt[l] <= ' ') break;
		if(l != con_linewidth && (con_x+l>con_linewidth)) // word wrap
			con_x = 0;
		txt++;
		if(cr){ con_current--; cr = 0; }
		if(!con_x){
			Con_Linefeed();
			if(con_current >= 0) // top-left overlay
				con_times[con_current%NUM_CON_TIMES] = realtime;
		}
		switch(c){
		case '\n': con_x = 0; break;
		case '\r': con_x = 0; cr = 1; break;
		default: // display character and advance
			y = con_current % con_totallines;
			con_text[y * con_linewidth + con_x] = c | mask;
			con_x++;
			con_x = con_x >= con_linewidth ? 0 : con_x;
			break;
		}
	}
}

void Con_DebugLog(c8 *file, c8 *fmt, ...)
{
	va_list argptr;
	va_start(argptr, fmt);
	static c8 data[MAXPRINTMSG];
	vsnprintf(data, sizeof(data), fmt, argptr);
	va_end(argptr);
	s32 fd = open(file, O_WRONLY | O_CREAT | O_APPEND, 0666);
	write(fd, data, strlen(data));
	close(fd);
}

void Con_Printf(const c8 *fmt, ...)
{ // Handles cursor positioning, line wrapping, etc
	va_list argptr;
	va_start(argptr, fmt);
	c8 msg[MAXPRINTMSG];
	vsnprintf(msg, sizeof(msg), fmt, argptr);
	va_end(argptr);
	Sys_Printf("%s", msg);// also echo to debugging console
	if(con_debuglog) // log all messages to file
		Con_DebugLog(va("%s/qconsole.log", com_gamedir), "%s", msg);
	if(!con_initialized || cls.state == ca_dedicated)
		return;
	Con_Print(msg); // write it to the scrollable buffer
	static bool inupdate; // update the screen if the console is displayed,
	if(cls.signon != SIGNONS && !scr_disabled_for_loading && !qcvm
			&& !inupdate){ // as WinQuake did, but never from QC
		inupdate = 1;
		SCR_UpdateScreen();
		inupdate = 0;
	}
}

void Con_DPrintf(c8 *fmt, ...)
{ // A Con_Printf that only shows up if the "developer" cvar is set
	c8 msg[MAXPRINTMSG];
	if(!developer.value)
		return; // don't confuse non-developers with techie stuff...
	va_list argptr;
	va_start(argptr, fmt);
	vsnprintf(msg, sizeof(msg), fmt, argptr);
	va_end(argptr);
	Con_Printf("%s", msg);
}

void Con_SafePrintf(c8 *fmt, ...)
{ // Okay to call even when the screen can't be updated
	c8 msg[MAXPRINTMSG];
	va_list argptr;
	va_start(argptr, fmt);
	vsnprintf(msg, sizeof(msg), fmt, argptr);
	va_end(argptr);
	s32 temp = scr_disabled_for_loading;
	scr_disabled_for_loading = 1;
	Con_Printf("%s", msg);
	scr_disabled_for_loading = temp;
}

void Con_DrawInput()
{
	if(key_dest != key_console && !con_forcedup)
		return;
	const c8 *line = key_lines[edit_line];
	s32 len = strlen(line);
	s32 start = 0;
	if(key_linepos >= con_linewidth)
		start = key_linepos - con_linewidth + 1;
	for(s32 i = 0; i < con_linewidth; i++){
		s32 idx = start + i;
		s32 ch = ' ';
		if(idx < len)
			ch = line[idx];
		if(idx == key_linepos && ((s32)(realtime*con_cursorspeed) & 1))
			ch = 11;
		Draw_CharacterScaled(((i + 1) << 3) * uiscale,
				con_vislines - 16 * uiscale,
				ch, uiscale, 0);
	}
}

s32 spstrlen(c8 *s) // two spaces terminate the string
{ // that's necessary here since the console is full of spaces
	s32 i = 0;
	while(i < con_linewidth){
		if(s[i] == ' ' && (i + 1 == con_linewidth || s[i + 1] == ' '))
			break;
		++i;
	}
	return i;
}

void Con_DrawNotify()
{ // Draws the last few lines of output transparently over the game top
	s32 x = 0, v = 0;
	drawlayer = lyr_notify.value;
	for(s32 i = con_current - NUM_CON_TIMES + 1; i <= con_current; i++){
		if(i < 0) continue;
		f32 time = con_times[i % NUM_CON_TIMES];
		if(time == 0) continue;
		time = realtime - time;
		if(time > con_notifytime.value) continue;
		c8 *text = con_text + (i % con_totallines) * con_linewidth;
		clearnotify = 0;
		if(!con_notifycenter.value){
			for(x = 0; x < con_linewidth; x++)
				Draw_CharacterScaled(((x + 1) * 8) * uiscale,
						v*uiscale, text[x], uiscale,
						scr_saturntext.value);
		}else{
			x = (vid.width/(8*uiscale))/2 - spstrlen(text)/2 - 1;
			for(s32 j = 0; x < con_linewidth; x++, j++)
				Draw_CharacterScaled(((x + 1) * 8) * uiscale,
						(v+8)*uiscale, text[j], uiscale,
						scr_saturntext.value);
		}
		v += 8;
	}
	if(key_dest == key_message){
		clearnotify = 0;
		x = 0;
		Draw_StringScaled(8 * uiscale, v * uiscale, "say: ", uiscale);
		while(chat_buffer[x]){
			Draw_CharacterScaled(((x + 5) << 3) * uiscale,
				v * uiscale, chat_buffer[x], uiscale, 0);
			x++;
		}
		Draw_CharacterScaled(((x + 5) << 3) * uiscale, v * uiscale,
			10 + ((s32)(realtime*con_cursorspeed) & 1), uiscale, 0);
		v += 8 * uiscale;
	}
	if(v > con_notifylines) con_notifylines = v;
	drawlayer = lyr_main.value;
}

void Con_DrawConsole(s32 lines) // Draws console with solid bg
{
	if(lines <= 0 || key_dest == key_menu ||
		(key_dest == key_game && COM_CheckParm("-nogamecon")))
		return;
	drawlayer = lyr_console.value;
	Draw_ConsoleBackground(lines); // draw the background
	con_vislines = lines; // draw the text
	s32 rows = ((f32)(lines - 8)) / (8 * uiscale); // rows of text to draw
	s32 y = lines-16*uiscale-(rows<<3)*uiscale; // may start a bit negative
	for(s32 i = con_current-rows+1; i <= con_current; i++, y += 8*uiscale){
		s32 j = i - con_backscroll;
		j = j < 0 ? 0 : j;
		c8 *text = con_text + (j % con_totallines) * con_linewidth;
		for(s32 x = 0; x < con_linewidth; x++)
			Draw_CharacterScaled(((x + 1) << 3) * uiscale, y,
					     text[x], uiscale, 0);
	}
	Con_DrawInput(); // draw the input prompt, user text and cursor
	drawlayer = lyr_main.value;
}
