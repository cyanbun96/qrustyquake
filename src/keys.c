// Copyright(C) 1996-1997 Id Software, Inc. GPLv3 See LICENSE for details.
#include "quakedef.h"
// key up events are sent even if in console mode

static bool consolekeys[256]; // if 1, can't be rebound while in console
static bool menubound[256]; // if 1, can't be rebound while in menu
static s32 keyshift[256]; // key to map to if shift held down in console
static bool keydown[256];

keyname_t keynames[] = {
	{ "TAB", K_TAB }, { "ENTER", K_ENTER }, { "ESCAPE", K_ESCAPE },
	{ "SPACE", K_SPACE }, { "BACKSPACE", K_BACKSPACE },
	{ "UPARROW", K_UPARROW }, { "DOWNARROW", K_DOWNARROW },
	{ "LEFTARROW", K_LEFTARROW }, { "RIGHTARROW", K_RIGHTARROW },
	{ "ALT", K_ALT }, { "CTRL", K_CTRL }, { "SHIFT", K_SHIFT },
	{ "F1", K_F1 }, { "F2", K_F2 }, { "F3", K_F3 }, { "F4", K_F4 },
	{ "F5", K_F5 }, { "F6", K_F6 }, { "F7", K_F7 }, { "F8", K_F8 },
	{ "F9", K_F9 }, { "F10", K_F10 }, { "F11", K_F11 }, { "F12", K_F12 },
	{ "INS", K_INS }, { "DEL", K_DEL }, { "PGDN", K_PGDN },
	{ "PGUP", K_PGUP }, { "HOME", K_HOME }, { "END", K_END },
	{ "MOUSE1", K_MOUSE1 }, { "MOUSE2", K_MOUSE2 }, { "MOUSE3", K_MOUSE3 },
	{ "MOUSE4", K_MOUSE4 }, { "MOUSE5", K_MOUSE5 },
	{ "JOY1", K_JOY1 }, { "JOY2", K_JOY2 },
	{ "JOY3", K_JOY3 }, { "JOY4", K_JOY4 },
	{ "AUX1", K_AUX1 }, { "AUX2", K_AUX2 }, { "AUX3", K_AUX3 },
	{ "AUX4", K_AUX4 }, { "AUX5", K_AUX5 }, { "AUX6", K_AUX6 },
	{ "AUX7", K_AUX7 }, { "AUX8", K_AUX8 }, { "AUX9", K_AUX9 },
	{ "AUX10", K_AUX10 }, { "AUX11", K_AUX11 }, { "AUX12", K_AUX12 },
	{ "AUX13", K_AUX13 }, { "AUX14", K_AUX14 }, { "AUX15", K_AUX15 },
	{ "AUX16", K_AUX16 }, { "AUX17", K_AUX17 }, { "AUX18", K_AUX18 },
	{ "AUX19", K_AUX19 }, { "AUX20", K_AUX20 }, { "AUX21", K_AUX21 },
	{ "AUX22", K_AUX22 }, { "AUX23", K_AUX23 }, { "AUX24", K_AUX24 },
	{ "AUX25", K_AUX25 }, { "AUX26", K_AUX26 }, { "AUX27", K_AUX27 },
	{ "AUX28", K_AUX28 }, { "AUX29", K_AUX29 }, { "AUX30", K_AUX30 },
	{ "AUX31", K_AUX31 }, { "AUX32", K_AUX32 }, { "PAUSE", K_PAUSE },
	{ "MWHEELUP", K_MWHEELUP }, { "MWHEELDOWN", K_MWHEELDOWN },
	{ "SEMICOLON", ';' }, // because a raw semicolon seperates commands
	{ NULL, 0 }
};

static void Con_InsertChar(s32 c)
{
	s32 len = strlen(key_lines[edit_line]);
	if(len >= MAXCMDLINE - 2) // keep room for prompt and NUL
		return;
	memmove(&key_lines[edit_line][key_linepos + 1],
			&key_lines[edit_line][key_linepos],
			len - key_linepos + 1); // include NUL
	key_lines[edit_line][key_linepos] = c;
	key_linepos++;
}

static void Con_BackspaceChar()
{
	s32 len = strlen(key_lines[edit_line]);
	if(key_linepos <= 1)
		return;
	memmove(&key_lines[edit_line][key_linepos - 1],
			&key_lines[edit_line][key_linepos],
			len - key_linepos + 1); // include NUL
	key_linepos--;
}

static void Con_DeleteChar()
{
	s32 len = strlen(key_lines[edit_line]);
	if(key_linepos >= len)
		return;
	memmove(&key_lines[edit_line][key_linepos],
			&key_lines[edit_line][key_linepos + 1],
			len - key_linepos); // include NUL
}

static bool Con_IsSpace(s32 c){ return c <= ' '; }

static void Con_WordLeft()
{
	if(key_linepos <= 1) return;
	while(key_linepos>1 && Con_IsSpace(key_lines[edit_line][key_linepos-1]))
		key_linepos--;
	while(key_linepos>1 &&!Con_IsSpace(key_lines[edit_line][key_linepos-1]))
		key_linepos--;
}

static void Con_WordRight()
{
	s32 len = strlen(key_lines[edit_line]);
	if(key_linepos >= len) return;
	while(key_linepos<len && Con_IsSpace(key_lines[edit_line][key_linepos]))
		key_linepos++;
	while(key_linepos<len &&!Con_IsSpace(key_lines[edit_line][key_linepos]))
		key_linepos++;
}

static void Con_DeleteWordLeft()
{
	s32 old = key_linepos;
	Con_WordLeft();
	s32 newpos = key_linepos;
	s32 len = strlen(key_lines[edit_line]);
	memmove(&key_lines[edit_line][newpos], &key_lines[edit_line][old],
			len - old + 1); // include NUL
}

static void Con_DeleteWordRight()
{
	s32 start = key_linepos;
	s32 len = strlen(key_lines[edit_line]);
	if(start >= len) return;
	s32 pos = start;
	while(pos < len && Con_IsSpace(key_lines[edit_line][pos]))
		pos++;
	while(pos < len && !Con_IsSpace(key_lines[edit_line][pos]))
		pos++;
	memmove(&key_lines[edit_line][start], &key_lines[edit_line][pos],
			len - pos + 1); // include NUL
}

static bool Con_LineIsEmpty(int line)
{
	c8 *text = con_text + (line % con_totallines) * con_linewidth;
	for(s32 i = 0; i < con_linewidth; i++)
		if(text[i] > ' ') return false;
	return true;
}

void Key_Console(s32 key) // Line typing into the console
{ // Interactive line editing and console scrollback
	s32 con_bottom = con_totallines - ((vid.height/uiscale)/8) - 1;
	static s32 history_line = 0;
	if(key == K_ENTER){
		Cbuf_AddText(key_lines[edit_line] + 1);	// skip the >
		Cbuf_AddText("\n");
		Con_Printf("%s\n", key_lines[edit_line]);
		edit_line = (edit_line + 1) & 31;
		history_line = edit_line;
		key_lines[edit_line][0] = ']';
		key_lines[edit_line][1] = 0;
		key_linepos = 1;
		if(cls.state == ca_disconnected) // force an update because
			SCR_UpdateScreen(); // the command may take some time
		return;
	}
	if(key == K_TAB){ // command completion
		Cmd_ListCompletions(key_lines[edit_line] + 1);
		const c8 *cmd = Cmd_CompleteCommand(key_lines[edit_line] + 1);
		if(!cmd) cmd = Cvar_CompleteVariable(key_lines[edit_line] + 1);
		if(cmd){
			strcpy(key_lines[edit_line] + 1, cmd);
			key_linepos = strlen(cmd) + 1;
			key_lines[edit_line][key_linepos] = ' ';
			key_linepos++;
			key_lines[edit_line][key_linepos] = 0;
			return;
		}
	}
	if(key == K_LEFTARROW){
		if(keydown[K_CTRL])
			Con_WordLeft();
		else if(key_linepos > 1)
			key_linepos--;
		return;
	}
	if(key == K_RIGHTARROW){
		if(keydown[K_CTRL])
			Con_WordRight();
		else if(key_linepos < (s32)strlen(key_lines[edit_line]))
			key_linepos++;
		return;
	}
	if(key == K_BACKSPACE){
		if(keydown[K_CTRL])
			Con_DeleteWordLeft();
		else
			Con_BackspaceChar();
		return;
	}
	if(key == K_DEL){
		if(keydown[K_CTRL])
			Con_DeleteWordRight();
		else
			Con_DeleteChar();
		return;
	}
	if(key == K_UPARROW){
		do{ history_line = (history_line - 1) & 31; }
		while(history_line != edit_line && !key_lines[history_line][1]);
		if(history_line==edit_line) history_line = (edit_line + 1) & 31;
		strcpy(key_lines[edit_line], key_lines[history_line]);
		key_linepos = strlen(key_lines[edit_line]);
		return;
	}
	if(key == K_DOWNARROW){
		if(history_line == edit_line)
			return;
		do{ history_line = (history_line + 1) & 31; }
		while(history_line != edit_line && !key_lines[history_line][1]);
		if(history_line == edit_line){
			key_lines[edit_line][0] = ']';
			key_linepos = 1;
			memset(&key_lines[edit_line][1], 0, MAXCMDLINE-1);
		}else{
			strcpy(key_lines[edit_line], key_lines[history_line]);
			key_linepos = strlen(key_lines[edit_line]);
		}
		return;
	}
	if(keydown[K_CTRL] && (key == 'c' || key == 'C')){
		history_line = edit_line;
		key_lines[edit_line][0] = ']';
		key_linepos = 1;
		memset(&key_lines[edit_line][1], 0, MAXCMDLINE-1);
		return;
	}
	if(key == K_PGUP || key == K_MWHEELUP){
		if(keydown[K_CTRL] || keydown[K_SHIFT])
			con_backscroll += 20;
		else
			con_backscroll += 2;
		if(con_backscroll > con_bottom)
			con_backscroll = con_bottom;
		return;
	}
	if(key == K_PGDN || key == K_MWHEELDOWN){
		if(keydown[K_CTRL] || keydown[K_SHIFT])
			con_backscroll -= 20;
		else
			con_backscroll -= 2;
		if(con_backscroll < 0) con_backscroll = 0;
		return;
	}
	if(key == K_HOME){
		s32 maxscroll = con_bottom;
		if(maxscroll < 0) maxscroll = 0;
		s32 target = con_current - maxscroll;
		if(target < 0) target = 0;
		while(target < con_current && Con_LineIsEmpty(target))
			target++;
		con_backscroll = con_current - target;
		if(con_backscroll > maxscroll)
			con_backscroll = maxscroll;
		if(con_backscroll < 0)
			con_backscroll = 0;
		return;
	}
	if(key == K_END){
		con_backscroll = 0;
		return;
	}
	if((key == 'v' || key == 'V') && keydown[K_CTRL]){
		c8 *cb = SDL_GetClipboardText();
		if(!cb) return;
		s32 len_cb = strlen(cb);
		s32 len_line = strlen(key_lines[edit_line]);
		if(len_cb <= 0){
			SDL_free(cb);
			return;
		}
		if(len_line + len_cb >= MAXCMDLINE - 1)
			len_cb = (MAXCMDLINE - 1) - len_line;
		if(len_cb > 0){
			memmove(&key_lines[edit_line][key_linepos + len_cb],
				&key_lines[edit_line][key_linepos],
				len_line - key_linepos + 1); // include NUL
			memcpy(&key_lines[edit_line][key_linepos], cb, len_cb);
			key_linepos += len_cb;
		}
		SDL_free(cb);
		return;
	}
	if(key < 32 || key > 127) return; // non printable
	Con_InsertChar(key);
}

void Key_Message(s32 key)
{
	static s32 chat_bufferlen = 0;
	if(key == K_ENTER){
		if(team_message) Cbuf_AddText("say_team \"");
		else Cbuf_AddText("say \"");
		Cbuf_AddText(chat_buffer);
		Cbuf_AddText("\"\n");
		key_dest = key_game;
		chat_bufferlen = 0;
		chat_buffer[0] = 0;
		return;
	}
	if(key == K_ESCAPE){
		key_dest = key_game;
		chat_bufferlen = 0;
		chat_buffer[0] = 0;
		return;
	}
	if(key < 32 || key > 127) return; // non printable
	if(key == K_BACKSPACE){
		if(chat_bufferlen){
			chat_bufferlen--;
			chat_buffer[chat_bufferlen] = 0;
		}
		return;
	}
	if(chat_bufferlen == 31) return; // all full
	chat_buffer[chat_bufferlen++] = key;
	chat_buffer[chat_bufferlen] = 0;
}

// Returns a key number to be used to index keybindings[] by looking at
// the given string. Single ascii characters return themselves, while
// the K_* names are matched up.
s32 Key_StringToKeynum(c8 *str)
{
	if(!str || !str[0]) return -1;
	if(!str[1]) // c8 is signed, and 128 up are K_* names
		return (u8)str[0] < 128 ? str[0] : -1;
	for(keyname_t *kn = keynames; kn->name; kn++)
		if(!SDL_strcasecmp(str, kn->name)) return kn->keynum;
	return -1;
}

c8 *Key_KeynumToString(s32 keynum) // Returns a string(either a single ascii
{ // c8, or a K_* name) for the given keynum.
	static c8 tinystr[2];
	if(keynum == -1)
		return "<KEY NOT FOUND>";
	if(keynum > 32 && keynum < 127){ // printable ascii
		tinystr[0] = keynum;
		tinystr[1] = 0;
		return tinystr;
	}
	for(keyname_t *kn = keynames; kn->name; kn++)
		if(keynum == kn->keynum) return kn->name;
	return "<UNKNOWN KEYNUM>";
}

void Key_SetBinding(s32 keynum, c8 *binding)
{
	if(keynum == 48 && !strncmp(binding, "impulse 0", 10))
		return; // useless and breaks hipnotic's mjolnir bind
	if(keynum == -1) return;
	if(keybindings[keynum]){ // free old bindings
		Z_Free(keybindings[keynum]);
		keybindings[keynum] = NULL;
	}
	s32 l = strlen(binding); // allocate memory for new binding
	c8 *new = Z_Malloc(l + 1);
	strcpy(new, binding);
	new[l] = 0;
	keybindings[keynum] = new;
}

void Key_Unbind_f()
{
	if(Cmd_Argc() != 2){
		Con_Printf("unbind <key> : remove commands from a key\n");
		return;
	}
	s32 b = Key_StringToKeynum(Cmd_Argv(1));
	if(b == -1){
		Con_Printf("\"%s\" isn't a valid key\n", Cmd_Argv(1));
		return;
	}
	Key_SetBinding(b, "");
}

void Key_Unbindall_f()
{ for(s32 i = 0; i < 256; i++) if(keybindings[i]) Key_SetBinding(i, ""); }

void Key_Bind_f()
{
	c8 cmd[1024];
	s32 c = Cmd_Argc();
	if(c != 2 && c != 3){
		Con_Printf("bind <key> [command] : attach a command to a key\n"
		); return;
	}
	s32 b = Key_StringToKeynum(Cmd_Argv(1));
	if(b == -1){
		Con_Printf("\"%s\" isn't a valid key\n", Cmd_Argv(1));
		return;
	}
	if(c == 2){
		if(keybindings[b]) Con_Printf("\"%s\" = \"%s\"\n", Cmd_Argv(1),
				keybindings[b]);
		else Con_Printf("\"%s\" is not bound\n", Cmd_Argv(1));
		return;
	}
	cmd[0] = 0; // copy the rest of command line, start with a null string
	for(s32 i = 2; i < c; i++){
		if(i > 2) SDL_strlcat(cmd, " ", sizeof(cmd));
		SDL_strlcat(cmd, Cmd_Argv(i), sizeof(cmd));
	}
	Key_SetBinding(b, cmd);
}

static void Key_Bindlist_f()
{ // -- johnfitz
	s32 count = 0;
	for(s32 i = 0; i < 256; i++)
		if(keybindings[i] && *keybindings[i]){
			Con_SafePrintf("   %s \"%s\"\n", Key_KeynumToString(i),
					keybindings[i]);
			count++;
		}
	Con_SafePrintf("%i bindings\n", count);
}


void Key_WriteBindings(FILE *f) // Writes lines containing "bind key value"
{
	for(s32 i = 0; i < 256; i++)
		if(keybindings[i] && *keybindings[i])
			fprintf(f, "bind \"%s\" \"%s\"\n",
				Key_KeynumToString(i), keybindings[i]);
}

void Key_SetDefaults() // CyanBun96: some paks don't include a default.cfg,
{ // notably the 2021 rerelease. This is a direct copy of the id1 defaults.
	Key_SetBinding(K_ALT, "+strafe");
	Key_SetBinding(',', "+moveleft");
	Key_SetBinding('.', "+moveright");
	Key_SetBinding(K_DEL, "+lookdown");
	Key_SetBinding(K_PGDN, "+lookup");
	Key_SetBinding(K_END, "centerview");
	Key_SetBinding('z', "+lookdown");
	Key_SetBinding('a', "+lookup");
	Key_SetBinding('d', "+moveup");
	Key_SetBinding('c', "+movedown");
	Key_SetBinding(K_SHIFT, "+speed");
	Key_SetBinding(K_CTRL, "+attack");
	Key_SetBinding(K_UPARROW, "+forward");
	Key_SetBinding(K_DOWNARROW, "+back");
	Key_SetBinding(K_LEFTARROW, "+left");
	Key_SetBinding(K_RIGHTARROW, "+right");
	Key_SetBinding(K_SPACE, "+jump");
	Key_SetBinding(K_ENTER, "+jump");
	Key_SetBinding(K_TAB, "+showscores");
	Key_SetBinding('1', "impulse 1");
	Key_SetBinding('2', "impulse 2");
	Key_SetBinding('3', "impulse 3");
	Key_SetBinding('4', "impulse 4");
	Key_SetBinding('5', "impulse 5");
	Key_SetBinding('6', "impulse 6");
	Key_SetBinding('7', "impulse 7");
	Key_SetBinding('8', "impulse 8");
	Key_SetBinding('/', "impulse 10");
	Key_SetBinding(K_F11, "togglezoom"); // what its zoom_in became
	Key_SetBinding(K_F1, "help");
	Key_SetBinding(K_F2, "menu_save");
	Key_SetBinding(K_F3, "menu_load");
	Key_SetBinding(K_F4, "menu_options");
	Key_SetBinding(K_F5, "menu_multiplayer");
	Key_SetBinding(K_F6, "echo Quicksaving...; wait; save quick");
	Key_SetBinding(K_F9, "echo Quickloading...; wait; load quick");
	Key_SetBinding(K_F10, "quit");
	Key_SetBinding(K_F12, "screenshot");
	Key_SetBinding('\\', "+mlook");
	Key_SetBinding(K_PAUSE, "pause");
	Key_SetBinding(K_ESCAPE, "togglemenu");
	Key_SetBinding('~', "toggleconsole");
	Key_SetBinding('`', "toggleconsole");
	Key_SetBinding('t', "messagemode");
	Key_SetBinding('+', "sizeup");
	Key_SetBinding('=', "sizeup");
	Key_SetBinding('-', "sizedown");
	Key_SetBinding(K_INS, "+klook");
	Key_SetBinding(K_MOUSE1, "+attack");
	Key_SetBinding(K_MOUSE2, "+forward");
	Key_SetBinding(K_MOUSE3, "+mlook");
}

void Key_Init()
{
	for(s32 i = 0; i < 32; i++){
		key_lines[i][0] = ']';
		key_lines[i][1] = 0;
	}
	key_linepos = 1;
	for(s32 i = 32; i < 128; i++) // init ascii characters in console mode
		consolekeys[i] = 1;
	consolekeys[K_ENTER] = 1;
	consolekeys[K_TAB] = 1;
	consolekeys[K_LEFTARROW] = 1;
	consolekeys[K_RIGHTARROW] = 1;
	consolekeys[K_UPARROW] = 1;
	consolekeys[K_DOWNARROW] = 1;
	consolekeys[K_BACKSPACE] = 1;
	consolekeys[K_PGUP] = 1;
	consolekeys[K_PGDN] = 1;
	consolekeys[K_SHIFT] = 1;
	consolekeys[K_MWHEELUP] = 1;
	consolekeys[K_MWHEELDOWN] = 1;
	consolekeys[K_DEL] = 1;
	consolekeys[K_HOME] = 1;
	consolekeys[K_END] = 1;
	consolekeys['`'] = 0;
	consolekeys['~'] = 0;
	for(s32 i = 0; i < 256; i++) keyshift[i] = i;
	for(s32 i = 'a'; i <= 'z'; i++) keyshift[i] = i - 'a' + 'A';
	keyshift['1'] = '!'; keyshift['2'] = '@'; keyshift['3'] = '#';
	keyshift['4'] = '$'; keyshift['5'] = '%'; keyshift['6'] = '^';
	keyshift['7'] = '&'; keyshift['8'] = '*'; keyshift['9'] = '(';
	keyshift['0'] = ')'; keyshift['-'] = '_'; keyshift['='] = '+';
	keyshift[','] = '<'; keyshift['.'] = '>'; keyshift['/'] = '?';
	keyshift[';'] = ':'; keyshift['\'']= '"'; keyshift['['] = '{';
	keyshift[']'] = '}'; keyshift['`'] = '~'; keyshift['\\']= '|';
	menubound[K_ESCAPE] = 1;
	for(s32 i = 0; i < 12; i++) menubound[K_F1 + i] = 1;
	Cmd_AddCommand("bindlist", Key_Bindlist_f);
	Cmd_AddCommand("bind", Key_Bind_f);
	Cmd_AddCommand("unbind", Key_Unbind_f);
	Cmd_AddCommand("unbindall", Key_Unbindall_f);
	Key_SetDefaults();
}

void Key_Event(s32 key, bool down) // Should NOT be called during an interrupt!
{ // Called by the system between frames for both key up and key down events
	keydown[key] = down;
	static s32 key_repeats[256]; // if > 1, it is autorepeating
	if(!down) key_repeats[key] = 0;
	key_lastpress = key;
	key_count++;
	if(key_count <= 0) return; // just catching keys for Con_NotifyBox
	if(down){ // update auto-repeat status
		key_repeats[key]++;
		if(key != K_BACKSPACE && key != K_PAUSE
		    && key_repeats[key] > 1){
			return;	// ignore most autorepeats
		}
		if(key >= 200 && !keybindings[key] &&
				key_dest == key_game && !cls.demoplayback)
			Con_Printf("%s is unbound, hit F4 to set.\n",
				   Key_KeynumToString(key));
	}
	static s32 shift_down = 0;
	if(key == K_SHIFT) shift_down = down;
	if(key == K_ESCAPE){ // handle specialy so the user can never unbind it
		if(!down) return;
		switch(key_dest){
		case key_message: Key_Message(key); break;
		case key_menu: M_Keydown(key); break;
		case key_game:
		case key_console: M_ToggleMenu_f(); break;
		default: Sys_Error("Bad key_dest");
		}
		return;
	}
// key up events only generate commands if the game key binding is a button
// command(leading + sign). These will occur even in console mode, to keep the
// character from continuing an action started before a console switch. Button
// commands include a keynum parameter so multiple downs can be matched with ups
	if(!down){
		c8 *kb = keybindings[key];
		c8 cmd[1024];
		if(kb && kb[0] == '+'){
			sprintf(cmd, "-%s %i\n", kb + 1, key);
			Cbuf_AddText(cmd);
		}
		if(keyshift[key] != key){
			kb = keybindings[keyshift[key]];
			if(kb && kb[0] == '+'){
				sprintf(cmd, "-%s %i\n", kb + 1, key);
				Cbuf_AddText(cmd);
			}
		}
		return;
	}
	// during demo playback, most keys bring up the main menu
	if(cls.demoplayback && (consolekeys[key] || key == K_MOUSE1)
			&& key_dest==key_game){
		M_ToggleMenu_f();
		return;
	}
	// if not a consolekey, send to the interpreter no matter what mode is
	if((key_dest == key_menu && menubound[key])
	    || (key_dest == key_console && !consolekeys[key])
	    || (key_dest == key_game && (!con_forcedup || !consolekeys[key]))){
		c8 *kb = keybindings[key];
		c8 cmd[1024];
		if(kb){
			if(kb[0] == '+'){ // button cmds add keynum as a parm
				sprintf(cmd, "%s %i\n", kb, key);
				Cbuf_AddText(cmd);
			}else{
				Cbuf_AddText(kb);
				Cbuf_AddText("\n");
			}
		}
		return;
	}
	if(shift_down) key = keyshift[key];
	switch(key_dest){
	case key_message: Key_Message(key); break;
	case key_menu: M_Keydown(key); break;
	case key_game:
	case key_console: Key_Console(key); break;
	default: Sys_Error("Bad key_dest");
	}
}

void Key_ClearStates() // release held keys, e.g. ones whose up event was lost
{ // from Ironwail
	for(s32 i = 0; i < 256; i++)
		if(keydown[i]) Key_Event(i, 0);
}
