// Copyright(C) 1996-2001 Id Software, Inc.
// Copyright(C) 2002-2009 John Fitzgibbons and others
// Copyright(C) 2007-2008 Kristian Duske
// GPLv3 See LICENSE for details.
// cmd.c -- Quake script command processing module
#include "quakedef.h"

typedef struct cmdalias_s {
	struct cmdalias_s *next;
	c8 name[MAX_ALIAS_NAME];
	c8 *value;
} cmdalias_t;
static s32 cmd_argc;
static c8 *cmd_argv[MAX_ARGS];
static c8 *cmd_args = NULL;
static cmdalias_t *cmd_alias; 
static bool cmd_wait;
static bool cmd_quakerc; // exec'd, and what it queued hasn't all run
static sizebuf_t cmd_text;
static cmd_function_t *cmd_functions; // possible commands to execute

// Causes execution of the remainder of the command buffer to be delayed until
// next frame. This allows commands like:
// bind g "impulse 5 ; +attack ; wait ; -attack ; impulse 2"
void Cmd_Wait_f(){ cmd_wait = 1; }
void Cbuf_Init(){ SZ_Alloc(&cmd_text, 1<<18); }
void Cbuf_Waited(){ cmd_wait = 0; } // Spike: for renderer/server isolation

bool Cbuf_RanQuakeRC()
{ // 1 once, when quake.rc and the commands it stuffed have all run
	if(!cmd_quakerc || cmd_text.cursize) return 0;
	cmd_quakerc = 0;
	return 1;
}

s32 Cmd_Argc(){ return cmd_argc; }
c8 *Cmd_Args(){ return cmd_args; }
c8 *Cmd_Argv(s32 arg)
{
	static c8 *cmd_null_string = "";
	return arg>=cmd_argc ? cmd_null_string : cmd_argv[arg];
}

void Cbuf_AddText(const c8 *text)
{ // Adds command text at the end of the buffer
	s32 l = strlen(text);
	if(cmd_text.cursize + l >= cmd_text.maxsize){
		Con_Printf("Cbuf_AddText: overflow\n");
		return;
	}
	SZ_Write(&cmd_text, text, strlen(text));
}

void Cbuf_AddTextLen(const c8 *text, s32 l)
{
	if(cmd_text.cursize + l >= cmd_text.maxsize){
		Con_Printf("Cbuf_AddText: overflow\n");
		return;
	}
	SZ_Write(&cmd_text, text, l);
}

void Cbuf_InsertText(c8 *text)
{ // Adds command text immediately after the current command, adds a \n to text
	c8 *temp = NULL; // copy off any commands still remaining
	s32 templen = cmd_text.cursize; // in the exec buffer
	if(templen){
		temp = Z_Malloc(templen);
		memcpy(temp, cmd_text.data, templen);
		SZ_Clear(&cmd_text);
	} 
	Cbuf_AddText(text); // add the entire text of the file
	SZ_Write(&cmd_text, "\n", 1);
	if(templen){ // add the copied off data
		SZ_Write(&cmd_text, temp, templen);
		Z_Free(temp);
	}
}

void Cbuf_Execute()
{ // Spike: reworked 'wait' for renderer/server rate independance
	c8 line[1024];
	while(cmd_text.cursize && !cmd_wait){ // find a \n or ; line break
		c8 *text = (c8 *)cmd_text.data;
		s32 quotes = 0, comment = 0;
		s32 i = 0;
		for(; i < cmd_text.cursize; i++){
			if(text[i] == '"') quotes++;
			if(text[i] == '/' && text[i + 1] == '/') comment = 1;
			if(!(quotes&1) && !comment && text[i] == ';') break;
			if(text[i] == '\n') break;
		}
		if(i > (s32)sizeof(line) - 1){
			memcpy(line, text, sizeof(line) - 1);
			line[sizeof(line) - 1] = 0;
		}else{
			memcpy(line, text, i);
			line[i] = 0;
		}
		// delete the text from the command buffer and move remaining
		// commands down this is necessary because commands(exec, alias)
		// can insert data at the beginning of the text buffer
		if(i == cmd_text.cursize) cmd_text.cursize = 0;
		else{
			i++;
			cmd_text.cursize -= i;
			memmove(text, text + i, cmd_text.cursize);
		}
		Cmd_ExecuteString(line, src_command); //execute the command line
	}
}

// johnfitz -rewritten to read the cmdline cvar for use with dynamic mod loading
// Adds command line parameters as script statements
// Commands lead with a +, and continue until a - or another +
// quake +prog jctest.qp +cmd amlev1
// quake -nosound +cmd amlev1
void Cmd_StuffCmds_f() // Script Commands
{ // as long as the command line at most: a + and the space before it
  // become "; "
	c8 *cmds = malloc(strlen(cmdline.string) + 1);
	if(!cmds) Sys_Error("Cmd_StuffCmds_f: out of memory");
	s32 plus = 0; // On Unix, argv[0] is command name
	s32 j = 0;
	for(s32 i = 0; cmdline.string[i]; i++){
		if(cmdline.string[i] == '+'){
			plus = 1;
			if(j > 0){
				cmds[j - 1] = ';';
				cmds[j++] = ' ';
			}
		}else if(cmdline.string[i]=='-'&&(!i||cmdline.string[i-1]==' '))
			plus = 0;
		else if(plus)
			cmds[j++] = cmdline.string[i];
	}
	cmds[j] = 0;
	Cbuf_InsertText(cmds);
	free(cmds);
}

void Cmd_Exec_f()
{
	if(Cmd_Argc() != 2){
		Con_Printf("exec <filename> : execute a script file\n");
		return;
	}
	s32 mark = Hunk_LowMark();
	c8 *f = (c8 *)COM_LoadHunkFile(Cmd_Argv(1), NULL);
	if(!f){
		Con_Printf("couldn't exec %s\n", Cmd_Argv(1));
		return;
	}
	Con_Printf("execing %s\n", Cmd_Argv(1));
	// runs after the file: unless locked, its scr_uiscale is just the
	// automatic value for whatever resolution it was saved at
	if(!strcmp(Cmd_Argv(1), "config.cfg") && cls.state != ca_dedicated)
		Cbuf_InsertText("vid_autouiscale");
	cmd_quakerc |= !strcmp(Cmd_Argv(1), "quake.rc"); // startup or "game"
	Cbuf_InsertText(f);
	Hunk_FreeToLowMark(mark);
}

void Cmd_Echo_f()
{ // Just prints the rest of the line to the console
	for(s32 i = 1; i < Cmd_Argc(); i++)
		Con_Printf("%s ", Cmd_Argv(i));
	Con_Printf("\n");
}

c8 *CopyString(c8 *in)
{
	c8 *out = Z_Malloc(strlen(in) + 1);
	strcpy(out, in);
	return out;
}

static const c8 *id_zoom[2][2] = { // id1's default.cfg, also copied by mods
	{ "zoom_in", "sensitivity 2;fov 90;wait;fov 70;wait;fov 50;wait;"
		"fov 30;wait;fov 10;wait;fov 5;bind F11 zoom_out\n" },
	{ "zoom_out", "sensitivity 4;fov 5;wait;fov 10;wait;fov 30;wait;"
		"fov 50;wait;fov 70;wait;fov 90;bind F11 zoom_in; "
		"sensitivity 3\n" }
};

void Cmd_Alias_f() // johnfitz -- rewritten
{ // Creates a new command that executes a command string(possibly ; seperated)
	cmdalias_t *a;
	c8 cmd[1024];
	c8 *s;
	s32 i;
	switch(Cmd_Argc()){
	case 1: // list all aliases
		for(a = cmd_alias, i = 0; a; a = a->next, i++)
			Con_SafePrintf(" %s: %s", a->name, a->value);
		if(i) Con_SafePrintf("%i alias command(s)\n", i);
		else Con_SafePrintf("no alias commands found\n");
		break;
	case 2: // output current alias string
		for(a = cmd_alias; a; a = a->next){
			if(!strcmp(Cmd_Argv(1), a->name))
				Con_Printf(" %s: %s", a->name, a->value);
		}
		break;
	default: // set alias string
		s = Cmd_Argv(1);
		if(strlen(s) >= MAX_ALIAS_NAME){
			Con_Printf("Alias name is too long\n");
			return;
		}
		for(a = cmd_alias; a; a = a->next){ // if alias exists, reuse it
			if(!strcmp(s, a->name)){
				Z_Free(a->value);
				break;
			}
		}
		if(!a){
			a = Z_Malloc(sizeof(cmdalias_t));
			a->next = cmd_alias;
			cmd_alias = a;
		}
		strcpy(a->name, s);
		// copy the rest of the command line
		cmd[0] = 0; // start out with a null string
		s32 c = Cmd_Argc();
		for(s32 i = 2; i < c; i++){
			SDL_strlcat(cmd, Cmd_Argv(i), sizeof(cmd));
			if(i != c - 1) SDL_strlcat(cmd, " ", sizeof(cmd));
		}
		if(SDL_strlcat(cmd, "\n", sizeof(cmd)) >= sizeof(cmd)){
			Con_Printf("Alias value too long\n");
			cmd[0] = '\n'; // nullify the string
			cmd[1] = 0;
		}
		for(s32 i = 0; i < 2; i++) // id's zoom reset fov, sensitivity
			if(!strcmp(a->name, id_zoom[i][0])
					&& !strcmp(cmd, id_zoom[i][1]))
				strcpy(cmd, "togglezoom\n");
		a->value = CopyString(cmd);
		break;
	}
}

void Cmd_Unalias_f() // -- johnfitz
{
	cmdalias_t *a, *prev; // keep here for OpenBSD compiler
	switch(Cmd_Argc()){
	default:
	case 1:
		Con_Printf("unalias <name> : delete alias\n");
		break;
	case 2:
		prev = NULL;
		for(a = cmd_alias; a; a = a->next){
			if(!strcmp(Cmd_Argv(1), a->name)){
				if(prev) prev->next = a->next;
				else cmd_alias = a->next;
				Z_Free(a->value);
				Z_Free(a);
				return;
			}
			prev = a;
		}
		Con_Printf("No alias named %s\n", Cmd_Argv(1));
		break;
	}
}

bool Cmd_AliasExists(const c8 *aliasname)
{
	for(cmdalias_t *a = cmd_alias; a; a = a->next){
		if(!SDL_strcasecmp(aliasname, a->name))
			return true;
	}
	return false;
}

void Cmd_Unaliasall_f() // -- johnfitz
{
	while(cmd_alias){
		cmdalias_t *blah = cmd_alias->next;
		Z_Free(cmd_alias->value);
		Z_Free(cmd_alias);
		cmd_alias = blah;
	}
}

void Cmd_List_f() // Command Execution // -- johnfitz
{
	c8 *partial = NULL;
	s32 len = 0;
	if(Cmd_Argc() > 1){
		partial = Cmd_Argv(1);
		len = strlen(partial);
	}
	s32 count = 0;
	for(cmd_function_t *cmd = cmd_functions; cmd; cmd = cmd->next){
		if(partial && strncmp(partial, cmd->name, len)) continue;
		Con_SafePrintf(" %s\n", cmd->name);
		count++;
	}
	Con_SafePrintf("%i commands", count);
	if(partial) Con_SafePrintf(" beginning with \"%s\"", partial);
	Con_SafePrintf("\n");
}

static const c8 *Cmd_Tint(const c8 *in, const c8 *sub, c8 *out, size_t size)
{ // in with each sub in it in the alternate characters
	SDL_strlcpy(out, in, size);
	for(c8 *m = out; (m = SDL_strcasestr(m, sub));)
		for(size_t l = strlen(sub); l-- && *m;)
			*m++ |= 0x80;
	return out;
}

static void Cmd_Apropos_f()
{ // the commands and cvars with the substring in their names -- QuakeSpasm
	const c8 *sub = Cmd_Argv(1);
	if(!*sub){
		Con_SafePrintf("%s <substring> : search through commands"
			" and cvars for the given substring\n", Cmd_Argv(0));
		return;
	}
	c8 buf[256];
	s32 hits = 0;
	for(cmd_function_t *cmd = cmd_functions; cmd; cmd = cmd->next)
		if(SDL_strcasestr(cmd->name, sub)){
			Con_SafePrintf("%s\n",
				Cmd_Tint(cmd->name, sub, buf, sizeof(buf)));
			hits++;
		}
	for(cvar_t *var = cvar_vars; var; var = var->next)
		if(SDL_strcasestr(var->name, sub)){
			Con_SafePrintf("%s (current value: \"%s\")\n",
				Cmd_Tint(var->name, sub, buf, sizeof(buf)),
				var->string);
			hits++;
		}
	if(!hits)
		Con_SafePrintf("no cvars nor commands contain that"
				" substring\n");
}

void Cmd_Init()
{
	Cmd_AddCommand("cmdlist", Cmd_List_f); //johnfitz
	Cmd_AddCommand("unalias", Cmd_Unalias_f); //johnfitz
	Cmd_AddCommand("unaliasall", Cmd_Unaliasall_f); //johnfitz
	Cmd_AddCommand("stuffcmds", Cmd_StuffCmds_f);
	Cmd_AddCommand("exec", Cmd_Exec_f);
	Cmd_AddCommand("echo", Cmd_Echo_f);
	Cmd_AddCommand("alias", Cmd_Alias_f);
	Cmd_AddCommand("cmd", Cmd_ForwardToServer);
	Cmd_AddCommand("wait", Cmd_Wait_f);
	Cmd_AddCommand("apropos", Cmd_Apropos_f);
	Cmd_AddCommand("find", Cmd_Apropos_f);
}

void Cmd_TokenizeString(const c8 *text)
{ // Parses the given string into command line tokens.
	for(s32 i = 0; i < cmd_argc; i++)
		Z_Free(cmd_argv[i]); // clear the args from the last string
	cmd_argc = 0;
	cmd_args = NULL;
	while(1){
		while(*text && *text <= ' ' && *text != '\n')
			text++; // skip whitespace up to a /n
		if(*text == '\n'){
			text++; // a newline seperates commands in the buffer
			break;
		}
		if(!*text) return;
		if(cmd_argc == 1) cmd_args = (c8 *)text;
		text = COM_Parse(text);
		if(!text) return;
		if(cmd_argc < MAX_ARGS){
			cmd_argv[cmd_argc] = Z_Malloc(strlen(com_token) + 1);
			strcpy(cmd_argv[cmd_argc], com_token);
			cmd_argc++;
		}
	}
}

cmd_function_t *Cmd_AddCommand2(const c8 *cmd_name, xcommand_t function,
				cmd_source_t srctype)
{
	// fail if the command is a variable name
	if(Cvar_VariableString(cmd_name)[0]){
	  Con_Printf("Cmd_AddCommand: %s already defined as a var\n", cmd_name);
		return NULL;
	}
	// fail if the command already exists
	cmd_function_t *cmd = cmd_functions;
	for(; cmd; cmd = cmd->next){
		if(!strcmp(cmd_name, cmd->name) && cmd->srctype == srctype){
			if(cmd->function != function && function)
		   Con_Printf("Cmd_AddCommand: %s already defined\n", cmd_name);
			return NULL;
		}
	}
	if(host_initialized){
		cmd = (cmd_function_t *)malloc(sizeof(*cmd)+strlen(cmd_name)+1);
		if(!cmd)
		    Sys_Error("Cmd_AddCommand2: out of memory(%s)", cmd_name);
		cmd->name = strcpy((c8*)(cmd + 1), cmd_name);
	}else{
		cmd = (cmd_function_t *) Hunk_Alloc(sizeof(*cmd));
		cmd->name = (c8*)cmd_name;
	}
	cmd->function = function;
	cmd->srctype = srctype;
	//johnfitz -- insert each entry in alphabetical order
	if(cmd_functions == NULL || strcmp(cmd->name, cmd_functions->name) < 0){
		cmd->next = cmd_functions; //insert at front
		cmd_functions = cmd;
	}else{ //insert later
		cmd_function_t *cursor, *prev; //johnfitz -- sorted list insert
		prev = cmd_functions;
		cursor = cmd_functions->next;
		while((cursor != NULL) && (strcmp(cmd->name,cursor->name) > 0)){
			prev = cursor;
			cursor = cursor->next;
		}
		cmd->next = prev->next;
		prev->next = cmd;
	}
	return cmd;
}

void Cmd_ListCompletions(const c8 *text)
{
	s32 len = strlen(text);
	s32 tot = 0;
	for(cmd_function_t *cmd = cmd_functions; cmd; cmd = cmd->next)
		if(!len || !strncmp(text, cmd->name, len))
			++tot;
	for(cvar_t *cvar = cvar_vars; cvar; cvar = cvar->next)
		if(!len || !strncmp(text, cvar->name, len))
			++tot;
	if(tot <= 1) return;
	Con_SafePrintf("\n");
	for(cmd_function_t *cmd = cmd_functions; cmd; cmd = cmd->next)
		if(!len || !strncmp(text, cmd->name, len))
			Con_SafePrintf("(cmd) %s\n", cmd->name);
	for(cvar_t *cvar = cvar_vars; cvar; cvar = cvar->next)
		if(!len || !strncmp(text, cvar->name, len))
			Con_SafePrintf("(var) %s\n", cvar->name);
}

bool Cmd_Exists(const c8 *cmd_name)
{
	for(cmd_function_t *cmd = cmd_functions; cmd; cmd = cmd->next)
		if(!strcmp(cmd_name, cmd->name)) return 1;
	return 0;
}

c8 *Cmd_CompleteCommand(c8 *partial)
{
	s32 len = strlen(partial);
	if(!len) return NULL;
	for(cmd_function_t *cmd = cmd_functions; cmd; cmd = cmd->next)
		if(!strncmp(partial, cmd->name, len)) // check functions
			return cmd->name;
	return NULL;
}

bool Cmd_ExecuteString(const c8 *text, cmd_source_t src)
{ // A complete command line has been parsed, so try to execute it
	cmd_source = src;
	Cmd_TokenizeString(text);
	if(!Cmd_Argc()) return 1; // no tokens
	for(cmd_function_t *cmd = cmd_functions; cmd; cmd = cmd->next)
		if(!SDL_strcasecmp(cmd_argv[0], cmd->name)){ // check functions
		//src_server may only execute server commands (such commands
		//must be safe to parse within the context of a network message,
		//so no disconnect/connect/playdemo/etc)
			if(src == src_server && cmd->srctype != src_server)
				continue;
			cmd->function();
			return 1;
		}
	for(cmdalias_t *a = cmd_alias; a; a = a->next) // check alias
		if(!SDL_strcasecmp(cmd_argv[0], a->name)){
			Cbuf_InsertText(a->value);
			return 1;
		}
	if(src != src_command)
		return 0;
	if(!Cvar_Command()) // check cvars
		Con_Printf("Unknown command \"%s\"\n", Cmd_Argv(0));
	return 1;
}

void Cmd_ForwardToServer()
{ // Sends the entire command line over to the server
	if(cls.state != ca_connected){
		Con_Printf("Can't \"%s\", not connected\n", Cmd_Argv(0));
		return;
	}
	if(cls.demoplayback) return; // not really connected
	MSG_WriteByte(&cls.message, clc_stringcmd);
	if(SDL_strcasecmp(Cmd_Argv(0), "cmd") != 0){
		SZ_Print(&cls.message, Cmd_Argv(0));
		SZ_Print(&cls.message, " ");
	}
	if(Cmd_Argc() > 1) SZ_Print(&cls.message, Cmd_Args());
	else SZ_Print(&cls.message, "\n");
}
