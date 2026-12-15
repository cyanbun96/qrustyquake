// Copyright(C) 1996-1997 Id Software, Inc. GPLv3 See LICENSE for details.
// host.c -- coordinates spawning and killing of local servers
#include "quakedef.h"

static s32 host_hunklevel;
static jmp_buf host_abortserver;

static void Max_Fps_f(cvar_t *var)
{
	if(var->value > 72 || var->value <= 0){
		if(!host_netinterval)
			Con_Printf("Using renderer/network isolation.\n");
		host_netinterval = 1.0/72;
	}else{
		if(host_netinterval)
			Con_Printf("Disabling renderer/network isolation.\n");
		host_netinterval = 0;
	}
}

void Host_EndGame(c8 *message, ...)
{
	c8 string[1024];
	va_list argptr;
	va_start(argptr, message);
	vsnprintf(string, sizeof(string), message, argptr);
	va_end(argptr);
	Con_DPrintf("Host_EndGame: %s\n", string);
	if(sv.active) Host_ShutdownServer(0);
	if(cls.state == ca_dedicated) // dedicated servers exit
		Sys_Error("Host_EndGame: %s\n", string);
	cls.demonum != -1 ? CL_NextDemo() : CL_Disconnect();
	longjmp(host_abortserver, 1);
}

void Host_Error(c8 *error, ...)
{
	c8 string[1024];
	static bool inerror = 0;
	if(inerror) Sys_Error("Host_Error: recursively entered");
	inerror = 1;
	R_ThreadsSync(); // a frame may have been cut short
	PR_SwitchQCVM(NULL);
	SCR_EndLoadingPlaque();	// reenable screen updates
	va_list argptr;
	va_start(argptr, error);
	vsnprintf(string, sizeof(string), error, argptr);
	va_end(argptr);
	Con_Printf("Host_Error: %s\n", string);
	if(sv.active) Host_ShutdownServer(0);
	if(cls.state == ca_dedicated) // dedicated servers exit
		Sys_Error("Host_Error: %s\n", string);
	CL_Disconnect();
	cls.demonum = -1;
	cl.intermission = 0;
	inerror = 0;
	longjmp(host_abortserver, 1);
}

void Host_FindMaxClients()
{
	svs.maxclients = 1;
	s32 i = COM_CheckParm("-dedicated");
	if(i){
		cls.state = ca_dedicated;
		if(i!=(com_argc - 1)) svs.maxclients = atoi(com_argv[i + 1]);
		else svs.maxclients = 8;
	}else cls.state = ca_disconnected;
	i = COM_CheckParm("-listen");
	if(i){
		if(cls.state == ca_dedicated)
	       Sys_Error("Only one of -dedicated or -listen can be specified");
		if(i!=(com_argc - 1)) svs.maxclients = atoi(com_argv[i + 1]);
		else svs.maxclients = 8;
	}
	if(svs.maxclients < 1) svs.maxclients = 8;
	else if(svs.maxclients > MAX_SCOREBOARD)svs.maxclients = MAX_SCOREBOARD;
	svs.maxclientslimit = svs.maxclients;
	if(svs.maxclientslimit < 4) svs.maxclientslimit = 4;
svs.clients = Hunk_AllocName(svs.maxclientslimit * sizeof(client_t), "clients");
	if(svs.maxclients > 1) Cvar_SetValue("deathmatch", 1.0);
	else Cvar_SetValue("deathmatch", 0.0);
}


void Host_InitLocal()
{
	Host_InitCommands();
	Cvar_RegisterVariable(&host_framerate);
	Cvar_RegisterVariable(&host_speeds);
	Cvar_RegisterVariable(&sys_ticrate);
	Cvar_RegisterVariable(&serverprofile);
	Cvar_RegisterVariable(&fraglimit);
	Cvar_RegisterVariable(&timelimit);
	Cvar_RegisterVariable(&teamplay);
	Cvar_RegisterVariable(&samelevel);
	Cvar_RegisterVariable(&noexit);
	Cvar_RegisterVariable(&skill);
	Cvar_RegisterVariable(&developer);
	Cvar_RegisterVariable(&deathmatch);
	Cvar_RegisterVariable(&coop);
	Cvar_RegisterVariable(&pausable);
	Cvar_RegisterVariable(&temp1);
	Cvar_RegisterVariable(&host_maxfps); // johnfitz
	Cvar_SetCallback(&host_maxfps, Max_Fps_f);
	Max_Fps_f(&host_maxfps);
	Cvar_RegisterVariable(&host_timescale); // johnfitz
	Cvar_RegisterVariable(&max_edicts); //johnfitz
	Cvar_RegisterVariable(&campaign);
	Cvar_RegisterVariable(&horde);
	Cvar_RegisterVariable(&sv_cheats);
	Cvar_RegisterVariable(&cl_nocsqc);
	Cvar_RegisterVariable(&exitstyle);
	Host_FindMaxClients();
}

void Host_WriteConfiguration()
{ // Writes key bindings and archived cvars to config.cfg dedicated servers
  // initialize the host but don't parse and set the config.cfg cvars
	if(host_initialized && cls.state != ca_dedicated){
		FILE *f = fopen(va("%s/config.cfg", com_gamedir), "w");
		if(!f){
			Con_Printf("Couldn't write config.cfg.\n");
			return;
		}
		Key_WriteBindings(f);
		Cvar_WriteVariables(f);
		fclose(f);
		Con_SafePrintf("Wrote %s/config.cfg\n", com_gamedir);
	}
}

void SV_ClientPrintf(const c8 *fmt, ...) // Sends text across to be displayed 
{
	c8 string[1024];
	va_list argptr;
	va_start(argptr, fmt);
	vsnprintf(string, sizeof(string), fmt, argptr);
	va_end(argptr);
	MSG_WriteByte(&host_client->message, svc_print);
	MSG_WriteString(&host_client->message, string);
}

void SV_BroadcastPrintf(const c8 *fmt, ...)
{ // Sends text to all active clients
	c8 string[1024];
	va_list argptr;
	va_start(argptr, fmt);
	vsnprintf(string, sizeof(string), fmt, argptr);
	va_end(argptr);
	for(s32 i = 0; i < svs.maxclients; i++)
		if(svs.clients[i].active && svs.clients[i].spawned){
			MSG_WriteByte(&svs.clients[i].message, svc_print);
			MSG_WriteString(&svs.clients[i].message, string);
		}
}

void Host_ClientCommands(c8 *fmt, ...)
{ // Send text over to the client to be executed
	c8 string[1024];
	va_list argptr;
	va_start(argptr, fmt);
	vsnprintf(string, sizeof(string), fmt, argptr);
	va_end(argptr);
	MSG_WriteByte(&host_client->message, svc_stufftext);
	MSG_WriteString(&host_client->message, string);
}


void SV_DropClient(bool crash)
{ // Called when the player is getting totally kicked off the host
  // if(crash = 1), don't bother sending signofs
	if(!crash){
		// send any final messages(don't check for errors)
		if(NET_CanSendMessage(host_client->netconnection)){
			MSG_WriteByte(&host_client->message, svc_disconnect);
			NET_SendMessage(host_client->netconnection,
					&host_client->message);
		}
		if(host_client->edict && host_client->spawned){
			// call the prog function for removing a client this
			// will set the body to a dead frame, among other things
			s32 saveSelf = pr_global_struct->self;
			pr_global_struct->self =
			    EDICT_TO_PROG(host_client->edict);
			PR_ExecuteProgram(pr_global_struct->ClientDisconnect);
			pr_global_struct->self = saveSelf;
		}
		Sys_Printf("Client %s removed\n", host_client->name);
	}
	NET_Close(host_client->netconnection); // break the net connection
	host_client->netconnection = NULL;
	host_client->active = 0; // free the client(the body stays around)
	host_client->name[0] = 0;
	host_client->old_frags = -999999;
	net_activeconnections--;
	// send notification to all clients
	client_t *client = svs.clients;
	for(s32 i = 0; i < svs.maxclients; i++, client++){
		if(!client->active) continue;
		MSG_WriteByte(&client->message, svc_updatename);
		MSG_WriteByte(&client->message, host_client - svs.clients);
		MSG_WriteString(&client->message, "");
		MSG_WriteByte(&client->message, svc_updatefrags);
		MSG_WriteByte(&client->message, host_client - svs.clients);
		MSG_WriteShort(&client->message, 0);
		MSG_WriteByte(&client->message, svc_updatecolors);
		MSG_WriteByte(&client->message, host_client - svs.clients);
		MSG_WriteByte(&client->message, 0);
	}
}

void Host_ShutdownServer(bool crash)
{ // This only happens at the end of a game, not between levels
	u8 message[4];
	if(!sv.active)
		return;
	sv.active = false;
	// stop all client sounds immediately
	if(cls.state == ca_connected)
		CL_Disconnect();
	// flush any pending messages - like the score!!!
	f64 start = Sys_DoubleTime();
	s32 count;
	do{
		count = 0;
		host_client = svs.clients;
		for(s32 i = 0; i<svs.maxclients; i++, host_client++){
			if(!(host_client->active&&host_client->message.cursize))
				continue;
			if(NET_CanSendMessage(host_client->netconnection)){
				NET_SendMessage(host_client->netconnection,
						&host_client->message);
				SZ_Clear(&host_client->message);
			}else{
				NET_GetMessage(host_client->netconnection);
				count++;
			}
		}
		if((Sys_DoubleTime() - start) > 3.0)
			break;
	}
	while(count);
	// make sure all the clients know we're disconnecting
	sizebuf_t buf;
	buf.data = message;
	buf.maxsize = 4;
	buf.cursize = 0;
	MSG_WriteByte(&buf, svc_disconnect);
	count = NET_SendToAll(&buf, 5.0);
	if(count)
Con_Printf("Host_ShutdownServer: NET_SendToAll failed for %u clients\n", count);
	PR_SwitchQCVM(&sv.qcvm);
	host_client = svs.clients;
	for(s32 i = 0; i < svs.maxclients; i++, host_client++)
		if(host_client->active)
			SV_DropClient(crash);
	PR_SwitchQCVM(NULL);
	// clear structures
	memset(svs.clients, 0, svs.maxclientslimit*sizeof(client_t));
}

void Host_ClearMemory() // This clears all the memory used by both the client
{ // and server, but does not reinitialize anything.
	Con_DPrintf("Clearing memory\n");
	R_ThreadsSync();
	if(cl.qcvm.extfuncs.CSQC_Shutdown){
		PR_SwitchQCVM(&cl.qcvm);
		PR_ExecuteProgram(qcvm->extfuncs.CSQC_Shutdown);
		qcvm->extfuncs.CSQC_Shutdown = 0;
		PR_SwitchQCVM(NULL);
	}
	D_FlushCaches(0);
	Mod_ClearAll();
	Sky_ResetFog();
	PR_ClearProgs(&sv.qcvm);
	PR_ClearProgs(&cl.qcvm);
	if(host_hunklevel) Hunk_FreeToLowMark(host_hunklevel);
	cls.signon = 0;
	memset(&sv, 0, sizeof(sv));
	CL_FreeState();
}

f64 Host_GetFrameInterval()
{
	if((host_maxfps.value || cls.state==ca_disconnected) && !cls.timedemo){
		f32 maxfps;
		if(cls.state == ca_disconnected){
			maxfps = 60;
			if(host_maxfps.value)
				maxfps = q_min(maxfps, host_maxfps.value);
			maxfps = CLAMP(10.f, maxfps, 10000000.f);
		}
		else maxfps = CLAMP(10.f, host_maxfps.value, 10000000.f);
		return 1.0 / maxfps;
	}
	return 0.0;
}

static void Host_AdvanceTime(f64 dt)
{
	realtime += dt;
	static f64 oldrealtime; // last frame run
	host_frametime = realtime - oldrealtime;
	oldrealtime = realtime;
	if(host_timescale.value > 0)
		host_frametime *= host_timescale.value;
	else if(host_framerate.value > 0)
		host_frametime = host_framerate.value;
	else if(host_maxfps.value)// don't allow really long or short frames
		host_frametime = CLAMP(0.0001, host_frametime, 0.1);
}

static void Host_CheckAutosave()
{
	f32 health_change, speed, elapsed, score;
	if(!sv_autosave.value || sv_autosave_interval.value <= 0.f ||
	  svs.maxclients != 1 || sv_player->v.health <= 0.f || cl.intermission)
		return;
	if(cls.signon == SIGNONS){
		// Track new secrets
		if(pr_global_struct->found_secrets != sv.autosave.prev_secrets){
		    sv.autosave.prev_secrets=pr_global_struct->found_secrets;
			sv.autosave.secret_boost = 1.f;
		}
		else
			sv.autosave.secret_boost = q_max(0.f,
				sv.autosave.secret_boost-host_frametime/1.5f);
	}
	if(!sv.autosave.prev_health)//Track health changes
		sv.autosave.prev_health = sv_player->v.health;
	health_change = sv_player->v.health - sv.autosave.prev_health;
	if(health_change < 0.f)
		if(health_change < -3.f || sv_player->v.health < 100.f ||
				sv_player->v.watertype == CONTENTS_SLIME ||
				sv_player->v.watertype == CONTENTS_LAVA)
			sv.autosave.hurt_time = qcvm->time;
	sv.autosave.prev_health = sv_player->v.health;
	if(sv_player->v.button0)//Track attacking
		sv.autosave.shoot_time = qcvm->time;
	// Time spent with cheats active doesn't count
	if(sv_player->v.movetype == MOVETYPE_NOCLIP || (s32)sv_player->v.flags
			& (FL_GODMODE|FL_NOTARGET)){
		sv.autosave.cheat += host_frametime;
		return;
	}
	if(qcvm->time - sv.autosave.hurt_time < 3.f)
		return;//Don't save if the player has been hurt recently
	if(qcvm->time - sv.autosave.shoot_time < 3.f)
		return;//Don't save if the player has fired recently
	speed = VectorLength(sv_player->v.velocity);
	if(speed > 100.f)
		return;//Only save when the player slows down a bit
	//Copper's func_void holds the player at the bottom for a bit before
	//inflicting damage, so we can't assume it's safe to save just because
	//we're no longer falling
	if((s32)sv_player->v.movetype == MOVETYPE_NONE)
		return;
	elapsed = qcvm->time - sv.autosave.time - sv.autosave.cheat;
	if(elapsed < 3.f)
		return;//Don't save too often
	//Compute a normalized autosave score
	//Base value is the fraction of the autosave interval already passed
	score = elapsed / sv_autosave_interval.value;
	//Scale down the score if health + armor is below 100
	//(save less often with lower health)
	score *= q_min(100.f, (sv_player->v.health + sv_player->v.armortype
				* sv_player->v.armorvalue)) / 100.f;
	//Boost the score right after picking up health
	score += q_max(0.f, health_change) / 100.f;
	//Lower score a bit based on speed(favor standing still/slowing down)
	score -= (speed / 100.f) * 0.25f;
	//Boost the score after finding a secret
	score += sv.autosave.secret_boost * 0.25f;
	//Boost the score after teleporting
	score += CLAMP(0.f, 1.f - (qcvm->time - sv_player->v.teleport_time)
			/ 1.5f, 1.f) * 0.5f;
	//Only save if the score is high enough
	if(score < 1.f) return;
	sv.autosave.time = qcvm->time;
	sv.autosave.cheat = 0;
	Cbuf_AddText(va("save auto_%s 0\n", sv.name));
}

void Host_ServerFrame()
{
	pr_global_struct->frametime = host_frametime; // run the world state
	SV_ClearDatagram(); // set the time and clear the general datagram
	SV_CheckForNewClients(); // check for new clients
	SV_RunClients(); // read client messages
	// move things around and think
	// always pause in single player if in console or menus
	if(!sv.paused && (svs.maxclients > 1 || key_dest == key_game))
		SV_Physics();
	SV_SendClientMessages(); // send all messages to the clients
	Host_CheckAutosave();
}

void Host_PrintTimes(const f64 t[],const c8 *names[], s32 count, bool showtotal)
{
	c8 line[1024];
	f64 total = 0.0;
	s32 i, worst;
	for(i = 0, worst = -1; i < count; i++){
		if(worst == -1 || t[i] > t[worst]) worst = i;
		total += t[i];
	}
	if(showtotal)snprintf(line,sizeof(line),"%5.2f tot | ",total*1000.0);
	else line[0] = '\0';
	for(i = 0; i < count; i++){
		c8 entry[256];
		snprintf(entry,sizeof(entry),"%5.2f %s",t[i]*1000.0,names[i]);
		if(i != 0) SDL_strlcat(line, " | ", sizeof(line));
		SDL_strlcat(line, entry, sizeof(line));
	}
	Con_Printf("%s\n", line);
}

static void CL_LoadCSProgs()
{
	PR_ClearProgs(&cl.qcvm);
	if(!(pr_checkextension.value && !cl_nocsqc.value))
		return; // only try to use csqc if qc extensions are enabled.
	PR_SwitchQCVM(&cl.qcvm);
	// try csprogs.dat first, then fall back on progs.dat in case someone
	// tried merging the two. we only care about it if it actually contains
	// a CSQC_DrawHud, otherwise its either just a(misnamed) ssqc progs or a
	// full csqc progs that would just crash us on 3d stuff.
	if((PR_LoadProgs("csprogs.dat", false) &&
	    (qcvm->extfuncs.CSQC_DrawHud||qcvm->extfuncs.CSQC_DrawScores))||
	    (PR_LoadProgs("progs.dat",false)&&qcvm->extfuncs.CSQC_DrawHud)){
		qcvm->max_edicts =
			CLAMP(MIN_EDICTS, (s32)max_edicts.value, MAX_EDICTS);
		qcvm->edicts =
			(edict_t *)malloc(qcvm->max_edicts * qcvm->edict_size);
		qcvm->num_edicts = 1;
		memset(qcvm->edicts, 0, qcvm->num_edicts * qcvm->edict_size);
		if(!qcvm->extfuncs.CSQC_DrawHud){
		// no simplecsqc entry points... abort entirely!
			PR_ClearProgs(qcvm);
			PR_SwitchQCVM(NULL);
			return;
		}
		// set a few globals, if they exist
		if(qcvm->extglobals.maxclients)
			*qcvm->extglobals.maxclients = cl.maxclients;
		pr_global_struct->time = cl.time;
		pr_global_struct->mapname = PR_SetEngineString(cl.mapname);
		pr_global_struct->total_monsters = cl.stats[STAT_TOTALMONSTERS];
		pr_global_struct->total_secrets = cl.stats[STAT_TOTALSECRETS];
		pr_global_struct->deathmatch = cl.gametype;
		pr_global_struct->coop =
			(cl.gametype == GAME_COOP) && cl.maxclients != 1;
		if(qcvm->extglobals.player_localnum)
			*qcvm->extglobals.player_localnum = cl.viewentity - 1;
			// this is a guess, but is important for scoreboards.
		// set a few worldspawn fields too
		qcvm->edicts->v.solid = SOLID_BSP;
		qcvm->edicts->v.modelindex = 1;
		qcvm->edicts->v.model = PR_SetEngineString(cl.worldmodel->name);
		VectorCopy(cl.worldmodel->mins, qcvm->edicts->v.mins);
		VectorCopy(cl.worldmodel->maxs, qcvm->edicts->v.maxs);
		qcvm->edicts->v.message = PR_SetEngineString(cl.levelname);
		// and call the init function... if it exists.
		if(qcvm->extfuncs.CSQC_Init){
			G_FLOAT(OFS_PARM0) = false;
			G_INT(OFS_PARM1) = PR_SetEngineString("QrustyQuake");
			G_FLOAT(OFS_PARM2) = 10000 * VERSION;
			PR_ExecuteProgram(qcvm->extfuncs.CSQC_Init);
		}
		// its drawing mixes by alpha whatever r_alphastyle is, and
		// a HUD draws from the first frame, so while loading
		// (see R_NewMap)
		R_BuildColorMixLUT(0);
	}
	else
		PR_ClearProgs(qcvm);
	PR_SwitchQCVM(NULL);
}

void _Host_Frame(f32 time)
{ // Runs all active servers
	static f64 accumtime = 0;
	static f64 time1, time2, time3;
	time1 = Sys_DoubleTime();
	if(setjmp(host_abortserver))
		return;	// something bad happened, or the server disconnected
	bool ranserver = 0;
	rand(); // keep the random time dependent
	Host_AdvanceTime(time);
	// for renderer/server isolation, in game time so host_timescale and
	// host_framerate apply
	if(host_netinterval)
		accumtime = CLAMP(0.0, accumtime + host_frametime, 0.2);
	Sys_SendKeyEvents(); // get new key events
	Cbuf_Execute(); // process console commands
	if(Cbuf_RanQuakeRC()) M_QuakeRCRan();
	NET_Poll();
	if(cl.sendprespawn){
		CL_LoadCSProgs();
		cl.sendprespawn = 0;
		MSG_WriteByte(&cls.message, clc_stringcmd);
		MSG_WriteString(&cls.message, "prespawn");
		vid.recalc_refdef = 1;
	}
	CL_AccumulateCmd();
	// Run the server+networking(client->server->client), at a different 
	// rate from everything else
	if(accumtime >= host_netinterval){
		f32 realframetime = host_frametime;
		// whole 1/72 s ticks, the rest carried over, so the server
		// runs at WinQuake's rate whatever the frame rate: taking all
		// of accumtime gave 62.5 Hz at 250 fps, 55 at 165, 50 at 100.
		// Frames longer than a tick merge their ticks into one
		if(host_netinterval){
			host_frametime = host_netinterval
				* (s32)(accumtime / host_netinterval);
			accumtime -= host_frametime;
		}
		CL_SendCmd();
		if(sv.active){
			PR_SwitchQCVM(&sv.qcvm);
			Host_ServerFrame();
			PR_SwitchQCVM(NULL);
		}
		host_frametime = realframetime;
		Cbuf_Waited();
		ranserver = 1;
	}
	if(cls.state == ca_connected) // fetch results from server
		CL_ReadFromServer();
	if(host_speeds.value) // update video
		time2 = Sys_DoubleTime();
	SCR_UpdateScreen();
	if(host_speeds.value)
		time3 = Sys_DoubleTime();
	if(cls.signon == SIGNONS){ // update audio
		S_Update(r_origin, vpn, vright, vup);
		CL_DecayLights();
	}else S_Update(vec3_origin, vec3_origin, vec3_origin, vec3_origin);
	CDAudio_Update();
	if(host_speeds.value){
		static f64 pass[3] = {0.0, 0.0, 0.0};
		static f64 elapsed = 0.0;
		static s32 numframes = 0;
		static s32 numserverframes = 0;
		time1 = time2 - time1;
		time2 = time3 - time2;
		time3 = Sys_DoubleTime() - time3;
		if(ranserver || host_speeds.value < 0.f){
			pass[0] += time1;
			numserverframes++;
		}
		numframes++;
		pass[1] += time2;
		pass[2] += time3;
		elapsed += time;
		if(elapsed >= host_speeds.value * 0.375){
			const c8 *names[3] = {"server", "gfx", "snd"};
			pass[0] /= q_max(numserverframes, 1);
			pass[1] /= numframes;
			pass[2] /= numframes;
			Host_PrintTimes(pass, names, Q_COUNTOF(pass),
					host_speeds.value < 0.f);
			pass[0] = pass[1] = pass[2] = elapsed = 0.0;
			numframes = numserverframes = 0;
		}
	}
	host_framecount++;
}

void Host_Frame(f32 time)
{
	static f64 timetotal;
	static s32 timecount;
	if(!serverprofile.value){ _Host_Frame(time); return; }
	f64 time1 = Sys_DoubleTime();
	_Host_Frame(time);
	f64 time2 = Sys_DoubleTime();
	timetotal += time2 - time1;
	timecount++;
	if(timecount < 1000) return;
	s32 m = timetotal * 1000 / timecount;
	timecount = 0;
	timetotal = 0;
	s32 c = 0;
	for(s32 i = 0; i < svs.maxclients; i++)
		if(svs.clients[i].active) c++;
	Con_Printf("serverprofile: %2i clients %2i msec\n", c, m);
}

bool Host_LoadPalette()
{ // the game's palette and colormap, at startup and on "game". 1 if changed
	u8 pal[768], cmap[256 * 64];
	FILE *f; // Custom palettes
	COM_FOpenFile("gfx/custompalette.lmp", &f, NULL);
	if(!f) COM_FOpenFile("gfx/palette.lmp", &f, NULL);
	if(!f) Sys_Error("Couldn't load gfx/palette.lmp");
	if(fread(pal, 768, 1, f) != 1)
		Sys_Error("Failed reading gfx/palette.lmp");
	fclose(f);
	COM_FOpenFile("gfx/customcolormap.lmp", &f, NULL);
	if(!f) COM_FOpenFile("gfx/colormap.lmp", &f, NULL);
	if(!f) Sys_Error("Couldn't load gfx/colormap.lmp");
	if(fread(cmap, 256 * 64, 1, f) != 1)
		Sys_Error("TexMgr_LoadPalette: colormap read error");
	fclose(f);
	if(!host_basepal){
		host_basepal = (u8 *) Hunk_AllocName(768, "basepal");
		host_colormap = (u8 *) Hunk_AllocName(256 * 64, "colormap");
	}else if(!memcmp(host_basepal, pal, 768)
			&& !memcmp(host_colormap, cmap, 256 * 64))
		return 0;
	memcpy(host_basepal, pal, 768); // in place, entities point at it
	memcpy(host_colormap, cmap, 256 * 64);
	return 1;
}

void Host_Init()
{
	com_argc = host_parms.argc;
	com_argv = (c8 **)host_parms.argv;
	Memory_Init(host_parms.membase, host_parms.memsize);
	Cbuf_Init();
	Cmd_Init();
	V_Init();
	Chase_Init();
	Cvar_Init();
	COM_Init();
	COM_InitFilesystem();
	Host_InitLocal();
	W_LoadWadFile();
	Key_Init();
	Con_Init();
	M_Init();
	PR_Init();
	Mod_Init();
	NET_Init();
	SV_Init();
	Con_Printf("Exe: %s, " __TIME__ " " __DATE__ "\n", Version_Platform());
	Con_Printf("%4.1f megabyte heap\n", host_parms.memsize / (1024*1024.0));
	R_InitTextures(); // needed even for dedicated servers
	if(cls.state != ca_dedicated){
		Host_LoadPalette();
		IN_Init();
		VID_Init();
		Draw_Init();
		SCR_Init();
		R_Init();
		S_Init();
		CDAudio_Init();
		Sbar_Init();
		CL_Init();
		ExtraMaps_NewGame();
		Modlist_Init();
	}
	LOC_Init(); // for 2021 rerelease support.
	Cbuf_InsertText("exec quake.rc\n");
	IN_MLookDown();
	Hunk_AllocName(0, "-HOST_HUNKLEVEL-");
	host_hunklevel = Hunk_LowMark();
	host_initialized = 1;
	Sys_Printf("========Quake Initialized=========\n");
}

void Host_Shutdown()
{
	static bool isdown = 0;
	if(isdown){
		printf("recursive shutdown\n");
		return;
	}
	isdown = 1;
	R_ThreadsShutdown();
	// keep Con_Printf from trying to update the screen
	scr_disabled_for_loading= 1;
	Host_WriteConfiguration();
	CDAudio_Shutdown();
	NET_Shutdown();
	S_Shutdown();
	if(cls.state != ca_dedicated){
		IN_Shutdown();	// input is only initialized in Host_Init if
		VID_Shutdown(); // we're not dedicated -- kristian
	}
}
