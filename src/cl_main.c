// Copyright(C) 1996-1997 Id Software, Inc. GPLv3 See LICENSE for details.
// cl_main.c  -- client main loop
#include "quakedef.h"

void CL_SetStat_f()
{
	for(s32 i = 1, argc = Cmd_Argc(); i + 1 < argc; i += 2){
		s32 stnum = atoi(Cmd_Argv(i));
		if(stnum < 0 || stnum >= MAX_CL_STATS)
		 Host_Error("CL_SetStat_f: stnum(%d) >= MAX_CL_STATS\n", stnum);
		f64 value = atof(Cmd_Argv(i + 1));
		cl.statsf[stnum] = (f32)value;
		cl.stats[stnum] = (s32)value;
	}
}

void CL_SetStatString_f()
{
	for(s32 i = 1, argc = Cmd_Argc(); i + 1 < argc; i += 2){
		s32 stnum = atoi(Cmd_Argv(i));
		if(stnum < 0 || stnum >= MAX_CL_STATS)
	   Host_Error("CL_SetStatString_f: stnum(%d) >= MAX_CL_STATS\n", stnum);
		free(cl.statss[stnum]);
		cl.statss[stnum] = strdup(Cmd_Argv(i + 1));
	}
}

void CL_FreeState()
{
	if(cl.qcvm.extfuncs.CSQC_Shutdown){
		PR_SwitchQCVM(&cl.qcvm);
		PR_ExecuteProgram(qcvm->extfuncs.CSQC_Shutdown);
		qcvm->extfuncs.CSQC_Shutdown = 0;
		PR_SwitchQCVM(NULL);
	}
	for(s32 i = 0; i < MAX_CL_STATS; i++)
		free(cl.statss[i]);
	PR_ClearProgs(&cl.qcvm);
	memset(&cl, 0, sizeof(cl));
}

void CL_ClearState()
{
	if(cl.qcvm.extfuncs.CSQC_Shutdown){
		PR_SwitchQCVM(&cl.qcvm);
		PR_ExecuteProgram(qcvm->extfuncs.CSQC_Shutdown);
		qcvm->extfuncs.CSQC_Shutdown = 0;
		PR_SwitchQCVM(NULL);
	}
	if(!sv.active) Host_ClearMemory();
	memset(&cl, 0, sizeof(cl)); // wipe the entire cl structure
	CL_FreeState();
	SZ_Clear(&cls.message);
	static efrag_t cl_efrags[MAX_EFRAGS];
	memset(cl_efrags, 0, sizeof(cl_efrags)); // clear other arrays
	// a map uses a few hundred of the MAX_EDICTS, leave the rest untouched
	memset(cl_entities, 0, q_max(cls.usedentities, 1)*sizeof(entity_t));
	cls.usedentities = 0;
	memset(cl_dlights, 0, sizeof(cl_dlights));
	memset(cl_lightstyle, 0, sizeof(cl_lightstyle));
	memset(cl_temp_entities, 0, sizeof(cl_temp_entities));
	memset(cl_beams, 0, sizeof(cl_beams));
	// allocate the efrags and chain together into a free list
	cl.free_efrags = cl_efrags;
	s32 i = 0;
	for(; i < MAX_EFRAGS - 1; i++)
		cl.free_efrags[i].entnext = &cl.free_efrags[i + 1];
	cl.free_efrags[i].entnext = NULL;
}

void CL_Disconnect() // Sends a disconnect message to the server
{ // This is also called on Host_Error, so it shouldn't cause any errors
	S_StopAllSounds(); // stop sounds(especially looping!)
	if(!keepmusic.value)CDAudio_Stop();
	if(cls.demoplayback) // if running a local server, shut it down
		CL_StopPlayback();
	else if(cls.state == ca_connected){
		if(cls.demorecording) CL_Stop_f();
		Con_DPrintf("Sending clc_disconnect\n");
		SZ_Clear(&cls.message);
		MSG_WriteByte(&cls.message, clc_disconnect);
		NET_SendUnreliableMessage(cls.netcon, &cls.message);
		SZ_Clear(&cls.message);
		NET_Close(cls.netcon);
		cls.state = ca_disconnected;
		if(sv.active) Host_ShutdownServer(0);
	}
	cls.demoplayback = cls.timedemo = 0;
	cl.intermission = 0;
	cls.signon = 0;
	cl.sendprespawn = 0;
	cls.sellscreen = 0;
	V_ResetCshift();
}

void CL_Disconnect_f()
{
	CL_Disconnect();
	if(sv.active) Host_ShutdownServer(0);
}

void CL_EstablishConnection(c8 *host)
{ // Host should be either "local" or a net address to be passed on
	if(cls.state == ca_dedicated || cls.demoplayback) return;
	CL_Disconnect();
	cls.netcon = NET_Connect(host);
	if(!cls.netcon) Host_Error("CL_Connect: connect failed\n");
	Con_DPrintf("CL_EstablishConnection: connected to %s\n", host);
	cls.demonum = -1; // not in the demo loop now
	cls.state = ca_connected;
	cls.signon = 0; // need all the signon messages before playing
}

void CL_SignonReply()
{ // An svc_signonnum has been received, perform a client side setup
	c8 str[8192];
	Con_DPrintf("CL_SignonReply: %i\n", cls.signon);
	switch(cls.signon){
	case 1:
		cl.sendprespawn = 1;
		break;
	case 2:
		MSG_WriteByte(&cls.message, clc_stringcmd);
		MSG_WriteString(&cls.message,
				va("name \"%s\"\n", cl_name.string));
		MSG_WriteByte(&cls.message, clc_stringcmd);
		MSG_WriteString(&cls.message,
				va("color %i %i\n", ((s32)cl_color.value) >> 4,
				   ((s32)cl_color.value) & 15));
		MSG_WriteByte(&cls.message, clc_stringcmd);
		sprintf(str, "spawn %s", cls.spawnparms);
		MSG_WriteString(&cls.message, str);
		break;
	case 3:
		MSG_WriteByte(&cls.message, clc_stringcmd);
		MSG_WriteString(&cls.message, "begin");
		Cache_Report(); // print remaining memory
		break;
	case 4:
		SCR_EndLoadingPlaque(); // allow normal screen updates
		break;
	}
}

void CL_NextDemo()
{ // Called to play the next demo in the demo loop
	c8 str[1024];
	if(cls.demonum == -1) return; // don't play demos
	if(cls.demonum == MAX_DEMOS || !cls.demos[cls.demonum][0]){
		cls.demonum = 0;
		if(!cls.demos[cls.demonum][0]){
			Con_Printf("No demos listed with startdemos\n");
			cls.demonum = -1;
			CL_Disconnect();
			return;
		}
	}
	SCR_BeginLoadingPlaque(); // stops the drawing until the demo's loaded
	sprintf(str, "playdemo %s\n", cls.demos[cls.demonum]);
	Cbuf_InsertText(str);
	cls.demonum++;
}

void CL_PrintEntities_f()
{
	entity_t *ent = cl_entities;
	for(s32 i = 0; i < cl.num_entities; i++, ent++){
		Con_Printf("%3i:", i);
		if(!ent->model){ Con_Printf("EMPTY\n"); continue; }
		Con_Printf("%s:%2i  (%5.1f,%5.1f,%5.1f) [%5.1f %5.1f %5.1f]\n",
			   ent->model->name, ent->frame, ent->origin[0],
			   ent->origin[1], ent->origin[2], ent->angles[0],
			   ent->angles[1], ent->angles[2]);
	}
}

dlight_t *CL_AllocDlight(s32 key)
{
	dlight_t *dl = cl_dlights;
	if(key){ // first look for an exact key match
		for(s32 i=0 ; i<MAX_DLIGHTS ; i++, dl++){
			if(dl->key == key){
				memset(dl, 0, sizeof(*dl));
				dl->key = key; // lit support via lordhavoc
				dl->color[0] = dl->color[1] = dl->color[2] = 1;
				return dl;
			}
		}
	}
	dl = cl_dlights; // then look for anything else
	for(s32 i=0 ; i<MAX_DLIGHTS ; i++, dl++){
		if(dl->die < cl.time){
			memset(dl, 0, sizeof(*dl));
			dl->key = key; //johnfitz --  lit support via lordhavoc
			dl->color[0] = dl->color[1] = dl->color[2] = 1;
			return dl;
		}
	}
	dl = &cl_dlights[0];
	memset(dl, 0, sizeof(*dl));
	dl->key = key; //johnfitz -- lit support via lordhavoc
	dl->color[0] = dl->color[1] = dl->color[2] = 1;
	return dl;
}

void CL_DecayLights()
{
	f32 time = cl.time - cl.oldtime;
	dlight_t *dl = cl_dlights;
	for(s32 i = 0; i < MAX_DLIGHTS; i++, dl++){
		if(dl->die < cl.time || !dl->radius)
			continue;
		dl->radius -= time * dl->decay;
		if(dl->radius < 0)
			dl->radius = 0;
	}
}

f32 CL_LerpPoint() // Determines the fraction between the last two messages
{ // that the objects should be put at.
	f32 f = cl.mtime[0] - cl.mtime[1];
	if(!f || cls.timedemo || (sv.active && !host_netinterval)){
		cl.time = cl.mtime[0];
		return 1;
	}
	if(f > 0.1){ // dropped packet, or start of demo
		cl.mtime[1] = cl.mtime[0] - 0.1;
		f = 0.1;
	}
	f32 frac = (cl.time - cl.mtime[1]) / f;
	if(frac < 0){
		if(frac < -0.01) cl.time = cl.mtime[1];
		frac = 0;
	}else if(frac > 1){
		if(frac > 1.01) cl.time = cl.mtime[0];
		frac = 1;
	}
	if(cl_nolerp.value) return 1; //johnfitz -- better nolerp behavior
	return frac;
}

static void CL_ResetTrail(entity_t *ent)
{
	ent->traildelay = 1.0 / 72;
	VectorCopy(ent->origin, ent->trailorg);
}

static void CL_RocketTrail(entity_t *ent, s32 type)
{ // at most WinQuake's 72 a second: every trail leaves at least a particle,
  // one a frame at high fps filled the pool. The margin keeps all of them
  // at 72 fps, where the f32 server time makes frames a bit short or long
	ent->traildelay -= cl.time - cl.oldtime;
	if(ent->traildelay > 0.001) return;
	R_RocketTrail(ent->trailorg, ent->origin, type);
	CL_ResetTrail(ent);
}

void CL_RelinkEntities()
{
	f32 frac = CL_LerpPoint(); // determine partial update time
	cl_numvisedicts = 0;
	for(s32 i = 0; i < 3; i++) // interpolate player info
		cl.velocity[i] = cl.mvelocity[1][i] + (f64)frac *
			((f64)cl.mvelocity[0][i] - cl.mvelocity[1][i]);
	SCR_UpdateZoom();
	if(cls.demoplayback){
		for(s32 j = 0; j < 3; j++){ // interpolate the angles
			f64 d = cl.mviewangles[0][j];
			d -= cl.mviewangles[1][j];
			if(d > 180) d -= 360;
			else if(d < -180) d += 360;
			cl.viewangles[j] = cl.mviewangles[1][j] + frac * d;
		}
	}
	f32 bobjrotate = anglemod(100 * cl.time);
	entity_t *ent = cl_entities + 1; // start on the entity after the world
	for(s32 i = 1; i < cl.num_entities; i++, ent++){
		if(!ent->model){ // empty slot
			if(ent->forcelink)
				R_RemoveEfrags(ent); // just became empty
			continue;
		} // if the object wasn't included in the last packet, remove it
		if(ent->msgtime != cl.mtime[0]){
			ent->model = NULL;
//johnfitz- next time this entity slot is reused, the lerp will need to be reset
			ent->lerpflags |= LERP_RESETMOVE|LERP_RESETANIM;
			continue;
		}
		bool newtrail = ent->forcelink;
		if(ent->forcelink){ // the entity was not updated in the last
					// message so move to the final spot
			VectorCopy(ent->msg_origins[0], ent->origin);
			VectorCopy(ent->msg_angles[0], ent->angles);
		}else{ // if the delta is large assume a teleport, don't lerp
			f32 f = frac;
			vec3_t delta;
			for(s32 j = 0; j < 3; j++){
				delta[j] = ent->msg_origins[0][j] -
					ent->msg_origins[1][j];
				if(delta[j] > 100 || delta[j] < -100){
					f = 1;//assume teleportation, not motion
					//johnfitz -- don't lerp teleports
					ent->lerpflags |= LERP_RESETMOVE;
					newtrail = 1;
				}
			}
			//johnfitz- don't cl_lerp entities that will be r_lerped
			if(r_lerpmove.value && (ent->lerpflags & LERP_MOVESTEP))
				f = 1;
			// interpolate the origin and angles
			for(s32 j = 0; j < 3; j++){
				ent->origin[j] = ent->msg_origins[1][j] +
					(f64)f * delta[j];
				f64 d = ent->msg_angles[0][j];
				d -= ent->msg_angles[1][j];
				if(d > 180)
					d -= 360;
				else if(d < -180)
					d += 360;
				ent->angles[j] = ent->msg_angles[1][j] + f * d;
			}
		}
		if(newtrail) CL_ResetTrail(ent);
		if(ent->model->flags & EF_ROTATE) // rotate bin objects locally
			ent->angles[1] = bobjrotate;
		if(ent->effects & EF_BRIGHTFIELD)
			R_EntityParticles(ent);
		dlight_t *dl;
		if(ent->effects & EF_MUZZLEFLASH){
			vec3_t fv, rv, uv;
			dl = CL_AllocDlight(i);
			VectorCopy(ent->origin, dl->origin);
			dl->origin[2] += 16;
			AngleVectors(ent->angles, fv, rv, uv);
			VectorMA(dl->origin, 18, fv, dl->origin);
			dl->radius = 200 + (rand() & 31);
			dl->minlight = 32;
			dl->die = cl.time + 0.1;
			//johnfitz -- assume muzzle flash accompanied by muzzle
			//flare, which looks bad when lerped
			if(r_lerpmodels.value != 2){ //no lerping for two frames
				if(ent == &cl_entities[cl.viewentity])
					cl.viewent.lerpflags |= LERP_RESETANIM
							|LERP_RESETANIM2;
				else
					ent->lerpflags |= LERP_RESETANIM
							|LERP_RESETANIM2;
			}
		}
		if(ent->effects & EF_BRIGHTLIGHT){
			dl = CL_AllocDlight(i);
			VectorCopy(ent->origin, dl->origin);
			dl->origin[2] += 16;
			dl->radius = 400 + (rand() & 31);
			dl->die = cl.time + 0.001;
		}
		if(ent->effects & EF_DIMLIGHT){
			dl = CL_AllocDlight(i);
			VectorCopy(ent->origin, dl->origin);
			dl->radius = 200 + (rand() & 31);
			dl->die = cl.time + 0.001;
		}
		if(ent->effects & EF_QEX_QUADLIGHT){
			dl = CL_AllocDlight(i);
			VectorCopy(ent->origin, dl->origin);
			dl->radius = 200 + (rand()&31);
			dl->die = cl.time + 0.001;
			dl->color[0] = 0.25f;
			dl->color[1] = 0.25f;
			dl->color[2] = 1.0f;
		}
		if(ent->effects & EF_QEX_PENTALIGHT){
			dl = CL_AllocDlight(i);
			VectorCopy(ent->origin, dl->origin);
			dl->radius = 200 + (rand()&31);
			dl->die = cl.time + 0.001;
			dl->color[0] = 1.0f;
			dl->color[1] = 0.25f;
			dl->color[2] = 0.25f;
		}
		if(ent->model->flags & EF_GIB)
			CL_RocketTrail(ent, 2);
		else if(ent->model->flags & EF_ZOMGIB)
			CL_RocketTrail(ent, 4);
		else if(ent->model->flags & EF_TRACER)
			CL_RocketTrail(ent, 3);
		else if(ent->model->flags & EF_TRACER2)
			CL_RocketTrail(ent, 5);
		else if(ent->model->flags & EF_ROCKET){
			CL_RocketTrail(ent, 0);
			dl = CL_AllocDlight(i);
			VectorCopy(ent->origin, dl->origin);
			dl->radius = 200;
			dl->die = cl.time + 0.01;
		}else if(ent->model->flags & EF_GRENADE)
			CL_RocketTrail(ent, 1);
		else if(ent->model->flags & EF_TRACER3)
			CL_RocketTrail(ent, 6);
		else CL_ResetTrail(ent);
		ent->forcelink = 0;
		if(i == cl.viewentity && !chase_active.value)
			continue;
		if(cl_numvisedicts < MAX_VISEDICTS){
			cl_visedicts[cl_numvisedicts] = ent;
			cl_numvisedicts++;
		}
	}
}

void CL_ReadFromServer()
{ // Read all incoming data from the server
	cl.oldtime = cl.time;
	cl.time += host_frametime;
	s32 ret;
	do{
		ret = CL_GetMessage();
		if(ret == -1)
			Host_Error("CL_ReadFromServer: lost server connection");
		if(!ret)
			break;
		cl.last_received_message = realtime;
		CL_ParseServerMessage();
	}while(cls.state == ca_connected);
	if(cl_shownet.value)
		Con_Printf("\n");
	CL_RelinkEntities();
	CL_UpdateTEnts(); // bring the links up to date
}

void CL_AccumulateCmd() // Spike: split from CL_SendCmd, to do clientside
{ // viewangle changes separately from outgoing packets.
	if(cls.signon == SIGNONS){
		CL_AdjustAngles(); //basic keyboard looking
		IN_Move(&cl.pendingcmd);//accumulate movement from other devices
	}
}
void CL_SendCmd()
{
	usercmd_t cmd;
	if(cls.state != ca_connected)
		return;
	if(cls.signon == SIGNONS){
		CL_BaseMove(&cmd); // get basic movement from keyboard
		IN_JoyMove(&cmd);
		// allow mice or other external controllers to add to the move
		cmd.forwardmove += cl.pendingcmd.forwardmove;
		cmd.sidemove += cl.pendingcmd.sidemove;
		cmd.upmove += cl.pendingcmd.upmove;
		CL_SendMove(&cmd); // send the unreliable message
	}
	else
		CL_SendMove(NULL);
	memset(&cl.pendingcmd, 0, sizeof(cl.pendingcmd));
	if(cls.demoplayback){
		SZ_Clear(&cls.message);
		return;
	}
	if(!cls.message.cursize) // send the reliable message
		return; // no message at all
	if(!NET_CanSendMessage(cls.netcon)){
		Con_DPrintf("CL_SendCmd: can't send\n");
		return;
	}
	if(NET_SendMessage(cls.netcon, &cls.message) == -1)
		Host_Error("CL_SendCmd: lost server connection");
	SZ_Clear(&cls.message);
}

void CL_Viewpos_f()
{
	if(cls.state != ca_connected)
		return;
	Con_Printf("Viewpos: (%.0f %.0f %.0f) %.0f %.0f %.0f\n",
			cl_entities[cl.viewentity].origin[0],
			cl_entities[cl.viewentity].origin[1],
			cl_entities[cl.viewentity].origin[2],
			cl.viewangles[PITCH],
			cl.viewangles[YAW],
			cl.viewangles[ROLL]);
}

void CL_Init()
{
	SZ_Alloc(&cls.message, 1024);
	CL_InitInput();
	CL_InitTEnts();
	Cvar_RegisterVariable(&cl_name);
	Cvar_RegisterVariable(&cl_color);
	Cvar_RegisterVariable(&cl_upspeed);
	Cvar_RegisterVariable(&cl_forwardspeed);
	Cvar_RegisterVariable(&cl_backspeed);
	Cvar_RegisterVariable(&cl_sidespeed);
	Cvar_RegisterVariable(&cl_movespeedkey);
	Cvar_RegisterVariable(&cl_yawspeed);
	Cvar_RegisterVariable(&cl_pitchspeed);
	Cvar_RegisterVariable(&cl_anglespeedkey);
	Cvar_RegisterVariable(&cl_shownet);
	Cvar_RegisterVariable(&cl_nolerp);
	Cvar_RegisterVariable(&lookspring);
	Cvar_RegisterVariable(&lookstrafe);
	Cvar_RegisterVariable(&sensitivity);
	Cvar_RegisterVariable(&jlooksens);
	Cvar_RegisterVariable(&jlookexp);
	Cvar_RegisterVariable(&jaimslow);
	Cvar_RegisterVariable(&jaimpull);
	Cvar_RegisterVariable(&jmovesens);
	Cvar_RegisterVariable(&jdeadzone);
	Cvar_RegisterVariable(&jtriggerthresh);
	Cvar_RegisterVariable(&jmoveaxisx);
	Cvar_RegisterVariable(&jmoveaxisy);
	Cvar_RegisterVariable(&jlookaxisx);
	Cvar_RegisterVariable(&jlookaxisy);
	Cvar_RegisterVariable(&jtrigaxis1);
	Cvar_RegisterVariable(&jtrigaxis2);
	Cvar_RegisterVariable(&jenterbutton);
	Cvar_RegisterVariable(&jescapebutton);
	Cvar_RegisterVariable(&jmenubackbutton);
	Cvar_RegisterVariable(&jmenuenterbutton);
	Cvar_RegisterVariable(&jturnbutton);
	Cvar_RegisterVariable(&joysticknum);
	Cvar_SetCallback(&joysticknum, IN_InitJoystick);
	Cvar_RegisterVariable(&m_pitch);
	Cvar_RegisterVariable(&m_yaw);
	Cvar_RegisterVariable(&m_forward);
	Cvar_RegisterVariable(&m_side);
	Cvar_RegisterVariable(&cl_maxpitch); //johnfitz -- variable pitch clamp
	Cvar_RegisterVariable(&cl_minpitch); //johnfitz -- variable pitch clamp
	Cvar_RegisterVariable(&cl_startdemos);
	Cvar_RegisterVariable(&cl_automenu);
	Cvar_RegisterVariable(&cl_minloadtime);
	Cmd_AddCommand("entities", CL_PrintEntities_f);
	Cmd_AddCommand("disconnect", CL_Disconnect_f);
	Cmd_AddCommand("record", CL_Record_f);
	Cmd_AddCommand("stop", CL_Stop_f);
	Cmd_AddCommand("playdemo", CL_PlayDemo_f);
	Cmd_AddCommand("timedemo", CL_TimeDemo_f);
	Cmd_AddCommand("timedemo_threads", CL_TimeDemoThreads_f);
	Cmd_AddCommand("viewpos", CL_Viewpos_f);
	Cmd_AddCommand_ServerCommand("st", CL_SetStat_f);
	Cmd_AddCommand_ServerCommand("sts", CL_SetStatString_f);
}
