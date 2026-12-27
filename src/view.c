// Copyright(C) 1996-1997 Id Software, Inc. GPLv3 See LICENSE for details.
// view.c -- player eye positioning
#include "quakedef.h"
// The view is allowed to move slightly from it's 1 position for bobbing,
// but if it exceeds 8 pixels linear distance(spherical, not box), the list of
// entities sent from the server may not include everything in the pvs,
// especially when crossing a water boudnary.

static u8 gammatable[256];
static f32 v_dmg_time, v_dmg_roll, v_dmg_pitch;
static cshift_t cshift_empty = { { 130, 80, 50 }, 0 }; // Palette flashes 

f32 V_CalcRoll(vec3_t angles, vec3_t velocity)
{ // Used by view and sv_user
	static vec3_t forward, right, up;
	AngleVectors(angles, forward, right, up);
	f32 side = DotProductF64(velocity, right);
	f32 sign = side < 0 ? -1 : 1;
	side = fabs(side);
	f32 value = cl_rollangle.value;
	side = side < cl_rollspeed.value ?
		(f64)side * value / cl_rollspeed.value : value;
	return side * sign;
}

f32 V_CalcBob()
{
	f64 bobcycle = cl_bobcycle.value, bobup = cl_bobup.value;
	f32 cycle = cl.time - (s32)(cl.time / bobcycle) * bobcycle;
	cycle /= bobcycle;
	if(cycle < bobup) cycle = M_PI * cycle / bobup;
	else cycle = M_PI + M_PI * (cycle - bobup) / (1.0 - bobup);
	// bob is proportional to velocity in the xy plane
	// (don't count Z, or jumping messes it up)
	f32 bob = sqrt((f64)cl.velocity[0] * cl.velocity[0] +
		(f64)cl.velocity[1] * cl.velocity[1]) * cl_bob.value;
	bob = bob * 0.3 + bob * 0.7 * sin(cycle);
	if(bob > 4) bob = 4;
	else if(bob < -7) bob = -7;
	return bob;
}

void V_StartPitchDrift()
{
	if(cl.laststop == cl.time)
		return; // something else is keeping it from drifting
	if(cl.nodrift || !cl.pitchvel){
		cl.pitchvel = v_centerspeed.value;
		cl.nodrift = 0;
		cl.driftmove = 0;
	}
}

void V_StopPitchDrift()
{
	cl.laststop = cl.time;
	cl.nodrift = 1;
	cl.pitchvel = 0;
}

// Moves the client pitch angle towards cl.idealpitch sent by the server.
// If the user is adjusting pitch manually, either with lookup/lookdown,
// mlook and mouse, or klook and keyboard, pitch drifting is constantly stopped.
// Drifting is enabled when the center view key is hit, mlook is released and
// lookspring is non 0, or when 
void V_DriftPitch()
{
	if(noclip_anglehack || !cl.onground || cls.demoplayback){
		cl.driftmove = 0;
		cl.pitchvel = 0;
		return;
	}
	if(cl.nodrift){ // don't count small mouse motion
		if(fabs(cl.cmd.forwardmove) < cl_forwardspeed.value)
			cl.driftmove = 0;
		else cl.driftmove += host_frametime;
		if(cl.driftmove > v_centermove.value)
			V_StartPitchDrift();
		return;
	}
	f32 delta = cl.idealpitch - cl.viewangles[PITCH];
	if(!delta){
		cl.pitchvel = 0;
		return;
	}
	f32 move = host_frametime * cl.pitchvel;
	cl.pitchvel += host_frametime * v_centerspeed.value;
	if(delta > 0){
		if(move > delta){
			cl.pitchvel = 0;
			move = delta;
		}
		cl.viewangles[PITCH] += move;
	}else if(delta < 0){
		if(move > -delta){
			cl.pitchvel = 0;
			move = -delta;
		}
		cl.viewangles[PITCH] -= move;
	}
}

void BuildGammaTable(f32 g)
{
	if(g == 1.0){
		for(s32 i = 0; i < 256; i++)
			gammatable[i] = i;
		return;
	}
	for(s32 i = 0; i < 256; i++){
		s32 inf = 255 * SDL_pow((i + 0.5) / 255.5, g) + 0.5;
		if(inf < 0) inf = 0;
		if(inf > 255) inf = 255;
		gammatable[i] = inf;
	}
}

bool V_CheckGamma()
{
	static f32 oldgammavalue;
	if(v_gamma.value == oldgammavalue) return 0;
	oldgammavalue = v_gamma.value;
	BuildGammaTable(v_gamma.value);
	vid.recalc_refdef = 1; // force a surface cache flush
	return 1;
}

void V_ParseDamage()
{
	vec3_t from;
	vec3_t forward, right, up;
	s32 armor = MSG_ReadByte();
	s32 blood = MSG_ReadByte();
	for(s32 i = 0; i < 3; i++)
		from[i] = MSG_ReadCoord(cl.protocolflags);
	f32 count = blood*0.5 + armor*0.5;
	if(count < 10) count = 10;
	cl.faceanimtime = cl.time + 0.2; // but sbar face into pain frame
	cl.cshifts[CSHIFT_DAMAGE].percent += 3*count;
	if(cl.cshifts[CSHIFT_DAMAGE].percent < 0)
		cl.cshifts[CSHIFT_DAMAGE].percent = 0;
	if(cl.cshifts[CSHIFT_DAMAGE].percent > 150)
		cl.cshifts[CSHIFT_DAMAGE].percent = 150;
	if(armor > blood){
		cl.cshifts[CSHIFT_DAMAGE].destcolor[0] = 200;
		cl.cshifts[CSHIFT_DAMAGE].destcolor[1] = 100;
		cl.cshifts[CSHIFT_DAMAGE].destcolor[2] = 100;
	}else if(armor){
		cl.cshifts[CSHIFT_DAMAGE].destcolor[0] = 220;
		cl.cshifts[CSHIFT_DAMAGE].destcolor[1] = 50;
		cl.cshifts[CSHIFT_DAMAGE].destcolor[2] = 50;
	}else{
		cl.cshifts[CSHIFT_DAMAGE].destcolor[0] = 255;
		cl.cshifts[CSHIFT_DAMAGE].destcolor[1] = 0;
		cl.cshifts[CSHIFT_DAMAGE].destcolor[2] = 0;
	}
	entity_t *ent = &cl_entities[cl.viewentity];//calculate view angle kicks
	VectorSubtract(from, ent->origin, from);
	VectorNormalize(from);
	AngleVectors(ent->angles, forward, right, up);
	f32 side = DotProduct(from, right);
	v_dmg_roll = count*side*v_kickroll.value;
	side = DotProduct(from, forward);
	v_dmg_pitch = count*side*v_kickpitch.value;
	v_dmg_time = v_kicktime.value;
}

void V_cshift_f()
{ // mods stuff this; V_ModifyPalette needs colours in 0-255
	for(s32 i = 0; i < 3; i++){
		s32 c = atoi(Cmd_Argv(i + 1));
		cshift_empty.destcolor[i] = CLAMP(0, c, 255);
	}
	cshift_empty.percent = atoi(Cmd_Argv(4));
}

// A mod can't undo its v_cshift once the player has left, e.g. mid-fade
void V_ResetCshift() { cshift_empty.percent = 0; }

void V_BonusFlash_f()
{ // When you run over an item, the server sends this command
	cl.cshifts[CSHIFT_BONUS].destcolor[0] = 215;
	cl.cshifts[CSHIFT_BONUS].destcolor[1] = 186;
	cl.cshifts[CSHIFT_BONUS].destcolor[2] = 69;
	cl.cshifts[CSHIFT_BONUS].percent = 50;
}


void V_SetContentsColor(s32 contents)
{ // Underwater, lava, etc each has a color shift
	static cshift_t cshift_water = { { 130, 80, 50 }, 128 };
	static cshift_t cshift_slime = { { 0, 25, 5 }, 150 };
	static cshift_t cshift_lava = { { 255, 80, 0 }, 150 };
	switch(contents){
	case CONTENTS_EMPTY:
	case CONTENTS_SOLID: cl.cshifts[CSHIFT_CONTENTS] = cshift_empty; break;
	case CONTENTS_LAVA:  cl.cshifts[CSHIFT_CONTENTS] = cshift_lava; break;
	case CONTENTS_SLIME: cl.cshifts[CSHIFT_CONTENTS] = cshift_slime; break;
	default:             cl.cshifts[CSHIFT_CONTENTS] = cshift_water; }
}

void V_CalcPowerupCshift()
{
	if(cl.items & IT_QUAD){
		cl.cshifts[CSHIFT_POWERUP].destcolor[0] = 0;
		cl.cshifts[CSHIFT_POWERUP].destcolor[1] = 0;
		cl.cshifts[CSHIFT_POWERUP].destcolor[2] = 255;
		cl.cshifts[CSHIFT_POWERUP].percent = 30;
	}else if(cl.items & IT_SUIT){
		cl.cshifts[CSHIFT_POWERUP].destcolor[0] = 0;
		cl.cshifts[CSHIFT_POWERUP].destcolor[1] = 255;
		cl.cshifts[CSHIFT_POWERUP].destcolor[2] = 0;
		cl.cshifts[CSHIFT_POWERUP].percent = 20;
	}else if(cl.items & IT_INVISIBILITY){
		cl.cshifts[CSHIFT_POWERUP].destcolor[0] = 100;
		cl.cshifts[CSHIFT_POWERUP].destcolor[1] = 100;
		cl.cshifts[CSHIFT_POWERUP].destcolor[2] = 100;
		cl.cshifts[CSHIFT_POWERUP].percent = 100;
	}else if(cl.items & IT_INVULNERABILITY){
		cl.cshifts[CSHIFT_POWERUP].destcolor[0] = 255;
		cl.cshifts[CSHIFT_POWERUP].destcolor[1] = 255;
		cl.cshifts[CSHIFT_POWERUP].destcolor[2] = 0;
		cl.cshifts[CSHIFT_POWERUP].percent = 30;
	}else cl.cshifts[CSHIFT_POWERUP].percent = 0;
}

void adjust_saturation(u8 *r, u8 *g, u8 *b, f32 factor)
{
	f32 fr = *r, fg = *g, fb = *b;
	f32 gray = 0.299f * fr + 0.587f * fg + 0.114f * fb;
	fr = gray + factor * (fr - gray);
	fg = gray + factor * (fg - gray);
	fb = gray + factor * (fb - gray);
	*r = CLAMP(0, fr, 255);
	*g = CLAMP(0, fg, 255);
	*b = CLAMP(0, fb, 255);
}

void adjust_contrast(u8 *r, u8 *g, u8 *b, f32 factor)
{
	f32 fr = *r;
	f32 fg = *g;
	f32 fb = *b;
	fr = 128.0f + factor * (fr - 128.0f);
	fg = 128.0f + factor * (fg - 128.0f);
	fb = 128.0f + factor * (fb - 128.0f);
	*r = CLAMP(0, fr, 255);
	*g = CLAMP(0, fg, 255);
	*b = CLAMP(0, fb, 255);
}

void adjust_hue(u8 *r, u8 *g, u8 *b, f32 angle)
{
	f32 fr = *r, fg = *g, fb = *b;
	f32 cosA = cosf(angle);
	f32 sinA = sinf(angle);
	f32 wR = 0.299f;
	f32 wG = 0.587f;
	f32 wB = 0.114f;
	f32 m00 = wR + (1.0f - wR) * cosA - wR * sinA;
	f32 m01 = wG - wG * cosA - wG * sinA;
	f32 m02 = wB - wB * cosA + (1.0f - wB) * sinA;
	f32 m10 = wR - wR * cosA + 0.143f * sinA;
	f32 m11 = wG + (1.0f - wG) * cosA + 0.140f * sinA;
	f32 m12 = wB - wB * cosA - 0.283f * sinA;
	f32 m20 = wR - wR * cosA - (1.0f - wR) * sinA;
	f32 m21 = wG - wG * cosA + wG * sinA;
	f32 m22 = wB + (1.0f - wB) * cosA + wB * sinA;
	f32 nr = m00 * fr + m01 * fg + m02 * fb;
	f32 ng = m10 * fr + m11 * fg + m12 * fb;
	f32 nb = m20 * fr + m21 * fg + m22 * fb;
	*r = CLAMP(0, nr, 255);
	*g = CLAMP(0, ng, 255);
	*b = CLAMP(0, nb, 255);
}

void adjust_vibrance(u8 *r, u8 *g, u8 *b, f32 k)
{
	k *= 5.0;
	f32 fr = *r;
	f32 fg = *g;
	f32 fb = *b;
	f32 maxc = fr;
	if(fg > maxc) maxc = fg;
	if(fb > maxc) maxc = fb;
	f32 avg = (fr + fg + fb) / 3.0f;
	f32 d = (maxc - avg) / 255.0f;
	f32 scale = 1.0f + k * d;
	fr = avg + (fr - avg) * scale;
	fg = avg + (fg - avg) * scale;
	fb = avg + (fb - avg) * scale;
	*r = CLAMP(0, fr, 255);
	*g = CLAMP(0, fg, 255);
	*b = CLAMP(0, fb, 255);
}

void V_ModifyPalette(u8 *basepal, u8 *newpal)
{
	for(s32 i = 0; i < 256; i++){
		s32 r = basepal[0];
		s32 g = basepal[1];
		s32 b = basepal[2];
		basepal += 3;
		for(s32 j = 0; j < NUM_CSHIFTS; j++){
			static cvar_t *const pct[NUM_CSHIFTS] = {
				&gl_cshiftpercent_contents,
				&gl_cshiftpercent_damage,
				&gl_cshiftpercent_bonus,
				&gl_cshiftpercent_powerup};
			f32 f = (cl.cshifts[j].percent *
				gl_cshiftpercent.value*pct[j]->value)/10000;
			// past 0-256 the mix leaves 0-255 and gammatable,
			// e.g. a mod's v_cshift fade gone negative; NaN is 0
			s32 p = f > 0 ? f < 256 ? f : 256 : 0;
			r += (p*(cl.cshifts[j].destcolor[0]-r))>>8;
			g += (p*(cl.cshifts[j].destcolor[1]-g))>>8;
			b += (p*(cl.cshifts[j].destcolor[2]-b))>>8;
		}
		u8 r2 = CLAMP(0, gammatable[r] * v_redlevel.value, 255);
		u8 g2 = CLAMP(0, gammatable[g] * v_greenlevel.value, 255);
		u8 b2 = CLAMP(0, gammatable[b] * v_bluelevel.value, 255);
		r2 = CLAMP(0, r2 + v_brightness.value * 32.0f, 255);
		g2 = CLAMP(0, g2 + v_brightness.value * 32.0f, 255);
		b2 = CLAMP(0, b2 + v_brightness.value * 32.0f, 255);
		if(v_saturation.value != 1.0f)
			adjust_saturation(&r2, &g2, &b2, v_saturation.value);
		if(v_vibrance.value != 0.0f)
			adjust_vibrance(&r2, &g2, &b2, v_vibrance.value);
		if(v_contrast.value != 1.0f)
			adjust_contrast(&r2, &g2, &b2, v_contrast.value);
		if(v_hue.value != 0.0f)
			adjust_hue(&r2, &g2, &b2, v_hue.value*M_PI);
		newpal[0] = r2;
		newpal[1] = g2;
		newpal[2] = b2;
		newpal += 3;
	}
}

static void V_PaletteCallback(SDL_UNUSED cvar_t *cvar)
{ refresh_palette++; }

void V_UpdatePalette()
{
	if(cls.state == ca_connected) V_CalcPowerupCshift();
	else memset(cl.cshifts, 0, sizeof(cl.cshifts)); // would tint the menus
	f32 frametime = fabs(cl.time - cl.oldtime);
	// not in cl: wiping it must still clear a tint that's on screen
	static cshift_t prev[NUM_CSHIFTS];
	bool new = 0;
	for(s32 i = 0; i < NUM_CSHIFTS; i++){
		if(cl.cshifts[i].percent != prev[i].percent){
			new = 1;
			prev[i].percent = cl.cshifts[i].percent;
		}
		for(s32 j = 0; j < 3; j++)
			if(cl.cshifts[i].destcolor[j] != prev[i].destcolor[j]){
				new = 1;
				prev[i].destcolor[j] =
					cl.cshifts[i].destcolor[j];
			}
	}
	// drop the damage value
	cl.cshifts[CSHIFT_DAMAGE].percent -= frametime * 150;
	if(cl.cshifts[CSHIFT_DAMAGE].percent <= 0)
		cl.cshifts[CSHIFT_DAMAGE].percent = 0;
	// drop the bonus value
	cl.cshifts[CSHIFT_BONUS].percent -= frametime * 100;
	if(cl.cshifts[CSHIFT_BONUS].percent <= 0)
		cl.cshifts[CSHIFT_BONUS].percent = 0;
	bool force = V_CheckGamma();
	if(!new && !force && !refresh_palette)
		return;
	if(refresh_palette) refresh_palette--;
	u8 pal[768];
	u8 *basepal = CURWORLDPAL;
	u8 *newpal = pal;
	V_ModifyPalette(basepal, newpal);
	VID_SetPalette(pal, screen);
	if(uipalname[0]){
		basepal = uipal;
		newpal = pal;
		V_ModifyPalette(basepal, newpal);
	}
	VID_SetPalette(pal, screenui);
	VID_SetPalette(pal, screensbar);
}

f32 angledelta(f32 a) // View rendering 
{
	a = anglemod(a);
	if(a > 180) a -= 360;
	return a;
}

void CalcGunAngle()
{
	static f32 oldyaw = 0;
	static f32 oldpitch = 0;
	f32 yaw = r_refdef.viewangles[YAW];
	f32 pitch = -r_refdef.viewangles[PITCH];
	yaw = angledelta(yaw - r_refdef.viewangles[YAW]) * 0.4;
	if(yaw > 10) yaw = 10;
	if(yaw < -10) yaw = -10;
	pitch = angledelta(-pitch - r_refdef.viewangles[PITCH]) * 0.4;
	if(pitch > 10) pitch = 10;
	if(pitch < -10) pitch = -10;
	f32 move = host_frametime * 20;
	if(yaw > oldyaw){
		if(oldyaw + move < yaw) yaw = oldyaw + move;
	}else if(oldyaw - move > yaw) yaw = oldyaw - move;
	if(pitch > oldpitch){
		if(oldpitch + move < pitch) pitch = oldpitch + move;
	}else if(oldpitch - move > pitch) pitch = oldpitch - move;
	oldyaw = yaw;
	oldpitch = pitch;
	cl.viewent.angles[YAW] = r_refdef.viewangles[YAW] + yaw;
	cl.viewent.angles[PITCH] = -(r_refdef.viewangles[PITCH] + pitch);
	cl.viewent.angles[ROLL] -= v_idlescale.value * sin(cl.time *
			v_iroll_cycle.value) * v_iroll_level.value;
	cl.viewent.angles[PITCH] -= v_idlescale.value * sin(cl.time *
			v_ipitch_cycle.value) * v_ipitch_level.value;
	cl.viewent.angles[YAW] -= v_idlescale.value * sin(cl.time *
			v_iyaw_cycle.value) * v_iyaw_level.value;
}

void V_BoundOffsets()
{
	entity_t *ent = &cl_entities[cl.viewentity];
	// absolutely bound refresh reletive to entity clipping hull
	// so the view can never be inside a solid wall
	if(r_refdef.vieworg[0] < ent->origin[0] - 14)
		r_refdef.vieworg[0] = ent->origin[0] - 14;
	else if(r_refdef.vieworg[0] > ent->origin[0] + 14)
		r_refdef.vieworg[0] = ent->origin[0] + 14;
	if(r_refdef.vieworg[1] < ent->origin[1] - 14)
		r_refdef.vieworg[1] = ent->origin[1] - 14;
	else if(r_refdef.vieworg[1] > ent->origin[1] + 14)
		r_refdef.vieworg[1] = ent->origin[1] + 14;
	if(r_refdef.vieworg[2] < ent->origin[2] - 22)
		r_refdef.vieworg[2] = ent->origin[2] - 22;
	else if(r_refdef.vieworg[2] > ent->origin[2] + 30)
		r_refdef.vieworg[2] = ent->origin[2] + 30;
}

void V_AddIdle()
{ // Idle swaying
	r_refdef.viewangles[ROLL] += v_idlescale.value
		* sin(cl.time * v_iroll_cycle.value) * v_iroll_level.value;
	r_refdef.viewangles[PITCH] += v_idlescale.value
		* sin(cl.time * v_ipitch_cycle.value) * v_ipitch_level.value;
	r_refdef.viewangles[YAW] += v_idlescale.value
		* sin(cl.time * v_iyaw_cycle.value) * v_iyaw_level.value;
}


void V_CalcViewRoll()
{ // Roll is induced by movement and damage
	f32 side = V_CalcRoll(cl_entities[cl.viewentity].angles, cl.velocity);
	r_refdef.viewangles[ROLL] += side;
	if(v_dmg_time > 0){
	     r_refdef.viewangles[ROLL]+=v_dmg_time/v_kicktime.value*v_dmg_roll;
	    r_refdef.viewangles[PITCH]+=v_dmg_time/v_kicktime.value*v_dmg_pitch;
		v_dmg_time -= host_frametime;
	}
	if(cl.stats[STAT_HEALTH] <= 0)
		r_refdef.viewangles[ROLL] = 80; // dead view angle
}

void V_CalcIntermissionRefdef()
{
	entity_t *ent = &cl_entities[cl.viewentity]; // player model
	entity_t *view = &cl.viewent; // weapon model
	VectorCopy(ent->origin, r_refdef.vieworg);
	VectorCopy(ent->angles, r_refdef.viewangles);
	view->model = NULL;
	f32 old = v_idlescale.value; // allways idle in intermission
	v_idlescale.value = 1;
	V_AddIdle();
	v_idlescale.value = old;
}

void V_CalcRefdef()
{
	static f32 oldz = 0;
	V_DriftPitch();
	entity_t *ent = &cl_entities[cl.viewentity];
	entity_t *view = &cl.viewent;
	// transform the view offset by the model's matrix to get the offset
	// from model origin for the view
	vec3_t angles;
	ent->angles[YAW]=cl.viewangles[YAW];//the model should face the view dir
	ent->angles[PITCH]=-cl.viewangles[PITCH];
	f32 bob = V_CalcBob();
	VectorCopy(ent->origin, r_refdef.vieworg); // refresh position
	r_refdef.vieworg[2] += (f64)cl.viewheight + bob;
	// never let it sit exactly on a node line, because a water plane can
	// dissapear when viewed with the eye exactly on it. the server protocol
	// only specifies to 1/16 pixel, so add 1/32 in each axis
	r_refdef.vieworg[0] += 1.0 / 32;
	r_refdef.vieworg[1] += 1.0 / 32;
	r_refdef.vieworg[2] += 1.0 / 32;
	VectorCopy(cl.viewangles, r_refdef.viewangles);
	V_CalcViewRoll();
	V_AddIdle();
	// offsets
	angles[PITCH] = -ent->angles[PITCH]; // because entity pitches are
	angles[YAW] = ent->angles[YAW]; // actually backward
	angles[ROLL] = ent->angles[ROLL];
	vec3_t forward, right, up;
	AngleVectors(angles, forward, right, up);
	for(s32 i = 0; i < 3; i++)
		r_refdef.vieworg[i] += scr_ofsx.value * forward[i]
			+ scr_ofsy.value * right[i] + scr_ofsz.value * up[i];
	V_BoundOffsets();
	VectorCopy(cl.viewangles, view->angles); // set up gun position
	CalcGunAngle();
	VectorCopy(ent->origin, view->origin);
	view->origin[2] += cl.viewheight;
	for(s32 i = 0; i < 3; i++)
		view->origin[i] += (f64)forward[i] * bob * 0.4;
	view->origin[2] += bob;
	// fudge position around to keep amount of weapon visible
	// roughly equal with different FOV
	if(v_oldviewmodelpos.value || (scr_hudstyle.value == 0 && 
	    !(cl.qcvm.extfuncs.CSQC_DrawHud && !cl_nocsqc.value))){
		if(scr_viewsize.value == 110) view->origin[2] += 1;
		else if(scr_viewsize.value == 100) view->origin[2] += 2;
		else if(scr_viewsize.value == 90) view->origin[2] += 1;
		else if(scr_viewsize.value == 80) view->origin[2] += 0.5;
	}
	// the weapon frames advance with the player's think, so they last as
	// long as its interval when the server sends one, not always 0.1 s
	if(ent->lerpflags & LERP_FINISH){
		view->lerpflags |= LERP_FINISH;
		view->lerpfinish = ent->lerpfinish;
	}else view->lerpflags &= ~LERP_FINISH;
	view->model = cl.model_precache[cl.stats[STAT_WEAPON]];
	view->frame = cl.stats[STAT_WEAPONFRAME];
	view->scale = ENTSCALE_DEFAULT;
	view->colormap = CURWORLDCMAP;
	//johnfitz -- v_gunkick
	if(v_gunkick.value == 1) //original quake kick
	    VectorAdd(r_refdef.viewangles, cl.punchangle, r_refdef.viewangles);
	if(v_gunkick.value == 2){ //lerped kick
		f32 punchblend = (cl.time - cl.punchtime) / 0.1f;
		if(punchblend < 0.0f) punchblend = 0.0f;
		if(punchblend > 1.0f) punchblend = 1.0f;
		r_refdef.viewangles[0] += v_punchangles[1][0] +
			(v_punchangles[0][0]-v_punchangles[1][0]) * punchblend;
		r_refdef.viewangles[1] += v_punchangles[1][1] +
			(v_punchangles[0][1]-v_punchangles[1][1]) * punchblend;
		r_refdef.viewangles[2] += v_punchangles[1][2] +
			(v_punchangles[0][2]-v_punchangles[1][2]) * punchblend;
	} //johnfitz
	// smooth out stair step ups
	if(cl.onground && ent->origin[2] - oldz > 0){
		f32 steptime;
		steptime = cl.time - cl.oldtime;
		if(steptime < 0) steptime = 0;
		oldz += steptime * 80;
		if(oldz > ent->origin[2]) oldz = ent->origin[2];
		if(ent->origin[2] - oldz > 12) oldz = ent->origin[2] - 12;
		r_refdef.vieworg[2] += oldz - ent->origin[2];
		view->origin[2] += oldz - ent->origin[2];
	}else oldz = ent->origin[2];
	if(chase_active.value) Chase_Update();
}

// p with room for need of elem bytes each and more, the view may take more
// next frame. Grown to about what the frame took at once: one that's short
// drops the faces that come last, the skybox among them. Never shrinks.
static void *V_AllocBuffer(void *p, s32 *size, s32 need, s32 more,
		size_t elem, const c8 *name)
{
	s32 n = need * 1.2 + more;
	if(p && n <= *size)
		return p;
	*size = n;
	Con_DPrintf("Reallocing %s %d\n", name, n);
	size_t bytes = (n + (CACHE_SIZE - 1) / elem + 1) * elem;
	if(!(p = realloc(p, bytes)))
		Sys_Error("V_AllocBuffer: out of memory for %s", name);
	memset(p, 0, bytes);
	return p;
}

static void V_AllocBuffers(s32 edges, s32 surfs)
{ // the more is WinQuake's numstackedges and numstacksurfaces
	ledges = V_AllocBuffer(ledges, &r_ledges_size, edges, 2400,
			sizeof(*ledges), "ledges");
	lsurfs = V_AllocBuffer(lsurfs, &r_lsurfs_size, surfs, 800,
			sizeof(*lsurfs), "lsurfs");
}

#define EYE_OFF 0.03f // under the 1/32 V_CalcRefdef keeps an eye at rest at
static void V_OffLiquids()
{ // The walk skips faces the eye is within BACKFACE_EPSILON of, and a bit
  // further off the near clip cuts into them, so a liquid went missing for a
  // frame when the eye crossed its surface. Keep the eye off it, on the side
  // it's on, and the gun with it.
	f32 *o = r_refdef.vieworg, *gun = cl.viewent.origin;
	mnode_t *n = cl.worldmodel->nodes;
	while(n->contents >= 0){
		f32 *norm = n->plane->normal;
		f32 d = DotProduct(o, norm) - n->plane->dist;
		msurface_t *f = cl.worldmodel->surfaces + n->firstsurface;
		s32 c = fabs(d) < EYE_OFF ? n->numsurfaces : 0;
		for(; c && !(f->flags & SURF_DRAWTURB); c--) f++;
		if(c){
			f32 off = (d < 0 ? -EYE_OFF : EYE_OFF) - d;
			VectorMA(o, off, norm, o);
			VectorMA(gun, off, norm, gun);
		}
		n = n->children[d < 0];
	}
}

void V_RenderView() // The player's clipping box goes from(-16 -16 -24) to(16
{// 16 32) from the entity origin so any view position inside that will be valid
	if(con_forcedup) return;
	if(cl.maxclients > 1){ // don't allow cheats in multiplayer
		Cvar_Set("scr_ofsx", "0");
		Cvar_Set("scr_ofsy", "0");
		Cvar_Set("scr_ofsz", "0");
	}
	if(cl.intermission) V_CalcIntermissionRefdef();
	else if(!cl. paused) V_CalcRefdef();
	if(!cl_entities[0].model || !cl.worldmodel)
		Sys_Error("R_RenderView: NULL worldmodel");
	V_OffLiquids();
	R_PushDlights();
	R_RenderView();
	R_DrawHints();
	if(r_speeds.value) R_PrintDSpeeds();
	if(r_reportsurfout.value && r_needsurfs > r_lsurfs_size)
		Con_Printf("short %d surfaces\n", r_needsurfs - r_lsurfs_size);
	if(r_reportedgeout.value && r_neededges > r_ledges_size)
		Con_Printf("short roughly %d edges\n",
				r_neededges - r_ledges_size);
	if(r_outofsurfaces) // a face didn't fit, a surface or edges short
		V_AllocBuffers(r_neededges, r_needsurfs);
	if(!crosshair.value || CL_InCutscene()) return;
	drawlayer = lyr_crosshair.value;
	Draw_CharacterScaled(scr_vrect.x + scr_vrect.width / 2 - uiscale*4
			+ cl_crossx.value, scr_vrect.y + scr_vrect.height / 2
			- uiscale*4 + cl_crossy.value, cl_crosschar.value,
			uiscale, 0);
	drawlayer = lyr_main.value;
}

void V_Init()
{
	Cmd_AddCommand("v_cshift", V_cshift_f);
	Cmd_AddCommand("bf", V_BonusFlash_f);
	Cmd_AddCommand("centerview", V_StartPitchDrift);
	Cvar_RegisterVariable(&v_centermove);
	Cvar_RegisterVariable(&v_centerspeed);
	Cvar_RegisterVariable(&v_iyaw_cycle);
	Cvar_RegisterVariable(&v_iroll_cycle);
	Cvar_RegisterVariable(&v_ipitch_cycle);
	Cvar_RegisterVariable(&v_iyaw_level);
	Cvar_RegisterVariable(&v_iroll_level);
	Cvar_RegisterVariable(&v_ipitch_level);
	Cvar_RegisterVariable(&v_idlescale);
	Cvar_RegisterVariable(&v_oldviewmodelpos);
	Cvar_RegisterVariable(&crosshair);
	Cvar_RegisterVariable(&cl_crossx);
	Cvar_RegisterVariable(&cl_crossy);
	Cvar_RegisterVariable(&cl_crosschar);
	Cvar_RegisterVariable(&scr_ofsx);
	Cvar_RegisterVariable(&scr_ofsy);
	Cvar_RegisterVariable(&scr_ofsz);
	Cvar_RegisterVariable(&scr_saturntext);
	Cvar_RegisterVariable(&cl_rollspeed);
	Cvar_RegisterVariable(&cl_rollangle);
	Cvar_RegisterVariable(&cl_bob);
	Cvar_RegisterVariable(&cl_bobcycle);
	Cvar_RegisterVariable(&cl_bobup);
	Cvar_RegisterVariable(&v_kicktime);
	Cvar_RegisterVariable(&v_kickroll);
	Cvar_RegisterVariable(&v_kickpitch);
	BuildGammaTable(1.0); // no gamma yet
	Cvar_RegisterVariable(&v_gamma);
	Cvar_RegisterVariable(&v_redlevel);
	Cvar_RegisterVariable(&v_greenlevel);
	Cvar_RegisterVariable(&v_bluelevel);
	Cvar_RegisterVariable(&v_saturation);
	Cvar_RegisterVariable(&v_vibrance);
	Cvar_RegisterVariable(&v_contrast);
	Cvar_RegisterVariable(&v_hue);
	Cvar_RegisterVariable(&v_brightness);
	Cvar_RegisterVariable(&v_gunkick);
	Cvar_RegisterVariable(&ui_mouse);
	Cvar_RegisterVariable(&ui_mouse_sound);
	Cvar_RegisterVariable(&gl_cshiftpercent);
	Cvar_RegisterVariable(&gl_cshiftpercent_contents);
	Cvar_RegisterVariable(&gl_cshiftpercent_damage);
	Cvar_RegisterVariable(&gl_cshiftpercent_bonus);
	Cvar_RegisterVariable(&gl_cshiftpercent_powerup);
	Cvar_SetCallback(&v_redlevel, V_PaletteCallback);
	Cvar_SetCallback(&v_greenlevel, V_PaletteCallback);
	Cvar_SetCallback(&v_bluelevel, V_PaletteCallback);
	Cvar_SetCallback(&v_saturation, V_PaletteCallback);
	Cvar_SetCallback(&v_vibrance, V_PaletteCallback);
	Cvar_SetCallback(&v_contrast, V_PaletteCallback);
	Cvar_SetCallback(&v_hue, V_PaletteCallback);
	Cvar_SetCallback(&v_brightness, V_PaletteCallback);
	Cvar_SetCallback(&gl_cshiftpercent, V_PaletteCallback);
	Cvar_SetCallback(&gl_cshiftpercent_contents, V_PaletteCallback);
	Cvar_SetCallback(&gl_cshiftpercent_damage, V_PaletteCallback);
	Cvar_SetCallback(&gl_cshiftpercent_bonus, V_PaletteCallback);
	Cvar_SetCallback(&gl_cshiftpercent_powerup, V_PaletteCallback);
	V_AllocBuffers(0, 0);
}
