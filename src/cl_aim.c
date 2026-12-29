// Copyright(C) 1996-1997 Id Software, Inc. GPLv3 See LICENSE for details.
// cl_aim.c -- aim assist for gamepads: near a monster the look stick turns
// slower, and the view is pulled to the monster while a stick is held. Which
// entities are monsters is read from the local server, as a client isn't told,
// so there's none in demos and on other people's servers.
#include "quakedef.h"

// The first quarter of both settings is for good sticks. The rest goes on from
// there to the second number of a pair, for touch screens, where a thumb is
// late, coarse, and has to let go of the look stick to shoot
#define AIM_GOOD 0.25f
#define AIM_CONE 30.f, 60.f // degrees off the crosshair monsters count in
#define AIM_CONEMOVE 10.f, 30.f // and while only the move stick is held
#define AIM_CONEFIRE 0.f, 60.f // and while only firing
#define AIM_SLOW 12.f, 25.f // degrees off its edge where the look slows down
#define AIM_SLOWEST 0.2f, 0.08f // how much of the look's speed is left on it
#define AIM_GRIP 0.3f // seconds that half a push away takes to get loose
#define AIM_TURN 500.f // degrees a second, the fastest pull
#define AIM_CORE 0.3f // the part of its box, from the middle, to pull to
#define AIM_KEEP 5.f // how much nearer another monster must be to take over
#define AIM_REACH 2500.f // where the pull has faded to nothing

typedef struct {
	vec3_t err; // the turn that puts the crosshair on its middle
	f32 off; // how far off that is on screen, all in degrees
	f32 size; // half of what it fills of the view
	f32 dist;
	f32 away; // which way the look stick goes, 1 from it to -1 to it
} aim_t;

static f32 CL_AimMix(f32 help, f32 good, f32 touch)
{ return good + (touch - good) * help; }

static f32 CL_AimHelp(f32 setting)
{ return CLAMP(0, (setting - AIM_GOOD) / (1 - AIM_GOOD), 1); }

static f32 CL_AimPast(f32 d, f32 half)
{ return d > half ? d - half : d < -half ? d + half : 0; }

static f32 CL_AimHeld(f32 push)
{ // whether a stick is held: a light push is enough, its noise at rest isn't
	return CLAMP(0, (push - 0.02f) * 12, 1);
}

static aim_t CL_AimAt(const vec3_t eye, const entity_t *e, const edict_t *ed,
		const vec3_t want)
{ // e is where it was last drawn: the server moves monsters ten times a second
	aim_t a = {0};
	f32 dx = e->origin[0] + (ed->v.mins[0] + ed->v.maxs[0]) / 2 - eye[0];
	f32 dy = e->origin[1] + (ed->v.mins[1] + ed->v.maxs[1]) / 2 - eye[1];
	f32 dz = e->origin[2] - eye[2];
	a.dist = sqrt(dx*dx + dy*dy);
	f32 top = -atan2(dz + ed->v.maxs[2], a.dist) * 180 / M_PI;
	f32 bottom = -atan2(dz + ed->v.mins[2], a.dist) * 180 / M_PI;
	f32 halfx = atan2((ed->v.maxs[0] - ed->v.mins[0]) / 2, a.dist)
		* 180 / M_PI;
	f32 halfy = (bottom - top) / 2;
	a.size = q_min(halfx, halfy);
	f32 yaw = atan2(dy, dx) * 180 / M_PI - cl.viewangles[YAW];
	yaw -= floor((yaw + 180) / 360) * 360; // the short way round
	a.err[PITCH] = CL_AimPast((top + bottom)/2 - cl.viewangles[PITCH],
			halfy * AIM_CORE);
	a.err[YAW] = CL_AimPast(yaw, halfx * AIM_CORE);
	// grenades are thrown over what they're meant for
	if(cl.stats[STAT_ACTIVEWEAPON] == IT_GRENADE_LAUNCHER)
		a.err[PITCH] = q_min(0, a.err[PITCH]);
	f32 c = cos(cl.viewangles[PITCH] * M_PI / 180);
	f32 x = a.err[YAW] * c, y = a.err[PITCH], wx = want[YAW] * c;
	a.off = sqrt(x*x + y*y);
	f32 len = a.off * sqrt(wx*wx + want[PITCH]*want[PITCH]);
	if(len > 0) a.away = -(x*wx + y*want[PITCH]) / len
		* q_min(1, a.off * 4); // it flips over on the middle
	return a;
}

static bool CL_AimSeen(vec3_t eye, edict_t *player, edict_t *ed)
{ // its middle or its head
	for(s32 i = 0; i < 2; i++){
		vec3_t end;
		for(s32 j = 0; j < 3; j++)
			end[j] = ed->v.origin[j] + ed->v.mins[j]
				+ (ed->v.maxs[j] - ed->v.mins[j])
				* (i && j == 2 ? 0.8f : 0.5f);
		if(SV_TraceLine(eye, end, MOVE_NORMAL, player).ent == ed)
			return 1;
	}
	return 0;
}

static bool CL_AimHostile(const entity_t *e, s32 num, const edict_t *ed)
{ // alive and seen, a monster or a bot but no other person
	return !ed->free && e->model && e->alpha != ENTALPHA_ZERO
		&& ed->v.takedamage == DAMAGE_AIM && ed->v.health > 0
		&& (s32)ed->v.flags & (FL_MONSTER | FL_CLIENT)
		&& (num > svs.maxclients || !svs.clients[num - 1].active);
}

f32 CL_AimAssist(const vec3_t want, f32 look, f32 move, bool fire, f32 zoom)
{ // want is where the look stick turns, look and move how far the sticks are
  // pushed, 0 to 1. Pulls the view, returns what to slow the look down to
	static s32 last; // the monster it went for, so as not to flicker
	static s32 on; // the monster the crosshair was on, or close to since
	static f32 grip; // on that, less the longer the stick pushes away
	s32 player = cl.viewentity, target = 0;
	f32 help = CL_AimHelp(jaimpull.value);
	f32 looks = CL_AimHeld(look), held = q_max(looks, CL_AimHeld(move));
	if(fire && help > 0) held = 1;
	if((jaimslow.value <= 0 && jaimpull.value <= 0) || held <= 0
			|| !sv.active || sv.state != ss_active
			|| player < 1 || player > svs.maxclients
			|| cl.stats[STAT_HEALTH] <= 0 || cl.intermission){
		last = on = 0;
		grip = 1;
		return 1;
	}
	vec3_t eye;
	VectorCopy(cl_entities[player].origin, eye);
	eye[2] += cl.viewheight;
	f32 cone = CL_AimMix(looks, CL_AimMix(help, AIM_CONEMOVE),
			CL_AimMix(help, AIM_CONE));
	if(fire) cone = q_max(cone, CL_AimMix(help, AIM_CONEFIRE));
	cone *= zoom;
	f32 firm = q_min(1, look * 2);
	f32 best = 999999;
	aim_t aim = {0};
	qcvm_t *oldvm;
	PR_PushQCVM(&sv.qcvm, &oldvm);
	for(s32 i = 0; i < cl_numvisedicts; i++){
		const entity_t *ent = cl_visedicts[i];
		if(ent <= cl_entities || ent >= cl_entities + cl.num_entities)
			continue; // a beam or a static one
		s32 num = ent - cl_entities;
		if(num == player || num >= qcvm->num_edicts) continue;
		edict_t *ed = EDICT_NUM(num);
		if(!CL_AimHostile(ent, num, ed)) continue;
		aim_t a = CL_AimAt(eye, ent, ed, want);
		if(a.off >= cone || a.dist >= AIM_REACH) continue;
		// near ones first, and those the stick is pushed to
		f32 score = a.off + (a.dist / 200 + a.away * firm * 10
			- (num == last ? AIM_KEEP : 0)) * zoom;
		if(score >= best || !CL_AimSeen(eye, EDICT_NUM(player), ed))
			continue;
		best = score;
		target = num;
		aim = a;
	}
	PR_PopQCVM(oldvm);
	last = target;
	f32 pull = q_max(0, jaimpull.value) / AIM_GOOD;
	f32 slow = CLAMP(0, jaimslow.value / AIM_GOOD, 1);
	f32 past = q_max(0, aim.off - aim.size * (1 - AIM_CORE)); // its edge
	if(past <= 0) on = target;
	else if(target != on || past > AIM_KEEP * zoom) on = 0;
	// the stick tends to go past what it was meant for, so that isn't let
	// go of at once. Passing the next ones soon after hardly holds it up.
	// A strong pull keeps it on the very middle, so any push counts there
	f32 loose = q_max(0, aim.away)
		+ q_max(0, 1 - aim.off * 4) * q_min(1, help * 2);
	if(on && looks > 0 && loose > 0) grip -= host_frametime * firm * loose
		/ (AIM_GRIP * CLAMP(0.01f, q_max(pull, slow), 1));
	else grip += host_frametime * 2;
	grip = CLAMP(0, grip, 1);
	if(!target) return 1;
	f32 stay = 1 - q_max(0, aim.away) * firm * (on ? 1 - grip : 1);
	// none at the edge of the cone, so that it doesn't start with a jerk
	f32 edge = aim.off / cone, dist = aim.dist / AIM_REACH;
	f32 rate = pull * 40 * held * stay * (1 - edge*edge) * (1 - dist*dist);
	f32 step = 1 - exp(-rate * host_frametime);
	step = q_min(step, AIM_TURN * host_frametime / q_max(aim.off, 0.01f));
	cl.viewangles[YAW] += aim.err[YAW] * step;
	cl.viewangles[PITCH] += aim.err[PITCH] * step;
	// not much on the way to it, and less for one that fills the view,
	// there's room to turn on it
	past *= 1 + 2 * q_max(0, -aim.away);
	help = CL_AimHelp(jaimslow.value);
	return pow(CL_AimMix(help, AIM_SLOWEST), slow * stay
		* q_max(0, 1 - past / (CL_AimMix(help, AIM_SLOW) * zoom))
		* q_min(1, 10 * zoom / q_max(aim.size, 0.01f)));
}
