// Copyright(C) 1996-1997 Id Software, Inc. GPLv3 See LICENSE for details.
// r_hints.c -- scr_showhints, a cheat for finding the way around a level:
// boxes round what's in it, seen through walls, with names and distances, and
// lines from the button and the trigger at hand to what they set off. All read
// from the local server's entities, as a client isn't told about triggers or
// anything out of its sight.
#include "quakedef.h"

#define HINT_LABELS 64 // most drawn at once, the nearest ones
#define HINT_RESULTS 128 // most things buttons and triggers are followed to
#define HINT_REACH 256 // how near the ones are that get the lines
#define HINT_KEY1 131072 // progs.dat's IT_KEY1 and 2, silver and gold
#define HINT_KEY2 262144

enum { HINT_SECRET, HINT_MONSTER, HINT_KEY, HINT_EXIT, HINT_BUTTON, HINT_ITEM,
	HINT_TRIGGER, HINT_KINDS }; // a bit of scr_showhints each

typedef struct {
	vec3_t mins, maxs, mid;
	f32 dist; // from the eye to the nearest point of the box
	s32 kind;
	s32 num; // edict
	bool waiting; // a monster not in the level yet, a pressed button
	bool result; // the button or trigger at hand sets it off
} hint_t;

static s32 showkinds; // what scr_showhints was given
static hint_t *hints;
static s32 *queue; // edicts being followed from a button or trigger
static bool *seen; // the ones that were
static s32 numhints, maxhints; // room for every edict in all three
static vrect_t labels[HINT_LABELS];
static s32 numlabels;
static struct {
	s32 num; // edict
	s32 kind; // of what sets it off
	vec3_t org; // the middle of that
} results[HINT_RESULTS];
static s32 numresults;
// the font's 16 greys, the shadow black, for secrets, monsters, keys and
// locks, exits, buttons, items and triggers
static const u8 ramps[HINT_KINDS][16] = {
	{0,0,0,0,0xca,0xc8,0xc6,0xc5,0xc4,0xc3,0xc2,0xc1,0xc0,0xc0,0xc0,0xc0},
	{0,0,0,0,0xe4,0xe7,0xe8,0xe9,0xea,0xeb,0xec,0xed,0xee,0xee,0xef,0xef},
	{0,0,0,0,0x27,0x2a,0x2c,0x2d,0x2e,0x2f,0xf4,0xf4,0xf5,0xf5,0xf6,0xf6},
	{0,0,0,0,0x06,0x09,0x0b,0x0c,0x0d,0x0e,0x0f,0x0f,0x0f,0x0f,0x0f,0x0f},
	{0,0,0,0,0x99,0x96,0x94,0x93,0x92,0x91,0x90,0x90,0x90,0x90,0x90,0x90},
	{0,0,0,0,0xb9,0xb5,0xb3,0xb2,0xb1,0xb0,0xb0,0xb0,0xb0,0xb0,0xb0,0xb0},
	{0,0,0,0,0xf7,0xf8,0xf9,0xf9,0xfa,0xfa,0xfb,0xfb,0xfb,0xfb,0xfb,0xfb}
};

static bool R_HintStarts(const c8 *cn, const c8 *prefix)
{ return !strncmp(cn, prefix, strlen(prefix)); }

static const c8 *R_HintFunc(func_t f)
{ // the name of a QC function, "" for none
	const c8 *name = f <= 0 || f >= qcvm->progs->numfunctions ? ""
		: PR_GetString(qcvm->functions[f].s_name);
	return strcmp(name, "SUB_Null") ? name : "";
}

static f32 R_HintFloat(edict_t *e, const c8 *field, f32 missing)
{
	eval_t *v = GetEdictFieldValueByName(e, field);
	return v ? v->_float : missing;
}

static const c8 *R_HintString(edict_t *e, const c8 *field)
{
	eval_t *v = GetEdictFieldValueByName(e, field);
	return v ? PR_GetString(v->string) : "";
}

static bool R_HintSecret(edict_t *e, const c8 *cn)
{ // id's and Copper's are removed once found, AD's lose their count, size and
  // place. One that can't be touched may be waiting to be triggered.
	return (R_HintStarts(cn, "trigger_secret")
			|| !strcmp(cn, "target_secret"))
		&& (e->v.solid != SOLID_NOT || R_HintFloat(e, "count", 0) > 0
			|| (e->v.use
			&& (!VectorCompare(e->v.origin, vec3_origin)
			|| !VectorCompare(e->v.mins, e->v.maxs))));
}

static bool R_HintMonster(edict_t *e, const c8 *cn, bool *waiting)
{
	bool flag = (s32)e->v.flags & FL_MONSTER;
	if((s32)e->v.flags & FL_CLIENT || e->v.deadflag
			|| (!flag && !R_HintStarts(cn, "monster_")))
		return 0;
	*waiting = !e->v.modelindex; // spawns when triggered, as Chthon
	// without the flag it's a boss, or a crucified zombie and the like
	return flag ? e->v.health > 0 : *waiting || e->v.takedamage
		|| e->v.movetype != MOVETYPE_NONE;
}

static bool R_HintKey(edict_t *e, const c8 *cn)
{ // one that was picked up may stay as an entity that can't be touched
	return R_HintStarts(cn, "item_") && e->v.solid == SOLID_TRIGGER
		&& (strstr(cn, "key") || strstr(cn, "sigil")
			|| strstr(cn, "rune"));
}

static bool R_HintExit(edict_t *e, const c8 *cn)
{ // mods have their own classes, but tend to keep id's touch function
	return strstr(cn, "changelevel")
		|| SDL_strcasestr(R_HintFunc(e->v.touch), "changelevel");
}

static bool R_HintDoor(const c8 *cn)
{ // id's doors, secret ones too, call themselves just door once they spawn
	return !strcmp(cn, "door")
		|| (R_HintStarts(cn, "func_") && strstr(cn, "door"));
}

static edict_t *R_HintDoorOwner(edict_t *e)
{ // doors that touch are linked in a ring through enemy, and have one owner
	edict_t *owner = PROG_TO_EDICT(e->v.owner);
	return e->v.owner && !owner->free
		&& R_HintDoor(PR_GetString(owner->v.classname)) ? owner : e;
}

static edict_t *R_HintNextDoor(edict_t *owner, edict_t *e)
{ // NULL after the last one
	edict_t *next = PROG_TO_EDICT(e->v.enemy);
	return e->v.enemy && next != owner && next != e && !next->free
		&& PROG_TO_EDICT(next->v.owner) == owner ? next : NULL;
}

static edict_t *R_HintLock(edict_t *e, const c8 *cn)
{ // The door, button or trigger that wants a key, if it does: of a ring of
  // doors that may be another one than the owner. Its touch function is taken
  // away once it got the key, though maybe not from the whole ring.
	bool trigger = R_HintStarts(cn, "trigger_");
	if(!trigger && ((!R_HintDoor(cn) && !R_HintStarts(cn, "func_"))
			|| R_HintFloat(e, "state", 1) != 1)) // it has moved
		return NULL;
	for(edict_t *d = e; d; d = trigger ? NULL : R_HintNextDoor(e, d))
		if(((s32)d->v.items & (HINT_KEY1 | HINT_KEY2)
				|| R_HintFloat(d, "customkeys", 0))
				&& *R_HintFunc(d->v.touch))
			return d;
	return NULL;
}

// mods have more than one
static const c8 *targets[] = {"target", "target2", "target3", "target4",
	"killtarget", "killtarget2"};
static const c8 *targetnames[] = {"targetname", "targetname2", "targetname3",
	"targetname4"};

static bool R_HintTargets(edict_t *e)
{ // whether it sets anything off
	for(u32 i = 0; i < Q_COUNTOF(targets); i++)
		if(*R_HintString(e, targets[i])) return 1;
	return 0;
}

static bool R_HintShot(edict_t *e)
{ return e->v.takedamage && e->v.health > 0; }

static bool R_HintSwitch(edict_t *e, const c8 *cn)
{ // func_button and mods' others, pressed or not, and triggers that are shot
	return (R_HintStarts(cn, "trigger_") ? R_HintShot(e)
		: R_HintStarts(cn, "func_") && e->v.solid == SOLID_BSP
			&& (strstr(cn, "button") || strstr(cn, "switch")))
		&& R_HintTargets(e);
}

static bool R_HintButton(edict_t *e, const c8 *cn, bool *waiting)
{ // what can be pressed or shot, doors too
	bool shot = R_HintShot(e);
	if(R_HintDoor(cn)){
		for(edict_t *d = e; !shot && (d = R_HintNextDoor(e, d));)
			shot = R_HintShot(d);
		// one that's open can't be shot, but for some of id's secret
		// doors, which ignore it
		return shot && (VectorCompare(e->v.origin, e->v.oldorigin)
			|| strcmp(R_HintFunc(e->v.use), "fd_secret_use"));
	}
	if(!R_HintSwitch(e, cn))
		return 0;
	if(strcmp(cn, "func_button"))
		return e->v.touch || shot;
	// id's states: 0 pressed, 1 ready, 2 on its way in, 3 on its way out
	f32 state = R_HintFloat(e, "state", 1);
	*waiting = state == 0 || state == 2;
	return !*waiting || R_HintFloat(e, "wait", 0) >= 0; // else for good
}

static bool R_HintTrigger(edict_t *e, const c8 *cn)
{ // one that's walked into and sets something off. Teleporters have a target
  // too, the place they lead to
	return R_HintStarts(cn, "trigger_") && e->v.solid == SOLID_TRIGGER
		&& *R_HintFunc(e->v.touch) && !strstr(cn, "secret")
		&& !strstr(cn, "teleport") && !R_HintExit(e, cn)
		&& !R_HintShot(e) && R_HintTargets(e);
}

static bool R_HintBackpack(edict_t *e)
{ return SDL_strcasestr(R_HintFunc(e->v.touch), "backpack"); }

static bool R_HintItem(edict_t *e, const c8 *cn)
{ // a backpack that was dropped has no class
	return e->v.solid == SOLID_TRIGGER && !R_HintKey(e, cn)
		&& (R_HintStarts(cn, "item_") || R_HintStarts(cn, "weapon_")
			|| R_HintBackpack(e));
}

static bool R_HintIs(s32 kind, edict_t *e, const c8 *cn, bool *waiting)
{
	switch(kind){
	case HINT_SECRET: return R_HintSecret(e, cn);
	case HINT_MONSTER: return R_HintMonster(e, cn, waiting);
	case HINT_KEY: return R_HintKey(e, cn) || R_HintLock(e, cn);
	case HINT_EXIT: return R_HintExit(e, cn);
	case HINT_BUTTON: return R_HintButton(e, cn, waiting);
	case HINT_ITEM: return R_HintItem(e, cn);
	default: return R_HintTrigger(e, cn);
	}
}

static bool R_HintBox(edict_t *e, hint_t *h)
{ // and how far it is
	// a point, or a brush trigger that AD turned off: it has no size then,
	// and oldorigin is its middle
	bool point = VectorCompare(e->v.mins, e->v.maxs);
	f32 *org = point && VectorCompare(e->v.origin, vec3_origin)
		? e->v.oldorigin : e->v.origin;
	bool door = R_HintDoor(PR_GetString(e->v.classname));
	vec3_t d;
	for(s32 i = 0; i < 3; i++){
		h->mins[i] = org[i] + (point ? -8 : e->v.mins[i]);
		h->maxs[i] = org[i] + (point ? 8 : e->v.maxs[i]);
		// all that open with it
		for(edict_t *n = e; door && (n = R_HintNextDoor(e, n));){
			h->mins[i] = q_min(h->mins[i],
				n->v.origin[i] + n->v.mins[i]);
			h->maxs[i] = q_max(h->maxs[i],
				n->v.origin[i] + n->v.maxs[i]);
		}
		h->mid[i] = (h->mins[i] + h->maxs[i]) * 0.5f;
		d[i] = r_origin[i]
			- CLAMP(h->mins[i], r_origin[i], h->maxs[i]);
	}
	h->dist = VectorLength(d);
	return !point || !VectorCompare(org, vec3_origin);
}

static bool R_HintThing(edict_t *e, const c8 *cn)
{ // whether it's worth a line: something that can be seen or gone through, no
  // lights, sounds and effects
	bool waiting;
	if(R_HintStarts(cn, "monster_"))
		return R_HintMonster(e, cn, &waiting);
	return !R_HintStarts(cn, "light") && (e->v.modelindex
		|| R_HintStarts(cn, "func_") || R_HintStarts(cn, "trap_")
		|| strstr(cn, "teleport") || R_HintExit(e, cn));
}

static bool R_HintPasses(const c8 *cn)
{ // whether being set off sets its own targets off. Monsters' go off when they
  // die and items' when they're taken, trains' are their path
	return !R_HintStarts(cn, "monster_") && !R_HintStarts(cn, "item_")
		&& !R_HintStarts(cn, "weapon_") && !R_HintStarts(cn, "path_")
		&& !strstr(cn, "train") && !strstr(cn, "teleport");
}

static bool R_HintNamed(edict_t *e, const s32 *names, const c8 *target)
{
	for(u32 i = 0; i < Q_COUNTOF(targetnames); i++){
		eval_t *v = GetEdictFieldValue(e, names[i]);
		if(v && v->string && !strcmp(target, PR_GetString(v->string)))
			return 1;
	}
	return 0;
}

static void R_FindHintResults(s32 kind)
{ // What the nearest button or trigger within reach sets off, through any
  // relays, counters and other triggers. A button may stay in, that's when one
  // asks what it did.
	hint_t h, best = {.dist = HINT_REACH};
	for(h.num = 1; h.num < qcvm->num_edicts; h.num++){
		edict_t *e = EDICT_NUM(h.num);
		const c8 *cn = PR_GetString(e->v.classname);
		if(!e->free && (kind == HINT_BUTTON ? R_HintSwitch(e, cn)
				: R_HintTrigger(e, cn))
				&& R_HintBox(e, &h) && h.dist < best.dist)
			best = h;
	}
	if(!best.num)
		return;
	s32 names[Q_COUNTOF(targetnames)], head = 0, tail = 1;
	for(u32 i = 0; i < Q_COUNTOF(names); i++)
		names[i] = ED_FindFieldOffset(targetnames[i]);
	memset(seen, 0, qcvm->num_edicts * sizeof(*seen));
	seen[best.num] = 1;
	queue[0] = best.num;
	while(head < tail){
		edict_t *from = EDICT_NUM(queue[head++]);
		for(u32 i = 0; i < Q_COUNTOF(targets); i++){
			const c8 *target = R_HintString(from, targets[i]);
			for(s32 n = 1; *target && n < qcvm->num_edicts; n++){
				edict_t *e = EDICT_NUM(n);
				if(e->free || seen[n] ||
						!R_HintNamed(e, names, target))
					continue;
				seen[n] = 1;
				const c8 *cn = PR_GetString(e->v.classname);
				// a killtarget only removes it
				if(R_HintPasses(cn) && targets[i][0] != 'k')
					queue[tail++] = n;
				if(!R_HintThing(e, cn)
						|| numresults >= HINT_RESULTS)
					continue;
				if(R_HintDoor(cn))
					e = R_HintDoorOwner(e);
				results[numresults].num = NUM_FOR_EDICT(e);
				results[numresults].kind = kind;
				VectorCopy(best.mid, results[numresults].org);
				numresults++;
			}
		}
	}
}

static s32 R_HintRank(const hint_t *h)
{ // the first get their labels first, the kinds of which there are many only
  // get the room the others leave
	static const s32 ranks[HINT_KINDS] = {0, 2, 0, 0, 1, 2, 2};
	return h->result ? 0 : h->waiting ? 3 : ranks[h->kind];
}

static s32 R_HintCompare(const void *a, const void *b)
{ // nearer ones before farther ones
	const hint_t *h = a, *i = b;
	s32 rank = R_HintRank(h) - R_HintRank(i);
	return rank ? rank : h->dist != i->dist ? h->dist < i->dist ? -1 : 1
		: h->num - i->num;
}

static void R_FindHints()
{
	if(maxhints < qcvm->num_edicts){
		maxhints = qcvm->num_edicts + 256;
		free(hints);
		free(queue);
		free(seen);
		hints = malloc(maxhints * sizeof(*hints));
		queue = malloc(maxhints * sizeof(*queue));
		seen = malloc(maxhints * sizeof(*seen));
		if(!hints || !queue || !seen)
			Sys_Error("R_FindHints: out of memory");
	}
	numhints = numresults = 0;
	if(showkinds & 1 << HINT_BUTTON) R_FindHintResults(HINT_BUTTON);
	if(showkinds & 1 << HINT_TRIGGER) R_FindHintResults(HINT_TRIGGER);
	for(s32 n = 1; n < qcvm->num_edicts; n++){
		edict_t *e = EDICT_NUM(n);
		const c8 *cn = PR_GetString(e->v.classname);
		if(e->free || (R_HintDoor(cn) && R_HintDoorOwner(e) != e))
			continue; // its owner stands for it
		hint_t *h = &hints[numhints];
		h->num = n;
		h->waiting = 0;
		s32 r = 0, k = 0;
		while(r < numresults && results[r].num != n) r++;
		h->result = r < numresults;
		while(k < HINT_KINDS && !(showkinds & 1 << k
				&& R_HintIs(k, e, cn, &h->waiting))) k++;
		if(k == HINT_KINDS){
			if(!h->result)
				continue;
			k = results[r].kind;
			R_HintMonster(e, cn, &h->waiting);
		}
		h->kind = k;
		numhints += R_HintBox(e, h);
	}
	qsort(hints, numhints, sizeof(hint_t), R_HintCompare);
}

static const c8 *R_HintClassName(const c8 *cn)
{
	static const c8 *names[][2] = {
		{"item_armor1", "green armor"},
		{"item_armor2", "yellow armor"},
		{"item_armorInv", "red armor"},
		{"item_key1", "silver key"}, {"item_key2", "gold key"},
		{"func_door_secret", "secret door"},
		{"func_plat", "lift"}, {"plat", "lift"}};
	static const c8 *prefixes[] = {"item_artifact_", "item_", "weapon_",
		"monster_", "func_", "trigger_", "misc_", "trap_"};
	for(u32 i = 0; i < Q_COUNTOF(names); i++)
		if(!strcmp(cn, names[i][0])) return names[i][1];
	for(u32 i = 0; i < Q_COUNTOF(prefixes); i++)
		if(R_HintStarts(cn, prefixes[i]))
			return cn + strlen(prefixes[i]);
	return cn;
}

static const c8 *R_HintItemName(edict_t *e, const c8 *cn)
{
	if(!strcmp(cn, "item_health"))
		return R_HintFloat(e, "healamount", 0) >= 100
			? "megahealth" : "health";
	if(!*cn || R_HintBackpack(e))
		return "backpack"; // its netname is the weapon in it
	const c8 *name = LOC_GetString(PR_GetString(e->v.netname));
	return *name && *name != '$' ? name : R_HintClassName(cn);
}

static const c8 *R_HintLockName(edict_t *e)
{
	static const c8 *types[] = {"key", "runekey", "keycard"};
	// mods with keys of their own leave the name of the one it wants
	const c8 *name = LOC_GetString(PR_GetString(e->v.netname));
	if(GetEdictFieldValueByName(e, "customkeys") && *name && *name != '$')
		return va("needs %s", name);
	s32 keys = (s32)e->v.items & (HINT_KEY1 | HINT_KEY2);
	if(keys != HINT_KEY1 && keys != HINT_KEY2) // AD has both for its own
		return "needs special key";
	s32 type = R_HintFloat(qcvm->edicts, "worldtype", 0);
	return va("needs %s %s", keys == HINT_KEY1 ? "silver" : "gold",
			types[type < 0 || type > 2 ? 0 : type]);
}

static const c8 *R_HintName(const hint_t *h)
{
	edict_t *e = EDICT_NUM(h->num), *lock;
	const c8 *cn = PR_GetString(e->v.classname);
	bool waiting;
	switch(h->kind){
	case HINT_SECRET: return "secret";
	case HINT_MONSTER: return R_HintClassName(cn);
	case HINT_KEY:
		if((lock = R_HintLock(e, cn))) return R_HintLockName(lock);
		// fallthrough
	case HINT_ITEM: return R_HintItemName(e, cn);
	case HINT_EXIT: return va("exit %s", R_HintString(e, "map"));
	}
	// a button, a trigger or what they set off
	if(h->kind == HINT_TRIGGER && R_HintTrigger(e, cn))
		return "trigger";
	if(!R_HintButton(e, cn, &waiting))
		return R_HintClassName(cn);
	return R_HintDoor(cn) ? "shoot door"
		: e->v.takedamage || (e->v.health > 0 && !e->v.touch)
		? "shoot button" : "button";
}

static bool R_HintLabelFree(s32 x, s32 y, s32 w, s32 h)
{
	for(vrect_t *l = labels; l < labels + numlabels; l++)
		if(x < l->x + l->width && x + w > l->x
				&& y < l->y + l->height && y + h > l->y)
			return 0;
	return 1;
}

static void R_DrawHintLabel(const hint_t *h, bool *edge)
{ // Over the box, or for the nearest of its kind that's out of view, at the
  // edge of the view with an arrow that way. What's behind goes to the sides.
	const vrect_t *v = &scr_vrect;
	s32 s = uiscale, ch = 8 * s, x, y, top;
	s32 x0 = v->x + 4 * s, x1 = x0 + v->width - ch;
	s32 y0 = v->y + 4 * s, y1 = y0 + v->height - ch;
	if(v->y + v->height >= (s32)vid.height)
		y1 -= 44 * s; // a HUD without a bar is over the view
	vec3_t c, t;
	VectorCopy(h->mid, c);
	bool inview = R_ProjectPointToScreen(c, &x, &y)
		&& x >= v->x && x < v->x + v->width
		&& y >= v->y && y < v->y + v->height;
	s32 cols = (x1 - x0) / ch;
	if(numlabels >= HINT_LABELS || cols < 1 || y1 - y0 < ch
			|| (!inview && (edge[h->kind] || h->dist == 0)))
		return;
	const c8 *left = "", *right = "";
	if(inview){
		c[2] = h->maxs[2];
		if(R_ProjectPointToScreen(c, &x, &top))
			y = top;
		y -= 10 * s;
	}else{
		edge[h->kind] = 1;
		VectorSubtract(c, r_origin, c);
		TransformVector(c, t);
		if(t[2] < 0)
			t[0] = copysignf(sqrtf(t[0]*t[0] + t[2]*t[2]), t[0]);
		f32 dx = t[0] * xscale, dy = -t[1] * yscale;
		f32 hw = (x1 - x0) * 0.5f, hh = (y1 - y0) * 0.5f;
		f32 fx = fabsf(dx) / hw, fy = fabsf(dy) / hh;
		f32 f = q_max(q_max(fx, fy), 0.001f);
		x = x0 + hw + dx / f;
		y = y0 + hh + dy / f - 4 * s;
		if(fx <= fy) left = dy < 0 ? "^ " : "v ";
		else if(dx < 0) left = "< ";
		else right = " >";
	}
	c8 str[72];
	snprintf(str, sizeof(str), h->waiting ? "%s(%.32s) %.0f%s"
		: "%s%.32s %.0f%s", left, R_HintName(h), h->dist, right);
	str[q_min(cols, (s32)sizeof(str) - 1)] = 0;
	s32 w = strlen(str) * ch;
	x = CLAMP(x0, x - w / 2, x1 - w);
	y = CLAMP(y0, y, y1 - ch);
	// make room: up from the box, or away from the edge
	s32 step = !inview && y < (y0 + y1) / 2 ? 9 * s : -9 * s;
	for(s32 i = 1; i < HINT_KINDS && (!inview || R_HintRank(h) < 2) &&
			!R_HintLabelFree(x, y, w, ch) && y + step >= y0; i++)
		y += step;
	if(!R_HintLabelFree(x, y, w, ch))
		return; // an earlier one is there
	labels[numlabels++] = (vrect_t){.x = x, .y = y, .width = w,
		.height = ch};
	Draw_StringRamp(x, y, str, s, ramps[h->kind]);
}

void R_DrawHints()
{
	if(!showkinds || !sv.active || sv.state != ss_active
			|| cl.maxclients > 1 || cls.signon != SIGNONS
			|| cl.intermission || CL_InCutscene())
		return;
	qcvm_t *oldvm;
	PR_PushQCVM(&sv.qcvm, &oldvm);
	R_FindHints();
	for(s32 i = numhints - 1; i >= 0; i--){ // the first over the others
		hint_t *h = &hints[i];
		R_DrawBox(h->mins, h->maxs, // dark while it waits
				ramps[h->kind][h->waiting ? 4 : 8]);
		for(s32 j = 0; h->result && j < numresults; j++)
			if(results[j].num == h->num)
				R_DrawLine(results[j].org, h->mid,
					ramps[results[j].kind][8]);
	}
	bool edge[HINT_KINDS] = {0};
	numlabels = 0;
	for(s32 i = 0; i < numhints; i++)
		R_DrawHintLabel(&hints[i], edge);
	PR_PopQCVM(oldvm);
}

void R_ShowHints_f()
{
	if(Cmd_Argc() > 1){
		showkinds = atoi(Cmd_Argv(1)) & ((1 << HINT_KINDS) - 1);
		return;
	}
	// fits the half-open console at 320x200
	Con_Printf("\"scr_showhints\" is \"%d\"\n"
		"  1  secrets\n"
		"  2  monsters\n"
		"  4  keys and what they unlock\n"
		"  8  level exits\n"
		" 16  buttons and shootable doors\n"
		" 32  items\n"
		" 64  invisible triggers\n"
		"3 is secrets and monsters (1 + 2)\n", showkinds);
}
