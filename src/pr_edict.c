// Copyright(C) 1996-2001 Id Software, Inc.
// Copyright(C) 2002-2009 John Fitzgibbons and others
// Copyright(C) 2010-2014 QuakeSpasm developers
// GPLv3 See LICENSE for details.
// sv_edict.c -- entity dictionary
#include "quakedef.h"

typedef struct {
	const c8 *name;
	s32 first_statement;
	s32 patch_statement;
} exbuiltin_t;
const s32 type_size[NUM_TYPE_SIZES] = {
	1, // ev_void
	1, // sizeof(string_t) / 4 // ev_string
	1, // ev_float
	3, // ev_vector
	1, // ev_entity
	1, // ev_field
	1, // sizeof(func_t) / 4 // ev_function
	1 // sizeof(void *) / 4 // ev_pointer
};
static ddef_t *ED_FieldAtOfs(s32 ofs);
static bool ED_ParseEpair(void *base, ddef_t *key, const char *s, bool zoned);
static bool ed_save; // the text parsed is a save's, not a map's

static void PR_HashInit(prhashtable_t *table, s32 capacity, const c8 *name)
{
	capacity *= 2; // 50% load factor
	table->capacity = capacity;
	table->strings = (const c8**) Hunk_AllocName(sizeof(*table->strings)
							* capacity, name);
	table->indices = (s32*) Hunk_AllocName(sizeof(*table->indices)
							* capacity, name);
}

void PR_SwitchQCVM(qcvm_t *nvm)
{
	if(qcvm && nvm)
		Sys_Error("PR_SwitchQCVM: A qcvm was already active");
	qcvm = nvm;
	if(qcvm)
		pr_global_struct = (globalvars_t*)qcvm->globals;
	else
		pr_global_struct = NULL;
}

void PR_PushQCVM(qcvm_t *newvm, qcvm_t **oldvm)
{
	*oldvm = qcvm;
	PR_SwitchQCVM(NULL);
	PR_SwitchQCVM(newvm);
}

void PR_PopQCVM(qcvm_t *oldvm)
{
	PR_SwitchQCVM(NULL);
	PR_SwitchQCVM(oldvm);
}

static s32 PR_HashGet(prhashtable_t *table, const c8 *key)
{
	s32 pos = COM_HashString(key) % table->capacity, end = pos;
	do{
		const c8 *s = table->strings[pos];
		if(!s)
			return -1;
		if(0 == strcmp(s, key))
			return table->indices[pos];
		++pos;
		if(pos == table->capacity)
			pos = 0;
	}
	while(pos != end);
	return -1;
}

void PR_ClearEngineString(s32 num)
{
	if(num < 0 && num >= -qcvm->numknownstrings){
		num = -1 - num;
		qcvm->knownstrings[num] = (const c8*)qcvm->firstfreeknownstring;
		qcvm->firstfreeknownstring = &qcvm->knownstrings[num];
	}
}

// A float as saves write it: %f where that reads back exactly and is short,
// else the fewest digits that do (9 hold any f32, 17 any f64). %f turns small
// values to 0 and loses bits under 16 or so; every loader's atof reads both
void PR_SaveFloat(c8 *s, size_t n, f64 v, s32 digits)
{
	snprintf(s, n, "%f", v);
	for(s32 p = 1; p <= digits && (strlen(s) > 16 || (digits > 9 ?
			atof(s) != v : (f32)atof(s) != (f32)v)); p++)
		snprintf(s, n, "%.*g", p, v);
}

// What PR_SaveFloat writes for an f32, without printf where %f will do. v has
// 24 bits and a million 20, so an f64 holds the product as it is: rounded it's
// the digits of %f, and those over a million are what atof reads
static void PR_SaveF32(c8 *s, size_t n, f32 v)
{
	c8 t[32];
	f64 k = rint((f64)v * 1000000);
	if(fabs((f64)v) < 1e10 && (f32)(k / 1000000) == v){
		s32 i = sizeof(t) - 1;
		t[i] = 0;
		u64 d = fabs(k);
		for(s32 j = 0; j < 6; j++, d /= 10) t[--i] = '0' + d % 10;
		t[--i] = '.';
		do t[--i] = '0' + d % 10; while(d /= 10);
		if(signbit(v)) t[--i] = '-';
		if(sizeof(t) - 1 - i <= 16){
			SDL_strlcpy(s, t + i, n);
			return;
		}
	}
	s32 p = 7; // the most that need %g take 7 digits or more
	snprintf(s, n, "%.*g", p, v);
	if((f32)atof(s) != v){
		while(p < 9 && (f32)atof(s) != v)
			snprintf(s, n, "%.*g", ++p, v);
		return;
	}
	while(p > 1){ // fewer, as long as they give v
		snprintf(t, sizeof(t), "%.*g", --p, v);
		if((f32)atof(t) != v) return;
		SDL_strlcpy(s, t, n);
	}
}

// (etype_t type, eval_t *val)
// Returns a string describing *data in a type specific manner
// Easier to parse than PR_ValueString
static const c8 *PR_UglyValueString(s32 type, eval_t *val)
{
    static c8 line[1024];
    ddef_t *def;
    dfunction_t *f;
    type &= ~DEF_SAVEGLOBAL;
    switch(type){
    case ev_string:
	SDL_strlcpy(line, PR_GetString(val->string), sizeof(line));
	break;
    case ev_entity:
	snprintf(line, sizeof(line), "%i", 
				NUM_FOR_EDICT(PROG_TO_EDICT(val->edict)));
	break;
    case ev_function:
	f = qcvm->functions + val->function;
	SDL_strlcpy(line, PR_GetString(f->s_name), sizeof(line));
	break;
    case ev_field:
	def = ED_FieldAtOfs( val->_int );
	SDL_strlcpy(line, PR_GetString(def->s_name), sizeof(line));
	break;
    case ev_void:
	snprintf(line, sizeof(line), "void");
	break;
    case ev_float:
	PR_SaveF32(line, sizeof(line), val->_float);
	break;
    case ev_vector:
	for(s32 i = 0, n = 0; i < 3; i++){
		if(i) line[n++] = ' ';
		PR_SaveF32(line + n, sizeof(line) - n, val->vector[i]);
		n += strlen(line + n);
	}
	break;
    default:
	snprintf(line, sizeof(line), "bad type %i", type);
	break;
    }
    return line;
}

static ddef_t *ED_FindGlobal(const c8 *name)
{
	if(qcvm->ht_globals.capacity > 0){
		s32 index = PR_HashGet(&qcvm->ht_globals, name);
		if(index < 0)
			return NULL;
		return qcvm->globaldefs + index;
	}
	for(s32 i = 0; i < qcvm->progs->numglobaldefs; i++){
		ddef_t *def = &qcvm->globaldefs[i];
		if(!strcmp(PR_GetString(def->s_name), name))
			return def;
	}
	return NULL;
}

dfunction_t *ED_FindFunction(const c8 *fn_name)
{
	if(qcvm->ht_functions.capacity > 0){
		s32 index = PR_HashGet(&qcvm->ht_functions, fn_name);
		if(index < 0)
			return NULL;
		return qcvm->functions + index;
	}
	for(s32 i = 0; i < qcvm->progs->numfunctions; i++){
		dfunction_t *func = &qcvm->functions[i];
		if(!strcmp(PR_GetString(func->s_name), fn_name))
			return func;
	}
	return NULL;
}

static func_t PR_FindExtFunction(const c8 *entryname)
{ //depends on 0 being an invalid function,
	dfunction_t *func = ED_FindFunction(entryname);
	if(func)
		return func - qcvm->functions;
	return 0;
}

static void *PR_FindExtGlobal(const c8 *name)
{
	ddef_t *def = ED_FindGlobal(name);
	if(def && (def->type&~DEF_SAVEGLOBAL) == ev_float && 
			def->ofs < qcvm->progs->numglobals)
		return qcvm->globals + def->ofs;
	return NULL;
}

void PR_AutoCvarChanged(cvar_t *var)
{
	qcvm_t *oldqcvm = qcvm;
	PR_SwitchQCVM(NULL);
	if(sv.active){
		PR_SwitchQCVM(&sv.qcvm);
		char *n = va("autocvar_%s", var->name);
		ddef_t *glob = ED_FindGlobal(n);
		if(glob){
			if(!ED_ParseEpair((void *)qcvm->globals, glob,
							var->string, true))
				Con_DPrintf("EXT: Unable to configure %s\n", n);
		}
		PR_SwitchQCVM(NULL);
	}
	if(cl.qcvm.globals){
		PR_SwitchQCVM(&cl.qcvm);
		char *n = va("autocvar_%s", var->name);
		ddef_t *glob = ED_FindGlobal(n);
		if(glob){
			if(!ED_ParseEpair((void *)qcvm->globals, glob,
							var->string, true))
				Con_DPrintf("EXT: Unable to configure %s\n", n);
		}
		PR_SwitchQCVM(NULL);
	}
	PR_SwitchQCVM(oldqcvm);
}

void PR_EnableExtensions()
{
	if(!pr_checkextension.value && qcvm == &sv.qcvm){
		Con_DPrintf("not enabling qc extensions\n");
		return;
	}
#define QCEXTFUNC(n,t) \
	qcvm->extfuncs.n = PR_FindExtFunction(#n);
#define QCEXTGLOBAL_FLOAT(n) \
	qcvm->extglobals.n = PR_FindExtGlobal(#n);
	if(qcvm == &cl.qcvm){//csqc
		QCEXTFUNCS_CS
			QCEXTGLOBALS_CSQC
	}else{//ssqc
		QCEXTFUNCS_SV
	}
#undef QCEXTGLOBAL_FLOAT
#undef QCEXTFUNC
	u32 numautocvars = 0;
	for(u32 i = 0; i < (u32)qcvm->progs->numglobaldefs; i++){
		const char *n = PR_GetString(qcvm->globaldefs[i].s_name);
		if(!strncmp(n, "autocvar_", 9)){
			cvar_t *var = Cvar_Create(n + 9,
				PR_UglyValueString(qcvm->globaldefs[i].type,
			   (eval_t*)(qcvm->globals + qcvm->globaldefs[i].ofs)));
			numautocvars++;
			if(!var)
				continue;//name conflicts with a command?
			if(!ED_ParseEpair((void *)qcvm->globals,
			    &qcvm->globaldefs[i], var->string, true))
				Con_DPrintf("EXT: Unable to configure %s\n", n);
			var->flags |= CVAR_AUTOCVAR;
		}
	}
	if(numautocvars)
		Con_DPrintf("Found %i autocvars\n", numautocvars);
}

static void ED_AddToFreeList(edict_t *ed)
{
	ed->free = true;
	if((u8 *)ed <= (u8 *)qcvm->edicts + q_max(svs.maxclients, 1)
						* qcvm->edict_size)
		return;
	if(ed->freechain.prev)
		RemoveLink(&ed->freechain);
	InsertLinkBefore(&ed->freechain, &qcvm->free_edicts);
}

static void ED_RemoveFromFreeList(edict_t *ed)
{
	ed->free = false;
	if(ed->freechain.prev){
		RemoveLink(&ed->freechain);
		ed->freechain.prev = ed->freechain.next = NULL;
	}
}

void ED_ClearEdict(edict_t *e)
{ // Sets everything to NULL
	if(!e->free)
		SV_UnlinkEdict(e);
	else
		ED_RemoveFromFreeList(e);
	memset(&e->v, 0, qcvm->progs->entityfields * 4);
}

// Either finds a free edict, or allocates a new one.
// Try to avoid reusing an entity that was recently freed, because it
// can cause the client to think the entity morphed into something else
// instead of being removed and recreated, which can cause interpolated
// angles and bad trails.
edict_t *ED_Alloc()
{
	edict_t *e;
	if(qcvm->free_edicts.next != &qcvm->free_edicts){
		e = STRUCT_FROM_LINK(qcvm->free_edicts.next, edict_t,freechain);
		if(!e->free)
			Host_Error("ED_Alloc: free list entity still in use");
		// the first couple seconds of server time can involve a lot of
		// freeing and allocating, so relax the replacement policy
		if(e->freetime < 2 || qcvm->time - e->freetime > 0.5){
			ED_ClearEdict(e);
			return e;
		}
	}
	//johnfitz -- use sv.max_edicts instead of MAX_EDICTS
	if(qcvm->num_edicts == qcvm->max_edicts)
		Host_Error("ED_Alloc: no free edicts(max_edicts is %i)",
				qcvm->max_edicts);
	e = EDICT_NUM(qcvm->num_edicts++);
	memset(e, 0, qcvm->edict_size);//ericw-- switched sv.edicts to malloc(),
		//so we are accessing uninitialized memory and must fully zero
		//it, not just ED_ClearEdict
	e->baseline.scale = ENTSCALE_DEFAULT;
	return e;
}

void ED_Free(edict_t *ed)
{
	SV_UnlinkEdict(ed); // unlink from world bsp
	ED_AddToFreeList(ed);
	ed->free = 1;
	ed->v.model = 0;
	ed->v.takedamage = 0;
	ed->v.modelindex = 0;
	ed->v.colormap = 0;
	ed->v.skin = 0;
	ed->v.frame = 0;
	VectorCopy(vec3_origin, ed->v.origin);
	VectorCopy(vec3_origin, ed->v.angles);
	ed->v.nextthink = -1;
	ed->v.solid = 0;
	ed->alpha = ENTALPHA_DEFAULT; //johnfitz -- reset alpha for next entity
	ed->scale = ENTSCALE_DEFAULT;
	ed->freetime = qcvm->time;
}

static ddef_t *ED_FindField(const c8 *name)
{
	if(qcvm->ht_fields.capacity > 0){
		s32 index = PR_HashGet(&qcvm->ht_fields, name);
		if(index < 0)
			return NULL;
		return qcvm->fielddefs + index;
	}
	for(s32 i = 0; i < qcvm->progs->numfielddefs; i++){
		ddef_t *def = &qcvm->fielddefs[i];
		if(!strcmp(PR_GetString(def->s_name), name))
			return def;
	}
	return NULL;
}

static ddef_t *ED_GlobalAtOfs(s32 ofs)
{
	if(ofs < 0 || ofs > qcvm->maxglobalofs)
		return NULL;
	ofs = qcvm->ofstoglobal[ofs];
	if(ofs < 0)
		return NULL;
	return &qcvm->globaldefs[ofs];
}

static ddef_t *ED_FieldAtOfs(s32 ofs)
{
	if(ofs < 0 || ofs > qcvm->maxfieldofs)
		return NULL;
	ofs = qcvm->ofstofield[ofs];
	if(ofs < 0)
		return NULL;
	return &qcvm->fielddefs[ofs];
}

s32 ED_FindFieldOffset(const c8 *name)
{
	ddef_t *def = ED_FindField(name);
	if(!def)
		return -1;
	return def->ofs;
}

eval_t *GetEdictFieldValue(edict_t *ed, s32 fldofs)
{
	if(fldofs < 0)
		return NULL;
	return(eval_t *)((c8 *)&ed->v + fldofs*4);
}

eval_t *GetEdictFieldValueByName(edict_t *ed, const c8 *name)
{ return GetEdictFieldValue(ed, ED_FindFieldOffset(name)); }

static const c8 *PR_FloatFormat(f32 f)
{ return fabs(f - round(f)) < 0.05f ? "% 5.0f  " : "% 7.1f"; }

static const c8 *PR_ValueString(s32 type, eval_t *val)
{ // Returns a string describing *data in a type specific manner
	static c8 line[512];
	c8 fmt[64];
	const c8 *str;
	ddef_t *def;
	dfunction_t *f;
	edict_t *ed;
	type &= ~DEF_SAVEGLOBAL;
	switch(type){
	case ev_string:
		snprintf(line, sizeof(line), "%s", PR_GetString(val->string));
		break;
	case ev_entity:
		ed = PROG_TO_EDICT(val->edict);
		str = PR_GetString(ed->v.classname);
		snprintf(line, sizeof(line), *str?"entity %i(%s)":"entity %i",
			NUM_FOR_EDICT(ed), PR_GetString(ed->v.classname));
		break;
	case ev_function:
		f = qcvm->functions + val->function;
		snprintf(line, sizeof(line), "%s()", PR_GetString(f->s_name));
		break;
	case ev_field:
		def = ED_FieldAtOfs( val->_int );
		snprintf(line, sizeof(line), ".%s", PR_GetString(def->s_name));
		break;
	case ev_void:
		snprintf(line, sizeof(line), "void");
		break;
	case ev_float: // Note: leading space, so that float fields are aligned
		       // with the first value in vector fields
		snprintf(fmt, sizeof(fmt), " %s",PR_FloatFormat(val->_float));
		snprintf(line, sizeof(line), fmt, val->_float);
		break;
	case ev_vector:
		snprintf(fmt, sizeof(fmt), "'%s %s %s'",
				PR_FloatFormat(val->vector[0]),
				PR_FloatFormat(val->vector[1]),
				PR_FloatFormat(val->vector[2]));
		snprintf(line, sizeof(line), fmt, val->vector[0],
					val->vector[1], val->vector[2]);
		break;
	case ev_pointer:
		snprintf(line, sizeof(line), "pointer");
		break;
	default:
		snprintf(line, sizeof(line), "bad type %i", type);
		break;
	}
	return line;
}

const c8 *PR_GlobalString(s32 ofs) // Returns a string with a description and
{ // the contents of a global, padded to 20 field width
	static c8 line[512];
	static const s32 lastchari = Q_COUNTOF(line) - 2;
	void *val = (void *)&qcvm->globals[ofs];
	ddef_t *def = ED_GlobalAtOfs(ofs);
	if(!def)
		snprintf(line, sizeof(line), "%i(?)", ofs);
	else{
		const c8 *s = PR_ValueString(def->type, (eval_t *)val);
		snprintf(line, sizeof(line), "%i(%s)%s", ofs,
				PR_GetString(def->s_name), s);
	}
	s32 i = strlen(line);
	for(; i < 20; i++)
		strcat(line, " ");
	if(i < lastchari)
		strcat(line, " ");
	else
		line[lastchari] = ' ';
	return line;
}

const c8 *PR_GlobalStringNoContents(s32 ofs)
{
	static c8 line[512];
	static const s32 lastchari = Q_COUNTOF(line) - 2;
	ddef_t *def = ED_GlobalAtOfs(ofs);
	if(!def)
		snprintf(line, sizeof(line), "%i(?)", ofs);
	else
		snprintf(line, sizeof(line), "%i(%s)", ofs,
				PR_GetString(def->s_name));
	s32 i = strlen(line);
	for( ; i < 20; i++)
		strcat(line, " ");
	if(i < lastchari)
		strcat(line, " ");
	else
		line[lastchari] = ' ';
	return line;
}

static void ED_AppendFlagString(c8 *dst, size_t dstsize, const c8 *desc)
{
	if(*dst)
		SDL_strlcat(dst, " | ", dstsize);
	SDL_strlcat(dst, desc, dstsize);
}

const c8 *ED_FieldValueString(edict_t *ed, ddef_t *d)
{
	static c8 str[1024];
	s32 ofs = d->ofs*4;
	eval_t *val = (eval_t *)((c8 *)&ed->v + ofs);
	// .movetype
	if(ofs==offsetof(entvars_t,movetype)&&val->_float==(s32)val->_float){
		switch((s32)val->_float){
#define MOVETYPE_CASE(x) case x: return #x
			MOVETYPE_CASE(MOVETYPE_NONE);
			MOVETYPE_CASE(MOVETYPE_ANGLENOCLIP);
			MOVETYPE_CASE(MOVETYPE_ANGLECLIP);
			MOVETYPE_CASE(MOVETYPE_WALK);
			MOVETYPE_CASE(MOVETYPE_STEP);
			MOVETYPE_CASE(MOVETYPE_FLY);
			MOVETYPE_CASE(MOVETYPE_TOSS);
			MOVETYPE_CASE(MOVETYPE_PUSH);
			MOVETYPE_CASE(MOVETYPE_NOCLIP);
			MOVETYPE_CASE(MOVETYPE_FLYMISSILE);
			MOVETYPE_CASE(MOVETYPE_BOUNCE);
			MOVETYPE_CASE(MOVETYPE_GIB);
#undef MOVETYPE_CASE
			default:
			break;
		}
	}
	// .solid
	if(ofs == offsetof(entvars_t, solid) && val->_float ==(s32)val->_float){
		switch((s32)val->_float){
#define SOLID_CASE(x) case x: return #x
			SOLID_CASE(SOLID_NOT);
			SOLID_CASE(SOLID_TRIGGER);
			SOLID_CASE(SOLID_BBOX);
			SOLID_CASE(SOLID_SLIDEBOX);
			SOLID_CASE(SOLID_BSP);
#undef SOLID_CASE
			default:
			break;
		}
	}
	// .deadflag
	if(ofs==offsetof(entvars_t, deadflag) && val->_float==(s32)val->_float){
		switch((s32)val->_float){
#define DEAD_CASE(x) case x: return #x
			DEAD_CASE(DEAD_NO);
			DEAD_CASE(DEAD_DYING);
			DEAD_CASE(DEAD_DEAD);
			DEAD_CASE(DEAD_RESPAWNABLE);
#undef DEAD_CASE
			default:
			break;
		}
	}
	// .takedamage
	if(ofs==offsetof(entvars_t,takedamage)&&val->_float==(s32)val->_float){
		switch((s32)val->_float){
#define TAKEDAMAGE_CASE(x) case x: return #x
			TAKEDAMAGE_CASE(DAMAGE_NO);
			TAKEDAMAGE_CASE(DAMAGE_YES);
			TAKEDAMAGE_CASE(DAMAGE_AIM);
#undef TAKEDAMAGE_CASE
			default:
			break;
		}
	}
	// bitfield: .flags, .spawnflags, .effects
	if((ofs==offsetof(entvars_t,flags)||ofs==offsetof(entvars_t,spawnflags)
	    ||ofs==offsetof(entvars_t,effects))&&val->_float==(s32)val->_float){
		s32 bits = (s32)val->_float;
		str[0] = '\0';
#define BIT_CASE(f) \
do{ \
	if(bits & (s32)f){ \
		bits ^= (s32)f; \
		ED_AppendFlagString(str, sizeof(str), #f); \
	} \
}while(0)
		if(ofs == offsetof(entvars_t, flags)){
			BIT_CASE(FL_FLY);
			BIT_CASE(FL_CONVEYOR);
			BIT_CASE(FL_CLIENT);
			BIT_CASE(FL_INWATER);
			BIT_CASE(FL_MONSTER);
			BIT_CASE(FL_GODMODE);
			BIT_CASE(FL_NOTARGET);
			BIT_CASE(FL_ITEM);
			BIT_CASE(FL_ONGROUND);
			BIT_CASE(FL_PARTIALGROUND);
			BIT_CASE(FL_WATERJUMP);
			BIT_CASE(FL_JUMPRELEASED);
		}else if(ofs == offsetof(entvars_t, spawnflags)){
			BIT_CASE(SPAWNFLAG_NOT_EASY);
			BIT_CASE(SPAWNFLAG_NOT_MEDIUM);
			BIT_CASE(SPAWNFLAG_NOT_HARD);
			BIT_CASE(SPAWNFLAG_NOT_DEATHMATCH);
		}else if(ofs == offsetof(entvars_t, effects)){
			BIT_CASE(EF_BRIGHTFIELD);
			BIT_CASE(EF_MUZZLEFLASH);
			BIT_CASE(EF_BRIGHTLIGHT);
			BIT_CASE(EF_DIMLIGHT);
		}
#undef BIT_CASE
		while(bits){
			s32 lowest = bits & -bits;
			bits ^= lowest;
			ED_AppendFlagString(str, sizeof(str), va("%d", lowest));
		}
		return str;
	}
	if(ofs == offsetof(entvars_t, nextthink) && val->_float) // .nextthink
		return va(" %7.1f(%+.2f)", val->_float, val->_float-qcvm->time);
	return PR_ValueString(d->type, val); // generic field
}

bool ED_IsRelevantField(edict_t *ed, ddef_t *d)
{
	const c8 *name = PR_GetString(d->s_name);
	size_t l = strlen(name);
	if(l > 1 && name[l - 2] == '_')
		return false; // skip _x, _y, _z vars
	s32 type = d->type & ~DEF_SAVEGLOBAL;
	if(type >= NUM_TYPE_SIZES)
		return false;
	// if the value is still all 0, skip the field
	s32 *v = (s32 *)((c8 *)&ed->v + d->ofs*4);
	for(s32 i = 0; i < type_size[type]; i++)
		if(v[i]) return true;
	return false;
}

void ED_Print(edict_t *ed)
{ // For debugging
	c8 field[4096], buf[4096], *p;
	if(ed->free){
		Con_SafePrintf("FREE\n");
		return;
	}
	snprintf(buf, sizeof(buf), "\nEDICT %i:\n", NUM_FOR_EDICT(ed));
	p = buf + strlen(buf);
	for(s32 i = 1; i < qcvm->progs->numfielddefs; i++){
		ddef_t *d = &qcvm->fielddefs[i];
		if(!ED_IsRelevantField(ed, d))
			continue;
		snprintf(field, sizeof(field), "%-14s %s\n",
			PR_GetString(d->s_name), ED_FieldValueString(ed, d));
		s32 l = strlen(field);
		if(l + 1 > buf + sizeof(buf) - p){
			Con_SafePrintf("%s", buf);
			p = buf;
		}
		memcpy(p, field, l + 1);
		p += l;
	}
	Con_SafePrintf("%s", buf);
}


// A save is written in small pieces by the hundred thousand, which stdio
// would spend longer on than all the rest: they gather here first
static struct { FILE *f; size_t n; c8 buf[1 << 16]; } saveout;

static void ED_SaveFlush()
{
	fwrite(saveout.buf, 1, saveout.n, saveout.f);
	saveout.n = 0;
}

Q_SIL void ED_SaveText(const c8 *s, size_t n)
{
	if(n > sizeof(saveout.buf) - saveout.n) ED_SaveFlush();
	if(n > sizeof(saveout.buf)){
		fwrite(s, 1, n, saveout.f);
		return;
	}
	memcpy(saveout.buf + saveout.n, s, n);
	saveout.n += n;
}

static void ED_SaveString(const c8 *s){ ED_SaveText(s, strlen(s)); }

// A key's value in a save, quoted. Backslashes doubled: every loader reads
// "\\" back as one, and that's the only escape this one reads in a save
static void ED_WriteValue(s32 type, eval_t *val)
{
	const c8 *s = PR_UglyValueString(type, val), *e;
	ED_SaveText("\"", 1);
	for(; (e = strchr(s, '\\')); s = e + 1){
		ED_SaveText(s, e - s + 1); // up to the backslash, and it
		ED_SaveText("\\", 1);
	}
	ED_SaveString(s);
	ED_SaveText("\"\n", 2);
}

static void ED_Write(edict_t *ed, const ddef_t *d, const ddef_t *end)
{ // For savegames, with the fields from d to end
	c8 num[64];
	ED_SaveText("{\n", 2);
	if(ed->free){ ED_SaveText("}\n", 2); return; }
	for(; d < end; d++){
		s32 *v = (s32 *)&ed->v + d->ofs;
		// if the value is still all 0, skip the field
		if(!v[0] && (d->type != ev_vector || (!v[1] && !v[2])))
			continue;
		const c8 *name = PR_GetString(d->s_name);
		size_t j = strlen(name);
		ED_SaveText("\"", 1);
		ED_SaveText(name, j);
		ED_SaveText("\" ", 2);
		ED_WriteValue(d->type, (eval_t *)v);
		// a builtin the progs has no name for is saved as "", the null
		// function: its number goes in a key other loaders skip
		if(d->type != ev_function) continue;
		dfunction_t *fn = qcvm->functions + *v;
		if(fn->first_statement < 0 && !*PR_GetString(fn->s_name)){
			ED_SaveText("\"_", 2);
			ED_SaveText(name, j);
			snprintf(num, sizeof(num), "\" \"#%i\"\n",
						-fn->first_statement);
			ED_SaveString(num);
		}
	}
//johnfitz -- save entity alpha manually when progs.dat doesn't know about alpha
	if(qcvm->extfields.alpha<0 && ed->alpha != ENTALPHA_DEFAULT){
		snprintf(num, sizeof(num), "\"alpha\" \"%f\"\n",
						ENTALPHA_TOSAVE(ed->alpha));
		ED_SaveString(num);
	}
	ED_SaveText("}\n", 2);
}

static void ED_WriteGlobals()
{
	ED_SaveText("{\n", 2);
	for(s32 i = 0; i < qcvm->progs->numglobaldefs; i++){
		ddef_t *def = &qcvm->globaldefs[i];
		s32 type = def->type;
		if(!(def->type & DEF_SAVEGLOBAL)) continue;
		type &= ~DEF_SAVEGLOBAL;
		if(type != ev_string && type != ev_float && type != ev_entity)
			continue;
		ED_SaveText("\"", 1);
		ED_SaveString(PR_GetString(def->s_name));
		ED_SaveText("\" ", 2);
		ED_WriteValue(type, (eval_t *)&qcvm->globals[def->ofs]);
	}
	ED_SaveText("}\n", 2);
}

void ED_WriteSave(FILE *f)
{ // the part of a save that comes from the progs: globals, then entities
	static ddef_t *fields; // the ones to save, the same for all entities
	s32 n = 0, max = qcvm->progs->numfielddefs;
	fields = Z_Realloc(fields, max * sizeof(*fields));
	for(s32 i = 1; i < max; i++){
		ddef_t d = qcvm->fielddefs[i];
		const c8 *name = PR_GetString(d.s_name);
		size_t j = strlen(name);
		d.type &= ~DEF_SAVEGLOBAL;
		if(d.type >= NUM_TYPE_SIZES || (j > 1 && name[j - 2] == '_'))
			continue; // skip _x, _y, _z vars
		fields[n++] = d;
	}
	saveout.f = f;
	saveout.n = 0; // an error may have ended the save before this one
	ED_WriteGlobals();
	for(s32 i = 0; i < qcvm->num_edicts; i++)
		ED_Write(EDICT_NUM(i), fields, fields + n);
	ED_SaveFlush();
}

void ED_PrintNum(s32 ent){ ED_Print(EDICT_NUM(ent)); }

void ED_PrintEdicts()
{ // For debugging, prints all the entities in the current server
	if(!sv.active)
		return;
	qcvm_t *oldqcvm;
	PR_PushQCVM(&sv.qcvm, &oldqcvm);
	Con_Printf("%i entities\n", qcvm->num_edicts);
	for(s32 i = 0; i < qcvm->num_edicts; i++)
		ED_PrintNum(i);
	PR_PopQCVM(oldqcvm);
}

static void ED_PrintEdict_f()
{ // For debugging, prints a single edict
	if(!sv.active) return;
	qcvm_t *oldqcvm;
	PR_PushQCVM(&sv.qcvm, &oldqcvm);
	s32 i = atoi(Cmd_Argv(1));
	if(i < 0 || i >= qcvm->num_edicts)
		Con_Printf("Bad edict number\n");
	else
		ED_PrintNum(i);
	PR_PopQCVM(oldqcvm);
}

static void ED_CountVM()
{
	s32 active = 0, models = 0, solid = 0, step = 0;
	for(s32 i = 0; i < qcvm->num_edicts; i++){
		edict_t *ent = EDICT_NUM(i);
		if(ent->free) continue;
		active++;
		if(ent->v.solid) solid++;
		if(ent->v.model) models++;
		if(ent->v.movetype == MOVETYPE_STEP) step++;
	}
	Con_Printf("num_edicts:%3i\n", qcvm->num_edicts);
	Con_Printf("active :%3i\n", active);
	Con_Printf("view :%3i\n", models);
	Con_Printf("touch :%3i\n", solid);
	Con_Printf("step :%3i\n", step);
}

static void ED_Count()
{ // For debugging
	if(!sv.active) return;
	qcvm_t *oldqcvm;
	PR_PushQCVM(&sv.qcvm, &oldqcvm);
	ED_CountVM();
	PR_PopQCVM(oldqcvm);
}

static ddef_t *ED_FindSaveGlobal(const c8 *name)
{ // a function's local can have a saved global's name, and come first
	ddef_t *def = ED_FindGlobal(name);
	if(!def || def->type & DEF_SAVEGLOBAL)
		return def;
	for(s32 i = 0; i < qcvm->progs->numglobaldefs; i++){
		ddef_t *d = &qcvm->globaldefs[i];
		if(d->type & DEF_SAVEGLOBAL
				&& !strcmp(PR_GetString(d->s_name), name))
			return d;
	}
	return def;
}

const c8 *ED_ParseGlobals(const c8 *data)
{ // For savegames
	c8 keyname[64];
	ed_save = 1;
	while(1){
		data = COM_Parse(data); // parse key
		if(com_token[0] == '}')
			break;
		if(!data)
			Host_Error("ED_ParseEntity: EOF without closing brace");
		SDL_strlcpy(keyname, com_token, sizeof(keyname));
		data = COM_Parse(data); // parse value
		if(!data)
			Host_Error("ED_ParseEntity: EOF without closing brace");
		if(com_token[0] == '}')
		    Host_Error("ED_ParseEntity: closing brace without data");
		ddef_t *key = ED_FindSaveGlobal(keyname);
		if(!key){
			Con_Printf("'%s' is not a global\n", keyname);
			continue;
		}
		if(!ED_ParseEpair((void *)qcvm->globals, key, com_token, false))
			Host_Error("ED_ParseGlobals: parse error");
	}
	return data;
}

static string_t ED_NewString(const c8 *string)
{
	s32 l = strlen(string) + 1;
	c8 *new_p;
	string_t num = PR_AllocString(l, &new_p);
	// a save's strings are as they were but for what ED_WriteValue doubled
	for(s32 i = 0; i < l; i++){
		if(string[i] == '\\'
			&& (ed_save ? string[i + 1] == '\\' : i < l - 1)){
			i++;
			if(string[i] == 'n') *new_p++ = '\n';
			else *new_p++ = '\\';
		}
		else *new_p++ = string[i];
	}
	return num;
}

static void ED_RezoneString(string_t *ref, const c8 *str)
{
	c8 *buf;
	size_t len = strlen(str)+1;
	size_t id;
	if(*ref){//if the reference is already a zoned string then free it first
		id = -1-*ref;
		if(id < qcvm->knownzonesize &&
			(qcvm->knownzone[id>>3] & (1u<<(id&7)))){//it was zoned
			qcvm->knownzone[id>>3] &= ~(1u<<(id&7));
			buf = (c8*)PR_GetString(*ref);
			PR_ClearEngineString(*ref);
			Z_Free(buf);
		}
	}
	buf = Z_Malloc(len);
	memcpy(buf, str, len);
	id = -1-(*ref = PR_SetEngineString(buf));
	//make sure its flagged as zoned so we can clean up properly after.
	if(id >= qcvm->knownzonesize){
		qcvm->knownzonesize = (id+32)&~7;
		qcvm->knownzone = Z_Realloc(qcvm->knownzone,
					(qcvm->knownzonesize+7)>>3);
	}
	qcvm->knownzone[id>>3] |= 1u<<(id&7);
}

// Can parse either fields or globals
// returns false if error
static bool ED_ParseEpair(void *base, ddef_t *key, const c8 *s, bool zoned)
{
	c8 string[128];
	ddef_t *def;
	c8 *v, *w;
	c8 *end;
	dfunction_t *func;
	void *d = (void *)((s32 *)base + key->ofs);
	switch(key->type & ~DEF_SAVEGLOBAL){
	case ev_string:
		if(zoned)//zoned version allows us to change strings more freely
			ED_RezoneString((string_t *)d, s);
		else
			*(string_t *)d = ED_NewString(s);
		break;
	case ev_float:
		*(f32*)d = atof(s);
		break;
	case ev_vector:
		SDL_strlcpy(string, s, sizeof(string));
		end = (c8*)string + strlen(string);
		v = string;
		w = string;
		s32 i = 0;
		for(;i<3&&(w<=end);i++){//ericw -- added(w <= end) check
	// set v to the next space(or 0 byte), and change that char to a 0 byte
			while(*v && *v != ' ')
				v++;
			*v = 0;
			((f32*)d)[i] = atof(w);
			w = v = v+1;
		}
	// ericw -- fill remaining elements to 0 in case we hit the end of
	// string before reading 3 floats.
		if(i < 3){
		    Con_DPrintf("Avoided reading garbage for \"%s\" \"%s\"\n",
				PR_GetString(key->s_name), s);
			for(; i < 3; i++)
				((f32*)d)[i] = 0.0f;
		}
		break;
	case ev_entity:
		*(s32*)d = EDICT_TO_PROG(EDICT_NUM(atoi(s)));
		break;
	case ev_field:
		def = ED_FindField(s);
		if(!def){
			//johnfitz -- HACK -- suppress error becuase fog/sky
			//fields might not be mentioned in defs.qc
			if(strncmp(s, "sky", 3) && strcmp(s, "fog"))
				Con_DPrintf("Can't find field %s\n", s);
			return false;
		}
		*(s32*)d = G_INT(def->ofs);
		break;
	case ev_function:
		func = ED_FindFunction(s);
		if(!func){
			Con_Printf("Can't find function %s\n", s);
			return false;
		}
		*(func_t *)d = func - qcvm->functions;
		break;
	default:
		break;
	}
	return true;
}

// Keys the engine reads from the map itself, which the progs needn't have as
// fields: johnfitz's fog, sky and alpha, the liquid alphas and the palette
static bool ED_EngineKey(const c8 *key)
{
	static const c8 *keys[] = { "fog", "alpha", "wateralpha", "lavaalpha",
		"slimealpha", "telealpha", "palette" };
	if(!strncmp(key, "sky", 3))
		return 1;
	for(u32 i = 0; i < Q_COUNTOF(keys); i++)
		if(!strcmp(key, keys[i]))
			return 1;
	return 0;
}

static void ED_ParseBuiltin(edict_t *ent, const c8 *field, const c8 *s)
{ // "_th_move" "#32" from ED_Write: a builtin the progs has no name for
	ddef_t *key = ED_FindField(field);
	if(!key || (key->type & ~DEF_SAVEGLOBAL) != ev_function || *s != '#')
		return;
	s32 n = atoi(s + 1);
	for(s32 i = 1; n > 0 && i < qcvm->progs->numfunctions; i++)
		if(qcvm->functions[i].first_statement == -n){
			*(func_t *)((s32 *)&ent->v + key->ofs) = i;
			return;
		}
}

// Parses an edict out of the given string, returning the new position
// ed should be a properly initialized empty edict.
// Used for initial level load and for savegames.
const c8 *ED_ParseEdict(const c8 *data, edict_t *ent, bool save)
{
	ddef_t *key;
	c8 keyname[256];
	bool anglehack;
	bool init = false;
	ed_save = save;
	// clear it
	if(ent != qcvm->edicts) // hack
		memset(&ent->v, 0, qcvm->progs->entityfields * 4);
	while(1){ // go through all the dictionary pairs
		// parse key
		data = COM_Parse(data);
		if(com_token[0] == '}')
			break;
		if(!data)
			Host_Error("ED_ParseEntity: EOF without closing brace");
		if(!strcmp(com_token, "angle")){
			strcpy(com_token, "angles");
			anglehack = true;
		}
		else
			anglehack = false;
		if(!strcmp(com_token, "light"))
		    strcpy(com_token, "light_lev"); // hack for single light def
		SDL_strlcpy(keyname, com_token, sizeof(keyname));
		// another hack to fix keynames with trailing spaces
		s32 n = strlen(keyname);
		while(n && keyname[n-1] == ' '){
			keyname[n-1] = 0;
			n--;
		}
		// parse value
		// HACK: we allow truncation when reading the wad field,
		// otherwise maps using lots of wads with absolute paths
		// could cause a parse error
		data = COM_ParseEx(data, !strcmp(keyname, "wad")
					? CPE_ALLOWTRUNC : CPE_NOTRUNC);
		if(!data)
			Host_Error("ED_ParseEntity: EOF without closing brace");
		if(!save) com_token[1023] = 0; // a save keeps no more than that
		if(com_token[0] == '}')
		    Host_Error("ED_ParseEntity: closing brace without data");
		init = true;
		// keynames with a leading underscore are used for utility
		// comments, and are immediately discarded by quake
		if(keyname[0] == '_'){
			if(save) ED_ParseBuiltin(ent, keyname + 1, com_token);
			continue;
		}
//johnfitz -- hack to support .alpha even when progs.dat doesn't know about it
		if(!strcmp(keyname, "alpha"))
			ent->alpha = ENTALPHA_ENCODE(atof(com_token));
		key = ED_FindField(keyname);
		if(!key){
			if(!ED_EngineKey(keyname))
				Con_DPrintf("\"%s\" is not a field\n", keyname);
			continue;
		}
		if(anglehack){
			c8 temp[32];
			SDL_strlcpy(temp, com_token, sizeof(temp));
			snprintf(com_token, sizeof(com_token), "0 %s 0", temp);
		}

		if(!ED_ParseEpair((void*)&ent->v,key,com_token,qcvm!=&sv.qcvm))
			Host_Error("ED_ParseEdict: parse error");
	}
	if(!init)
		ED_Free(ent);
	return data;
}

// The entities are directly placed in the array, rather than allocated with
// ED_Alloc, because otherwise an error loading the map would have entity
// number references out of order.
// Creates a server's entity / program execution context by
// parsing textual entity definitions out of an ent file.
// Used for both fresh maps and savegame loads. A fresh map would also need
// to call ED_CallSpawnFunctions() to let the objects initialize themselves.
void ED_LoadFromFile(const c8 *data)
{
	const c8 *classname;
	dfunction_t *func;
	edict_t *ent = NULL;
	s32 inhibit = 0;
	pr_global_struct->time = qcvm->time;
	while(1){ // parse ents
		// parse the opening brace
		data = COM_Parse(data);
		if(!data)
			break;
		if(com_token[0] != '{')
			Host_Error("ED_LoadFromFile: found %s when expecting {",
					com_token);
		if(!ent)
			ent = EDICT_NUM(0);
		else
			ent = ED_Alloc();
		data = ED_ParseEdict(data, ent, 0);
		if(!ent->v.classname){
			Con_DPrintf("No classname for:\n");
			ED_Print(ent);
			ED_Free(ent);
			continue;
		}
		classname = PR_GetString(ent->v.classname);
		// remove things from different skill levels or deathmatch
		if(deathmatch.value){
			if(((s32)ent->v.spawnflags & SPAWNFLAG_NOT_DEATHMATCH)){
				ED_Free(ent);
				inhibit++;
				continue;
			}
		}
		else if(
	  (current_skill==0&&((s32)ent->v.spawnflags&SPAWNFLAG_NOT_EASY))
	||(current_skill==1&&((s32)ent->v.spawnflags&SPAWNFLAG_NOT_MEDIUM))
	||(current_skill>=2&&((s32)ent->v.spawnflags&SPAWNFLAG_NOT_HARD))){
			ED_Free(ent);
			inhibit++;
			continue;
		}
		if(sv.nomonsters && !strncmp(classname, "monster_", 8)){
			ED_Free(ent); // remove monsters if nomonsters is set
			inhibit++;
			continue;
		}
		// immediately call spawn function
		func = ED_FindFunction(classname);// look for the spawn function
		if(!func){
			Con_DPrintf("No spawn function for:\n");
			ED_Print(ent);
			ED_Free(ent);
			continue;
		}
		SV_ReserveSignonSpace(512);
		pr_global_struct->self = EDICT_TO_PROG(ent);
		PR_ExecuteProgram(func - qcvm->functions);
	}
	Con_DPrintf("%i entities inhibited\n", inhibit);
}

static bool PR_HasGlobal(const c8 *name, f32 value)
{
	ddef_t *g = ED_FindGlobal(name);
	return g &&(g->type&~DEF_SAVEGLOBAL)==ev_float &&G_FLOAT(g->ofs)==value;
}

// Checks for the presence of Quake 2021 effects flags and returns a mask with
// the correspondings bits either on or off depending on the result, in order to
// avoid conflicts(e.g. Arcane Dimensions uses bit 32 for its explosions)
static s32 PR_FindSupportedEffects()
{
	bool isqex = PR_HasGlobal("EF_QUADLIGHT", EF_QEX_QUADLIGHT) &&
		(PR_HasGlobal("EF_PENTLIGHT", EF_QEX_PENTALIGHT) ||
		 PR_HasGlobal("EF_PENTALIGHT", EF_QEX_PENTALIGHT)) ;
	return isqex ? -1 : -1 & ~(EF_QEX_QUADLIGHT|EF_QEX_PENTALIGHT|
			EF_QEX_CANDLELIGHT);
}

static const exbuiltin_t exbuiltins[] = { // for 2021 re-release
//Upd-1 adds the following builtins with new ids. Patch them to use old indices.
//https://steamcommunity.com/games/2310/announcements/detail/2943653788150871156
	{ "centerprint", -90, -73 },
	{ "bprint", -91, -23 },
	{ "sprint", -92, -24 },
//Upd-3 changes its unique builtins to be looked up by name instead of builtin
//numbers, to avoid conflict with other engines. Patch them to use our indices.
//https://steamcommunity.com/games/2310/announcements/detail/3177861894960065435
	{ "ex_centerprint", 0, -73 },
	{ "ex_bprint", 0, -23 },
	{ "ex_sprint", 0, -24 },
	{ "ex_finaleFinished", 0, -79 },
	{ "ex_localsound", 0, -80 },
	{ "ex_draw_point", 0, -81 },
	{ "ex_draw_line", 0, -82 },
	{ "ex_draw_arrow", 0, -83 },
	{ "ex_draw_ray", 0, -84 },
	{ "ex_draw_circle", 0, -85 },
	{ "ex_draw_bounds", 0, -86 },
	{ "ex_draw_worldtext", 0, -87 },
	{ "ex_draw_sphere", 0, -88 },
	{ "ex_draw_cylinder", 0, -89 },
	{ "ex_CheckPlayerEXFlags", 0, -90 },
	{ "ex_walkpathtogoal", 0, -91 },
	{ "ex_bot_movetopoint", 0, -92 },
	{ "ex_bot_followentity", 0, -92 },
	{ NULL, 0, 0 } // end-of-list
};
static void PR_PatchRereleaseBuiltins()
{
	const exbuiltin_t *ex = exbuiltins;
	for( ; ex->name != NULL; ++ex){
		dfunction_t *f = ED_FindFunction(ex->name);
		if(f && f->first_statement == ex->first_statement)
			f->first_statement = ex->patch_statement;
	}
}

void PR_UnzoneAll()
{//called to clean up all zoned strings.
	while(qcvm->knownzonesize --> 0)
	{
		size_t id = qcvm->knownzonesize;
		if(qcvm->knownzone[id>>3] & (1u<<(id&7)))
		{
			string_t s = -1-(s32)id;
			char *ptr = (c8*)PR_GetString(s);
			PR_ClearEngineString(s);
			Z_Free(ptr);
		}
	}
	if(qcvm->knownzone)
		Z_Free(qcvm->knownzone);
	qcvm->knownzonesize = 0;
	qcvm->knownzone = NULL;
}

//makes sure extension fields are actually registered so they can be used for
//mappers without qc changes. eg so scale can be used.
static void PR_MergeEngineFieldDefs()
{
	struct {
		const c8 *fname;
		etype_t type;
		s32 newidx;
	} extrafields[] = {
//table of engine fields to add. we'll be using ED_FindFieldOffset for these
//later. this is useful for fields that should be defined for mappers which are
//not defined by the mod.
{"alpha", ev_float, 0}, //its already handled in a weird hacky way
{"scale", ev_float, 0}, //hurrah for being able to rescale entities.
{"emiteffectnum",ev_float,0},//constantly emitting particles,even without moving
{"traileffectnum", ev_float, 0}, //custom effect for trails
{"tag_entity", ev_float, 0}, //for setattachment to not bug out when omitted
{"tag_index", ev_float, 0}, //for setattachment to not bug out when omitted
{"modelflags",ev_float,0},//deprecated trash to fill the high 8 bits of effects
{"colormod", ev_vector, 0}, //lighting tints
	};
	qcvm->alphafield = ED_FindFieldOffset("alpha") >= 0;
	s32 maxofs = qcvm->progs->entityfields;
	s32 maxdefs = qcvm->progs->numfielddefs;
	u32 j, a;
	//figure out where stuff goes
	for(j = 0; j < Q_COUNTOF(extrafields); j++){
		extrafields[j].newidx=ED_FindFieldOffset(extrafields[j].fname);
		if(extrafields[j].newidx < 0){
			extrafields[j].newidx = maxofs;
			maxdefs++;
			if(extrafields[j].type == ev_vector)
				maxdefs+=3;
			maxofs+=type_size[extrafields[j].type];
		}
	}
	if(maxdefs == qcvm->progs->numfielddefs)return;
	ddef_t *olddefs = qcvm->fielddefs;//we now know how many we need to add
	qcvm->fielddefs = malloc(maxdefs * sizeof(*qcvm->fielddefs));
	if(!qcvm->fielddefs)
	  Sys_Error("PR_MergeEngineFieldDefs: out of memory(%d defs)", maxdefs);
	memcpy(qcvm->fielddefs, olddefs,
			qcvm->progs->numfielddefs*sizeof(*qcvm->fielddefs));
	if(olddefs != (ddef_t*)((u8*)qcvm->progs + qcvm->progs->ofs_fielddefs))
		free(olddefs);
	//allocate the extra defs
	for(j = 0; j < Q_COUNTOF(extrafields); j++){
		if(extrafields[j].newidx >= qcvm->progs->entityfields 
				&& extrafields[j].newidx < maxofs){
			//looks like its new. make sure ED_FindField can find it
			qcvm->fielddefs[qcvm->progs->numfielddefs].ofs =
							extrafields[j].newidx;
			qcvm->fielddefs[qcvm->progs->numfielddefs].type =
							extrafields[j].type;
			qcvm->fielddefs[qcvm->progs->numfielddefs].s_name =
					ED_NewString(extrafields[j].fname);
			qcvm->progs->numfielddefs++;
			if(extrafields[j].type == ev_vector){
			for(a = 0; a < 3; a++){
			    qcvm->fielddefs[qcvm->progs->numfielddefs].ofs =
						    extrafields[j].newidx+a;
			    qcvm->fielddefs[qcvm->progs->numfielddefs].type =
						    ev_float;
			    qcvm->fielddefs[qcvm->progs->numfielddefs].s_name =
			   ED_NewString(va("%s_%c",extrafields[j].fname,'x'+a));
			    qcvm->progs->numfielddefs++;
			}}
		}
	}
	qcvm->progs->entityfields = maxofs;
}

void PR_ShutdownExtensions()
{ // called at map end
	PR_UnzoneAll();
	if(qcvm == &cl.qcvm)
		PR_ReloadPics();
}

void PR_ClearProgs(qcvm_t *vm)
{
	qcvm_t *oldvm = qcvm;
	if(!vm->progs)
		return; //wasn't loaded.
	qcvm = NULL;
	PR_SwitchQCVM(vm);
	PR_ShutdownExtensions();
	if(qcvm->knownstrings)
		Z_Free((void *)qcvm->knownstrings);
	free(qcvm->edicts); // ericw -- sv.edicts switched to use malloc()
	if(qcvm->fielddefs != (ddef_t *)((u8 *)qcvm->progs
				+ qcvm->progs->ofs_fielddefs))
		free(qcvm->fielddefs);
	memset(qcvm, 0, sizeof(*qcvm));
	qcvm = NULL;
	PR_SwitchQCVM(oldvm);
}

static void PR_HashAdd(prhashtable_t *table, s32 skey, s32 value)
{
	const c8 *name = PR_GetString(skey);
	s32 pos = COM_HashString(name) % table->capacity, end = pos;
	do{
		if(!table->strings[pos]){
			table->strings[pos] = name;
			table->indices[pos] = value;
			return;
		}
		++pos;
		if(pos == table->capacity)
			pos = 0;
	}
	while(pos != end);
	Sys_Error("PR_HashAdd failed");
}

static void PR_InitHashTables()
{
	PR_HashInit(&qcvm->ht_fields, qcvm->progs->numfielddefs, "ht_fields");
	for(s32 i = 0; i < qcvm->progs->numfielddefs; i++)
		PR_HashAdd(&qcvm->ht_fields, qcvm->fielddefs[i].s_name, i);
	PR_HashInit(&qcvm->ht_functions, qcvm->progs->numfunctions,
							"ht_functions");
	for(s32 i = 0; i < qcvm->progs->numfunctions; i++)
		PR_HashAdd(&qcvm->ht_functions, qcvm->functions[i].s_name, i);
	PR_HashInit(&qcvm->ht_globals, qcvm->progs->numglobaldefs,"ht_globals");
	for(s32 i = 0; i < qcvm->progs->numglobaldefs; i++)
		PR_HashAdd(&qcvm->ht_globals, qcvm->globaldefs[i].s_name, i);
}

static void PR_InitBuiltins()
{
	for(s32 i = 0; i < MAX_BUILTINS; i++)
		qcvm->builtins[i] = PF_Fixme;
	for(s32 i = MAX_BUILTINS - 2, j = 0; j < pr_numbuiltindefs; j++){
		builtindef_t *def = &pr_builtindefs[j];
		builtin_t func=(qcvm==&sv.qcvm) ? def->ssqcfunc : def->csqcfunc;
		if(!def->number)
			def->number = i--;
		if(func){
			qcvm->builtins[def->number] = func;
			qcvm->builtin_ext[def->number] = def->ext;
		}
	}
	qcvm->numbuiltins = MAX_BUILTINS;
	// remap progs functions with id 0
	for(s32 i = 0; i < qcvm->progs->numfunctions; i++){
		dfunction_t *func = &qcvm->functions[i];
		if(func->first_statement || func->parm_start || func->locals)
			continue;
		const c8 *name = PR_GetString(func->s_name);
		for(s32 j = 0; j < pr_numbuiltindefs; j++){
			builtindef_t *def = &pr_builtindefs[j];
			if(!strcmp(name, def->name)){
				func->first_statement = -def->number;
				break;
			}
		}
	}
}

static void PR_FindSavegameFields()
{ // Determines which fields should be stored in savefiles
	for(s32 i = 1; i < qcvm->progs->numfielddefs; i++){
		ddef_t *field = &qcvm->fielddefs[i];
		const c8 *name = PR_GetString(field->s_name);
		size_t len = strlen(name);
		if(len < 2 || name[len - 2] != '_') // skip _x, _y, _z vars
			field->type |= DEF_SAVEGLOBAL;
	}
}

static s32 PR_CompareFunction(const void *pa, const void *pb)
{
	const dfunction_t *fa = &qcvm->functions[*(const s32 *)pa];
	const dfunction_t *fb = &qcvm->functions[*(const s32 *)pb];
	return fa->first_statement - fb->first_statement;
}

static void PR_FindFunctionRanges()
{
	s32 *order;
	qcvm->functionsizes = (s32*)Hunk_AllocName(qcvm->progs->numfunctions 
					* sizeof(*order), "func_sizes");
	s32 mark = Hunk_LowMark();
	order = (s32*)Hunk_Alloc(qcvm->progs->numfunctions*sizeof(*order));
	for(s32 i = 0; i < qcvm->progs->numfunctions; i++)
		order[i] = i;
	qsort(order, qcvm->progs->numfunctions, sizeof(*order),
						&PR_CompareFunction);
	for(s32 i = 0; i < qcvm->progs->numfunctions; i++){
		dfunction_t *f = &qcvm->functions[order[i]];
		if(f->first_statement <= 0)
			continue;
		if(i == qcvm->progs->numfunctions - 1)
			qcvm->functionsizes[order[i]] =
				qcvm->progs->numstatements - f->first_statement;
		else
			qcvm->functionsizes[order[i]] =
		qcvm->functions[order[i+1]].first_statement- f->first_statement;
	}
	Hunk_FreeToLowMark(mark);
}

static void PR_FindEntityFields() // Finds all the .entity fields
{ // (used by r_showbboxes & co for identifying entity links)
	s32 count = 0;
	for(s32 i = 1; i < qcvm->progs->numfielddefs; i++){
		ddef_t *field = &qcvm->fielddefs[i];
		if((field->type & ~DEF_SAVEGLOBAL) == ev_entity)
			count++;
	}
	qcvm->numentityfields = count;
	qcvm->entityfieldofs = (s32 *) Hunk_AllocName(qcvm->numentityfields *
			sizeof(s32), "entityfieldofs");
	qcvm->entityfields = (ddef_t **) Hunk_AllocName(qcvm->numentityfields *
			sizeof(ddef_t*), "entityfields");
	count = 0;
	for(s32 i = 1; i < qcvm->progs->numfielddefs; i++){
		ddef_t *field = &qcvm->fielddefs[i];
		if((field->type & ~DEF_SAVEGLOBAL) == ev_entity){
			qcvm->entityfieldofs[count] = field->ofs*4;
			qcvm->entityfields[count] = field;
			count++;
		}
	}
}

static void PR_FillOffsetTables()
{
	struct {
		s32 **offsets;
		s32 *maxofs;
		s32 numdefs;
		ddef_t *defs;
		const c8 *allocname;
	}
	passes[] = {
	{ &qcvm->ofstofield, &qcvm->maxfieldofs, qcvm->progs->numfielddefs, 
		qcvm->fielddefs, "ofstofield" },
	{ &qcvm->ofstoglobal, &qcvm->maxglobalofs, qcvm->progs->numglobaldefs,
		qcvm->globaldefs, "ofstoglobal" }, };
	for(s32 pass = 0; pass < (s32)Q_COUNTOF(passes); pass++){
		// find maximum offset
		s32 maxofs = 0;
		for(s32 i = 1; i < passes[pass].numdefs; i++)
			maxofs = q_max(maxofs, passes[pass].defs[i].ofs);
		*passes[pass].maxofs = maxofs;
		// alloc table and fill it with -1
		s32 *data =*passes[pass].offsets=(s32*)Hunk_AllocName((maxofs+1)
					* sizeof(int), passes[pass].allocname);
		for(s32 i = 0; i <= maxofs; i++)
			data[i] = -1;
		// fill actual offsets in descending order so that earlier defs
		// are written last. this preserves the behavior of
		// ED_FieldAtOfs/ED_GlobalAtOfs which stopped at the first match
		for(s32 i = passes[pass].numdefs - 1; i > 0; i--)
			data[passes[pass].defs[i].ofs] = i;
	}
}

// A section of the progs at an odd offset (travail's compiler doesn't pad),
// copied where its s32 and f32 can be loaded: on ARMv7 that would fault
static void *PR_AlignedSection(u32 ofs, size_t size)
{
	u8 *p = (u8 *)qcvm->progs + ofs;
	if(!(ofs & 3))
		return p;
	if(ofs > (u32)com_filesize || size > com_filesize - ofs)
		Host_Error("progs.dat sections go past end of file\n");
	void *a = Hunk_AllocName(size, "progs");
	memcpy(a, p, size);
	return a;
}

bool PR_LoadProgs(const c8 *filename, bool fatal)
{
	PR_ClearProgs(qcvm);//just in case.
	qcvm->progs = (dprograms_t *)COM_LoadHunkFile(filename, NULL);
	if(!qcvm->progs)
		return false;
	Con_DPrintf("Programs occupy %dK.\n", com_filesize/1024);
	qcvm->crc = CRC_Block((u8*)qcvm->progs, com_filesize);
	if(qcvm->progs->version != PROG_VERSION){
		if(fatal)
		    Host_Error("%s has wrong version number(%i should be %i)",
				filename, qcvm->progs->version, PROG_VERSION);
		else{
			Con_Printf("%s ABI set not supported\n", filename);
			qcvm->progs = NULL;
			return false;
		}
	}
	if(qcvm->progs->crc != 5927){ // default progheader crc
		if(fatal)
Host_Error("%s system vars have been modified, progdefs.h is out of date",
		filename);
		else{
/**/switch(qcvm->progs->crc){
/**/case 22390: //full csqc
/**/	Con_Printf("%s - full csqc is not supported\n", filename);
/**/	break;
/**/case 52195: //dp csqc
/**/	Con_Printf("%s - obsolete csqc is not supported\n", filename);
/**/	break;
/**/case 54730: //quakeworld
/**/	Con_Printf("%s - quakeworld gamecode is not supported\n", filename);
/**/	break;
/**/case 26940: //prerelease
/**/	Con_Printf("%s - prerelease gamecode is not supported\n", filename);
/**/	break;
/**/case 32401: //tenebrae
/**/	Con_Printf("%s - tenebrae gamecode is not supported\n", filename);
/**/	break;
/**/case 38488: //hexen2 release
/**/case 26905: //hexen2 mission pack
/**/case 14046: //hexen2 demo
/**/	Con_Printf("%s - hexen2 gamecode is not supported\n", filename);
/**/	break;
/**/default:
/**/	Con_Printf("%s system vars are not supported\n", filename);
/**/	break;
/**/}
			qcvm->progs = NULL;
			return false;
		}
	}
	qcvm->functions = PR_AlignedSection(qcvm->progs->ofs_functions,
			qcvm->progs->numfunctions * sizeof(dfunction_t));
	qcvm->strings = (c8 *)qcvm->progs + qcvm->progs->ofs_strings;
	if(qcvm->progs->ofs_strings + qcvm->progs->numstrings >= com_filesize)
		Host_Error("progs.dat strings go past end of file\n");
	qcvm->numknownstrings = 0; // initialize the strings
	qcvm->maxknownstrings = 0;
	qcvm->stringssize = qcvm->progs->numstrings;
	if(qcvm->knownstrings)
		Z_Free((void *)qcvm->knownstrings);
	qcvm->knownstrings = NULL;
	qcvm->firstfreeknownstring = NULL;
	PR_SetEngineString("");
	qcvm->globaldefs = PR_AlignedSection(qcvm->progs->ofs_globaldefs,
			qcvm->progs->numglobaldefs * sizeof(ddef_t));
	qcvm->fielddefs = (ddef_t *)((u8 *)qcvm->progs
			+ qcvm->progs->ofs_fielddefs);
	if(qcvm->progs->ofs_fielddefs & 3){ // malloc: owned like merged defs
		size_t size = qcvm->progs->numfielddefs * sizeof(ddef_t);
		ddef_t *defs = malloc(q_max(size, 1));
		if(!defs)
			Sys_Error("PR_LoadProgs: out of memory");
		memcpy(defs, qcvm->fielddefs, size);
		qcvm->fielddefs = defs;
	}
	qcvm->statements = PR_AlignedSection(qcvm->progs->ofs_statements,
			qcvm->progs->numstatements * sizeof(dstatement_t));
	qcvm->globals = PR_AlignedSection(qcvm->progs->ofs_globals,
			qcvm->progs->numglobals * 4);
	pr_global_struct = (globalvars_t*)qcvm->globals;
	for(s32 i = 0; i < qcvm->progs->numfielddefs; i++)
		if(qcvm->fielddefs[i].type & DEF_SAVEGLOBAL)
	Host_Error("PR_LoadProgs: pr_fielddefs[i].type & DEF_SAVEGLOBAL");
	//spike: detect extended fields from progs
	PR_MergeEngineFieldDefs();
#define QCEXTFIELD(n,t) qcvm->extfields.n = ED_FindFieldOffset(#n);
	QCEXTFIELDS_ALL
#undef QCEXTFIELD
	qcvm->edict_size = qcvm->progs->entityfields * 4
			+ sizeof(edict_t) - sizeof(entvars_t);
	// round off to next highest whole word address(esp for Alpha)
	// this ensures that pointers in the engine data area are always
	// properly aligned
	qcvm->edict_size += sizeof(void *) - 1;
	qcvm->edict_size &= ~(sizeof(void *) - 1);
	PR_InitHashTables();
	PR_InitBuiltins();
	PR_PatchRereleaseBuiltins();
	PR_EnableExtensions();
	PR_FindSavegameFields();
	PR_FindEntityFields();
	PR_FindFunctionRanges();
	PR_FillOffsetTables();
	qcvm->effects_mask = PR_FindSupportedEffects();
	return true;
}

static void ED_Nomonsters_f(cvar_t *cvar)
{ if(cvar->value) printf("\"%s\" can break gameplay.\n", cvar->name); }

void PR_Init()
{
	Cmd_AddCommand("edict", ED_PrintEdict_f);
	Cmd_AddCommand("edicts", ED_PrintEdicts);
	Cmd_AddCommand("edictcount", ED_Count);
	Cmd_AddCommand("profile", PR_Profile_f);
	Cvar_RegisterVariable(&nomonsters);
	Cvar_SetCallback(&nomonsters, ED_Nomonsters_f);
	Cvar_RegisterVariable(&gamecfg);
	Cvar_RegisterVariable(&scratch1);
	Cvar_RegisterVariable(&scratch2);
	Cvar_RegisterVariable(&scratch3);
	Cvar_RegisterVariable(&scratch4);
	Cvar_RegisterVariable(&savedgamecfg);
	Cvar_RegisterVariable(&saved1);
	Cvar_RegisterVariable(&saved2);
	Cvar_RegisterVariable(&saved3);
	Cvar_RegisterVariable(&saved4);
}

edict_t *EDICT_NUM(s32 n)
{
	if(n < 0 || n >= qcvm->max_edicts)
		Host_Error("EDICT_NUM: bad number %i", n);
	return(edict_t *)((u8 *)qcvm->edicts + (n)*qcvm->edict_size);
}

s32 NUM_FOR_EDICT(edict_t *e)
{
	s32 b = (u8 *)e - (u8 *)qcvm->edicts;
	b = b / qcvm->edict_size;
	if(b < 0 || b >= qcvm->num_edicts)
		Host_Error("NUM_FOR_EDICT: bad pointer");
	return b;
}

const c8 *PR_GetString(s32 num)
{
	if(num >= 0 && num < qcvm->stringssize)
		return qcvm->strings + num;
	else if(num < 0 && num >= -qcvm->numknownstrings){
		if(!qcvm->knownstrings[-1 - num]){
Host_Error("PR_GetString: attempt to get a non-existant string %d\n", num);
			return "";
		}
		return qcvm->knownstrings[-1 - num];
	}else{
            if(developer.value){
PR_PrintErrorWithStackTrace("PR_GetString: Invalid string offset %d", num);
            }
            return qcvm->strings; // from QSS and vkquake
	}
}

static s32 PR_AllocStringSlot()
{
	ptrdiff_t i;
	if(qcvm->firstfreeknownstring){
		i = qcvm->firstfreeknownstring - qcvm->knownstrings;
		if(i < 0 || i >= qcvm->maxknownstrings)
			Sys_Error(
"PR_AllocStringSlot failed: invalid free list index %" SDL_PRIs64 "/%i\n",
(s64)i, qcvm->maxknownstrings);
		qcvm->firstfreeknownstring = 
			(const c8**)*qcvm->firstfreeknownstring;
	}else{
		i = qcvm->numknownstrings++;
		if(i >= qcvm->maxknownstrings){
			qcvm->maxknownstrings += 256;
		Con_DPrintf("PR_AllocStringSlot: realloc'ing for %d slots\n",
				qcvm->maxknownstrings);
			qcvm->knownstrings = (const c8**)Z_Realloc(
					(void*)qcvm->knownstrings,
					qcvm->maxknownstrings * sizeof(c8 *));
		}
	}
	return(s32)i;
}

s32 PR_SetEngineString(const c8 *s)
{
	if(!s)
		return 0;
	if(s >= qcvm->strings && s <= qcvm->strings + qcvm->stringssize - 2)
		return(s32)(s - qcvm->strings);
	s32 i = 0;
	for(; i < qcvm->numknownstrings; i++){
		if(qcvm->knownstrings[i] == s)
			return -1 - i;
	}
	i = PR_AllocStringSlot(); // new unknown engine string
	qcvm->knownstrings[i] = s;
	return -1 - i;
}

s32 PR_AllocString(s32 size, c8 **ptr)
{
	if(!size)
		return 0;
	s32 i = PR_AllocStringSlot();
	qcvm->knownstrings[i] = (c8*)Hunk_AllocName(size, "string");
	if(ptr)
		*ptr = (c8*) qcvm->knownstrings[i];
	return -1 - i;
}
