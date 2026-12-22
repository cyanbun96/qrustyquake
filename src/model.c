// Copyright(C) 1996-1997 Id Software, Inc. GPLv3 See LICENSE for details.
// Copyright(C) 2002-2009 John Fitzgibbons and others
// Copyright(C) 2010-2014 QuakeSpasm developers
// models are the only shared resource between a client and server running
// on the same machine.
#include "quakedef.h"

typedef struct {
	s32 fileofs, filelen;
} lump_t;
typedef struct {
	s32 version;
	lump_t lumps[15];
} dheader_t;
typedef struct {
	s32 nummiptex;
	s32 dataofs[4]; // [nummiptex]
} dmiptexlump_t;
typedef struct miptex_s {
	c8 name[16];
	unsigned width, height;
	unsigned offsets[MIPLEVELS]; // four mip maps stored
} miptex_t;
typedef struct {
	c8 name[16];
	unsigned width, height;
	unsigned shift; // Q64 texture scale
	unsigned offsets[MIPLEVELS]; // only the first mip is stored
} miptex64_t;
typedef struct {
	f32 point[3];
} dvertex_t;
typedef struct {
	f32 normal[3];
	f32 dist;
	s32 type; // PLANE_X - PLANE_ANYZ ?remove? trivial to regenerate
} dplane_t;
typedef struct {
	s32 planenum;
	s16 children[2]; // negative numbers are -(leafs+1), not nodes
	s16 mins[3]; // for sphere culling
	s16 maxs[3];
	u16 firstface;
	u16 numfaces; // counting both sides
} dnode_t;
typedef struct {
	s32 planenum;
	s32 children[2]; // negative numbers are -(leafs+1), not nodes
	s16 mins[3]; // for sphere culling
	s16 maxs[3];
	u32 firstface;
	u32 numfaces; // counting both sides
} dl1node_t;
typedef struct {
	s32 planenum;
	s32 children[2]; // negative numbers are -(leafs+1), not nodes
	f32 mins[3]; // for sphere culling
	f32 maxs[3];
	u32 firstface;
	u32 numfaces; // counting both sides
} dl2node_t;
typedef struct { // note that edge 0 is never used, because negative edge nums
		 // are used for counterclockwise use of the edge in a face
	u16 v[2]; // vertex numbers
} dedge_t;
typedef struct {
	u32 v[2]; // vertex numbers
} dledge_t;
typedef struct {
	s16 planenum;
	s16 side;
	s32 firstedge; // we must support > 64k edges
	s16 numedges;
	s16 texinfo;
	u8 styles[MAXLIGHTMAPS]; // lighting info
	s32 lightofs; // start of [numstyles*surfsize] samples
} dface_t;
typedef struct {
	s32 planenum;
	s32 side;
	s32 firstedge; // we must support > 64k edges
	s32 numedges;
	s32 texinfo;
	u8 styles[MAXLIGHTMAPS]; // lighting info
	s32 lightofs; // start of [numstyles*surfsize] samples
} dlface_t;
typedef struct { // leaf 0 is the generic CONTENTS_SOLID leaf, used for all...
	s32 contents; // ...solid areas, all other leafs need visibility info
	s32 visofs; // -1 = no visibility info
	s16 mins[3]; // for frustum culling
	s16 maxs[3];
	u16 firstmarksurface;
	u16 nummarksurfaces;
	u8 ambient_level[NUM_AMBIENTS];
} dleaf_t;
typedef struct {
	s32 contents;
	s32 visofs; // -1 = no visibility info
	s16 mins[3]; // for frustum culling
	s16 maxs[3];
	u32 firstmarksurface;
	u32 nummarksurfaces;
	u8 ambient_level[NUM_AMBIENTS];
} dl1leaf_t;
typedef struct {
	s32 contents;
	s32 visofs; // -1 = no visibility info
	f32 mins[3]; // for frustum culling
	f32 maxs[3];
	u32 firstmarksurface;
	u32 nummarksurfaces;
	u8 ambient_level[NUM_AMBIENTS];
} dl2leaf_t;
typedef struct dtriangle_s {
	s32 facesfront;
	s32 vertindex[3];
} dtriangle_t;
typedef struct {
	trivertx_t bboxmin; // lightnormal isn't used
	trivertx_t bboxmax; // lightnormal isn't used
	c8 name[16]; // frame name from grabbing
} daliasframe_t;
typedef struct {
	s32 numframes;
	trivertx_t bboxmin; // lightnormal isn't used
	trivertx_t bboxmax; // lightnormal isn't used
} daliasgroup_t;
typedef struct { s32 numskins; } daliasskingroup_t;
typedef struct { f32 interval; } daliasinterval_t;
typedef struct { f32 interval; } daliasskininterval_t;
typedef struct { aliasframetype_t type; } daliasframetype_t;
typedef struct { aliasskintype_t type; } daliasskintype_t;
typedef struct {
	s32 ident;
	s32 version;
	s32 type;
	f32 boundingradius;
	s32 width;
	s32 height;
	s32 numframes;
	f32 beamlength;
	synctype_t synctype;
} dsprite_t;
typedef struct {
	s32 origin[2];
	s32 width;
	s32 height;
} dspriteframe_t;
typedef struct {
	s32 planenum;
	s16 children[2]; // negative numbers are contents
} dsclipnode_t;
typedef struct {
	s32 planenum;
	s32 children[2]; // negative numbers are contents
} dlclipnode_t;
typedef struct { s32 numframes; } dspritegroup_t;
typedef struct { f32 interval; } dspriteinterval_t;
typedef struct { spriteframetype_t type; } dspriteframetype_t;
typedef struct vispatch_s { // External VIS file support
	c8 mapname[32];
	s32 filelen; // length of data after header (VIS+Leafs)
} vispatch_t;
static aliashdr_t *pheader;
// pose is a single set of vertexes. frame may be an animating sequence of poses
static trivertx_t *poseverts[MAXALIASFRAMES];
static s32 poseofs[MAXALIASFRAMES]; // where each pose's verts end up
static s32 posenum;
static model_t* loadmodel;
static c8 loadname[32]; // for hunk tags
static u8 *mod_base;
static u8 *mod_end; // one past the last byte of the file being loaded
static u8 *mod_lumpbuf; // aligned copy of the lump being loaded, if needed
static s32 mod_lumpsize;
static void Mod_LoadSpriteModel(model_t *mod, void *buffer);
static void Mod_LoadBrushModel(model_t *mod, void *buffer);
static void Mod_LoadAliasModel(model_t *mod, void *buffer);
static model_t *Mod_LoadModel(model_t *mod, bool crash);
static void Mod_Print();
static model_t mod_known[MAX_MOD_KNOWN];
static s32 mod_numknown;

void Mod_Init()
{
	Cvar_RegisterVariable(&external_vis);
	Cvar_RegisterVariable(&external_ents);
	Cmd_AddCommand("mcache", Mod_Print);
	r_notexture_mip = Hunk_AllocName(sizeof(texture_t), "r_notexture_mip");
	strcpy(r_notexture_mip->name, "notexture");
	r_notexture_mip->height = r_notexture_mip->width = 32;
	//non-lightmapped surfs without a texture
	static texture_t *r_notexture_mip2;
	r_notexture_mip2 = Hunk_AllocName(sizeof(texture_t),"r_notexture_mip2");
	strcpy(r_notexture_mip2->name, "notexture2");
	r_notexture_mip2->height = r_notexture_mip2->width = 32;
}

void *Mod_Extradata(model_t *mod)
{ // Caches the data if needed
	void *r = Cache_Check(&mod->cache);
	if(r) return r;
	Mod_LoadModel(mod, 1);
	if(!mod->cache.data) Sys_Error("Mod_Extradata: caching failed");
	return mod->cache.data;
}

mleaf_t *Mod_PointInLeaf(vec3_t p, model_t *model)
{
	if(!model || !model->nodes) Sys_Error("Mod_PointInLeaf: bad model");
	mnode_t *node = model->nodes;
	while(1){
		if(node->contents < 0) return(mleaf_t *)node;
		mplane_t *plane = node->plane;
		f32 d = DotProduct(p,plane->normal) - plane->dist;
		node = node->children[d > 0 ? 0 : 1];
	}
	return NULL; // never reached
}

static u8 *Mod_DecompressVis(u8 *in, model_t *model)
{
	s32 row = (model->numleafs+7)>>3;
	static u8 *mod_decompressed;
	static s32 mod_decompressed_capacity;
	if(mod_decompressed == NULL || row > mod_decompressed_capacity){
		mod_decompressed_capacity = row;
		mod_decompressed = (u8 *) realloc(mod_decompressed,
				mod_decompressed_capacity);
		if(!mod_decompressed)
		    Sys_Error("Mod_DecompressVis: realloc() failed on %d bytes",
				    mod_decompressed_capacity);
	}
	u8 *out = mod_decompressed;
	u8 *outend = mod_decompressed + row;
	if(!in){ // no vis info, so make all visible
		while(row){
			*out++ = 0xff;
			row--;
		}
		return mod_decompressed;
	} do{
		if(*in){
			*out++ = *in++;
			continue;
		}
		s32 c = in[1];
		in += 2;
	// now that we're dynamically allocating pvs buffers, we have to be more
	// careful to avoid heap overflows with buggy maps.
		if(c > row - (out - mod_decompressed))
			c = row - (out - mod_decompressed);
		while(c){
			if(out == outend){
				if(!model->viswarn){
					model->viswarn = 1;
     printf("Mod_DecompressVis: output overrun on model \"%s\"\n", model->name);
				}
				return mod_decompressed;
			}
			*out++ = 0;
			c--;
		}
	}while(out - mod_decompressed < row);
	return mod_decompressed;
}

u8 *Mod_LeafPVS(mleaf_t *leaf, model_t *model)
{
	if(leaf == model->leafs) return Mod_NoVisPVS(model);
	return Mod_DecompressVis(leaf->compressed_vis, model);
}


u8 *Mod_NoVisPVS(model_t *model)
{
	s32 pvsbytes = (model->numleafs+7)>>3;
	static u8 *mod_novis;
	static s32 mod_novis_capacity;
	if(mod_novis == NULL || pvsbytes > mod_novis_capacity){
		mod_novis_capacity = pvsbytes;
		mod_novis = (u8 *) realloc(mod_novis, mod_novis_capacity);
		if(!mod_novis)
    Sys_Error("Mod_NoVisPVS: realloc() failed on %d bytes", mod_novis_capacity);
		memset(mod_novis, 0xff, mod_novis_capacity);
	}
	return mod_novis;
}

void Mod_ClearAll()
{
	s32 i = 0;
	model_t *mod = mod_known;
	for(; i < mod_numknown; i++, mod++){
		mod->needload = 2;
		if(mod->type == mod_sprite) mod->cache.data = NULL;
	}
	r_numskies = 0; // brush models register their skies when reloaded
}

void Mod_ResetAll()
{
	s32 i = 0;
	model_t *mod = mod_known;
	for(; i < mod_numknown; i++, mod++)
		memset(mod, 0, sizeof(model_t));
	mod_numknown = 0;
}

static model_t *Mod_FindName(const c8 *name)
{
	if(!name[0]) Sys_Error("Mod_FindName: NULL name");
	s32 i = 0; // search the currently loaded models
	model_t *mod = mod_known;
	for(; i<mod_numknown ; i++, mod++)
		if(!strcmp(mod->name, name)) break;
	if(i == mod_numknown){
		if(mod_numknown == MAX_MOD_KNOWN)
			Sys_Error("mod_numknown == MAX_MOD_KNOWN");
		SDL_strlcpy(mod->name, name, MAX_QPATH);
		mod->needload = 1;
		mod_numknown++;
	}
	return mod;
}

void Mod_TouchModel(const c8 *name)
{
	model_t *mod = Mod_FindName(name);
	if(!mod->needload == 0 && mod->type == mod_alias)
		Cache_Check(&mod->cache);
}


static model_t *Mod_LoadModel(model_t *mod, bool crash)
{ // Loads a model into the cache
	if(mod->type == mod_alias){
		if(Cache_Check(&mod->cache)){
			mod->needload = 0;
			return mod;
		}
	}
	else if(mod->needload == 0) return mod;
	// malloc so the file doesn't take hunk space from what's built of it
	u8 *buf = COM_LoadMallocFile(mod->name, &mod->path_id);
	if(!buf){
		if(crash) Host_Error("Mod_LoadModel: %s not found", mod->name);
		return NULL;
	}
	COM_FileBase(mod->name,loadname,sizeof(loadname));//allocate a new model
	loadmodel = mod;
	mod_base = buf;
	mod_end = buf + com_filesize;
	mod->needload = 0; // fill it in, call the apropriate loader
	s32 mod_type = (buf[0] | (buf[1]<<8) | (buf[2]<<16) | (buf[3]<<24));
	switch(mod_type){
		case (('O'<<24)+('P'<<16)+('D'<<8)+'I'):
			Mod_LoadAliasModel(mod, buf); break;
		case (('P'<<24)+('S'<<16)+('D'<<8)+'I'):
			Mod_LoadSpriteModel(mod, buf); break;
		default: Mod_LoadBrushModel(mod, buf); break;
	}
	free(buf);
	return mod;
}

model_t *Mod_ForName(const c8 *name, bool crash)
{ // Loads in a model for the given name
	model_t *mod = Mod_FindName(name);
	return Mod_LoadModel(mod, crash);
}

static u8 palette_search(u8 r, u8 g, u8 b)
{ // qremip by erysdren (it/its), originally cc0 or public domain
	s32 pen, dist = 9999999;
	for(s32 i = 256 - 32; i--;){ // CyanBun96: don't check fullbrights
		s32 rr = host_basepal[i * 3] - r;
		s32 gg = host_basepal[i * 3 + 1] - g;
		s32 bb = host_basepal[i * 3 + 2] - b;
		s32 rank = rr*rr + gg*gg + bb*bb;
		if(rank < dist){
			pen = i;
			dist = rank;
		}
	}
	return pen;
}

static u8 blend4_u8(f32 alpha, f32 beta, u8 a, u8 b, u8 c, u8 d)
{ // qremip by erysdren (it/its), originally cc0 or public domain
	u8 *a_rgb, *b_rgb, *c_rgb, *d_rgb;
	s32 result[3];
	a_rgb = &host_basepal[a * 3];
	b_rgb = &host_basepal[b * 3];
	c_rgb = &host_basepal[c * 3];
	d_rgb = &host_basepal[d * 3];
	for(s32 i = 0; i < 3; i++){
		result[i] = (1.0 - alpha) * (1.0 - beta) * a_rgb[i] +
				    alpha * (1.0 - beta) * b_rgb[i] +
				    (1.0 - alpha) * beta * c_rgb[i] +
					    alpha * beta * d_rgb[i];
	}
	return palette_search(result[0], result[1], result[2]);
}

static void bilinear_u8(u8 *in, u8 *out, s32 w, s32 h, s32 new_w, s32 new_h)
{ // qremip by erysdren (it/its), originally cc0 or public domain
	if(cls.state == ca_dedicated)
		return; // never drawn, and there's no palette to blend in
	f32 xscale = (f32)w / (f32)new_w; // get x and y scale
	f32 yscale = (f32)h / (f32)new_h;
	for(s32 y = 0; y < new_h; y++){ // loop over all pixels in the new mip
	for(s32 x = 0; x < new_w; x++){
		f32 src_x = (f32)x * xscale; // get weights
		f32 src_y = (f32)y * yscale;
		s32 xlow = (s32)src_x; // get high and low pixels
		s32 ylow = (s32)src_y;
		s32 xhigh = (xlow + 1 < w) ? xlow + 1 : w - 1;
		s32 yhigh = (ylow + 1 < h) ? ylow + 1 : h - 1;
		u8 a = in[ylow * w + xlow]; // high and low pixels values
		u8 b = in[ylow * w + xhigh];
		u8 c = in[yhigh * w + xlow];
		u8 d = in[yhigh * w + xhigh];
		if(a==0xFF || b==0xFF || c==0xFF || d==0xFF){
			out[y * new_w + x] = 0xFF; // don't blend transparents
		}else if(a>=0xE0 || b>=0xE0 || c>=0xE0 || d>=0xE0){
			out[y * new_w + x] = a; // don't blend fullbrights
		}else{ // blend color
			f32 alpha = src_x - (f32)xlow;
			f32 beta = src_y - (f32)ylow;
			out[y * new_w + x] = blend4_u8(alpha, beta, a, b, c, d);
		}
	}
	}
}

static void *Mod_LumpData(lump_t *l)
{ // some compilers don't pad lumps to 4 bytes, and loading an s32 or f32
  // from an odd address is undefined: ARMv7 vldr raises SIGBUS.
  // The copy lasts until the next call
	u8 *in = mod_base + l->fileofs;
	if(!((uintptr_t)in & 3) || !l->filelen)
		return in;
	if(mod_lumpsize < l->filelen){
		free(mod_lumpbuf);
		mod_lumpbuf = malloc(l->filelen);
		mod_lumpsize = mod_lumpbuf ? l->filelen : 0;
		if(!mod_lumpbuf)
			return in; // still works where the CPU allows it
	}
	memcpy(mod_lumpbuf, in, l->filelen);
	return mod_lumpbuf;
}

static s32 Mod_MiptexAvail(u8 *end, u8 *data, u32 ofs)
{ // how many bytes of pixels at ofs the lump really has (0 if none)
	if(ofs < sizeof(miptex_t) || ofs >= (u32)(end - data))
		return 0; // compilers write 0 when the texture is in a wad
	return end - (data + ofs);
}

static texture_t *Mod_LoadTextureQ64(u8 *end, miptex_t *mt, u8 *data,
		s32 shift)
{ // Q64 has no mips and stretches textures over 2*shift texels (Ironwail)
	bool sky = !SDL_strncasecmp(mt->name, "sky", 3);
	s32 srcw = mt->width, srch = mt->height;
	s32 f = shift > 0 && !sky ? 2 * shift : 1;
	s32 w = srcw * f, h = srch * f;
	if(sky){ w = srcw * 2; h = srch / 2; } // front on top -> left
	s32 pixels = w * h / 64 * 85;
	texture_t *tx = Hunk_AllocName(sizeof(texture_t) + pixels, loadname);
	memcpy(tx->name, mt->name, sizeof(tx->name));
	tx->width = w;
	tx->height = h;
	tx->offsets[0] = sizeof(texture_t);
	for(s32 j = 1; j < MIPLEVELS; j++)
		tx->offsets[j] = tx->offsets[j-1] + (w>>(j-1)) * (h>>(j-1));
	u8 *dst = (u8 *)tx + tx->offsets[0];
	u8 *src = data + mt->offsets[0];
	if(Mod_MiptexAvail(end, data, mt->offsets[0]) < srcw * srch){
		Con_DPrintf("Texture %.16s has no pixels\n", mt->name);
		memset(dst, 0, pixels);
	}else if(sky) for(s32 y = 0; y < h; y++)
		for(s32 x = 0; x < srcw; x++){
			dst[y * w + x] = src[y * srcw + x];
			dst[y * w + srcw + x] = src[(y + h) * srcw + x];
		}
	else for(s32 y = 0; y < h; y++)
		for(s32 x = 0; x < w; x++)
			dst[y * w + x] = src[y / f * srcw + x / f];
	if(sky){ // the front layer is blended over the back, not masked
		R_InitSky(tx);
		r_skies[R_SkyIndexForTexture(tx)].blend = 1;
		return tx;
	}
	for(s32 j = 1; j < MIPLEVELS; j++)
		bilinear_u8(dst, (u8 *)tx + tx->offsets[j], w, h, w>>j, h>>j);
	return tx;
}

static bool Mod_MiptexClobbered(u8 *tail)
{ // some wad tools stored lump sizes without the header, so textures
  // extracted from them end with the next lump's header instead of pixels
	miptex_t mt;
	memcpy(&mt, tail, sizeof(mt));
	u32 size = mt.width * mt.height;
	return mt.width && mt.height && mt.width <= 8192 &&
		mt.height <= 8192 && mt.offsets[0] == sizeof(miptex_t) &&
		mt.offsets[1] == mt.offsets[0] + size &&
		mt.offsets[2] == mt.offsets[1] + size / 4 &&
		mt.offsets[3] == mt.offsets[2] + size / 16;
}

static bool Mod_MipsNeedRebuild(const texture_t *tx, const bool *clobbered)
{ // r_rebuildmips 2: cutouts, fullbrights that only exist in the mips, and
  // mips left all black (zeroed) under a texture that isn't.
  // A texture with fullbrights of its own keeps its mips, unless they have
  // the transparent 0xFF: some compilers write mips of nothing else
	const u8 *base = (const u8 *)tx + tx->offsets[0];
	u8 bad = 0xE0; // lowest mip texel that isn't in base
	u8 lit = 0; // nonzero if base has a texel that isn't black
	for(u32 i = 0; i < tx->width * tx->height; i++){
		if(base[i] == 0xFF)
			return 1;
		if(base[i] >= 0xE0)
			bad = 0xFF;
		lit |= base[i];
	}
	for(s32 j = 1; j < MIPLEVELS; j++){
		if(clobbered[j]) // gets rebuilt regardless
			continue;
		const u8 *mip = (const u8 *)tx + tx->offsets[j];
		u32 size = (tx->width >> j) * (tx->height >> j);
		u8 miplit = 0;
		for(u32 i = 0; i < size; i++){
			if(mip[i] >= bad)
				return 1;
			miplit |= mip[i];
		}
		if(lit && !miplit)
			return 1;
	}
	return 0;
}

void Mod_LoadTextures(lump_t *l)
{
	texture_t *anims[10];
	texture_t *altanims[10];
	if(!l->filelen){
		loadmodel->textures = NULL;
		return;
	}
	dmiptexlump_t *m = Mod_LumpData(l);
	u8 *end = (u8 *)m + l->filelen;
	s32 count = l->filelen < 4 ? -1 : m->nummiptex;
	if(count < 0 || count > (l->filelen - 4) / 4){
		Con_Printf("Mod_LoadTextures: bad texture count in %s\n",
				loadmodel->name);
		count = l->filelen < 4 ? 0 : (l->filelen - 4) / 4;
	}
	loadmodel->numtextures = count;
	loadmodel->textures = Hunk_AllocName(count *
			sizeof(*loadmodel->textures), loadname);
	for(s32 i = 0; i < count; i++){
		if(m->dataofs[i] == -1) continue;
		bool q64 = loadmodel->bspversion == BSPVERSION_QUAKE64;
		if(m->dataofs[i] < 0 || (u32)m->dataofs[i] > l->filelen -
				(q64 ? sizeof(miptex64_t) : sizeof(miptex_t))){
			Con_Printf("Texture %d is outside the lump in %s\n",
					i, loadmodel->name);
			continue;
		}
		// compilers don't always align miptexes inside the lump
		u8 *data = (u8 *)m + m->dataofs[i]; // offsets count from here
		miptex_t mt;
		s32 shift = 0;
		if(q64){ // drop the shift, so the rest reads a plain miptex_t
			miptex64_t mt64;
			memcpy(&mt64, data, sizeof(mt64));
			memcpy(&mt, &mt64, offsetof(miptex64_t, shift));
			shift = mt64.shift;
			data += 4; // the pixels follow the larger header
			for(s32 j = 0; j < MIPLEVELS; j++)
				mt.offsets[j] = mt64.offsets[j] ?
					mt64.offsets[j] - 4 : 0;
		}else memcpy(&mt, data, sizeof(mt));
		if(!mt.width || !mt.height || mt.width > 8192 ||
				mt.height > 8192){
			Con_Printf("Texture %.16s has bad size %ux%u\n",
					mt.name, mt.width, mt.height);
			continue;
		}
		if(q64 && mt.name[0] != '*' && !((mt.width|mt.height) & 7)){
			loadmodel->textures[i] =
				Mod_LoadTextureQ64(end, &mt, data, shift);
			continue;
		}
		if((mt.width & 7) || (mt.height & 7)){
			Con_Printf("Texture %s is not 8 aligned\n", mt.name);
			s32 srcw = mt.width;
			s32 srch = mt.height;
			s32 w = srcw;
			s32 h = srch;
			w = (w + 15) & ~15;
			h = (h + 15) & ~15;
			s32 maxdim = (w > h) ? w : h;
			s32 target = 1;
			while(target < maxdim){
				target <<= 1;
				if(target >= maxdim) break;
			}
			if(target > 512) target = 512;
			s32 scale = target / ((srcw > srch) ? srcw : srch);
			if(scale < 1) scale = 1;
			w = srcw * scale;
			h = srch * scale;
			w = (w + 15) & ~15;
			h = (h + 15) & ~15;
			s32 mip0 = w * h;
			s32 mip1 = (w >> 1) * (h >> 1);
			s32 mip2 = (w >> 2) * (h >> 2);
			s32 mip3 = (w >> 3) * (h >> 3);
			s32 pixels = mip0 + mip1 + mip2 + mip3;
			texture_t *tx = Hunk_AllocName(
					sizeof(texture_t) + pixels, loadname);
			loadmodel->textures[i] = tx;
			memcpy(tx->name, mt.name, sizeof(tx->name));
			tx->width = w;
			tx->height = h;
			tx->offsets[0] = sizeof(texture_t);
			tx->offsets[1] = tx->offsets[0] + mip0;
			tx->offsets[2] = tx->offsets[1] + mip1;
			tx->offsets[3] = tx->offsets[2] + mip2;
			u8 *dst = (u8*)tx + tx->offsets[0];
			if(Mod_MiptexAvail(end, data, mt.offsets[0])
					< srcw * srch){
				Con_DPrintf("Texture %.16s has no pixels\n",
						mt.name);
				memset(dst, 0, pixels);
				continue;
			}
			u8 *src = data + mt.offsets[0];
			for(s32 y = 0; y < h; y++){
				s32 sy = y * srch / h;
				for(s32 x = 0; x < w; x++){
					s32 sx = x * srcw / w;
					dst[y * w + x] = src[sy * srcw + sx];
				}
			}
			for(s32 level = 1; level < MIPLEVELS; level++){
				u8 *prev = (u8*)tx + tx->offsets[level - 1];
				u8 *mip  = (u8*)tx + tx->offsets[level];
				s32 pw = (level == 1) ? w : (w >> (level - 1));
				s32 ph = (level == 1) ? h : (h >> (level - 1));
				s32 mw = pw / 2;
				s32 mh = ph / 2;
				if(mw < 1) mw = 1;
				if(mh < 1) mh = 1;
				for(s32 y = 0; y < mh; y++){
					for(s32 x = 0; x < mw; x++){
						mip[y * mw + x] =
						  prev[(y * 2) * pw + (x * 2)];
					}
				}
			}
			if(!strncmp(mt.name, "sky", 3))
				R_InitSky(tx);
			continue;
		}else if(((mt.width & 8) || (mt.height & 8)) && !q64)
			Con_Printf("Texture %s is not 16 aligned\n", mt.name);
		bool is_water = (mt.name[0] == '*');
		//CyanBun96: turbulent rendering code only supports 64x64
		//textures, and i'm NOT trying to rewrite it to support more.
		if(is_water && (mt.width != 64 || mt.height != 64)){
			u8 *src = data + mt.offsets[0];
			u8 resized[64 * 64];
			//simple nearest-neighbor downscale
			if(Mod_MiptexAvail(end, data, mt.offsets[0])
					< (s32)(mt.width * mt.height))
				memset(resized, 0, sizeof(resized));
			else for(s32 y = 0; y < 64; y++){
				s32 src_y = y * mt.height / 64;
				for(s32 x = 0; x < 64; x++){
					s32 src_x = x * mt.width / 64;
					resized[y * 64 + x] =
						src[src_y * mt.width + src_x];
				}
			}
			s32 pixels = 64 * 64 + 32 * 32 + 16 * 16 + 8 * 8;
			texture_t *tx = Hunk_AllocName(sizeof(texture_t)+pixels,
							loadname);
			loadmodel->textures[i] = tx;
			memcpy(tx->name, mt.name, sizeof(tx->name));
			tx->width = 64;
			tx->height = 64;
			tx->offsets[0] = sizeof(texture_t);//mips are not used
			tx->offsets[1] = sizeof(texture_t);//for water
			tx->offsets[2] = sizeof(texture_t);
			tx->offsets[3] = sizeof(texture_t);
			memcpy((u8*)tx + tx->offsets[0], resized, 64 * 64);
			continue;
		}
		s32 pixels = mt.width * mt.height / 64 * 85;
		texture_t *tx=Hunk_AllocName(sizeof(texture_t)+pixels,loadname);
		loadmodel->textures[i] = tx;
		memcpy(tx->name, mt.name, sizeof(tx->name));
		tx->width = mt.width;
		tx->height = mt.height;
		// the pixels immediately follow the structures, unless the
		// compiler left them out or the lump got cut short
		s32 avail = mt.offsets[0] ?
			Mod_MiptexAvail(end, data, sizeof(miptex_t)) : 0;
		if(avail < pixels){
			Con_DPrintf("Texture %.16s is missing %d bytes\n",
					mt.name, pixels - avail);
			memset((u8 *)(tx + 1) + avail, 0, pixels - avail);
		}
		memcpy(tx + 1, data + sizeof(miptex_t),
				avail < pixels ? avail : pixels);
		s32 mipofs = 0;
		for(s32 j = 0; j < MIPLEVELS; j++){
			u32 ofs = mt.offsets[j] - sizeof(miptex_t);
			u32 size = (mt.width >> j) * (mt.height >> j);
			if(mt.offsets[j] < sizeof(miptex_t) ||
					ofs + size > (u32)pixels)
				ofs = mipofs; // where a compiler would put it
			tx->offsets[j] = ofs + sizeof(texture_t);
			mipofs += size;
		}
		if(!SDL_strncasecmp(mt.name, "sky", 3))
			R_InitSky(tx);
		u8 *base = (u8 *)tx + (s32)(tx->offsets[0]);
		bool rebuild[MIPLEVELS] = {0};
		s32 bad = pixels - sizeof(miptex_t);
		if(bad >= (s32)sizeof(miptex_t) &&
				Mod_MiptexClobbered((u8 *)(tx + 1) + bad)){
			Con_DPrintf("Texture %.16s has clobbered mips\n",
					mt.name);
			for(s32 j = 1; j < MIPLEVELS; j++){
				s32 ofs = tx->offsets[j] - sizeof(texture_t);
				s32 size = (tx->width>>j) * (tx->height>>j);
				rebuild[j] = ofs + size > bad;
			}
		}
		bool all = r_rebuildmips.value == 1 ||
			(r_rebuildmips.value == 2 &&
			 Mod_MipsNeedRebuild(tx, rebuild));
		for(s32 j = 1; j < MIPLEVELS; j++)
			if(all || rebuild[j])
				bilinear_u8(base, (u8 *)tx + tx->offsets[j],
					tx->width, tx->height,
					tx->width >> j, tx->height >> j);
	}
	for(s32 i = 0; i < count; i++){ // sequence the animations
		texture_t *tx = loadmodel->textures[i];
		if(!tx || tx->name[0] != '+') continue;
		if(tx->anim_next) continue; // allready sequenced
		// find the number of frames in the animation
		memset(anims, 0, sizeof(anims));
		memset(altanims, 0, sizeof(altanims));
		s32 max = tx->name[1];
		s32 altmax = 0;
		if(max >= 'a' && max <= 'z')
			max -= 'a' - 'A';
		if(max >= '0' && max <= '9'){
			max -= '0';
			altmax = 0;
			anims[max] = tx;
			max++;
		}else if(max >= 'A' && max <= 'J'){
			altmax = max - 'A';
			max = 0;
			altanims[altmax] = tx;
			altmax++;
		}else Sys_Error("Bad animating texture %s", tx->name);
		for(s32 j = i + 1; j < count; j++){
			texture_t *tx2 = loadmodel->textures[j];
			if(!tx2 || tx2->name[0] != '+') continue;
			if(strcmp(tx2->name + 2, tx->name + 2)) continue;
			s32 num = tx2->name[1];
			if(num >= 'a' && num <= 'z')
				num -= 'a' - 'A';
			if(num >= '0' && num <= '9'){
				num -= '0';
				anims[num] = tx2;
				if(num + 1 > max)
					max = num + 1;
			}else if(num >= 'A' && num <= 'J'){
				num = num - 'A';
				altanims[num] = tx2;
				if(num + 1 > altmax)
					altmax = num + 1;
			}else
				Sys_Error("Bad animating texture %s", tx->name);
		}
		if(loadmodel->bspversion == BSPVERSION_QUAKE64){
			s32 j = 0; // Q64 has gaps, treat as a normal texture
			while(j < max && anims[j]) j++;
			if(j < max) continue;
		}
		for(s32 j = 0; j < max; j++){ // link them all together
			texture_t *tx2 = anims[j];
			if(!tx2)Sys_Error("Missing frame %i of %s", j,tx->name);
			tx2->anim_total = max * ANIM_CYCLE;
			tx2->anim_min = j * ANIM_CYCLE;
			tx2->anim_max = (j + 1) * ANIM_CYCLE;
			tx2->anim_next = anims[(j + 1) % max];
			if(altmax)
				tx2->alternate_anims = altanims[0];
		}
		for(s32 j = 0; j < altmax; j++){
			texture_t *tx2 = altanims[j];
			if(!tx2)Sys_Error("Missing frame %i of %s", j,tx->name);
			tx2->anim_total = altmax * ANIM_CYCLE;
			tx2->anim_min = j * ANIM_CYCLE;
			tx2->anim_max = (j + 1) * ANIM_CYCLE;
			tx2->anim_next = altanims[(j + 1) % altmax];
			if(max) tx2->alternate_anims = anims[0];
		}
	}
}

static void Mod_LoadLighting(lump_t *l)
{ // johnfitz -- replaced with lit support code via lordhavoc
	c8 litfilename[MAX_OSPATH];
	loadmodel->lightdata = NULL;
	loadmodel->haslit = 0;
	// LordHavoc: check for a .lit file
	SDL_strlcpy(litfilename, loadmodel->name, sizeof(litfilename));
	COM_StripExtension(litfilename, litfilename, sizeof(litfilename));
	SDL_strlcat(litfilename, ".lit", sizeof(litfilename));
	s32 mark = Hunk_LowMark();
	u32 path_id;
	u8 *data = COM_LoadHunkFile(litfilename, &path_id);
	if(data){
		// use lit file only from the same gamedir as the map
		// itself or from a searchpath with higher priority.
		if(path_id < loadmodel->path_id){
			Hunk_FreeToLowMark(mark);
		  Con_DPrintf("ignored %s from a gamedir with lower priority\n",
				litfilename);
		}
		else if(data[0]=='Q'&&data[1]=='L'&&data[2]=='I'&&data[3]=='T'){
			s32 i = (s32)(((s32 *)data)[1]);
			if(i == 1){
				if(8+l->filelen*3 == com_filesize){
					loadmodel->haslit = 1;
					printf("%s loaded\n", litfilename);
					loadmodel->lightdata = data + 8;
					return;
				}
				Hunk_FreeToLowMark(mark);
		Con_Printf("Outdated .lit file(%s should be %u bytes, not %u)\n"
				, litfilename, 8+l->filelen*3, com_filesize);
			}
			else{ Hunk_FreeToLowMark(mark);
			Con_Printf("Unknown .lit file version(%d)\n",i); }
		}else{ Hunk_FreeToLowMark(mark);
		Con_Printf("Corrupt .lit file(old version?), ignoring\n");}
	} // LordHavoc: no .lit found, expand the white lighting data to color
	if(!l->filelen) return;
	if(loadmodel->bspversion == BSPVERSION_QUAKE64){
		// RGB samples packed in 16 bits: RRRRR GGGGG BBBBBB
		loadmodel->lightdata = Hunk_AllocName(l->filelen / 2 * 3,
				litfilename);
		u8 *in = mod_base + l->fileofs;
		u8 *out = loadmodel->lightdata;
		for(s32 i = 0; i < l->filelen / 2; i++, in += 2){
			*out++ = in[0] & 0xf8;
			*out++ = ((in[0] & 0x07) << 5) + ((in[1] & 0xc0) >> 5);
			*out++ = (in[1] & 0x3f) << 2;
		}
		loadmodel->haslit = 1;
		return;
	}
	loadmodel->lightdata = (u8 *)Hunk_AllocName( l->filelen*3, litfilename);
	u8 *in = loadmodel->lightdata + l->filelen*2; // place the file at the
		// end, so it will not be overwritten until the very last write
	u8 *out = loadmodel->lightdata;
	memcpy(in, mod_base + l->fileofs, l->filelen);
	for(s32 i = 0; i < l->filelen; i++){
		u8 d = *in++;
		*out++ = d; *out++ = d; *out++ = d;
	}
}

static void Mod_LoadVisibility(lump_t *l)
{
	loadmodel->viswarn = 0;
	if(!l->filelen)
	{
		loadmodel->visdata = NULL;
		return;
	}
	loadmodel->visdata = (u8 *) Hunk_AllocName(l->filelen, loadname);
	memcpy(loadmodel->visdata, mod_base + l->fileofs, l->filelen);
}

static void Mod_LoadEdges(lump_t *l, s32 bsp2)
{
	s32 insize = bsp2 ? sizeof(dledge_t) : sizeof(dedge_t);
	if(l->filelen % insize)
	Sys_Error("MOD_LoadEdges: funny lump size in %s",loadmodel->name);
	s32 count = l->filelen / insize;
	void *in = Mod_LumpData(l);
	dledge_t *inl = in;
	dedge_t *ins = in;
	medge_t *out = (medge_t *)Hunk_AllocName((count + 13)
			* sizeof(*out), loadname);
	loadmodel->edges = out;
	loadmodel->numedges = count;
	for(s32 i = 0; i < count; i++, out++){
		out->v[0] = bsp2 ? inl[i].v[0] : ins[i].v[0];
		out->v[1] = bsp2 ? inl[i].v[1] : ins[i].v[1];
	}
}

static void Mod_LoadVertexes(lump_t *l)
{
	dvertex_t *in = Mod_LumpData(l);
	if(l->filelen % sizeof(*in))
	   Sys_Error("MOD_LoadVertexes: funny lump size in %s",loadmodel->name);
	s32 count = l->filelen / sizeof(*in);
	// Manoel Kasimier - skyboxes - extra for skybox 
	// Code taken from the ToChriS engine - Author: Vic
	mvertex_t *out = 
		(mvertex_t*)Hunk_AllocName((count+8)*sizeof(*out),loadname);
	loadmodel->vertexes = out;
	loadmodel->numvertexes = count;
	for(s32 i = 0; i < count; i++, in++, out++){
		out->position[0] = in->point[0];
		out->position[1] = in->point[1];
		out->position[2] = in->point[2];
	}
}

static void Mod_LoadEntities(lump_t *l)
{
	c8 basemapname[MAX_QPATH];
	c8 entfilename[MAX_QPATH+16];
	if(!external_ents.value) goto _load_embedded;
	s32 mark = Hunk_LowMark();
	u32 crc = 0;
	if(l->filelen > 0) crc = CRC_Block(mod_base+l->fileofs, l->filelen-1);
	SDL_strlcpy(basemapname, loadmodel->name, sizeof(basemapname));
	COM_StripExtension(basemapname, basemapname, sizeof(basemapname));
	snprintf(entfilename,sizeof(entfilename),"%s@%04x.ent",basemapname,crc);
	u32 path_id;
	c8 *ents = (c8*)COM_LoadHunkFile(entfilename, &path_id);
	if(!ents){
		snprintf(entfilename,sizeof(entfilename),"%s.ent", basemapname);
		ents = (c8*)COM_LoadHunkFile(entfilename, &path_id);
	}
	if(ents){
		// use ent file only from the same gamedir as the map
		// itself or from a searchpath with higher priority.
		if(path_id < loadmodel->path_id){
			Hunk_FreeToLowMark(mark);
    Con_DPrintf("ignored %s from a gamedir with lower priority\n", entfilename);
		}else{
			loadmodel->entities = ents;
		   Con_DPrintf("Loaded external entity file %s\n", entfilename);
			return;
		}
	}
_load_embedded:
	if(!l->filelen){
		loadmodel->entities = NULL;
		return;
	}
	loadmodel->entities = (c8 *) Hunk_AllocName( l->filelen, loadname);
	memcpy(loadmodel->entities, mod_base + l->fileofs, l->filelen);
}

static void Mod_LoadTexinfo(lump_t *l)
{
	texinfo_t *in = Mod_LumpData(l);
	if(l->filelen % sizeof(*in))
	   Sys_Error("MOD_LoadTexinfo: funny lump size in %s", loadmodel->name);
	s32 count = l->filelen / sizeof(*in);
	mtexinfo_t *out = Hunk_AllocName((count+6) * sizeof(*out), loadname);
	loadmodel->texinfo = out;
	loadmodel->numtexinfo = count;
	for(s32 i = 0; i < count; i++, in++, out++){
		for(s32 k = 0; k < 2; k++)
			for(s32 j = 0; j < 4; j++)
				out->vecs[k][j] = in->vecs[k][j];
		f32 len1 = VectorLength(out->vecs[0]);
		f32 len2 = VectorLength(out->vecs[1]);
		len1 = (len1 + len2) / 2;
		if(len1 < 0.32)      out->mipadjust = 4;
		else if(len1 < 0.49) out->mipadjust = 3;
		else if(len1 < 0.99) out->mipadjust = 2;
		else                 out->mipadjust = 1;
		s32 miptex = in->miptex;
		out->flags = in->flags;
		if(!loadmodel->textures){
			out->texture = r_notexture_mip; // checkerboard texture
			out->flags = TEX_MISSING; // it has no pixels
		}else{
			if(miptex < 0 || miptex >= loadmodel->numtextures)
				out->texture = NULL;
			else out->texture = loadmodel->textures[miptex];
			if(!out->texture){
				out->texture = r_notexture_mip; // tex not found
				out->flags = TEX_MISSING;
			}
		}
	}
}

static void CalcSurfaceExtents(msurface_t *s)
{ // Fills in s->texturemins[] and s->extents[]
	f32 mins[2], maxs[2], val;
	mvertex_t *v;
	s32 bmins[2], bmaxs[2];
	mins[0] = mins[1] = FLT_MAX;
	maxs[0] = maxs[1] = -FLT_MAX;
	mtexinfo_t *tex = s->texinfo;
	for(s32 i = 0; i < s->numedges; i++){
		s32 e = loadmodel->surfedges[s->firstedge+i];
		if(e >= 0) v = &loadmodel->vertexes[loadmodel->edges[e].v[0]];
		else v = &loadmodel->vertexes[loadmodel->edges[-e].v[1]];
		for(s32 j = 0; j < 2; j++){
		    // The following calculation is sensitive to floating-point
		    // precision. It needs to produce the same result that the
		    // light compiler does, because R_BuildLightMap uses surf->
		    // extents to know the width/height of a surface's lightmap,
		    // and incorrect rounding here manifests itself as patches
		    // of "corrupted" looking lightmaps.
		    // Most light compilers are win32 executables, so they use
		    // x87 floating point. This means the multiplies and adds
		    // are done at 80-bit precision, and the result is rounded
		    // down to 32-bits and stored in val.
		    // Adding the casts to f64 seems to be good enough to fix
		    // lighting glitches when Quakespasm is compiled as x86_64
		    // and using SSE2 floating-point. A potential trouble spot
		    // is the hallway at the beginning of mfxsp17. -- ericw
			val = ((f64)v->position[0] * (f64)tex->vecs[j][0]) +
				((f64)v->position[1] * (f64)tex->vecs[j][1]) +
				((f64)v->position[2] * (f64)tex->vecs[j][2]) +
				(f64)tex->vecs[j][3];
			if(val < mins[j]) mins[j] = val;
			if(val > maxs[j]) maxs[j] = val;
		}
	}
	for(s32 i = 0; i < 2; i++){
		bmins[i] = floor(mins[i]/16);
		bmaxs[i] = ceil(maxs[i]/16);
		s->texturemins[i] = bmins[i] * 16;
		s32 extent = (bmaxs[i] - bmins[i]) * 16;
		s->extents[i] = extent > 32767 ? 32767 : extent; // s16
		if(!(tex->flags & TEX_SPECIAL) && extent > 2000)
		Con_Printf("Bad surface extents %d (max 2000)\n", extent);
	}
}

static void Mod_FindLightPeaks(msurface_t *s, s32 len)
{ // brightest channel of each lightmap, bounds lerped lightstyle error
	s32 size = (s->extents[0] / 16 + 1) * (s->extents[1] / 16 + 1) * 3;
	u8 *lm = s->samples;
	for(s32 m = 0; m < MAXLIGHTMAPS; m++){
		u8 peak = lm && s->styles[m] != 255 ? 255 : 0;
		if(peak && len >= size){
			peak = 0;
			for(s32 i = 0; i < size; i++)
				peak = q_max(peak, lm[i]);
			lm += size;
			len -= size;
		}
		s->lightpeak[m] = peak;
	}
}

// A face whose plane has no normal (AD's maps/xgb/xgb_fm2.bsp and xgb_wp1.bsp
// gibs have one each, with the right dist and type) gets 1/z 0 everywhere and
// was drawn as a dark sliver behind everything. Its plane is rebuilt from its
// winding, which runs against the side it faces; GL ports draw it from the
// vertices anyway. It gets a plane of its own, the nodes keep theirs.
static void Mod_FixFacePlane(msurface_t *s)
{
	if(VectorLength(s->plane->normal) > 0.5f) return; // NaN gets rebuilt
	vec3_t n = {0, 0, 0};
	const f32 *v[2];
	for(s32 i = 0; i < s->numedges; i++){
		for(s32 k = 0; k < 2; k++){
			s32 e = loadmodel->surfedges[s->firstedge
				+ (i + k) % s->numedges];
			v[k] = loadmodel->vertexes[e >= 0 ? loadmodel->edges[e]
				.v[0] : loadmodel->edges[-e].v[1]].position;
		}
		n[0] += (v[0][1] - v[1][1]) * (v[0][2] + v[1][2]);
		n[1] += (v[0][2] - v[1][2]) * (v[0][0] + v[1][0]);
		n[2] += (v[0][0] - v[1][0]) * (v[0][1] + v[1][1]);
	}
	f32 len = VectorLength(n);
	if(!(len > 0)) return; // no area, nothing to draw either
	f32 scale = (s->flags & SURF_PLANEBACK ? 1 : -1) / len;
	mplane_t *p = Hunk_AllocName(sizeof(*p), loadname);
	p->signbits = 0;
	s32 big = 0; // the largest component, for PLANE_ANYX/Y/Z
	for(s32 j = 0; j < 3; j++){
		p->normal[j] = n[j] * scale;
		if(p->normal[j] < 0) p->signbits |= 1 << j;
		if(fabsf(p->normal[j]) > fabsf(p->normal[big])) big = j;
	}
	p->type = PLANE_ANYZ - 2 + big;
	for(s32 j = 0; j < 3; j++) // axial: the fast paths read p[type]
		if(p->normal[j] == 1) p->type = PLANE_X + j;
	p->dist = DotProduct(p->normal, v[1]);
	s->plane = p;
	Con_DPrintf("Mod_LoadFaces: rebuilt a face's plane in %s\n",
			loadmodel->name);
}

static void Mod_LoadFaces(lump_t *l, bool bsp2)
{
	dface_t *ins;
	dlface_t *inl;
	s32 i, count, lofs;
	s32 planenum, side, texinfon;
	if(bsp2){
		ins = NULL;
		inl = Mod_LumpData(l);
		if(l->filelen % sizeof(*inl))
	     Sys_Error("MOD_LoadBmodel: funny lump size in %s",loadmodel->name);
		count = l->filelen / sizeof(*inl);
	}else{
		ins = Mod_LumpData(l);
		inl = NULL;
		if(l->filelen % sizeof(*ins))
	     Sys_Error("MOD_LoadBmodel: funny lump size in %s",loadmodel->name);
		count = l->filelen / sizeof(*ins);
	}
	msurface_t *out = Hunk_AllocName((count+6)*sizeof(*out), loadname);
	// the lit or expanded data has 3 bytes for each byte of this lump
	s32 lightlen = ((dheader_t *)mod_base)->lumps[8].filelen;
	bool q64 = loadmodel->bspversion == BSPVERSION_QUAKE64;
	if(q64) lightlen /= 2; // Q64 samples are 16 bits
	if(count > 32767 && !bsp2)
	      Con_DPrintf("%i faces exceeds standard limit of 32767.\n", count);
	loadmodel->surfaces = out;
	loadmodel->numsurfaces = count;
	if(count && (!loadmodel->numplanes || !loadmodel->numtexinfo))
		Host_Error("Mod_LoadFaces: %s has faces but no planes or "
			"texinfo", loadmodel->name); // nothing to fall back on
	s32 badfaces = 0;
	for(s32 surfnum = 0; surfnum < count; surfnum++, out++){
		if(bsp2){
			out->firstedge = inl->firstedge;
			out->numedges = inl->numedges;
			planenum = inl->planenum;
			side = inl->side;
			texinfon = inl->texinfo;
			for(i=0 ; i<MAXLIGHTMAPS ; i++)
				out->styles[i] = inl->styles[i];
			lofs = inl->lightofs;
			inl++;
		}else{
			out->firstedge = ins->firstedge;
			out->numedges = ins->numedges;
			planenum = (u16)(ins->planenum); // can be past 32767
			side = ins->side;
			texinfon = (u16)(ins->texinfo);
			for(i=0 ; i<MAXLIGHTMAPS ; i++)
				out->styles[i] = ins->styles[i];
			lofs = ins->lightofs;
			ins++;
		}
		// other engines just read past the arrays and load the map
		// anyway, so do the same, minus the garbage
		if(planenum < 0 || planenum >= loadmodel->numplanes ||
			texinfon < 0 || texinfon >= loadmodel->numtexinfo){
			if(!badfaces++) Con_Printf("Mod_LoadFaces: face %d of"
				" %s has a bad plane (%d) or texinfo (%d)\n",
				surfnum, loadmodel->name, planenum, texinfon);
			if(planenum < 0 || planenum >= loadmodel->numplanes)
				planenum = 0;
			if(texinfon < 0 || texinfon >= loadmodel->numtexinfo)
				texinfon = 0;
		}
		if(out->firstedge < 0 || out->numedges < 0 || out->firstedge >
				loadmodel->numsurfedges - out->numedges)
			Host_Error("Mod_LoadFaces: face %d of %s has bad"
				" edges", surfnum, loadmodel->name);
		if(q64 && lofs != -1) lofs /= 2;
		if(lofs < -1 || lofs >= lightlen){
			Con_DPrintf("Mod_LoadFaces: face %d has a bad"
				" lightofs\n", surfnum);
			lofs = -1;
		}
		out->flags = 0;
		if(out->numedges < 3)
		  printf("surfnum %d: bad numedges %d\n",surfnum,out->numedges);
		if(side) out->flags |= SURF_PLANEBACK;
		out->plane = loadmodel->planes + planenum;
		out->texinfo = loadmodel->texinfo + texinfon;
		Mod_FixFacePlane(out);
		CalcSurfaceExtents(out);
		if(lofs == -1) out->samples = NULL; // lighting info
		else out->samples = loadmodel->lightdata + (lofs * 3);
		Mod_FindLightPeaks(out, (lightlen - lofs) * 3);
		if((out->extents[0] > 2000 || out->extents[1] > 2000) &&
				!(out->texinfo->flags & TEX_SPECIAL)){
Con_DPrintf("Unreasonably big surfaces not supported, drawn as solid black\n");
			out->flags |= SURF_NOTEXTURE;
			out->samples = NULL; // too big for blocklights
		}
		if(!SDL_strncasecmp(out->texinfo->texture->name,"sky",3))
			out->flags |= (SURF_DRAWSKY | SURF_DRAWTILED);
		else if(out->texinfo->texture->name[0] == '*' ||
			out->texinfo->texture->name[0] == '!'){ // warp surface
			out->flags |= SURF_DRAWTURB;
			if(out->texinfo->flags & TEX_SPECIAL)
				out->flags |= SURF_DRAWTILED;
			else if(out->samples && !loadmodel->haslitwater){
				Con_DPrintf("Map has lit water\n");
				loadmodel->haslitwater = 1;
			} // detect special liquid types
			if(!strncmp(out->texinfo->texture->name, "*lava", 5))
				out->flags |= SURF_DRAWLAVA;
		       else if(!strncmp(out->texinfo->texture->name,"*slime",6))
				out->flags |= SURF_DRAWSLIME;
			else if(!strncmp(out->texinfo->texture->name,"*tele",5))
				out->flags |= SURF_DRAWTELE;
			else out->flags |= SURF_DRAWWATER;
		}else if(out->texinfo->texture->name[0] == '{'){//ericw--fence
			out->flags |= SURF_DRAWCUTOUT;
		}else if(out->texinfo->flags & TEX_MISSING){// missing from bsp
			if(out->samples)out->flags|=SURF_NOTEXTURE;//lightmapped
			else out->flags|=(SURF_NOTEXTURE|SURF_DRAWTILED);//not.
		}
	}
	if(badfaces > 1)
		Con_Printf("Mod_LoadFaces: %d bad faces in %s in total\n",
				badfaces, loadmodel->name);

}

// Cleans up map descriptions:
// - removes colors
// - replaces newlines with spaces
// - replaces consecutive spaces with single one
// - removes leading/trailing spaces
// Returns dst string length (excluding NUL terminator)
size_t Mod_SanitizeMapDescription(c8 *dst, size_t dstsize, const c8 *src)
{
	s32 srcpos, dstpos;
	if(!dstsize) return 0;
	for(srcpos=dstpos=0; src[srcpos] && (size_t)dstpos+1<dstsize; srcpos++){
		c8 c = src[srcpos] & 0x7f; // remove color
		if(c == '\n' || c == '\r') // replace newlines with spaces
			c = ' ';
		else if(c == '\\' && src[srcpos + 1] == 'n'){
			// replace '\\' followed by 'n' with space
			c = ' ';
			srcpos++;
		}
	    // remove leading spaces, replace consecutive spaces with single one
		if(c != ' ' || (dstpos > 0 && dst[dstpos - 1] != c))
			dst[dstpos++] = c;
	}
	// remove trailing space, if any
	if(dstpos > 0 && dst[dstpos - 1] == ' ')
		--dstpos;
	dst[dstpos] = '\0';
	return dstpos;
}

// Opens a map and reads its header, leaving the file just after it.
// Returns NULL if that isn't a BSP with a sane entity lump
static FILE *Mod_OpenMap(const c8 *map, dheader_t *header)
{
	c8 path[MAX_QPATH];
	FILE *f;
	if((size_t)snprintf(path,sizeof(path),"maps/%s.bsp",map)>=sizeof(path))
		return NULL;
	s32 filesize = COM_FOpenFile(path, &f, NULL);
	if(filesize <= (s32)sizeof(*header)){
		if(filesize != -1)
			fclose(f);
		return NULL;
	}
	if(fread(header, sizeof(*header), 1, f) != 1){
		fclose(f);
		return NULL;
	}
	lump_t *entlump = &header->lumps[0];
	if((header->version != BSPVERSION
	&& header->version != BSP2VERSION_2PSB
	&& header->version != BSP2VERSION_BSP2
	&& header->version != BSPVERSION_QUAKE64)
	|| entlump->filelen < 0 || entlump->filelen >= filesize
	|| entlump->fileofs < 0
	|| entlump->fileofs + entlump->filelen > filesize){
		fclose(f);
		return NULL;
	}
	return f;
}

// Parses the entity lump in the given map to find its worldspawn message
// Writes at most maxchars bytes to dest, including the NUL terminator
// Returns true if map is playable, false otherwise
bool Mod_LoadMapDescription(c8 *desc, size_t maxchars, const c8 *map)
{
	c8 buf[4 * 1024];
	const c8 *data;
	dheader_t header;
	s32 i;
	bool ret = false;
	if(!maxchars) return false;
	*desc = '\0';
	FILE *f = Mod_OpenMap(map, &header);
	if(!f) return false;
	lump_t *entlump = &header.lumps[0];
	// if the entity lump is large enough we assume the map is playable
	// and only try to parse the first entity (worldspawn) for the map title
	if((u64)entlump->filelen >= sizeof(buf)){
		ret = true;
		entlump->filelen = sizeof(buf) - 1;
	}
	fseek (f, entlump->fileofs - sizeof(header), SEEK_CUR);
	i = fread (buf, 1, entlump->filelen, f);
	fclose (f);
	if(i <= 0)
		return false;
	buf[i] = '\0';
	for(i = 0, data = buf; data; i++){
		data = COM_Parse (data);
		if(!data || com_token[0] != '{')
			return ret;
		while(1){
			bool is_message;
			bool is_classname;
			data = COM_Parse (data); // parse key
			if(!data)
				return ret;
			if(com_token[0] == '}')
				break;
			is_message = i == 0 && !strcmp (com_token, "message");
			is_classname = i!=0 && !strcmp (com_token, "classname");
			// parse value
			data = COM_ParseEx (data, CPE_ALLOWTRUNC);
			if(!data)
				return ret;
			if(is_message){
			  Mod_SanitizeMapDescription(desc, maxchars, com_token);
				if(ret)
					return true;
			} else if(is_classname){
#define CLASSNAME_STARTS_WITH(str) (!strncmp (com_token, str, strlen (str)))
#define CLASSNAME_IS(str) (!strcmp (com_token, str))
				if(CLASSNAME_STARTS_WITH ("info_player_") ||
				   CLASSNAME_STARTS_WITH ("ammo_") ||
				   CLASSNAME_STARTS_WITH ("weapon_") ||
				   CLASSNAME_STARTS_WITH ("monster_") ||
				   CLASSNAME_IS ("trigger_changelevel")){
					return true;
				}
#undef CLASSNAME_IS
#undef CLASSNAME_STARTS_WITH
			}
		}
	}
	return ret;
}

static s32 Mod_CountEntities(const c8 *map, bool (*match)(const c8 *))
{ // how many entities match on the current skill
	dheader_t header;
	const c8 *data;
	s32 count = 0;
	FILE *f = Mod_OpenMap(map, &header);
	if(!f) return 0;
	lump_t *entlump = &header.lumps[0];
	c8 *buf = malloc(entlump->filelen + 1);
	if(!buf)
		return 0;
	fseek(f, entlump->fileofs - sizeof(header), SEEK_CUR);
	s32 i = fread(buf, 1, entlump->filelen, f);
	fclose(f);
	if(i <= 0){
		free(buf);
		return 0;
	}
	buf[i] = '\0';
	for(data = buf; data;){
		data = COM_Parse(data);
		if(!data || com_token[0] != '{')
			break;
		s32 spawnflags = 0;
		bool matched = false;
		while(1){
			data = COM_Parse(data);
			if(!data)
				goto done;
			if(com_token[0] == '}')
				break;
			bool is_classname = !strcmp(com_token, "classname");
			bool is_spawnflags = !strcmp(com_token, "spawnflags");
			data = COM_ParseEx(data, CPE_ALLOWTRUNC);
			if(!data)
				goto done;
			if(is_classname){
				if(match(com_token))
					matched = true;
			}
			else if(is_spawnflags)
				spawnflags = atoi(com_token);
		}
		if(matched){
			s32 s = (s32)skill.value;
			bool skip = false;
			if(s == 0 && (spawnflags & 256)) skip = true;
			if(s == 1 && (spawnflags & 512)) skip = true;
			if(s >= 2 && (spawnflags & 1024)) skip = true;
			if(!skip)
				count++;
		}
	}
done:
	free(buf);
	return count;
}

static bool Mod_IsSecret(const c8 *classname)
{
	return !strcmp(classname, "trigger_secret")
		|| !strcmp(classname, "target_secret") // copper
		|| !strcmp(classname, "trigger_secret_point"); // quoth
}

static bool Mod_IsMonster(const c8 *classname)
{ return !strncmp(classname, "monster_", 8); }

s32 Mod_CountSecrets(const c8 *map)
{ return Mod_CountEntities(map, Mod_IsSecret); }

s32 Mod_CountMonsters(const c8 *map)
{ return Mod_CountEntities(map, Mod_IsMonster); }

static void Mod_SetParent(mnode_t *node, mnode_t *parent)
{
	node->parent = parent;
	if(node->contents < 0) return;
	Mod_SetParent(node->children[0], node);
	Mod_SetParent(node->children[1], node);
}

// Sets the facebounds of node and of the nodes below it. Fails if a face on
// them isn't one of the model's own or is on more than one node.
static bool Mod_FaceTreeBounds(model_t *mod, mnode_t *node, u8 *seen)
{
	f32 *fb = mod->facebounds[node - mod->nodes];
	for(s32 k = 0; k < 3; k++){
		fb[k] = FLT_MAX;
		fb[3 + k] = -FLT_MAX;
	}
	for(u32 i = 0; i < node->numsurfaces; i++){
		s32 f = (s32)(node->firstsurface + i) - mod->firstmodelsurface;
		if(f < 0 || f >= mod->nummodelsurfaces || seen[f])
			return false;
		seen[f] = 1;
		msurface_t *surf = &mod->surfaces[node->firstsurface + i];
		for(s32 j = 0; j < surf->numedges; j++){
			s32 e = mod->surfedges[surf->firstedge + j];
			medge_t *edge = &mod->edges[e > 0 ? e : -e];
			s32 vi = edge->v[e > 0 ? 0 : 1];
			f32 *v = mod->vertexes[vi].position;
			for(s32 k = 0; k < 3; k++){
				if(v[k] < fb[k])
					fb[k] = v[k];
				if(v[k] > fb[3 + k])
					fb[3 + k] = v[k];
			}
		}
	}
	for(s32 c = 0; c < 2; c++){
		mnode_t *child = node->children[c];
		if(child->contents < 0)
			continue;
		if(!Mod_FaceTreeBounds(mod, child, seen))
			return false;
		f32 *cb = mod->facebounds[child - mod->nodes];
		for(s32 k = 0; k < 3; k++){
			if(cb[k] < fb[k])
				fb[k] = cb[k];
			if(cb[3+k] > fb[3+k])
				fb[3+k] = cb[3+k];
		}
	}
	return true;
}

// Brush entities can find their faces through their own BSP tree instead of
// going through all of them, and skip the parts of it that are off screen or
// hidden. The compilers put every face on one node of the model's tree.
static void Mod_SetupFaceTree(model_t *mod)
{
	mod->facetree = 0;
	s32 head = mod->hulls[0].firstclipnode;
	if(head < 0 || head >= mod->numnodes || mod->nummodelsurfaces <= 0)
		return;
	u8 *seen = calloc(mod->nummodelsurfaces, 1);
	if(!seen)
		return;
	if(Mod_FaceTreeBounds(mod, mod->nodes + head, seen)){
		s32 i = 0;
		while(i < mod->nummodelsurfaces && seen[i])
			i++;
		mod->facetree = i == mod->nummodelsurfaces;
	}
	free(seen);
}

static mnode_t *Mod_LeafChild(s32 p)
{
	if(p >= 0 && p < loadmodel->numleafs)
		return (mnode_t *)(loadmodel->leafs + p);
    Con_Printf("Mod_LoadNodes: invalid leaf index %i(file has only %i leafs)\n",
			p, loadmodel->numleafs);
	return (mnode_t *)loadmodel->leafs; // map it to the solid leaf
}

// p is the child as stored, LEAF makes it a leaf number if it isn't a node
// note that S uses 65535 intentionally, -1 is leaf 0
#define MOD_LOADNODES(NAME, DTYPE, LIMITED, CHILD, ISNODE, LEAF) \
static void NAME(lump_t *l) \
{ \
	DTYPE *in = Mod_LumpData(l); \
	if(l->filelen % sizeof(*in)) \
		Sys_Error("Mod_LoadNodes: funny lump size in %s", \
				loadmodel->name); \
	s32 count = l->filelen / sizeof(*in); \
	mnode_t *out = (mnode_t *)Hunk_AllocName(count*sizeof(*out), \
			loadname); \
	if(LIMITED && count > 32767) /* johnfitz -- warn mappers */ \
		Con_DPrintf("%i nodes exceeds standard limit of 32767.\n", \
				count); \
	loadmodel->nodes = out; \
	loadmodel->numnodes = count; \
	for(s32 i = 0; i < count; i++, in++, out++){ \
		for(s32 j = 0; j < 3; j++){ \
			out->minmaxs[j] = in->mins[j]; \
			out->minmaxs[3+j] = in->maxs[j]; \
		} \
		out->plane = loadmodel->planes + in->planenum; \
		out->firstsurface = in->firstface; \
		out->numsurfaces = in->numfaces; \
		for(s32 j = 0; j < 2; j++){ \
			s32 p = CHILD; \
			out->children[j] = ISNODE ? loadmodel->nodes + p \
				: Mod_LeafChild(LEAF); \
		} \
	} \
}
MOD_LOADNODES(Mod_LoadNodes_S, dnode_t, 1,
		(u16)in->children[j], p < count, 65535 - p)
MOD_LOADNODES(Mod_LoadNodes_L1, dl1node_t, 0,
		in->children[j], p >= 0 && p < count, 0xffffffff - p)
MOD_LOADNODES(Mod_LoadNodes_L2, dl2node_t, 0,
		in->children[j], p > 0 && p < count, 0xffffffff - p)

static void Mod_LoadNodes(lump_t *l, s32 bsp2)
{
	if(bsp2 == 2) Mod_LoadNodes_L2(l);
	else if(bsp2) Mod_LoadNodes_L1(l);
	else Mod_LoadNodes_S(l);
	Mod_SetParent(loadmodel->nodes, NULL); // sets nodes and leafs
	// Only the brush entities' face trees use these. Out of the nodes, the
	// world walk reads fewer cache lines for each node it goes through.
	loadmodel->facebounds = Hunk_AllocName(loadmodel->numnodes
			* sizeof(*loadmodel->facebounds), loadname);
}

#define MOD_PROCESSLEAFS(NAME, DTYPE, LIMITED) \
static void NAME(DTYPE *in, s32 filelen) \
{ \
	if(filelen % sizeof(*in)) \
		Sys_Error("Mod_ProcessLeafs: funny lump size in %s", \
				loadmodel->name); \
	s32 count = filelen / sizeof(*in); \
	mleaf_t *out = (mleaf_t *)Hunk_AllocName(count*sizeof(*out), \
			loadname); \
	if(LIMITED && count > 32767) /* johnfitz */ \
		Host_Error("Mod_LoadLeafs: %i leafs exceeds limit of 32767.", \
				count); \
	loadmodel->leafs = out; \
	loadmodel->numleafs = count; \
	for(s32 i = 0; i < count; i++, in++, out++){ \
		for(s32 j = 0; j < 3; j++){ \
			out->minmaxs[j] = in->mins[j]; \
			out->minmaxs[3+j] = in->maxs[j]; \
		} \
		out->contents = in->contents; \
		out->firstmarksurface = loadmodel->marksurfaces \
			+ (s32)in->firstmarksurface; \
		out->nummarksurfaces = in->nummarksurfaces; \
		if(in->visofs == -1) out->compressed_vis = NULL; \
		else out->compressed_vis = loadmodel->visdata + in->visofs; \
		out->efrags = NULL; \
		for(s32 j = 0; j < 4; j++) \
			out->ambient_sound_level[j] = in->ambient_level[j]; \
	} \
}
MOD_PROCESSLEAFS(Mod_ProcessLeafs_S, dleaf_t, 1)
MOD_PROCESSLEAFS(Mod_ProcessLeafs_L1, dl1leaf_t, 0)
MOD_PROCESSLEAFS(Mod_ProcessLeafs_L2, dl2leaf_t, 0)

static void Mod_LoadLeafs(lump_t *l, s32 bsp2)
{
	void *in = Mod_LumpData(l);
	if(bsp2 == 2) Mod_ProcessLeafs_L2((dl2leaf_t *)in, l->filelen);
	else if(bsp2) Mod_ProcessLeafs_L1((dl1leaf_t *)in, l->filelen);
	else Mod_ProcessLeafs_S((dleaf_t *) in, l->filelen);
}

static void Mod_CheckWaterVis()
{
	mleaf_t *leaf, *other;
	msurface_t * surf;
	s32 i, j, k;
	s32 numclusters = loadmodel->submodels[0].visleafs;
	s32 contentfound = 0;
	s32 contenttransparent = 0;
	s32 contenttype;
	u32 hascontents = 0;
	if(r_novis.value){ // all can be
		loadmodel->contentstransparent = (SURF_DRAWWATER|SURF_DRAWTELE|
				SURF_DRAWSLIME|SURF_DRAWLAVA);
		return;
	}
	//pvs is 1-based. leaf 0 sees all (the solid leaf). leaf 0 has no pvs,
	//and does not appear in other leafs either, so watch out for the biases
	for(i=0,leaf=loadmodel->leafs+1 ; i<numclusters ; i++, leaf++){
		u8 *vis;
		if(leaf->contents < 0)
			hascontents |= 1u<<-leaf->contents;
		if(leaf->contents == CONTENTS_WATER){
			if((contenttransparent & (SURF_DRAWWATER|SURF_DRAWTELE))
					==(SURF_DRAWWATER|SURF_DRAWTELE))
				continue;
			for(contenttype=0, j=0; j < leaf->nummarksurfaces; j++){
				surf = leaf->firstmarksurface[j];
				if(surf->flags&(SURF_DRAWWATER|SURF_DRAWTELE)){
					contenttype = surf->flags &
						(SURF_DRAWWATER|SURF_DRAWTELE);
					break;
				}
			}
			//its possible that this leaf has absolutely no surfaces
			//in it, turb or otherwise.
			if(contenttype == 0) continue;
		}
		else if(leaf->contents == CONTENTS_SLIME)
			contenttype = SURF_DRAWSLIME;
		else if(leaf->contents == CONTENTS_LAVA)
			contenttype = SURF_DRAWLAVA;
		//no CONTENTS_TELE: tele surfs are in water leafs and
		//get told apart from water by surf flags above
		else continue;
		if(contenttransparent & contenttype){
nextleaf:
			continue; //found one of this type already
		}
		contentfound |= contenttype;
		vis = Mod_DecompressVis(leaf->compressed_vis, loadmodel);
		for(j = 0; j < (numclusters+7)/8; j++){
			if(!vis[j]) continue;
			for(k = 0; k < 8; k++){
				if(!(vis[j] & (1u<<k))) continue; 
				other = &loadmodel->leafs[(j<<3)+k+1];
				if(leaf->contents != other->contents){
					contenttransparent |= contenttype;
					goto nextleaf;
				}
			}
		}
	}
	if(!contenttransparent){ //no water leaf saw a non-water leaf
	    //but only warn when there's actually water somewhere there...
		if(hascontents & ((1<<-CONTENTS_WATER)
				|  (1<<-CONTENTS_SLIME)
				|  (1<<-CONTENTS_LAVA)))
			Con_DPrintf("%s is not watervised\n", loadmodel->name);
	}else{
		Con_DPrintf("%s is vised for transparent", loadmodel->name);
		if(contenttransparent & SURF_DRAWWATER)
			Con_DPrintf(" water");
		if(contenttransparent & SURF_DRAWTELE)
			Con_DPrintf(" tele");
		if(contenttransparent & SURF_DRAWLAVA)
			Con_DPrintf(" lava");
		if(contenttransparent & SURF_DRAWSLIME)
			Con_DPrintf(" slime");
		Con_DPrintf("\n");
	}
	// any types that we didn't find are assumed to be transparent.
	// this allows submodels to work okay
	// (eg: ad uses func_illusionary teleporters for some reason).
	loadmodel->contentstransparent = contenttransparent | (~contentfound &
		(SURF_DRAWWATER|SURF_DRAWTELE|SURF_DRAWSLIME|SURF_DRAWLAVA));
}

static void Mod_LoadClipnodes(lump_t *l, bool bsp2)
{
	dsclipnode_t *ins;
	dlclipnode_t *inl;
	s32 count;
	if(bsp2){
		ins = NULL;
		inl = Mod_LumpData(l);
		if(l->filelen % sizeof(*inl))
	  Sys_Error("Mod_LoadClipnodes: funny lump size in %s",loadmodel->name);
		count = l->filelen / sizeof(*inl);
	}else{
		ins = Mod_LumpData(l);
		inl = NULL;
		if(l->filelen % sizeof(*ins))
	  Sys_Error("Mod_LoadClipnodes: funny lump size in %s",loadmodel->name);
		count = l->filelen / sizeof(*ins);
	}
	mclipnode_t *out;
	out = (mclipnode_t *) Hunk_AllocName( count*sizeof(*out), loadname);
	if(count > 32767 && !bsp2) //johnfitz -- warn about exceeding old limits
	  Con_DPrintf("%i clipnodes exceeds standard limit of 32767.\n", count);
	loadmodel->numclipnodes = count;
	hull_t *hull = &loadmodel->hulls[1];
	hull->clipnodes = out;
	hull->firstclipnode = 0;
	hull->lastclipnode = count-1;
	hull->planes = loadmodel->planes;
	hull->clip_mins[0] = -16;
	hull->clip_mins[1] = -16;
	hull->clip_mins[2] = -24;
	hull = &loadmodel->hulls[2];
	hull->clipnodes = out;
	hull->firstclipnode = 0;
	hull->lastclipnode = count-1;
	hull->planes = loadmodel->planes;
	hull->clip_mins[0] = -32;
	hull->clip_mins[1] = -32;
	hull->clip_mins[2] = -24;
	if(bsp2){ for(s32 i = 0; i < count; i++, out++, inl++){ // johnfitz
		out->planenum = inl->planenum;//bounds check
		if(out->planenum < 0 || out->planenum >= loadmodel->numplanes)
			Host_Error("Mod_LoadClipnodes: planenum out of bounds");
		out->children[0] = inl->children[0];
		out->children[1] = inl->children[1];
	} }else{ for(s32 i = 0; i < count; i++, out++, ins++){
		out->planenum = ins->planenum;
		if(out->planenum < 0 || out->planenum >= loadmodel->numplanes)
			Host_Error("Mod_LoadClipnodes: planenum out of bounds");
		out->children[0] = (u16)ins->children[0];
		out->children[1] = (u16)ins->children[1];
		if(out->children[0] >= count) out->children[0] -= 65536;
		if(out->children[1] >= count) out->children[1] -= 65536;
	} }
}


static void Mod_MakeHull0()
{ // Duplicate the drawing hull structure as a clipping hull
	hull_t *hull = &loadmodel->hulls[0];
	mnode_t *in = loadmodel->nodes;
	s32 count = loadmodel->numnodes;
	mclipnode_t *out = Hunk_AllocName(count*sizeof(*out), loadname);
	hull->clipnodes = out;
	hull->firstclipnode = 0;
	hull->lastclipnode = count-1;
	hull->planes = loadmodel->planes;
	for(s32 i = 0; i < count; i++, out++, in++){
		out->planenum = in->plane - loadmodel->planes;
		for(s32 j = 0; j < 2; j++){
			mnode_t *child = in->children[j];
			if(child->contents<0) out->children[j]=child->contents;
			else out->children[j] = child - loadmodel->nodes;
		}
	}
}

static void Mod_LoadMarksurfaces(lump_t *l, s32 bsp2)
{
	if(bsp2){
		u32 *in = Mod_LumpData(l);
		if(l->filelen % sizeof(*in))
      Host_Error("Mod_LoadMarksurfaces: funny lump size in %s",loadmodel->name);
		s32 count = l->filelen / sizeof(*in);
		msurface_t **out = Hunk_AllocName(count*sizeof(*out), loadname);
		loadmodel->marksurfaces = out;
		for(s32 i = 0; i < count; i++){
			u64 j = (s32)(in[i]);
			if(j >= (u64)loadmodel->numsurfaces)
			 Host_Error("Mod_LoadMarksurfaces: bad surface number");
			out[i] = loadmodel->surfaces + j;
		}
	}else{
		s16 *in = Mod_LumpData(l);
		if(l->filelen % sizeof(*in))
      Host_Error("Mod_LoadMarksurfaces: funny lump size in %s",loadmodel->name);
		s32 count = l->filelen / sizeof(*in);
		msurface_t **out = Hunk_AllocName(count*sizeof(*out), loadname);
		loadmodel->marksurfaces = out;
		if(count > 32767)
	Con_DPrintf("%i marksurfaces exceeds standard limit of 32767.\n",count);
		for(s32 i = 0; i < count; i++){
			u16 j = (u16)in[i];
			if(j >= loadmodel->numsurfaces)
			  Sys_Error("Mod_LoadMarksurfaces: bad surface number");
			out[i] = loadmodel->surfaces + j;
		}
	}
}

static void Mod_LoadSurfedges(lump_t *l)
{
	s32 *in = Mod_LumpData(l);
	if(l->filelen % sizeof(*in))
	  Sys_Error("MOD_LoadSurfedges: funny lump size in %s",loadmodel->name);
	s32 count = l->filelen / sizeof(*in);
	s32 *out = (s32 *) Hunk_AllocName( (count+24)*sizeof(*out), loadname);
	loadmodel->surfedges = out;
	loadmodel->numsurfedges = count;
	for(s32 i = 0; i < count; i++){
		out[i] = in[i];
		if(out[i] <= -loadmodel->numedges ||
				out[i] >= loadmodel->numedges)
			Host_Error("Mod_LoadSurfedges: bad edge in %s",
					loadmodel->name);
		// only check used edges, edge 0 is often garbage
		medge_t *e = &loadmodel->edges[abs(out[i])];
		if(e->v[0] >= (u32)loadmodel->numvertexes ||
				e->v[1] >= (u32)loadmodel->numvertexes)
			Host_Error("Mod_LoadSurfedges: bad vertex in %s",
					loadmodel->name);
	}
}


static void Mod_LoadPlanes(lump_t *l)
{
	dplane_t *in = Mod_LumpData(l);
	if(l->filelen % sizeof(*in))
	     Sys_Error("MOD_LoadPlanes: funny lump size in %s",loadmodel->name);
	s32 count = l->filelen / sizeof(*in);
	mplane_t *out = Hunk_AllocName( (count+6)*2*sizeof(*out), loadname);
	loadmodel->planes = out;
	loadmodel->numplanes = count;
	for(s32 i = 0; i < count; i++, in++, out++){
		s32 bits = 0;
		for(s32 j = 0; j < 3; j++){
			out->normal[j] = in->normal[j];
			if(out->normal[j] < 0)
				bits |= 1<<j;
		}
		out->dist = in->dist;
		out->type = in->type;
		out->signbits = bits;
	}
}

static f32 RadiusFromBounds(vec3_t min, vec3_t max)
{
	vec3_t corner;
	for(s32 i = 0; i < 3; i++)
		corner[i]=fabs(min[i])>fabs(max[i])?fabs(min[i]):fabs(max[i]);
	return VectorLength(corner);
}

static void Mod_LoadSubmodels(lump_t *l)
{
	dmodel_t *in = Mod_LumpData(l);
	if(l->filelen % sizeof(*in))
	  Sys_Error("MOD_LoadSubmodels: funny lump size in %s",loadmodel->name);
	s32 count = l->filelen / sizeof(*in);
	dmodel_t *out = Hunk_AllocName(count*sizeof(*out), loadname);
	loadmodel->submodels = out;
	loadmodel->numsubmodels = count;
	for(s32 i = 0; i < count; i++, in++, out++){
		for(s32 j = 0; j < 3; j++){ // spread the mins / maxs by a pixel
			out->mins[j] = in->mins[j] - 1;
			out->maxs[j] = in->maxs[j] + 1;
			out->origin[j] = in->origin[j];
		}
		for(s32 j = 0; j < MAX_MAP_HULLS; j++)
			out->headnode[j] = in->headnode[j];
		out->visleafs = in->visleafs;
		out->firstface = in->firstface;
		out->numfaces = in->numfaces;
	}
	out = loadmodel->submodels;
	if(out->visleafs > 8192) // johnfitz -- check world visleafs, from bjp
     Con_DPrintf("%i visleafs exceeds standard limit of 8192.\n",out->visleafs);
}

static FILE *Mod_FindVisibilityExternal()
{
	vispatch_t header;
	c8 visfilename[MAX_QPATH];
	u32 path_id;
	FILE *f;
	size_t r;
	snprintf(visfilename, sizeof(visfilename), "maps/%s.vis", loadname);
	if(COM_FOpenFile(visfilename, &f, &path_id) < 0){
		Con_DPrintf("%s not found, trying ", visfilename);
		snprintf(visfilename, sizeof(visfilename), "%s.vis",
					COM_SkipPath(com_gamedir));
		Con_DPrintf("%s\n", visfilename);
		if(COM_FOpenFile(visfilename, &f, &path_id) < 0){
			Con_DPrintf("external vis not found\n");
			return NULL;
		}
	}
	if(path_id < loadmodel->path_id){
		fclose(f);
     Con_DPrintf("ignored %s from a gamedir with lower priority\n",visfilename);
		return NULL;
	}
	Con_DPrintf("Found external VIS %s\n", visfilename);
	const c8 *shortname = COM_SkipPath(loadmodel->name);
	s64 pos = 0;
	while((r=fread(&header,1,VISPATCH_HEADER_LEN,f))==VISPATCH_HEADER_LEN){
		if(header.filelen <= 0){ // bad entry -- don't trust the rest.
			fclose(f);
			return NULL;
		}
		if(!SDL_strcasecmp(header.mapname, shortname)) break;
		pos += header.filelen + VISPATCH_HEADER_LEN;
		fseek(f, pos, SEEK_SET);
	}
	if(r != VISPATCH_HEADER_LEN){
		fclose(f);
		Con_DPrintf("%s not found in %s\n", shortname, visfilename);
		return NULL;
	}
	return f;
}

static u8 *Mod_LoadVisibilityExternal(FILE *f)
{
	s32 filelen = 0;
	if(!fread(&filelen, 4, 1, f)) return NULL;
	if(filelen <= 0) return NULL;
	Con_DPrintf("...%d bytes visibility data\n", filelen);
	u8 *visdata = (u8 *) Hunk_AllocName(filelen, "EXT_VIS");
	if(!fread(visdata, filelen, 1, f)) return NULL;
	return visdata;
}

static void Mod_LoadLeafsExternal(FILE *f)
{
	s32 filelen = 0;
	if(!fread(&filelen, 4, 1, f)) return;
	if(filelen <= 0) return;
	Con_DPrintf("...%d bytes leaf data\n", filelen);
	void *in = Hunk_AllocName(filelen, "EXT_LEAF");
	if(!fread(in, filelen, 1, f)) return;
	Mod_ProcessLeafs_S((dleaf_t *)in, filelen);
}

static f32 *Mod_SurfVertex(model_t *mod, msurface_t *s, s32 i)
{
	s32 e = mod->surfedges[s->firstedge + i];
	return mod->vertexes[mod->edges[e > 0 ? e : -e].v[e > 0 ? 0 : 1]]
		.position;
}

// The compilers round node boxes toward zero (id's qbsp stores shorts), so a
// face can stick out of its node's box by up to a unit. The world walk drops
// a view plane for a node wholly inside it, and a face that crosses the plane
// then puts its edges in the edge cache unclipped. A face beside it that is
// clipped by the left plane takes them from there, never sees where it
// crosses that plane, and makes its left edge from a vertex an earlier face
// left (R_EmitFace). Grows the boxes of node and the nodes below it to hold
// their faces.
static void Mod_GrowNodeBoxes(model_t *mod, mnode_t *node)
{
	f32 *b = node->minmaxs;
	for(u32 i = 0; i < node->numsurfaces; i++){
		if(node->firstsurface + i >= (u32)mod->numsurfaces)
			break;
		msurface_t *s = &mod->surfaces[node->firstsurface + i];
		for(s32 j = 0; j < s->numedges; j++){
			f32 *v = Mod_SurfVertex(mod, s, j);
			for(s32 k = 0; k < 3; k++){
				b[k] = q_min(b[k], v[k]);
				b[3 + k] = q_max(b[3 + k], v[k]);
			}
		}
	}
	for(s32 c = 0; c < 2; c++){
		mnode_t *child = node->children[c];
		if(child->contents < 0)
			continue;
		Mod_GrowNodeBoxes(mod, child);
		for(s32 k = 0; k < 3; k++){
			b[k] = q_min(b[k], child->minmaxs[k]);
			b[3 + k] = q_max(b[3 + k], child->minmaxs[3 + k]);
		}
	}
}

typedef struct { s32 leaf; msurface_t *surf; } relistent_t;
typedef struct {
	relistent_t *e; // a face for a leaf to list
	s32 n, cap;
	vec3_t *v; // a stack of the pieces of a face on the way down
	s32 vn, vcap;
	s32 *listed, *leafof; // the leaves listing each face
	s32 *stamp; // face number + 1 in the leaves that list it already
	u8 *solid; // nodes with a solid leaf other than 0 below them
	bool failed;
} relist_t;

static bool Mod_RelistSolid(model_t *mod, mnode_t *node, relist_t *r)
{
	if(node->contents < 0)
		return node->contents == CONTENTS_SOLID
			&& (mleaf_t *)node != mod->leafs;
	return r->solid[node - mod->nodes];
}

static bool Mod_RelistMarkSolid(model_t *mod, mnode_t *node, relist_t *r)
{
	if(node->contents < 0)
		return Mod_RelistSolid(mod, node, r);
	bool front = Mod_RelistMarkSolid(mod, node->children[0], r);
	bool back = Mod_RelistMarkSolid(mod, node->children[1], r);
	r->solid[node - mod->nodes] = front || back;
	return front || back;
}

// Room for n more vertices on the stack, returns the first
static s32 Mod_RelistAlloc(relist_t *r, s32 n)
{
	if(r->vn + n > r->vcap){
		s32 cap = q_max(r->vcap * 2, r->vn + n);
		void *v = realloc(r->v, cap * sizeof(*r->v));
		if(!v){
			r->failed = 1;
			return -1;
		}
		r->v = v;
		r->vcap = cap;
	}
	s32 first = r->vn;
	r->vn += n;
	return first;
}

// Puts the part of the piece at v[first] on side (1 or -1) of p on the stack
static s32 Mod_RelistClip(relist_t *r, s32 first, s32 n, mplane_t *p,
		f32 side, s32 *out)
{
	s32 o = Mod_RelistAlloc(r, n * 2);
	if(o < 0)
		return 0;
	vec3_t *in = r->v + first, *v = r->v + o;
	s32 c = 0;
	for(s32 i = 0; i < n; i++){
		f32 *a = in[i], *b = in[(i + 1) % n];
		f32 da = side * (DotProduct(a, p->normal) - p->dist);
		f32 db = side * (DotProduct(b, p->normal) - p->dist);
		if(da >= 0)
			VectorCopy(a, v[c++]);
		if((da > 0 && db < 0) || (da < 0 && db > 0)){
			f32 t = da / (da - db);
			for(s32 k = 0; k < 3; k++)
				v[c][k] = a[k] + t * (b[k] - a[k]);
			c++;
		}
	}
	*out = o;
	return c;
}

// Lists s in the solid leaves below node that the piece of it at v[first]
// reaches, leaf 0 aside
static void Mod_RelistDown(model_t *mod, mnode_t *node, msurface_t *s,
		s32 first, s32 n, relist_t *r)
{
	while(Mod_RelistSolid(mod, node, r) && node->contents >= 0){
		mplane_t *p = node->plane;
		f32 lo = FLT_MAX, hi = -FLT_MAX;
		for(s32 i = 0; i < n; i++){
			f32 d = DotProduct(r->v[first + i], p->normal)
				- p->dist;
			lo = q_min(lo, d);
			hi = q_max(hi, d);
		}
		if(lo >= -0.1f && hi <= 0.1f){ // in its plane: where it faces
			f32 dot = DotProduct(s->plane->normal, p->normal);
			if(s->flags & SURF_PLANEBACK)
				dot = -dot;
			node = node->children[dot <= 0];
			continue;
		}
		if(lo >= -0.1f || hi <= 0.1f){
			node = node->children[lo < -0.1f];
			continue;
		}
		s32 top = r->vn, back;
		s32 bn = Mod_RelistClip(r, first, n, p, -1, &back);
		if(bn >= 3)
			Mod_RelistDown(mod, node->children[1], s, back, bn, r);
		r->vn = top;
		n = Mod_RelistClip(r, first, n, p, 1, &first);
		if(n < 3 || r->failed)
			return;
		node = node->children[0];
	}
	if(!Mod_RelistSolid(mod, node, r) || r->failed)
		return; // or a node with none below
	s32 leaf = (mleaf_t *)node - mod->leafs;
	s32 tag = s - mod->surfaces + 1;
	if(r->stamp[leaf] == tag)
		return;
	r->stamp[leaf] = tag;
	if(r->n == r->cap){
		s32 cap = r->cap ? r->cap * 2 : 256;
		void *e = realloc(r->e, cap * sizeof(*r->e));
		if(!e){
			r->failed = 1;
			return;
		}
		r->e = e;
		r->cap = cap;
	}
	r->e[r->n].leaf = leaf;
	r->e[r->n++].surf = s;
}

static void Mod_RelistNode(model_t *mod, mnode_t *node, relist_t *r)
{
	if(node->contents < 0 || !r->solid[node - mod->nodes] || r->failed)
		return;
	for(u32 i = 0; i < node->numsurfaces; i++){
		s32 f = node->firstsurface + i;
		if(f < 0 || f >= mod->numsurfaces)
			continue;
		msurface_t *s = &mod->surfaces[f];
		mnode_t *front = node->children[
			(s->flags & SURF_PLANEBACK) != 0];
		// cutouts are drawn whether marked or not
		if(s->plane != node->plane || (s->flags & SURF_DRAWCUTOUT)
				|| !Mod_RelistSolid(mod, front, r)
				|| r->listed[f] == r->listed[f + 1])
			continue;
		for(s32 j = r->listed[f]; j < r->listed[f + 1]; j++)
			r->stamp[r->leafof[j]] = f + 1;
		r->vn = 0;
		s32 first = Mod_RelistAlloc(r, s->numedges);
		if(first < 0)
			return;
		for(s32 j = 0; j < s->numedges; j++)
			VectorCopy(Mod_SurfVertex(mod, s, j), r->v[first + j]);
		Mod_RelistDown(mod, front, s, first, s->numedges, r);
	}
	Mod_RelistNode(mod, node->children[0], r);
	Mod_RelistNode(mod, node->children[1], r);
}

static s32 Mod_RelistCompare(const void *a, const void *b)
{
	s32 la = ((const relistent_t *)a)->leaf;
	s32 lb = ((const relistent_t *)b)->leaf;
	return (la > lb) - (la < lb);
}

// Solid leaves other than leaf 0 come from detail and fence brushes
// (ericw-tools), and some compilers leave faces out of them. In sj3_jitspoe
// the solid leaves of a grate and of a clock list nothing, their faces are
// listed by other leaves of the room. The walk marks a face only from a leaf
// that passes the frustum test, so the wall behind the grate was drawn only
// while a leaf 150 units away was on screen, and the wall behind the clock
// only while a sliver at its top was. GL engines mark every face of every
// leaf in the PVS and cull faces by their own bounds, so they draw them.
// Faces are listed again in the solid leaves in front of them that don't
// list them. Only solid leaves: doing it for every leaf added thousands of
// entries on big maps that show no holes (immortal, Tershibboleth). Faces
// that no leaf lists stay undrawn, as in GL engines.
static void Mod_RelistFaces(model_t *mod)
{
	s32 head = mod->submodels[0].headnode[0];
	if(head < 0 || head >= mod->numnodes)
		return;
	relist_t r = { 0 };
	s32 nleafs = q_min(mod->submodels[0].visleafs, mod->numleafs - 1);
	s32 marks = 0;
	for(mleaf_t *l = mod->leafs + 1; l <= mod->leafs + nleafs; l++)
		marks += l->nummarksurfaces;
	r.listed = calloc(mod->numsurfaces + 1, sizeof(*r.listed));
	r.leafof = malloc(q_max(marks, 1) * sizeof(*r.leafof));
	r.stamp = calloc(mod->numleafs, sizeof(*r.stamp));
	r.solid = calloc(mod->numnodes, 1);
	if(!r.listed || !r.leafof || !r.stamp || !r.solid)
		r.failed = 1;
	else if(Mod_RelistMarkSolid(mod, mod->nodes + head, &r)){
		// count, then fill with listed[f] as the cursor, which leaves
		// it at the end of face f, so shift it to be the start again
		for(mleaf_t *l = mod->leafs + 1; l <= mod->leafs + nleafs; l++)
			for(s32 i = 0; i < l->nummarksurfaces; i++)
				r.listed[l->firstmarksurface[i]
					- mod->surfaces + 1]++;
		for(s32 f = 0; f < mod->numsurfaces; f++)
			r.listed[f + 1] += r.listed[f];
		for(mleaf_t *l = mod->leafs + 1; l <= mod->leafs + nleafs; l++)
			for(s32 i = 0; i < l->nummarksurfaces; i++)
				r.leafof[r.listed[l->firstmarksurface[i]
					- mod->surfaces]++] = l - mod->leafs;
		memmove(r.listed + 1, r.listed,
				mod->numsurfaces * sizeof(*r.listed));
		r.listed[0] = 0;
		Mod_RelistNode(mod, mod->nodes + head, &r);
	}
	free(r.listed);
	free(r.leafof);
	free(r.stamp);
	free(r.solid);
	free(r.v);
	if(r.failed || !r.n){
		free(r.e);
		return;
	}
	qsort(r.e, r.n, sizeof(*r.e), Mod_RelistCompare);
	s32 total = r.n, leaves = 0;
	for(s32 i = 0; i < r.n; i++)
		if(!i || r.e[i].leaf != r.e[i - 1].leaf){
			total += mod->leafs[r.e[i].leaf].nummarksurfaces;
			leaves++;
		}
	msurface_t **out = Hunk_AllocName(total * sizeof(*out), loadname);
	for(s32 i = 0; i < r.n;){
		s32 li = r.e[i].leaf;
		mleaf_t *l = &mod->leafs[li];
		memcpy(out, l->firstmarksurface,
				l->nummarksurfaces * sizeof(*out));
		l->firstmarksurface = out;
		out += l->nummarksurfaces;
		for(; i < r.n && r.e[i].leaf == li; i++){
			*out++ = r.e[i].surf;
			l->nummarksurfaces++;
		}
	}
	Con_DPrintf("%d marksurfaces added to %d solid leaves\n", r.n, leaves);
	free(r.e);
}

// Pairs l with every non-solid leaf up to n within a unit of box b, or counts
// them while there's no array yet
static void Mod_VisOrphanNode(model_t *mod, mnode_t *node, f32 *b,
		mleaf_t *l, s32 n, s32 *pairs)
{
	while(node->contents >= 0){
		mplane_t *p = node->plane;
		f32 lo = -p->dist, hi = -p->dist;
		for(s32 i = 0; i < 3; i++){
			f32 a = p->normal[i] * b[i];
			f32 c = p->normal[i] * b[i + 3];
			lo += q_min(a, c);
			hi += q_max(a, c);
		}
		if(hi > -1 && lo < 1)
			Mod_VisOrphanNode(mod, node->children[0], b, l, n,
					pairs);
		node = node->children[lo < 1];
	}
	mleaf_t *t = (mleaf_t *)node;
	if(t->contents == CONTENTS_SOLID || t - mod->leafs > n)
		return;
	if(mod->visorphans){
		mod->visorphans[*pairs * 2] = l;
		mod->visorphans[*pairs * 2 + 1] = t;
	}
	++*pairs;
}

// Whether t lists a cutout face with l right behind it, n gets its normal
static bool Mod_SeesInto(model_t *mod, mleaf_t *t, mleaf_t *l, vec3_t n)
{
	for(s32 i = 0; i < t->nummarksurfaces; i++){
		msurface_t *s = t->firstmarksurface[i];
		if(!(s->flags & SURF_DRAWCUTOUT) || s->numedges < 3)
			continue;
		VectorScale(s->plane->normal,
				s->flags & SURF_PLANEBACK ? -1 : 1, n);
		vec3_t c = {0, 0, 0}, p;
		for(s32 j = 0; j < s->numedges; j++)
			VectorAdd(c, Mod_SurfVertex(mod, s, j), c);
		VectorScale(c, 1.0f / s->numedges, c);
		for(s32 j = -1; j < s->numedges; j++){ // centre, then corners
			VectorCopy(c, p);
			if(j >= 0){
				VectorScale(p, 0.1f, p);
				f32 *v = Mod_SurfVertex(mod, s, j);
				VectorMA(p, 0.9f, v, p);
			}
			VectorMA(p, -0.5f, n, p);
			if(Mod_PointInLeaf(p, mod) == l)
				return 1;
		}
	}
	return 0;
}

// Whether a compressed PVS row has leaf number i (1-based)
static bool Mod_RowHas(u8 *in, s32 row, s32 i)
{
	if(!in)
		return 1;
	s32 b = (i - 1) >> 3;
	for(s32 j = 0; j < row;){
		if(!*in){
			j += in[1];
			in += 2;
			if(j > b)
				return 0;
		}else if(j++ == b)
			return *in >> ((i - 1) & 7) & 1;
		else in++;
	}
	return 0;
}

// ericw-tools gives some fence brushes (the grates in sj3_sparky) solid leaves
// that no other leaf's PVS has, and the faces inside the brush, the strips of
// wall it's set into, are listed only there. They were never drawn and showed
// as holes through the grate; GL engines leave the same holes with vis on. A
// solid leaf whose own PVS row has no non-solid leaf is taken as one of those
// (the rows are near enough symmetric), and R_SeeThroughOrphans makes it
// visible when a leaf touching it is. Vis can also have kept apart the leaves
// on the two sides of such a grate (the lava pits under the floor grates of
// mg1's horde3, the space over the ceiling grates of its start map). Two
// leaves seeing into the same one through cutout faces on opposite sides,
// where the PVS of the first lacks the second, make a link: when the first is
// in the PVS, the second's PVS is added, even if the second is in it already,
// since vis can still have left out its neighbours (the sliver behind the
// east grate in sj3_sparky). Maps where vis saw through every grate get no
// links (qbj3's start map).
static void Mod_FindVisOrphans(model_t *mod)
{
	mod->visorphans = mod->vislinks = NULL;
	mod->numvisorphans = mod->numvislinks = 0;
	s32 head = mod->submodels[0].headnode[0];
	s32 n = q_min(mod->submodels[0].visleafs, mod->numleafs - 1);
	s32 row = (n + 7) >> 3;
	if(!mod->visdata || head < 0 || head >= mod->numnodes)
		return;
	u8 *open = calloc(row + 1, 1);
	mleaf_t **orphans = malloc(q_max(n, 1) * sizeof(*orphans));
	if(!open || !orphans){
		free(open);
		free(orphans);
		return;
	}
	for(s32 i = 1; i <= n; i++)
		if(mod->leafs[i].contents != CONTENTS_SOLID)
			open[(i - 1) >> 3] |= 1 << ((i - 1) & 7);
	s32 numorphans = 0, pairs = 0;
	for(s32 i = 1; i <= n; i++){
		u8 *in = mod->leafs[i].compressed_vis;
		if(mod->leafs[i].contents != CONTENTS_SOLID || !in)
			continue;
		s32 j = 0;
		while(j < row){
			if(!*in){
				j += in[1];
				in += 2;
			}else if(*in++ & open[j++])
				break;
		}
		if(j >= row)
			orphans[numorphans++] = mod->leafs + i;
	}
	for(s32 pass = 0; pass < 2 && numorphans; pass++){
		if(pass){
			if(!pairs)
				break;
			mod->visorphans = Hunk_AllocName(pairs * 2
					* sizeof(*mod->visorphans), loadname);
			mod->numvisorphans = pairs;
			pairs = 0;
		}
		for(s32 i = 0; i < numorphans; i++)
			Mod_VisOrphanNode(mod, mod->nodes + head,
				orphans[i]->minmaxs, orphans[i], n, &pairs);
	}
	free(open);
	free(orphans);
	pairs = mod->numvisorphans;
	mleaf_t **p = mod->visorphans;
	vec3_t *nrm = malloc(q_max(pairs, 1) * sizeof(*nrm));
	u8 *in = malloc(q_max(pairs, 1));
	if(!nrm || !in)
		pairs = 0;
	for(s32 i = 0; i < pairs; i++)
		in[i] = Mod_SeesInto(mod, p[i * 2 + 1], p[i * 2], nrm[i]);
	s32 links = 0;
	for(s32 pass = 0; pass < 2; pass++){
		if(pass){
			if(!links)
				break;
			mod->vislinks = Hunk_AllocName(links * 2
					* sizeof(*mod->vislinks), loadname);
			mod->numvislinks = links;
			links = 0;
		}
		for(s32 g = 0, e; g < pairs; g = e){ // grouped by orphan
			for(e = g; e < pairs && p[e * 2] == p[g * 2]; e++);
			for(s32 a = g; a < e; a++)
			for(s32 t = g; t < e && in[a]; t++){
				mleaf_t *la = p[a * 2 + 1], *lt = p[t * 2 + 1];
				if(!in[t] || DotProduct(nrm[a], nrm[t]) >= 0
				|| Mod_RowHas(la->compressed_vis, row,
						lt - mod->leafs))
					continue;
				if(mod->vislinks){
					mod->vislinks[links * 2] = la;
					mod->vislinks[links * 2 + 1] = lt;
				}
				links++;
			}
		}
	}
	free(nrm);
	free(in);
	Con_DPrintf("%d solid leaves no PVS has, %d leaves touching them, "
		"%d links\n", numorphans, mod->numvisorphans, links);
}

static void Mod_LoadBrushModel(model_t *mod, void *buffer)
{
	loadmodel->type = mod_brush;
	dheader_t *header = (dheader_t *)buffer;
	mod->bspversion = header->version;
	s32 bsp2 = 0;
	switch(mod->bspversion){
		case BSPVERSION: bsp2 = 0; break;
		case BSP2VERSION_2PSB: bsp2 = 1; break; //first iteration
		case BSP2VERSION_BSP2: bsp2 = 2; break; //sanitised revision
		case BSPVERSION_QUAKE64: bsp2 = 0; break;
		default:
	  Sys_Error("Mod_LoadBrushModel: %s has unsupported version number(%i)",
			mod->name, mod->bspversion);
			break;
	}
	if(com_filesize < (s32)sizeof(dheader_t))
		Host_Error("Mod_LoadBrushModel: %s is too short", mod->name);
	mod_base = (u8 *)header;
	for(s32 i = 0; i < 15; i++){ // the loaders trust these
		lump_t *l = &header->lumps[i];
		if(l->filelen < 0 || (l->filelen && (l->fileofs < 0 ||
				l->fileofs > com_filesize - l->filelen)))
			Host_Error("Mod_LoadBrushModel: lump %d of %s is "
				"outside the file", i, mod->name);
	}
	Mod_LoadVertexes(&header->lumps[3]); // load into heap
	Mod_LoadEdges(&header->lumps[12], bsp2);
	Mod_LoadSurfedges(&header->lumps[13]);
	Mod_LoadEntities(&header->lumps[0]);
	Mod_LoadTextures(&header->lumps[2]);
	Mod_LoadLighting(&header->lumps[8]);
	Mod_LoadPlanes(&header->lumps[1]);
	Mod_LoadTexinfo(&header->lumps[6]);
	Mod_LoadFaces(&header->lumps[7], bsp2);
	Mod_LoadMarksurfaces(&header->lumps[11], bsp2);
	if(mod->bspversion == BSPVERSION && external_vis.value &&
			sv.modelname[0] && !SDL_strcasecmp(loadname, sv.name)){
		Con_DPrintf("trying to open external vis file\n");
		FILE *fvis = Mod_FindVisibilityExternal();
		if(fvis){
			s32 mark = Hunk_LowMark();
			loadmodel->leafs = NULL;
			loadmodel->numleafs = 0;
			Con_DPrintf("found valid external .vis file for map\n");
			loadmodel->visdata = Mod_LoadVisibilityExternal(fvis);
			if(loadmodel->visdata){
				Mod_LoadLeafsExternal(fvis);
			}
			fclose(fvis);
			if(loadmodel->visdata && loadmodel->leafs
				&& loadmodel->numleafs) goto visdone;
			Hunk_FreeToLowMark(mark);
		 Con_DPrintf("External VIS data failed, using standard vis.\n");
		}
	}
	Mod_LoadVisibility(&header->lumps[4]);
	Mod_LoadLeafs(&header->lumps[10], bsp2);
visdone:
	Mod_LoadNodes(&header->lumps[5], bsp2);
	Mod_LoadClipnodes(&header->lumps[9], bsp2);
	Mod_LoadSubmodels(&header->lumps[14]);
	free(mod_lumpbuf); // all lumps are in
	mod_lumpbuf = NULL;
	mod_lumpsize = 0;
	s32 head = mod->submodels[0].headnode[0];
	if(head >= 0 && head < mod->numnodes)
		Mod_GrowNodeBoxes(mod, mod->nodes + head);
	Mod_RelistFaces(mod);
	Mod_FindVisOrphans(mod);
	Mod_MakeHull0();
	mod->numframes = 2; // regular and alternate animation
	Mod_CheckWaterVis();
// johnfitz -- okay, so that i stop getting confused every time i look at this 
// loop, here's how it works: we're looping through the submodels starting at 0.
// Submodel 0 is the main model, so we don't have to worry about clobbering data
// the first time through, since it's the same data. At the end of the loop, we
// create a new copy of the data to use the next time through.
	for(s32 i = 0; i < mod->numsubmodels; i++){
		dmodel_t *bm = &mod->submodels[i];
		mod->hulls[0].firstclipnode = bm->headnode[0];
		for(s32 j = 1; j < MAX_MAP_HULLS; j++){
			mod->hulls[j].firstclipnode = bm->headnode[j];
			mod->hulls[j].lastclipnode = mod->numclipnodes-1;
		}
		mod->firstmodelsurface = bm->firstface;
		mod->nummodelsurfaces = bm->numfaces;
		Mod_SetupFaceTree(mod);
		mod->translucentfaces = 0;
		for(s32 j = 0; j < mod->nummodelsurfaces; j++)
			if(mod->surfaces[mod->firstmodelsurface + j].flags &
					SURF_WINQUAKE_DRAWTRANSLUCENT)
				mod->translucentfaces = 1;
		VectorCopy(bm->maxs, mod->maxs);
		VectorCopy(bm->mins, mod->mins);
		//johnfitz -- calculate rotate bounds and yaw bounds
		f32 radius = RadiusFromBounds(mod->mins, mod->maxs);
		mod->rmaxs[0] = mod->rmaxs[1] = mod->rmaxs[2] = mod->ymaxs[0] =
			mod->ymaxs[1] = mod->ymaxs[2] = radius;
		mod->rmins[0] = mod->rmins[1] = mod->rmins[2] = mod->ymins[0] =
			mod->ymins[1] = mod->ymins[2] = -radius;
//johnfitz -- correct physics cullboxes so that outlying clip brushes on doors
//and stuff are handled right. skip submodel 0 of sv.worldmodel-the actual world
		if(i > 0 || strcmp(mod->name, sv.modelname) != 0){
			VectorCopy(mod->maxs, mod->clipmaxs);
			VectorCopy(mod->mins, mod->clipmins);
		}
		mod->numleafs = bm->visleafs;
		if(i < mod->numsubmodels-1){ // duplicate the basic information
			c8 name[12];
			sprintf(name, "*%i", i+1);
			loadmodel = Mod_FindName(name);
			*loadmodel = *mod;
			strcpy(loadmodel->name, name);
			mod = loadmodel;
		}
	}
}

static SDL_NORETURN void Mod_BadFile()
{
	free(mod_base); // Host_Error won't return to Mod_LoadModel
	Host_Error("%s is truncated or corrupt", loadmodel->name);
}

static void Mod_CheckFile(const void *p, s64 count, s64 size)
{ // alias and sprite files are walked using counts they declare themselves
	if(count < 0 || count * size > mod_end - (const u8 *)p) Mod_BadFile();
}

void *Mod_LoadAliasFrame(void *pin, s32 *pframeindex, s32 numv,
	aliashdr_t *pheader, c8 *name, maliasframedesc_t *frame, s32 recursed){
	// released models can end partway through their frames, e.g. Impel's
	// null.mdl has no data for its only one, so missing bytes read as zero
	static u8 pad[sizeof(daliasframe_t)+MAXALIASVERTS*sizeof(trivertx_t)];
	s64 need = sizeof(daliasframe_t) + numv * sizeof(trivertx_t);
	s64 have = mod_end - (u8 *)pin;
	void *next = have < need ? (void *)mod_end : (u8 *)pin + need;
	if(have < need){
		have = q_max(have, 0);
		Con_DPrintf("%s is missing %d bytes of frame data\n",
				loadmodel->name, (s32)(need - have));
		memset(pad, 0, need);
		memcpy(pad, pin, have);
		pin = pad;
	}
	daliasframe_t *pdaliasframe = (daliasframe_t *) pin;
	SDL_strlcpy(name, pdaliasframe->name, 16);
	if(!recursed){ // a group keeps its own box, which covers all its poses
		frame->firstpose = posenum;
		frame->numposes = 1;
		for(s32 i = 0; i < 3; i++){
			frame->bboxmin.v[i] = pdaliasframe->bboxmin.v[i];
			frame->bboxmax.v[i] = pdaliasframe->bboxmax.v[i];
		}
	}
	if(posenum >= MAXALIASFRAMES) Host_Error(
		"Mod_LoadAliasFrame: model %s has too many poses(max = %d)",
		loadmodel->name, MAXALIASFRAMES);
	trivertx_t *pinframe = (trivertx_t *) (pdaliasframe + 1);
	trivertx_t *pframe = Hunk_AllocName(numv * sizeof(*pframe), loadname);
	*pframeindex = (u8 *) pframe - (u8 *) pheader;
	poseverts[posenum] = pinframe;
	poseofs[posenum] = *pframeindex;
	posenum++;
	// R_AliasCheckBBox trivially accepts by the box, so it has to hold
	// every vertex: jam8's models leave it all zero
	trivertx_t *mn = &frame->bboxmin, *mx = &frame->bboxmax;
	for(s32 j = 0; j < numv; j++){
		pframe[j].lightnormalindex = pinframe[j].lightnormalindex;
		for(s32 k = 0; k < 3; k++){
			u8 v = pframe[j].v[k] = pinframe[j].v[k];
			if(v < mn->v[k]) mn->v[k] = v;
			if(v > mx->v[k]) mx->v[k] = v;
		}
	}
	return next;
}

void *Mod_LoadAliasGroup(void *pin, s32 *pframeindex, s32 numv,
		aliashdr_t *pheader, c8 *name, maliasframedesc_t *frame)
{
	daliasgroup_t group;
	Mod_CheckFile(pin, 1, sizeof(group));
	memcpy(&group, pin, sizeof(group));
	s32 numframes = group.numframes;
	if(numframes < 1 || numframes > MAXALIASFRAMES) Mod_BadFile();
	u8 *pin_intervals = (u8 *)pin + sizeof(group);
	Mod_CheckFile(pin_intervals, numframes, sizeof(daliasinterval_t));
	frame->firstpose = posenum;
	maliasgroup_t *paliasgroup = Hunk_AllocName(sizeof(maliasgroup_t) +
		(numframes - 1) * sizeof(paliasgroup->frames[0]), loadname);
	frame->numposes = numframes;
	for(s32 i = 0; i < 3; i++){
		frame->bboxmin.v[i] = group.bboxmin.v[i];
		frame->bboxmax.v[i] = group.bboxmax.v[i];
	}
	*pframeindex = (u8 *) paliasgroup - (u8 *) pheader;
	f32 *poutintervals = Hunk_AllocName(numframes * sizeof(f32), loadname);
	paliasgroup->intervals = (u8 *) poutintervals - (u8 *) pheader;
	memcpy(poutintervals, pin_intervals, numframes * sizeof(f32));
	frame->interval = poutintervals[0];
	for(s32 i = 0; i < numframes; i++)
		if(poutintervals[i] <= 0.0)
			Sys_Error("Mod_LoadAliasGroup: interval<=0");
	void *ptemp = pin_intervals + numframes * sizeof(daliasinterval_t);
	for(s32 i = 0; i < numframes; i++)
		ptemp = Mod_LoadAliasFrame(ptemp, &paliasgroup->frames[i].frame,
			numv, pheader, name, frame, 1);
	return ptemp;
}

static void Mod_CalcAliasBounds(aliashdr_t *a) // johnfitz -- calculate bounds
{ // of alias model for nonrotated, yawrotated, and fullrotated cases
	for(s32 i = 0; i < 3; i++){ //clear out all data
	    loadmodel->mins[i]=loadmodel->ymins[i]=loadmodel->rmins[i]=999999;
	    loadmodel->maxs[i]=loadmodel->ymaxs[i]=loadmodel->rmaxs[i]=-999999;
	}
	f32 radius = 0;
	f32 yawradius = 0;
	for(s32 i = 0; i < a->numposes; i++) //process verts
		for(s32 j = 0; j < a->numverts; j++){
			vec3_t v;
			for(s32 k = 0; k < 3; k++)
				v[k] = poseverts[i][j].v[k]*pheader->scale[k]
					+pheader->scale_origin[k];
			for(s32 k = 0; k < 3; k++){
			    loadmodel->mins[k] = fmin(loadmodel->mins[k], v[k]);
			    loadmodel->maxs[k] = fmax(loadmodel->maxs[k], v[k]);
			}
			f32 dist = v[0] * v[0] + v[1] * v[1];
			if(yawradius < dist)
				yawradius = dist;
			dist += v[2] * v[2];
			if(radius < dist)
				radius = dist;
		}
	// bounds for yaw-only and fully rotated entities (this tail was missing)
	radius = sqrtf(radius);
	yawradius = sqrtf(yawradius);
	// yaw only turns the model around the vertical axis, so x/y reach at most
	// yawradius and z doesn't change
	for(s32 i = 0; i < 2; i++){
		loadmodel->ymins[i] = -yawradius;
		loadmodel->ymaxs[i] = yawradius;
	}
	loadmodel->ymins[2] = loadmodel->mins[2];
	loadmodel->ymaxs[2] = loadmodel->maxs[2];
	// pitch or roll can swing any vertex anywhere on the sphere of its
	// distance from the origin, so every axis needs the full radius
	for(s32 i = 0; i < 3; i++){
		loadmodel->rmins[i] = -radius;
		loadmodel->rmaxs[i] = radius;
	}
}

bool nameInList(const c8 *list, const c8 *name)
{
	c8 tmp[MAX_QPATH];
	const c8 *s = list;
	while(*s){
		s32 i = 0; // make a copy until the next comma or end of string
		while(*s && *s != ','){
			if(i < MAX_QPATH - 1) tmp[i++] = *s;
			s++;
		}
		tmp[i] = '\0';
		if(!strcmp(name, tmp)) //compare it to the model name
			return 1;
		while(*s == ',')
			s++; // search forwards to next comma or end of string
	}
	return 0;
}

void *Mod_LoadAliasSkin(void *pin, s32 *pskinindex, s32 skinsize,
		aliashdr_t *pheader)
{
	// one padding row on each side, copied from the edge rows, absorbs the
	// rasterizer stepping a texel past the skin (it doesn't clamp s/t)
	Mod_CheckFile(pin, skinsize, 1);
	s32 w = pheader->skinwidth;
	u8 *pskin = (u8 *)Hunk_AllocName(skinsize + 2 * w, loadname) + w;
	u8 *pinskin = (u8 *)pin;
	*pskinindex = (u8 *)pskin - (u8 *)pheader;
	memcpy(pskin, pinskin, skinsize);
	memcpy(pskin - w, pskin, w);
	memcpy(pskin + skinsize, pskin + skinsize - w, w);
	pinskin += skinsize;
	return((void *)pinskin);
}

void *Mod_LoadAliasSkinGroup(void *pin, s32 *pskinindex, s32 skinsize,
		aliashdr_t *pheader)
{
	daliasskingroup_t group;
	Mod_CheckFile(pin, 1, sizeof(group));
	memcpy(&group, pin, sizeof(group));
	s32 numskins = group.numskins;
	if(numskins < 1) Mod_BadFile();
	u8 *pinskinintervals = (u8 *)pin + sizeof(group);
	Mod_CheckFile(pinskinintervals, numskins,
			sizeof(daliasskininterval_t));
	maliasskingroup_t *paliasskingroup =
		Hunk_AllocName(sizeof(maliasskingroup_t) + (numskins - 1) *
				sizeof(paliasskingroup->skindescs[0]),loadname);
	paliasskingroup->numskins = numskins;
	*pskinindex = (u8 *) paliasskingroup - (u8 *) pheader;
	f32 *poutskinintervals = Hunk_AllocName(numskins*sizeof(f32), loadname);
	paliasskingroup->intervals = (u8*)poutskinintervals - (u8*)pheader;
	memcpy(poutskinintervals, pinskinintervals, numskins * sizeof(f32));
	for(s32 i = 0; i < numskins; i++)
		if(poutskinintervals[i] <= 0)
			Sys_Error("Mod_LoadAliasSkinGroup: interval<=0");
	void *ptemp = pinskinintervals +
		numskins * sizeof(daliasskininterval_t);
	for(s32 i = 0; i < numskins; i++)
		ptemp = Mod_LoadAliasSkin(ptemp,
			&paliasskingroup->skindescs[i].skin, skinsize, pheader);
	return ptemp;
}

// Sets the bits of the skin texels with their center on a triangle. What's
// around the triangles can be any color, and dithered sampling steps off them.
// Coordinates are doubled, which makes the centers odd and the vertices even,
// so a row of centers always crosses exactly two edges and never a vertex.
static void Mod_BuildSkinMask(aliashdr_t *pheader, const stvert_t *st,
		const mtriangle_t *tri)
{
	s32 w = pheader->skinwidth, h = pheader->skinheight;
	u8 *mask = Hunk_AllocName((w * h + 7) / 8, loadname);
	pheader->skinmask = mask - (u8 *)pheader;
	for(s32 i = 0; i < pheader->numtris; i++){
		s32 px[3], py[3];
		for(s32 j = 0; j < 3; j++){
			const stvert_t *v = &st[tri[i].vertindex[j]];
			px[j] = (v->s >> 16) * 2;
			py[j] = (v->t >> 16) * 2;
			if(!tri[i].facesfront && (v->onseam & ALIAS_ONSEAM))
				px[j] += w & ~1; // the seam fixup, doubled
		}
		s32 top = q_min(py[0], q_min(py[1], py[2])) / 2;
		s32 bottom = q_max(py[0], q_max(py[1], py[2])) / 2;
		for(s32 y = top; y < bottom; y++){
			s32 cy = y * 2 + 1;
			f64 left = 0, right = 0;
			for(s32 a = 0, b = 2, n = 0; a < 3; b = a++){
				if((py[a] < cy) == (py[b] < cy))
					continue;
				f64 x = px[a] + (f64)(px[b] - px[a]) *
					(cy - py[a]) / (py[b] - py[a]);
				if(!n++) left = right = x;
				else if(x < left) left = x;
				else right = x > right ? x : right;
			}
			s32 x1 = floor((right - 1) / 2);
			if(x1 >= w) x1 = w - 1;
			for(s32 x = ceil((left - 1) / 2); x <= x1; x++){
				s32 t = y * w + x;
				mask[t >> 3] |= 1 << (t & 7);
			}
		}
	}
}

void Mod_LoadAliasModel(model_t *mod, void *buffer)
{
	// a skin whose size isn't a multiple of 4 leaves everything after it
	// misaligned, so all past the header is copied out, not read in place
	stvert_t *pstverts;
	mtriangle_t *ptri;
	u8 *pskintype, *pinstverts, *pintriangles, *pframetype;
	maliasskindesc_t *pskindesc;
	s32 start = Hunk_LowMark();
	mdl_t *pinmodel = buffer;
	Mod_CheckFile(pinmodel, 1, sizeof(*pinmodel));
	s32 version = pinmodel->version;
	if(version != ALIAS_VERSION) Host_Error(
	     "Mod_LoadAliasModel: %s has wrong version number(%d should be %d)",
				mod->name, version, ALIAS_VERSION);
	// size and pmodel below are built from these, so check them first
	s32 numframes = pinmodel->numframes;
	s32 numverts = pinmodel->numverts;
	s32 numtris = pinmodel->numtris;
	s32 numskins = pinmodel->numskins;
	if(numverts <= 0) Host_Error(
	    "Mod_LoadAliasModel: model %s has no vertices", mod->name);
	if(numverts > MAXALIASVERTS) Host_Error(
	    "Mod_LoadAliasModel: %s has too many vertices(%d, max = %d)",
	    mod->name, numverts, MAXALIASVERTS);
	if(numtris <= 0) Host_Error(
	    "Mod_LoadAliasModel: model %s has no triangles", mod->name);
	if(numtris > MAXALIASTRIS) Host_Error(
	    "Mod_LoadAliasModel: %s has too many triangles(%d, max = %d)",
	    mod->name, numtris, MAXALIASTRIS);
	if(numframes < 1 || numframes > MAXALIASFRAMES) Host_Error(
	    "Mod_LoadAliasModel: Invalid # of frames: %d", numframes);
	if(numskins < 1) Host_Error(
	    "Mod_LoadAliasModel: Invalid # of skins: %d", numskins);
	if(pinmodel->skinwidth < 1 || pinmodel->skinheight < 1) Mod_BadFile();
	Mod_CheckFile(pinmodel + 1, pinmodel->skinwidth, pinmodel->skinheight);
	// allocate space for a working header, plus all the data except the
	// frames, skin and group info
	s32 size = sizeof(aliashdr_t) + sizeof(mdl_t)
		+ (numframes - 1) * sizeof(pheader->frames[0])
		+ numverts * sizeof(stvert_t) + numtris * sizeof(mtriangle_t);
	pheader = (aliashdr_t *)Hunk_AllocName(size, loadname);
	mdl_t *pmodel = (mdl_t*)((u8*)&pheader[1]
			+ (numframes-1)*sizeof(pheader->frames[0]));
	mod->flags = pinmodel->flags & (0xFF | MF_HOLEY); // the rest are ours
	// endian-adjust and copy the data, starting with the alias model header
	pmodel->boundingradius = pinmodel->boundingradius;
	pmodel->numskins = numskins;
	pmodel->skinwidth = pheader->skinwidth =pinmodel->skinwidth;
	pmodel->skinheight=pheader->skinheight=pinmodel->skinheight;
	if(pheader->skinheight > MAX_LBM_HEIGHT) Con_DPrintf(
		"Mod_LoadAliasModel: model %s has a skin taller than %d",
			mod->name, MAX_LBM_HEIGHT);
	pmodel->numverts = pheader->numverts = numverts;
	pmodel->numtris = pheader->numtris = numtris;
	pmodel->numframes = pheader->numframes = numframes;
	pmodel->size = pinmodel->size * ALIAS_BASE_SIZE_RATIO;
	mod->synctype = (synctype_t)(s32)(pinmodel->synctype);
	mod->numframes = pheader->numframes;
	for(s32 i = 0; i < 3; i++){
		pmodel->scale[i] = pheader->scale[i] =
			pinmodel->scale[i];
		pmodel->scale_origin[i] = pheader->scale_origin[i] =
			pinmodel->scale_origin[i];
	}
	if(pmodel->skinwidth & 0x03)
	    Con_DPrintf("Mod_LoadAliasModel: skinwidth not multiple of 4\n");
	pheader->model = (u8 *)pmodel - (u8 *)pheader;
	s32 skinsize = pmodel->skinheight * pmodel->skinwidth; // load the skins
	pskintype = (u8 *)&pinmodel[1];
	Mod_CheckFile(pskintype, numskins,
			sizeof(daliasskintype_t) + skinsize);
	pskindesc = Hunk_AllocName(numskins*sizeof(maliasskindesc_t), loadname);
	pheader->skindesc = (u8 *)pskindesc - (u8 *)pheader;
	for(s32 i = 0; i < numskins; i++){
		daliasskintype_t skintype;
		Mod_CheckFile(pskintype, 1, sizeof(skintype));
		memcpy(&skintype, pskintype, sizeof(skintype));
		pskintype += sizeof(skintype);
		pskindesc[i].type = skintype.type;
		if(skintype.type == ALIAS_SKIN_SINGLE){
			pskintype = Mod_LoadAliasSkin(pskintype,
				&pskindesc[i].skin, skinsize, pheader);
		}else{
			pskintype = Mod_LoadAliasSkinGroup(pskintype,
				&pskindesc[i].skin, skinsize, pheader);
		}
	}
	pstverts = (stvert_t *)&pmodel[1]; // set base s and t vertices
	pinstverts = pskintype;
	Mod_CheckFile(pinstverts, numverts, sizeof(stvert_t));
	pheader->stverts = (u8 *)pstverts - (u8 *)pheader;
	s32 stclamped = 0;
	for(s32 i = 0; i < pheader->numverts; i++){
		stvert_t in;
		memcpy(&in, pinstverts + i * sizeof(in), sizeof(in));
		// some exporters write 1, which would read as ALIAS_LEFT_CLIP
		pstverts[i].onseam = in.onseam ? ALIAS_ONSEAM : 0;
		// the rasterizer doesn't wrap, so keep s and t on the skin
		s32 s = CLAMP(0, in.s, pmodel->skinwidth-1);
		s32 t = CLAMP(0, in.t, pmodel->skinheight-1);
		stclamped |= s != in.s || t != in.t;
		// put s and t in 16.16 format
		pstverts[i].s = s << 16;
		pstverts[i].t = t << 16;
	}
	if(stclamped)
		Con_DPrintf("Mod_LoadAliasModel: %s has texture coordinates "
			"outside its skin\n", mod->name);
	ptri = (mtriangle_t *)&pstverts[pmodel->numverts];//set up the triangles
	pintriangles = pinstverts + numverts * sizeof(stvert_t);
	Mod_CheckFile(pintriangles, numtris, sizeof(dtriangle_t));
	pheader->triangles = (u8 *)ptri - (u8 *)pheader;
	for(s32 i = 0; i<pheader->numtris ; i++){
		dtriangle_t in;
		memcpy(&in, pintriangles + i * sizeof(in), sizeof(in));
		ptri[i].facesfront = in.facesfront;
		for(s32 j = 0; j < 3; j++){
			s32 v = in.vertindex[j];
			// the renderer indexes its vertex arrays with these
			if(v < 0 || v >= numverts) Mod_BadFile();
			ptri[i].vertindex[j] = v;
		}
	}
	Mod_BuildSkinMask(pheader, pstverts, ptri);
	posenum = 0; // load the frames
	pframetype = pintriangles + numtris * sizeof(dtriangle_t);
	for(s32 i = 0; i < numframes; i++){
		daliasframetype_t frametype = {ALIAS_SINGLE}; // if missing
		if(mod_end - pframetype >= (s64)sizeof(frametype))
			memcpy(&frametype, pframetype, sizeof(frametype));
		pframetype += sizeof(frametype);
		if(frametype.type == ALIAS_SINGLE)
			pframetype = Mod_LoadAliasFrame(
				pframetype, &pheader->frames[i].frame,
				pmodel->numverts, pheader,
				pheader->frames[i].name, &pheader->frames[i],0);
		else pframetype = Mod_LoadAliasGroup(
				pframetype, &pheader->frames[i].frame,
				pmodel->numverts, pheader,
				pheader->frames[i].name, &pheader->frames[i]);
	}
	pheader->numposes = posenum;
	// frames and poses only line up when there are no frame groups, so
	// the renderer looks poses up through this table
	s32 *pposeofs = Hunk_AllocName(posenum * sizeof(s32), loadname);
	memcpy(pposeofs, poseofs, posenum * sizeof(s32));
	pheader->posedata = (u8 *)pposeofs - (u8 *)pheader;
	mod->type = mod_alias;
	if(nameInList(r_nolerp_list.string, mod->name))
		mod->flags |= MOD_NOLERP;
	Mod_CalcAliasBounds(pheader); //johnfitz
	if(Hunk_Restart(start)){ // pheader's offsets can't cross segments
		Mod_LoadAliasModel(mod, buffer);
		return;
	}
	// move the complete, relocatable alias model to the cache
	s32 end = Hunk_LowMark();
	s32 total = end - start - (s32)sizeof(hunk_t); // pheader follows one
	Cache_Alloc(&mod->cache, total, loadname);
	if(!mod->cache.data) return;
	memcpy(mod->cache.data, pheader, total);
	Hunk_FreeToLowMark(start);
}

void *Mod_LoadSpriteFrame(void *pin, mspriteframe_t **ppframe)
{
	s32 width, height, size, origin[2];
	dspriteframe_t inframe; // after a frame of odd size it's misaligned
	Mod_CheckFile(pin, 1, sizeof(inframe));
	memcpy(&inframe, pin, sizeof(inframe));
	u8 *pixels = (u8 *)pin + sizeof(inframe);
	width = inframe.width;
	height = inframe.height;
	if(width < 0 || height < 0) Mod_BadFile();
	Mod_CheckFile(pixels, width, height);
	size = width * height;
	mspriteframe_t *pspriteframe = Hunk_AllocName(sizeof(mspriteframe_t) +
			size, loadname);
	memset(pspriteframe, 0, sizeof(mspriteframe_t) + size);
	*ppframe = pspriteframe;
	pspriteframe->width = width;
	pspriteframe->height = height;
	origin[0] = inframe.origin[0];
	origin[1] = inframe.origin[1];
	pspriteframe->up = origin[1];
	pspriteframe->down = origin[1] - height;
	pspriteframe->left = origin[0];
	pspriteframe->right = width + origin[0];
	memcpy(&pspriteframe->pixels[0], pixels, size);
	return pixels + size;
}

void *Mod_LoadSpriteGroup(void *pin, mspriteframe_t **ppframe)
{
	dspritegroup_t group;
	Mod_CheckFile(pin, 1, sizeof(group));
	memcpy(&group, pin, sizeof(group));
	s32 numframes = group.numframes;
	if(numframes < 1) Mod_BadFile();
	u8 *pin_intervals = (u8 *)pin + sizeof(group);
	Mod_CheckFile(pin_intervals, numframes, sizeof(dspriteinterval_t));
	mspritegroup_t *pspritegroup = Hunk_AllocName(sizeof(mspritegroup_t) +
		(numframes - 1) * sizeof(pspritegroup->frames[0]), loadname);
	pspritegroup->numframes = numframes;
	*ppframe = (mspriteframe_t *) pspritegroup;
	f32 *poutintervals = Hunk_AllocName(numframes*sizeof(f32),loadname);
	pspritegroup->intervals = poutintervals;
	memcpy(poutintervals, pin_intervals, numframes * sizeof(f32));
	for(s32 i = 0; i < numframes; i++)
		if(poutintervals[i] <= 0.0)
			Sys_Error("Mod_LoadSpriteGroup: interval<=0");
	void *ptemp = pin_intervals + numframes * sizeof(dspriteinterval_t);
	for(s32 i = 0; i < numframes; i++)
		ptemp = Mod_LoadSpriteFrame(ptemp, &pspritegroup->frames[i]);
	return ptemp;
}

void Mod_LoadSpriteModel(model_t *mod, void *buffer)
{
	dsprite_t *pin = (dsprite_t *) buffer;
	Mod_CheckFile(pin, 1, sizeof(*pin));
	s32 version = pin->version;
	if(version != SPRITE_VERSION)
		Sys_Error("%s has wrong version number " "(%i should be %i)",
				mod->name, version, SPRITE_VERSION);
	s32 numframes = pin->numframes;
	if(numframes < 1) Host_Error(
		"Mod_LoadSpriteModel: Invalid # of frames: %d\n", numframes);
	Mod_CheckFile(pin + 1, numframes,
		sizeof(dspriteframetype_t) + sizeof(dspriteframe_t));
	msprite_t *psprite;
	s32 size = sizeof(msprite_t) + (numframes - 1)*sizeof(psprite->frames);
	psprite = Hunk_AllocName(size, loadname);
	mod->cache.data = psprite;
	psprite->type = pin->type;
	psprite->maxwidth = pin->width;
	psprite->maxheight = pin->height;
	psprite->beamlength = pin->beamlength;
	mod->synctype = (s32)(pin->synctype);
	psprite->numframes = numframes;
	mod->mins[0] = mod->mins[1] = -psprite->maxwidth / 2;
	mod->maxs[0] = mod->maxs[1] = psprite->maxwidth / 2;
	mod->mins[2] = -psprite->maxheight / 2;
	mod->maxs[2] = psprite->maxheight / 2;
	// load the frames
	mod->numframes = numframes;
	mod->flags = 0;
	u8 *pframetype = (u8 *)(pin + 1);
	for(s32 i = 0; i < numframes; i++){
		dspriteframetype_t frametype; // misaligned after an odd frame
		Mod_CheckFile(pframetype, 1, sizeof(frametype));
		memcpy(&frametype, pframetype, sizeof(frametype));
		pframetype += sizeof(frametype);
		psprite->frames[i].type = frametype.type;
		if(frametype.type == SPR_SINGLE){
			pframetype = Mod_LoadSpriteFrame(pframetype,
					&psprite->frames[i].frameptr);
		}else{
			pframetype = Mod_LoadSpriteGroup(pframetype,
					&psprite->frames[i].frameptr);
		}
	}
	mod->type = mod_sprite;
}

static void Mod_Print()
{
	Con_SafePrintf("Cached models:\n");
	s32 i = 0;
	model_t *mod = mod_known;
	for(; i < mod_numknown; i++, mod++)
		Con_SafePrintf("%8p : %s\n", mod->cache.data, mod->name);
	Con_Printf("%i models\n",mod_numknown);
}
