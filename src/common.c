// Copyright(C) 1996-2001 Id Software, Inc.
// Copyright(C) 2002-2009 John Fitzgibbons and others
// Copyright(C) 2010-2014 QuakeSpasm developers
// GPLv3 See LICENSE for details.
// common.c -- misc functions used in client and server
#include "quakedef.h"

/* All of Quake's data access is through a hierchal file system, but the
contents of the file system can be transparently merged from several sources.

The "base directory" is the path to the directory holding the quake.exe and all
game directories. The sys_ files pass this to host_init in quakeparms_t->basedir
This can be overridden with the "-basedir" command line parm to allow code
debugging in a different directory. The base directory is only used during
filesystem initialization.

The "game directory" is the first tree on the search path and directory that all
generated files(savegames, screenshots, demos, config files) will be saved to.
This can be overridden with the "-game" command line parameter. The game
directory can never be changed while quake is executing. This is a precacution
against having a malicious server instruct clients to write files over areas
they shouldn't. */

typedef struct{ // on-disk pakfile
	c8 name[56];
	s32 filepos, filelen;
} dpackfile_t;
typedef struct{
	c8 id[4];
	s32 dirofs;
	s32 dirlen;
} dpackheader_t;
typedef struct{
	c8 *key;
	c8 *value;
} locentry_t;
typedef struct{
	s32 numentries;
	s32 maxnumentries;
	s32 numindices;
	u32 *indices;
	locentry_t *entries;
	c8 *text;
} localization_t;
static searchpath_t *com_base_searchpaths;
static bool com_modified; // set 1 if using non-id files
static cache_user_t *loadcache;
static localization_t localization;
static bool fitzmode;
static c8 *com_cmdline = "";

void COM_CloseFile(s32 h);
void ClearLink(link_t *l){ l->prev = l->next = l; } // used for new headnodes
void RemoveLink(link_t *l){ l->next->prev = l->prev; l->prev->next = l->next;}

void InsertLinkBefore(link_t *l, link_t *before)
{
	l->next = before;
	l->prev = before->prev;
	l->prev->next = l;
	l->next->prev = l;
}

//Returns the number of bytes needed to encode the codepoint
//using UTF-8(max 4), or 0 for an invalid code point
size_t UTF8_CodePointLength(u32 codepoint)
{
	if(codepoint < 0x80)return 1;
	if(codepoint < 0x800)return 2;
	if(codepoint < 0x10000)return 3;
	if(codepoint < 0x110000)return 4;
	return 0;
}

//Writes a single Unicode code point using UTF-8
//Returns the number of bytes written(up to 4),
//or 0 on error(overflow or invalid code point)
size_t UTF8_WriteCodePoint(c8 *dst, size_t maxbytes, u32 codepoint)
{
	if(!maxbytes)return 0;
	if(codepoint < 0x80){
		dst[0] = (c8)codepoint;
		return 1;
	}
	if(codepoint < 0x800){
		if(maxbytes < 2)return 0;
		dst[0] = 0xC0 | (codepoint >> 6);
		dst[1] = 0x80 | (codepoint & 63);
		return 2;
	}
	if(codepoint < 0x10000){
		if(maxbytes < 3)return 0;
		dst[0] = 0xE0 | (codepoint >> 12);
		dst[1] = 0x80 | ((codepoint >> 6) & 63);
		dst[2] = 0x80 | (codepoint & 63);
		return 3;
	}
	if(codepoint < 0x110000){
		if(maxbytes < 4)return 0;
		dst[0] = 0xF0 | (codepoint >> 18);
		dst[1] = 0x80 | ((codepoint >> 12) & 63);
		dst[2] = 0x80 | ((codepoint >> 6) & 63);
		dst[3] = 0x80 | (codepoint & 63);
		return 4;
	}
	return 0;
}

//Converts a string from Quake encoding to UTF-8
//Returns the number of written characters(including the NUL terminator) if a
//valid output buffer is provided(dst is non-NULL, maxbytes > 0), or the total
//amount of space necessary to encode the entire src string if dst is NULL and
//maxbytes is 0.
size_t UTF8_FromQuake(c8 *dst, size_t maxbytes, const c8 *src)
{
static const uint32_t qchar_to_unicode[256] = {
183,  0,   0,   0,   0,  183, 0,   0,   0,   0,  '\n',9632,' ', 9654, 183, 183,
12314,12315,'0','1','2', '3', '4', '5', '6', '7', '8', '9', 183, '-', '-', '-',
' ', '!', '"', '#', '$', '%', '&', '\'','(', ')', '*', '+', ',', '-', '.', '/',
'0', '1', '2', '3', '4', '5', '6', '7', '8', '9', ':', ';', '<', '=', '>', '?',
'@', 'A', 'B', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'J', 'K', 'L', 'M', 'N', 'O',
'P', 'Q', 'R', 'S', 'T', 'U', 'V', 'W', 'X', 'Y', 'Z', '[', '\\',']', '^', '_',
'`', 'a', 'b', 'c', 'd', 'e', 'f', 'g', 'h', 'i', 'j', 'k', 'l', 'm', 'n', 'o',
'p', 'q', 'r', 's', 't', 'u', 'v', 'w', 'x', 'y', 'z', '{', '|', '}', '~',8592,
'-', '-', '-', '-', 0,  8226, 0,  0,  0,  0,  '\n', 9632, ' ', 9654, 8226,8226,
12314,12315,'0','1','2', '3', '4', '5', '6', '7', '8', '9', 8226,'-', '-', '-',
' ', '!', '"', '#', '$', '%', '&', '\'','(', ')', '*', '+', ',', '-', '.', '/',
'0', '1', '2', '3', '4', '5', '6', '7', '8', '9', ':', ';', '<', '=', '>', '?',
'@', 'A', 'B', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'J', 'K', 'L', 'M', 'N', 'O',
'P', 'Q', 'R', 'S', 'T', 'U', 'V', 'W', 'X', 'Y', 'Z', '[', '\\',']', '^', '_',
'`', 'a', 'b', 'c', 'd', 'e', 'f', 'g', 'h', 'i', 'j', 'k', 'l', 'm', 'n', 'o',
'p', 'q', 'r', 's', 't', 'u', 'v', 'w', 'x', 'y', 'z', '{', '|', '}', '~',8592};
	size_t i, j, written;
	if(!maxbytes){
		if(dst) return 0; // error
		for(i = 0, j = 0; src[i]; i++){
			u32 codepoint = qchar_to_unicode[(u8)src[i]];
			if(codepoint)
				j += UTF8_CodePointLength(codepoint);
		}
		return j + 1; // include terminator
	}
	--maxbytes;
	for(i = 0, j = 0; j < maxbytes && src[i]; i++){
		u32 codepoint = qchar_to_unicode[(u8)src[i]];
		if(!codepoint)
			continue;
		written = UTF8_WriteCodePoint(dst + j, maxbytes - j, codepoint);
		if(!written)
			break;
		j += written;
	}
	dst[j++] = '\0';
	return j;
}

void MSG_WriteChar(sizebuf_t *sb, s32 c)
{ // Handles u8 ordering and avoids alignment errors
	u8 *buf = (u8 *) SZ_GetSpace(sb, 1);
	buf[0] = c;
}

void MSG_WriteByte(sizebuf_t *sb, s32 c)
{
	u8 *buf = (u8 *) SZ_GetSpace(sb, 1);
	buf[0] = c;
}

void MSG_WriteShort(sizebuf_t *sb, s32 c)
{
	u8 *buf = (u8 *) SZ_GetSpace(sb, 2);
	buf[0] = c&0xff;
	buf[1] = c>>8;
}

void MSG_WriteLong(sizebuf_t *sb, s32 c)
{
	u8 *buf = (u8 *) SZ_GetSpace(sb, 4);
	buf[0] = c&0xff;
	buf[1] = (c>>8)&0xff;
	buf[2] = (c>>16)&0xff;
	buf[3] = c>>24;
}

void MSG_WriteFloat(sizebuf_t *sb, f32 f) { SZ_Write(sb, &f, 4); }

void MSG_WriteString(sizebuf_t *sb, const c8 *s)
{
	if(!s) SZ_Write(sb, "", 1);
	else SZ_Write(sb, s, strlen(s)+1);
}

void MSG_WriteCoord16(sizebuf_t *sb, f32 f)
{ //johnfitz -- original behavior, 13.3 fixed point coords, max range +-4096
	MSG_WriteShort(sb, Q_rint(f*8));
}

void MSG_WriteCoord24(sizebuf_t *sb, f32 f)
{ //johnfitz -- 16.8 fixed point coords, max range +-32768
	MSG_WriteShort(sb, Q_ftoi(f));
	MSG_WriteByte(sb, Q_ftoi(f*255)%255);
}

void MSG_WriteCoord(sizebuf_t *sb, f32 f, u32 flags)
{
	if(flags & PRFL_FLOATCOORD)      MSG_WriteFloat(sb, f);
	else if(flags & PRFL_INT32COORD) MSG_WriteLong(sb, Q_rint(f * 16));
	else if(flags & PRFL_24BITCOORD) MSG_WriteCoord24(sb, f);
	else if(flags & PRFL_TRUNCATE) MSG_WriteShort(sb, Q_ftoi(f * 8));
	else MSG_WriteCoord16(sb, f);
}

void MSG_WriteAngle(sizebuf_t *sb, f32 f, u32 flags)
{
	if(flags & PRFL_FLOATANGLE)
		MSG_WriteFloat(sb, f);
	else if(flags & PRFL_SHORTANGLE)
		MSG_WriteShort(sb, Q_rint(f * 65536.0 / 360.0) & 65535);
	else if(flags & PRFL_TRUNCATE)
		MSG_WriteByte(sb, (s64)Q_ftoi(f) * 256 / 360 & 255);
	else MSG_WriteByte(sb, Q_rint(f * 256.0 / 360.0) & 255);
}
void MSG_WriteAngle16(sizebuf_t *sb, f32 f, u32 flags)
{ //johnfitz -- for PROTOCOL_FITZQUAKE
	if(flags & PRFL_FLOATANGLE)
		MSG_WriteFloat(sb, f);
	else MSG_WriteShort(sb, Q_rint(f * 65536.0 / 360.0) & 65535);
}

void MSG_BeginReading(){ msg_readcount = 0; msg_badread = 0; }

s32 MSG_ReadChar()
{ // returns -1 and sets msg_badread if no more characters are available
	if(msg_readcount+1 > net_message.cursize){
		msg_badread = 1;
		return -1;
	}
	s32 c = (s8)net_message.data[msg_readcount];
	msg_readcount++;
	return c;
}

s32 MSG_ReadByte()
{
	if(msg_readcount+1 > net_message.cursize){
		msg_badread = 1;
		return -1;
	}
	s32 c = (u8)net_message.data[msg_readcount];
	msg_readcount++;
	return c;
}

s32 MSG_ReadShort()
{
	if(msg_readcount+2 > net_message.cursize){
		msg_badread = 1;
		return -1;
	}
	s32 c = (s16)(net_message.data[msg_readcount]
			+ (net_message.data[msg_readcount+1]<<8));
	msg_readcount += 2;
	return c;
}

s32 MSG_ReadLong()
{
	if(msg_readcount+4 > net_message.cursize){
		msg_badread = 1;
		return -1;
	}
	s32 c = net_message.data[msg_readcount]
		+ (net_message.data[msg_readcount+1]<<8)
		+ (net_message.data[msg_readcount+2]<<16)
		+ ((u32)net_message.data[msg_readcount+3]<<24);
	msg_readcount += 4;
	return c;
}

f32 MSG_ReadFloat()
{
	f32 f;
	memcpy(&f, net_message.data + msg_readcount, 4);
	msg_readcount += 4;
	return f;
}

const c8 *MSG_ReadString()
{ // read to its end: what doesn't fit is dropped, as left in the message
  // it was read as the next messages ("Illegible server message")
	static c8 string[2048];
	size_t l = 0;
	for(s32 c; (c = MSG_ReadByte()) != -1 && c;)
		if(l < sizeof(string) - 1) string[l++] = c;
	string[l] = 0;
	return string;
}

f32 MSG_ReadCoord16()
{ //johnfitz -- original behavior, 13.3 fixed point coords, max range +-4096
	return MSG_ReadShort() * (1.0/8);
}

f32 MSG_ReadCoord24()
{ //johnfitz -- 16.8 fixed point coords, max range +-32768
	return MSG_ReadShort() + MSG_ReadByte() * (1.0/255);
}


f32 MSG_ReadCoord(u32 flags)
{
	if(flags & PRFL_FLOATCOORD)      return MSG_ReadFloat();
	else if(flags & PRFL_INT32COORD) return MSG_ReadLong() * (1.0 / 16.0);
	else if(flags & PRFL_24BITCOORD) return MSG_ReadCoord24();
	else return MSG_ReadCoord16();
}

f32 MSG_ReadAngle(u32 flags)
{
	if(flags & PRFL_FLOATANGLE)      return MSG_ReadFloat();
	else if(flags & PRFL_SHORTANGLE) return MSG_ReadShort() * (360.0/65536);
	else return MSG_ReadChar() * (360.0 / 256);
}


f32 MSG_ReadAngle16(u32 flags)
{ //johnfitz -- for PROTOCOL_FITZQUAKE
	if(flags & PRFL_FLOATANGLE)
		return MSG_ReadFloat(); // make sure
	else return MSG_ReadShort() * (360.0 / 65536);
}

void SZ_Alloc(sizebuf_t *buf, s32 startsize)
{
	if(startsize < 256) startsize = 256;
	buf->data = (u8 *) Hunk_AllocName(startsize, "sizebuf");
	buf->maxsize = startsize;
	buf->cursize = 0;
}

void SZ_Clear(sizebuf_t *buf){ buf->cursize = 0; }

void *SZ_GetSpace(sizebuf_t *buf, s32 length)
{
	if(buf->cursize + length > buf->maxsize){
		if(!buf->allowoverflow)
		Host_Error("SZ_GetSpace: overflow without allowoverflow set");
		if(length > buf->maxsize)
		Sys_Error("SZ_GetSpace: %i is > full buffer size", length);
		buf->overflowed = 1;
		Con_Printf("SZ_GetSpace: overflow\n");
		SZ_Clear(buf);
	}
	void *data = buf->data + buf->cursize;
	buf->cursize += length;
	return data;
}

void SZ_Write(sizebuf_t *buf, const void *data, s32 length)
{ memcpy(SZ_GetSpace(buf,length),data,length); }

void SZ_Print(sizebuf_t *buf, const c8 *data)
{
	s32 len = strlen(data) + 1;
	if(buf->data[buf->cursize-1]) // no trailing 0
		memcpy((u8*)SZ_GetSpace(buf, len), data, len);
	else // write over trailing 0
		memcpy((u8*)SZ_GetSpace(buf, len-1) - 1, data, len);
}

s32 COM_WordLength(const c8 *text)
{
	const c8 *start = text;
	while(*text && !isspace(*text))
		text++;
	return text - start;
}

// Advances text by as much as possible until the maxchars limit is hit,
// avoiding splitting words if possible. Returns the length of the consumed
// text, excluding a potential trailing space or newline.
s32 COM_AdvanceLineWrapped(const c8 **text, s32 maxchars)
{
	const c8 *str = *text;
	s32 i = 0;
	for(; i < maxchars && str[i];){
		if(str[i] == '\n'){
			*text += i + 1;
			return i;
		}
		// new word
		if(!isspace(str[i]) && (i == 0 || isspace(str[i - 1]))){
			s32 len = COM_WordLength(str + i);
			// split word if longer than given limit
			if(len > maxchars){
				*text += maxchars;
				return maxchars;
			}
			// not enough space left? push word to next line
			if(i + len > maxchars){
				*text += i;
				return i;
			}
			i += len; // word fits, continue
		}
		else i++;
	}
	// avoid starting next line with a space
	*text += i + (isspace(str[i]) ? 1 : 0);
	return i;
}

// Copies src to dst by word-wrapping lines longer than maxcols, preserving
// existing linefeeds. If maxcols <= 0 no wrapping is performed(plain string
// copy). dst is always NUL terminated if dstsize > 0.
void COM_WordWrap(c8 *dst, const c8 *src, s32 dstsize, s32 maxcols)
{
	s32 ofs;
	if(maxcols <= 0){
		SDL_strlcpy(dst, src, dstsize);
		return;
	}
	if(!dstsize) return;
	--dstsize; // reserve space for terminating NUL
	ofs = 0;
	while(*src){
		const c8 *start = src;
		s32 len = (s32)COM_AdvanceLineWrapped(&src, maxcols);
		s32 remaining = dstsize - ofs;
		len = q_min(len, remaining);
		memcpy(dst + ofs, start, len);
		ofs += len;
		if(ofs + 1 < dstsize && *src)
			dst[ofs++] = '\n';
	}
	dst[ofs++] = '\0';
}

const c8 *COM_SkipPath(const c8 *pathname)
{
	const c8 *last = pathname;
	while(*pathname){
		if(*pathname == '/')
			last = pathname + 1;
		pathname++;
	}
	return last;
}

void COM_StripExtension(const c8 *in, c8 *out, size_t outsize)
{
	if(!*in){
		*out = '\0';
		return;
	}
	if(in != out) // copy when not in-place editing
		SDL_strlcpy(out, in, outsize);
	s32 length = (s32)strlen(out) - 1;
	while(length > 0 && out[length] != '.'){
		--length;
		if(out[length] == '/' || out[length] == '\\')
			return; // no extension
	}
	if(length > 0) out[length] = '\0';
}

const c8 *COM_FileGetExtension(const c8 *in)
{ // COM_FileGetExtension - doesn't return NULL
	const c8 *src;
	size_t len = strlen(in);
	if(len < 2) // nothing meaningful
		return "";
	src = in + len - 1;
	while(src != in && src[-1] != '.')
		src--;
	if(src == in || strchr(src, '/') != NULL || strchr(src, '\\') != NULL)
		return ""; // no extension, or parent directory has a dot 
	return src;
}

void COM_FileBase(const c8 *in, c8 *out, size_t outsize)
{ // take 'somedir/otherdir/filename.ext', write only 'filename' to the output
	const c8 *s = in;
	const c8 *slash = in;
	const c8 *dot = NULL;
	while(*s){
		if(*s == '/' || *s == '\\')
			slash = s + 1;
		if(*s == '.')
			dot = s;
		s++;
	}
	if(dot == NULL) dot = s;
	if(dot - slash < 2) SDL_strlcpy(out, "?model?", outsize);
	else{
		size_t len = dot - slash;
		if(len >= outsize)
			len = outsize - 1;
		memcpy(out, slash, len);
		out[len] = '\0';
	}
}

void COM_AddExtension(c8 *path, const c8 *extension, size_t len)
{ // if path extension != .EXT, append it(extension should include leading '.')
	if(strcmp(COM_FileGetExtension(path), extension + 1) != 0)
		SDL_strlcat(path, extension, len);
}

// Parse a token out of a string
// The mode argument controls how overflow is handled:
// - CPE_NOTRUNC: return NULL(abort parsing)
// - CPE_ALLOWTRUNC: truncate com_token(ignore extra characters in this token)
// com_token holds a save's longest value: 1023 characters, all doubled
const c8 *COM_ParseEx(const c8 *data, cpe_mode mode)
{
	s32 len = 0;
	com_token[0] = 0;
	s32 c; // keep here for OpenBSD
	if(!data) return NULL;
skipwhitespace:
	while((c = *data) <= ' '){
		if(c == 0) return NULL; // end of file
		data++;
	}
	if(c == '/' && data[1] == '/'){ // skip // comments
		while(*data && *data != '\n') data++;
		goto skipwhitespace;
	}
	if(c == '/' && data[1] == '*'){ // skip /*..*/ comments
		data += 2;
		while(*data && !(*data == '*' && data[1] == '/')) data++;
		if(*data) data += 2;
		goto skipwhitespace;
	}
	if(c == '\"'){ // handle quoted strings specially
		data++;
		while(1){
			if((c = *data) != 0) ++data;
			if(c == '\"' || !c){ com_token[len] = 0; return data; }
			if((u64)len<Q_COUNTOF(com_token)-1)com_token[len++] = c;
			else if(mode == CPE_NOTRUNC) return NULL;
		}
	} // parse single characters
	if(c == '{' || c == '}'|| c == '('|| c == ')' || c == '\'' || c == ':'){
		if((u64)len < Q_COUNTOF(com_token) - 1) com_token[len++] = c;
		else if(mode == CPE_NOTRUNC) return NULL;
		com_token[len] = 0;
		return data+1;
	}
	do{ // parse a regular word
		if((u64)len < Q_COUNTOF(com_token) - 1) com_token[len++] = c;
		else if(mode == CPE_NOTRUNC) return NULL;
		data++;
		c = *data;
		if(c == '{'||c == '}'||c== '('||c == ')'||c == '\'') break;
	}while(c > 32);
	com_token[len] = 0;
	return data;
}

const c8 *COM_Parse(const c8 *data)
{ // Parse a token out of a string, return NULL in case of overflow
	return COM_ParseEx(data, CPE_NOTRUNC);
}

// Reads an entity's next pair into key[128] and value[4096], false at its
// closing brace or on bad data. Leading '_' and trailing spaces leave the key
bool COM_ParseEntityPair(const c8 **data, c8 *key, c8 *value)
{
	*data = COM_Parse(*data);
	if(!*data || com_token[0] == '}') return 0;
	SDL_strlcpy(key, com_token + (com_token[0] == '_'), 128);
	while(key[0] && key[strlen(key)-1] == ' ')
		key[strlen(key)-1] = 0;
	*data = COM_ParseEx(*data, CPE_ALLOWTRUNC);
	if(!*data) return 0;
	SDL_strlcpy(value, com_token, 4096);
	return 1;
}

s32 COM_CheckParm(const c8 *parm) // Returns the position(1 to argc-1) in the
{ // program's argument list where given parameter apears, or 0 if not present
	for(s32 i = 1; i < com_argc; i++){
		if(!com_argv[i]) continue;
		if(!strcmp(parm,com_argv[i])) return i;
	}
	return 0;
}

s16 s16swap(s16 l)
{
	u8 b1 = l&255;
	u8 b2 = (l>>8)&255;
	return(b1<<8) + b2;
}

// this graphic needs to be in the pak file to use registered features
static u16 pop[] = {
	     0,     0,     0,     0,     0,     0,     0,     0,
	     0,     0,0x6600,     0,     0,     0,0x6600,     0,
	     0,0x0066,     0,     0,     0,     0,0x0067,     0,
	     0,0x6665,     0,     0,     0,     0,0x0065,0x6600,
	0x0063,0x6561,     0,     0,     0,     0,0x0061,0x6563,
	0x0064,0x6561,     0,     0,     0,     0,0x0061,0x6564,
	0x0064,0x6564,     0,0x6469,0x6969,0x6400,0x0064,0x6564,
	0x0063,0x6568,0x6200,0x0064,0x6864,     0,0x6268,0x6563,
	     0,0x6567,0x6963,0x0064,0x6764,0x0063,0x6967,0x6500,
	     0,0x6266,0x6769,0x6a68,0x6768,0x6a69,0x6766,0x6200,
	     0,0x0062,0x6566,0x6666,0x6666,0x6666,0x6562,     0,
	     0,     0,0x0062,0x6364,0x6664,0x6362,     0,     0,
	     0,     0,     0,0x0062,0x6662,     0,     0,     0,
	     0,     0,     0,0x0061,0x6661,     0,     0,     0,
	     0,     0,     0,     0,0x6500,     0,     0,     0,
	     0,     0,     0,     0,0x6400,     0,     0,     0
};
// Looks for the pop.txt file and verifies it.
// Sets the "registered" cvar, and "cmdline" for stuffcmds in either version.
// Immediately exits out if an alternate game was attempted to be started
// without being registered.
static void COM_CheckRegistered()
{
	s32 i;
	for(i = 0; com_cmdline[i]; i++)
		if(com_cmdline[i]!= ' ')
			break;
	Cvar_SetROM("cmdline", &com_cmdline[i]);
	s32 h;
	COM_OpenFile("gfx/pop.lmp", &h, NULL);
	if(h == -1){
		Cvar_Set("registered", "0");
		Con_Printf("Playing shareware version.\n");
		if(com_modified)
Sys_Error("You must have the registered version to use modified games.\n\n"
"Basedir is: %s\n\n"
"Check that this has an \"id1\" subdirectory containing pak0.pak and pak1.pak, "
"or use the -basedir command-line option to specify another directory.",
		com_basedir);
		return;
	}
	u16 check[128];
	i = Sys_FileRead(h, check, sizeof(check));
	COM_CloseFile(h);
	if(i != (s32)sizeof(check)) Sys_Error("Corrupted data file.");
	for(i = 0; i < 128; i++)
		if(pop[i] != (u16)s16swap(check[i]))
			Sys_Error("Corrupted data file.");
	Cvar_Set("registered", "1");
	Con_Printf("Playing registered version.\n");
}


void COM_InitArgv(s32 argc, c8 **argv)
{ // reconstitute the command line for the cmdline externally visible cvar,
  // all of it: the + commands are read from there
	size_t len = 1;
	for(s32 j = 0; j < argc; j++)
		len += strlen(argv[j]) + 1;
	c8 *s = com_cmdline = malloc(len);
	c8 **largv = malloc((argc + 1) * sizeof(*largv));
	if(!s || !largv) Sys_Error("COM_InitArgv: out of memory");
	for(s32 j = 0; j < argc; j++){
		size_t l = strlen(argv[j]);
		memcpy(s, argv[j], l);
		s += l;
		*s++ = ' ';
	}
	*s = 0;
	if(s > com_cmdline) s[-1] = 0;
	Con_Printf("Command line: %s\n", com_cmdline);
	for(com_argc = 0; com_argc < argc; com_argc++){
		largv[com_argc] = argv[com_argc];
		if(!strcmp("-safe", argv[com_argc]))
			safemode = 1;
	}
	static c8 argvdummy[] = " ";
	largv[com_argc] = argvdummy;
	com_argv = largv;
	if(COM_CheckParm("-rogue")){
		rogue = 1;
		standard_quake = 0;
	}
	if(COM_CheckParm("-hipnotic") || COM_CheckParm("-quoth")){
		hipnotic = 1;
		standard_quake = 0;
	}
}

void COM_Init(){ fitzmode = COM_CheckParm("-fitz"); }

// Does a varargs printf into a temp buffer. Cycles between 4 different static
// buffers. The number of buffers cycled is defined in VA_NUM_BUFFS.
static c8 *get_va_buffer()
{
	static c8 va_buffers[VA_NUM_BUFFS][VA_BUFFERLEN];
	static s32 buffer_idx = 0;
	buffer_idx = (buffer_idx + 1) & (VA_NUM_BUFFS - 1);
	return va_buffers[buffer_idx];
}

c8 *va(const c8 *format, ...)
{
	c8 *va_buf = get_va_buffer();
	va_list argptr;
	va_start(argptr, format);
	vsnprintf(va_buf, VA_BUFFERLEN, format, argptr);
	va_end(argptr);
	return va_buf;
}

static void COM_Path_f()
{
	Con_Printf("Current search path:\n");
	for(searchpath_t *s = com_searchpaths; s; s = s->next){
		if(s->pack) Con_Printf("%s(%i files)\n",
				s->pack->filename, s->pack->numfiles);
		else Con_Printf("%s\n", s->filename);
	}
}


s64 COM_filelength(FILE *f)
{
	s64 pos = ftell(f);
	fseek(f, 0, SEEK_END);
	s64 end = ftell(f);
	fseek(f, pos, SEEK_SET);
	return end;
}

typedef struct{
	c8 *path, *comp, *end;
	size_t len;
	c8 orig[MAX_OSPATH];
	bool found;
} casesearch_t;

static bool COM_FixPathCaseFrom(c8 *path, c8 *comp);

static SDL_EnumerationResult COM_FixPathCase_CB(void *userdata,
		SDL_UNUSED const c8 *dirname, const c8 *fname)
{
	casesearch_t *cs = (casesearch_t *)userdata;
	if(strlen(fname) != cs->len || SDL_strncasecmp(fname,cs->orig,cs->len))
		return SDL_ENUM_CONTINUE;
	if(!memcmp(fname, cs->orig, cs->len)) // the exact one was already tried
		return SDL_ENUM_CONTINUE;
	memcpy(cs->comp, fname, cs->len);
	if(!COM_FixPathCaseFrom(cs->path, cs->end)) return SDL_ENUM_CONTINUE;
	cs->found = 1;
	return SDL_ENUM_SUCCESS;
}

// Resolves the components of path from comp onwards, backtracking because
// there may be several directories that only differ in case, e.g. a mod that
// has both sound/markiev1/ and sound/MarkieV1/ with different files in them
static bool COM_FixPathCaseFrom(c8 *path, c8 *comp)
{
	while(*comp == '/' || *comp == '\\') comp++;
	if(!*comp) return Sys_FileType(path) != 0;
	c8 *end = comp;
	while(*end && *end != '/' && *end != '\\') end++;
	c8 sep = *end;
	*end = 0;
	bool exists = Sys_FileType(path) != 0;
	*end = sep;
	if(exists && COM_FixPathCaseFrom(path, end)) return 1;
	casesearch_t cs;
	cs.path = path; cs.comp = comp; cs.end = end;
	cs.len = end - comp;
	cs.found = 0;
	if(cs.len >= sizeof(cs.orig)) return 0;
	memcpy(cs.orig, comp, cs.len);
	c8 dir[MAX_OSPATH] = ".";
	size_t dlen = comp - path;
	while(dlen > 1 && (path[dlen-1] == '/' || path[dlen-1] == '\\'))
		dlen--; // parent dir, keep the root's slash
	if(dlen >= sizeof(dir)) return 0;
	if(dlen){ memcpy(dir, path, dlen); dir[dlen] = 0; }
	SDL_EnumerateDirectory(dir, COM_FixPathCase_CB, &cs);
	if(!cs.found) memcpy(comp, cs.orig, cs.len);
	return cs.found;
}

// CyanBun96: mods made on case-insensitive filesystems may refer to files with
// the wrong case. Rewrites the path components after the first skip chars to
// the case-insensitive match found on disk. Returns false if there's no match.
static bool COM_FixPathCase(c8 *path, size_t skip)
{
	if(Sys_FileType(path)) return 1; // exact match, the common case
	if(skip > strlen(path)) return 0;
	return COM_FixPathCaseFrom(path, path + skip);
}

//Finds the file in the search path. Sets com_filesize and one of handle or file
//If neither of file or handle is set, this can be used for detecting a file's
//presence.
static s32 COM_FindFile(const c8 *name, s32 *handle, FILE **file, u32 *path_id)
{
	c8 netpath[MAX_OSPATH];
	if(file && handle) Sys_Error("COM_FindFile: both handle and file set");
	// Windows opens "progs\a.mdl" and "progs/a.mdl " as progs/a.mdl, and
	// released maps and mods ask for both
	c8 winpath[MAX_OSPATH];
	s32 n = strlen(name);
	if(strchr(name, '\\') || (n && name[n-1] == ' ')){
		SDL_strlcpy(winpath, name, sizeof(winpath));
		for(c8 *p = winpath; *p; p++)
			if(*p == '\\') *p = '/';
		for(n = strlen(winpath); n && winpath[n-1] == ' '; )
			winpath[--n] = 0;
		name = winpath;
	}
	s32 i;
	// search through the path, one element at a time
	for(searchpath_t *search=com_searchpaths; search; search=search->next){
		if(search->pack){ // look through all the pak file elements
			pack_t *pak = search->pack;
			for(i = 0; i < pak->numfiles; i++){
				if(SDL_strcasecmp(pak->files[i].name, name))
					continue;
				com_filesize = pak->files[i].filelen;//found it!
				if(path_id) *path_id = search->path_id;
				if(handle){
					*handle = pak->handle;
					Sys_FileSeek(pak->handle,
							pak->files[i].filepos);
					return com_filesize;
				}
				else if(file){ // open a new file on the pakfile
					*file = fopen(pak->filename, "rb");
					if(*file)
						fseek(*file,
						pak->files[i].filepos,SEEK_SET);
					return com_filesize;
				}
				else return com_filesize;
			}
		}
		else{ // check a file in the directory tree
			if(!registered.value)
				if(strchr(name, '/') || strchr(name,'\\'))
					continue;
			snprintf(netpath, sizeof(netpath),
					"%s/%s",search->filename, name);
			if(!COM_FixPathCase(netpath, strlen(search->filename))
				|| !(Sys_FileType(netpath) & FS_ENT_FILE))
				continue;
			if(path_id) *path_id = search->path_id;
			if(handle){
				com_filesize = Sys_FileOpenRead(netpath, &i);
				*handle = i;
				return com_filesize;
			}
			else if(file){
				*file = fopen(netpath, "rb");
				com_filesize = (*file == NULL) ?
					-1 : COM_filelength(*file);
				return com_filesize;
			}
			else return 0;
		}
	}
	Con_DPrintf("FindFile: can't find %s\n", name);
	if(handle) *handle = -1;
	if(file) *file = NULL;
	com_filesize = -1;
	return com_filesize;
}

bool COM_FileExists(const c8 *filename)
{ return COM_FindFile(filename, NULL, NULL, NULL) != -1; }

// filename never has a leading slash, but may contain directory walks.
// Returns a handle and a length. It may actually be inside a pak file.
s32 COM_OpenFile(const c8 *filename, s32 *handle, u32 *path_id)
{ return COM_FindFile(filename, handle, NULL, path_id); }

// If requested file is inside a pak, a new FILE * will be opened into the file.
s32 COM_FOpenFile(const c8 *filename, FILE **file, u32 *path_id)
{ return COM_FindFile(filename, NULL, file, path_id); }

void COM_CloseFile(s32 h)
{ // If it is a pak file handle, don't really close it
	for(searchpath_t *s = com_searchpaths; s; s = s->next)
		if(s->pack && s->pack->handle == h)
			return;
	Sys_FileClose(h);
}

u8 *COM_LoadFile(const c8 *path, s32 usehunk, u32 *path_id)
{ // Filename are reletive to the quake directory. Allways appends a 0.
	u8 *buf = NULL;
	c8 base[32];
	s32 h;
	s32 len = COM_OpenFile(path, &h, path_id); //look in filesystem or packs
	if(h == -1) return NULL;
	// extract the filename base name for hunk tag
	COM_FileBase(path, base, sizeof(base));
	switch(usehunk){
	case LOADFILE_HUNK: buf = (u8 *) Hunk_AllocName(len+1, base); break;
	case LOADFILE_CACHE: buf = (u8*)Cache_Alloc(loadcache,len+1,base);break;
	case LOADFILE_MALLOC: buf = (u8 *) malloc(len+1); break;
	default: Sys_Error("COM_LoadFile: bad usehunk");
	}
	if(!buf) Sys_Error("COM_LoadFile: not enough space for %s", path);
	((u8 *)buf)[len] = 0;
	s32 nread = Sys_FileRead(h, buf, len);
	COM_CloseFile(h);
	if(nread != len) Sys_Error("COM_LoadFile: Error reading %s", path);
	return buf;
}

u8 *COM_LoadHunkFile(const c8 *path, u32 *path_id)
{ return COM_LoadFile(path, LOADFILE_HUNK, path_id); }

void COM_LoadCacheFile(const c8 *path, struct cache_user_s *cu)
{
	loadcache = cu;
	COM_LoadFile(path, LOADFILE_CACHE, NULL);
}


u8 *COM_LoadMallocFile(const c8 *path, u32 *path_id) // returns malloc'd memory
{ return COM_LoadFile(path, LOADFILE_MALLOC, path_id); }

// Takes an explicit(not game tree related) path to a pak file.
// Loads the header and directory, adding the files at the beginning
// of the list so they override previous pack files.
static pack_t *COM_LoadPackFile(const c8 *packfile)
{
	s32 packhandle;
	if(Sys_FileOpenRead(packfile, &packhandle) == -1) return NULL;
	dpackheader_t header;
	if(Sys_FileRead(packhandle,&header,sizeof(header))!=(s32)sizeof(header)
			|| memcmp(header.id, "PACK", 4) != 0)
		Sys_Error("%s is not a packfile", packfile);
	s32 numpackfiles = header.dirlen / sizeof(dpackfile_t);
	if(header.dirlen < 0 || header.dirofs < 0)
		Sys_Error("Invalid packfile %s(dirlen: %i, dirofs: %i)",
				packfile, header.dirlen, header.dirofs);
	if(!numpackfiles){
		Sys_Printf("WARNING: %s has no files, ignored\n", packfile);
		Sys_FileClose(packhandle);
		return NULL;
	}
	if(numpackfiles > MAX_FILES_IN_PACK)
		Sys_Error("%s has %i files", packfile, numpackfiles);
	if(numpackfiles != 339) // pak0_count
		com_modified = 1; // not the original file
	packfile_t *newf=(packfile_t*)Z_Malloc(numpackfiles*sizeof(packfile_t));
	// whole entries only, dirlen can be up to one short of another
	s32 dirlen = numpackfiles * sizeof(dpackfile_t);
	dpackfile_t *info = malloc(dirlen);
	if(!info) Sys_Error("COM_LoadPackFile: out of memory");
	Sys_FileSeek(packhandle, header.dirofs);
	if(Sys_FileRead(packhandle, info, dirlen) != dirlen)
		Sys_Error("Error reading %s", packfile);
	u16 crc;
	CRC_Init(&crc); // crc the directory to check for modifications
	for(s32 i = 0; i < dirlen; i++)
		CRC_ProcessByte(&crc, ((u8 *)info)[i]);
	if(crc!=13900/*v1.00*/ && crc!=62751/*v1.01*/ && crc!=32981/*v1.06*/)
		com_modified = 1;
	for(s32 i = 0; i < numpackfiles; i++){ // parse the directory
		SDL_strlcpy(newf[i].name,info[i].name,sizeof(newf[i].name));
		newf[i].filepos = info[i].filepos;
		newf[i].filelen = info[i].filelen;
	}
	free(info);
	pack_t *pack = (pack_t *) Z_Malloc(sizeof(pack_t));
	SDL_strlcpy(pack->filename, packfile, sizeof(pack->filename));
	pack->handle = packhandle;
	pack->numfiles = numpackfiles;
	pack->files = newf;
	return pack;
}

static void COM_AddGameDirectory(const c8 *base, const c8 *dir)
{
	c8 pakfile[MAX_OSPATH+32];
	SDL_strlcpy(com_gamedir, va("%s/%s", base, dir), sizeof(com_gamedir));
	COM_FixPathCase(com_gamedir, strlen(base));
	u32 path_id = com_searchpaths ? com_searchpaths->path_id << 1 : 1U;
	searchpath_t *search = (searchpath_t *) Z_Malloc(sizeof(searchpath_t));
	search->path_id = path_id;
	SDL_strlcpy(search->filename, com_gamedir, sizeof(search->filename));
	search->next = com_searchpaths;
	com_searchpaths = search;
	for(s32 i=0;;i++){//add any pak files in the format pak0.pak pak1.pak...
		snprintf(pakfile,sizeof(pakfile),"%s/pak%i.pak",com_gamedir,i);
		COM_FixPathCase(pakfile, strlen(com_gamedir));
		pack_t *pak = COM_LoadPackFile(pakfile);
		pack_t *qspak;
		if(i != 0 || path_id != 1 || fitzmode) qspak = NULL;
		else{
			bool old = com_modified;
			snprintf(pakfile, sizeof(pakfile),
					"%s/quakespasm.pak", base);
			COM_FixPathCase(pakfile, strlen(base));
			qspak = COM_LoadPackFile(pakfile);
			com_modified = old;
		}
		for(s32 j = 0; j < 2; j++){
			pack_t *p = j ? qspak : pak;
			if(!p) continue;
			search = (searchpath_t*) Z_Malloc(sizeof(searchpath_t));
			search->path_id = path_id;
			search->pack = p;
			search->next = com_searchpaths;
			com_searchpaths = search;
		}
		if(!pak) break;
	}
}

// What "worldpal" set, a map's own palette only lasts as long as the map
static c8 userpalname[MAX_OSPATH];
static c8 usercmapname[MAX_OSPATH];

bool SetWorldPal(c8 *path, c8 *cmappath)
{
	u8 worldpalbuf[768];
	c8 ppath[MAX_OSPATH] = "gfx/";
	SDL_strlcat(ppath, path, MAX_OSPATH);
	SDL_strlcat(ppath, ".lmp", MAX_OSPATH);
	FILE *f;
	COM_FOpenFile(ppath, &f, NULL);
	if(!f){Con_Printf("Couldn't load %s\n", ppath); return 0;}
	if(fread(worldpalbuf, 768, 1, f) != 1){
		Con_Printf("Failed reading %s\n", ppath);
		fclose(f);
		return 0;
	}
	fclose(f);
	u8 worldcmapbuf[256*64];
	c8 cmpath[MAX_OSPATH] = "gfx/";
	SDL_strlcat(cmpath, cmappath, MAX_OSPATH);
	SDL_strlcat(cmpath, ".lmp", MAX_OSPATH);
	COM_FOpenFile(cmpath, &f, NULL);
	if(!f){Con_Printf("Couldn't load %s\n", cmpath); return 0;}
	if(fread(worldcmapbuf, 256*64, 1, f) != 1){
		Con_Printf("Failed reading %s\n", cmpath);
		fclose(f);
		return 0;
	}
	fclose(f);
	Con_DPrintf("Setting %s %s\n", ppath, cmpath);
	memcpy(worldpal, worldpalbuf, 768);
	SDL_strlcpy(worldpalname, path, MAX_OSPATH);
	memcpy(worldcmap, worldcmapbuf, 64*256);
	SDL_strlcpy(worldcmapname, cmappath, MAX_OSPATH);
	R_WorldPalChanged();
	return 1;
}

void ResetWorldPal()
{ // for maps that don't ask for a palette of their own
	if(!strcmp(worldpalname, userpalname) &&
			!strcmp(worldcmapname, usercmapname))
		return;
	if(userpalname[0] && SetWorldPal(userpalname, usercmapname))
		return;
	worldpalname[0] = worldcmapname[0] = 0;
	R_WorldPalChanged();
}

void SetUiPal(c8 *path)
{
	u8 uipalbuf[768];
	c8 ppath[MAX_OSPATH] = "gfx/";
	SDL_strlcat(ppath, path, MAX_OSPATH);
	SDL_strlcat(ppath, ".lmp", MAX_OSPATH);
	FILE *f;
	COM_FOpenFile(ppath, &f, NULL);
	if(!f){Con_Printf("Couldn't load %s\n", ppath); return;}
	if(fread(uipalbuf, 768, 1, f) != 1)
		{Con_Printf("Failed reading %s\n", ppath); fclose(f); return;}
	fclose(f);
	Con_DPrintf("Setting %s\n", ppath);
	memcpy(uipal, uipalbuf, 768);
	SDL_strlcpy(uipalname, path, MAX_OSPATH);
	refresh_palette++;
}

static void COM_WorldPal_f()
{
	if(Cmd_Argc() <= 2){
		Con_Printf("Usage: worldpal [palette] [colormap]\n");
		if(worldpalname[0] && worldcmapname[0])
		    Con_Printf("Current: %s %s\n", worldpalname, worldcmapname);
		return;
	}
	if(!SetWorldPal(Cmd_Argv(1), Cmd_Argv(2)))
		return;
	SDL_strlcpy(userpalname, Cmd_Argv(1), MAX_OSPATH);
	SDL_strlcpy(usercmapname, Cmd_Argv(2), MAX_OSPATH);
}

static void COM_UiPal_f()
{
	if(Cmd_Argc() <= 1){
		Con_Printf("Usage: uipal [palette]\n");
		if(uipalname[0]) Con_Printf("Current: %s\n", uipalname);
		return;
	}
	SetUiPal(Cmd_Argv(1));
}

static void COM_Game_f()
{
	if(Cmd_Argc() <= 1){
		Con_Printf("\"game\" is \"%s\"\n", COM_SkipPath(com_gamedir));
		return;
	}
	const c8 *p = Cmd_Argv(1);
	const c8 *p2 = Cmd_Argv(2);
	searchpath_t *search;
	if(!registered.value){ // disable shareware quake
Con_Printf("You must have the registered version to use modified games\n");
		return;
	}
	if(!*p || !strcmp(p, ".") || strstr(p, "..") || strstr(p, "/")
			|| strstr(p, "\\") || strstr(p, ":")){
	Con_Printf("gamedir should be a single directory name, not a path\n");
		return;
	}
	if(*p2){
		if(strcmp(p2,"-hipnotic") && strcmp(p2,"-rogue")
				&& strcmp(p2,"-quoth")){
		Con_Printf("invalid mission pack argument to \"game\"\n");
			return;
		}
		if(!SDL_strcasecmp(p, GAMENAME)){
		Con_Printf("no mission pack arguments to %s game\n", GAMENAME);
			return;
		}
	}
	c8 gpath[MAX_OSPATH];
	SDL_strlcpy(gpath, va("%s/%s", com_basedir, p), sizeof(gpath));
	if(!COM_FixPathCase(gpath, strlen(com_basedir))
			|| Sys_FileType(gpath) != FS_ENT_DIRECTORY){
		SDL_strlcpy(gpath, va("%s/%s", host_parms.userdir, p),
				sizeof(gpath));
		if(host_parms.userdir == host_parms.basedir ||
				!COM_FixPathCase(gpath,
					strlen(host_parms.userdir)) ||
				Sys_FileType(gpath) != FS_ENT_DIRECTORY){
			Con_Printf("No such game directory \"%s\"\n", p);
			return;
		}
	}
	if(!SDL_strcasecmp(p, COM_SkipPath(com_gamedir))){ //no change
		if(com_searchpaths->path_id > 1){ //current game not id1
			if(*p2 && com_searchpaths->path_id == 2){
				// rely on QSpasm treating '-game missionpack'
				// as '-missionpack', otherwise would be a mess
				if(!SDL_strcasecmp(p, &p2[1])) goto _same;
	Con_Printf("reloading game \"%s\" with \"%s\" support\n", p, &p2[1]);
			}
			else if(!*p2 && com_searchpaths->path_id > 2)
	Con_Printf("reloading game \"%s\" without mission pack support\n", p);
			else goto _same;
		}
		else{ _same:
	Con_Printf("\"game\" is already \"%s\"\n", COM_SkipPath(com_gamedir));
			return;
		}
	}
	com_modified = 1;
	bool olddisabled = scr_disabled_for_loading; // so Con_Printfs don't
	scr_disabled_for_loading = 1; // draw with the old gfx.wad freed
	CL_Disconnect(); // Kill the server
	Host_ShutdownServer(1);
	CL_FreeState(); // the old CSQC would draw pics from the old gfx.wad
	CDAudio_Stop(); // keepmusic would carry the old game's track over
	memset(cls.demos, 0, sizeof(cls.demos)); // the new game lists its own
	Host_WriteConfiguration();
	while(com_searchpaths!=com_base_searchpaths){//Kill extra game if loaded
		if(com_searchpaths->pack){
			Sys_FileClose(com_searchpaths->pack->handle);
			Z_Free(com_searchpaths->pack->files);
			Z_Free(com_searchpaths->pack);
		}
		search = com_searchpaths->next;
		Z_Free(com_searchpaths);
		com_searchpaths = search;
	}
	hipnotic = 0;
	rogue = 0;
	standard_quake = 1;
	if(SDL_strcasecmp(p, GAMENAME)){ //game is not id1
		if(*p2){
			COM_AddGameDirectory(com_basedir, &p2[1]);
			standard_quake = 0;
			if(!strcmp(p2,"-hipnotic") || !strcmp(p2,"-quoth"))
				hipnotic = 1;
			else if(!strcmp(p2,"-rogue"))
				rogue = 1;
			if(SDL_strcasecmp(p, &p2[1])) //don't load twice
				COM_AddGameDirectory(com_basedir, p);
		}else{
			COM_AddGameDirectory(com_basedir, p);
			if(!SDL_strcasecmp(p,"hipnotic") // -game missionpack ==
				||!SDL_strcasecmp(p,"quoth")){ // -missionpack
				hipnotic = 1;
				standard_quake = 0;
			}else if(!SDL_strcasecmp(p,"rogue")){
				rogue = 1;
				standard_quake = 0;
			}
		}
	}else{ // just update com_gamedir
		snprintf(com_gamedir, sizeof(com_gamedir), "%s/%s",
				(host_parms.userdir != host_parms.basedir)?
				(c8 *)host_parms.userdir : com_basedir,
				GAMENAME);
	}
	Cache_Flush();
	Mod_ResetAll();
	Sky_NewGame();
	// the old game's quake.rc may have lowered it, ad sets 8192
	Cvar_SetQuick(&max_edicts, max_edicts.default_string);
	if(cls.state != ca_dedicated){
		if(Host_LoadPalette()){ // a mod can bring its own
			R_WorldPalChanged();
			VID_SetPalette(host_basepal, screentop);
		}
		W_LoadWadFile();
		Draw_Init();
		SCR_Init();
		Sbar_Init();
		S_NewGame();
		CL_InitTEnts();
	}
	ExtraMaps_NewGame();
	LOC_Init();
	scr_disabled_for_loading = olddisabled;
	Con_Printf("\"game\" changed to \"%s\"\n", COM_SkipPath(com_gamedir));
	Cbuf_AddText("unaliasall\n"); // the old game's aliases go too
	Cbuf_AddText("exec quake.rc\n");
}

void COM_InitFilesystem()
{
	Cvar_RegisterVariable(&registered);
	Cvar_RegisterVariable(&cmdline);
	Cmd_AddCommand("path", COM_Path_f);
	Cmd_AddCommand("game", COM_Game_f);
	Cmd_AddCommand("worldpal", COM_WorldPal_f);
	Cmd_AddCommand("uipal", COM_UiPal_f);
	s32 i = COM_CheckParm("-basedir");
	if(i && i < com_argc-1)
		SDL_strlcpy(com_basedir, com_argv[i + 1], sizeof(com_basedir));
	else SDL_strlcpy(com_basedir, host_parms.basedir, sizeof(com_basedir));
	s32 j = strlen(com_basedir);
	if(j < 1) Sys_Error("Bad argument to -basedir");
	if((com_basedir[j-1]=='\\')||(com_basedir[j-1]=='/'))com_basedir[j-1]=0;
	// start up with GAMENAME by default(id1)
	COM_AddGameDirectory(com_basedir, GAMENAME);
	// this is the end of our base searchpath: any set gamedirs, such as
	// those from -game command line arguments or by the 'game' console
	// command will be freed up to here upon a new game command.
	com_base_searchpaths = com_searchpaths;
	if(COM_CheckParm("-rogue"))
		COM_AddGameDirectory(com_basedir, "rogue");
	if(COM_CheckParm("-hipnotic"))
		COM_AddGameDirectory(com_basedir, "hipnotic");
	if(COM_CheckParm("-quoth"))
		COM_AddGameDirectory(com_basedir, "quoth");
	i = COM_CheckParm("-game");
	if(i && i < com_argc-1){
		const c8 *p = com_argv[i + 1];
		if(!*p || !strcmp(p, ".") || strstr(p, "..") || strstr(p, "/")
				|| strstr(p, "\\") || strstr(p, ":"))
	Sys_Error("gamedir should be a single directory name, not a path\n");
		com_modified = 1;
		// don't load mission packs twice
		if(COM_CheckParm("-rogue") && !SDL_strcasecmp(p, "rogue"))
			p = NULL;
		if(p&&COM_CheckParm("-hipnotic")&&!SDL_strcasecmp(p,"hipnotic"))
			p = NULL;
		if(p && COM_CheckParm("-quoth") && !SDL_strcasecmp(p, "quoth")) 
			p = NULL;
		if(p != NULL){
			COM_AddGameDirectory(com_basedir, p);
			// QSpasm extension: treat '-game mpack' as '-mpack'
			if(!SDL_strcasecmp(p,"rogue")){
				rogue = 1;
				standard_quake = 0;
			}
			if(!SDL_strcasecmp(p,"hipnotic") ||
					!SDL_strcasecmp(p,"quoth")){
				hipnotic = 1;
				standard_quake = 0;
			}
		}
	}
	COM_CheckRegistered();
}

u32 COM_HashString(const c8 *str)
{ // Computes the FNV-1a hash of string str
	u32 hash = 0x811c9dc5u;
	while(*str){ hash ^= *str++; hash *= 0x01000193u; }
	return hash;
}

bool LOC_Init()
{
	if(localization.text){ // clear existing data
		free(localization.text);
		localization.text = NULL;
	}
	localization.numentries = 0;
	localization.numindices = 0;
	localization.text = 
		(c8*)COM_LoadMallocFile("localization/loc_english.txt", 0);
	if(!localization.text){
		Con_DPrintf("Couldn't load localization/loc_english.txt\n");
		return 0;
	}
	c8 *cursor = localization.text;
	if((u8)(cursor[0])==0xEF&&(u8)(cursor[1])==0xBB&&(u8)(cursor[2])==0xBF)
		cursor += 3; // skip BOM
	s32 lineno = 0;
	while(*cursor){
		c8 *line, *equals;
		lineno++;
		while(isblank(*cursor)) ++cursor; // skip leading whitespace
		line = cursor;
		equals = NULL;
		// find line end and first equals sign, if any
		while(*cursor && *cursor != '\n'){
			if(*cursor == '=' && !equals)
				equals = cursor;
			cursor++;
		}
		if(line[0] == '/' && line[1] == '/')
			Con_DPrintf("Skipping localization comment\n");
		else if(line[0] == '/'){
			if(line[1] != '/')
	Con_DPrintf("LOC_LoadFile: malformed comment on line %d\n", lineno);
		}
		else if(equals){
			c8 *key_end = equals;
			// trim whitespace before equals sign
			while(key_end != line && isspace(key_end[-1]))
				key_end--;
			*key_end = 0;
			c8 *value = equals + 1;
			// skip whitespace after equals sign
			while(value != cursor && isspace(*value))
				value++;
			bool leading_quote = (*value == '\"');
			bool trailing_quote = 0;
			value += leading_quote;
			// transform escape sequences in-place
			c8 *value_src = value;
			c8 *value_dst = value;
			while(value_src != cursor){
				if(*value_src=='\\' && value_src+1!=cursor){
					c8 c = value_src[1];
					value_src += 2;
					switch(c){
					case 'n': *value_dst++ = '\n'; break;
					case 't': *value_dst++ = '\t'; break;
					case 'v': *value_dst++ = '\v'; break;
					case 'b': *value_dst++ = '\b'; break;
					case 'f': *value_dst++ = '\f'; break;
					case 'r': *value_dst++ = '\r'; break;
					case '\\': *value_dst++ = '\\'; break;
					case '"':
					case '\'':
						*value_dst++ = c;
						break;
					default:
Con_Printf("LOC_LoadFile: unrecognized escape sequence \\%c on line %d\n",
		c, lineno);
						*value_dst++ = c;
						break;
					}
					continue;
				}
				if(*value_src == '\"'){
					trailing_quote = 1;
					*value_dst = 0;
					break;
				}
				*value_dst++ = *value_src++;
			}
			// if not a quoted string, trim trailing whitespace
			if(!trailing_quote){
				while(value_dst != value
					&& isblank(value_dst[-1])){
					*value_dst = 0;
					value_dst--;
				}
			}
			if(localization.numentries==localization.maxnumentries){
				// grow by 50%
				localization.maxnumentries +=
					localization.maxnumentries >> 1;
				localization.maxnumentries =
					q_max(localization.maxnumentries, 32);
				localization.entries = (locentry_t*)
					realloc(localization.entries,
					sizeof(*localization.entries)
					* localization.maxnumentries);
			}
			locentry_t *entry =
			    &localization.entries[localization.numentries++];
			entry->key = line;
			entry->value = value;
		}
		if(*cursor) *cursor++ = 0; //terminate line and advance to next
	}
	// hash all entries
	localization.numindices = localization.numentries * 2; //50% load factor
	if(localization.numindices == 0){
		Con_Printf("No localized strings\n");
		return 0;
	}
	localization.indices = (u32*) realloc(localization.indices,
		localization.numindices * sizeof(*localization.indices));
	memset(localization.indices, 0, localization.numindices
			* sizeof(*localization.indices));
	for(s32 i = 0; i < localization.numentries; i++){
		locentry_t *entry = &localization.entries[i];
		u32 pos = COM_HashString(entry->key)
			% localization.numindices, end = pos;
		for(;;){
			if(!localization.indices[pos]){
				localization.indices[pos] = i + 1;
				break;
			}
			++pos;
			if((s32)pos == localization.numindices) pos = 0;
			if(pos == end) Sys_Error("LOC_LoadFile failed");
		}
	}
	Con_SafePrintf("Loaded %d strings from localization files\n",
			localization.numentries);
	return 1;
}

const c8* LOC_GetRawString(const c8 *key)
{ // Returns localized string if available, or NULL otherwise
	if(!localization.numindices || !key || *key != '$') return NULL;
	key++;
	u32 pos = COM_HashString(key) % localization.numindices;
	u32 end = pos;
	do{
		unsigned idx = localization.indices[pos];
		locentry_t *entry;
		if(!idx) return NULL;
		entry = &localization.entries[idx - 1];
		if(!strcmp(entry->key, key)) return entry->value;
		++pos;
		if((s32)pos == localization.numindices) pos = 0;
	}while(pos != end);
	return NULL;
}

const c8* LOC_GetString(const c8 *key)
{ // Returns localized string if available, or input string otherwise
	const c8* value = LOC_GetRawString(key);
	return value ? value : key;
}

// Returns argument index(>= 0) and advances the string if it starts with a
// placeholder({} or{N}), otherwise returns a negative value and leaves the
// pointer unchanged
static s32 LOC_ParseArg(const c8 **pstr)
{
	const c8 *str = *pstr;
	if(*str != '{') return -1; // opening brace
	++str;
	s32 arg = 0; // optional index, defaulting to 0
	while(isdigit(*str)) arg = arg * 10 + *str++ - '0';
	if(*str != '}') return -1; // closing brace
	*pstr = ++str;
	return arg;
}

bool LOC_HasPlaceholders(const c8 *str)
{
	if(!localization.numindices) return 0;
	while(*str){
		if(LOC_ParseArg(&str) >= 0) return 1;
		str++;
	}
	return 0;
}

// Replaces placeholders(of the form{} or{N}) with the corresponding arguments
// Returns number of written chars, excluding the NUL terminator
// If len > 0, output is always NUL-terminated
size_t LOC_Format(const c8 *format, const c8* (*getarg_fn)
		(s32 idx, void* userdata), void* userdata, c8* out, size_t len)
{
	size_t written = 0;
	s32 numargs = 0;
	if(!len){
		Con_DPrintf("LOC_Format: no output space\n");
		return 0;
	}
	--len; // reserve space for the terminator
	while(*format && written < len){
		const c8* insert;
		size_t space_left;
		size_t insert_len;
		s32 argindex = LOC_ParseArg(&format);
		if(argindex < 0){
			out[written++] = *format++;
			continue;
		}
		insert = getarg_fn(argindex, userdata);
		space_left = len - written;
		insert_len = strlen(insert);
		if(insert_len > space_left){
		  Con_DPrintf("LOC_Format: overflow at argument #%d\n",numargs);
			insert_len = space_left;
		}
		memcpy(out + written, insert, insert_len);
		written += insert_len;
	}
	if(*format) Con_DPrintf("LOC_Format: overflow\n");
	out[written] = 0;
	return written;
}
