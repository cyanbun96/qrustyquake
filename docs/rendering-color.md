# Color in 256 colors

How Qrusty Quake gets from a texel to a pixel on screen without leaving Quake's 256-color palette: light, colored light, fullbrights, translucency, fog, skyboxes, screen flashes and custom palettes. Written for programmers, and for modders curious how a palette renderer does modern effects.

This is the second of five rendering documents. [rendering-parity.md](rendering-parity.md) covers matching WINQUAKE.EXE's pixels, [rendering-features.md](rendering-features.md) the modern effects themselves (fog curves, skyboxes, liquids, cutouts), [rendering-culling.md](rendering-culling.md) and [rendering-threads.md](rendering-threads.md) the rest. Cvar names, defaults and menu paths are in [cvars.md](cvars.md).

## Contents

- [Summary](#summary)
- [WinQuake, GPU ports and Qrusty](#winquake-gpu-ports-and-qrusty)
- [One pixel, from texel to screen](#one-pixel-from-texel-to-screen)
- [A. Palettes and colormaps](#a-palettes-and-colormaps)
- [B. Mip choice and dithered filtering](#b-mip-choice-and-dithered-filtering)
- [C. Light: the colormap's 64 rows](#c-light-the-colormaps-64-rows)
- [D. Fullbrights](#d-fullbrights)
- [E. Colored light and the lit tables](#e-colored-light-and-the-lit-tables)
- [F. Translucency: the mixing table or dither](#f-translucency-the-mixing-table-or-dither)
- [G. Fog: palette dither chains](#g-fog-palette-dither-chains)
- [H. Skies and skyboxes](#h-skies-and-skyboxes)
- [I. Matching colors: LAB or RGB](#i-matching-colors-lab-or-rgb)
- [J. Palette adjustments and screen flashes](#j-palette-adjustments-and-screen-flashes)
- [K. Four layers and their palettes](#k-four-layers-and-their-palettes)
- [L. To the screen: 8-bit upload or CPU conversion](#l-to-the-screen-8-bit-upload-or-cpu-conversion)
- [What is built when, and what it costs](#what-is-built-when-and-what-it-costs)
- [Limits and known differences](#limits-and-known-differences)
- [How it was checked](#how-it-was-checked)
- [Tried and rejected](#tried-and-rejected)

## Summary

A software Quake renderer draws into an 8-bit buffer: every pixel is an index into a palette of 256 colors. WinQuake lights textures by looking up a precomputed table, the colormap, and that's all the color math it does. Modern maps want more: colored light from .lit files, translucent water and windows, fog that fades to any color, skyboxes in true color. A GPU port gets these for free by working in RGB. In 8 bits each one is a question of which palette color, or which pair of palette colors, stands for a color the palette doesn't have.

Qrusty's answer is to stay in 8 bits the whole way and do every mix through tables built from the palette, with dithering where a single nearest color isn't close enough:

- light goes through WinQuake's colormap, and colored light through three colormap rows and a 64x64x64 table of nearest colors (`lit_lut`);
- translucency goes through a 2 MiB table of every pair of colors mixed at 32 levels (`color_mix_lut`), or draws a share of the pixels by an 8x8 Bayer pattern;
- fog gives each of the 256 colors a chain of palette colors on its way to the fog color, and a pixel dithers between the two links around its fog level;
- skyboxes are converted to the palette once, by error diffusion, when they load;
- screen flashes, gamma and the Palette menu change the palette itself, as in WinQuake, and never touch a pixel.

Nothing in the frame is ever RGB until the very end, where the 8-bit layers are either handed to the GPU with their palettes or converted on the CPU. The cost is a few table lookups per pixel and tables of up to 2 MiB built when they're first needed; the reward is a frame that stays one of 256 colors per pixel, keeps WinQuake's look and pixels where the effects are off, and still shows modern maps the way they were meant to look.

## WinQuake, GPU ports and Qrusty

| | WINQUAKE.EXE | GPU ports (QuakeSpasm, Ironwail) | Ironwail `r_softemu` | Qrusty |
|---|---|---|---|---|
| Color while drawing | 8-bit palette indices | RGB, in floats in the shaders | RGB, palettized in a last pass | 8-bit palette indices |
| Light | colormap rows, per texel in the surface cache | lightmap texture times the texture, times 2 for overbright | the same; lightmap reads aligned to texels in Balanced and Raw, light in 64 steps in Raw | colormap rows, per texel in the surface cache |
| Colored light | none | RGB lightmaps | RGB lightmaps | a colormap row per channel, matched to the palette through `lit_lut` |
| Fullbrights | colormap columns that never change | a second texture added after light | the same | colormap columns that never change |
| Translucency | none | GPU blending | GPU blending, then palettized | `color_mix_lut`, or a Bayer stipple |
| Fog | none | per pixel in RGB | per pixel in RGB, then palettized | per pixel, two palette colors by a Bayer threshold |
| Skyboxes | none | RGB textures | RGB textures, then palettized | dithered to the palette when they load |
| Flashes, gamma | the palette | a blended quad, a gamma shader | the palette | the palette |
| Output | 8 bits to the DIB or VGA | RGB | RGB of the nearest palette color, from a 128x128x128 table | 8-bit textures with GPU palettes, or a CPU conversion |

**WinQuake** does all of its color in two places. The surface cache builds each lit face once by looking every texel up in the colormap (64 rows of 256, one row per light level), and `V_UpdatePalette` shifts the palette for flashes and gamma. Everything else is a palette index copied from a texture, a skin or a particle color. id's renderer has no translucency, fog or colored light, so it never needs to mix two colors.

**GPU ports** expand the palette textures to RGB when they load, multiply by an RGB lightmap texture in the shader, add fullbrights from a second texture, and blend, fog and filter in floating point. Screen flashes are a translucent quad over the view (`gl_polyblend`). The result has millions of colors and none of the palette's banding.

**Ironwail's `r_softemu`** ("8-bit Mode": Off, Subtle, Balanced, Raw) is the closest a GPU port comes to an 8-bit look. It still renders in RGB, then a last pass looks every pixel up in a 128x128x128 table of palette indices (7 bits a channel, 2 MiB, built on the GPU by a compute shader when the palette changes) and writes that palette color. Before the lookup, Subtle adds screen-space Bayer noise, and Balanced adds white noise on each surface's texel grid near the eye and screen-space noise in the distance when there's fog. Raw adds no noise and steps light in 64 levels, as the colormap does. Its default metric is OKLab, or plain RGB in Raw mode on maps without a .lit file. Flashes, gamma and contrast change the palette's output colors, as in WinQuake, not the pixels. Ironwail reads the colormap to find which colors are fullbright, but never lights through it. (Ironwail 0.8.3: gl_texmgr.c, gl_shaders.h, gl_rmain.c and r_world.c.)

**Qrusty** keeps WinQuake's 8-bit pipeline and adds the mixes to it. The difference from Ironwail in one line: Ironwail mixes exactly in RGB and rounds to the palette once, at the end; Qrusty rounds to the palette at every step (the lit texel, the blend, the fog), so errors can add up, but every step is a table lookup, the frame never needs an RGB buffer, the colormap of a game or map is honored as the file says, and with the effects off the pixels are WinQuake's (see [rendering-parity.md](rendering-parity.md)).

## One pixel, from texel to screen

Sections A to L take a pixel from its texel to the screen: the palette and colormap it starts from, its light, the blends and fog laid over it, and the palettes it's shown with. The tables they describe are built at startup, when a map loads or the first time they're needed, and a frame only looks colors up in them. The diagram shows where each step runs: the letter next to a function is the section that covers it.

```
Host_Init
 '-- Host_LoadPalette                                            A

CL_ParseServerInfo
 |-- Mod_ForName
 |    '-- Mod_LoadBrushModel
 |         |-- Mod_LoadTextures                                  B
 |         '-- Mod_LoadLighting                                  E
 '-- R_NewMap
      |-- Pal_ParseWorldspawn                                    A
      |    '-- R_WorldPalChanged                                 A
      |-- Sky_NewMap
      |    '-- R_LoadSkybox
      |         '-- R_DitherRGBA                                 H
      '-- R_BuildColorMixLUT                                     F I

SCR_UpdateScreen
 |-- V_RenderView
 |    '-- R_RenderView
 |         |-- R_FogSetupFrame                                   G
 |         |-- R_EdgeDrawing
 |         |    '-- R_ScanEdges
 |         |         '-- D_DrawSurfaces
 |         |              |-- D_SurfMipLevel                     B
 |         |              |-- D_CacheSurface
 |         |              |    '-- R_DrawSurface
 |         |              |         |-- R_BuildLightMap          C
 |         |              |         |-- R_DrawSurfaceBlock       C
 |         |              |         |-- R_DrawSurfaceBlockRGB    E
 |         |              |         '-- R_DrawSurfaceLight       C
 |         |              |-- D_DrawSpans                        B
 |         |              |-- Turbulent
 |         |              |    '-- D_TurbChunk                   C E
 |         |              |-- D_DrawSkyScans                     H
 |         |              '-- R_FogMarkSky                       G
 |         |-- R_DrawEntitiesOnList
 |         |    '-- R_DrawAliasEntity
 |         |         |-- R_LightPoint                            C
 |         |         |-- R_SetupAliasTint                        E
 |         |         '-- R_AliasDrawModel
 |         |              |-- D_RGBPixTable                      E
 |         |              '-- D_PolysetDrawSpan                  C
 |         |                   '-- D_PolysetPlot                 D E F
 |         |-- R_EdgeDrawing
 |         |    '-- R_ScanEdges
 |         |         '-- D_DrawSurfacesAlpha                     F G
 |         |-- R_DrawParticles                                   F
 |         |-- R_DrawTranslucentModels                           F
 |         |-- R_DrawFog                                         G
 |         '-- D_WarpScreen
 |-- Sbar_Draw                                                   K
 |-- SCR_DrawConsole                                             K
 |-- M_Draw                                                      K
 |-- V_UpdatePalette                                             J
 '-- VID_Update                                                  K
      |-- VID_UploadOverlay                                      L
      '-- VID_CompositeRows                                      L
```

Up to `D_WarpScreen` everything is drawn into the world layer, 8 bits a pixel. The second `R_EdgeDrawing` runs only when the first found translucent liquids or brush entities, and draws them back to front after the opaque models; the translucent models come after it and the particles, far to near. `R_DrawFog` comes before the warp because the z-buffer isn't warped. The status bar, console and menus are drawn onto layers of their own, `V_UpdatePalette` changes only palettes, and nothing is RGB until `VID_Update` takes one of the two ways to the screen in L. Section I is the color matching every table build uses, and [What is built when](#what-is-built-when-and-what-it-costs) lists when each table is built.

## A. Palettes and colormaps

A Quake palette is 768 bytes, 256 RGB triples, and a colormap is 64 rows of 256 indices (16,384 bytes). Qrusty keeps two of each in play:

- **The game's**, `host_basepal` and `host_colormap`. `Host_LoadPalette` (host.c) reads gfx/custompalette.lmp and gfx/customcolormap.lmp if the game has them, else gfx/palette.lmp and gfx/colormap.lmp. It runs at startup and again on `game`, which reloads them in place when the new game ships its own.
- **The world's**, `CURWORLDPAL` and `CURWORLDCMAP` (defines.h), which are the game's unless something replaced them. A map replaces them with a worldspawn key, `"palette" "name"`, which `Pal_ParseWorldspawn` (r_main.c) turns into gfx/name.lmp and gfx/name_colormap.lmp. The player replaces them with `worldpal <palette> <colormap>`, which lasts until a map brings its own (`SetWorldPal` and `ResetWorldPal`, common.c).

`uipal <palette>` sets a third palette for the menus and HUD, without a colormap; without one they share the world palette. See [Four layers](#k-four-layers-and-their-palettes).

All the tables below are built from the world palette and colormap. When either changes, `R_WorldPalChanged` (rgbtoi.c) marks the mixing, lit and fog tables stale, flushes the surface cache, drops the menu fade tables, converts the skybox again (`Sky_PaletteChanged`) and has the palettes sent to the layers again. Apart from the skybox, nothing is rebuilt right away: each table is built the first time something needs it.

## B. Mip choice and dithered filtering

Every world texture comes with four mip levels, made by the map compiler. `D_SurfMipLevel` (d_edge.c) picks one per surface from the 1/z of its nearest point, as WinQuake does, against thresholds of 1, 0.4 and 0.2 times `d_mipscale`, with the surface's scale multiplied by `r_mipscale` first (and by `r_cutoutmipscale` for fences and grates). `D_FitMipLevel` takes a coarser mip when a face is too big for a surface cache block at the chosen one.

Mips are where palette color goes wrong first: a compiler that averages texels can land on a fullbright red (stray glowing pixels in the distance) or on the transparent index 255 (pink around cutouts), and some tools write mips that are all black. With `r_rebuildmips` at its default 2, `Mod_MipsNeedRebuild` (model.c) finds such textures when a map loads, and `bilinear_u8` (erysdren's qremip) rebuilds their mips from the full-size texture. It is written as a bilinear filter over the 2x2 source texels at the top left of each mip texel's block, matched to the game palette without its 32 fullbrights, but at whole halvings the weights fall entirely on the first of the four: a rebuilt mip is the full-size texture's own colors, one texel from each 2x2, 4x4 or 8x8 block. If any of the four is transparent (255), the mip texel is 255; if any is fullbright, it's the first texel as it is. None of the 1,981 textures in id1 v1.06 needs rebuilding.

**Dithered filtering** (`r_dithertex`) is how a palette renderer smooths magnified textures without blending colors. Unreal did it this way: each pixel samples the texture a fraction of a texel off, by one of four offsets picked by its position in a 2x2 screen block (`dither_s` and `dither_t` in globals.c, from 0 to -0.75 texel). Neighboring pixels show neighboring texels, and at a distance the eye averages them into a gradient, while each pixel is still a texel's own color. All offsets point up and left, so a sample never reads past the right or bottom edge of a texture. World surfaces get it at mip 0 only, where it shows; models, water and skyboxes at any distance.

The per-pixel cost is an offset and a clamp. `D_CursorPairs` and `D_SpanChunkPairs` (d_scan.c) step two pixels at once, one per offset of the row, without clamps when a chunk can't reach a texture edge (97.5% of chunks), and `D_PolysetDitheredTexel` (d_polyse.c) finds a model's dithered texel without a division per pixel. Dithered, demo1 at 1080p runs about 30% more instructions than plain.

## C. Light: the colormap's 64 rows

This part is WinQuake's, and everything after it builds on it.

A colormap row is the whole palette at one light level: `colormap[row][c]` is the palette color nearest to color c at that brightness. In id1's colormap, rows 31 and 32 leave 245 of the 256 colors as they are, row 0 is about twice as bright (a mid gray, color 7, goes from 321 to 657 in summed RGB) and row 63 is black. Brightening past the texture's own colors is Quake's overbright, and it's baked into the file.

`R_BuildLightMap` (r_surf.c) builds a face's light at its lightmap samples, one every 16 texels: the ambient light, each light style's sample times the style's 8.8 brightness, and dynamic lights from `R_AddDynamicLights`. Then it inverts and scales them, `(255*256 - light) >> 2`, clamped at 64, so that with a light style at its normal brightness a lightmap value near 128 lands on the rows that leave a texture as it is, and 255 on row 0. `R_DrawSurfaceBlock` steps the light linearly across each 16x16 block of texels (8x8 for textures whose size isn't a multiple of 16, `R_HalveLightSteps`) and writes `colormap[(light & 0xFF00) + texel]` into the surface cache. The cache keeps the lit face until its light changes, so on screen a lit wall costs one texel fetch a pixel, the same as an unlit one.

Alias models are lit the same way, by vertex: `R_LightPoint` (r_light.c) takes the nearest lightmap sample under the model, as WinQuake does, the shading of each vertex picks its row, and `D_PolysetDrawSpan` steps the row across the triangle. The light is in the low 16 bits of the same register as the skin's row fraction, see [rendering-parity.md](rendering-parity.md).

Lit water (maps compiled with lightmaps on liquids) can't keep a lit texture, since the warp moves texels every frame. Its surface cache block holds only light rows, one byte per texel (`R_DrawSurfaceLight`), and `D_TurbChunk` (d_scan.c) looks each warped texel up in the colormap per pixel. Faces flagged `SURF_DRAWTILED` are unlit water; a liquid face with no lightmap samples on a lit map is dark, not unlit.

The colormap is the light model, so a custom colormap is too: a map's or a mod's colormap that darkens toward blue, or toward sepia, lights everything that way, including dynamic lights and models.

## D. Fullbrights

A fullbright color is one the colormap never changes: the same index in all 64 rows. In id1 these are colors 224 to 255, plus 0 (black), 33 in all. Torches, lava, lights and computer screens use them, and they glow in a dark room because the light row has no effect on them. There is nothing else to it in an 8-bit renderer: no separate texture or pass. GPU ports split each texture into a lit part and a fullbright part when they load it, and Ironwail finds the fullbright colors by scanning the colormap for exactly these unchanging columns.

Two places in Qrusty have to know about them explicitly. The mip rebuilder never takes a fullbright as a nearest color (see above), and colored light on models leaves texels 224 and up alone (`D_PolysetPlot`), so a glowing eye stays its own color under a red light.

## E. Colored light and the lit tables

A .lit file gives every lightmap sample a red, green and blue value. Qrusty always loads lightmaps as three channels (`Mod_LoadLighting` copies a plain map's into all three, as LordHavoc's .lit support does), so the light code has one form; with no .lit file or `r_rgblighting 0`, `R_BuildLightMap` averages the channels back into one, so colored dynamic lights still count, as gray.

With colored light, `R_DrawSurfaceBlockRGB` (r_surf.c) steps all three channels across the block and, for each texel, looks it up in the colormap three times, once at each channel's row. Of the three colors that come back it keeps the red of the first, the green of the second and the blue of the third, which is the texel lit by each channel's light separately, through the colormap's own curve. That RGB is matched to the palette through `lit_lut`, a 64x64x64 table of nearest colors (6 bits a channel, 256 KiB, globals.c). To save the shifts and multiplies per texel, `lit_chan` (3 KiB, `R_BuildLitChan`) holds each palette color's channels already quantized and multiplied by their stride in the table, so the whole texel is:

```c
u8 ir = cmap[(light   & 0xFF00) + tex];
u8 ig = cmap[(light_g & 0xFF00) + tex];
u8 ib = cmap[(light_b & 0xFF00) + tex];
prowdest[b] = lut[chr[ir] + chg[ig] + chb[ib]];
```

Seven loads instead of one, but only when the surface cache builds the block. Lit water does the same per pixel in `D_TurbChunk`, from four bytes per texel of light rows.

**Models** can't afford three rows per pixel and don't need them: a model gets one light color for all of it. `R_SetupAliasTint` (r_main.c) turns the light color at the model into a hue at unit brightness, `alias_tint`, with any light added on top of the lightmap's (dynamic lights, `r_ambient`) counted as white. The brightness still comes from the colormap row as in WinQuake; `D_RGBPixTable` (d_polyse.c) then gives each of the 256 colors its tinted version through `lit_lut`, once per tint, and `D_PolysetPlot` takes `rgbpix[colormap[texel + row]]` for every texel below 224. A model under gray light, or one named in `r_fullbright_list` (projectiles, flames), skips the tint. Only with a .lit file and `r_rgblighting` does `R_LightPoint` interpolate between lightmap samples (LordHavoc's code via QuakeSpasm); otherwise it takes the nearest sample, as WinQuake did.

`lit_lut` is built on first use (`R_BuildLitLUT`), by the matching `r_labmixpal` selects: 24 ms in LAB and 12 ms in RGB with id1's palette.

## F. Translucency: the mixing table or dither

WinQuake has no translucency. Qrusty draws translucent brush entities (`"alpha"` on func_wall and the like), liquids (`r_wateralpha` and friends, or a map's worldspawn keys), alias models with alpha, particles (`r_particlealpha`) and CSQC HUD drawing. `r_alphastyle` picks one of two ways for all of them (except CSQC HUD).

**Mix (0, the default)** looks each pixel up in `color_mix_lut[256][256][32]` (2 MiB, globals.c). Entry `[a][b][l]` is the palette color nearest to a and b mixed in RGB, l/31 of the way from a to b. `R_BuildColorMixLUT` (rgbtoi.c) builds all 2,097,152 entries: 109 ms in LAB and 51 ms in RGB with id1's palette. It uses the mixing table's symmetry: mixing b into a at level l is mixing a into b at 31 - l, so it copies that entry when the rounded RGB is the same. Per pixel, a blend is one load of the pixel under it and one load from the table: `D_SpanChunkBlend` for brush spans, `D_TurbChunk` for liquids, `D_PolysetPlot` for models, `D_FillParticle` for particles.

Built on first use, the table would stall the game for a tenth of a second the first time a window came into view, and longer on slow machines. So `R_NewMap` builds it while the map loads, but only when the map is likely to need it: `r_alphastyle` 0 and either `r_particlealpha` below 1, a liquid the map draws translucent (`R_MapAlphaLiquids`), an entity with an alpha between 0 and 1, or a progs.dat with an `alpha` field of its own, whose code can fade things in play (both `R_MapAlphaEntities`, which prefilters the entity string with `strstr`). A Quake 64 sky needs it whatever `r_alphastyle` is (`R_MapBlendedSky`). `CL_LoadCSProgs` builds it for any CSQC HUD. Low-end machines are a target, so it is never built unconditionally.

**Dither (1)** draws a pixel of the translucent thing where `d_bayer[y & 7][x & 7]`, an 8x8 Bayer matrix of thresholds 0 to 63 (globals.c), is below its opacity in 64ths (`D_DitherLevel`, d_common.c). Both colors stay exact palette colors, the pattern is the price, and the table is never built. The same matrix dithers the fog, so both look alike.

Classic two-layer skies that blend instead of masking (Quake 64's) mix their layers at level 16 through the same table (`R_MakeSky`, r_sky.c, and `D_SkyScans`, d_sky.c). Sprites are drawn opaque.

## G. Fog: palette dither chains

The fog's density curve and fades are Ironwail's: 1 - exp(-(d*0.85/64*r)^2) on the distance from the eye, or QuakeSpasm's planar form with `r_fogdepthcorrection 0`. [rendering-features.md](rendering-features.md) has the details. What's Qrusty's own is how a fog amount turns into a palette color.

The obvious way, mixing each pixel's color toward the fog color and taking the nearest palette color, works poorly in a palette: Quake's has few colors between most colors and a fog color, so the fog thickens in visible steps. That's still available as `r_fogdither 0`. By default Qrusty instead plans, for each of the 256 colors and the current fog color, a path through the palette:

1. **The way.** A color's way to the fog is the straight line in RGB from it to the fog color, in 64 levels from none (0) to all (63).
2. **The links.** `Fog_Links` (d_fog.c) splits the way into 8 stretches and takes, in each, the 2 palette colors nearest to it, each placed at the point of the way it's nearest. Candidates are taken per stretch because the palette is dense in darks: chosen by distance to the whole way, they're all near-black for dark colors, and chains from black stall at a dark gray (far dark walls got 43% fog instead of 85%).
3. **The end.** `Fog_NearPair` finds the best two-color dither of the fog color itself, from the 8 colors nearest it. Level 63 is this same pair for every color, so thick fog, and a sky under full sky fog, look the same whatever is in them. The end pair's colors also join the links, placed no later than 4 levels before the end, so chains can lead into it.
4. **The chain.** `Fog_BuildChain` finds the cheapest path from the color to the end over the links, in order along the way, by dynamic programming. Going from link p to link q costs how far their dither strays from the way (mean squared error), plus 0.2 times the dither's variance (its grain), plus 0.004 times how much the dither's pace differs from the way's. A chain can also hold its last color until the end pair takes over.
5. **The levels.** Each level then lies between two links of the chain, and `fog_pair[c][level]` stores the two colors and how far it is between them, in 64ths: `lo | hi << 8 | t << 16` (256 x 64 x 4 bytes, 64 KiB).

Per pixel, `R_FogPixels` reads the z-buffer, which holds 2^31/z as an integer, converts it to a float, multiplies by the pixel's cosine to the view axis for radial distance (`fog_cos`, 4 bytes a pixel), and uses the top 16 bits of the float as an index into `fog_level`, a table of the fog level by depth (52,993 bytes, exact to within one of the 64 levels). Then:

```c
u32 e = pair[pdest[i] * FOG_LEVELS + level[b >> 16]];
pdest[i] = bay[(x + i) & 7] < e >> 16 ? e >> 8 : e;
```

About 16 instructions a pixel. The mean of each pixel's dither follows the way to the fog, so fog gets thicker smoothly even across the palette's gaps. `r_fogdither 0` fills `fog_pair` with one color per level instead (`Fog_BuildNearest`, from `lit_lut`), at no change to the per-pixel loop.

Most pixels are fogged in one pass after the frame is drawn, `R_DrawFog`, which `R_RenderView` calls before the underwater warp since the z-buffer isn't warped. Two kinds can't wait:

- **Sky** is fogged as it's drawn (`R_FogMarkSky`), all at one level, the map's sky fog, and `R_DrawFog` leaves it alone. Its z is kept in `fog_mark` (4 bytes a pixel, xored with a per-frame key) to tell fogged pixels from the rest.
- **Translucent surfaces and models** write no z, so the post pass would fog them by the depth of what's behind. Before each translucent span, `R_FogUnder` fogs and marks what's under it by its own z, and `R_FogTexel` fogs each texel by the span's depth before it's blended. A model's spans are those of its triangles, and where they overlap, what's under them is fogged once, as it's marked by then. The result is GL's, a * fog(texel) + (1 - a) * fog(what's behind).

A color change rebuilds `fog_pair` in about 0.7 ms, plus about 0.3 ms for the sky table below, so a fog color fade rebuilds every frame its rounded color changes. A density change rebuilds `fog_level` only, in 0.05 ms.

## H. Skies and skyboxes

**Classic skies** are WinQuake's two scrolling 128x128 layers, front over back. `R_MakeSky` (r_sky.c) composes them into an 8-bit texture as they scroll, and the colors are the texture's own, nothing to convert. Quake 64 skies blend their layers through `color_mix_lut` instead of masking, and `r_skysmooth` scrolls them by fractions of a texel in `D_SkyScans` (d_sky.c).

**Skyboxes** are six true-color images, and they're converted to the palette once, when they load. `R_LoadSkybox` resizes each face to 256, 512 or 1024 square (nearest) and `R_DitherRGBA` (rgbtoi.c) converts it in place by Floyd-Steinberg error diffusion, rows alternating direction, in fixed point. `r_skynoise` (0 to 1) scales the diffused error. Nearest colors come from `nn_lut`, a 64x64x64 RGB table keyed on the palette's contents (256 KiB, 12 ms to build). Plain error diffusion fails on real skies in three ways, and each has a guard:

- The palette has no sky blue, and full diffusion of an out-of-gamut blue runs away into a field of cyan and blue dots. The carried error is capped at 40 per channel.
- Unrestricted diffusion sprinkles saturated blue dots on lavender. A pixel may only take colors within 64 (RGB distance) of its own nearest color, else the nearest of those (`Dither_Nearby`, with a cache of recent searches). 80 lets the dots back; 48 makes flat yellow blobs on an orange horizon.
- The first row gets no error from above and passes a lopsided one down, which the next row overshoots into a line of blue at face seams. The first two rows are run once without output first. Error that runs past a row's ends goes to its edge pixels, which otherwise come out 16 units off on flat colors.

Six 1024 faces take 86 ms, six 512 faces 21 ms, not counting image decoding.

**Fogging a dithered sky** needs one more step. A sky's dither pairs colors far apart, such as a dull orange with a fullbright yellow, whose chains toward a gray fog go different ways: the yellow's holds bright yellow into the fog, so yellow specks stay in gray. And a fogged sky comes out pink, because fog turns the sky's colors light and unsaturated, where Quake's palette is pinkish beige. So sky pixels don't use the chains. While dithering, `R_DitherRGBA` counts, in tiles a 32nd of the face across, how often each index is used and the mean source color under it; `R_DitherMeaningEnd` solves by least squares (a Cholesky solve, held a little toward the palette) for `r_skymeaning[256]`, the color each index stands for in this skybox. `Fog_BuildSky` (d_fog.c) fogs those colors to the sky's fog level and `R_NearestDither` (rgbtoi.c) picks for each the two-color dither whose mean in linear light is nearest in LAB, with the dither's grain counted (lightness steps fully, color steps a tenth). The result is `fog_skypair[256]`, rebuilt in about 0.3 ms when the fog color, sky fog level or skybox changes.

## I. Matching colors: LAB or RGB

Every table above comes down to one question: which palette color is nearest to this RGB? `r_labmixpal` (default 1) chooses the metric for most of them:

- **1, LAB.** `rgb_lin_to_lab` (rgbtoi.c) takes the sRGB color to linear light, to CIE XYZ with a D65 white, and to CIE 1976 L\*a\*b\*; the distance is Euclidean there. LAB distances follow what the eye sees better than RGB's, so mixed and lit colors keep their hue where RGB would trade it for brightness.
- **0, RGB.** Squared Euclidean distance on the 0-255 channels, faster to build.

| Table or use | Metric |
|---|---|
| `color_mix_lut` (translucency, particles, CSQC alpha, Quake 64 skies) | `r_labmixpal` |
| `lit_lut` (colored light on surfaces, models and lit water) | `r_labmixpal` |
| Fog with `r_fogdither 0` (through `lit_lut`) | `r_labmixpal` |
| CSQC colors (`Draw_FillEx`, `Draw_Character_Ex`, d_common.c) | `r_labmixpal`, one color at a time |
| Fog chains and the end pair | RGB distance to the way |
| Skybox error diffusion | RGB (`nn_lut`) |
| Sky fog pairs | LAB error of the linear-light mean, always |
| Mip rebuilding | RGB, game palette, no fullbrights |
| Menu background "Dark" fade | RGB |
| Status bar into world colors | RGB, as SDL maps 8-bit blits |

Ironwail's equivalent is `r_softemu_metric`: plain RGB, Thiadmer Riemersma's weighted RGB, or OKLab with lightness weighted 1.25 and blue-yellow 1.5. OKLab is newer and more even than CIE LAB; Qrusty's LAB is the 1976 one.

**The search.** A table build asks for millions of nearest colors (2,097,152 for the mixing table), and scanning all 256 colors for each would take the mixing table 427 ms in RGB and 547 ms in LAB. `NN_Build` (rgbtoi.c) divides each space into a 16x16x16 grid and lists, per cell, only the colors that can be nearest anywhere in it: a color is left out when it's farther from every point of the cell than another color is from the cell's farthest point. The bound is padded so rounding can't drop a tie. The table builds then scan a cell's short list, and the mixing table reuses mirrored entries: 51 ms in RGB and 109 ms in LAB. It gives the same answers as the full scan for all 2^24 RGB inputs, in both metrics. One-off lookups (`rgbtoi`, `rgbtoi_lab`) still scan everything.

## J. Palette adjustments and screen flashes

Damage flashes, item pickups, powerups and the underwater tint are WinQuake's color shifts (`cl.cshifts`), and as in WinQuake they change the palette, not the pixels. `V_UpdatePalette` (view.c) runs once a frame, after everything is drawn, and does its work only when a shift, the gamma or the palette changed. `V_ModifyPalette` mixes each of the 256 colors toward each shift's color by its percent (scaled by `gl_cshiftpercent` and its four per-kind cvars, borrowed from QuakeWorld and QuakeSpasm), applies the gamma table (WinQuake's `BuildGammaTable`), and then the Palette menu's adjustments in order: red, green and blue levels, brightness, saturation, vibrance, contrast and hue. `VID_SetPalette` (vid_sdl.c) gives the result to SDL and refills the layer's 256-entry conversion table, `pallut`.

That's 256 colors of work instead of a full screen, and the flash colors every pixel exactly as WinQuake did, through its palette entry. A GPU port blends a colored quad over the view instead, which tints in RGB, so colors the palette can't show appear during a flash; Ironwail's `r_softemu` modes shift the palette like WinQuake.

## K. Four layers and their palettes

WinQuake drew the world, HUD, menus and console into one 8-bit buffer with one palette, so every part of the screen had the same colors, the same flashes and the same size. Qrusty draws onto four 8-bit layers of the screen's size (screen, screentop, screenui and screensbar in vid_sdl.c), so that the UI can have a palette and a scale of its own and some of it can stay out of the screen's tint. Each part of the UI goes onto the layer its `lyr_` cvar names:

| Layer | Palette | Flashes, gamma, Palette menu | Stretched by `scr_uixscale`/`scr_uiyscale` | Default for |
|---|---|---|---|---|
| 0, world | the world palette | yes | no | the 3D view |
| 1, top | the game palette, always | no | no | centerprints |
| 2, UI | `uipal`'s palette, or without one the world palette | yes | yes | menus, console, notify lines |
| 3, status bar | as layer 2, then merged into the world layer | yes | yes | status bar, crosshair |

Without a `uipal`, `V_UpdatePalette` gives layers 2 and 3 the same adjusted palette as layer 0, so `worldpal` or a map's own palette colors the menus and HUD too, and `uipal` gives them one of their own. Layer 1 is never changed, on purpose: when a mod darkens the screen with a color shift, as Arcane Dimensions' books do with `v_cshift`, the text on layer 1 stays bright and readable.

On layers 1 to 3, index 255 is transparent. `Draw_MarkRows` (d_common.c) flags each row an overlay was drawn on, and `VID_Update` composites, uploads and clears only those rows; with the overlays mostly empty, that saves 14% of instructions at 320x240 and 22% at 1080p on demo1.

Layer 3 is merged into the world layer each frame, before the rest: each of its colors goes to the nearest world palette color, or stays the same index when the two palettes match (SDL's 8-bit blit, or `VID_SbarMap` by the same rule when the layer is stretched). It then gets the menu background fade with the world, and sits under layers 1 and 2. The UI and status bar layers are stretched by Qrusty's own nearest stretch (`VID_StretchMaps`, `VID_StretchSbar`, `VID_StretchUI`), touching only drawn rows: SDL's scaled blit of a color-keyed 8-bit surface falls into its slowest generic loop, 51 fps instead of 663 on demo1 at 1080p with the UI scaled below 1.

The menu background fade (`Draw_FadeScreen`, d_common.c) darkens the world layer only, through a 256-entry table: WinQuake's checker pattern of black pixels (`scr_menubgstyle 0`), DOS Quake's brown ramp by brightness (1, the default), or each color halved to its nearest (2).

CSQC HUDs draw translucent fills and colored text onto whatever layer they're on, mixing through `color_mix_lut` with the layer's pixel, or with the world layer's where the overlay is still transparent.

## L. To the screen: 8-bit upload or CPU conversion

The frame is still four 8-bit buffers when `VID_Update` (vid_sdl.c) runs. There are two ways to the window:

**8-bit textures on the GPU.** With SDL 3.4 or newer and a GPU renderer (OpenGL, OpenGL ES, Vulkan and the others SDL offers), `VID_CreateIndexedTextures` makes the world, top and UI layers `SDL_PIXELFORMAT_INDEX8` textures, each with its SDL palette; the overlays' palettes give index 255 an alpha of 0. Each frame uploads the world layer and the overlay rows drawn now or last frame (`VID_UploadOverlay`), and SDL draws the three textures over each other with nearest sampling, looking the palette up on the GPU. That's a quarter of the upload of a 32-bit frame and no conversion on the CPU. With nearest sampling and alpha only 0 or 1, the GPU's layering is exact: read back on OpenGL, OpenGL ES 2 and Vulkan, it matches the CPU composite to the pixel.

**Conversion on the CPU.** Otherwise `VID_CompositeRows` converts each pixel through its layer's `pallut`, a 256-entry table of the palette in the window's pixel format: the world's color, replaced by the UI's and then the top layer's where they aren't 255. One function per combination of render scale and drawn overlays (an X-macro, `COMPFUNC_LIST`) keeps the branches out of rows without overlays, and with `r_threads` the render threads convert the bands they drew. This path is used by SDL's software renderer (its 8-bit textures are about three times slower than this loop), by SDL older than 3.4, with linear filtering or `r_renderscale` above 1, and on frames that save a screenshot, which needs the converted pixels. Linear filtering with `r_renderscale` above 1, and windows that aren't 32 bits a pixel, fall back to SDL's own scaled blits.

On the CPU path the conversion costs about 9% of a demo1 frame with `r_dithertex 1`, and on NVIDIA's OpenGL driver the upload of the 32-bit texture another 24%; the 8-bit path avoids both.

In 8-bit DOS video modes the window surface shares the world palette (`VID_DOSPalette`): the world layer's indices go to the screen as they are, SDL blits the overlays onto it in their nearest world palette colors, and its DOS driver loads the VGA DAC from that palette.

## What is built when, and what it costs

Build times are with id1's palette on one performance core of an i5-12600KF, best of five.

| Table | Size | Built | Build time | Read per pixel by |
|---|---|---|---|---|
| Palette, colormap | 768 B, 16 KiB | at startup, `game`, a map's `"palette"`, `worldpal` | none | the colormap: the surface cache, models, lit water |
| Surface cache block | 1 byte a texel (lit water with .lit: 4) | when a face is drawn and its light or texture frame changed | 1 colormap load a texel; with .lit 7 loads | spans: one texel fetch |
| `lit_lut` | 64^3 = 256 KiB | first colored light, palette or `r_labmixpal` change | 24 ms LAB, 12 ms RGB | the surface cache, lit water, model tint tables |
| `lit_chan` | 3 x 256 x 4 B = 3 KiB | with `lit_lut` and on palette change | negligible | the same |
| `color_mix_lut` | 256 x 256 x 32 = 2 MiB | at map load when likely needed, else first use | 109 ms LAB, 51 ms RGB | every translucent pixel in Mix style |
| Model tint table | 256 B | when the tint or palette changes, and once a frame | 256 lookups | colored models |
| `fog_pair` | 256 x 64 x 4 B = 64 KiB | fog color, palette or `r_fogdither` change | 0.7 ms dithered, 0.07 ms nearest | every fogged pixel |
| `fog_level` | 52,993 B | density or distance mode change | 0.05 ms | every fogged pixel |
| `fog_skypair` | 1 KiB | fog color, sky fog or skybox change | about 0.3 ms | sky pixels |
| `fog_cos`, `fog_mark` | 4 B a pixel each | view size change | | radial fog; sky and translucent pixels |
| `nn_lut` | 64^3 = 256 KiB | first skybox per palette | 12 ms | skybox conversion only |
| Skybox faces, `r_skypixels` | 6 x 1 MiB (static) | skybox load or palette change | 86 ms for six 1024 faces, 21 ms for 512 | sky spans: one texel fetch |
| `r_skymeaning` | 3 KiB | with the skybox | under 0.3 ms solve, about 3 ms of counting | `fog_skypair` |
| Nearest-color grids | 16^3 cells, 16 KiB plus lists | with `color_mix_lut` and `lit_lut` | included above | builds only |
| `d_bayer`, `dither_s`/`dither_t` | 64 B, 32 B | constant | | fog, Dither translucency; dithered textures |
| `pallut` | 4 x 256 x 4 B | each palette change | 256 entries | CPU conversion, one load a layer a pixel |

Per pixel, the costs on top of WinQuake's texel fetch are: a dithered texture's offset (two pixels a step); a translucent pixel's load of what's under it and one load from the 2 MiB table, or one compare; a fogged pixel's float conversion, a multiply for radial distance and two table loads (about 16 instructions); and the conversion's one load a layer, or nothing on the CPU with the GPU path.

## Limits and known differences

- **Rounding adds up.** Every stage picks a palette color, and the next stage starts from it. A texel lit, mixed into a window and fogged is rounded three times, where Ironwail rounds once. The fog dither and the sky tables take the edge off for fog; Mix translucency has none, so where no palette color lies near a blend it bands or shifts hue. Dither translucency keeps both colors exact and shows its pattern instead.
- **`lit_lut` quantizes to 6 bits a channel, rounding down**, a small quirk left as it is. On a map with a .lit file even white light goes through it: with id1's palette, 9 of the 256 colors come back as a different color in LAB, 3 of them fullbrights, the worst channel off by 7 (28 colors in RGB, worst by 8). Models skip the table under gray light and for fullbright texels; surfaces don't.
- **One light color per model.** A model's tint is the light color at its origin, so a model half in red light and half in blue is one color.
- **Colors the palette can't reach stay wrong**, under every method tried: fog of pure red or saturated purple, and sky blues. Flat out-of-gamut blue in a skybox keeps a light and dark column pair at face edges, right on average.
- **Translucent particles in front of a translucent surface** fog the background twice: the particle writes z and the post pass fogs again.
- **The mixing table can still be built mid-game**, about a tenth of a second, when `r_alphastyle` is switched to Mix, or in a demo or on another's server, where only the QuakeC there knows that something will get an alpha.
- **Fog color fades rebuild `fog_pair` every frame** the rounded color changes, about 1 ms; it isn't spread over frames.
- **Mip rebuilding uses the game palette**, not a map's own palette.
- **CSQC translucency on the UI layer mixes with the world palette's table**, so with a custom `uipal` the mixed colors are picked for the wrong palette.
- **Palette index 255 can't be drawn on layers 1 to 3**, where it means transparent.
- **The void outside the map is `r_clearcolor`**, unfogged, the same as Ironwail.

## How it was checked

The tables and fast paths are checked against slow references rather than by eye:

- **Nearest-color grid:** the same answer as a full scan of the palette for all 2^24 RGB inputs, in RGB and LAB, with six palettes; a looser bound or an off-by-half cell index fails it.
- **Fast span and model paths** (dithered pairs, dithered model texels): run next to the plain code in checker builds over whole demos, with bugs planted to make sure the checker catches them.
- **The 8-bit GPU path:** read back and compared with the CPU composite on OpenGL, OpenGL ES 2 and Vulkan, through menus, fades, the console and mode switches.
- **Fog:** compared with its formula at known depths, from z-buffer values dumped at sample pixels, and with Ironwail renders of the same saves, translucent surfaces included.
- **Skybox dithers:** scored by blurred LAB error against the fogged source, on sky and fog pairs taken from released maps.

Pixel checks compare colors, not indices: Quake's palette repeats some colors (twelve pairs, among them 0 and 48, and 16 and 175), and an index compare shows false differences. Timings are `perf stat` pinned to one core, A/B/B/A: instruction counts vary by about 0.01% between runs, cycles by about 2%.

## Tried and rejected

- **The fog's cosine per pixel** from tan² and a 1/sqrt table, instead of the 4-byte-a-pixel `fog_cos`: 8% slower on one thread.
- **A log-domain fog index** with a mantissa table, instead of the float's top bits: about 40 instructions a pixel against 16.
- **A fog level interpolated per chunk** of a translucent span instead of per texel: 1.7% fewer cycles where water fills the view, not worth losing exactness.
- **Fog in RGB for skyboxes** (keeping the RGB faces and palettizing after fog): rejected for its memory cost and the hitch of converting again on fog changes.
- **For the skybox dither**: LAB nearest colors (worse blurred error), diffusion in linear light (best by the metric, but noisier brights, and the rest of the engine mixes in sRGB), Knoll's ordered dither (crosshatch at magnification), a pull toward the source color (a red line along a horizon), and plain per-index source means for the sky fog (fixed one sky's pink but grayed a lavender fog).
